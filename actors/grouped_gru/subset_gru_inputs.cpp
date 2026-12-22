// Preserve native NetCDF values/attributes while selecting arbitrary GRU/HRU rows.
// All copied values are read back and compared; source files are read-only.
#include <netcdf.h>
#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

void check(int code) { if (code) throw std::runtime_error(nc_strerror(code)); }
size_t product(const std::vector<size_t>& values, size_t begin, size_t end) {
  size_t result = 1;
  for (size_t i = begin; i < end; ++i) {
    if (values[i] && result > std::numeric_limits<size_t>::max() / values[i])
      throw std::runtime_error("Array size overflow");
    result *= values[i];
  }
  return result;
}

int main(int argc, char** argv) {
  int source = -1, destination = -1;
  try {
    if (argc < 5 || argc % 2 != 1)
      throw std::runtime_error("Usage: subset_gru_inputs SOURCE DEST DIM ZERO_BASED_INDICES_FILE [DIM FILE]");
    std::map<std::string, std::vector<size_t>> selections;
    for (int i = 3; i < argc; i += 2) {
      std::ifstream stream(argv[i + 1]);
      if (!stream) throw std::runtime_error("Cannot read index file");
      std::vector<size_t> indices;
      std::set<size_t> unique;
      for (long long value; stream >> value;) {
        if (value < 0 || !unique.insert(size_t(value)).second)
          throw std::runtime_error("Invalid/duplicate source row");
        indices.push_back(size_t(value));
      }
      if (!stream.eof() || indices.empty() || !std::is_sorted(indices.begin(), indices.end()))
        throw std::runtime_error("Expected sorted, nonempty integer source rows");
      if (!selections.emplace(argv[i], indices).second) throw std::runtime_error("Duplicate dimension");
    }
    check(nc_open(argv[1], NC_NOWRITE, &source));
    check(nc_create(argv[2], NC_NETCDF4 | NC_NOCLOBBER, &destination));
    int n_dims, n_vars, n_attrs, unused;
    check(nc_inq(source, &n_dims, &n_vars, &n_attrs, &unused));
    int n_unlimited = 0;
    check(nc_inq_unlimdims(source, &n_unlimited, nullptr));
    std::vector<int> unlimited(n_unlimited);
    check(nc_inq_unlimdims(source, &n_unlimited, unlimited.data()));
    std::vector<std::string> names(n_dims);
    std::vector<size_t> lengths(n_dims);
    std::vector<int> target_dims(n_dims);
    std::set<std::string> used;
    for (int dim = 0; dim < n_dims; ++dim) {
      char name[NC_MAX_NAME + 1];
      check(nc_inq_dim(source, dim, name, &lengths[dim]));
      names[dim] = name;
      auto it = selections.find(name);
      size_t length = lengths[dim];
      if (it != selections.end()) {
        if (it->second.back() >= length) throw std::runtime_error("Selected row outside source dimension");
        length = it->second.size();
        used.insert(name);
      } else if (std::find(unlimited.begin(), unlimited.end(), dim) != unlimited.end()) length = NC_UNLIMITED;
      check(nc_def_dim(destination, name, length, &target_dims[dim]));
    }
    if (used.size() != selections.size()) throw std::runtime_error("Unknown selection dimension");
    for (int a = 0; a < n_attrs; ++a) {
      char name[NC_MAX_NAME + 1];
      check(nc_inq_attname(source, NC_GLOBAL, a, name));
      if (std::string(name) != "_NCProperties")
        check(nc_copy_att(source, NC_GLOBAL, name, destination, NC_GLOBAL));
    }
    struct variable {
      int source, target;
      nc_type type;
      size_t width;
      std::vector<size_t> shape;
      const std::vector<size_t>* rows = nullptr;
      size_t axis = 0;
    };
    std::vector<variable> variables;
    for (int v = 0; v < n_vars; ++v) {
      char name[NC_MAX_NAME + 1];
      int ndim, attrs;
      int dimensions[NC_MAX_VAR_DIMS];
      nc_type type;
      check(nc_inq_var(source, v, name, &type, &ndim, dimensions, &attrs));
      if (type == NC_STRING || type > NC_STRING) throw std::runtime_error("Unsupported string/user-defined type");
      size_t width;
      check(nc_inq_type(source, type, nullptr, &width));
      std::vector<int> dims;
      variable item{v, -1, type, width, {}, nullptr, 0};
      for (int d = 0; d < ndim; ++d) {
        dims.push_back(target_dims[dimensions[d]]);
        item.shape.push_back(lengths[dimensions[d]]);
        auto selected = selections.find(names[dimensions[d]]);
        if (selected != selections.end()) {
          if (item.rows) throw std::runtime_error("A variable cannot contain two selected axes");
          item.rows = &selected->second;
          item.axis = d;
        }
      }
      check(nc_def_var(destination, name, type, ndim, dims.data(), &item.target));
      for (int a = 0; a < attrs; ++a) {
        char attr[NC_MAX_NAME + 1];
        check(nc_inq_attname(source, v, a, attr));
        check(nc_copy_att(source, v, attr, destination, item.target));
      }
      variables.push_back(item);
    }
    check(nc_enddef(destination));
    size_t copied_values = 0;
    constexpr size_t max_buffer = 64 * 1024 * 1024;
    for (const auto& var : variables) {
      auto target_shape = var.shape;
      if (var.rows) target_shape[var.axis] = var.rows->size();
      const auto n = product(target_shape, 0, target_shape.size());
      std::vector<unsigned char> output(n * var.width);
      if (!var.rows) {
        if (output.size() > max_buffer) throw std::runtime_error("Unselected variable exceeds buffer limit");
        check(nc_get_var(source, var.source, output.data()));
      } else {
        size_t outer = product(var.shape, 0, var.axis);
        size_t inner = product(var.shape, var.axis + 1, var.shape.size());
        size_t source_bytes = product(var.shape, 0, var.shape.size()) * var.width;
        size_t block_size = source_bytes <= max_buffer ? var.shape[var.axis] :
          std::max(size_t(1), std::min(size_t(1000), max_buffer / (outer * inner * var.width)));
        size_t position = 0;
        while (position < var.rows->size()) {
          size_t base = ((*var.rows)[position] / block_size) * block_size;
          size_t amount = std::min(block_size, var.shape[var.axis] - base);
          std::vector<size_t> start(var.shape.size(), 0), count = var.shape;
          start[var.axis] = base;
          count[var.axis] = amount;
          std::vector<unsigned char> block(outer * amount * inner * var.width);
          check(nc_get_vara(source, var.source, start.data(), count.data(), block.data()));
          while (position < var.rows->size() && (*var.rows)[position] < base + amount) {
            size_t offset = (*var.rows)[position] - base;
            for (size_t row = 0; row < outer; ++row)
              std::memcpy(output.data() + (row * var.rows->size() + position) * inner * var.width,
                          block.data() + (row * amount + offset) * inner * var.width, inner * var.width);
            ++position;
          }
        }
      }
      std::vector<size_t> start(target_shape.size(), 0);
      if (target_shape.empty()) check(nc_put_var(destination, var.target, output.data()));
      else check(nc_put_vara(destination, var.target, start.data(), target_shape.data(), output.data()));
      std::vector<unsigned char> verify(output.size());
      if (target_shape.empty()) check(nc_get_var(destination, var.target, verify.data()));
      else check(nc_get_vara(destination, var.target, start.data(), target_shape.data(), verify.data()));
      if (output != verify) throw std::runtime_error("Subset value readback differs");
      copied_values += n;
    }
    check(nc_close(destination)); destination = -1;
    check(nc_close(source)); source = -1;
    std::cout << "{\"result\":\"PASS\",\"variables_checked\":" << n_vars
              << ",\"native_values_checked\":" << copied_values << "}" << std::endl;
    return 0;
  } catch (const std::exception& err) {
    if (destination >= 0) nc_close(destination);
    if (source >= 0) nc_close(source);
    std::cerr << "Subset failed: " << err.what() << std::endl;
    return 1;
  }
}
