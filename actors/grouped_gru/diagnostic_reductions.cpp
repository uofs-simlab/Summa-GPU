// Diagnostic only: give newly created SUNDIALS CUDA vectors a fixed reduction
// tree instead of the default atomic reduction. The model binary is unchanged.
// SPDX-License-Identifier: BSD-3-Clause
#include <nvector/nvector_cuda.h>
#include <sundials/sundials_cuda_policies.hpp>
#include <dlfcn.h>
#include <cstdio>
#include <cstdlib>

extern "C" N_Vector N_VMake_Cuda(sunindextype length, sunrealtype* host,
                                sunrealtype* device, SUNContext context) {
  using Make = N_Vector (*)(sunindextype, sunrealtype*, sunrealtype*, SUNContext);
  static auto original = reinterpret_cast<Make>(dlsym(RTLD_NEXT, "N_VMake_Cuda"));
  if (!original) {
    std::fprintf(stderr, "DIAGNOSTIC: cannot resolve N_VMake_Cuda\n");
    std::abort();
  }
  static std::size_t grid = [] {
    const char* setting = std::getenv("SUMMA_REDUCTION_GRID");
    return setting ? static_cast<std::size_t>(std::strtoul(setting, nullptr, 10)) : 0;
  }();
  static sundials::cuda::ThreadDirectExecPolicy elementwise(256, 0);
  static sundials::cuda::BlockReduceExecPolicy reduction(256, grid, 0);
  auto vector = original(length, host, device, context);
  if (vector && N_VSetKernelExecPolicy_Cuda(vector, &elementwise, &reduction)) {
    std::fprintf(stderr, "DIAGNOSTIC: unable to set reduction policy\n");
    std::abort();
  }
  static bool printed = false;
  if (!printed) {
    std::fprintf(stderr, "DIAGNOSTIC: fixed-tree CUDA vector reductions enabled, grid=%zu\n", grid);
    printed = true;
  }
  return vector;
}
