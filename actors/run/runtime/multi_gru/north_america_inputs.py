import ctypes as c
import ctypes.util
import hashlib
import math
import os
from pathlib import Path

def netcdf_library():
    return os.environ.get("NETCDF_C_LIBRARY") or ctypes.util.find_library("netcdf") or "libnetcdf.so"

def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as source:
        for block in iter(lambda: source.read(4 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


class NetCDF:
    def __init__(self, path):
        self.path = Path(path).resolve()
        self.lib = c.CDLL(netcdf_library())
        lib = self.lib
        lib.nc_strerror.restype = c.c_char_p
        lib.nc_open.argtypes = [c.c_char_p, c.c_int, c.POINTER(c.c_int)]
        lib.nc_close.argtypes = [c.c_int]
        lib.nc_inq_dimid.argtypes = [c.c_int, c.c_char_p, c.POINTER(c.c_int)]
        lib.nc_inq_dimlen.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_size_t)]
        lib.nc_inq_varid.argtypes = [c.c_int, c.c_char_p, c.POINTER(c.c_int)]
        lib.nc_inq_varndims.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_int)]
        lib.nc_inq_vardimid.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_int)]
        lib.nc_get_var_longlong.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_longlong)]
        lib.nc_get_var_double.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_double)]
        lib.nc_inq_attlen.argtypes = [c.c_int, c.c_int, c.c_char_p, c.POINTER(c.c_size_t)]
        lib.nc_get_att_text.argtypes = [c.c_int, c.c_int, c.c_char_p, c.c_char_p]
        self.id = c.c_int()
        self.check(lib.nc_open(os.fsencode(self.path), 0, c.byref(self.id)))

    def check(self, status):
        if status:
            raise RuntimeError(f'{self.path}: {self.lib.nc_strerror(status).decode()}')

    def __enter__(self):
        return self

    def __exit__(self, *unused):
        self.check(self.lib.nc_close(self.id))

    def dimension(self, name):
        dim, size = c.c_int(), c.c_size_t()
        self.check(self.lib.nc_inq_dimid(self.id, name.encode(), c.byref(dim)))
        self.check(self.lib.nc_inq_dimlen(self.id, dim, c.byref(size)))
        return size.value

    def variable(self, name):
        var = c.c_int()
        self.check(self.lib.nc_inq_varid(self.id, name.encode(), c.byref(var)))
        return var

    def shape(self, name):
        var, count = self.variable(name), c.c_int()
        self.check(self.lib.nc_inq_varndims(self.id, var, c.byref(count)))
        dimensions = (c.c_int * count.value)()
        self.check(self.lib.nc_inq_vardimid(self.id, var, dimensions))
        shape = []
        for dim in dimensions:
            size = c.c_size_t()
            self.check(self.lib.nc_inq_dimlen(self.id, dim, c.byref(size)))
            shape.append(size.value)
        return shape

    def vector(self, name, integer=False):
        shape = self.shape(name)
        if len(shape) > 1:
            raise RuntimeError(f'Expected a vector or scalar: {name}')
        dtype, getter = (c.c_longlong, self.lib.nc_get_var_longlong) if integer else (c.c_double, self.lib.nc_get_var_double)
        values = (dtype * math.prod(shape))()
        self.check(getter(self.id, self.variable(name), values))
        return list(values)

    def text_attribute(self, name, attribute):
        var, size = self.variable(name), c.c_size_t()
        self.check(self.lib.nc_inq_attlen(self.id, var, attribute.encode(), c.byref(size)))
        value = c.create_string_buffer(size.value + 1)
        self.check(self.lib.nc_get_att_text(self.id, var, attribute.encode(), value))
        return value.value.decode()
