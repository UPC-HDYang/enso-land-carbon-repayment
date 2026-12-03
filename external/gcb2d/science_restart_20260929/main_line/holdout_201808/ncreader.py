"""Minimal read-only netCDF access through the existing libnetcdf (ctypes).

The server Python has numpy only; this avoids installing packages. Supports
whole-variable or hyperslab reads of numeric and char variables, attributes.
"""
import ctypes as ct
import numpy as np

from ctypes.util import find_library
import os

LIB = os.environ.get('NETCDF_LIBRARY') or find_library('netcdf')
if not LIB:
    raise RuntimeError('Install the netCDF C library or set NETCDF_LIBRARY to its full path.')
_lib = ct.CDLL(LIB)
_lib.nc_strerror.restype = ct.c_char_p
NC_CHAR, NC_STRING = 2, 12


class NC:
    def __init__(self, path):
        self.id = ct.c_int()
        self._ok(_lib.nc_open(str(path).encode(), 0, ct.byref(self.id)))

    def __enter__(self):
        return self

    def __exit__(self, *a):
        _lib.nc_close(self.id)

    @staticmethod
    def _ok(status):
        if status:
            raise RuntimeError(_lib.nc_strerror(status).decode())

    def _vid(self, name):
        v = ct.c_int()
        self._ok(_lib.nc_inq_varid(self.id, name.encode(), ct.byref(v)))
        return v

    def has(self, name):
        v = ct.c_int()
        return _lib.nc_inq_varid(self.id, name.encode(), ct.byref(v)) == 0

    def shape(self, name):
        vid = self._vid(name)
        nd = ct.c_int()
        self._ok(_lib.nc_inq_varndims(self.id, vid, ct.byref(nd)))
        dims = (ct.c_int * nd.value)()
        self._ok(_lib.nc_inq_vardimid(self.id, vid, dims))
        out = []
        for d in dims:
            n = ct.c_size_t()
            self._ok(_lib.nc_inq_dimlen(self.id, d, ct.byref(n)))
            out.append(n.value)
        return tuple(out)

    def attr(self, name, var=None):
        vid = self._vid(var) if var else ct.c_int(-1)
        n = ct.c_size_t(); t = ct.c_int()
        if _lib.nc_inq_attlen(self.id, vid, name.encode(), ct.byref(n)):
            return None
        self._ok(_lib.nc_inq_atttype(self.id, vid, name.encode(), ct.byref(t)))
        if t.value == NC_CHAR:
            buf = ct.create_string_buffer(n.value + 1)
            self._ok(_lib.nc_get_att_text(self.id, vid, name.encode(), buf))
            return buf.value.decode('utf-8', 'replace')
        if t.value == NC_STRING:
            s = (ct.c_char_p * n.value)()
            self._ok(_lib.nc_get_att_string(self.id, vid, name.encode(), s))
            r = s[0].decode('utf-8', 'replace')
            _lib.nc_free_string(n, s)
            return r
        a = np.empty(n.value, np.float64)
        self._ok(_lib.nc_get_att_double(self.id, vid, name.encode(), a.ctypes.data_as(ct.POINTER(ct.c_double))))
        return a[0] if n.value == 1 else a

    def read(self, name, start=None, count=None):
        """Numeric read as float64; _FillValue/missing_value -> NaN."""
        vid = self._vid(name)
        shp = self.shape(name)
        start = [0]*len(shp) if start is None else list(start)
        count = list(shp) if count is None else list(count)
        a = np.empty(count, np.float64)
        if a.size:
            st = (ct.c_size_t*len(shp))(*start); cn = (ct.c_size_t*len(shp))(*count)
            self._ok(_lib.nc_get_vara_double(self.id, vid, st, cn, a.ctypes.data_as(ct.POINTER(ct.c_double))))
        for key in ('_FillValue', 'missing_value'):
            f = self.attr(key, name)
            if f is not None and not isinstance(f, str):
                a[a == f] = np.nan
        # CF unpacking (MERRA-2 declares identity scale 1 / offset 0 on floats)
        sf, ao = self.attr('scale_factor', name), self.attr('add_offset', name)
        if sf is not None:
            a = a*float(sf)
        if ao is not None:
            a = a+float(ao)
        return a

    def text(self, name, start=None, count=None):
        """Char array (n, strlen) -> list of stripped strings."""
        vid = self._vid(name)
        shp = self.shape(name)
        start = [0]*len(shp) if start is None else list(start)
        count = list(shp) if count is None else list(count)
        buf = ct.create_string_buffer(int(np.prod(count)) or 1)
        st = (ct.c_size_t*len(shp))(*start); cn = (ct.c_size_t*len(shp))(*count)
        self._ok(_lib.nc_get_vara_text(self.id, vid, st, cn, buf))
        raw = np.frombuffer(buf.raw[:int(np.prod(count))], dtype='S1').reshape(count)
        return [b''.join(r).decode('utf-8', 'replace').rstrip('\x00 ') for r in raw]
