#!/usr/bin/env python3
"""Check GPU run completion and output coverage, not scientific accuracy."""
import argparse
import ctypes as c
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent/'multi_gru'))
from north_america_inputs import netcdf_library, sha256_file
from time_window import cf_time, parse_time


def check_completion(case, steps, backend):
    if (case / 'exit_status.txt').read_text().strip() != '0':
        raise RuntimeError('Model exit status is not zero')
    log = (case / 'run.log').read_text(errors='replace')
    if backend == 'standalone':
        if 'finished simulation successfully.' not in log:
            raise RuntimeError('Model success message is absent')
        return
    records = re.findall(
        r'^ACTOR (\d+) device=0 (initialize|advance|finish) completed=(\d+)/(\d+)$',
        log, re.M)
    expected = [('initialize', 0)] + [('advance', n) for n in range(1, steps + 1)] + [('finish', steps)]
    if ([(command, int(done)) for actor, command, done, total in records] != expected
            or len({record[0] for record in records}) != 1
            or any(int(record[3]) != steps for record in records)
            or f'PASS: actor-controlled SUMMA-GPU lifecycle, {steps} timesteps' not in log):
        raise RuntimeError('Actor lifecycle did not complete all requested steps')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--backend', choices=('standalone', 'actor'), required=True)
    parser.add_argument('--grus', type=int, default=1)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error('steps must be positive')
    if args.grus < 1:
        parser.error('grus must be positive')
    report_path = args.case / 'output_check.json'
    try:
        check_completion(args.case, args.steps, args.backend)
        files = sorted((args.case / 'output').glob('*timestep.nc'))
        if len(files) != 1:
            raise RuntimeError(f'Expected one timestep file, found {len(files)}')
        lib = c.CDLL(netcdf_library())
        lib.nc_strerror.restype = c.c_char_p
        lib.nc_open.argtypes = [c.c_char_p, c.c_int, c.POINTER(c.c_int)]
        lib.nc_close.argtypes = [c.c_int]
        lib.nc_inq_varid.argtypes = [c.c_int, c.c_char_p, c.POINTER(c.c_int)]
        lib.nc_inq_varndims.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_int)]
        lib.nc_inq_vardimid.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_int)]
        lib.nc_inq_dimlen.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_size_t)]
        lib.nc_get_var_double.argtypes = [c.c_int, c.c_int, c.POINTER(c.c_double)]
        lib.nc_inq_attlen.argtypes = [c.c_int, c.c_int, c.c_char_p, c.POINTER(c.c_size_t)]
        lib.nc_get_att_double.argtypes = [c.c_int, c.c_int, c.c_char_p, c.POINTER(c.c_double)]

        def check(status):
            if status:
                raise RuntimeError(lib.nc_strerror(status).decode())

        nc = c.c_int()
        check(lib.nc_open(os.fsencode(files[0]), 0, c.byref(nc)))
        results = {}
        try:
            for name in ('time', 'averageRoutedRunoff', 'scalarTotalET', 'scalarSWE',
                         'scalarCanopyWat', 'scalarTotalSoilWat'):
                var, ndims = c.c_int(), c.c_int()
                check(lib.nc_inq_varid(nc, name.encode(), c.byref(var)))
                check(lib.nc_inq_varndims(nc, var, c.byref(ndims)))
                dims = (c.c_int * ndims.value)()
                check(lib.nc_inq_vardimid(nc, var, dims))
                shape = []
                for dim in dims:
                    length = c.c_size_t()
                    check(lib.nc_inq_dimlen(nc, dim, c.byref(length)))
                    shape.append(length.value)
                expected = [args.steps] if name == 'time' else [args.steps, args.grus]
                if shape != expected:
                    raise RuntimeError(f'{name}: expected shape {expected}, found {shape}')
                data = (c.c_double * math.prod(shape))()
                check(lib.nc_get_var_double(nc, var, data))
                fill, fill_length = c.c_double(), c.c_size_t()
                fill_status = lib.nc_inq_attlen(nc, var, b'_FillValue', c.byref(fill_length))
                has_fill = fill_status == 0
                if has_fill:
                    if fill_length.value != 1:
                        raise RuntimeError(f'{name}: non-scalar _FillValue')
                    check(lib.nc_get_att_double(nc, var, b'_FillValue', c.byref(fill)))
                elif fill_status != -43:  # NC_ENOTATT
                    check(fill_status)
                if any(not math.isfinite(v) or (has_fill and v == fill.value) for v in data):
                    raise RuntimeError(f'{name}: missing or non-finite output')
                if name == 'time' and any(
                        abs(data[i] - data[i-1] - 3600) > 1.e-3 for i in range(1, args.steps)):
                    raise RuntimeError('Output timestamps do not advance by one hour')
                results[name] = dict(shape=shape, valid=len(data), missing=0,
                                     minimum=min(data), maximum=max(data))
        finally:
            check(lib.nc_close(nc))
        # The interval count alone cannot prove that the correct years ran.
        from north_america_inputs import NetCDF
        manifest=json.loads((args.case/'case_manifest.json').read_text())
        with NetCDF(files[0]) as output:
            axis=output.vector('time')
            units=output.text_attribute('time','units')
            for actual,expected in ((cf_time(axis[0],units),parse_time(manifest['simulation_start'])),
                                    (cf_time(axis[-1],units),parse_time(manifest['simulation_end']))):
                if abs((actual-expected).total_seconds())>1e-3:
                    raise RuntimeError('Saved output does not cover the requested simulation dates')
        report = dict(result='PASS', backend=args.backend, steps=args.steps,
                      gru_count_checked=args.grus, hourly_time_axis_checked=True,
                      output=str(files[0]), variables=results,
                      output_sha256=sha256_file(files[0]),
                      scope='Execution/output completeness only; no scientific accuracy or performance claim')
    except Exception as error:
        report_path.write_text(json.dumps(dict(result='FAIL', reason=str(error)), indent=2) + '\n')
        raise
    report_path.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
