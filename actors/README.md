# CAF actors controlling SUMMA-GPU

This directory connects Dalton's CUDA actor framework to the existing
SUMMA-GPU model. It does not replace SUMMA-GPU physics or add the full CPU
Summa-Actors application to this repository.

See [VALIDATION.md](VALIDATION.md) for the checks performed when packaging this code.

## Code to review

| File | Role |
| --- | --- |
| `gru_gpu_actor.cpp` | CAF actor: requests `initialize`, ordered `advance` steps and `finish`; checks CUDA context identity and propagates errors. |
| `summa_actor_backend.f90` | Original one-GRU C/Fortran bridge into SUMMA-GPU. |
| `grouped_gru/summa_group_backend.f90` | Grouped bridge into SUMMA initialization, forcing, physics and output. |
| `multi_gru/gru_actor_pool.cpp` | Persistent host worker per selected GPU, task queue, child-process isolation and assignment logs. |
| `caf_primary_context.patch` | Required change to the external actor-framework CUDA context handling. |
| `CMakeLists.txt` | Optional actor executable targets within the SUMMA-GPU build. |
| `tools/CMakeLists.txt` | Host worker pools, subset utility and optional reduction diagnostic. |
| `run/` | Configurable North America experiment preparation, GPU leases, run logs, timing and output-completeness checks. |

The path is **host queue worker → GPU actor → Fortran bridge → SUMMA-GPU**.
The worker gets a GRU range and starts a fresh model process. Inside that
process an actor drives the complete model lifecycle. When the range finishes,
the persistent worker receives another range. Distinct workers receive
non-overlapping ranges. Setting the group size to one gives isolated GRUs;
larger groups use SUMMA-GPU's existing shared IDA/MAGMA solve.

The fresh process is necessary because SUMMA still has saved/global state.
Multiple independent models do not share one Fortran address space. The
backend uses the CUDA runtime's primary context and synchronous default stream
0. The CAF stream is checked for context compatibility; SUMMA kernels are not
submitted to that stream. No concurrent independent model kernels in one
process or shared-memory checkpointing is claimed.

## Dependencies and versions

The development build used Linux, NVFortran **24.7**, CUDA **11.8**, MAGMA
**2.6.1**, GPU SUNDIALS **7.4.0** with 32-bit indices and the extra CUDA Fortran
modules from
[`uofs-simlab/sundials_cuda_fortran`](https://github.com/uofs-simlab/sundials_cuda_fortran)
at `3daa7dbe70abd7f85e73920a82352ec1e18a8b01`.
Use the repository's [installation notes](../docs/installation/README_not_ngen.md)
for the underlying model dependencies. These actor targets require an existing
compatible SUMMA-GPU dependency installation; they do not download a compiler,
MAGMA, SUNDIALS, NetCDF or model inputs.

The framework is
[`uofs-simlab/actor-framework`](https://github.com/uofs-simlab/actor-framework)
at **`a9c86961514982d00f7b326907a2830d47bc1bae`**, plus the included
`caf_primary_context.patch`. The SUMMA-GPU base revision was
`c5903ec6c35371a3fdad3f409df898390ae71a47`; the preceding commit on this branch
contains the GPU source corrections used by the integration.

## Build the required framework

Use a separate framework checkout. The patch changes the CUDA manager to
retain the runtime primary context and prevents resetting that shared context.
The actor executable rejects an unpatched framework at runtime.

```bash
git clone https://github.com/uofs-simlab/actor-framework.git
git -C actor-framework checkout a9c86961514982d00f7b326907a2830d47bc1bae
git -C actor-framework apply --check /absolute/path/to/Summa-GPU/actors/caf_primary_context.patch
git -C actor-framework apply /absolute/path/to/Summa-GPU/actors/caf_primary_context.patch

# Set CUDA_ROOT to the CUDA 11.8 toolkit and CAF_PREFIX to a writable install prefix.
cmake -S actor-framework -B build-caf \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$CAF_PREFIX" \
  -DCMAKE_CXX_COMPILER=/usr/bin/g++-11 -DBUILD_SHARED_LIBS=ON \
  -DCAF_CXX_VERSION=20 -DCAF_ENABLE_CUDA=ON -DCAF_CUDA_ARCH=sm_86 \
  -DCAF_ENABLE_EXAMPLES=OFF -DCAF_ENABLE_TESTING=OFF \
  -DCAF_ENABLE_NET_MODULE=OFF -DCAF_ENABLE_IO_MODULE=OFF \
  -DCAF_ENABLE_SC26_BENCHMARKS=OFF -DCUDAToolkit_ROOT="$CUDA_ROOT"
cmake --build build-caf --parallel 4
cmake --install build-caf
```

`sm_86` / `cc86` are for RTX A6000. On GTX 1080 Ti use `sm_61` / `cc61`.
Use a CUDA-compatible host compiler. On systems with several CUDA installations,
check the resulting dependency paths rather than allowing CMake to select
system CUDA libraries from another toolkit.

## Build the actor executables

From the SUMMA-GPU repository root, configure the normal working GPU build
with the additional option `-DUSE_CAF_ACTORS=ON`. For example, after sourcing
your dependency environment:

```bash
cmake -S build -B build-actors \
  -DCMAKE_Fortran_COMPILER="$FC" -DCMAKE_C_COMPILER="$CC" \
  -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_FLAGS='-cuda -gpu=cuda11.8,cc86,rdc' \
  -DUSE_SUNDIALS=ON -DUSE_OPENWQ=OFF -DUSE_NEXTGEN=OFF \
  -DUSE_CAF_ACTORS=ON -DSUMMA_ACTOR_GPU_FLAGS='-gpu=cuda11.8,cc86,rdc' \
  -DCUDAToolkit_ROOT="$CUDA_ROOT" \
  -DCMAKE_PREFIX_PATH="$CAF_PREFIX;$SUNDIALS_PREFIX;$NETCDF_FORTRAN_PREFIX;$NETCDF_C_PREFIX"
cmake --build build-actors --parallel 4
```

Retain the NetCDF and LAPACK options required by your normal SUMMA-GPU build.
Do not mix CPU and GPU SUNDIALS installations or Fortran modules from different
compilers. `USE_CAF_ACTORS` defaults to `OFF`, preserving the existing standalone
build. The additional binaries are `bin/summa_gpu_actor.exe` and
`bin/summa_gpu_group_actor.exe`.

Build the host coordinator and utilities separately:

```bash
cmake -S actors/tools -B build-actor-tools \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$CXX" \
  -DCMAKE_PREFIX_PATH="$CAF_PREFIX;$NETCDF_C_PREFIX" \
  -DNETCDF_PREFIX="$NETCDF_C_PREFIX"
cmake --build build-actor-tools --parallel 4
```

## Run one prepared case

The grouped actor accepts the standalone SUMMA command-line arguments. Prepare
a case with valid original settings, forcing paths, dates and a new output
directory, then run on an allocated/free physical GPU:

```bash
CUDA_VISIBLE_DEVICES=0 ./bin/summa_gpu_group_actor.exe \
  --master /absolute/path/to/case/fileManager.txt --gru 1 32 --progress hour
```

Use `summa_gpu_actor.exe` with `--gru START 1` for the original single-GRU
backend. A successful run logs `CUDA_ENTRY`, actor lifecycle messages,
`GPU_GROUP local_grus=...` in grouped mode, and the completed step count.
The one-case command does not acquire the multi-worker launcher's GPU lease.

## North America range queue and timing

The supplied `run/` harness is specifically for **2015-01-01 through
2019-12-31 23:00**, including **43,824 hourly records**. It can launch a shorter
pilot from that prepared period. Copy `run/experiment.env.example` to
`run/experiment.env`, then fill the real executable, dependency and input paths.
The direct-input path requires contiguous GRU/HRU rows and one HRU per GRU;
preparation checks IDs, forcing time coverage and selected row ordering.

Place a separate settings copy under `$EXPERIMENT_ROOT/settings_source` and set
`COMMON_SETTINGS_DIR` to that folder. Small text inputs may be copied; original
NetCDF inputs may be linked. Use the desired parameter file contents in
`localParamInfo1.txt` (the harness's expected filename), and set
`nrgConserv=enthalpyFormLU`, `num_method=ida`. Forcing files remain at their
original paths. Existing input files are read without copying the forcing data.

```bash
cd actors/run
bash 02_prepare_inputs.sh
bash 03_preflight.sh
bash run_range.sh actor 1 32 0 48       # 32 GRUs, 48 hours, physical GPU 0
bash run_range.sh actor 1 5175 0,1     # full five-year period, two free GPUs
bash watch_run.sh actor
```

`GROUP_SIZE` controls group size (for example, 250). The scheduler permits one
active assignment per worker/GPU and hands out the next group on completion.
The launcher refuses busy GPUs and acquires per-user leases. These leases do
not reserve hardware against other users or replace a cluster scheduler.

Each invocation gets a new output folder with a timestamped summary `.log`,
`timing.csv`, `group_timing.csv`, `run_summary.json`, provenance, assignment
events and per-group `run.log`/NetCDF outputs. Failed and unstarted groups remain
visible in the records. `base` mode requires a separate clean checkout at
`BASE_REF`; it will not silently run this modified branch as the untouched base.

## Numerical checks and limitations

The runner checks execution, GRU IDs, time coverage and defined saved values.
Those checks do **not** establish scientific accuracy, water/energy conservation
or speedup. CPU and GPU implementations use different solver execution
arrangements. An untouched-paper baseline also lacks this branch's source
corrections, so its timing difference does not isolate actor overhead.

Development checks included exact small actor/standalone GPU comparisons,
component tests, and GPU memory checks. Larger grouped tests exposed memory
and repeatability problems; corrections and diagnostics improved specific
cases, but full continental/five-year CPU/GPU accuracy is not established.
Changing group size can change a shared adaptive solver's trajectory. Keep
group boundaries, input hashes and reduction policy in comparisons.

The optional `grouped_gru/diagnostic_reductions.cpp` interposes SUNDIALS CUDA
vector creation to choose fixed-tree reductions. It is a diagnostic policy,
not a claimed general numerical fix. Build it with
`-DSUMMA_BUILD_REDUCTION_DIAGNOSTIC=ON` in `actors/tools`, adding the SUNDIALS
prefix to `CMAKE_PREFIX_PATH`. It remains disabled by default. To use it in the
range harness, explicitly set `ACTOR_REDUCTION_LIBRARY` to the built `.so` and
export `SUMMA_REDUCTION_GRID=1`. Record this actor-only policy; do not load it
into an untouched baseline without declaring that change.

Offline launcher checks (no model runs or GPU access):

```bash
python3 actors/run/test_bundle.py
python3 actors/multi_gru/test_pool_scheduler.py build-actor-tools/summa_gpu_actor_pool
python3 actors/multi_gru/test_pool_scheduler.py build-actor-tools/summa_gpu_group_pool --job-kind group
```

The last two commands run short host-only fixture processes to test queueing,
failure reporting, timeout cleanup and cancellation. The GPU numbers in that
test are assignment labels; it does not initialize CUDA or run model physics.
