# Packaging checks — 22 December 2026

Checks performed on Hundsdorfer for the optional actor integration:

- Both `summa_gpu_actor.exe` and `summa_gpu_group_actor.exe` compiled and linked
  using NVFortran 24.7, CUDA 11.8 and the existing GPU dependency stack.
- Both executables contain `sm_86` device images and resolve their shared
  libraries. CUDA 12 cuBLAS/cuSPARSE/runtime libraries were not selected.
- The host worker pools, subset utility and optional reduction diagnostic
  compiled using GNU C++ 11.
- Seven offline experiment-launcher tests passed.
- Both worker-pool variants passed host-only fixtures for unique assignments,
  immediate worker refill, child failure reporting, timeout cleanup,
  cancellation and duplicate-device rejection.
- The model configured with `USE_CAF_ACTORS=OFF` while CAF package discovery
  was disabled, checking that the original build remains optional.
- The included primary-context patch matches the patched framework source.
- The nine bridge/framework source-file hashes in `source_manifest.json`
  match the development snapshot from which they were copied.

These were compilation, configuration and host-process checks. Neither actor
executable nor a GPU model case was executed for this packaging check. The
compiler emitted warnings in existing physics code and generated CUDA linking
objects; compilation completed without errors. No full-model numerical,
conservation, repeatability or performance acceptance is implied.

See [README.md](README.md) for the architecture, dependency pins, build/run
commands and known numerical-validation limits. Test processes are fixtures,
not substitute GPU physics validation.
