// Verify CAF shares a context and does not destroy another client's allocations.
#include <caf/all.hpp>
#include <caf/cuda/manager.hpp>
#include <caf/cuda/command_runner.hpp>
#include <caf/cuda/detail/context_guard.hpp>
#include <cstdint>
#include <iostream>
#include <stdexcept>

void require(CUresult result) {
  if (result != CUDA_SUCCESS)
    throw caf::cuda::detail::cuda_error(result, "context lifetime probe");
}

int main() {
  try {
    require(cuInit(0));
    CUcontext external = nullptr;
    require(cuDevicePrimaryCtxRetain(&external, 0));
    CUdeviceptr allocation = 0;
    const std::uint64_t expected = 0x123456789abcdefULL;
    {
      caf::cuda::detail::context_guard current{external};
      require(cuMemAlloc(&allocation, sizeof(expected)));
      require(cuMemcpyHtoD(allocation, &expected, sizeof(expected)));
    }
    caf::core::init_global_meta_objects();
    caf::actor_system_config config;
    config.set("caf.scheduler.max-threads", 1);
    caf::actor_system system{config};
    caf::cuda::manager::init(system);
    caf::cuda::command_runner<> runner;
    if (runner.get_context(0) != external)
      throw std::runtime_error("CAF context differs from runtime primary context");
    CUcontext stream_context = nullptr;
    auto stream = runner.get_stream(1234, 0);
    require(cuStreamGetCtx(stream, &stream_context));
    if (stream_context != external)
      throw std::runtime_error("CAF stream does not belong to shared context");
    bool rejected = false;
    try {
      caf::cuda::platform::create()->reset_device_context(0);
    } catch (const std::logic_error&) {
      rejected = true;
    }
    if (!rejected) throw std::runtime_error("Unsafe shared-context reset accepted");
    runner.release_stream_for_actor(1234);
    caf::cuda::manager::shutdown();
    {
      caf::cuda::detail::context_guard current{external};
      std::uint64_t actual = 0;
      require(cuMemcpyDtoH(&actual, allocation, sizeof(actual)));
      if (actual != expected)
        throw std::runtime_error("CAF teardown changed another client's GPU data");
      require(cuMemFree(allocation));
    }
    require(cuCtxSetCurrent(nullptr));
    require(cuDevicePrimaryCtxRelease(0));
    std::cout << "PASS: shared context, stream ownership, reset guard, external allocation survives CAF shutdown\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
