// Reuse Dalton's CAF CUDA context/stream with the complete SUMMA-GPU backend.
// SPDX-License-Identifier: GPL-3.0-or-later
#include <caf/all.hpp>
#include <caf/cuda/manager.hpp>
#include <caf/cuda/command_runner.hpp>
#include <caf/cuda/detail/context_guard.hpp>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>

extern "C" {
int summa_actor_initialize(std::intptr_t stream, int* steps, char* message);
int summa_actor_advance(std::intptr_t stream, int step, char* message);
int summa_actor_finish(std::intptr_t stream, char* message);
}

class gru_gpu_actor : public caf::event_based_actor {
public:
  explicit gru_gpu_actor(caf::actor_config& cfg) : event_based_actor(cfg) {}

  caf::behavior make_behavior() override {
    return {[this](const std::string& command, int step)
                -> caf::result<int, int, std::string> {
      try {
        if (!context_) {
          if (command != "initialize")
            return caf::make_error(caf::sec::runtime_error, "Initialize first");
          // CUDA_VISIBLE_DEVICES selects the physical GPU; pin logical device 0.
          context_ = runner_.get_context(0);
          stream_ = runner_.get_stream(static_cast<int>(id()), 0);
          CUcontext primary = nullptr;
          if (cuDevicePrimaryCtxRetain(&primary, 0) != CUDA_SUCCESS)
            throw std::runtime_error("Cannot inspect CUDA primary context");
          const bool shared = context_ == primary;
          cuDevicePrimaryCtxRelease(0);
          if (!shared)
            throw std::runtime_error("SUMMA actor requires the shared-context CAF build");
        }
        caf::cuda::detail::context_guard current{context_};
        CUcontext stream_context = nullptr;
        auto stream_status = cuStreamGetCtx(stream_, &stream_context);
        if (stream_status != CUDA_SUCCESS || stream_context != context_)
          throw std::runtime_error("Actor stream/context binding is invalid");
        std::cout << "CUDA_ENTRY " << command << " context=" << context_
                  << " context_policy=primary caf_stream=" << stream_ << " backend_stream=0 thread=" << std::this_thread::get_id()
                  << std::endl;
        // Preserve SUMMA's synchronous default-stream assignment semantics.
        // The actor owns placement/context; no cross-actor overlap is claimed.
        const auto stream = std::intptr_t{0};
        std::array<char, 1024> message{};
        int status;
        if (command == "initialize" && phase_ == phase::fresh) {
          status = summa_actor_initialize(stream, &steps_, message.data());
          phase_ = status == 0 ? phase::ready : phase::failed;
        } else if (command == "advance" && phase_ == phase::ready
                   && step == completed_ + 1 && step <= steps_) {
          status = summa_actor_advance(stream, step, message.data());
          if (status == 0) completed_ = step;
          else phase_ = phase::failed;
        } else if (command == "finish" && phase_ == phase::ready
                   && completed_ == steps_) {
          status = summa_actor_finish(stream, message.data());
          phase_ = status == 0 ? phase::finished : phase::failed;
        } else {
          return caf::make_error(caf::sec::runtime_error,
                                 "Invalid GRU lifecycle request");
        }
        CUcontext returned_context = nullptr;
        cuCtxGetCurrent(&returned_context);
        if (returned_context != context_)
          throw std::runtime_error("SUMMA changed the actor CUDA context");
        if (status != 0)
          return caf::make_error(caf::sec::runtime_error, message.data());
        std::cout << "ACTOR " << id() << " device=0 " << command
                  << " completed=" << completed_ << "/" << steps_ << std::endl;
        return {completed_, steps_, std::string{message.data()}};
      } catch (const std::exception& err) {
        phase_ = phase::failed;
        return caf::make_error(caf::sec::runtime_error, err.what());
      }
    }};
  }

  void on_exit() override {
    // All replies follow synchronization; do not release a live CUDA resource.
    if (context_ && phase_ == phase::finished)
      runner_.release_stream_for_actor(static_cast<int>(id()));
  }

private:
  enum class phase { fresh, ready, failed, finished };
  phase phase_ = phase::fresh;
  caf::cuda::command_runner<> runner_;
  CUcontext context_ = nullptr;
  CUstream stream_ = nullptr;
  int steps_ = 0;
  int completed_ = 0;
};

extern "C" int summa_caf_main() {
  try {
    caf::core::init_global_meta_objects();
    caf::actor_system_config config;
    config.set("caf.scheduler.max-threads", 1);
    caf::actor_system system{config};
    caf::cuda::manager::init(system);
    auto worker = system.spawn<gru_gpu_actor, caf::detached>();
    bool success = true;
    int completed = 0, steps = 0;
    {
      caf::scoped_actor coordinator{system};
      auto request = [&](const std::string& command, int step) {
        coordinator->mail(command, step).request(worker, caf::infinite).receive(
          [&](int done, int total, const std::string&) {
            completed = done;
            steps = total;
          },
          [&](const caf::error& err) {
            success = false;
            std::cerr << "ACTOR ERROR: " << caf::to_string(err) << std::endl;
          });
      };
      request("initialize", 0);
      while (success && completed < steps) request("advance", completed + 1);
      if (success) request("finish", completed);
      coordinator->send_exit(worker, caf::exit_reason::user_shutdown);
    }
    system.await_all_actors_done();
    caf::cuda::manager::shutdown();
    if (!success) return 1;
    std::cout << "PASS: actor-controlled SUMMA-GPU lifecycle, " << completed
              << " timesteps" << std::endl;
    return 0;
  } catch (const std::exception& err) {
    std::cerr << "ACTOR STARTUP ERROR: " << err.what() << std::endl;
    return 1;
  }
}
