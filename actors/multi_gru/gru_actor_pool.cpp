// Persistent CAF workers; one fresh single-GRU model process per assignment.
// The parent never initializes CUDA or shares SUMMA's saved globals.
// SPDX-License-Identifier: GPL-3.0-or-later
#include <caf/all.hpp>
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <spawn.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;
#ifndef SUMMA_POOL_JOB_KIND
#define SUMMA_POOL_JOB_KIND "gru"
#endif
namespace fs = std::filesystem;
using clock_type = std::chrono::steady_clock;
volatile std::sig_atomic_t stop_requested = 0;
extern "C" void request_stop(int signal) { stop_requested = signal; }

struct job { int gru; fs::path directory; };
struct outcome {
  int gru, gpu;
  uint64_t worker;
  int status, pid;
  double seconds;
  std::string detail;
};
struct pool_state {
  std::vector<job> jobs;
  std::vector<int> devices;
  std::vector<outcome> results;
  fs::path python, runner, events_path;
  int timeout;
};

int number(const std::string& value, int minimum) {
  size_t used = 0;
  auto n = std::stoi(value, &used);
  if (used != value.size() || n < minimum)
    throw std::runtime_error("Invalid integer: " + value);
  return n;
}

std::string quoted(const std::string& value) {
  std::ostringstream out;
  out << '"';
  for (unsigned char ch : value) {
    if (ch == '"' || ch == '\\') out << '\\' << ch;
    else if (ch < 32) {
      const char* hex = "0123456789abcdef";
      out << "\\u00" << hex[ch >> 4] << hex[ch & 15];
    } else out << ch;
  }
  out << '"';
  return out.str();
}

// A detached actor waits for its own child only; CAF's shared scheduler stays free.
class gru_worker : public caf::event_based_actor {
public:
  gru_worker(caf::actor_config& cfg, int gpu, std::shared_ptr<pool_state> state)
    : event_based_actor(cfg), gpu_(gpu), state_(std::move(state)) {}

  caf::behavior make_behavior() override {
    return {[this](int gru, const std::string& directory)
                -> caf::result<int, int, int, double, std::string> {
      const auto begin = clock_type::now();
      int status = 125;
      pid_t pid = -1;
      std::string detail;
      int log_fd = ::open((fs::path(directory) / "worker.log").c_str(),
                          O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
      if (log_fd < 0)
        return {gru, status, int(pid), 0.0, std::string{std::strerror(errno)}};
      posix_spawn_file_actions_t actions;
      posix_spawnattr_t attributes;
      posix_spawn_file_actions_init(&actions);
      posix_spawnattr_init(&attributes);
      auto cleanup = [&] {
        posix_spawn_file_actions_destroy(&actions);
        posix_spawnattr_destroy(&attributes);
        ::close(log_fd);
      };
      try {
        auto require = [](int code) {
          if (code) throw std::runtime_error(std::strerror(code));
        };
        require(posix_spawn_file_actions_adddup2(&actions, log_fd, STDOUT_FILENO));
        require(posix_spawn_file_actions_adddup2(&actions, log_fd, STDERR_FILENO));
        require(posix_spawn_file_actions_addopen(&actions, STDIN_FILENO, "/dev/null", O_RDONLY, 0));
        require(posix_spawn_file_actions_addclose(&actions, log_fd));
        sigset_t mask, defaults;
        sigemptyset(&mask);
        sigemptyset(&defaults);
        sigaddset(&defaults, SIGINT);
        sigaddset(&defaults, SIGTERM);
        require(posix_spawnattr_setsigmask(&attributes, &mask));
        require(posix_spawnattr_setsigdefault(&attributes, &defaults));
        require(posix_spawnattr_setpgroup(&attributes, 0));
        require(posix_spawnattr_setflags(&attributes,
          POSIX_SPAWN_SETPGROUP | POSIX_SPAWN_SETSIGMASK | POSIX_SPAWN_SETSIGDEF));
        std::vector<std::string> words{state_->python.string(), state_->runner.string(),
          directory, std::to_string(gpu_), std::to_string(id())};
        std::vector<char*> argv;
        for (auto& word : words) argv.push_back(word.data());
        argv.push_back(nullptr);
        require(posix_spawn(&pid, argv[0], &actions, &attributes, argv.data(), environ));
        cleanup();
      } catch (const std::exception& err) {
        cleanup();
        return {gru, status, int(pid), 0.0, std::string{err.what()}};
      }
      int wait_status = 0;
      bool interrupted = false;
      clock_type::time_point terminated;
      for (;;) {
        auto waited = waitpid(pid, &wait_status, WNOHANG);
        if (waited == pid) break;
        if (waited < 0 && errno == EINTR) continue;
        if (waited < 0) {
          detail = std::strerror(errno);
          ::kill(-pid, SIGKILL);
          status = 125;
          break;
        }
        const auto now = clock_type::now();
        if (!interrupted && (stop_requested || now - begin >= std::chrono::seconds(state_->timeout))) {
          interrupted = true;
          terminated = now;
          status = stop_requested ? 128 + stop_requested : 124;
          detail = stop_requested ? "Cancelled" : "GRU wall timeout";
          ::kill(-pid, SIGTERM);
        }
        if (interrupted && now - terminated >= std::chrono::seconds(2))
          ::kill(-pid, SIGKILL);
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
      }
      if (!interrupted && detail.empty()) {
        status = WIFEXITED(wait_status) ? WEXITSTATUS(wait_status) : 128 + WTERMSIG(wait_status);
        if (status != 0) detail = "Child failed; see worker.log and run.log";
      }
      const double seconds = std::chrono::duration<double>(clock_type::now() - begin).count();
      return {gru, status, int(pid), seconds, detail};
    }};
  }

private:
  int gpu_;
  std::shared_ptr<pool_state> state_;
};

class gru_coordinator : public caf::event_based_actor {
public:
  gru_coordinator(caf::actor_config& cfg, std::shared_ptr<pool_state> state)
    : event_based_actor(cfg), state_(std::move(state)) {
    events_.exceptions(std::ios::badbit | std::ios::failbit);
    events_.open(state_->events_path);
  }

  caf::behavior make_behavior() override {
    return {[this](const std::string& command) -> caf::result<int> {
      if (command != "run" || started_)
        return caf::make_error(caf::sec::runtime_error, "Pool may run only once");
      started_ = true;
      completion_ = make_response_promise<int>();
      for (int device : state_->devices)
        workers_.push_back(spawn<gru_worker, caf::detached>(device, state_));
      active_.resize(workers_.size(), false);
      for (size_t slot = 0; slot < workers_.size(); ++slot) dispatch(slot);
      finish_if_done();
      return completion_;
    }};
  }

  void on_exit() override {
    for (const auto& worker : workers_) send_exit(worker, caf::exit_reason::user_shutdown);
  }

private:
  void event(const std::string& type, size_t slot, const job& item, int status = 0,
             int pid = -1, double seconds = 0, const std::string& detail = "") {
    const auto now = std::chrono::duration_cast<std::chrono::milliseconds>(
      std::chrono::system_clock::now().time_since_epoch()).count();
    events_ << "{\"event\":" << quoted(type) << ",\"unix_ms\":" << now
            << ",\"worker_actor_id\":" << workers_[slot].id()
            << ",\"gpu\":" << state_->devices[slot] << ",\"" SUMMA_POOL_JOB_KIND "\":" << item.gru
            << ",\"case\":" << quoted(item.directory.string()) << ",\"exit_status\":" << status
            << ",\"child_pid\":" << pid << ",\"wall_seconds\":" << seconds
            << ",\"detail\":" << quoted(detail) << "}\n" << std::flush;
    std::cout << "POOL worker=" << workers_[slot].id() << " gpu=" << state_->devices[slot]
              << " " SUMMA_POOL_JOB_KIND "=" << item.gru << " " << type;
    if (type == "finished") std::cout << " exit=" << status << " seconds=" << seconds;
    std::cout << std::endl;
  }

  void dispatch(size_t slot) {
    if (next_ >= state_->jobs.size() || stop_requested) return;
    const job item = state_->jobs[next_++];
    active_[slot] = true;
    event("assigned", slot, item);
    mail(item.gru, item.directory.string()).request(workers_[slot], caf::infinite).then(
      [this, slot, item](int gru, int status, int pid, double seconds, const std::string& detail) {
        if (gru != item.gru) status = 125;
        completed(slot, item, status, pid, seconds, detail);
      },
      [this, slot, item](const caf::error& error) {
        completed(slot, item, 125, -1, 0, caf::to_string(error));
      });
  }

  void completed(size_t slot, const job& item, int status, int pid,
                 double seconds, const std::string& detail) {
    active_[slot] = false;
    state_->results.push_back({item.gru, state_->devices[slot], workers_[slot].id(),
                               status, pid, seconds, detail});
    event("finished", slot, item, status, pid, seconds, detail);
    if (status != 0) ++failures_;
    dispatch(slot);  // Refill this worker immediately; no batch barrier.
    finish_if_done();
  }

  void finish_if_done() {
    if (std::any_of(active_.begin(), active_.end(), [](bool active) { return active; })) return;
    if (next_ != state_->jobs.size() && !stop_requested) return;
    for (const auto& worker : workers_) send_exit(worker, caf::exit_reason::user_shutdown);
    completion_.deliver(stop_requested ? 128 + int(stop_requested) : (failures_ ? 1 : 0));
    quit();
  }

  std::shared_ptr<pool_state> state_;
  std::ofstream events_;
  std::vector<caf::actor> workers_;
  std::vector<bool> active_;
  caf::typed_response_promise<int> completion_;
  size_t next_ = 0;
  int failures_ = 0;
  bool started_ = false;
};

int main(int argc, char** argv) {
  try {
    if (argc != 7) throw std::runtime_error(
      "Usage: summa_gpu_actor_pool JOBS_TSV GPUS PYTHON RUN_JOB_PY TIMEOUT_SECONDS EVENTS_JSONL");
    auto state = std::make_shared<pool_state>();
    state->python = fs::absolute(argv[3]);
    state->runner = fs::absolute(argv[4]);
    state->timeout = number(argv[5], 1);
    state->events_path = fs::absolute(argv[6]);
    std::ifstream jobs(argv[1]);
    if (!jobs) throw std::runtime_error("Cannot read jobs plan");
    std::set<int> unique_grus, unique_devices;
    std::set<fs::path> unique_paths;
    for (std::string line; std::getline(jobs, line);) {
      auto tab = line.find('\t');
      if (tab == std::string::npos || line.find('\t', tab + 1) != std::string::npos)
        throw std::runtime_error("Each job must have GRU<TAB>absolute_case_path");
      int gru = number(line.substr(0, tab), 1);
      fs::path directory = fs::canonical(line.substr(tab + 1));
      if (!fs::is_directory(directory) || !unique_grus.insert(gru).second
          || !unique_paths.insert(directory).second)
        throw std::runtime_error("GRUs and case directories must be unique");
      if (fs::exists(directory / "worker.log"))
        throw std::runtime_error("Case already started; create a fresh run instead");
      state->jobs.push_back({gru, directory});
    }
    std::istringstream devices(argv[2]);
    for (std::string part; std::getline(devices, part, ',');) {
      int device = number(part, 0);
      if (!unique_devices.insert(device).second) throw std::runtime_error("Duplicate GPU");
      state->devices.push_back(device);
    }
    if (state->jobs.empty() || state->devices.empty()) throw std::runtime_error("Empty job or GPU list");
    if (state->devices.size() > state->jobs.size())
      throw std::runtime_error("Specify no more workers/GPUs than GRUs");
    if (fs::exists(state->events_path)) throw std::runtime_error("Events log already exists");
    struct sigaction action{};
    action.sa_handler = request_stop;
    sigemptyset(&action.sa_mask);
    sigaction(SIGINT, &action, nullptr);
    sigaction(SIGTERM, &action, nullptr);
    caf::core::init_global_meta_objects();
    caf::actor_system_config config;
    config.set("caf.scheduler.max-threads", 2);
    caf::actor_system system{config};
    auto coordinator = system.spawn<gru_coordinator>(state);
    int status = 1;
    {
      caf::scoped_actor caller{system};
      caller->mail(std::string{"run"}).request(coordinator, caf::infinite).receive(
        [&](int result) { status = result; },
        [&](const caf::error& error) { std::cerr << caf::to_string(error) << std::endl; });
    }
    system.await_all_actors_done();
    std::cout << "POOL completed=" << state->results.size() << "/" << state->jobs.size()
              << " exit=" << status << std::endl;
    return status;
  } catch (const std::exception& error) {
    std::cerr << "POOL ERROR: " << error.what() << std::endl;
    return 1;
  }
}
