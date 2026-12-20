#include <cerrno>
#include <csignal>
#include <cstdlib>
#include <fcntl.h>
#include <sys/prctl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include <chrono>
#include <filesystem>
#include <iostream>
#include <thread>
#include "it_limit.hpp"
#include "validator.hpp"

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
using namespace std::chrono_literals;

static volatile std::sig_atomic_t stopping = 0;
static void stop(int) { stopping = 1; }

static rlim_t limit(const char* key, unsigned fallback, unsigned low, unsigned high) {
    if (const char* value = std::getenv(key)) {
        char* end;
        unsigned long n = std::strtoul(value, &end, 10);
        if (end != value && !*end && n >= low && n <= high) return n * 1024ull * 1024ull;
        throw std::runtime_error(std::string("invalid resource limit ") + key);
    }
    return fallback * 1024ull * 1024ull;
}

struct Process {
    const char* status;
    int code;
};

template<class Progress>
static Process run(const fs::path& exe, const fs::path& cwd, std::vector<std::string> args,
                   Clock::time_point end, rlim_t memory, rlim_t bytes, bool observeStop, Progress progress) {
    if (Clock::now() >= end || (observeStop && stopping)) return {"skipped", 0};
    args.insert(args.begin(), exe.string());
    std::vector<char*> argv;
    for (auto& arg : args) argv.push_back(arg.data());
    argv.push_back(nullptr);
    const pid_t parent = ::getpid();
    const pid_t pid = ::fork();
    if (pid < 0) return {"launch_error", errno};
    if (pid == 0) {
        if (::prctl(PR_SET_PDEATHSIG, SIGKILL) || ::getppid() != parent ||
            ::setpgid(0, 0) || ::chdir(cwd.c_str())) _exit(125);
        const rlimit addr{memory, memory}, file{bytes, bytes}, core{0, 0};
        if (::setrlimit(RLIMIT_AS, &addr) || ::setrlimit(RLIMIT_FSIZE, &file) ||
            ::setrlimit(RLIMIT_CORE, &core)) _exit(125);
        const int quiet = ::open("/dev/null", O_RDWR);
        if (quiet < 0 || ::dup2(quiet, 0) < 0 || ::dup2(quiet, 1) < 0 || ::dup2(quiet, 2) < 0) _exit(125);
        if (quiet > 2) ::close(quiet);
        ::execv(exe.c_str(), argv.data());
        _exit(127);
    }
    ::setpgid(pid, pid); // Establish the group from either side of fork.
    const char* interrupted = nullptr;
    for (;;) {
        siginfo_t info{};
        if (::waitid(P_PID, pid, &info, WEXITED | WNOHANG | WNOWAIT) < 0) {
            if (errno == EINTR) continue;
            interrupted = "wait_error";
            break;
        }
        if (info.si_pid) break;
        if (observeStop && stopping) { interrupted = "cancelled"; break; }
        if (Clock::now() >= end) { interrupted = "timeout"; break; }
        progress();
        std::this_thread::sleep_until(std::min(end, Clock::now() + 25ms));
    }
    // Keep the leader unreaped until its process group is terminated.
    ::kill(-pid, SIGKILL);
    ::kill(pid, SIGKILL);
    int status = 0;
    pid_t waited;
    do { waited = ::waitpid(pid, &status, 0); } while (waited < 0 && errno == EINTR);
    if (interrupted) return {interrupted, 0};
    if (waited != pid) return {"wait_error", errno};
    if (WIFSIGNALED(status)) return {WTERMSIG(status) == SIGXFSZ ? "output_limit" : "worker_signal", WTERMSIG(status)};
    const int code = WEXITSTATUS(status);
    return {code == 0 ? "ok" : code >= 125 ? "launch_error" : "failed", code};
}

struct Scratch {
    fs::path path;
    explicit Scratch(const fs::path& directory) {
        std::string pattern = (directory / ".nestra-XXXXXX").string();
        if (!::mkdtemp(pattern.data())) throw std::runtime_error("cannot create working directory");
        path = pattern.c_str();
    }
    ~Scratch() { std::error_code error; fs::remove_all(path, error); }
};

static int score(const char* file) {
    const auto input = nestra::loadInstance("input.json");
    const auto result = nestra::Validator(input).validateText(nestra::readFile(file));
    if (!result.valid) return 1;
    std::ofstream out("score.txt");
    out << result.n << '\n';
    out.close();
    return out ? 0 : 2;
}

int main(int argc, char** argv) {
    const auto start = Clock::now();
    try {
        if (argc == 3 && std::string_view(argv[1]) == "--score") return score(argv[2]);
        if (argc < 3 || argc % 2 == 0) throw std::runtime_error(
            "usage: nestra_ultimate input.json output.json [--time 100] [--engine dgqt|hkt|it|portfolio]");
        std::signal(SIGTERM, stop);
        std::signal(SIGINT, stop);
        std::signal(SIGPIPE, SIG_IGN);
        double seconds = 100;
        std::string selected;
        for (int i = 3; i < argc; i += 2) {
            const std::string option = argv[i], value = argv[i + 1];
            if (option == "--time") {
                std::size_t used = 0;
                seconds = std::stod(value, &used);
                if (used != value.size() || !std::isfinite(seconds) || seconds < 1 || seconds > 118)
                    throw std::runtime_error("--time must be between 1 and 118 seconds");
            } else if (option == "--engine" &&
                       (value == "dgqt" || value == "hkt" || value == "it" || value == "portfolio")) {
                selected = value;
            } else throw std::runtime_error("unknown option");
        }
        const auto offset = [&](double s) { return start + std::chrono::milliseconds(static_cast<int>(s * 1000)); };
        const auto deadline = offset(seconds);
        const auto memory = limit("NESTRA_WORKER_MEMORY_MB", 320, 64, 2048);
        const auto bytes = limit("NESTRA_OUTPUT_MB", 4, 1, 16);
        const auto input = fs::absolute(argv[1]), output = fs::absolute(argv[2]);
        if (fs::exists(output) && fs::equivalent(input, output)) throw std::runtime_error("input equals output");
        if (fs::file_size(input) > 1024 * 1024) throw std::runtime_error("input exceeds 1 MiB");
        const auto in = nestra::loadInstance(input.string());
        if (!(in.setArea > 0) || in.types.empty()) throw std::runtime_error("invalid input geometry");
        const auto self = fs::read_symlink("/proc/self/exe");
        Scratch temp(output.parent_path());
        fs::copy_file(input, temp.path / "input.json");
        std::ofstream empty(temp.path / "empty.json");
        empty << "{\"placements\":[]}\n";
        empty.close();
        if (!empty) throw std::runtime_error("cannot write initial incumbent");
        fs::rename(temp.path / "empty.json", output);

        const double upper = std::floor((in.L + 2 * nestra::EPS) * (in.W + 2 * nestra::EPS) / in.setArea + 1e-8);
        const bool large = upper * in.piecesPerSet > 3000;
        const bool safeIT = nestra::itCapacity(upper, in.piecesPerSet) != 0;
        bool circles = true, exact = false;
        for (const auto& type : in.types) {
            circles &= type.circle;
            double width = 2 * type.r, height = width;
            if (!type.circle) {
                const auto x = std::minmax_element(type.v.begin(), type.v.end(), [](auto a, auto b) { return a.x < b.x; });
                const auto y = std::minmax_element(type.v.begin(), type.v.end(), [](auto a, auto b) { return a.y < b.y; });
                width = x.second->x - x.first->x; height = y.second->y - y.first->y;
            }
            for (const double extent : {width, height})
                exact |= std::abs(extent - in.L) < 1e-5 || std::abs(extent - in.W) < 1e-5;
        }
        long long best = 0;
        bool scored = false;
        std::string winner = "none";
        const auto workEnd = offset(seconds - std::min(seconds * .32, large ? 8.0 : 1.5));
        auto telemetry = [&](const char* event, const std::string& strategy) {
            std::cerr << "{\"event\":\"" << event << "\",\"strategy\":\"" << strategy
                      << "\",\"elapsed_sec\":" << std::chrono::duration<double>(Clock::now()-start).count()
                      << ",\"best_n\":" << best << ",\"best_wa\":" << in.L * in.W - best * in.setArea
                      << ",\"utilization\":" << best * in.setArea / (in.L * in.W) << "}\n";
        };
        auto attempt = [&](const std::string& engine, const char* file, Clock::time_point end) {
            const double left = std::chrono::duration<double>(end - Clock::now()).count();
            if (stopping || left < .35 || best >= upper) return;
            fs::remove(temp.path / "candidate.json");
            fs::remove(temp.path / "checkpoint.json");
            const double exitMargin = std::min(left * .30, large ? 3.0 : .8);
            std::vector<std::string> args{"input.json", "candidate.json", "--time", std::to_string(left - exitMargin)};
            if (engine != "hkt") args.insert(args.end(), {"--threads", "1"});
            if (engine == "dgqt") args.insert(args.end(), {"--checkpoint", "checkpoint.json"});
            telemetry("start", engine);
            auto next = Clock::now() + 500ms;
            const auto worker = run(self.parent_path() / file, temp.path, args, end, memory, bytes, true, [&] {
                if (Clock::now() >= next) { telemetry("progress", engine); next = Clock::now() + 500ms; }
            });
            bool valid = false;
            auto scoreEnd = deadline - 75ms;
            if (stopping) scoreEnd = std::min(scoreEnd, Clock::now() + 650ms);
            // Prefer final output, then recover an atomically written DGQT checkpoint if needed.
            for (const char* name : {"candidate.json", "checkpoint.json"}) {
                const auto path = temp.path / name;
                if (!fs::exists(path) || fs::file_size(path) > bytes) continue;
                fs::remove(temp.path / "score.txt");
                const auto checked = run(self, temp.path, {"--score", name}, scoreEnd, memory, bytes, false, [] {});
                if (checked.code || std::string_view(checked.status) != "ok") continue;
                long long observed;
                std::ifstream verdict(temp.path / "score.txt");
                if (!(verdict >> observed)) continue;
                scored = valid = true;
                if (observed > best) {
                    fs::rename(path, output);
                    best = observed;
                    winner = engine;
                    telemetry("improvement", engine);
                }
                if (observed > 0) break;
            }
            std::cerr << "{\"event\":\"engine\",\"engine\":\"" << engine << "\",\"status\":\""
                      << worker.status << "\",\"code\":" << worker.code << ",\"valid\":" << (valid ? "true" : "false") << "}\n";
        };
        constexpr auto dgqt = "dgqt_orig", hkt = "hkt_orig", it = "it_safe";
        if (selected == "dgqt" || ((selected.empty() || selected == "portfolio") && (large || circles || exact))) {
            attempt("dgqt", dgqt, workEnd);
        } else if (selected == "hkt") {
            if (!large) attempt("hkt", hkt, workEnd);
        } else if (selected == "it") {
            if (safeIT) attempt("it", it, workEnd);
        } else if (selected.empty()) {
            attempt("hkt", hkt, std::min(workEnd, offset(seconds * .78)));
            if (!best) attempt("dgqt", dgqt, std::min(workEnd, offset(seconds * .92)));
            if (!best && safeIT) attempt("it", it, workEnd);
        } else {
            attempt("dgqt", dgqt, std::min(workEnd, offset(seconds * .12)));
            attempt("hkt", hkt, std::min(workEnd, Clock::now() + std::chrono::milliseconds(static_cast<int>(seconds * 240))));
            if (safeIT) attempt("it", it, std::min(workEnd, offset(seconds * .87)));
            if (best < upper) attempt("dgqt", dgqt, workEnd);
        }
        telemetry("done", winner);
        return scored || upper < 1 || stopping ? 0 : 3;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
