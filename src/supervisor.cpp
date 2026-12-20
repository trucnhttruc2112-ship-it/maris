#define NOMINMAX
#include <windows.h>
#include <chrono>
#include <filesystem>
#include <iostream>
#include <limits>
#include "it_limit.hpp"
#include "validator.hpp"

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
using Time = Clock::time_point;

struct Handle {
    HANDLE value;
    explicit Handle(HANDLE handle) : value(handle) {}
    Handle(const Handle&) = delete;
    ~Handle() { if (value && value != INVALID_HANDLE_VALUE) CloseHandle(value); }
};

struct ProcessResult {
    const char* status;
    DWORD code;
};

static ProcessResult run(const fs::path& exe, const fs::path& cwd,
                         const std::wstring& args, Time deadline) {
    if (Clock::now() >= deadline) return {"timeout", 0};
    Handle job(CreateJobObjectW(nullptr, nullptr));
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags =
        JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE | JOB_OBJECT_LIMIT_PROCESS_MEMORY;
    limits.ProcessMemoryLimit = 1536ull * 1024 * 1024;
    if (!job.value || !SetInformationJobObject(job.value, JobObjectExtendedLimitInformation,
                                                &limits, sizeof limits)) return {"launch_error", GetLastError()};
    SECURITY_ATTRIBUTES security{sizeof security, nullptr, TRUE};
    Handle quiet(CreateFileW(L"NUL", GENERIC_READ | GENERIC_WRITE,
                              FILE_SHARE_READ | FILE_SHARE_WRITE, &security, OPEN_EXISTING, 0, nullptr));
    if (quiet.value == INVALID_HANDLE_VALUE) return {"launch_error", GetLastError()};
    STARTUPINFOW startup{};
    startup.cb = sizeof startup;
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = startup.hStdOutput = startup.hStdError = quiet.value;
    PROCESS_INFORMATION child{};
    std::wstring command = L"\"" + exe.wstring() + L"\" " + args;
    if (!CreateProcessW(exe.c_str(), command.data(), nullptr, nullptr, TRUE,
                        CREATE_SUSPENDED | CREATE_NO_WINDOW, nullptr, cwd.c_str(), &startup, &child))
        return {"launch_error", GetLastError()};
    Handle process(child.hProcess), thread(child.hThread);
    if (!AssignProcessToJobObject(job.value, process.value) || ResumeThread(thread.value) == DWORD(-1)) {
        DWORD code = GetLastError();
        TerminateProcess(process.value, 1);
        return {"launch_error", code};
    }
    DWORD waited;
    do {
        const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(deadline - Clock::now()).count();
        waited = WaitForSingleObject(process.value, static_cast<DWORD>(std::clamp(ms, 0LL, 100LL)));
    } while (waited == WAIT_TIMEOUT && Clock::now() < deadline);
    if (waited == WAIT_TIMEOUT) {
        TerminateJobObject(job.value, 1);
        WaitForSingleObject(process.value, 100);
        return {"timeout", 0};
    }
    DWORD code = 0;
    if (waited != WAIT_OBJECT_0 || !GetExitCodeProcess(process.value, &code))
        return {"wait_error", GetLastError()};
    return {code == 0 ? "ok" : "failed", code};
}

struct Scratch {
    fs::path path;
    explicit Scratch(const fs::path& parent) {
        const auto pid = std::to_wstring(GetCurrentProcessId());
        for (unsigned i = 0; i < 100; ++i) {
            path = parent / (L".nestra-" + pid + L"-" + std::to_wstring(i));
            if (fs::create_directory(path)) return;
        }
        throw std::runtime_error("cannot create working directory");
    }
    ~Scratch() {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
};

static void publish(const fs::path& candidate, const fs::path& output) {
    if (!MoveFileExW(candidate.c_str(), output.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH))
        throw std::runtime_error("cannot publish validated output (Win32 " + std::to_string(GetLastError()) + ")");
}

static int score(const fs::path& file) {
    const auto instance = nestra::loadInstance("input.json");
    auto result = nestra::Validator(instance).validateText(nestra::readFile(file.string()));
    if (!result.valid) return 1;
    std::ofstream verdict("score.txt", std::ios::trunc);
    verdict << result.n << '\n';
    verdict.close();
    return verdict ? 0 : 2;
}

int wmain(int argc, wchar_t** argv) {
    const auto start = Clock::now();
    try {
        if (argc == 3 && std::wstring(argv[1]) == L"--score") return score(argv[2]);
        if (argc < 3 || argc % 2 == 0) {
            std::cerr << "usage: nestra_ultimate input.json output.json [--time 100] [--engine dgqt|hkt|it|portfolio]\n";
            return 2;
        }
        double seconds = 100;
        std::wstring selected;
        for (int i = 3; i < argc; i += 2) {
            const std::wstring option = argv[i];
            if (option == L"--time") {
                const std::wstring value = argv[i + 1];
                std::size_t used = 0;
                seconds = std::stod(value, &used);
                if (used != value.size() || !std::isfinite(seconds) || seconds < 1 || seconds > 118)
                    throw std::runtime_error("--time must be between 1 and 118 seconds");
            } else if (option == L"--engine") {
                selected = argv[i + 1];
                if (selected != L"dgqt" && selected != L"hkt" && selected != L"it" && selected != L"portfolio")
                    throw std::runtime_error("unknown engine");
            } else throw std::runtime_error("unknown option");
        }
        const auto deadline = start + std::chrono::milliseconds(static_cast<int>(seconds * 1000));
        const auto output = fs::absolute(argv[2]);
        if (fs::exists(output) && fs::equivalent(argv[1], output))
            throw std::runtime_error("input and output must be distinct files");
        std::ifstream input{fs::path(argv[1]), std::ios::binary};
        if (!input) throw std::runtime_error("cannot open input");
        std::string bytes((std::istreambuf_iterator<char>(input)), {});
        const auto in = nestra::parseInstanceText(bytes);
        wchar_t module[32768];
        DWORD length = GetModuleFileNameW(nullptr, module, 32768);
        if (!length || length == 32768) throw std::runtime_error("cannot resolve solver path");
        const fs::path self(std::wstring(module, length));
        const auto bin = self.parent_path();
        Scratch temp(output.parent_path());
        std::ofstream staged(temp.path / "input.json", std::ios::binary);
        staged << bytes;
        staged.close();
        if (!staged) throw std::runtime_error("cannot stage input");
        std::ofstream empty(temp.path / "empty.json");
        empty << "{\"placements\":[]}\n";
        empty.close();
        if (!empty) throw std::runtime_error("cannot write initial incumbent");
        publish(temp.path / "empty.json", output);

        long long best = 0;
        std::wstring winner = L"empty";
        const double upper = std::floor(((in.L + 2 * nestra::EPS) * (in.W + 2 * nestra::EPS)) /
                                        in.setArea + 1e-8);
        if (!(upper >= 1)) return 0;
        const double inventory = upper * in.piecesPerSet;
        const bool large = inventory > 3000;
        const bool safeIT = nestra::itCapacity(upper, in.piecesPerSet) != 0;
        bool circles = true;
        bool exact = false;
        for (const auto& type : in.types) {
            circles &= type.circle;
            double minX = type.circle ? -type.r : type.v.front().x;
            double maxX = -minX;
            double minY = type.circle ? -type.r : type.v.front().y;
            double maxY = -minY;
            if (!type.circle) {
                maxX = minX;
                maxY = minY;
            }
            for (const auto& p : type.v) {
                minX = std::min(minX, p.x); maxX = std::max(maxX, p.x);
                minY = std::min(minY, p.y); maxY = std::max(maxY, p.y);
            }
            for (double extent : {maxX - minX, maxY - minY})
                exact |= std::abs(extent - in.L) < 1e-5 || std::abs(extent - in.W) < 1e-5;
        }
        const double reserve = std::min(seconds * 0.32, large ? 16.0 : 1.5);
        const auto workEnd = deadline - std::chrono::milliseconds(static_cast<int>(reserve * 1000));
        auto attempt = [&](const std::wstring& engine, const wchar_t* file, Time end) {
            const double left = std::chrono::duration<double>(end - Clock::now()).count();
            if (left < 0.35 || best >= upper) return;
            fs::remove(temp.path / "candidate.json");
            fs::remove(temp.path / "checkpoint.json");
            const double exitMargin = std::min(left * 0.30, large ? 8.0 : 0.8);
            std::wstring args = L"input.json candidate.json --time " + std::to_wstring(left - exitMargin);
            if (engine != L"hkt") args += L" --threads 1";
            if (engine == L"dgqt") args += L" --checkpoint checkpoint.json";
            const auto proc = run(bin / file, temp.path, args, end);
            bool valid = false;
            long long observed = 0;
            for (const wchar_t* candidate : {L"candidate.json", L"checkpoint.json"}) {
                const auto path = temp.path / candidate;
                if (!fs::exists(path)) continue;
                if (valid) break; // DGQT's final output supersedes its checkpoint
                fs::remove(temp.path / "score.txt");
                const auto checked = run(self, temp.path, std::wstring(L"--score ") + candidate,
                                         deadline - std::chrono::milliseconds(180));
                if (checked.code != 0 || std::string_view(checked.status) != "ok") {
                    std::wcerr << L"validation=" << engine << L" " << checked.status << L" code=" << checked.code << L'\n';
                    continue;
                }
                std::ifstream verdict(temp.path / "score.txt");
                if (!(verdict >> observed)) continue;
                valid = true;
                if (observed > best) {
                    publish(path, output);
                    best = observed;
                    winner = engine;
                }
            }
            std::wcerr << L"engine=" << engine << L" status=" << proc.status << L" code=" << proc.code
                       << L" valid=" << valid << L" sets=" << observed << L'\n';
        };
        const auto offset = [&](double sec) {
            return start + std::chrono::milliseconds(static_cast<int>(sec * 1000));
        };
        if (selected == L"dgqt" || ((selected.empty() || selected == L"portfolio") && (large || circles || exact))) {
            attempt(L"dgqt", L"dgqt_orig.exe", workEnd);
        } else if (selected == L"hkt") {
            if (!large) attempt(L"hkt", L"hkt_orig.exe", workEnd);
        } else if (selected == L"it") {
            if (safeIT) attempt(L"it", L"it_safe.exe", workEnd);
        } else if (selected.empty()) {
            attempt(L"hkt", L"hkt_orig.exe", std::min(workEnd, offset(seconds * 0.78)));
            if (best == 0) attempt(L"dgqt", L"dgqt_orig.exe", std::min(workEnd, offset(seconds * 0.92)));
            if (best == 0 && safeIT) attempt(L"it", L"it_safe.exe", workEnd);
        } else {
            attempt(L"dgqt", L"dgqt_orig.exe", std::min(workEnd, offset(seconds * 0.12)));
            const auto hktEnd = std::min(workEnd, Clock::now() +
                std::chrono::milliseconds(static_cast<int>(seconds * 240)));
            attempt(L"hkt", L"hkt_orig.exe", hktEnd);
            if (safeIT) attempt(L"it", L"it_safe.exe", offset(seconds * 0.87));
            if (best < upper) attempt(L"dgqt", L"dgqt_orig.exe", workEnd);
        }
        std::wcerr << L"winner=" << winner << L" sets=" << best << L'\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
