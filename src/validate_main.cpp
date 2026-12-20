// nestra_validate input.json output.json  -> prints JSON verdict, exit code 0 if valid, 1 otherwise.
#include <chrono>
#include <cstdio>
#ifdef __linux__
#include <sys/resource.h>
#endif
#include "validator.hpp"

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: nestra_validate input.json output.json\n"); return 2; }
    auto t0 = std::chrono::steady_clock::now();
    try {
#ifdef __linux__
        if (const char* value = std::getenv("NESTRA_WORKER_MEMORY_MB")) {
            char* end;
            const auto mb = std::strtoul(value, &end, 10);
            if (end == value || *end || mb < 64 || mb > 2048) return 2;
            const rlim_t bytes = mb * 1024ull * 1024ull;
            const rlimit limit{bytes, bytes}, core{0, 0};
            if (setrlimit(RLIMIT_AS, &limit) || setrlimit(RLIMIT_CORE, &core)) return 2;
        }
#endif
        nestra::Instance in = nestra::loadInstance(argv[1]);
        std::string text = nestra::readFile(argv[2]);
        nestra::Validator v(in);
        nestra::ValidationResult r = v.validateText(text);
        r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("%s\n", nestra::resultToJson(r).c_str());
        return r.valid ? 0 : 1;
    } catch (const std::exception& e) {
        std::printf("{\"valid\": false, \"n\": 0, \"errors\": [\"%s\"]}\n", e.what());
        return 1;
    }
}
