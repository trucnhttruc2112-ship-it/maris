#pragma once
#include <cmath>
#include <cstddef>

namespace nestra {

// GLS holds one dense float matrix per worker. Production uses one worker.
inline std::size_t itCapacity(double sets, std::size_t piecesPerSet) {
    constexpr std::size_t maxCapacity = 4096; // 64 MiB per matrix
    if (!std::isfinite(sets) || sets < 0 || piecesPerSet == 0 ||
        piecesPerSet > (maxCapacity - 64) / 2 ||
        sets > static_cast<double>((maxCapacity - 64) / piecesPerSet - 2)) {
        return 0;
    }
    return (static_cast<std::size_t>(sets) + 2) * piecesPerSet + 64;
}

}
