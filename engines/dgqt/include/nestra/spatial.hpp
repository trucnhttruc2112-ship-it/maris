#pragma once

#include "nestra/types.hpp"

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace nestra {

// Conservative 2D spatial hash grid for fast broad-phase collision queries.
class SpatialGrid {
public:
    explicit SpatialGrid(double cell_size = 150.0, double margin = 1.1);

    void reset(double cell_size = 150.0, double margin = 1.1);
    void insert(int piece_idx, const BBox& bbox);
    void remove(int piece_idx, const BBox& bbox);
    void update(int piece_idx, const BBox& old_bbox, const BBox& new_bbox);

    // Collect candidate piece indices whose expanded bbox may overlap `bbox`.
    // Deduplicates using an internal generation stamp vector.
    void query(const BBox& bbox, double query_margin, std::vector<int>& out_indices) const;

    // Convenience: test if `cand` violates clearance against any active piece in `placed`.
    bool has_collision(const TransformedPiece& cand,
                       const std::vector<TransformedPiece>& placed,
                       const std::vector<uint8_t>& active,
                       double clearance,
                       int ignore_idx = -1) const;

    bool has_collision_all(const TransformedPiece& cand,
                           const std::vector<TransformedPiece>& placed,
                           double clearance,
                           int ignore_idx = -1) const;

    // Also finds the maximum x overlap push or checks collision and returns first colliding index (-1 if none).
    int first_collision(const TransformedPiece& cand,
                        const std::vector<TransformedPiece>& placed,
                        const std::vector<uint8_t>& active,
                        double clearance,
                        int ignore_idx = -1) const;

private:
    static int64_t pack_key(int cx, int cy) {
        return (static_cast<int64_t>(cx) << 32) ^ static_cast<uint32_t>(cy);
    }

    double cell_size_ = 150.0;
    double inv_cell_ = 1.0 / 150.0;
    double margin_ = 1.1;
    std::unordered_map<int64_t, std::vector<int>> cells_;
    mutable std::vector<uint32_t> stamp_;
    mutable uint32_t current_stamp_ = 0;
    mutable std::vector<int> query_buf_;
};

} // namespace nestra
