#include "nestra/spatial.hpp"

#include "nestra/geometry.hpp"

#include <cmath>

namespace nestra {

SpatialGrid::SpatialGrid(double cell_size, double margin) {
    reset(cell_size, margin);
}

void SpatialGrid::reset(double cell_size, double margin) {
    cell_size_ = (cell_size > 2.0) ? cell_size : 100.0;
    inv_cell_ = 1.0 / cell_size_;
    margin_ = margin;
    cells_.clear();
    stamp_.clear();
    current_stamp_ = 0;
    query_buf_.clear();
}

void SpatialGrid::insert(int piece_idx, const BBox& bbox) {
    const int min_cx = static_cast<int>(std::floor((bbox.min_x - margin_) * inv_cell_));
    const int max_cx = static_cast<int>(std::floor((bbox.max_x + margin_) * inv_cell_));
    const int min_cy = static_cast<int>(std::floor((bbox.min_y - margin_) * inv_cell_));
    const int max_cy = static_cast<int>(std::floor((bbox.max_y + margin_) * inv_cell_));

    for (int cy = min_cy; cy <= max_cy; ++cy) {
        for (int cx = min_cx; cx <= max_cx; ++cx) {
            cells_[pack_key(cx, cy)].push_back(piece_idx);
        }
    }
}

void SpatialGrid::remove(int piece_idx, const BBox& bbox) {
    const int min_cx = static_cast<int>(std::floor((bbox.min_x - margin_) * inv_cell_));
    const int max_cx = static_cast<int>(std::floor((bbox.max_x + margin_) * inv_cell_));
    const int min_cy = static_cast<int>(std::floor((bbox.min_y - margin_) * inv_cell_));
    const int max_cy = static_cast<int>(std::floor((bbox.max_y + margin_) * inv_cell_));

    for (int cy = min_cy; cy <= max_cy; ++cy) {
        for (int cx = min_cx; cx <= max_cx; ++cx) {
            auto it = cells_.find(pack_key(cx, cy));
            if (it == cells_.end()) continue;
            auto& vec = it->second;
            for (size_t i = 0; i < vec.size(); ++i) {
                if (vec[i] == piece_idx) {
                    vec[i] = vec.back();
                    vec.pop_back();
                    break;
                }
            }
        }
    }
}

void SpatialGrid::update(int piece_idx, const BBox& old_bbox, const BBox& new_bbox) {
    remove(piece_idx, old_bbox);
    insert(piece_idx, new_bbox);
}

void SpatialGrid::query(const BBox& bbox, double query_margin, std::vector<int>& out_indices) const {
    out_indices.clear();
    const double m = (query_margin > margin_) ? (query_margin - margin_) : 0.0;
    const int min_cx = static_cast<int>(std::floor((bbox.min_x - m) * inv_cell_));
    const int max_cx = static_cast<int>(std::floor((bbox.max_x + m) * inv_cell_));
    const int min_cy = static_cast<int>(std::floor((bbox.min_y - m) * inv_cell_));
    const int max_cy = static_cast<int>(std::floor((bbox.max_y + m) * inv_cell_));

    if (++current_stamp_ == 0) {
        std::fill(stamp_.begin(), stamp_.end(), 0u);
        current_stamp_ = 1;
    }

    for (int cy = min_cy; cy <= max_cy; ++cy) {
        for (int cx = min_cx; cx <= max_cx; ++cx) {
            auto it = cells_.find(pack_key(cx, cy));
            if (it == cells_.end()) continue;
            for (int idx : it->second) {
                if (idx < 0) continue;
                if (static_cast<size_t>(idx) >= stamp_.size()) {
                    stamp_.resize(static_cast<size_t>(idx) + 64, 0u);
                }
                if (stamp_[idx] != current_stamp_) {
                    stamp_[idx] = current_stamp_;
                    out_indices.push_back(idx);
                }
            }
        }
    }
}

int SpatialGrid::first_collision(const TransformedPiece& cand,
                                 const std::vector<TransformedPiece>& placed,
                                 const std::vector<uint8_t>& active,
                                 double clearance,
                                 int ignore_idx) const {
    query(cand.bbox, clearance, query_buf_);
    for (int idx : query_buf_) {
        if (idx == ignore_idx) continue;
        if (idx < 0 || static_cast<size_t>(idx) >= placed.size()) continue;
        if (!active[idx]) continue;
        if (pieces_violate_clearance(cand, placed[idx], clearance)) {
            return idx;
        }
    }
    return -1;
}

bool SpatialGrid::has_collision(const TransformedPiece& cand,
                                const std::vector<TransformedPiece>& placed,
                                const std::vector<uint8_t>& active,
                                double clearance,
                                int ignore_idx) const {
    return first_collision(cand, placed, active, clearance, ignore_idx) != -1;
}

bool SpatialGrid::has_collision_all(const TransformedPiece& cand,
                                    const std::vector<TransformedPiece>& placed,
                                    double clearance,
                                    int ignore_idx) const {
    query(cand.bbox, clearance, query_buf_);
    for (int idx : query_buf_) {
        if (idx == ignore_idx) continue;
        if (idx < 0 || static_cast<size_t>(idx) >= placed.size()) continue;
        if (pieces_violate_clearance(cand, placed[idx], clearance)) {
            return true;
        }
    }
    return false;
}

} // namespace nestra
