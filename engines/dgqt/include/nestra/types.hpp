#pragma once

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace nestra {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kOfficialGap = 1.0;
constexpr double kOfficialEps = 1e-6;
constexpr double kWaTieEps = 0.01;

struct Point {
    double x = 0.0;
    double y = 0.0;

    Point() = default;
    Point(double x_, double y_) : x(x_), y(y_) {}

    Point operator+(const Point& o) const { return {x + o.x, y + o.y}; }
    Point operator-(const Point& o) const { return {x - o.x, y - o.y}; }
    Point operator*(double s) const { return {x * s, y * s}; }
};

struct BBox {
    double min_x = 0.0;
    double min_y = 0.0;
    double max_x = 0.0;
    double max_y = 0.0;

    double width() const { return max_x - min_x; }
    double height() const { return max_y - min_y; }
    double area() const { return width() * height(); }

    bool intersects_expanded(const BBox& o, double margin) const {
        return !(max_x + margin < o.min_x || o.max_x + margin < min_x ||
                 max_y + margin < o.min_y || o.max_y + margin < min_y);
    }

    bool inside(double L, double W, double eps = 0.0) const {
        return min_x >= -eps && min_y >= -eps && max_x <= L + eps && max_y <= W + eps;
    }
};

struct RotatedVariant {
    double angle_rad = 0.0;
    // Vertices rotated around origin (0, 0) by angle_rad, shifted so bbox min_x = 0, min_y = 0.
    // To place this variant with its bbox min corner at (bx, by):
    //   tx = bx + shift_x, ty = by + shift_y
    //   so world_vert[i] = Rot(angle) * original_vert[i] + (tx, ty)
    std::vector<Point> verts;
    std::vector<BBox> edge_boxes;
    double width = 0.0;
    double height = 0.0;
    double shift_x = 0.0;
    double shift_y = 0.0;
    // Local centroid of shifted variant
    Point local_centroid;
    // Relative anchor points (corners, bottom-most, top-most, left-most, right-most)
    double right_at_y_mid = 0.0;
};

struct PieceType {
    int index = 0;
    std::string id;
    int quantity = 1;
    bool is_circle = false;
    double radius = 0.0; // integer >= 1 in input for circles

    // Original vertices in exact input order (CCW, simple)
    std::vector<Point> vertices;

    // Precomputed geometric features
    double area = 0.0;
    Point centroid;          // shoelace centroid (for polygons) or (0,0) for circles
    Point vertex_mean;       // arithmetic mean of vertices
    double circumradius = 0.0;
    double perimeter = 0.0;
    BBox orig_bbox;

    std::vector<Point> hull;
    double hull_area = 0.0;
    double concavity_ratio = 1.0; // area / hull_area
    double min_bbox_angle = 0.0;  // angle (rad) minimizing bbox area
    double mbb_major = 0.0;
    double mbb_minor = 0.0;
    double aspect_ratio = 1.0;
    double dom_edge_angle = 0.0;  // longest edge angle
    bool rot_sym_180 = false;
    bool rot_sym_90 = false;

    // Precomputed candidate angles (rad, normalized to [0, 2pi))
    std::vector<double> base_angles;     // fast set (e.g. 0, 90, 180, 270 or mbb)
    std::vector<double> smart_angles;    // adaptive set (dominant edges + mbb + coarse grid)
    std::vector<RotatedVariant> variants;
};

struct Instance {
    double L = 6000.0;
    double W = 1500.0;
    std::vector<PieceType> pieces;
    double set_area = 0.0;
    int total_pieces_per_set = 0;
    int n_upper = 0;                 // Raw area upper bound floor(L*W / A_set)
    int proven_upper_bound = 0;      // Strongest mathematically proven valid upper bound
    std::string upper_bound_method = "area";

    double fabric_area() const { return L * W; }
};

struct Placement {
    int piece_type_idx = -1;
    int set_id = 1;
    double angle_rad = 0.0;
    double tx = 0.0; // Translation applied AFTER Rot(angle_rad) around (0, 0)
    double ty = 0.0;
    // For circles: center is (tx, ty)
};

struct TransformedPiece {
    int piece_type_idx = -1;
    int placement_idx = -1;
    bool is_circle = false;
    double radius = 0.0;
    Point center;                // circle center
    std::vector<Point> verts;    // world coordinates
    std::vector<BBox> edge_boxes;
    BBox bbox;
};

struct Solution {
    std::vector<Placement> placements;
    int num_sets = 0;
    double waste_area = 0.0;
    double utilization = 0.0;
    double runtime_sec = 0.0;
    bool valid = true;
    std::string strategy = "init";
};

struct Violation {
    std::string code;
    std::string message;
    int placement_a = -1;
    int placement_b = -1;
    int set_id = -1;
    std::string piece_id;
    double value = 0.0;
};

struct ValidationResult {
    bool valid = false;
    int num_sets = 0;
    double waste_area = 0.0;
    double utilization = 0.0;
    int placement_count = 0;
    std::vector<Violation> violations;
};

enum class SolverMode {
    Fast,
    Balanced,
    Competition,
    Custom
};

struct SolverConfig {
    SolverMode mode = SolverMode::Competition;
    double time_limit_sec = 110.0;
    double clearance = 1.0001;
    uint64_t seed = 42;
    bool telemetry = false;
    bool profile = false;
    bool diagnostics = false;
    bool use_smart_angles = true;
    bool use_contact_candidates = true;
    bool use_pair_motifs = true;
    bool use_compaction = true;
    bool use_alns = true;
    bool use_specialized = true;
    bool use_strip_pack = true;
    bool use_overlap_min = true;
    bool use_nfp = true;
    bool nfp_convex_only = false;      // Ablation: true = convex-hull NFP only; false = concavity-aware decomposition NFP
    bool nfp_accurate = true;          // V8: true = higher-res adaptive decomposition (96v/10c); false = fast (36v/5c)
    bool use_cavity_fill = true;       // V7 Large-first strip compaction + real polygon cavity fill
    int num_threads = 0;               // 0 = adaptive auto (1t <=2.5s, 2t <=6s, 4t >6s), 1 = deterministic single-threaded
    int max_angle_variants = 12;
    int slice_ms = 5000;               // 0 = adaptive slice scheduling; >0 = fixed worker slice (ms) — tuned on dev: 5000ms beats 500/1800ms!
    int alns_slice_ms = 800;           // ALNS slice cap inside Worker 2 (ms)
    int overlap_max_moves = 650;       // Max GLS moves on final L stage
    double alns_destroy_max = 0.50;    // Max adaptive destruction fraction in ALNS
    int max_circle_placements = 2000000;  // Output/RAM safety limit for pure circles (NOT a proven optimum!)
    int max_polygon_placements = 200000;  // Output/RAM safety limit for polygons (NOT a proven optimum!)
    std::string checkpoint_path; // Optional atomic checkpoint file for improved incumbents
    std::string stop_file;       // Optional cooperative stop-request sentinel file
};

// Dynamic reusable 2-piece (or pocket-filled 3-piece) motif discovered from input geometry
struct PairMotif {
    int type_a = -1;
    int type_b = -1;
    int type_c = -1; // Optional 3rd smaller piece nestled inside the motif's internal bbox pocket
    double angle_a = 0.0;
    double angle_b = 0.0;
    double angle_c = 0.0;
    // Relative placements when combined bbox min corner is at (0, 0)
    double tx_a = 0.0;
    double ty_a = 0.0;
    double tx_b = 0.0;
    double ty_b = 0.0;
    double tx_c = 0.0;
    double ty_c = 0.0;
    double bbox_w = 0.0;
    double bbox_h = 0.0;
    double gain = 0.0; // (bbox_a + bbox_b - combined_bbox) / (bbox_a + bbox_b)
    // Precomputed relative world vertices of A, B (and optional C) for fast collision checks
    TransformedPiece rel_a;
    TransformedPiece rel_b;
    TransformedPiece rel_c;
    // V8: Optional extra members for 3-4 copy parallel spoon-stack motifs (empty for 2/3-piece motifs)
    struct MotifExtra {
        int type_idx = -1;
        double angle = 0.0;
        double tx = 0.0;
        double ty = 0.0;
        TransformedPiece rel;
    };
    std::vector<MotifExtra> extras;
    BBox bbox;
};

} // namespace nestra
