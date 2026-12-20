#pragma once

#include "nestra/types.hpp"

#include <vector>

namespace nestra {

double cross2(const Point& a, const Point& b);
double cross3(const Point& o, const Point& a, const Point& b);
double dot2(const Point& a, const Point& b);
double dist_sq(const Point& a, const Point& b);
double dist(const Point& a, const Point& b);

double normalize_angle(double rad);

double signed_area(const std::vector<Point>& verts);
double polygon_area(const std::vector<Point>& verts);
double polygon_perimeter(const std::vector<Point>& verts);
Point polygon_centroid(const std::vector<Point>& verts);
Point compute_vertex_mean(const std::vector<Point>& verts);
BBox compute_bbox(const std::vector<Point>& verts);
std::vector<Point> compute_convex_hull(std::vector<Point> pts);

// Computes angle that minimizes the axis-aligned bbox area of the hull.
// Returns (angle_rad, major_dim, minor_dim).
void compute_min_area_bbox(const std::vector<Point>& hull,
                           double& out_angle,
                           double& out_major,
                           double& out_minor);

bool check_rotational_symmetry(const std::vector<Point>& verts, double angle_rad, double tol = 1e-2);

// Populate all derived geometric features + candidate angle sets for a piece type.
void analyze_piece_type(PieceType& pt, int max_angle_variants = 12);

// Computes mathematically valid proven upper bounds (Area, Boundary-exact Steiner clearance,
// and Oler's Theorem 1961 for identical circles). Never over-tightens concave polygons.
void compute_proven_upper_bounds(Instance& inst, double gap = kOfficialGap);

// Mathematically valid NECESSARY condition check for continuous-rotation containment inside [0, L] x [0, W].
// Returns true ONLY when NO continuous rotation angle theta in [0, 2pi) can fit inside the fabric sheet.
// Uses: circle diameter > min(L,W), polygon area > L*W, polygon diameter > hypot(L,W),
// or exact minimum caliper width > min(L,W).
bool is_piece_proven_infeasible(const PieceType& pt, double L, double W, std::string* out_reason = nullptr);

// Searches continuous angles [0, 180 deg) with 1-deg sweep + golden-section refinement
// to find a rotation where the piece's AABB fits inside [0, L] x [0, W].
// Returns true and sets out_angle_rad if a fitting orientation is found.
bool find_continuous_fitting_angle(const PieceType& pt, double L, double W, double& out_angle_rad);

// Build a TransformedPiece directly from original PieceType geometry.
TransformedPiece transform_piece(const PieceType& pt,
                                 double angle_rad,
                                 double tx,
                                 double ty,
                                 int placement_idx = -1);

TransformedPiece transform_placement(const Instance& inst,
                                     const Placement& pl,
                                     int placement_idx = -1);

RotatedVariant build_rotated_variant(const PieceType& pt, double angle_rad);

// Build TransformedPiece using a precomputed RotatedVariant placed with bbox min at (bx, by).
TransformedPiece instantiate_variant(const PieceType& pt,
                                     const RotatedVariant& var,
                                     double bx,
                                     double by,
                                     int placement_idx = -1);

// Point-in-polygon (true if strictly inside or on boundary within eps)
bool point_in_polygon(const Point& p, const std::vector<Point>& poly, double eps = 1e-12);

// Segment intersection (proper or touching)
bool segments_intersect(const Point& a, const Point& b, const Point& c, const Point& d, double eps = 1e-12);

double point_to_segment_dist_sq(const Point& p, const Point& a, const Point& b);
double segment_to_segment_dist_sq(const Point& a, const Point& b, const Point& c, const Point& d);

// Exact minimum Euclidean distance from a point to a polygon boundary/interior (0 if inside).
double point_to_polygon_dist(const Point& p, const std::vector<Point>& poly);
// Returns true if circle (center, radius) is strictly closer than min_gap to polygon (i.e. violates clearance).
bool circle_polygon_violates(const Point& center,
                             double radius,
                             const TransformedPiece& poly,
                             double min_gap);

// Exact minimum Euclidean distance between two transformed pieces (0 if overlapping/contained).
double piece_distance(const TransformedPiece& a, const TransformedPiece& b);

// Fast exact clearance violation check: returns true if dist(a, b) < min_gap.
// Performs BBox broad-phase, edge-AABB pruning, containment check, and exact segment distance with early exit.
bool pieces_violate_clearance(const TransformedPiece& a,
                              const TransformedPiece& b,
                              double min_gap);

// Rigid-fit reconstruction matching the official checker specification:
// Finds optimal rigid rotation (complex number via vertex means) + translation from P -> Q.
// Returns max vertex error across all vertices.
// Outputs reconstructed Q_hat vertices. If reflected or degenerate, returns +infinity.
double rigid_fit_official(const std::vector<Point>& P,
                          const std::vector<Point>& Q,
                          std::vector<Point>& out_Q_hat,
                          double& out_angle_rad,
                          Point& out_translation);

} // namespace nestra
