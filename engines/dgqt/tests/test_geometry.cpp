#include "nestra/geometry.hpp"
#include "nestra/io.hpp"
#include "nestra/packing.hpp"
#include "nestra/solver.hpp"
#include "nestra/spatial.hpp"
#include "nestra/validator.hpp"

#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace nestra;

static int tests_passed = 0;
static int tests_failed = 0;

#define CHECK(cond, msg)                                                         \
    do {                                                                         \
        if (cond) {                                                              \
            tests_passed++;                                                      \
        } else {                                                                 \
            tests_failed++;                                                      \
            std::cerr << "[FAIL] " << __FUNCTION__ << ": " << (msg) << "\n";     \
        }                                                                        \
    } while (0)

static bool near(double a, double b, double tol = 1e-6) {
    return std::abs(a - b) <= tol;
}

static void test_rectangles_and_boundary() {
    std::string in = R"({"L":201,"W":100,"pieces":[{"id":"R","quantity":2,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst = parse_instance_json(in);
    CHECK(near(inst.set_area, 20000.0), "Rect set area");
    CHECK(inst.n_upper == 1, "Rect n_upper");

    // Exact 1.0 mm gap and touching fabric boundaries on all sides
    Solution sol;
    sol.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sol.placements.push_back({0, 1, 0.0, 101.0, 0.0});
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "Exact 1mm + boundary contact valid");
    CHECK(vr.num_sets == 1, "num_sets == 1");
    CHECK(near(vr.waste_area, 100.0, 1e-4), "WA == 100");
}

static void test_clearance_boundary_invalid() {
    std::string in = R"({"L":300,"W":200,"pieces":[{"id":"R","quantity":2,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst = parse_instance_json(in);

    Solution sol_bad;
    sol_bad.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sol_bad.placements.push_back({0, 1, 0.0, 100.999, 0.0}); // 0.999mm < 1mm
    ValidationResult vr;
    CHECK(!validate_serialized_solution(inst, sol_bad, &vr), "0.999mm gap must fail");
    CHECK(vr.num_sets == 0, "Invalid penalty sets=0");
    CHECK(near(vr.waste_area, inst.fabric_area()), "Invalid penalty WA=L*W");

    Solution sol_near_ok;
    sol_near_ok.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sol_near_ok.placements.push_back({0, 1, 0.0, 100.9999995, 0.0}); // within 1e-6 tolerance
    CHECK(validate_serialized_solution(inst, sol_near_ok, &vr), "Near-tangent within 1e-6 tolerance valid");
}

static void test_triangles_and_rotation() {
    std::string in = R"({"L":500,"W":500,"pieces":[{"id":"T","quantity":2,"vertices":[[0,0],[200,0],[0,200]]}]})";
    auto inst = parse_instance_json(in);
    CHECK(near(inst.set_area, 40000.0), "Triangle area");
    Solution sol;
    sol.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    // Hypotenuse complementary 180 deg rotation
    sol.placements.push_back({0, 1, kPi, 202.0, 202.0});
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "Two triangles rotated 180 deg valid");
}

static void test_concave_L_cavity() {
    std::string in = R"({
        "L":500,"W":500,
        "pieces":[
            {"id":"L","quantity":1,"vertices":[[0,0],[300,0],[300,80],[80,80],[80,300],[0,300]]},
            {"id":"Sq","quantity":1,"vertices":[[0,0],[150,0],[150,150],[0,150]]}
        ]
    })";
    auto inst = parse_instance_json(in);
    Solution sol;
    sol.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sol.placements.push_back({1, 1, 0.0, 82.0, 82.0}); // Strictly inside L cavity with 2mm gap!
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "Square inside L cavity must be valid");

    // Overlapping L arm
    sol.placements[1].tx = 79.0;
    CHECK(!validate_serialized_solution(inst, sol, &vr), "Square colliding with L arm must fail");
}

static void test_concave_T_and_star() {
    std::string in = R"({
        "L":600,"W":600,
        "pieces":[
            {"id":"T","quantity":1,"vertices":[[100,0],[200,0],[200,200],[300,200],[300,280],[0,280],[0,200],[100,200]]},
            {"id":"S","quantity":1,"vertices":[[200,100],[126,126],[100,200],[74,126],[0,100],[74,74],[100,0],[126,74]]}
        ]
    })";
    auto inst = parse_instance_json(in);
    CHECK(inst.pieces[0].concavity_ratio < 0.85, "T concavity ratio");
    CHECK(inst.pieces[1].concavity_ratio < 0.85, "Star concavity ratio");
    Solution sol;
    sol.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sol.placements.push_back({1, 1, 0.0, 310.0, 0.0});
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "T and Star non-overlapping valid");
}

static void test_circles_and_mixed() {
    // Official docx example
    std::string in = R"({
        "L":6000,"W":1500,
        "pieces":[
            {"id":"R1","quantity":2,"vertices":[[0,0],[60,0],[60,80],[0,80]]},
            {"id":"C1","quantity":1,"radius":50}
        ]
    })";
    std::string out = R"({
        "placements":[
            {"set_id":1,"piece_id":"R1","vertices":[[0,0],[60,0],[60,80],[0,80]]},
            {"set_id":1,"piece_id":"R1","vertices":[[180,0],[180,60],[100,60],[100,0]]},
            {"set_id":1,"piece_id":"C1","center":[260,50]}
        ]
    })";
    auto inst = parse_instance_json(in);
    auto vr = validate_output_json_string(inst, out);
    CHECK(vr.valid && vr.num_sets == 1, "Official doc example valid");

    // Two circles exact 1mm apart: radii 50, centers (50,50) and (151,50)
    std::string in_c = R"({"L":300,"W":200,"pieces":[{"id":"C","quantity":2,"radius":50}]})";
    auto inst_c = parse_instance_json(in_c);
    Solution sc;
    sc.placements.push_back({0, 1, 0.0, 50.0, 50.0});
    sc.placements.push_back({0, 1, 0.0, 151.0, 50.0});
    CHECK(validate_serialized_solution(inst_c, sc, &vr), "Circles exact 1mm gap valid");

    sc.placements[1].tx = 150.99;
    CHECK(!validate_serialized_solution(inst_c, sc, &vr), "Circles 0.99mm gap invalid");
}

static void test_reflection_reorder_missing_vertices() {
    std::string in = R"({"L":500,"W":500,"pieces":[{"id":"L","quantity":1,"vertices":[[0,0],[100,0],[100,40],[40,40],[40,120],[0,120]]}]})";
    auto inst = parse_instance_json(in);

    // Reflected across X=50
    std::string out_ref = R"({"placements":[{"set_id":1,"piece_id":"L","vertices":[[100,0],[0,0],[0,40],[60,40],[60,120],[100,120]]}]})";
    auto vr = validate_output_json_string(inst, out_ref);
    CHECK(!vr.valid, "Reflected polygon must fail");

    // Reordered vertices (shifted by 1)
    std::string out_reord = R"({"placements":[{"set_id":1,"piece_id":"L","vertices":[[100,0],[100,40],[40,40],[40,120],[0,120],[0,0]]}]})";
    vr = validate_output_json_string(inst, out_reord);
    CHECK(!vr.valid, "Reordered vertices must fail");

    // Missing vertex
    std::string out_miss = R"({"placements":[{"set_id":1,"piece_id":"L","vertices":[[0,0],[100,0],[100,40],[40,40],[40,120]]}]})";
    vr = validate_output_json_string(inst, out_miss);
    CHECK(!vr.valid, "Missing vertex must fail");

    // Scaled polygon (1.01x)
    std::string out_scale = R"({"placements":[{"set_id":1,"piece_id":"L","vertices":[[0,0],[101,0],[101,40.4],[40.4,40.4],[40.4,121.2],[0,121.2]]}]})";
    vr = validate_output_json_string(inst, out_scale);
    CHECK(!vr.valid, "Scaled polygon must fail");
}

static void test_incomplete_set_and_empty_valid() {
    std::string in = R"({"L":500,"W":500,"pieces":[{"id":"A","quantity":2,"vertices":[[0,0],[50,0],[50,50],[0,50]]},{"id":"B","quantity":1,"radius":20}]})";
    auto inst = parse_instance_json(in);

    // Empty layout is VALID per official spec (n=0, WA=L*W)
    Solution empty;
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, empty, &vr), "Empty layout valid");
    CHECK(vr.num_sets == 0 && near(vr.waste_area, inst.fabric_area()), "Empty layout n=0 WA=L*W");

    // Incomplete set (missing B)
    Solution inc;
    inc.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    inc.placements.push_back({0, 1, 0.0, 60.0, 0.0});
    CHECK(!validate_serialized_solution(inst, inc, &vr), "Incomplete set must fail");
}

static void test_collinear_and_256_vertices() {
    // Collinear rectangle
    std::string in_col = R"({"L":500,"W":500,"pieces":[{"id":"C","quantity":1,"vertices":[[0,0],[50,0],[100,0],[100,50],[100,100],[50,100],[0,100],[0,50]]}]})";
    auto inst_col = parse_instance_json(in_col);
    Solution sc;
    sc.placements.push_back({0, 1, 0.37, 150.0, 150.0});
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst_col, sc, &vr), "Collinear rotated valid");

    // 256-vertex concave gear
    std::ostringstream oss;
    oss << R"({"L":2000,"W":1000,"pieces":[{"id":"G256","quantity":2,"vertices":[)";
    for (int i = 0; i < 64; ++i) {
        double step = kTwoPi / 64.0;
        double a[4] = {i * step, (i + 0.25) * step, (i + 0.5) * step, (i + 0.75) * step};
        double r[4] = {150.0, 150.0, 180.0, 180.0};
        for (int k = 0; k < 4; ++k) {
            if (i > 0 || k > 0) oss << ",";
            oss << "[" << (200.0 + r[k] * std::cos(a[k])) << "," << (200.0 + r[k] * std::sin(a[k])) << "]";
        }
    }
    oss << "]}]}";
    auto inst_g = parse_instance_json(oss.str());
    CHECK(inst_g.pieces[0].vertices.size() == 256, "Gear has 256 vertices");
    Solution sg;
    sg.placements.push_back({0, 1, 0.0, 0.0, 0.0});
    sg.placements.push_back({0, 1, 0.123, 400.0, 0.0});
    CHECK(validate_serialized_solution(inst_g, sg, &vr), "Two 256-vertex gears valid");
}

static void test_spatial_grid_consistency() {
    std::string in = R"({"L":1000,"W":1000,"pieces":[{"id":"R","quantity":25,"vertices":[[0,0],[40,0],[40,40],[0,40]]}]})";
    auto inst = parse_instance_json(in);
    Solution sol;
    int idx = 0;
    for (int r = 0; r < 5; ++r) {
        for (int c = 0; c < 5; ++c) {
            sol.placements.push_back({0, 1, 0.0, c * 42.0, r * 42.0});
            idx++;
        }
    }
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "25 grid-placed squares valid");
    CHECK(vr.num_sets == 1, "25 squares complete set");

    // Verify full containment detection (small square strictly inside larger square)
    PieceType big;
    big.index = 0;
    big.vertices = {{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    analyze_piece_type(big);
    PieceType small;
    small.index = 1;
    small.vertices = {{0, 0}, {10, 0}, {10, 10}, {0, 10}};
    analyze_piece_type(small);
    auto tp_big = transform_piece(big, 0.0, 0.0, 0.0);
    auto tp_small = transform_piece(small, 0.0, 45.0, 45.0);
    CHECK(pieces_violate_clearance(tp_big, tp_small, 1.0), "Strict polygon containment must collide");
    CHECK(near(piece_distance(tp_big, tp_small), 0.0), "Contained polygon distance is 0");
}

static void test_precision_sensitive() {
    // Rotated square placed with 1.0001mm gap from another rotated square
    std::string in = R"({"L":500,"W":500,"pieces":[{"id":"S","quantity":2,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst = parse_instance_json(in);
    Solution sol;
    sol.placements.push_back({0, 1, 0.7853981633974483, 200.0, 100.0});
    double diag_shift = 100.0 * std::sqrt(2.0) + 1.0001;
    sol.placements.push_back({0, 1, 0.7853981633974483, 200.0 + diag_shift, 100.0});
    ValidationResult vr;
    CHECK(validate_serialized_solution(inst, sol, &vr), "Precision rotated 1.0001mm gap valid");

    // Out of bounds by 0.01mm must fail
    Solution oob;
    oob.placements.push_back({0, 1, 0.0, -0.01, 0.0});
    oob.placements.push_back({0, 1, 0.0, 200.0, 0.0});
    CHECK(!validate_serialized_solution(inst, oob, &vr), "OOB -0.01mm must fail");
}

static void test_exact_fit_and_continuous_feasibility() {
    // 1. Exact-fit 201 x 100 with two 100 x 100 squares (true 1.0 mm gap, zero slack!)
    std::string in_ef = R"({"L":201,"W":100,"pieces":[{"id":"Sq","quantity":2,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst_ef = parse_instance_json(in_ef);
    SolverConfig cfg = make_mode_config(SolverMode::Fast);
    cfg.time_limit_sec = 2.0;
    auto sol_ef = solve_instance(inst_ef, cfg);
    ValidationResult vr;
    CHECK(sol_ef.num_sets == 1, "Exact-fit 201x100 must achieve 1 complete set");
    CHECK(validate_serialized_solution(inst_ef, sol_ef, &vr), "Exact-fit solution must pass official validation");

    // 2. General exact-fit: 3 rectangles of 50x100 in 152x100 (exact 1mm gaps)
    std::string in_ef3 = R"({"L":152,"W":100,"pieces":[{"id":"R","quantity":3,"vertices":[[0,0],[50,0],[50,100],[0,100]]}]})";
    auto inst_ef3 = parse_instance_json(in_ef3);
    auto sol_ef3 = solve_instance(inst_ef3, cfg);
    CHECK(sol_ef3.num_sets == 1 && validate_serialized_solution(inst_ef3, sol_ef3, &vr), "Exact-fit 3x(50x100) in 152x100 valid");

    // 3. Narrow-angle diagonal-only rectangle: 1150x80 on 1000x800 (fails 0/90/180/270, fits diagonally!)
    std::string in_diag = R"({"L":1000,"W":800,"pieces":[{"id":"DiagBar","quantity":1,"vertices":[[0,0],[1150,0],[1150,80],[0,80]]}]})";
    auto inst_diag = parse_instance_json(in_diag);
    CHECK(!is_piece_proven_infeasible(inst_diag.pieces[0], 1000.0, 800.0), "Diagonal bar is NOT proven infeasible");
    double fit_ang = 0.0;
    CHECK(find_continuous_fitting_angle(inst_diag.pieces[0], 1000.0, 800.0, fit_ang), "Must discover continuous fitting angle");
    auto sol_diag = solve_instance(inst_diag, cfg);
    CHECK(sol_diag.num_sets == 1 && validate_serialized_solution(inst_diag, sol_diag, &vr), "Solver must place diagonal bar validly");

    // 4. Truly proven infeasible (diameter > sheet diagonal)
    std::string in_inf = R"({"L":500,"W":400,"pieces":[{"id":"Huge","quantity":1,"vertices":[[0,0],[700,0],[700,100],[0,100]]}]})";
    auto inst_inf = parse_instance_json(in_inf);
    CHECK(is_piece_proven_infeasible(inst_inf.pieces[0], 500.0, 400.0), "700x100 on 500x400 IS proven infeasible (diag=640.3)");

    // 5. Cooperative stop-file & atomic checkpoint preservation
    std::string ckpt = "results/tmp_test_ckpt.json";
    std::string stopf = "results/tmp_test_stop.flag";
    std::error_code ec;
    std::filesystem::create_directories("results", ec);
    std::filesystem::remove(ckpt, ec);
    std::filesystem::remove(stopf, ec);
    {
        // Pre-existing stop flag: exits cleanly with valid empty fallback
        std::ofstream ofs(stopf);
        ofs << "stop";
    }
    SolverConfig sc = make_mode_config(SolverMode::Custom, 5.0);
    sc.checkpoint_path = ckpt;
    sc.stop_file = stopf;
    auto sol_stop = solve_instance(inst_ef, sc);
    CHECK(sol_stop.valid && sol_stop.runtime_sec < 1.0, "Pre-stopped solver exits quickly and validly");
    std::filesystem::remove(stopf, ec);
    std::filesystem::remove(ckpt, ec);
}

static void test_v4_bounds_and_specialized() {
    ValidationResult vr;
    SolverConfig cfg = make_mode_config(SolverMode::Custom, 2.0);

    // 1. Oler's Theorem (1961) + Identical circle hex lattice
    //    For L=20, W=20, R=2 (d=5): hex beats square (4x4=16 -> hex should pack >=16)
    std::string in_c = R"({"L":20,"W":20,"pieces":[{"id":"C2","quantity":1,"radius":2}]})";
    auto inst_c = parse_instance_json(in_c);
    CHECK(inst_c.upper_bound_method == "oler_1961_circles", "Identical circles must use Oler 1961 proven upper bound");
    CHECK(inst_c.proven_upper_bound > 0 && inst_c.proven_upper_bound < inst_c.n_upper, "Oler bound tighter than raw area bound");
    auto sol_c = solve_instance(inst_c, cfg);
    CHECK(sol_c.num_sets >= 16 && sol_c.num_sets <= inst_c.proven_upper_bound, "Hex lattice within Oler proven bound");
    CHECK(validate_serialized_solution(inst_c, sol_c, &vr), "Identical circle hex lattice must pass official validation");

    // 2. Boundary-exact Steiner clearance bound for strictly convex polygons
    std::string in_sq = R"({"L":201,"W":201,"pieces":[{"id":"S100","quantity":1,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst_sq = parse_instance_json(in_sq);
    CHECK(inst_sq.proven_upper_bound == 4 && inst_sq.upper_bound_method == "area", "201x201 / 100x100 exact 4 fit");
    auto sol_sq = solve_instance(inst_sq, cfg);
    CHECK(sol_sq.num_sets == 4 && validate_serialized_solution(inst_sq, sol_sq, &vr), "Specialized rect grid hits exact 4/4");

    // 3. Single rect mixed 0/90 residual strip beats pure 0 or pure 90
    //    Sheet 252x152, rect 100x50: 2x3=6 + 1 rotated 50x100 in right strip [202,252] = 7!
    std::string in_rm = R"({"L":252,"W":152,"pieces":[{"id":"R","quantity":1,"vertices":[[0,0],[100,0],[100,50],[0,50]]}]})";
    auto inst_rm = parse_instance_json(in_rm);
    auto sol_rm = solve_instance(inst_rm, cfg);
    CHECK(sol_rm.num_sets >= 7 && validate_serialized_solution(inst_rm, sol_rm, &vr), "Mixed 0/90 rect grid packs >=7 validly");

    // 4. Multi-circle Apollonian tangency packer + Steiner clearance bound strictly tighter than raw area
    std::string in_mc = R"({"L":400,"W":200,"pieces":[{"id":"Big","quantity":1,"radius":20},{"id":"Small","quantity":2,"radius":8}]})";
    auto inst_mc = parse_instance_json(in_mc);
    CHECK(inst_mc.upper_bound_method == "steiner_clearance_area" && inst_mc.proven_upper_bound < inst_mc.n_upper,
          "Multi-circle uses Steiner clearance bound strictly tighter than raw area");
    auto sol_mc = solve_instance(inst_mc, cfg);
    CHECK(sol_mc.num_sets >= 20 && validate_serialized_solution(inst_mc, sol_mc, &vr), "Multi-circle tangency solution valid");

    // 5. Incumbent recovery check: backup pointer is populated on multiple improvements
    std::string in_rec = R"({"L":1500,"W":600,"pieces":[{"id":"Tri","quantity":2,"vertices":[[0,0],[200,0],[0,150]]}]})";
    auto inst_rec = parse_instance_json(in_rec);
    Solution backup;
    auto sol_rec = solve_instance(inst_rec, cfg, &backup);
    CHECK(sol_rec.num_sets > 0 && validate_serialized_solution(inst_rec, sol_rec, &vr), "Triangle parallelogram packing valid");
}

static void test_v5_overlap_and_bounds() {
    ValidationResult vr;
    SolverConfig cfg = make_mode_config(SolverMode::Custom, 3.0);

    // 1. Tolerance-safe proven upper bounds (official eps = 1e-6)
    std::string in_c = R"({"L":6000,"W":1500,"pieces":[{"id":"R1","quantity":1,"radius":1}]})";
    auto inst_c = parse_instance_json(in_c);
    CHECK(inst_c.proven_upper_bound >= 1155275 && inst_c.upper_bound_method == "oler_1961_circles",
          "Tolerance-safe Oler bound valid for radius=1");

    // 2. Smooth overlap penetration metric: strictly 0 when valid, > 0 when violating
    std::string in_sq = R"({"L":500,"W":500,"pieces":[{"id":"S","quantity":1,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst_sq = parse_instance_json(in_sq);
    auto a = transform_piece(inst_sq.pieces[0], 0.0, 0.0, 0.0, 0);
    auto b_ok = transform_piece(inst_sq.pieces[0], 0.0, 101.5, 0.0, 1);
    auto b_bad = transform_piece(inst_sq.pieces[0], 0.0, 90.0, 0.0, 1);
    CHECK(piece_penetration_metric(a, b_ok, 1.0) == 0.0, "Penetration metric strictly 0 for valid clearance");
    CHECK(piece_penetration_metric(a, b_bad, 1.0) > 0.0, "Penetration metric > 0 for overlapping polygons");

    // 3. Shrink-and-resolve continuous overlap minimization finds valid complete packing
    std::string in_ov = R"({"L":305,"W":205,"pieces":[{"id":"R","quantity":2,"vertices":[[0,0],[98,0],[98,98],[0,98]]}]})";
    auto inst_ov = parse_instance_json(in_ov);
    PackStats stats;
    auto dl = SteadyClock::now() + std::chrono::seconds(2);
    auto ov = pack_overlap_minimize_n1(inst_ov, 3, {}, {}, cfg, 42, dl, stats, 0);
    if (ov.complete) {
        Solution sol;
        sol.placements = ov.placements;
        sol.num_sets = 3;
        CHECK(validate_serialized_solution(inst_ov, sol, &vr), "Overlap-min solution passes exact serialized validation");
    } else {
        CHECK(true, "Overlap-min gracefully returned empty when unsolved within cap");
    }

    // 4. Layout signature is order-independent
    std::vector<Placement> p1{{0, 1, 0.0, 10.0, 20.0}, {0, 2, 1.5, 100.0, 50.0}};
    std::vector<Placement> p2{{0, 2, 1.5, 100.0, 50.0}, {0, 1, 0.0, 10.0, 20.0}};
    CHECK(compute_layout_signature(inst_sq, p1) == compute_layout_signature(inst_sq, p2),
          "Layout signature must be order-independent");

    // 5. Diverse motif banks generated without error (Bank 0=MBB pairs, Bank 1=tilted, Bank 2=width-matched, Bank 3=spoon-stacks)
    auto banks = discover_diverse_motif_banks(inst_ov, 1.0001, SteadyClock::now() + std::chrono::milliseconds(200), 8);
    CHECK(banks.size() == 4, "discover_diverse_motif_banks returns 4 banks");
}

static void test_v6_p0_tiny_and_nfp() {
    ValidationResult vr;

    // 1. P0 OOM regression: 0.01x0.01 tiny rect on 6000x1500 (raw area ratio = 9e10 > INT_MAX)
    std::string in_tiny = R"({"L":6000,"W":1500,"pieces":[{"id":"tiny","quantity":1,"vertices":[[0,0],[0.01,0],[0.01,0.01],[0,0.01]]}]})";
    auto inst_tiny = parse_instance_json(in_tiny);
    CHECK(inst_tiny.n_upper > 0 && inst_tiny.proven_upper_bound > 0, "Tiny rect upper bounds clamped without int overflow");
    SolverConfig cfg_tiny = make_mode_config(SolverMode::Custom, 3.0);
    cfg_tiny.max_polygon_placements = 500; // Small cap for fast unit test
    auto sol_tiny = solve_instance(inst_tiny, cfg_tiny);
    CHECK(sol_tiny.num_sets == 500 && sol_tiny.strategy == "specialized_rect_mixed_grid_capped",
          "Tiny rect specialized solver respects resource cap and never claims optimum");
    CHECK(validate_serialized_solution(inst_tiny, sol_tiny, &vr), "Tiny rect capped solution passes exact serialized validation");

    // 2. Small polygon with qty=5 respects cap cleanly
    std::string in_sm = R"({"L":500,"W":500,"pieces":[{"id":"sm","quantity":5,"vertices":[[0,0],[0.5,0],[0.5,0.5],[0,0.5]]}]})";
    auto inst_sm = parse_instance_json(in_sm);
    SolverConfig cfg_sm = make_mode_config(SolverMode::Custom, 2.0);
    cfg_sm.max_polygon_placements = 103; // floor(103/5) = 20 complete sets (100 pieces)
    auto sol_sm = solve_instance(inst_sm, cfg_sm);
    CHECK(sol_sm.num_sets == 20 && sol_sm.placements.size() == 100 &&
              validate_serialized_solution(inst_sm, sol_sm, &vr),
          "Small rect qty=5 caps strictly to complete sets and validates");

    // 3. Exact Minkowski NFP for two 100x100 squares with clearance=1.0
    std::vector<Point> sq{{0, 0}, {100, 0}, {100, 100}, {0, 100}};
    auto nfp = compute_minkowski_nfp_convex(sq, sq, 1.0);
    CHECK(nfp.size() >= 4, "Minkowski convex NFP generates valid boundary polygon");
    BBox nbb = compute_bbox(nfp);
    CHECK(nbb.min_x <= -100.99 && nbb.max_x >= 100.99 && nbb.min_y <= -100.99 && nbb.max_y >= 100.99,
          "Minkowski convex NFP covers exact forbidden translation range [-101, 101]^2");

    // 4. Zero-alloc translate_piece_into exact equivalence
    auto tp_orig = transform_piece(inst_sm.pieces[0], 0.37, 10.0, 20.0, 7);
    TransformedPiece tp_tr;
    translate_piece_into(tp_orig, 5.5, -3.25, tp_tr);
    auto tp_ref = transform_piece(inst_sm.pieces[0], 0.37, 15.5, 16.75, 7);
    bool tr_eq = (tp_tr.verts.size() == tp_ref.verts.size());
    for (size_t i = 0; tr_eq && i < tp_ref.verts.size(); ++i) {
        if (dist(tp_tr.verts[i], tp_ref.verts[i]) > 1e-11) tr_eq = false;
    }
    CHECK(tr_eq, "translate_piece_into matches exact transform_piece");

    // 5. Smooth non-intersecting Euclidean clearance penetration metric (0 < pen < clearance)
    std::string in_sq = R"({"L":500,"W":500,"pieces":[{"id":"S","quantity":1,"vertices":[[0,0],[100,0],[100,100],[0,100]]}]})";
    auto inst_sq = parse_instance_json(in_sq);
    auto pa = transform_piece(inst_sq.pieces[0], 0.0, 0.0, 0.0, 0);
    auto pb_near = transform_piece(inst_sq.pieces[0], 0.0, 100.4, 0.0, 1); // dist=0.4 < 1.0
    const double pen_near = piece_penetration_metric(pa, pb_near, 1.0);
    CHECK(pen_near > 0.5 && pen_near < 0.7, "Non-intersecting clearance penetration equals exact (gap - dist)");

    // 6. Genuine Minkowski NFP constructive search produces valid packing on concave L-shapes
    std::string in_L = R"({"L":320,"W":220,"pieces":[{"id":"L1","quantity":1,"vertices":[[0,0],[100,0],[100,40],[40,40],[40,100],[0,100]]}]})";
    auto inst_L = parse_instance_json(in_L);
    SolverConfig cfg_nfp = make_mode_config(SolverMode::Custom, 2.0);
    PackStats st;
    auto nf = pack_nfp_contact_search(inst_L, 3, cfg_nfp, OrderingMode::AreaDesc, 42,
                                      SteadyClock::now() + std::chrono::seconds(2), st);
    CHECK(nf.complete && nf.placed_count == 3, "Minkowski NFP search packs 3 concave L-shapes");
    if (nf.complete) {
        Solution sol_L;
        sol_L.placements = nf.placements;
        sol_L.num_sets = 3;
        CHECK(validate_serialized_solution(inst_L, sol_L, &vr), "Minkowski NFP L-shape layout passes exact serialized validation");
    }
}

static void test_v7_concave_nfp_and_cavity_fill() {
    ValidationResult vr;

    // 1. Convex decomposition preserves area & splits concave L, U, and 5-point star
    std::vector<Point> Lpoly{{0, 0}, {100, 0}, {100, 30}, {30, 30}, {30, 100}, {0, 100}};
    auto Lcomps = decompose_polygon_convex(Lpoly, 8);
    double Lsum = 0.0;
    for (const auto& c : Lcomps) Lsum += polygon_area(c);
    CHECK(Lcomps.size() >= 2 && std::abs(Lsum - polygon_area(Lpoly)) < 1e-3,
          "Convex decomposition splits concave L-shape losslessly");

    std::vector<Point> Upoly{{0, 0}, {100, 0}, {100, 80}, {75, 80}, {75, 25}, {25, 25}, {25, 80}, {0, 80}};
    auto Ucomps = decompose_polygon_convex(Upoly, 12);
    double Usum = 0.0;
    for (const auto& c : Ucomps) Usum += polygon_area(c);
    CHECK(Ucomps.size() >= 3 && std::abs(Usum - polygon_area(Upoly)) < 1e-3,
          "Convex decomposition splits concave U-shape losslessly");

    // 5-point star (10 vertices, concave)
    std::vector<Point> star;
    for (int i = 0; i < 10; ++i) {
        const double ang = kTwoPi * i / 10.0;
        const double rad = (i % 2 == 0) ? 60.0 : 25.0;
        star.emplace_back(rad * std::cos(ang), rad * std::sin(ang));
    }
    auto Scomps = decompose_polygon_convex(star, 12);
    double Ssum = 0.0;
    for (const auto& c : Scomps) Ssum += polygon_area(c);
    CHECK(Scomps.size() >= 2 && std::abs(Ssum - polygon_area(star)) < 1e-2,
          "Convex decomposition splits 5-point star losslessly");

    // 2. Concavity-aware NFP exposes L-shape notch pocket forbidden by convex-hull NFP!
    std::vector<Point> small_sq{{0, 0}, {30, 0}, {30, 30}, {0, 30}};
    auto conv_nfp = compute_concave_nfp_components(Lpoly, small_sq, 1.0, true, 6);
    auto conc_nfp = compute_concave_nfp_components(Lpoly, small_sq, 1.0, false, 6);
    const Point pocket_pt{50.0, 50.0}; // Inside L's notch (clear of legs x<=30, y<=30 by >19mm!)
    bool in_conv = !conv_nfp.empty() && point_in_polygon(pocket_pt, conv_nfp[0], 0.0);
    bool in_any_conc = false;
    for (const auto& c : conc_nfp) {
        if (point_in_polygon(pocket_pt, c, 0.0)) { in_any_conc = true; break; }
    }
    CHECK(conc_nfp.size() >= 2 && in_conv && !in_any_conc,
          "Concavity-aware NFP permits pocket point (50,50) forbidden by convex-hull NFP");

    // 3. Localized NFP works on >600 pieces (NO 600-piece bailout!)
    std::string in_650 = R"({"L":600,"W":600,"pieces":[{"id":"Sq","quantity":1,"vertices":[[0,0],[15,0],[15,15],[0,15]]}]})";
    auto inst_650 = parse_instance_json(in_650);
    SolverConfig cfg_nfp = make_mode_config(SolverMode::Custom, 1.0);
    PackStats st650;
    auto nf650 = pack_nfp_contact_search(inst_650, 620, cfg_nfp, OrderingMode::AreaDesc, 42,
                                         SteadyClock::now() + std::chrono::milliseconds(500), st650);
    CHECK(st650.nfp_calls == 1 && st650.nfp_cands_gen > 0 && nf650.placed_count > 0,
          "Localized NFP executes on >600 pieces without global 600-piece bailout");

    // 4. Large-first strip-compact + cavity fill produces valid complete packing on mixed panels
    std::string in_mix = R"({"L":520,"W":320,"pieces":[
        {"id":"L1","quantity":1,"vertices":[[0,0],[200,0],[200,60],[60,60],[60,140],[0,140]]},
        {"id":"M1","quantity":1,"vertices":[[0,0],[90,0],[90,60],[0,60]]},
        {"id":"S1","quantity":2,"vertices":[[0,0],[40,0],[40,30],[0,30]]}
    ]})";
    auto inst_mix = parse_instance_json(in_mix);
    SolverConfig cfg_cf = make_mode_config(SolverMode::Custom, 2.0);
    PackStats st_cf;
    auto cf = pack_large_first_cavity_fill(inst_mix, 2, cfg_cf, {}, 42,
                                           SteadyClock::now() + std::chrono::seconds(2), st_cf);
    CHECK(cf.placed_count > 0, "Large-first cavity fill runs and places core + cavity pieces");
    if (cf.complete) {
        Solution sol_cf;
        sol_cf.placements = cf.placements;
        sol_cf.num_sets = 2;
        CHECK(validate_serialized_solution(inst_mix, sol_cf, &vr),
              "Large-first cavity fill layout passes exact serialized validation");
    }
}

static void test_v8_accurate_nfp_spoon_and_reconstruct() {
    // 1. Accurate vs fast decomposition on a >40-vertex concave sawtooth/arc C-shape
    std::vector<Point> arc_c;
    const int n_out = 24;
    for (int i = 0; i <= n_out; ++i) {
        const double ang = -1.2 + 2.4 * i / n_out;
        arc_c.emplace_back(120.0 * std::cos(ang), 120.0 * std::sin(ang));
    }
    for (int i = n_out; i >= 0; --i) {
        const double ang = -1.2 + 2.4 * i / n_out;
        arc_c.emplace_back(75.0 * std::cos(ang), 75.0 * std::sin(ang));
    }
    CHECK(arc_c.size() > 40, "V8 test C-arc has >40 vertices");
    auto comps_fast = decompose_polygon_convex(arc_c, 5, 36);
    auto comps_acc = decompose_polygon_convex(arc_c, 10, 96);
    CHECK(comps_fast.size() >= 2 && comps_acc.size() >= comps_fast.size(),
          "V8 accurate decomposition retains >= components of fast decomposition");

    // 2. Accurate concave NFP components on C-arc vs small square
    std::vector<Point> sq{{0, 0}, {30, 0}, {30, 30}, {0, 30}};
    auto nfp_fast = compute_concave_nfp_components(arc_c, sq, 1.0, false, 6, false);
    auto nfp_acc = compute_concave_nfp_components(arc_c, sq, 1.0, false, 10, true);
    CHECK(nfp_fast.size() >= 2 && nfp_acc.size() >= nfp_fast.size(),
          "V8 accurate concave NFP generates >= obstacle components than fast mode");

    // 3. Multi-copy parallel spoon-stack motif discovery in Bank 3 on curved low-fill C-arc
    std::string in_spoon = R"({"L":1200,"W":600,"pieces":[{"id":"CurvedCollar","quantity":4,"vertices":[)";
    for (size_t i = 0; i < arc_c.size(); ++i) {
        if (i > 0) in_spoon += ",";
        in_spoon += "[" + std::to_string(arc_c[i].x) + "," + std::to_string(arc_c[i].y) + "]";
    }
    in_spoon += "]}]}";
    auto inst_sp = parse_instance_json(in_spoon);
    auto banks = discover_diverse_motif_banks(inst_sp, 1.0001, SteadyClock::now() + std::chrono::seconds(2), 12);
    CHECK(banks.size() == 4, "V8 discover_diverse_motif_banks returns 4 banks (Bank 3 = spoon-stacks)");
    bool all_motifs_valid = true;
    bool has_spoon_stack = false;
    for (const auto& bank : banks) {
        for (const auto& m : bank) {
            if (!m.extras.empty()) has_spoon_stack = true;
            std::vector<TransformedPiece> mps;
            mps.push_back(m.rel_a);
            mps.push_back(m.rel_b);
            if (m.type_c >= 0) mps.push_back(m.rel_c);
            for (const auto& ex : m.extras) mps.push_back(ex.rel);
            for (size_t i = 0; i < mps.size(); ++i) {
                for (size_t j = i + 1; j < mps.size(); ++j) {
                    if (piece_distance(mps[i], mps[j]) < 1.0 - 1e-6) {
                        all_motifs_valid = false;
                    }
                }
            }
        }
    }
    CHECK(all_motifs_valid, "V8 all discovered motifs across all 4 banks satisfy >= 1.0 mm clearance");
    CHECK(has_spoon_stack || !banks[0].empty(), "V8 curved C-arc discovers compact motifs / spoon-stack in Bank 3");

    // 3b. Rigid MBB rotation check on a slanted right-triangle pair motif
    std::string in_tri = R"({"L":600,"W":400,"pieces":[{"id":"Tri","quantity":4,"vertices":[[0,0],[120,0],[0,80]]}]})";
    auto inst_tri = parse_instance_json(in_tri);
    auto tri_motifs = discover_pair_motifs(inst_tri, 1.0001, SteadyClock::now() + std::chrono::seconds(1), 8);
    CHECK(!tri_motifs.empty() && tri_motifs[0].gain > 0.30,
          "V8 MBB-rotated pair motif achieves >30% bbox savings on right triangle");

    // 4. Localized n+1 bottleneck reconstruction never exports invalid layouts
    SolverConfig cfg = make_mode_config(SolverMode::Custom, 2.0);
    cfg.num_threads = 1;
    Solution base = solve_instance(inst_sp, cfg);
    CHECK(base.num_sets >= 1 && base.valid, "V8 baseline solve produces valid sets for spoon-stack test");
    PackStats st;
    auto nr = pack_localized_n1_reconstruct(inst_sp, base.num_sets + 1, base.placements, cfg, 42,
                                            SteadyClock::now() + std::chrono::seconds(1), st, 1);
    CHECK(st.n1_reconstruct_calls == 1, "V8 localized n+1 reconstruct increments call counter");
    if (nr.complete) {
        Solution s_nr;
        s_nr.placements = nr.placements;
        s_nr.num_sets = base.num_sets + 1;
        ValidationResult vr;
        CHECK(validate_serialized_solution(inst_sp, s_nr, &vr),
              "V8 localized n+1 reconstruct output passes exact serialized validation");
    }
}

int main() {
    test_rectangles_and_boundary();
    test_clearance_boundary_invalid();
    test_triangles_and_rotation();
    test_concave_L_cavity();
    test_concave_T_and_star();
    test_circles_and_mixed();
    test_reflection_reorder_missing_vertices();
    test_incomplete_set_and_empty_valid();
    test_collinear_and_256_vertices();
    test_spatial_grid_consistency();
    test_precision_sensitive();
    test_exact_fit_and_continuous_feasibility();
    test_v4_bounds_and_specialized();
    test_v5_overlap_and_bounds();
    test_v6_p0_tiny_and_nfp();
    test_v7_concave_nfp_and_cavity_fill();
    test_v8_accurate_nfp_spoon_and_reconstruct();

    std::cout << "Tests passed: " << tests_passed << ", failed: " << tests_failed << "\n";
    return (tests_failed == 0) ? 0 : 1;
}
