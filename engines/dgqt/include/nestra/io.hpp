#pragma once

#include "nestra/types.hpp"

#include <string>

namespace nestra {

Instance load_instance_file(const std::string& path);
Instance parse_instance_json(const std::string& json_str);

// Format strictly as official JSON: {"placements":[...]} with >= 9 decimal places, no extra metadata.
std::string serialize_solution_json(const Instance& inst, const Solution& sol, bool pretty = false);
void write_solution_file(const std::string& path, const Instance& inst, const Solution& sol, bool pretty = false);
// Writes to a temporary sibling file and atomically replaces `path` (cross-platform, Windows safe).
void write_solution_file_atomic(const std::string& path, const Instance& inst, const Solution& sol, bool pretty = false);

// Helper to emit a real JSON-line telemetry message to stderr.
void emit_telemetry_json(double elapsed_sec,
                         int best_n,
                         double best_wa,
                         double utilization,
                         int n_upper,
                         const std::string& strategy,
                         uint64_t candidates_evaluated,
                         uint64_t improvements,
                         const std::string& event = "progress");

} // namespace nestra
