#pragma once

#include "nestra/types.hpp"

namespace nestra {

SolverConfig make_mode_config(SolverMode mode, double custom_time_sec = 110.0);

// Runs the complete anytime hybrid optimization engine and returns a guaranteed-valid Solution.
Solution solve_instance(const Instance& inst, const SolverConfig& cfg, Solution* out_backup = nullptr);

} // namespace nestra
