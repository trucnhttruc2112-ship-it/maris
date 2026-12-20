#pragma once

#include "nestra/types.hpp"

#include <string>

namespace nestra {

// Validates an in-memory Solution using official rules (rigid transform directly from original vertices).
ValidationResult validate_solution(const Instance& inst,
                                   const Solution& sol,
                                   double gap = kOfficialGap,
                                   double eps = kOfficialEps);

// Validates an official JSON string (checks structure, rigid-fit via complex rotation, bounds, clearance, sets).
ValidationResult validate_output_json_string(const Instance& inst,
                                             const std::string& json_str,
                                             double gap = kOfficialGap,
                                             double eps = kOfficialEps);

// Serializes solution to official JSON format and validates the EXACT serialized output string.
bool validate_serialized_solution(const Instance& inst,
                                  const Solution& sol,
                                  ValidationResult* out_result = nullptr,
                                  double gap = kOfficialGap,
                                  double eps = kOfficialEps);

} // namespace nestra
