export interface PieceDef {
  id: string;
  quantity: number;
  vertices?: [number, number][];
  radius?: number;
}

export interface InputInstance {
  L: number;
  W: number;
  pieces: PieceDef[];
}

export interface PlacementItem {
  set_id: number;
  piece_id: string;
  vertices?: [number, number][];
  center?: [number, number];
}

export interface OutputLayout {
  placements: PlacementItem[];
}

export interface ViolationItem {
  code: string;
  message: string;
  placement_a: number;
  placement_b: number;
  set_id: number;
  piece_id: string;
  value: number;
}

export interface ValidationResult {
  valid: boolean;
  num_sets: number;
  n_upper: number;
  waste_area: number;
  fabric_area: number;
  utilization: number;
  placement_count: number;
  violations: ViolationItem[];
}

export interface TelemetryEvent {
  event: string;
  elapsed_sec?: number;
  best_n?: number;
  best_wa?: number;
  utilization?: number;
  n_upper?: number;
  strategy?: string;
  candidates_evaluated?: number;
  improvements?: number;
  job_id?: string;
  profile?: string;
  stopped?: boolean;
  message?: string;
  output?: OutputLayout;
  validation?: ValidationResult;
}

export interface BenchmarkSummary {
  tag: string;
  split: string;
  mode: string;
  time_limit: number | null;
  count: number;
  valid_count: number;
  validity_rate: number;
  timeout_count: number;
  total_sets: number;
  total_upper: number;
  total_waste_area: number;
  mean_utilization: number;
  mean_runtime_sec: number;
}

export interface BenchmarksResponse {
  summaries: BenchmarkSummary[];
  details: Record<string, Record<string, string>[]>;
}
