# NESTRA AI — Intelligent Fabric Nesting & Optimization Engine

Hệ thống tối ưu hóa sơ đồ cắt vải (2D Irregular Packing) cấp độ thi đấu cho **IT Hackathon 2026 — HCMIU**.

## Kiến trúc 2 tầng độc lập

1. **Competition Solver Engine (`build/nestra_solver.exe`)**:
   - Thực thi **hoàn toàn offline**, không cần frontend, backend, trình duyệt hay internet.
   - Biên dịch tĩnh bằng **C++20 / MinGW-W64 GCC 14.2.0** (`-O3 -static`).
   - Đọc JSON đầu vào chính thức, xuất JSON đầu ra chuẩn xác (`{"placements":[...]}` với độ chính xác 9 chữ số thập phân, giữ nguyên thứ tự đỉnh gốc, hỗ trợ đa giác lõm đến 256 đỉnh và hình tròn chính xác).
   - Tích hợp sẵn validator độc lập `--validate` mô phỏng chính xác phép khớp cứng bằng trung bình đỉnh & số phức theo đề thi.

2. **Interactive Visualization Platform (`backend/` + `frontend/`)**:
   - **Backend**: FastAPI điều phối `nestra_solver.exe --telemetry` qua SSE (cập nhật tiến trình thực theo thời gian thực, hỗ trợ dừng an toàn và giữ lại nghiệm tốt nhất).
   - **Frontend**: React + TypeScript + Vite + Tailwind CSS với Canvas 2D độ phân giải cao (gốc tọa độ `(0,0)` ở dưới-trái, `+Y` hướng lên), pan/zoom/fit, kéo thả, xoay (`R`), tô màu theo bộ hoặc theo loại mảnh, tô nổi vi phạm, xuất JSON chính thức, và tab **Benchmark** đọc dữ liệu thực từ `results/`.

## Cấu trúc thư mục

```text
nestra-ai/
├── solver/
│   ├── include/nestra/     # Header C++20 (types, geometry, spatial, validator, io, packing, solver)
│   ├── src/                # Triển khai C++20 engine & CLI
│   ├── tests/              # Bộ kiểm thử hình học, cận trên, NFP & specialized solver (69 assertions)
│   └── third_party/        # nlohmann/json.hpp
├── backend/                # FastAPI local server (main.py)
├── frontend/               # React + TypeScript + Vite + Tailwind CSS CAD UI
├── datasets/
│   ├── official/           # 1.000 file huấn luyện chính thức từ GitHub
│   └── synthetic/          # 19 bài test stress (hình tròn, radius=1, tiny 0.01×0.01, 256 đỉnh, L/T/U, exact-fit...)
├── scripts/
│   ├── analyze_dataset.py  # Phân tích thống kê toàn bộ 1.000 file
│   ├── generate_synthetic.py
│   ├── validator.py        # Validator Python độc lập (Shapely + exact circle math)
│   └── benchmark.py        # Benchmark tự động kèm đối chiếu chéo C++ & Python
├── benchmarks/splits.json  # Tập dev (20), dev50 (50) và holdout (40) phân tầng (0 trùng lặp)
├── results/                # Kết quả benchmark thực (CSV + JSON summary)
├── docs/                   # Tài liệu phân tích dữ liệu, thuật toán, báo cáo benchmark, lộ trình Chung kết
├── build.ps1               # Script biên dịch tĩnh Windows
├── CMakeLists.txt          # Cấu hình build CMake đa nền tảng
└── start_app.ps1           # Script khởi chạy nhanh backend + frontend
```

## Hướng dẫn biên dịch

### Windows (PowerShell + MinGW-W64 g++ 14.2.0)

```powershell
.\build.ps1
```

Sinh ra hai file thực thi độc lập:
- `build\nestra_solver.exe`
- `build\nestra_tests.exe`

### Linux / macOS (CMake)

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Chạy Solver offline (CLI)

```powershell
# Chế độ thi đấu (mặc định tối đa 110s, chừa margin an toàn dưới giới hạn 120s)
.\build\nestra_solver.exe datasets\official\train\set_000013.json out.json --mode competition

# Chế độ nhanh (3s) hoặc cân bằng (15s)
.\build\nestra_solver.exe input.json out.json --mode fast
.\build\nestra_solver.exe input.json out.json --mode balanced

# Tùy chỉnh thời gian, số luồng, khe cắt nội bộ, seed, telemetry, checkpoint, stop-file, profile, diag và cờ ablation
.\build\nestra_solver.exe input.json out.json --mode custom --time 30 --threads 4 --slice-ms 5000 --clearance 1.0005 --seed 42 --telemetry --checkpoint ckpt.json --stop-file stop.flag --profile --diag
# Các cờ ablation & tuning: --no-specialized --no-strip-pack --no-overlap-min --no-nfp --no-motifs --no-compaction --no-alns --no-smart-angles --no-contact --alns-slice-ms <ms> --alns-destroy-max <f> --overlap-moves <N> --max-variants <N>

# Kiểm tra tính hợp lệ của file đầu ra bằng validator chính xác
.\build\nestra_solver.exe --validate input.json out.json
```

## Chạy kiểm thử & Benchmark

```powershell
# Unit & adversarial tests C++20
.\build\nestra_tests.exe

# Benchmark có đối chiếu chéo C++ + Python Shapely validator
.venv\Scripts\python.exe scripts\benchmark.py --split dev --tag my_run --mode fast --time 3.0
.venv\Scripts\python.exe scripts\benchmark.py --split dev50 --tag my_run --mode fast --time 5.0
.venv\Scripts\python.exe scripts\benchmark.py --split synthetic --tag my_run --mode fast --time 5.0
.venv\Scripts\python.exe scripts\benchmark.py --split holdout --tag my_run --mode balanced --time 8.0
```

## Khởi chạy giao diện web trực quan

```powershell
.\start_app.ps1
```

Hoặc mở hai terminal:

```powershell
# Terminal 1 — FastAPI Backend
.venv\Scripts\python.exe -m uvicorn backend.main:app --host 127.0.0.1 --port 8000

# Terminal 2 — React Frontend
npm --prefix frontend run dev
```

Mở trình duyệt tại `http://localhost:5173`.

## Tài liệu chi tiết

- [docs/dataset_analysis.md](docs/dataset_analysis.md) — Phân tích 1.000 file huấn luyện chính thức.
- [docs/algorithm_design.md](docs/algorithm_design.md) — Thiết kế hình học chính xác, BitsetGrid & thuật toán tối ưu.
- [docs/benchmark_report.md](docs/benchmark_report.md) — Báo cáo kết quả benchmark thực tế & giới hạn hiện tại.
- [docs/final_round_roadmap.md](docs/final_round_roadmap.md) — Lộ trình mở rộng cho Vòng Chung kết.
