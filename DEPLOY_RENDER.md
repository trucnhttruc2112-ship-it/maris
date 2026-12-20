# Triển khai NESTRA Ultimate lên Render

Thư mục này là một repo triển khai độc lập. Bản nộp Windows và thuật toán xếp của ba engine được giữ nguyên.

## Kiểm thử trước khi triển khai

```sh
docker build -t nestra-render .
docker run --rm --name nestra-render --memory 512m --cpus 1 -p 10000:10000 nestra-render
```

Trong terminal khác, chạy `python tests/smoke_http.py` và mở [demo cục bộ](http://localhost:10000/). Nếu chỉ cần build C++ trên Linux, chạy `bash build_linux.sh` với GCC 12 trở lên. Thư mục `bin/` nhận ba engine, supervisor và validator. Dockerfile build frontend và các binary Release, sau đó khởi động:

```sh
uvicorn backend.main:app --app-dir demo --host 0.0.0.0 --port ${PORT:-10000}
```

Workflow **Linux Docker smoke** build image, chạy container giới hạn tài nguyên, kiểm tra HTTP và chạy Chromium để xác minh nhập, hiển thị và xuất JSON. Fixture garment chính thức chỉ nằm trong thư mục kiểm thử, ngoài Docker context.

## Push và tạo dịch vụ

Tạo một repo GitHub trống. Chạy từ thư mục dự án hiện tại trong PowerShell và thay `OWNER/REPO`.

```powershell
Set-Location .\deploy-render
git init -b main
git add .
git commit -m "Prepare NESTRA for Render"
git remote add origin https://github.com/OWNER/REPO.git
git push -u origin main
```

Khi GitHub Actions báo xanh, tạo **Blueprint** từ repo và nhánh `main`. Nếu tạo Web Service thủ công, chọn **Docker**, dùng gốc repo, Dockerfile `./Dockerfile`, Docker context `.` và health check `/api/health`. Để trống Docker Command để dùng CMD trong image. Blueprint chọn Free và chỉ tự triển khai khi CI qua. [Docker trên Render](https://render.com/docs/docker) · [Cấu hình Blueprint](https://render.com/docs/blueprint-spec)

## Giới hạn vận hành

- FAST dùng DGQT tối đa 3 giây. BALANCED có 12 giây, ưu tiên HKT trên mẫu thường. COMPETITION chọn engine theo hình học trong 25 giây mặc định. SSE báo engine tham gia thực tế. Ca khít biên hoặc chỉ có hình tròn có thể chỉ chạy DGQT.
- Dùng một worker Uvicorn trên mỗi instance. API chỉ nhận một job giải hoặc kiểm tra tại một thời điểm. Request giải tối đa 1 MiB, kết quả mặc định tối đa 4 MiB, không gian địa chỉ mỗi tiến trình C++ mặc định 320 MiB. Các mẫu nhập vượt giới hạn demo nhận lỗi rõ ràng.
- Đặt `NESTRA_COMPETITION_SECONDS=100` trên instance đủ tài nguyên. Nếu tăng `NESTRA_WORKER_MEMORY_MB`, chừa RAM cho Python và bộ đệm JSON. Các cấu hình hosted dùng clearance và seed mặc định.
- Windows dùng binary hiện có qua `NESTRA_BIN_DIR` và thư mục `dist` từ `npm run build`. Kết quả kiểm thử Windows cục bộ gồm FAST 29 bộ, BALANCED 30 bộ trên mẫu garment và COMPETITION 1 bộ với WA 100 mm² trên ca khít biên. Đã thử hủy, ngắt kết nối, giới hạn và tải xuống JSON hợp lệ.
- Máy kiểm thử hiện tại thiếu Docker và WSL. Bước biên dịch GCC Linux, khởi động container và kiểm thử tiến trình POSIX vẫn cần xác nhận trong CI. Chưa tạo dịch vụ Render.
