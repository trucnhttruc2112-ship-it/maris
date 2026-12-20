# IT Hackathon 2026 - Xếp sơ đồ cắt vải

Chương trình đọc file JSON bộ rập, xếp nhiều bộ nhất lên tấm vải 6000 x 1500 mm (khe cắt 1 mm, xoay được, không lật), xuất JSON tọa độ đỉnh.

## Cấu trúc

```
solver/main.cpp      code chính (C++17)
solver/clipper/      thư viện Clipper2 (chỉ dùng để nới đa giác 0.5 mm)
solver/json.hpp      thư viện đọc JSON (nlohmann)
checker/check.py     checker tự viết, kiểm tra giống luật của đề (cần shapely)
tools/draw.py        vẽ kết quả ra PNG
tools/run_all.sh     chạy cả thư mục + kiểm tra
```

## Cách chạy

```
bash solver/build.sh
./solver/nest input.json output.json            # mặc định tối đa 100 s
./solver/nest input.json output.json --time 30  # giới hạn 30 s
python3 checker/check.py input.json output.json
python3 tools/draw.py input.json output.json hinh.png
```

Cần: g++ (hỗ trợ C++17), Python 3, `pip install shapely matplotlib`.

## Ý tưởng thuật toán

1. **Nới mảnh 0.504 mm** (Clipper2, góc bo tròn). Hai mảnh đã nới không chạm nhau thì mảnh gốc cách nhau ≥ 1.008 mm, đủ khe 1 mm và còn dư biên an toàn.
2. **Biểu diễn theo cột:** chia trục x thành dải rộng 1 mm. Với mỗi mảnh và mỗi góc xoay, tính phần mảnh nằm trong từng dải, lưu thành các đoạn [y_min, y_max] chính xác (không làm tròn theo y). Tấm vải cũng lưu các khoảng trống theo từng cột. Kiểm tra va chạm chỉ còn là phép giao các đoạn, rất nhanh.
3. **Xếp tham lam:** mảnh to trước. Mỗi mảnh thử các góc xoay (0°, 180°, góc cho hộp bao nhỏ nhất + 90°, 180°, 270°) và tìm vị trí làm trọng tâm lệch trái và xuống dưới nhất. Lặp nhiều lần với thứ tự ngẫu nhiên, mục tiêu luôn là (số bộ tốt nhất + 1).
4. **Dồn trái:** nhấc từng mảnh lên, đặt lại chỗ lệch trái hơn nếu được, để đuôi tấm vải trống hơn.
5. **Tối ưu thêm (GLS):** lấy lời giải n bộ, thêm 1 bộ vào tấm vải dài hơn, rồi rút ngắn dần chiều dài. Mảnh bị chồng được dời tới chỗ ít chồng nhất (thử thêm 12 góc xoay, mỗi 30°), cặp mảnh chồng lâu bị tăng trọng số phạt (Guided Local Search, ý tưởng từ Sparrow 2025). Về được 6000 mm là có thêm 1 bộ.
6. Chạy song song theo số nhân CPU. Dừng khi hết giờ hoặc 40 s không cải thiện.

## Web demo

Mở `web/index.html` bằng trình duyệt (không cần cài gì, chạy được khi không có mạng). Có màn chào, slide giới thiệu, hướng dẫn tự động bằng con trỏ, xem và kiểm tra sơ đồ, so sánh hai kết quả.

## Lưu ý

- Chỉ giữ bộ đủ mảnh. Mảnh dư bị bỏ trước khi ghi file.
- Tọa độ in 10 chữ số thập phân, đỉnh giữ đúng thứ tự đầu vào.
- Hình tròn được xấp xỉ bằng đa giác 96 cạnh bao ngoài, nên luôn an toàn.
- Không dùng tên file hay bố cục dựng sẵn. Mọi thứ đều tính từ input.
