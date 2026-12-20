# HKT Nesting – xếp mảnh vải tự động

Đặt nhiều bộ mảnh rập hoàn chỉnh nhất lên tấm vải 6000 × 1500 mm. Mỗi mảnh chỉ được xoay và tịnh tiến
(không lật), mọi cặp mảnh cách nhau ≥ 1 mm. Đầu vào/đầu ra đúng định dạng JSON của đề (`pieces` → `placements`).
Hỗ trợ cả đa giác lõm lẫn hình tròn. Không dùng mạng, không đọc tên hay kích thước tệp đề.

## Cấu trúc thư mục

```
solver/     bộ giải, C++
  main.cpp       toàn bộ thuật toán
  json.hpp       nlohmann/json 3.11.3 (thư viện header-only, kèm sẵn)
  build.sh       biên dịch, tạo solver/nest
checker/    kiểm tra hợp lệ, Python, độc lập hoàn toàn với bộ giải
  check.py
tools/      tiện ích
  run_all.sh           chạy cả thư mục đề rồi chấm và tổng hợp
  draw.py              vẽ sơ đồ cắt ra SVG
  make_samples.py      sinh web/js/samples.js từ dataset
  bench_results.txt        số liệu bản hiện tại (v4, có ghép cặp)
  bench_results_v3.txt     số liệu bản C++ trước đó
  bench_results_v2_js.txt  số liệu bản JS trước đó
  bench_results_v1.txt     số liệu bản đầu tiên
web/        trang demo, mở bằng trình duyệt
  index.html
  css/style.css
  js/   geometry.js, nest.js (bản JS của cùng thuật toán), validate.js,
        samples.js, worker.js, app.js
  pages/huong-dan.html
  img/favicon.svg
README.md
```

## Dùng

```bash
solver/build.sh                                   # cần g++ hỗ trợ C++17
solver/nest input.json output.json --time 100     # xếp một đề
python3 checker/check.py input.json output.json   # chấm, thoát mã 1 nếu sai
python3 tools/draw.py input.json output.json layout.svg
tools/run_all.sh ~/ITHackathon/train 100 out 4    # chạy cả thư mục
```

Tham số của `solver/nest`:

| Tham số | Mặc định | Ý nghĩa |
|---|---|---|
| `--time` | 100 | giới hạn giây (đề cho tối đa 120) |
| `--patience` | 6 | dừng sớm sau bấy nhiêu vòng liên tiếp không thêm được bộ nào; `0` là chạy hết giờ |
| `--pairs` | 1 | tỉ lệ ghép hai mảnh cùng loại thành một cụm trước khi xếp; `0` là tắt |
| `--cell` | 1 | cỡ ô lưới (mm); `--cellX` `--cellY` đặt riêng từng trục |
| `--ystep` | 1 | bước quét theo chiều cao, tính bằng ô |
| `--angles` | 8 | số góc xoay ứng viên mỗi mảnh |
| `--kys` | 0.7,1.5,0.3 | các mức ưu tiên xếp xuống đáy |
| `--seed` | 12345 | hạt ngẫu nhiên, cùng hạt cho cùng kết quả |
| `-q` | | không in tiến trình ra stderr |

Kết quả JSON in ra stdout nếu không truyền `output.json`, còn dòng tóm tắt luôn ra stderr nên không lẫn vào nhau.

## Trang demo

Mở `web/index.html` bằng trình duyệt, không cần máy chủ. Trang có cả hai chiều: máy xếp giúp, rồi người chỉnh tay.

- **Đầu vào**: chọn một mẫu kèm sẵn, hoặc mở tệp JSON của bạn.
- **Khổ vải**: hai ô “Dài L” và “Rộng W” chỉnh được, tối đa 6000 × 1500 mm theo đề; giá trị lớn hơn bị kẹp lại.
  Đổi khổ thì cận trên theo diện tích được tính lại ngay, và các mảnh đang nằm ngoài khổ mới bị báo vi phạm.
- **Xếp tự động**: bấm “Xếp đến khi hết chỗ”. Máy thêm từng bộ cho tới khi không nhét được bộ nào nữa thì tự
  dừng và nói rõ lý do dừng; ô “Giới hạn an toàn” chỉ để trang không chạy mãi. Có thể bấm “Dừng” bất cứ lúc nào.
  Khi mở qua máy chủ, bộ giải chạy
  trong Web Worker nên trang không đứng; khi mở thẳng từ ổ đĩa, trình duyệt chặn worker nên trang tự chuyển
  sang chạy trên luồng chính và báo trước.
- **Chỉnh tay**: “＋ Thêm cả bộ” đặt nguyên một bộ vào các chỗ trống (có dò va chạm nên thêm xong vẫn hợp lệ);
  bấm vào một loại mảnh để thêm riêng mảnh đó; “Nhân đôi mảnh”. Kéo mảnh để di chuyển, <kbd>R</kbd> xoay 15°
  (<kbd>Shift</kbd>+<kbd>R</kbd> xoay 1°), phím mũi tên dịch 1 mm (giữ <kbd>Shift</kbd> là 10 mm),
  <kbd>Delete</kbd> xoá, <kbd>Ctrl</kbd>+<kbd>Z</kbd> / <kbd>Ctrl</kbd>+<kbd>Y</kbd> hoàn tác và làm lại.
- **Kiểm tra trực tiếp**: mỗi thay đổi đều chạy lại bộ kiểm tra chính xác, đếm vi phạm, viền đỏ mảnh phạm luật,
  liệt kê từng lỗi kèm khoảng cách thực tế.
- **Kết quả**: ô JSON đầu ra tự cập nhật, có nút sao chép và nút tải tệp; ô bên cạnh nạp lại một bố trí có sẵn.

`web/js/nest.js` là bản JavaScript của cùng thuật toán trong `solver/main.cpp`, để trang chạy được trong trình
duyệt. Bản C++ nhanh hơn nhiều lần nên dùng nó khi chấm thật.

## Thuật toán

1. **Góc xoay ứng viên**: 0/90/180/270° và 4 góc làm hộp bao nhỏ nhất (theo bao lồi) nằm ngang.
2. **Raster bảo toàn**: mỗi mảnh đã xoay được phủ bằng các ô lưới 1 mm chứa trọn đa giác nới thêm 0,52 mm.
   Hai mảnh có tập ô rời nhau ⇒ khoảng cách thật ≥ 1,04 mm, nên lời giải luôn hợp lệ với mọi góc xoay.
   Mỗi hàng lưới lưu danh sách khoảng đã chiếm, nên kiểm tra va chạm chỉ là tìm nhị phân trên các khoảng đó.
3. **Bottom-left fill**: với mỗi mảnh (lớn trước), mỗi góc và mỗi vị trí y, tìm x nhỏ nhất bằng cách nhảy qua
   các khoảng bị chiếm. Điểm của một vị trí là `x + ky·y`: vừa ưu tiên sát mép trái, vừa ưu tiên xuống đáy vải.
   Mảnh nhỏ tự lấp vào các lỗ trống.
4. **Ghép cặp mảnh cùng loại**: với mỗi loại mảnh, thử úp hai bản sao vào nhau ở cùng góc hoặc lệch 180°,
   dò vị trí tương đối cho hộp bao chung nhỏ nhất, rồi giữ ba cụm tốt nhất. Khi xếp, hai mảnh cùng loại được
   đặt như một cụm duy nhất, nên phần lõm của mảnh này được mảnh kia lấp vào thay vì bỏ trống.
   Cụm nào không còn chỗ thì tự động tách ra xếp từng mảnh.
5. **Danh mục chiến lược**: mỗi vòng dùng một cặp (thứ tự sắp xếp × trọng số đáy `ky`) trong 3 × 3 tổ hợp
   (diện tích / cạnh dài / hộp bao, `ky` = 0,7 / 1,5 / 0,3); từ vòng thứ 10 thêm nhiễu ngẫu nhiên vào thứ tự.
6. **Tìm số bộ**: thử N bộ, sau mỗi lần bỏ mảnh thừa rồi cố thêm từng bộ một (sửa tăng dần).
   Giữ kết quả tốt nhất, và dừng ngay khi đã `--patience` vòng liên tiếp không thêm được bộ nào.
7. **Kiểm tra chính xác** (`checker/check.py`): biến đổi cứng không lật, nằm trong tấm vải,
   khoảng cách đa giác–đa giác và đa giác–đường tròn ≥ 1 mm (sai số 1e-6), bộ đầy đủ, tính WA.

## Kết quả trên dataset train

20 đề (`set_000000` … `set_000057`, bước 3), 4 đề chạy song song trên cùng một máy.
Mọi lời giải đều qua `checker/check.py`.

| Phiên bản | Tổng số bộ | Cận trên | Tỉ lệ dùng vải | Tổng thời gian |
|---|---|---|---|---|
| v1 – JS, bản đầu (30 s/đề) | 279 | 418 | 66,1 % | 567 s |
| v2 – JS, sửa cách chấm vị trí (30 s/đề) | 329 | 418 | 76,1 % | 600 s |
| v3 – C++, dừng sớm (tối đa 110 s/đề) | 330 | 418 | 76,4 % | 339 s |
| **v4 – C++, thêm ghép cặp mảnh (tối đa 110 s/đề)** | **340** | 418 | **79,0 %** | **366 s** |

Bản v4 xếp thêm 10 bộ so với v3 và nhiều hơn v1 tới 61 bộ. Riêng cơ chế ghép cặp, giữ nguyên mọi thứ khác,
nâng từ 330 lên 339 bộ mà tổng thời gian chỉ còn 160 giây; nới `--patience` từ 3 lên 6 lấy thêm một bộ nữa.
Trung bình 18 giây mỗi đề, đề nhanh nhất 4 giây, đề chậm nhất 96 giây.

### Những thay đổi tạo ra khác biệt
- Chấm vị trí theo **mép trái** thay vì mép phải của mảnh, và thêm **ưu tiên xuống đáy vải** (`x + ky·y`):
  đây là bước nhảy 279 → 329 bộ.
- **Viết lại bằng C++**: mỗi vòng thử nhanh hơn khoảng hai lần, nên cùng chất lượng mà tốn ít thời gian hơn nhiều.
- **Dừng sớm**: đo trên 20 đề, dừng sau 2 vòng không tiến bộ cho đúng 330 bộ như chạy hết 8 vòng,
  mà tổng thời gian chỉ bằng một phần ba. Mặc định để 3 vòng cho chắc.
- **Ghép cặp hai mảnh cùng loại** trước khi xếp: 330 → 339 bộ, đồng thời giảm hơn một nửa thời gian,
  vì mỗi cụm đã chặt sẵn nên bộ giải ít phải thử lại. Ghép toàn bộ (`--pairs 1`) tốt hơn hẳn ghép một nửa
  (`--pairs 0.5` chỉ được 329 bộ).
- Đã thử nhưng **không giúp**: lưới mịn 0,5 / 0,25 mm, 12 và 16 góc xoay, thêm nhiều mức `ky`,
  tăng thời gian lên 110 giây. Điểm nghẽn hiện tại là bản thân chiến lược tham lam.

### Hướng đi tiếp
Ghép cụm ba mảnh trở lên, và ghép hai mảnh **khác loại** bù nhau; nén chặt lời giải bằng hình học chính xác
sau khi xếp (khe hở thật đang là 1,35 mm so với mức cần 1 mm); tìm kiếm cục bộ bằng cách tháo một nhóm mảnh
rồi xếp lại.
