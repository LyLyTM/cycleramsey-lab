# cycleramsey-lab

Phòng thí nghiệm chính xác quy mô nhỏ cho **định lý Ramsey chu
trình–clique**: số Ramsey `R(C_m, K_n)` — số đỉnh nhỏ nhất `N` sao cho
mọi đồ thị `N` đỉnh đều chứa chu trình độ dài `m` hoặc tập độc lập cỡ
`n` — bằng `(m-1)(n-1)+1` với mọi `m >= n >= 3`, ngoại lệ duy nhất
`R(C_3, K_3) = 6`. Đây là giả thuyết Erdős–Faudree–Rousseau–Schelp,
được Chen, Zhang & Zhang chứng minh ngắn gọn trong *A short proof of
the cycle--clique Ramsey conjecture*
([arXiv:2612.30807v1](https://arxiv.org/abs/2612.30807v1), nộp
18/12/2026), tránh kiểm tra máy 3.099 trường hợp của bản 41 trang
trước đó.

Toàn bộ chỉ dùng thư viện chuẩn Python; đồ thị là mặt nạ bit kề, đếm
là số nguyên chính xác, tỉ lệ là `Fraction` (float chỉ ở Monte Carlo
có seed ghi rõ). Repo này **không** tái lập chứng minh tổng quát; nó
chứng nhận chính xác bằng backtracking các cặp nhỏ, phân loại cấu
trúc đồ thị "tránh" (không `C_m`, `alpha <= n-1`) tại `N = R-1`, và
kiểm chứng các lemma của chứng minh ở quy mô chính xác.

## Phạm vi đọc bài báo

Đã đọc abstract và toàn văn HTML Mục 1–4: định nghĩa + cận dưới
Chvátal–Harary (hợp rời `n-1` bản sao `K_{m-1}`), Định lý 1.1, Lemma
2.1 (giá trị chéo `m <= 8` + phép rút gọn cộng clique), Lemma 2.2
(đồ thị con cực tiểu `|N[I]| > c|I|`), Lemma 2.3–2.5 (lớp khoảng cách,
clique lớn hơn `k/2` với `k = m-1`), Mục 3 (chu trình dài nhất qua
clique cực đại, Lemma 3.1 rút ngắn, Lemma 3.2–3.3 đường qua phần
ngoài), Mục 4 (tập successor `X`, `A_x`/`B_x`, Lemma 4.1, chọn cặp
độc lập và đếm cuối). Giá trị `R(C_8,K_8) = 50` và lịch sử các trường
hợp `n = 3..7` là số liệu bài báo trích dẫn, chưa tự tái lập; các cặp
tự chứng nhận ở đây là `(3,3), (4,3), (5,3), (6,3), (4,4)`.

## Cài đặt và chạy

```bash
python3 -m unittest discover -s tests        # 28 test, ~18 giây
python3 benchmarks/bench_cycleramsey.py        # 15 bảng, ~79 giây
```

Không cần cài đặt; import trực tiếp `cycleramsey_lab.core`.

## Phát hiện chính (chính xác tuyệt đối trừ khi ghi khác)

- **Chứng nhận hai phía bằng backtracking tô 2 màu cạnh** (đỏ đóng
  `C_m` thì cấm, xanh đóng `K_n` trong phần bù thì cấm), phá đối xứng
  theo bậc đỉnh 0: số đồ thị tránh tại `R-1` / tại `R` là
  `(3,3): 12/0`, `(4,3): 100/0`, `(5,3): 595/0`, `(6,3): 3276/0`,
  `(4,4): 325360/0`. Phá đối xứng giảm nút tìm kiếm 7–29 lần so với
  backtracking thường (đối chiếu cùng đáp số).
- **`n = 3`: cấu trúc cực trị gần như duy nhất.** Mọi đồ thị tránh tại
  `R-1` cho `(4,3), (5,3), (6,3)` đều là cấu trúc cực trị (hợp rời
  hai `K_{m-1}`) hoặc cấu trúc đó cộng đúng một cạnh nối hai khối:
  phân phối khoảng cách sửa `{0: 10, 1: 90}`, `{0: 35, 1: 560}`,
  `{0: 126, 1: 3150}`. Không có đồ thị tránh nào xa hơn 1 cạnh.
- **`(4,4)` giàu cấu trúc hơn hẳn**: 325.360 đồ thị tránh tại `N=9`,
  khoảng cách sửa tới cực trị `{0: 280, 1: 7560, 2: 68040, 3: 158760,
  6: 90720}` — không có khoảng cách 4 hay 5; mọi đồ thị đều có
  `alpha = omega = 3`, `delta = 2`, và 90.720 đồ thị chứa chu trình
  mọi độ dài 3,5,6,7,8,9 (chỉ thiếu `C_4` bị cấm).
- **Bất đối xứng nhiễu một cạnh**: thêm một cạnh nối khối vào cấu
  trúc cực trị vẫn tránh (không tạo `C_m`, `alpha` giữ `n-1`), nhưng
  xóa một cạnh trong khối lập tức tạo tập độc lập cỡ `n` — cực trị
  "chặt" theo hướng xóa, "lỏng" theo hướng thêm, đúng cơ chế đếm
  `n=3` ở trên.
- **Ngoại lệ `(3,3)`**: 12 đồ thị tránh tại `N=5`, một kiểu đẳng cấu
  duy nhất — chu trình `C_5` (và phần bù của nó cũng là `C_5`); công
  thức cho 5 nhưng đáp số thật là 6.
- **Lemma 2.2** kiểm chứng trên toàn bộ 1.024 đồ thị `N=5` với
  `c = 3/2, 2, 5/2, 3`: 0 vi phạm, slack tệ nhất `|N[I]| - c|I|` là
  `1/2` hoặc `1`.
- **Bước lớp Lemma 2.5**: bất đẳng thức cho `p_i >= p_{i-1} + 3 - 6/k`;
  tính nguyên ép bước `+3` ngay từ `k >= 7` (slack `1/7`), chứng minh
  dùng `k >= 8` (slack `1/4`) — ngưỡng `m >= 9` của chứng minh không
  bị ép bởi riêng bước này.
- **Lemma 3.1**: trên toàn bộ 230.191 hợp thành thành phần trừu
  tượng (`k = 8..15`), dichotomy của chứng minh luôn đúng — thành
  phần nhỏ nhất `<= sigma`, hoặc bỏ `sigma-1` đỉnh clique sẽ đóng
  `C_{k+1}` bị cấm; khi điều kiện giai đoạn giữ suốt, bypass tới đúng
  độ dài `k` (88.395 trường hợp, 0 lệch).
- **Lemma 3.3 + đếm cặp cuối**: `3(t-2) > 2(t-1)` với mọi `t >= 5`
  nên đường `d=2` và `d=3` không cùng tồn tại; đếm cặp
  `2t >= k+1` và `t + (k-t+1) = k+1` không vi phạm trên lưới
  `k = 8..30`.
- **Monte Carlo** (seed 7, float): đồ thị ngẫu nhiên `G(N,p)` hầu như
  không bao giờ tránh — tại `(5,3), N=8, p=0.3` đã có
  `P(alpha >= 3) = 1.0000` trong 4.000 mẫu dù `P(C_5)` mới 0,47; phía
  tập độc lập là phía giết đồ thị ngẫu nhiên trước.

## Cấu trúc

- `cycleramsey_lab/core.py` — đồ thị mặt nạ bit, `alpha`/`omega`
  branch-and-bound (Tomita), kiểm tra chu trình, kiểm tra tăng dần
  `creates_cycle`/`creates_clique` (đối chiếu brute-force ngẫu nhiên),
  đếm tránh thường + phá đối xứng + đại diện có trọng số, dạng chuẩn
  đẳng cấu, khoảng cách sửa tới cực trị, kiểm chứng Lemma 2.2/3.1,
  Monte Carlo.
- `tests/test_cycleramsey.py` — 28 test.
- `benchmarks/bench_cycleramsey.py` — 15 bảng.

## English summary

Exact small-scale laboratory for the cycle–clique Ramsey theorem
`R(C_m, K_n) = (m-1)(n-1)+1` (`m >= n >= 3`, exception
`R(C_3,K_3) = 6`), after Chen–Zhang–Zhang, arXiv:2612.30807v1.
Pure standard-library Python; bitmask graphs, exact integer counts,
`Fraction` ratios. Backtracking with symmetry breaking certifies
both sides for `(3,3), (4,3), (5,3), (6,3), (4,4)` (avoiding counts
at `R-1`: 12, 100, 595, 3276, 325360; zero at `R`). For `n = 3`
every avoiding graph at `R-1` is the extremal disjoint union of two
cliques or that plus one cross edge; for `(4,4)` the structure is
far richer (edit distances {0,1,2,3,6}, never 4 or 5). Lemmas 2.2,
2.5 (layer step), 3.1 (shortening dichotomy over 230,191
compositions), 3.3 and the final pair counting are verified exactly
at small scale.

## Giấy phép

MIT.
