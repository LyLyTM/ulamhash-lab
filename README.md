# ulamhash-lab

Độ méo LSH của Ulam similarity (LCS chuẩn hoá giữa hai bảng xếp hạng):
census exact mọi hoán vị `n <= 6` cho nhiều họ hash tự hình thức hoá,
trộn (mixture) các họ với trọng số hữu tỉ kiểm chứng exact, và đo ở
quy mô lớn `n` tới 1024 trên các họ hoán vị có cấu trúc/ngẫu nhiên.

**English summary.** Exact census (`n <= 6`, collision probabilities as
`Fraction`) of hash families approximating Ulam similarity
`s = LCS/n` from below, plus exact large-`n` measurements. Findings:
the one-directional record-scan hash collides with positive probability
iff the relative permutation starts with element 0 (support exactly
`(n-1)!` of `n!`), and on its support `s/p` stays in `[5/6, 5/3]` at
`n = 6` while `p = 0` for 600/720 permutations; alternating record scans
reusing the same priorities collapse at depth 2 to the global-minimum
element, and fresh-priority alternating scans overshoot `s` badly on
low-similarity pairs (reverse pair at `n = 64`: `p ≈ 0.12–0.27` against
`s = 1/64`). The `k`-subset-order hash never violates `p <= s` in the
census for `k >= 3` but has scaled distortion 10 at `n = 6` and many
zero-collision pairs; at large `n` it is broken in opposite directions
by decreasing blocks of size 4 (`s/p ≈ 1/4` for every `k <= 6` at
`n = 1024`, i.e. `p` far above `s`) and by block-swap / grid-transpose
pairs (`s/p` grows like `2^(k-1)` / reaches 20.6 at `k = 6`,
`n = 1024`). Mixtures of the families with rational weights achieve
exact distortion `D = 1, 8/5, 9/5, 2` at `n = 3, 4, 5, 6`
(`s/D <= p <= s` for every permutation, verified exactly); `D = 1` at
`n = 3` is optimal, with weights trivial `1/3`, pair-order `1/2`,
parity `1/6` giving `p = s` identically. Standard library only.

## Nguồn và phạm vi

- Bài báo: Ming Yang, *How Much Common Order Can a Hash Preserve? The
  LSH Distortion of Ulam Similarity*, arXiv:2612.40672 (nộp
  24/12/2026), https://arxiv.org/abs/2612.40672.
- Lab này **chỉ đọc abstract**: không tái lập định nghĩa hash
  record-scan luân phiên hai chiều của bài báo, chứng minh cận dưới
  qua phân phối phụ thuộc hướng cây ngẫu nhiên, hay kiểm chứng Lean 4
  (cần toàn văn). Abstract khẳng định: độ méo nhân tối ưu dưới tuyến
  tính nhưng số mũ đa thức bằng một, nằm giữa
  `n exp(-180 (log n)^(2/3))` và `8192 n log log n / log n` với `n` đủ
  lớn; cận dưới đúng cả cho tích trong hai ánh xạ đặc trưng vào hình
  cầu đơn vị; hash luân phiên record scan hai chiều đạt thứ tự tốt
  nhất trong họ với `Theta(log log n)` lần quét. Lab tự hình thức hoá
  các họ hash hữu hạn quanh hiện tượng đó và đo ở quy mô nhỏ/lớn —
  các họ dưới đây là của lab, không phải của bài báo.

## Mô hình của lab

Hai bảng xếp hạng là hoán vị của `{0, ..., n-1}`; đổi nhãn theo bảng
thứ nhất đưa về cặp (đồng nhất, `sigma`), và
`s(sigma) = LIS(sigma)/n`. Một họ hash có xác suất va chạm
`p(sigma)`; mục tiêu kiểu bài báo là `p <= s` mọi `sigma` (xấp xỉ từ
dưới) với độ méo `D` nhỏ nhất sao cho `s/D <= p`. Với một họ đơn lẻ
lab báo cáo thêm độ méo sau khi co giãn tối ưu `p -> c p`
(`c = min s/p`), số vi phạm `p > s` và số cặp `p = 0`.

Các họ (seed đều trên không gian hữu hạn, `p` exact dạng `Fraction`
trong census `n <= 6`):

- `trivial`: hash hằng, `p = 1`.
- `position`: seed vị trí `i`, hash là phần tử tại `i`;
  `p = (#điểm cố định)/n <= s` luôn đúng vì điểm cố định tạo dãy tăng.
- `ksub{k}`: seed tập con `k` phần tử, hash là thứ tự của chúng;
  `p = (#tập con tăng trong sigma)/C(n,k)`, tính exact ở `n` lớn bằng
  DP BIT đếm dãy con tăng độ dài `k`.
- `record1`: seed thứ tự ưu tiên ngẫu nhiên, hash là dãy record
  (cực tiểu trái-sang-phải của ưu tiên) khi quét bảng xếp hạng.
- `cutpartition`: seed tập con `S`, hash là thứ tự trong `S` và trong
  phần bù.
- `parity`, `first`, `prefixset{m}`: chẵn lẻ hoán vị, phần tử đầu,
  tập `m` phần tử đầu.
- Mixture: chọn họ theo trọng số hữu tỉ; trọng số tìm bằng LP float
  (scipy/HiGHS, chỉ ở bước khám phá) rồi kiểm chứng exact bằng
  `Fraction` trong test — thư viện và test chỉ dùng thư viện chuẩn.

## Phát hiện chính

1. **Record scan một chiều: support hẹp, tỉ số chặt.** `p > 0` khi và
   chỉ khi `sigma_0 = 0` trong toàn census `n <= 6` (support đúng
   `(n-1)!`; chiều cần thiết vì hash của bảng đồng nhất luôn bắt đầu
   bằng phần tử 0). Trên support, `s/p` nằm trong `[5/6, 5/3]` tại
   `n = 6` (độ méo co giãn 2, tốt nhất trong các họ đơn lẻ), nhưng
   `p = 0` cho 600/720 hoán vị và vẫn có 13 vi phạm `p > s` nhỏ.
   Hash này "đúng tỉ lệ" ở nơi nó sống và im lặng ở nơi khác — đúng
   chỗ mixture phải bù bằng họ khác.
2. **Luân phiên record scan ngây thơ sụp đổ.** Dùng lại cùng ưu tiên,
   quét ngược dãy record (ưu tiên giảm dần) chỉ giữ phần tử cuối:
   độ sâu `>= 2` hash hằng bằng phần tử ưu tiên nhỏ nhất, `p = 1`
   (chứng minh trong test mọi `n <= 6`). Đổi ưu tiên mới mỗi độ sâu
   (Monte Carlo, `n = 64`) thì `p` tăng theo độ sâu nhưng vượt `s`
   rất xa ở cặp tương đồng thấp: cặp đảo ngược `s = 1/64` có
   `p ≈ 0,12` (độ sâu 2) tới `0,27` (độ sâu 6); block giảm dần cỡ 4
   `s = 1/4` có `p ≈ 0,51–0,66`. Co giãn xuống để hết vi phạm thì
   cặp block-swap (`s = 1/2`, `p ≈ 0,18–0,33`) chịu độ méo lớn —
   hình thức hoá này không tự nó cho xấp xỉ từ dưới tốt, khác với
   khẳng định của abstract về họ record-scan của bài báo (định nghĩa
   gốc cần toàn văn).
3. **`ksub{k}`: `k = 2` vi phạm, `k >= 3` không vi phạm trong census
   nhưng méo và nhiều số 0.** `ksub2` vi phạm `p > s` ở 267/720
   hoán vị `n = 6`; `ksub3`/`ksub4` không vi phạm nào `n <= 6` nhưng
   độ méo co giãn 10 và `p = 0` cho 132/513 hoán vị. `cutpartition`
   không vi phạm nhưng độ méo co giãn 26,7 tại `n = 6` — tệ nhất.
   `position` không bao giờ vi phạm, độ méo co giãn `n - 1`, nhưng
   `p = 0` mỗi khi không điểm cố định.
4. **Ở quy mô lớn, `ksub{k}` bị phá hai phía ngược nhau.** Block giảm
   dần cỡ 4 (`s = 1/4`): `s/p ≈ 0,25` cho mọi `k <= 6` tại
   `n = 1024`, tức `p` gần 1 — hash thứ tự tập con gần như luôn va
   chạm dù LCS chỉ `n/4`. Ngược lại block-swap (`s = 1/2`):
   `s/p ≈ 2^(k-1)` (16,2 tại `k = 6`, `n = 1024`); grid-transpose
   (`s ≈ 1/sqrt(n)`): `s/p` đi từ 0,12 (`k = 2`, vi phạm) qua 1,06
   (`k = 4`) tới 20,6 (`k = 6`) tại `n = 1024` — `k` phải tăng theo
   `n` mới hết vi phạm mà không méo quá tay, đúng cơ chế khiến độ
   méo tối ưu tăng theo `n` trong abstract. Hoán vị ngẫu nhiên
   (`s ≈ 0,058` tại `n = 1024`): `k = 3` còn vi phạm (`s/p ≈ 0,37`),
   `k = 4` cho `s/p ≈ 1,5`, `k = 5` cho `≈ 7,7`.
5. **Mixture đạt độ méo exact nhỏ ở `n` nhỏ, `n = 3` tối ưu.**
   Trọng số hữu tỉ trong `MIXTURES` cho `s/D <= p <= s` mọi hoán vị
   với `D = 1` (`n = 3`), `8/5` (`n = 4`), `9/5` (`n = 5`), `2`
   (`n = 6`), kiểm chứng exact; cận đạt được trong census. Tại
   `n = 3`, `p = s` đồng nhất (trivial `1/3` + `ksub2` `1/2` +
   parity `1/6`) nên tối ưu tuyệt đối. Trọng số `trivial` luôn đúng
   `1/n` — bị ép bởi cặp đảo ngược `s = 1/n`. Đây là cận trên cho độ
   méo tối ưu ở `n <= 6` trong họ mixture này; lab không khẳng định
   tối ưu cho `n >= 4` (LP float gợi ý các trọng số trên là tối ưu
   trong họ, nhưng đó là bằng chứng số, không phải chứng chỉ exact).
6. **Census LIS:** `E[s]` giảm 0,75 / 0,67 / 0,60 / 0,56 / 0,52 /
   0,50 / 0,47 tại `n = 2..8` — ở `n` nhỏ tương đồng điển hình còn
   cao, nên độ méo nhỏ ở mục 5 không mâu thuẫn với độ méo ~`n/log n`
   tiệm cận của abstract; cơ chế phá vỡ chỉ lộ ở `n` lớn (mục 4).

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test
python3 -m benchmarks.bench                # 10 bảng, ~10 giây
```

Thư viện chuẩn thuần. Census exact `n <= 6`; `ksub` ở `n` lớn exact
bằng DP đếm dãy con tăng; record-scan độ sâu > 1 là Monte Carlo có
seed (4000 lượt, ghi rõ trong bảng).

## Việc tiếp theo (v0.2)

- Đọc toàn văn: định nghĩa record-scan luân phiên gốc, đối chiếu độ
  méo theo độ sâu của bài báo với hai hình thức hoá của lab.
- Cận dưới exact cho độ méo tối ưu tại `n = 4, 5` (chứng chỉ đối ngẫu
  LP hữu tỉ hoặc lập luận đếm cặp), thay bằng chứng LP float.
- Mixture ở `n = 7, 8` bằng lấy mẫu ràng buộc + kiểm chứng trên mẫu
  đối kháng; họ hash theo cây ngẫu nhiên như gợi ý cận dưới của
  abstract.
- Đặc trưng hoá support/tỉ số của `record1` khi `n` lớn (điều kiện
  `sigma_0 = 0` có đủ mọi `n` không, `s/p` trên support bị chặn?).
