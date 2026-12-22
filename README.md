# ptpa-lab

Mô phỏng chính xác quy mô nhỏ **mảng pixel thời gian lập trình được
(programmable temporal-pixel array, PTPA)**: in hồ sơ pha lên gói sóng
photon đơn để phân phối lại biên độ phổ theo đích mà không mất photon.

Nguồn cảm hứng: Hang-Yu Ge và 17 đồng tác giả, *Synthesizing
single-photon spectra with a programmable temporal-pixel array*,
arXiv:2612.32839 (nộp 20/12/2026). Chỉ đọc abstract; mô hình dưới đây là
**tái dựng tường minh** ở mức DFT rời rạc, không tuyên bố tái lập thực
nghiệm chấm lượng tử của tác giả. Các số của abstract (độ thuần 99,38%,
không phân biệt 95,9%, visibility Hong–Ou–Mandel chỉnh 21,2% → 91,2%
giữa hai photon cách nhau 12,66 ns, 50 mã trải phổ nhiễu chéo trung bình
dưới −10 dB) được đối chiếu định lượng ở các mục 3–6.

## Mô hình tái dựng

Gói sóng rời rạc hoá thành `N ∈ {4, 8}` pixel thời gian, biên độ vào
hữu tỉ `a_j`, hồ sơ pha `φ_j = 2πe_j/M` với `e_j ∈ Z_M`,
`M ∈ {1, 2, 4, 8}` mức pha. Xác suất phổ ở bin `k`:

```
p_k = |Σ_j a_j exp(iφ_j) exp(−2πijk/N)|² / (N Σ_j a_j²)
```

Mọi phasor là lũy thừa của `z = exp(iπ/4)` nên biên độ sống trong
`Z[z]` (`z⁴ = −1`) và mọi xác suất/visibility/nhiễu chéo là phần tử
`a + b√2` của `Q(√2)` — số học chính xác tuyệt đối, float chỉ để in.
Census vét cạn toàn bộ hồ sơ (cố định pha toàn cục `e_0 = 0`), nên các
cực trị dưới đây là chứng minh được ở quy mô này, không phải ước lượng.

## Phát hiện chính

**1. Định hình pha không mất mát; lọc phổ thì mất theo đúng
`1/(N·max t_k)`.** Mọi hồ sơ pha cho `Σ p_k = 1` chính xác (Parseval),
kể cả envelope không đều. Lọc phổ từ đầu vào phẳng tới đích `t` chỉ giữ
được `1/(N·max_k t_k)` photon: đích delta giữ `1/8`, half-half giữ
`1/4`, đều giữ `1`. PTPA đạt cả ba đích đó với L1 = 0 và không mất
photon nào — đây là khác biệt định lượng cốt lõi so với lọc mất mát mà
abstract nhấn mạnh.

**2. Không gian phổ đạt được rất nhỏ và có cấu trúc.** Census: N=4, M=4
cho **15** phổ phân biệt; N=8, M=2 cho **18**; N=8, M=4 cho **875** phổ
từ 16.384 hồ sơ. Half-half hai bin đối diện (0 và 4) đạt chính xác
(hồ sơ `(0,1,0,1,0,1,0,1)`), nhưng half-half hai bin **kề nhau** (0,1)
không đạt được: L1 tối thiểu đúng `3/4 − √2/8 ≈ 0,573`. Phổ đều đạt
chính xác; phổ tam giác lệch tối thiểu `7/16 − √2/8 ≈ 0,261`. Tính kề
của bin đích quan trọng hơn hình dạng đích.

**3. Envelope không đều đặt trần cứng mà độ phân giải pha không gỡ
được.** Với envelope `[1,2,3,4,4,3,2,1]`, nồng độ một bin tối đa của
mọi hồ sơ pha là `(Σa)²/(NΣa²) = 5/6`, và phổ đều lệch L1 tối thiểu
`1/4 + √2/60 ≈ 0,274` (so với 0 khi envelope đều). Trần này chỉ phụ
thuộc hình dạng gói sóng vào.

**4. Visibility bị lượng tử hoá theo độ phân giải pha — có khoảng
trống ngay dưới 1.** N=8: M=2 có 5 giá trị V, M=4 có 15, M=8 có 156.
Giá trị lớn nhất dưới 1 là `25/32 = 78,125%` (M=4, một pixel lệch π/2)
và `25/32 + 7√2/64 ≈ 93,59%` (M=8, một pixel lệch π/4): không hồ sơ
nào cho V trong `(78,125%, 100%)` ở M=4. Giá trị M=8 gần nhất với
21,2% của abstract là `1/8 + √2/16 ≈ 21,34%`; gần nhất với 91,2% là
`5/8 + 3√2/16 ≈ 89,02%`. Muốn chỉnh V mịn gần 1 cần M lớn hoặc N lớn,
không chỉ cần "đủ pixel".

**5. Chuyển hồ sơ giữa hai photon: pixel chậm nhất quyết định.**
Khi mảng chuyển từ ramp k=1 sang phẳng và `s` pixel đã ổn định, V so
với photon đích phụ thuộc pixel nào còn trễ: với `s = 7/8` pixel đã
xong, V vẫn có thể chỉ `9/16 = 56,25%` nếu pixel trễ là pixel giữ pha
π, hoặc `1` nếu pixel trễ vốn giữ pha 0. Ngân sách 12,66 ns của
abstract vì vậy phải tính theo pixel chậm nhất có pha đích khác xa pha
cũ, không theo tỉ lệ pixel đã xong.

**6. Quantum beats cần phổ chồng chập ít nhất hai bin.** Hai photon
half-half (bin 0,4) cho V(τ) = 1, 0, 1, 0 theo độ trễ nguyên pixel.
Hai phổ delta rời nhau cho V(τ) = 0 mọi τ — không có beats. Envelope
không đều làm phổ rò sang mọi bin và **hồi sinh beats**: phẳng vs
ramp-1 với envelope trên cho V = 0,276 → 0,236 → 0,138 → 0,041 → 0 tại
τ = 0..4. Beats quan sát được là dấu hiệu của chồng chập phổ, không
chỉ của lệch phổ.

**7. Mã trải phổ: tiêu chí trung bình yếu hơn nhiều so với tiêu chí
max, và chặn Welch cấm 50 mã ở N=8.** Mã Walsh nhị phân: 8 mã nhiễu
chéo đúng 0. Greedy theo nhiễu chéo **trung bình** < 1/10 (−10 dB) ở
N=8, M=4 dựng được **32 mã** (trung bình ≈ 0,09999, sát chặn Welch
`3/31 ≈ 0,0968`) nhưng cặp tệ nhất nhiễu chéo tới `9/16 = 56%`.
Greedy theo **max** < 1/10 chỉ được **9 mã**. Chặn Welch
`(K−N)/(N(K−1))` cho thấy 50 mã trung bình dưới −10 dB cần chiều phổ
hiệu dụng `N ≥ 9` (ở N=8 chặn là `3/28 ≈ 0,107 > 0,1`; K ≤ 35 là điều
kiện cần). Con số 50 mã của abstract vì vậy hàm ý số bin phổ hiệu dụng
ít nhất 9 — một kiểm tra nhất quán độc lập với chi tiết thực nghiệm.

**8. Nhiễu pha phá độ thuần nhanh hơn phá visibility.** Lỗi pha i.i.d.
±π/2 với tổng xác suất `e`: `E[V] = 1/N + (1−1/N)(1−e)²` nhưng độ
thuần của trạng thái trung bình là `1/N + (1−1/N)(1−e)⁴`. Ở N=8:
`e = 1/20` cho V ≈ 91,47% (cỡ 91,2% của abstract) nhưng độ thuần chỉ
≈ 83,77%; `e = 1/50` cho V ≈ 96,54% (cỡ 95,9%) và độ thuần ≈ 93,21%.
Độ thuần 99,38% của abstract do đó không thể cùng nguồn nhiễu pha với
visibility 95,9% trong mô hình này — hai con số đo hai cơ chế khác
nhau (đa photon vs lệch mode), và gộp chúng thành một "chất lượng"
duy nhất sẽ sai.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test, ~35 giây
python3 -m benchmarks.benchmark         # in các bảng số trong README
```

Thư viện chuẩn thuần, Python ≥ 3.10. Tác giả: Ly Ly.

## English summary

Exact small-scale simulation of a programmable temporal-pixel array
(PTPA) for single-photon spectral shaping, inspired by
arXiv:2612.32839 (abstract only; explicit DFT reconstruction, N ∈ {4,8}
pixels, M ∈ {1,2,4,8} phase levels, exact Q(√2) arithmetic). Findings:
phase-only shaping is lossless (Parseval) while spectral filtering to
target t keeps only 1/(N·max t); only 875 distinct spectra at N=8, M=4,
with adjacent-bin half-half unreachable (min L1 = 3/4 − √2/8) while
opposite-bin half-half and uniform are exact; a non-uniform envelope
caps single-bin concentration at (Σa)²/(NΣa²) = 5/6 regardless of phase
resolution; HOM visibility is quantised with a gap below 1 (largest
value under 1 is 25/32 at M=4, 25/32 + 7√2/64 at M=8); reconfiguration
visibility is set by the slowest pixel, not the settled fraction;
quantum beats require spectral overlap in ≥2 bins and are revived by
envelope leakage; 50 spread-spectrum codes with average crosstalk
below −10 dB need effective spectral dimension ≥ 9 by the Welch bound
(greedy average-criterion book at N=8 reaches 32 codes but tolerates a
9/16 worst pair, max-criterion only 9); iid phase noise degrades purity
as (1−e)⁴ but visibility as (1−e)², so the abstract's 99.38% purity and
95.9% indistinguishability cannot share one phase-noise source.
