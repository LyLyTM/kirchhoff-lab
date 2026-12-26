# kirchhoff-lab

Gõ một xung vào lá của một đồ thị metric và nghe tiếng vọng ở các lá:
đồ thị có khôi phục được không? Lab này đo ở quy mô census kiểm chứng
được — mọi đồ thị đơn tới 5 đỉnh, cây tới 7 đỉnh, đa đồ thị 3 đỉnh —
khi nào đáp ứng biên xác định đồ thị, khi nào không, và nguồn không
duy nhất trông như thế nào.

Nguồn cảm hứng: Aleksandr Kaplun, *Reconstruction of Kirchhoff graphs
with commensurable edge lengths from the boundary response and the
eikonal algebra*, arXiv:2612.40971 (nộp 24/12/2026). Lab chỉ đọc
abstract; hình thức hoá dưới đây là của lab, không tái lập thủ tục hữu
hạn liệt kê mọi đồ thị cùng đáp ứng, đại số eikonal, hai nguồn không
duy nhất hay khẳng định về thế năng chưa biết của tác giả.

## Hình thức hoá

Đồ thị metric hữu hạn, độ dài cạnh nguyên (đơn vị bước sóng), đỉnh
biên là lá (bậc 1). Xung đơn vị phát từ một đỉnh biên lan truyền tốc
độ 1; tại đỉnh bậc `d`, xung tới biên độ `a` qua một nửa-cạnh tán xạ
thành `(2/d − 1)a` quay lại nửa-cạnh đó và `(2/d)a` vào mỗi nửa-cạnh
còn lại — điều kiện Kirchhoff (liên tục + tổng đạo hàm ra bằng 0);
vòng lặp đóng góp hai nửa-cạnh. Đáp ứng biên là dãy biên độ xung tới
các đỉnh biên theo thời gian nguyên, tính exact bằng `Fraction`.
Ba chế độ quan sát: đầy đủ (mọi nguồn × mọi biên), chỉ tự đáp ứng của
từng biên, và một đỉnh biên duy nhất.

## Phát hiện chính

1. **Đỉnh bậc 2 vô hình.** Hệ số phản xạ tại bậc 2 bằng 0, truyền bằng
   1: vị trí chia nhỏ một cạnh không khôi phục được. Census đồ thị đơn
   n=5, độ dài {1,2}: 229 lớp đẳng cấu nén (gộp cạnh qua đỉnh bậc 2)
   còn 168 dạng — 61 lớp chỉ khác nhau ở chỗ chia nhỏ cạnh. Mọi va
   chạm đáp ứng đầy đủ ở census này đều tan sau khi nén.
2. **Toàn bộ biên thì xác định được, và nhanh.** 168 dạng nén cho 168
   đáp ứng đầy đủ phân biệt từ T=14 (T=6: 82, T=8: 135, T=12: 167;
   ứng viên trung bình 4,49 → 1,00). Chỉ tự đáp ứng từng biên gần như
   tốt bằng: 131 tại T=8, đủ 168 tại T=14 — đáp ứng chéo giữa các biên
   gần như không thêm thông tin ở quy mô này.
3. **Một biên duy nhất thì không, vĩnh viễn.** 191 mục (dạng nén, một
   biên phân biệt) chỉ cho 181 đáp ứng; 8 nhóm va chạm (18 mục) không
   tan dù T=80. Quan sát lâu hơn không cứu được thiếu biên.
4. **Nguồn không duy nhất tường minh: cặp lá treo = vòng lặp.** Hai lá
   treo cùng độ dài `l` tại một đỉnh cho đáp ứng hệt vòng lặp độ dài
   `2l` tại đỉnh đó, nhìn từ bất cứ đâu ngoài cấu trúc (kiểm exact
   T=80, l=1,2,3). Chỉ đúng k=2: k=1,3,4,5,6 lá treo đều khác vòng lặp.
   Lệch một lá khỏi commensurable (20 → 21 ở thang ×10) phá vỡ ngay:
   đáp ứng khác tại đúng thời gian về đầu tiên qua lá đó (t=80, biên
   độ 5/9 thay vì 1, thêm xung t=82).
5. **Cây là ngoại lệ dễ.** Census cây Prüfer (n=5 độ dài {1,2,3}: 114
   lớp → 51 nén; n=6 độ dài {1,2}: 98 → 56; n=7 độ dài {1}: 11 → 11):
   một biên duy nhất đã phân biệt mọi mục, không va chạm nào — cấu
   trúc tương đương ở mục 4 cần chu trình/vòng lặp mới xuất hiện.
6. **Đa đồ thị: va chạm quay lại ngay cả với đáp ứng đầy đủ.** Census
   đa đồ thị n=3 (cạnh song song + vòng lặp, độ dài {1,2}): 354 lớp →
   346 dạng nén → 322 đáp ứng, 24 nhóm va chạm từng cặp, tất cả đều là
   đồ thị một lá biên duy nhất — đúng chế độ mục 3, nơi cặp lá
   treo/vòng lặp và họ hàng của nó sống.
7. **Xung đầu tiên đã đọc được một lớp.** Phản hồi đầu tiên tới tại
   `t = 2l` với biên độ `2/d − 1`: đọc trực tiếp độ dài cạnh biên `l`
   (sau nén) và bậc `d` của đỉnh trong đầu tiên. Khôi phục đúng
   191/191 mục census n=5. Đây là bước "xây từ biên vào trong" đầu
   tiên của mọi thủ tục khôi phục.
8. **Chẵn lẻ tố chu trình lẻ, triệt tiêu là thật nhưng hiếm.** Đồ thị
   hai phía (độ dài nguyên) chỉ vọng ở t chẵn; tam giác cho xung t=5
   biên độ 8/9. Triệt tiêu exact — có đường về nhưng tổng biên độ 0 —
   xảy ra ở 110/7640 cặp (mục, t≤40), 26/191 mục có ít nhất một lần;
   ví dụ vòng lặp dài 4 + lá treo triệt tiêu tại t=6, 18, 30 dù số
   đường về là 6, 2448, 1017984.
9. **Đối xứng và bảo toàn kiểm chứng trên toàn census.** Đáp ứng
   thuận nghịch giữa mọi cặp biên bằng nhau exact và năng lượng xung
   đang bay giữ nguyên 1 (ma trận tán xạ `(2/d)J − I` trực giao):
   656 kiểm chứng trên 168 dạng nén, 0 vi phạm.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench             # 10 bảng, ~20 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Giới hạn

Chỉ đọc abstract của bài báo; độ dài cạnh nguyên commensurable và
đỉnh biên là lá là lựa chọn của lab (bài báo xét bước độ dài cho
trước và biên tổng quát hơn). Census nhỏ (n≤7) nên "đáp ứng đầy đủ
xác định đồ thị" là quan sát ở quy mô này, không phải định lý; va
chạm một biên và cặp lá treo/vòng lặp thì là đẳng thức exact kiểm
chứng trực tiếp. Chưa xét thế năng trên cạnh, độ dài vô tỉ thật
(perturbation hữu tỉ ở mục 4 là xấp xỉ của nó), hay thuật toán khôi
phục từng lớp đầy đủ.

## English summary

A toy, exactly-verified census of boundary-response reconstruction
for Kirchhoff metric graphs (inspired by arXiv:2612.40971, abstract
only). Degree-2 vertices are invisible (229 isomorphism classes of
5-vertex graphs with edge lengths {1,2} compress to 168), the full
boundary response distinguishes all 168 compressed forms by time
T=14, but a single boundary leaf does not: 191 distinguished-leaf
items give only 181 responses, with 8 collision groups persisting to
T=80. The explicit non-uniqueness is a pair of equal pendant edges of
length l being indistinguishable from a loop of length 2l; breaking
commensurability splits it immediately. Trees are fully determined
from one leaf in every census tried, while multigraphs (parallel
edges and loops) bring collisions back. All amplitudes are exact
Fractions; reciprocity and energy conservation hold across the whole
census.
