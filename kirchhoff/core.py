"""Đáp ứng biên của đồ thị metric Kirchhoff: khôi phục được tới đâu?

Hình thức hoá của lab (chỉ đọc abstract arXiv:2612.40971): đồ thị metric
hữu hạn, cạnh có độ dài nguyên (đơn vị bước sóng), đỉnh biên là lá
(bậc 1). Một xung đơn vị phát từ một đỉnh biên lan truyền với tốc độ 1;
tại đỉnh bậc d, xung tới biên độ a qua một nửa-cạnh tán xạ thành
(2/d - 1) a quay lại nửa-cạnh đó và (2/d) a vào mỗi nửa-cạnh còn lại
(điều kiện Kirchhoff: liên tục + tổng đạo hàm ra bằng 0; vòng lặp đóng
góp hai nửa-cạnh). Đáp ứng biên là dãy biên độ xung tới các đỉnh biên
theo thời gian nguyên. Mọi biên độ tính exact bằng Fraction.

Câu hỏi của lab: đáp ứng biên xác định đồ thị tới mức nào ở quy mô
census kiểm chứng được — nguồn không duy nhất nào xuất hiện (chia nhỏ
cạnh qua đỉnh bậc 2, cặp lá treo so vòng lặp), cần bao lâu quan sát,
và một đỉnh biên duy nhất thua toàn bộ biên ra sao.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
import heapq


# ---------- mô hình xung ----------

def half_edges(n, edges):
    """Danh sách nửa-cạnh tại mỗi đỉnh: (half_id, đỉnh_kia, độ_dài, half_kia).

    Cạnh i = (u, v, L) cho nửa-cạnh 2i tại u và 2i+1 tại v; xung rời đỉnh
    theo một nửa-cạnh sẽ tới đỉnh kia qua nửa-cạnh đối diện sau L bước.
    Vòng lặp (u == v) đóng góp cả hai nửa-cạnh tại cùng một đỉnh.
    """
    halves = [[] for _ in range(n)]
    for i, (u, v, L) in enumerate(edges):
        halves[u].append((2 * i, v, L, 2 * i + 1))
        halves[v].append((2 * i + 1, u, L, 2 * i))
    return halves


def degrees(n, edges):
    return [len(h) for h in half_edges(n, edges)]


def scatter_coeffs(d):
    """(hệ số phản xạ, hệ số truyền) tại đỉnh bậc d."""
    return F(2, d) - 1, F(2, d)


def response(n, edges, boundary, T, source):
    """Đáp ứng biên khi phát xung đơn vị từ đỉnh biên `source` (lá).

    Trả dict {đỉnh_biên: [biên độ tới tại t=0..T]}; t=0 là xung phát,
    không ghi. Đỉnh biên phản xạ như lá Kirchhoff (hệ số 1) và vẫn ghi
    các xung tới sau đó.
    """
    halves = half_edges(n, edges)
    deg = [len(h) for h in halves]
    if deg[source] != 1:
        raise ValueError("đỉnh phát phải là lá (bậc 1)")
    arr = [defaultdict(F) for _ in range(T + 1)]
    arr[0][(source, halves[source][0][0])] = F(1)
    rec = {b: [F(0)] * (T + 1) for b in boundary}
    for t in range(T + 1):
        for (v, hin), a in arr[t].items():
            if not a:
                continue
            if v in rec and t > 0:
                rec[v][t] += a
            refl, trans = scatter_coeffs(deg[v])
            for (h, w, L, oh) in halves[v]:
                c = refl if h == hin else trans
                if c and t + L <= T:
                    arr[t + L][(w, oh)] += a * c
    return rec


def signature(n, edges, boundary, T, mode="full"):
    """Chữ ký đáp ứng không phụ thuộc nhãn đỉnh biên.

    mode="full": mỗi nguồn ghi (tự đáp ứng, đa tập đáp ứng tới biên khác);
    mode="diag": chỉ tự đáp ứng của từng đỉnh biên.
    """
    per = []
    for s in boundary:
        rec = response(n, edges, boundary, T, s)
        if mode == "diag":
            per.append((tuple(rec[s]),))
        elif mode == "full":
            per.append((tuple(rec[s]),
                        tuple(sorted(tuple(rec[b]) for b in boundary
                                     if b != s))))
        else:
            raise ValueError(mode)
    return tuple(sorted(per))


def single_signature(n, edges, source, T):
    """Đáp ứng tự thân khi chỉ có một đỉnh biên được quan sát."""
    return tuple(response(n, edges, (source,), T, source)[source])


def path_counts(n, edges, source, T):
    """Số đường đi của xung quay về nguồn tại từng t (bỏ qua biên độ).

    Đường qua đỉnh bậc 2 theo hướng quay lại có hệ số tán xạ 0 nên
    không đếm; mọi đường còn lại đều mang biên độ khác 0 riêng lẻ, nên
    đáp ứng bằng 0 tại t mà path_counts[t] > 0 nghĩa là triệt tiêu thật.
    """
    halves = half_edges(n, edges)
    deg = [len(h) for h in halves]
    arr = [defaultdict(int) for _ in range(T + 1)]
    arr[0][(source, halves[source][0][0])] = 1
    rec = [0] * (T + 1)
    for t in range(T + 1):
        for (v, hin), a in arr[t].items():
            if v == source and t > 0:
                rec[t] += a
            for (h, w, L, oh) in halves[v]:
                if deg[v] == 2 and h == hin:
                    continue
                if t + L <= T:
                    arr[t + L][(w, oh)] += a
    return rec


def energy_in_flight(n, edges, source, T):
    """Năng lượng xung đang bay ngay sau tán xạ tại từng t (exact).

    Ma trận tán xạ (2/d)J - I trực giao nên tổng bình phương biên độ
    các xung đang bay bảo toàn; hàm này kiểm chứng điều đó bằng số.
    """
    halves = half_edges(n, edges)
    deg = [len(h) for h in halves]
    arr = [defaultdict(F) for _ in range(T + 1)]
    arr[0][(source, halves[source][0][0])] = F(1)
    series = []
    for t in range(T + 1):
        for (v, hin), a in list(arr[t].items()):
            if not a:
                continue
            refl, trans = scatter_coeffs(deg[v])
            for (h, w, L, oh) in halves[v]:
                c = refl if h == hin else trans
                if c and t + L <= T:
                    arr[t + L][(w, oh)] += a * c
        # xung còn bay sau t: mọi xung tới ở thời điểm > t đã được hẹn;
        # xung hẹn quá T bị cắt nên chỉ đúng khi T đủ lớn so với t.
        series.append(sum(a * a for tt in range(t + 1, T + 1)
                          for a in arr[tt].values()))
    return series


def first_return(rec):
    """Từ tự đáp ứng, đọc (khoảng cách tới đỉnh rẽ đầu tiên, bậc của nó).

    Xung phản hồi đầu tiên tới tại t = 2l với biên độ 2/d - 1, trong đó
    l là độ dài cạnh biên (sau khi nén đỉnh bậc 2) và d là bậc đỉnh
    trong đầu tiên; biên độ 1 ứng với d = 1 (đầu mút của một đường đi).
    Trả None nếu không có phản hồi trong cửa sổ.
    """
    for t in range(1, len(rec)):
        if rec[t]:
            if t % 2:
                raise ValueError("phản hồi đầu tiên phải ở thời gian chẵn")
            amp = rec[t]
            d = F(2, 1) / (1 + amp)
            if d.denominator != 1:
                raise ValueError("biên độ đầu tiên không ứng với bậc nguyên")
            return t // 2, int(d)
    return None


# ---------- nén đỉnh bậc 2 (chia nhỏ cạnh) ----------

def compress(n, edges, boundary):
    """Loại đỉnh bậc 2 không phải biên, gộp hai cạnh kề thành một.

    Đỉnh bậc 2 có hệ số phản xạ 0 và truyền 1: nó vô hình với sóng, nên
    vị trí chia nhỏ một cạnh không khôi phục được từ đáp ứng biên.
    Nén có thể tạo cạnh song song hoặc vòng lặp.
    """
    edges = [list(e) for e in edges]
    alive = set(range(n))
    boundary = set(boundary)
    changed = True
    while changed:
        changed = False
        deg = defaultdict(int)
        inc = defaultdict(list)
        for idx, (u, v, _l) in enumerate(edges):
            if u == v:
                deg[u] += 2
                inc[u].append(idx)
            else:
                deg[u] += 1
                deg[v] += 1
                inc[u].append(idx)
                inc[v].append(idx)
        for v in sorted(alive):
            if v not in boundary and deg[v] == 2 and len(inc[v]) == 2:
                i, j = inc[v]
                u1, w1, l1 = edges[i]
                u2, w2, l2 = edges[j]
                a = w1 if u1 == v else u1
                b = w2 if u2 == v else u2
                edges = [e for k, e in enumerate(edges) if k not in (i, j)]
                edges.append([a, b, l1 + l2])
                alive.discard(v)
                changed = True
                break
    remap = {v: i for i, v in enumerate(sorted(alive))}
    return (len(alive),
            [(remap[u], remap[v], l) for u, v, l in edges],
            tuple(sorted(remap[b] for b in boundary)))


# ---------- dạng chuẩn tắc (đẳng cấu đồ thị metric có biên) ----------

def canon_key(n, edges, boundary):
    """Khóa chuẩn tắc của đa đồ thị metric + tập biên (bất biến đổi nhãn).

    Tinh chỉnh màu (color refinement) thu hẹp hoán vị phải xét; khóa là
    mã hoá ma trận độ dài (đa tập độ dài từng cặp đỉnh, vòng lặp trên
    đường chéo) nhỏ nhất theo thứ tự từ điển trong các hoán vị giữ màu.
    """
    cell = [[() for _ in range(n)] for _ in range(n)]
    tmp = defaultdict(list)
    for u, v, l in edges:
        tmp[(min(u, v), max(u, v))].append(l)
    for (u, v), ls in tmp.items():
        cell[u][v] = cell[v][u] = tuple(sorted(ls))
    color = [(1 if i in boundary else 0,
              tuple(sorted(cell[i][j] for j in range(n) if cell[i][j])))
             for i in range(n)]
    for _ in range(n):
        sig = [(color[i],
                tuple(sorted((color[j], cell[i][j])
                             for j in range(n) if cell[i][j])))
               for i in range(n)]
        uniq = sorted(set(sig), key=repr)
        rank = {s: k for k, s in enumerate(uniq)}
        new = [rank[s] for s in sig]
        same = all((new[i] == new[j]) == (color[i] == color[j])
                   for i in range(n) for j in range(n))
        color = new
        if same:
            break
    classes = defaultdict(list)
    for i, c in enumerate(color):
        classes[c].append(i)
    groups = [classes[c] for c in sorted(classes)]
    best = None
    for combo in product(*[permutations(g) for g in groups]):
        p = [v for grp in combo for v in grp]
        enc = tuple(cell[p[i]][p[j]] for i in range(n) for j in range(i, n))
        bmask = tuple(1 if p[i] in boundary else 0 for i in range(n))
        key = (enc, bmask)
        if best is None or key < best:
            best = key
    return best


def _connected_leaves(n, edges):
    """Trả tuple lá nếu đồ thị liên thông, mọi đỉnh bậc >= 1, có lá."""
    deg = degrees(n, edges)
    if min(deg) == 0:
        return None
    adj = defaultdict(list)
    for u, v, _l in edges:
        if u != v:
            adj[u].append(v)
            adj[v].append(u)
    stack, vis = [0], {0}
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in vis:
                vis.add(y)
                stack.append(y)
    if len(vis) < n:
        return None
    boundary = tuple(i for i in range(n) if deg[i] == 1)
    return boundary or None


def census_simple(n, lengths):
    """Mọi lớp đẳng cấu đồ thị đơn liên thông n đỉnh, độ dài trong
    `lengths`, có ít nhất một lá; biên = mọi lá. Trả list (edges, boundary).
    """
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    canon = {}
    for combo in product([0] + list(lengths), repeat=len(pairs)):
        edges = [(i, j, l) for (i, j), l in zip(pairs, combo) if l]
        boundary = _connected_leaves(n, edges)
        if boundary is None:
            continue
        k = canon_key(n, edges, boundary)
        if k not in canon:
            canon[k] = (edges, boundary)
    return list(canon.values())


def census_trees(n, lengths):
    """Mọi lớp đẳng cấu cây metric n đỉnh qua dãy Prüfer."""
    canon = {}
    codes = product(range(n), repeat=n - 2) if n > 2 else [()]
    for code in codes:
        deg = [1] * n
        for c in code:
            deg[c] += 1
        d = deg[:]
        leaves = [i for i in range(n) if d[i] == 1]
        heapq.heapify(leaves)
        tedges = []
        for c in code:
            leaf = heapq.heappop(leaves)
            tedges.append((leaf, c))
            d[leaf] -= 1
            d[c] -= 1
            if d[c] == 1:
                heapq.heappush(leaves, c)
        tedges.append((heapq.heappop(leaves), heapq.heappop(leaves)))
        boundary = tuple(i for i in range(n) if deg[i] == 1)
        for ls in product(lengths, repeat=n - 1):
            edges = [(u, v, l) for (u, v), l in zip(tedges, ls)]
            k = canon_key(n, edges, boundary)
            if k not in canon:
                canon[k] = (edges, boundary)
    return list(canon.values())


def census_multi(n):
    """Mọi lớp đẳng cấu đa đồ thị n đỉnh: mỗi cặp đỉnh (kể cả vòng lặp)
    có 0, 1 hoặc 2 cạnh độ dài 1/2; biên = mọi lá."""
    slots = [(i, j) for i in range(n) for j in range(i, n)]
    opts = [(), (1,), (2,), (1, 1), (1, 2), (2, 2)]
    canon = {}
    for combo in product(opts, repeat=len(slots)):
        edges = [(i, j, l) for (i, j), o in zip(slots, combo) for l in o]
        boundary = _connected_leaves(n, edges)
        if boundary is None:
            continue
        k = canon_key(n, edges, boundary)
        if k not in canon:
            canon[k] = (edges, boundary)
    return list(canon.values())


def compressed_census(graphs, n):
    """Nén đỉnh bậc 2 và khử trùng lặp theo đẳng cấu.

    Trả list (cn, edges, boundary) các dạng nén phân biệt.
    """
    comp = {}
    for edges, boundary in graphs:
        cn, ce, cb = compress(n, edges, boundary)
        comp.setdefault((cn, canon_key(cn, ce, cb)), (cn, ce, cb))
    return list(comp.values())


def distinguished_items(compressed):
    """Mọi (đồ thị nén, một đỉnh biên phân biệt) theo lớp đẳng cấu."""
    items = {}
    for cn, ce, cb in compressed:
        for s in cb:
            items.setdefault((cn, canon_key(cn, ce, (s,))), (cn, ce, s))
    return list(items.values())


def collision_groups(items, sig_fn):
    """Nhóm các mục có cùng chữ ký; trả (số chữ ký, các nhóm va chạm)."""
    groups = defaultdict(list)
    for it in items:
        groups[sig_fn(it)].append(it)
    return len(groups), [g for g in groups.values() if len(g) > 1]


# ---------- cấu trúc tương đương tường minh ----------

def pendant_pair_graph(l, stem=1):
    """Lá biên - stem - đỉnh v mang hai lá treo độ dài l."""
    return 5, [(0, 1, stem), (1, 2, stem), (2, 3, l), (2, 4, l)], (0,)


def loop_graph(l, stem=1):
    """Lá biên - stem - đỉnh v mang vòng lặp độ dài 2l."""
    return 3, [(0, 1, stem), (1, 2, stem), (2, 2, 2 * l)], (0,)
