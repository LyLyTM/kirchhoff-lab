"""Benchmark 10 bảng cho kirchhoff-lab. Chạy: python3 -m benchmarks.bench"""
import time
from collections import Counter
from fractions import Fraction as F

from kirchhoff.core import (
    scatter_coeffs, response, signature, single_signature, path_counts,
    energy_in_flight, first_return, census_simple, census_trees,
    census_multi, compressed_census, distinguished_items, collision_groups,
    pendant_pair_graph, loop_graph, degrees,
)

SIMPLE5 = census_simple(5, [1, 2])
COMP5 = compressed_census(SIMPLE5, 5)
ITEMS5 = distinguished_items(COMP5)


def table1():
    print("== 1. Tán xạ Kirchhoff tại đỉnh bậc d ==")
    for d in range(1, 9):
        refl, trans = scatter_coeffs(d)
        energy = refl * refl + (d - 1) * trans * trans
        print(f"d={d}  phản xạ {str(refl):>5s}  truyền {str(trans):>4s}  "
              f"tổng năng lượng ra {energy}")


def table2():
    print("\n== 2. Phản hồi đầu tiên đọc được cạnh biên + bậc đỉnh trong ==")
    print("sao tâm bậc d, cạnh biên dài 3, lá còn lại dài 1:")
    for d in range(2, 8):
        edges = [(0, 1, 3)] + [(1, i, 1) for i in range(2, d + 1)]
        rec = response(d + 1, edges, (0,), 16, 0)[0]
        nz = [(t, str(a)) for t, a in enumerate(rec) if a][:3]
        print(f"  d={d}  {nz}  first_return={first_return(rec)}")
    ok = 0
    for cn, ce, s in ITEMS5:
        rec = response(cn, ce, (s,), 40, s)[s]
        e = [e for e in ce if s in e[:2]][0]
        other = e[1] if e[0] == s else e[0]
        ok += first_return(rec) == (e[2], degrees(cn, ce)[other])
    print(f"census n=5: khôi phục đúng (độ dài cạnh biên, bậc đỉnh kề) "
          f"{ok}/{len(ITEMS5)} mục một biên phân biệt")


def table3():
    print("\n== 3. Census đồ thị đơn: chuẩn tắc -> nén bậc 2 -> đáp ứng ==")
    for n, lengths in [(4, [1, 2]), (5, [1, 2])]:
        graphs = SIMPLE5 if n == 5 else census_simple(n, lengths)
        comp = COMP5 if n == 5 else compressed_census(graphs, n)
        n_resp, coll = collision_groups(
            comp, lambda it: signature(it[0], it[1], it[2], 24))
        print(f"n={n} độ dài {lengths}: {len(graphs)} lớp đẳng cấu -> "
              f"{len(comp)} dạng nén -> {n_resp} đáp ứng đầy đủ T=24 "
              f"(va chạm {len(coll)})")


def table4():
    print("\n== 4. Thời gian quan sát cần thiết (census n=5, 168 dạng nén) ==")
    for T in (6, 8, 10, 12, 14, 24):
        groups = {}
        for it in COMP5:
            groups.setdefault(signature(it[0], it[1], it[2], T), []).append(it)
        cand = [len(groups[signature(it[0], it[1], it[2], T)])
                for it in COMP5]
        diag, _ = collision_groups(
            COMP5, lambda it, T=T: signature(it[0], it[1], it[2], T, "diag"))
        print(f"T={T:2d}  đáp ứng đầy đủ {len(groups):3d}  chỉ tự đáp ứng "
              f"{diag:3d}  ứng viên TB {sum(cand)/len(cand):.2f}  "
              f"max {max(cand)}  duy nhất {sum(c == 1 for c in cand)}/168")


def table5():
    print("\n== 5. Một đỉnh biên duy nhất: va chạm không tan theo T ==")
    print(f"{len(ITEMS5)} mục (dạng nén, biên phân biệt) từ census n=5")
    for T in (8, 12, 16, 24, 80):
        n_resp, coll = collision_groups(
            ITEMS5, lambda it, T=T: single_signature(it[0], it[1], it[2], T))
        print(f"T={T:2d}  đáp ứng {n_resp}  nhóm va chạm {len(coll)}  "
              f"mục trong va chạm {sum(len(g) for g in coll)}")
    _, coll = collision_groups(
        ITEMS5, lambda it: single_signature(it[0], it[1], it[2], 80))
    print("ví dụ va chạm vĩnh viễn:")
    for g in coll[:3]:
        print("  ", [(ce, s) for _cn, ce, s in g])


def table6():
    print("\n== 6. Cặp lá treo = vòng lặp (nguồn không duy nhất) ==")
    for l in (1, 2, 3):
        eq = signature(*pendant_pair_graph(l), 80) == \
            signature(*loop_graph(l), 80)
        print(f"hai lá treo dài {l} tại v  ==  vòng lặp dài {2*l} tại v: {eq}")
    loop = response(3, [(0, 1, 1), (1, 2, 1), (2, 2, 2)], (0,), 20, 0)[0]
    for k in range(1, 7):
        edges = [(0, 1, 1), (1, 2, 1)] + [(2, 3 + i, 1) for i in range(k)]
        rec = response(3 + k, edges, (0,), 20, 0)[0]
        print(f"  k={k} lá treo dài 1: trùng vòng lặp dài 2: {rec == loop}")
    a = response(5, [(0, 1, 10), (1, 2, 10), (2, 3, 20), (2, 4, 20)],
                 (0,), 200, 0)[0]
    p = response(5, [(0, 1, 10), (1, 2, 10), (2, 3, 20), (2, 4, 21)],
                 (0,), 200, 0)[0]
    diffs = [(t, str(p[t]), str(a[t])) for t in range(201) if p[t] != a[t]]
    print(f"lệch một lá 20->21 (thang x10): khác đầu tiên {diffs[:3]}")


def table7():
    print("\n== 7. Cây: một biên đã đủ (census Prüfer) ==")
    for n, lengths in [(5, [1, 2, 3]), (6, [1, 2]), (7, [1])]:
        graphs = census_trees(n, lengths)
        comp = compressed_census(graphs, n)
        items = distinguished_items(comp)
        n_resp, coll = collision_groups(
            items, lambda it: single_signature(it[0], it[1], it[2], 40))
        print(f"cây n={n} độ dài {lengths}: {len(graphs)} lớp -> "
              f"{len(comp)} nén -> {len(items)} mục một biên -> "
              f"{n_resp} đáp ứng (va chạm {len(coll)})")


def table8():
    print("\n== 8. Đa đồ thị n=3 (cạnh song song + vòng lặp) ==")
    graphs = census_multi(3)
    comp = compressed_census(graphs, 3)
    n_resp, coll = collision_groups(
        comp, lambda it: signature(it[0], it[1], it[2], 40))
    print(f"{len(graphs)} lớp đẳng cấu -> {len(comp)} dạng nén -> "
          f"{n_resp} đáp ứng đầy đủ, {len(coll)} nhóm va chạm "
          f"(kích thước {dict(Counter(len(g) for g in coll))}, "
          f"tất cả một lá biên: "
          f"{all(all(len(it[2]) == 1 for it in g) for g in coll)})")
    for g in coll[:3]:
        print("  ", [ce for _cn, ce, _cb in g])


def table9():
    print("\n== 9. Chẵn lẻ thời gian về + triệt tiêu biên độ ==")
    for name, n, edges in [
            ("đường đi 1+1+1", 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1)]),
            ("tam giác + lá", 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1),
                                  (3, 1, 1)]),
            ("vuông + lá", 5, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1),
                               (4, 1, 1)])]:
        rec = response(n, edges, (0,), 24, 0)[0]
        print(f"{name:16s} {[(t, str(a)) for t, a in enumerate(rec) if a][:6]}")
    canc = pairs = with_canc = 0
    for cn, ce, s in ITEMS5:
        rec = response(cn, ce, (s,), 40, s)[s]
        pc = path_counts(cn, ce, s, 40)
        c = sum(1 for t in range(1, 41) if pc[t] > 0 and rec[t] == 0)
        canc += c
        pairs += 40
        with_canc += c > 0
    print(f"triệt tiêu exact (có đường về nhưng biên độ 0): {canc}/{pairs} "
          f"cặp (mục, t), {with_canc}/{len(ITEMS5)} mục có ít nhất một")


def table10():
    print("\n== 10. Đối xứng thuận nghịch + bảo toàn năng lượng (census) ==")
    bad = checks = 0
    for cn, ce, cb in COMP5:
        for a in cb:
            es = energy_in_flight(cn, ce, a, 50)
            checks += 1
            bad += any(e != 1 for e in es[:30])
            for b in cb:
                checks += 1
                bad += response(cn, ce, (b,), 30, a)[b] != \
                    response(cn, ce, (a,), 30, b)[a]
    print(f"{checks} kiểm chứng trên 168 dạng nén n=5, vi phạm: {bad}")
    for name, n, edges in [
            ("cây", 5, [(0, 1, 1), (1, 2, 1), (1, 3, 2), (3, 4, 1)]),
            ("tam giác + lá", 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1),
                                  (3, 1, 1)]),
            ("vòng lặp", 2, [(0, 1, 1), (1, 1, 2)])]:
        rec = response(n, edges, (0,), 60, 0)[0]
        print(f"{name:16s} năng lượng biên tích luỹ T=60: "
              f"{float(sum(a * a for a in rec)):.4f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10):
        fn()
    print(f"\n[tổng {time.time() - t0:.1f} giây]")
