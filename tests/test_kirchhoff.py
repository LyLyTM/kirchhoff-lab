import unittest
from fractions import Fraction as F

from kirchhoff.core import (
    scatter_coeffs, response, signature, single_signature, path_counts,
    energy_in_flight, first_return, compress, canon_key, census_simple,
    census_trees, census_multi, compressed_census, distinguished_items,
    collision_groups, pendant_pair_graph, loop_graph, degrees,
)

# Census dùng chung cho nhiều test (chạy một lần).
SIMPLE5 = census_simple(5, [1, 2])
COMP5 = compressed_census(SIMPLE5, 5)
ITEMS5 = distinguished_items(COMP5)


class TestScattering(unittest.TestCase):
    def test_coeffs(self):
        self.assertEqual(scatter_coeffs(1), (F(1), F(2)))
        self.assertEqual(scatter_coeffs(2), (F(0), F(1)))
        self.assertEqual(scatter_coeffs(3), (F(-1, 3), F(2, 3)))
        self.assertEqual(scatter_coeffs(4), (F(-1, 2), F(1, 2)))

    def test_energy_orthogonality(self):
        for d in range(1, 13):
            refl, trans = scatter_coeffs(d)
            self.assertEqual(refl * refl + (d - 1) * trans * trans, 1)

    def test_path_response(self):
        rec = response(2, [(0, 1, 3)], (0, 1), 13, 0)
        self.assertEqual([(t, a) for t, a in enumerate(rec[0]) if a],
                         [(6, F(1)), (12, F(1))])
        self.assertEqual([(t, a) for t, a in enumerate(rec[1]) if a],
                         [(3, F(1)), (9, F(1))])

    def test_star_first_returns(self):
        # cạnh biên dài 3 tới tâm bậc d: phản hồi đầu tại t=6, biên độ 2/d-1
        for d, amp in [(3, F(-1, 3)), (4, F(-1, 2)), (5, F(-3, 5)),
                       (6, F(-2, 3))]:
            edges = [(0, 1, 3)] + [(1, i, 1) for i in range(2, d + 1)]
            rec = response(d + 1, edges, (0,), 16, 0)[0]
            self.assertEqual(rec[6], amp)
            self.assertEqual(first_return(rec), (3, d))

    def test_source_must_be_leaf(self):
        with self.assertRaises(ValueError):
            response(3, [(0, 1, 1), (1, 2, 1)], (0, 2), 10, 1)

    def test_energy_conserved(self):
        for n, edges in [(5, [(0, 1, 1), (1, 2, 1), (1, 3, 2), (3, 4, 1)]),
                         (4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 1, 1)]),
                         (2, [(0, 1, 1), (1, 1, 2)])]:
            es = energy_in_flight(n, edges, 0, 50)
            self.assertTrue(all(e == 1 for e in es[:30]))


class TestEquivalences(unittest.TestCase):
    def test_subdivision_invisible(self):
        # đường đi chia nhỏ qua đỉnh bậc 2 = một cạnh dài bằng tổng
        self.assertEqual(signature(3, [(0, 1, 2), (1, 2, 1)], (0, 2), 30),
                         signature(2, [(0, 1, 3)], (0, 1), 30))

    def test_compression_invariance_census(self):
        for edges, boundary in census_simple(4, [1, 2]):
            cn, ce, cb = compress(4, edges, boundary)
            self.assertEqual(signature(4, edges, boundary, 40),
                             signature(cn, ce, cb, 40))

    def test_compress_creates_loop_and_parallel(self):
        # tam giác có lá: nén hai đỉnh bậc 2 của tam giác thành vòng lặp
        cn, ce, cb = compress(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1),
                                  (3, 1, 1)], (0,))
        self.assertEqual((cn, sorted(ce), cb),
                         (2, [(0, 1, 1), (1, 1, 3)], (0,)))
        # hình thoi có lá: nén thành hai cạnh song song
        cn, ce, cb = compress(5, [(0, 1, 1), (1, 2, 1), (2, 3, 1),
                                  (3, 4, 1), (4, 1, 1)], (0,))
        self.assertEqual(sorted(ce), [(0, 1, 1), (1, 1, 4)])

    def test_pendant_pair_equals_loop(self):
        for l in (1, 2, 3):
            self.assertEqual(signature(*pendant_pair_graph(l), 80),
                             signature(*loop_graph(l), 80))

    def test_k_pendant_only_k2_matches_loop(self):
        loop = response(3, [(0, 1, 1), (1, 2, 1), (2, 2, 2)], (0,), 20, 0)[0]
        for k in (1, 3, 4, 5):
            edges = [(0, 1, 1), (1, 2, 1)] + [(2, 3 + i, 1)
                                              for i in range(k)]
            rec = response(3 + k, edges, (0,), 20, 0)[0]
            self.assertNotEqual(rec, loop)

    def test_perturbation_splits_equivalence(self):
        # thang x10: cặp lá treo 20/20 = vòng lặp 40; lệch một lá thành
        # 21 thì đáp ứng khác ngay tại thời gian về đầu tiên qua lá đó
        a = response(5, [(0, 1, 10), (1, 2, 10), (2, 3, 20), (2, 4, 20)],
                     (0,), 200, 0)[0]
        b = response(3, [(0, 1, 10), (1, 2, 10), (2, 2, 40)],
                     (0,), 200, 0)[0]
        p = response(5, [(0, 1, 10), (1, 2, 10), (2, 3, 20), (2, 4, 21)],
                     (0,), 200, 0)[0]
        self.assertEqual(a, b)
        first_diff = next(t for t in range(201) if p[t] != a[t])
        self.assertEqual((first_diff, p[80], a[80], p[82]),
                         (80, F(5, 9), F(1), F(4, 9)))


class TestStructure(unittest.TestCase):
    def test_reciprocity_census(self):
        for cn, ce, cb in compressed_census(census_simple(4, [1, 2]), 4):
            for a in cb:
                for b in cb:
                    self.assertEqual(response(cn, ce, (b,), 30, a)[b],
                                     response(cn, ce, (a,), 30, b)[a])

    def test_parity_bipartite_vs_odd_cycle(self):
        square = response(5, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1),
                              (4, 1, 1)], (0,), 40, 0)[0]
        self.assertTrue(all(a == 0 for t, a in enumerate(square)
                            if t % 2 == 1))
        triangle = response(4, [(0, 1, 1), (1, 2, 1), (2, 3, 1),
                                (3, 1, 1)], (0,), 40, 0)[0]
        self.assertEqual(triangle[5], F(8, 9))  # chu trình lẻ cho t lẻ

    def test_cancellation_example(self):
        # đỉnh 0 mang vòng lặp dài 4 + lá treo: có đường về nguồn tại
        # t=6,18,30 nhưng biên độ triệt tiêu exact
        edges = [(0, 1, 1), (0, 2, 1), (0, 0, 4)]
        rec = response(3, edges, (1,), 40, 1)[1]
        pc = path_counts(3, edges, 1, 40)
        for t in (6, 18, 30):
            self.assertGreater(pc[t], 0)
            self.assertEqual(rec[t], 0)

    def test_first_return_recovery_census(self):
        for cn, ce, s in ITEMS5:
            rec = response(cn, ce, (s,), 40, s)[s]
            e = [e for e in ce if s in e[:2]][0]
            other = e[1] if e[0] == s else e[0]
            self.assertEqual(first_return(rec),
                             (e[2], degrees(cn, ce)[other]))

    def test_canon_label_invariance(self):
        edges = [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 1, 2)]
        perm = [2, 0, 3, 1]
        pedges = [(perm[u], perm[v], l) for u, v, l in edges]
        self.assertEqual(canon_key(4, edges, (0,)),
                         canon_key(4, pedges, (perm[0],)))
        self.assertEqual(signature(4, edges, (0,), 30),
                         signature(4, pedges, (perm[0],), 30))


class TestCensus(unittest.TestCase):
    def test_simple5_counts(self):
        self.assertEqual((len(SIMPLE5), len(COMP5)), (229, 168))

    def test_full_boundary_distinguishes_all(self):
        for T, expected in [(6, 82), (8, 135), (10, 161), (12, 167),
                            (14, 168), (24, 168)]:
            n_resp, coll = collision_groups(
                COMP5, lambda it, T=T: signature(it[0], it[1], it[2], T))
            self.assertEqual(n_resp, expected)
            if T >= 14:
                self.assertEqual(coll, [])

    def test_diag_almost_as_good(self):
        for T, expected in [(8, 131), (12, 166), (14, 168)]:
            n_resp, _ = collision_groups(
                COMP5,
                lambda it, T=T: signature(it[0], it[1], it[2], T, "diag"))
            self.assertEqual(n_resp, expected)

    def test_single_boundary_collisions_persist(self):
        self.assertEqual(len(ITEMS5), 191)
        for T in (16, 40, 80):
            n_resp, coll = collision_groups(
                ITEMS5, lambda it, T=T: single_signature(it[0], it[1],
                                                         it[2], T))
            self.assertEqual((n_resp, len(coll),
                              sum(len(g) for g in coll)), (181, 8, 18))

    def test_trees_single_boundary_enough(self):
        for n, lengths, canon_n, comp_n, items_n in [
                (5, [1, 2, 3], 114, 51, 101),
                (6, [1, 2], 98, 56, 112)]:
            graphs = census_trees(n, lengths)
            comp = compressed_census(graphs, n)
            items = distinguished_items(comp)
            self.assertEqual((len(graphs), len(comp), len(items)),
                             (canon_n, comp_n, items_n))
            n_resp, coll = collision_groups(
                items, lambda it: single_signature(it[0], it[1], it[2], 40))
            self.assertEqual((n_resp, coll), (items_n, []))

    def test_multi3_collisions(self):
        graphs = census_multi(3)
        comp = compressed_census(graphs, 3)
        self.assertEqual((len(graphs), len(comp)), (354, 346))
        n_resp, coll = collision_groups(
            comp, lambda it: signature(it[0], it[1], it[2], 40))
        self.assertEqual((n_resp, len(coll)), (322, 24))
        # mọi va chạm đều là cặp đồ thị một lá biên duy nhất
        self.assertTrue(all(len(g) == 2 and
                            all(len(it[2]) == 1 for it in g)
                            for g in coll))


if __name__ == "__main__":
    unittest.main()
