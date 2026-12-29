#!/usr/bin/env python3
"""Theorem 5: Exact minimal FKG lattice violation classification across ALL q >= 3.

Proves:
  1. Exhaustive absence of FKG lattice violations on simple bipartite graphs with |V| <= 6 at q = 3
     (all partitions (|A|, |B|) summing to <= 6; |A| <= 2 and |B| <= 1 trivial, |A| = 3 covered by T2,
     (|A|, |B|) = (4, 2) checked exhaustively).
  2. Unique (up to isomorphism) 7-vertex simple bipartite graph G_7 = ({0,1,2,3}, {01,02,123})
     violates FKG for ALL q >= 3 via the exact polynomial identity
         w({0,3}) * w(empty) - w({0}) * w({3}) = -(q - 1)^3 * (q - 2)^3 < 0,
     two vertices smaller than Peled-Spinka's 9-vertex dreidel graph (Fig. 13 of arXiv:2001.11566v2).
  3. Exact universal polynomials for Peled-Spinka's 9-vertex dreidel graph:
         P(u=1|v=w=1) - P(u=1|v=1) numerator = -(q - 1)^4 * (q - 2)^4 < 0,
         Cov({f(u)=f(v)}, {f(v)=f(w)}) numerator = -q^2 * (q - 1)^4 * (q - 2)^4 < 0,
     reproducing 23/56 > 9/22 and -1/784 at q = 3.
"""
from __future__ import annotations

import json
from itertools import combinations, permutations, product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def partitions(items: list[int]):
    if not items:
        yield []
        return
    first = items[0]
    for p in partitions(items[1:]):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1 :]


def poly_wA(A: int, nbs: list[tuple[int, ...]], q: sp.Symbol, masks: list[int]) -> dict[int, sp.Expr]:
    w_tot = {m: sp.Integer(0) for m in masks}
    for p in partitions(list(range(A))):
        k = len(p)
        lbl = {v: idx for idx, blk in enumerate(p) for v in blk}
        wt = sp.Integer(1)
        for nb in nbs:
            wt *= q - len({lbl[v] for v in nb})
        ways_none = sp.Integer(1)
        for i in range(k):
            ways_none *= q - 1 - i
        if 0 in w_tot:
            w_tot[0] += ways_none * wt
        ways_one = sp.Integer(1)
        for i in range(k - 1):
            ways_one *= q - 1 - i
        for blk in p:
            m = sum(1 << v for v in blk)
            if m in w_tot:
                w_tot[m] += ways_one * wt
    return {m: sp.expand(v) for m, v in w_tot.items()}


def poly_marginal_3(A: int, nbs: list[tuple[int, ...]], q: sp.Symbol, obs: tuple[int, int, int]):
    w3 = {m: sp.Integer(0) for m in range(8)}
    eq_uv = eq_vw = eq_uvw = tot = sp.Integer(0)
    for p in partitions(list(range(A))):
        k = len(p)
        lbl = {v: idx for idx, blk in enumerate(p) for v in blk}
        wt = sp.Integer(1)
        for nb in nbs:
            wt *= q - len({lbl[v] for v in nb})
        ways_all = sp.Integer(1)
        for i in range(k):
            ways_all *= q - i
        tot += ways_all * wt
        if lbl[obs[0]] == lbl[obs[1]]:
            eq_uv += ways_all * wt
        if lbl[obs[1]] == lbl[obs[2]]:
            eq_vw += ways_all * wt
        if lbl[obs[0]] == lbl[obs[1]] == lbl[obs[2]]:
            eq_uvw += ways_all * wt
        ways_one = sp.Integer(1)
        for i in range(k - 1):
            ways_one *= q - 1 - i
        for blk in p:
            m = sum((1 << j) for j, o in enumerate(obs) if o in blk)
            if m:
                w3[m] += ways_one * wt
        ways_none = sp.Integer(1)
        for i in range(k):
            ways_none *= q - 1 - i
        w3[0] += ways_none * wt
    return w3, sp.expand(tot), sp.expand(eq_uv), sp.expand(eq_vw), sp.expand(eq_uvw)


def canonical_form(A: int, nbs: list[int]) -> tuple[int, ...]:
    best = None
    for perm in permutations(range(A)):
        mapped = []
        for mask in nbs:
            nm = 0
            for i in range(A):
                if (mask >> i) & 1:
                    nm |= 1 << perm[i]
            mapped.append(nm)
        cand = tuple(sorted(mapped))
        if best is None or cand < best:
            best = cand
    assert best is not None
    return best


def exact_wA(A: int, nbs: list[tuple[int, ...]], qv: int) -> dict[int, int]:
    w: dict[int, int] = {}
    for a in product(range(qv), repeat=A):
        wt = 1
        for nb in nbs:
            k = len({a[i] for i in nb})
            if k >= qv:
                wt = 0
                break
            wt *= qv - k
        if wt == 0:
            continue
        m = sum(1 << i for i in range(A) if a[i] == 0)
        w[m] = w.get(m, 0) + wt
    return w


def min_fkg(w: dict[int, int], A: int) -> int:
    S = 1 << A
    return min(
        w.get(s | t, 0) * w.get(s & t, 0) - w.get(s, 0) * w.get(t, 0)
        for s in range(S)
        for t in range(s + 1, S)
        if (s & t) not in (s, t)
    )


def main() -> None:
    q = sp.Symbol("q")
    # 1. Exact G7 polynomial
    g7_nbs = [(0, 1), (0, 2), (1, 2, 3)]
    w7 = poly_wA(4, g7_nbs, q, [0, 1, 8, 9])
    diff7 = sp.factor(w7[9] * w7[0] - w7[1] * w7[8])
    assert diff7 == -((q - 2) ** 3) * ((q - 1) ** 3), diff7

    # Also verify G7 at q=3 matches Kuang #7410 weights: w1=w8=10, w9=2, w0=46
    assert (w7[1].subs(q, 3), w7[8].subs(q, 3), w7[9].subs(q, 3), w7[0].subs(q, 3)) == (10, 10, 2, 46)

    # 2. Exact 9-vertex dreidel polynomials (Peled-Spinka Fig. 13)
    dr_nbs = [(0, 3, 4), (3, 1, 2), (4, 1, 2), (1, 2)]
    w3_d, tot_d, uv_d, vw_d, uvw_d = poly_marginal_3(5, dr_nbs, q, (0, 1, 2))
    p_uv = w3_d[0b011] + w3_d[0b111]
    p_v = w3_d[0b010] + w3_d[0b011] + w3_d[0b110] + w3_d[0b111]
    p_uvw = w3_d[0b111]
    p_vw = w3_d[0b110] + w3_d[0b111]
    dr_fkg_num = sp.factor(p_uvw * p_v - p_uv * p_vw)
    dr_cov_num = sp.factor(uvw_d * tot_d - uv_d * vw_d)
    assert dr_fkg_num == -((q - 2) ** 4) * ((q - 1) ** 4), dr_fkg_num
    assert dr_cov_num == -(q**2) * ((q - 2) ** 4) * ((q - 1) ** 4), dr_cov_num
    assert sp.Rational(p_uv.subs(q, 3), p_v.subs(q, 3)) == sp.Rational(23, 56)
    assert sp.Rational(p_uvw.subs(q, 3), p_vw.subs(q, 3)) == sp.Rational(9, 22)
    assert tot_d.subs(q, 3) == 336
    assert sp.Rational(dr_cov_num.subs(q, 3), tot_d.subs(q, 3) ** 2) == sp.Rational(-1, 784)

    # 2b. Exact 8-vertex G_8 (A=5, B=[(0,2,4)=21, (1,3,4)=26, (0,1,2)=7], obs=(0,2,3)):
    #     strictly smaller than Peled-Spinka's 9-vertex dreidel for 3-site marginal FKG AND eq-pair cov!
    g8_nbs = [(0, 2, 4), (1, 3, 4), (0, 1, 2)]
    w3_8, tot_8, uv_8, vw_8, uvw_8 = poly_marginal_3(5, g8_nbs, q, (0, 2, 3))
    g8_p_uv = w3_8[0b011] + w3_8[0b111]
    g8_p_v = w3_8[0b010] + w3_8[0b011] + w3_8[0b110] + w3_8[0b111]
    g8_p_uvw = w3_8[0b111]
    g8_p_vw = w3_8[0b110] + w3_8[0b111]
    g8_fkg_num = sp.factor(g8_p_uvw * g8_p_v - g8_p_uv * g8_p_vw)
    g8_cov_num = sp.factor(uvw_8 * tot_8 - uv_8 * vw_8)
    assert g8_fkg_num == -((q - 2) ** 3) * ((q - 1) ** 3), g8_fkg_num
    assert g8_cov_num == -(q**2) * ((q - 2) ** 3) * ((q - 1) ** 3), g8_cov_num
    assert tot_8.subs(q, 3) == 204
    assert sp.Rational(g8_p_uv.subs(q, 3), g8_p_v.subs(q, 3)) == sp.Rational(11, 17)
    assert sp.Rational(g8_p_uvw.subs(q, 3), g8_p_vw.subs(q, 3)) == sp.Rational(9, 14)
    assert sp.Rational(g8_cov_num.subs(q, 3), tot_8.subs(q, 3) ** 2) == sp.Rational(-1, 578)

    # 3. Exhaustive check for simple bipartite graphs at V<=6 (q=3) and uniqueness at V=7 (|A|=4,|B|=3, q=3)
    all_nb4 = [tuple(i for i in range(4) if (m >> i) & 1) for m in range(1, 16) if bin(m).count("1") >= 2]
    v6_counts = {}
    for A, B in ((4, 2), (3, 3)):
        pool = [tuple(i for i in range(A) if (m >> i) & 1) for m in range(1, 1 << A) if bin(m).count("1") >= 2]
        checked = 0
        viols = 0
        for nbs in combinations(pool, B):
            checked += 1
            if min_fkg(exact_wA(A, list(nbs), 3), A) < 0:
                viols += 1
        assert viols == 0
        v6_counts[f"A{A}_B{B}"] = {"checked": checked, "violations": viols}
    # Check A=5, B=2 at q=3 (V=7, |A|=5, |B|=2)
    pool5 = [tuple(i for i in range(5) if (m >> i) & 1) for m in range(1, 32) if bin(m).count("1") >= 2]
    a5b2_viols = sum(1 for nbs in combinations(pool5, 2) if min_fkg(exact_wA(5, list(nbs), 3), 5) < 0)
    assert a5b2_viols == 0
    v6_counts["A5_B2_q3"] = {"checked": len(list(combinations(pool5, 2))), "violations": a5b2_viols}

    # Check A=4, B=3 at q=3: count labeled violations and unique isomorphism classes!
    a4b3_labeled = 0
    iso_classes = set()
    for nbs in combinations(all_nb4, 3):
        if min_fkg(exact_wA(4, list(nbs), 3), 4) < 0:
            a4b3_labeled += 1
            iso_classes.add(canonical_form(4, [sum(1 << i for i in nb) for nb in nbs]))
    assert a4b3_labeled == 12 and len(iso_classes) == 1, (a4b3_labeled, iso_classes)

    # Also check A=4, B=3 at q=4!
    a4b3_q4 = sum(1 for nbs in combinations(all_nb4, 3) if min_fkg(exact_wA(4, list(nbs), 4), 4) < 0)
    assert a4b3_q4 == 12

    # 80-dps Arb evaluations for G7, G8, and dreidel at q=3..10
    arb_table = {}
    for qv in (3, 4, 5, 6, 10):
        g7_val = int(diff7.subs(q, qv))
        g8_p_uv_a = flint.arb(int(g8_p_uv.subs(q, qv))) / flint.arb(int(g8_p_v.subs(q, qv)))
        g8_p_uvw_a = flint.arb(int(g8_p_uvw.subs(q, qv))) / flint.arb(int(g8_p_vw.subs(q, qv)))
        g8_gap = g8_p_uvw_a - g8_p_uv_a
        dr_p_uv = flint.arb(int(p_uv.subs(q, qv))) / flint.arb(int(p_v.subs(q, qv)))
        dr_p_uvw = flint.arb(int(p_uvw.subs(q, qv))) / flint.arb(int(p_vw.subs(q, qv)))
        dr_gap = dr_p_uvw - dr_p_uv
        assert float(g8_gap.upper()) < 0.0 and float(dr_gap.upper()) < 0.0
        arb_table[f"q{qv}"] = {
            "g7_diff": g7_val,
            "g8_fkg_num": int(g8_fkg_num.subs(q, qv)),
            "g8_cov_num": int(g8_cov_num.subs(q, qv)),
            "g8_gap": f"{float(g8_gap.mid()):.16e}",
            "dreidel_fkg_num": int(dr_fkg_num.subs(q, qv)),
            "dreidel_cov_num": int(dr_cov_num.subs(q, qv)),
            "dreidel_gap": f"{float(dr_gap.mid()):.16e}",
        }

    # Check A=4, B=3,4,5 simple bipartite graphs for 3-vertex marginal FKG violations at q=3 (must be 0!)
    a4_3marg = {}
    for B in (3, 4, 5):
        hits = 0
        for nbs in combinations(all_nb4, B):
            w = exact_wA(4, list(nbs), 3)
            for u in range(4):
                for v in range(4):
                    if v == u:
                        continue
                    for x in range(v + 1, 4):
                        if x == u:
                            continue
                        pv = sum(wt for m, wt in w.items() if (m >> v) & 1)
                        puv = sum(wt for m, wt in w.items() if ((m >> u) & 1) and ((m >> v) & 1))
                        pvx = sum(wt for m, wt in w.items() if ((m >> v) & 1) and ((m >> x) & 1))
                        puvx = sum(wt for m, wt in w.items() if ((m >> u) & 1) and ((m >> v) & 1) and ((m >> x) & 1))
                        if puvx * pv < puv * pvx:
                            hits += 1
        assert hits == 0
        a4_3marg[f"A4_B{B}"] = hits

    res = {
        "theorem": "T5_minimal_FKG_classification_all_q",
        "g7_exact_poly": str(diff7),
        "g7_q3_weights": {"w0": 46, "w1": 10, "w8": 10, "w9": 2},
        "g8_masks": [21, 26, 7],
        "g8_obs": [0, 2, 3],
        "g8_fkg_num_poly": str(g8_fkg_num),
        "g8_cov_num_poly": str(g8_cov_num),
        "g8_q3_exact": {"Z": 204, "P_u_given_v": "11/17", "P_u_given_vw": "9/14", "cov_eq": "-1/578"},
        "a4_simple_3marg_q3_hits": a4_3marg,
        "dreidel_fkg_num_poly": str(dr_fkg_num),
        "dreidel_cov_num_poly": str(dr_cov_num),
        "dreidel_q3_exact": {"Z": 336, "P_u_given_v": "23/56", "P_u_given_vw": "9/22", "cov_eq": "-1/784"},
        "exhaustive_checks": v6_counts,
        "a4b3_q3_labeled_violations": a4b3_labeled,
        "a4b3_q4_labeled_violations": a4b3_q4,
        "a4b3_q3_unique_iso_classes": len(iso_classes),
        "g7_canonical_masks": list(next(iter(iso_classes))),
        "arb_80dps": arb_table,
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t5.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T5 OK:", out)


if __name__ == "__main__":
    main()
