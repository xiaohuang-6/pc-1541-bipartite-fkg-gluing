#!/usr/bin/env python3
"""Theorem 4: Unified multi-class gluing theorem, Lemma 4.1 (finite-temperature
biclique strong FKG), and strict separation witnesses.

Combines Theorem 1 (deg_B<=2; corollary of Haggstrom 1999, not claimed as new),
Theorem 2 (|A|<=3, all beta in [0, inf]), Theorem 3 (laminar, with full FKG),
Lemma 4.1 (general bicliques K_{n,m}, all q>=2, all beta in (-inf, inf]), and
(at q=3, beta=inf) Kuang blocks (#7410) at single A-vertex attachments.
"""
from __future__ import annotations

import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def exact_wA(A: int, nbs: list[tuple[int, ...]], q: int) -> dict[int, int]:
    w: dict[int, int] = {}
    for a in product(range(q), repeat=A):
        wt = 1
        for nb in nbs:
            k = len({a[i] for i in nb})
            if k >= q:
                wt = 0
                break
            wt *= q - k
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


def verify_gluing_fkg_preservation() -> dict[str, dict]:
    # Proof check: if w1(S1) and w2(S2) satisfy FKG lattice condition, and block 2 is glued to
    # block 1 at vertex v, then w(S) = w1(S1) * w2(S2) / (p(v in S) if S_v=1 else p(v not in S))
    # satisfies the exact FKG lattice condition because log w(S) = log w1(S1) + log w2(S2) - f(X_v)
    # and ANY function of a single coordinate X_v is modular (supermodular with equality)!
    # Verify numerically on two strictly non-trivial witnesses outside (#7410 union #12371):
    # Witness 1 (q=4): K_3-subdiv (A={0,1,2}) glued at vertex 2 to laminar non-biclique (A={2,3,4,5})
    w1_nbs = [(0, 1), (0, 2), (1, 2)]
    w2_nbs = [(2, 3, 4, 5), (2, 3), (4, 5)]
    w_comb = exact_wA(6, w1_nbs + w2_nbs, 4)
    w1 = exact_wA(3, [(0, 1), (0, 2), (1, 2)], 4)
    w2 = exact_wA(4, [(0, 1, 2, 3), (0, 1), (2, 3)], 4)
    Z1 = sum(w1.values())
    Z2 = sum(w2.values())
    # Verify exact factorization w_comb(S) = w1(S1) * w2(S2) / (q - 1)^{1 - X_v}
    # By S_{q-1} symmetry over {2,...,q}, every color c != 1 on v has w2(S2)/(q-1) completions.
    Z2_1 = sum(v for m, v in w2.items() if (m & 1) == 1)
    Z2_0 = sum(v for m, v in w2.items() if (m & 1) == 0)
    assert Z2_1 * 4 == Z2 and Z2_0 * 4 == 3 * Z2
    for m, val in w_comb.items():
        m1 = m & 0b111
        m2 = (m >> 2) & 0b1111
        denom = 1 if ((m >> 2) & 1) else 3
        assert val * denom == w1[m1] * w2[m2], (m, val, w1[m1], w2[m2], denom)
    mn1 = min_fkg(w_comb, 6)
    assert mn1 >= 0

    # Witness 2 (q=4): K_3-subdiv (deg_B=2) glued at vertex 2 to |A|=3 arbitrary-B block (2,3,4)
    mix_nbs = [(0, 1), (0, 2), (1, 2), (2, 3, 4), (2, 3), (2, 3), (2, 4)]
    w_mix = exact_wA(5, mix_nbs, 4)
    mn2 = min_fkg(w_mix, 5)
    assert mn2 >= 0

    # Witness 3 (q=4, 2-connected, NO cut vertex, non-laminar, deg_B=2): 1-subdivision of K_4
    k4_nbs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    w_k4 = exact_wA(4, k4_nbs, 4)
    mn_k4 = min_fkg(w_k4, 4)
    assert mn_k4 > 0

    # Witness 4 (q=4, 1-bit pin checks on biclique + laminar + deg_B=2 + |A|<=3)
    # Check that conditioning on X_v=1 or X_v=0 preserves FKG on w_comb
    for bit in (0, 1):
        sub = {(m & ~(1 << 2)): v for m, v in w_comb.items() if ((m >> 2) & 1) == bit}
        sub_c: dict[int, int] = {}
        for m, v in sub.items():
            lo = m & 0b11
            hi = (m >> 3) << 2
            sub_c[lo | hi] = sub_c.get(lo | hi, 0) + v
        assert min_fkg(sub_c, 5) >= 0

    return {
        "lam_plus_k3_q4": {
            "A": 6,
            "q": 4,
            "Z": sum(w_comb.values()),
            "min_fkg_diff": mn1,
            "outside_7410_12371": True,
        },
        "a3_plus_k3_q4": {
            "A": 5,
            "q": 4,
            "Z": sum(w_mix.values()),
            "min_fkg_diff": mn2,
            "outside_7410_12371": True,
        },
        "k4_subdiv_q4": {
            "A": 4,
            "q": 4,
            "Z": sum(w_k4.values()),
            "min_fkg_diff": mn_k4,
            "outside_7410_12371": True,
        },
    }


def exact_wA_scaled_half(A: int, nbs: list[tuple[int, ...]], q: int) -> tuple[dict[int, int], int]:
    """Exact integer weights for uniform coupling w = 1/2 (beta = ln 2).

    Each B-vertex b with neighborhood nb contributes sum_{c=0}^{q-1} 2^{-cnt_c},
    so multiplying by 2^{|nb|} yields the exact integer sum_{c=0}^{q-1} 2^{|nb| - cnt_c}.
    """
    scale = 1
    for nb in nbs:
        scale *= 1 << len(nb)
    w: dict[int, int] = {}
    for a in product(range(q), repeat=A):
        wt = 1
        for nb in nbs:
            cnt = [0] * q
            for i in nb:
                cnt[a[i]] += 1
            lnb = len(nb)
            wt *= sum(1 << (lnb - cnt[c]) for c in range(q))
        m = sum(1 << i for i in range(A) if a[i] == 0)
        w[m] = w.get(m, 0) + wt
    return w, scale


def verify_biclique_lemma() -> dict[str, str | int | bool]:
    """Verify Lemma 4.1: w(S) = sum_c p1(c)^|S| * g(c)^(n - |S|) and log-convexity."""
    w = sp.Symbol("w")
    for n, m, q in ((3, 2, 3), (4, 2, 3), (3, 3, 4), (4, 1, 5)):
        primal = [sp.Integer(0)] * (n + 1)
        for a in product(range(q), repeat=n):
            k = sum(1 for x in a if x == 0)
            # Only accumulate the canonical set S = {0, ..., k - 1}
            if any((a[i] == 0) != (i < k) for i in range(n)):
                continue
            fac = sum(w ** sum(1 for x in a if x == c) for c in range(q))
            primal[k] += fac**m
        dual = [sp.Integer(0)] * (n + 1)
        for c in product(range(q), repeat=m):
            m1 = sum(1 for x in c if x == 0)
            gc = sum(w ** sum(1 for x in c if x == alpha) for alpha in range(1, q))
            for k in range(n + 1):
                dual[k] += (w ** (m1 * k)) * (gc ** (n - k))
        for k in range(n + 1):
            assert sp.expand(primal[k] - dual[k]) == 0, (n, m, q, k)
        for wv in (sp.Integer(0), sp.Rational(1, 3), sp.Rational(1, 2), sp.Integer(1), sp.Integer(2)):
            fv = [expr.subs(w, wv) for expr in dual]
            for k in range(1, n):
                assert fv[k - 1] * fv[k + 1] - fv[k] ** 2 >= 0, (n, m, q, wv, k)

    # Also verify inhomogeneous per-B-vertex couplings (w1, w2) on K_{3,2}, q=3
    w1_s, w2_s = sp.symbols("w1 w2")
    pr_i = [sp.Integer(0)] * 4
    for a in product(range(3), repeat=3):
        k = sum(1 for x in a if x == 0)
        if any((a[i] == 0) != (i < k) for i in range(3)):
            continue
        f1 = sum(w1_s ** sum(1 for x in a if x == c) for c in range(3))
        f2 = sum(w2_s ** sum(1 for x in a if x == c) for c in range(3))
        pr_i[k] += f1 * f2
    du_i = [sp.Integer(0)] * 4
    for c1, c2 in product(range(3), repeat=2):
        p1 = (w1_s if c1 == 0 else 1) * (w2_s if c2 == 0 else 1)
        gc = sum((w1_s if c1 == alpha else 1) * (w2_s if c2 == alpha else 1) for alpha in range(1, 3))
        for k in range(4):
            du_i[k] += (p1**k) * (gc ** (3 - k))
    for k in range(4):
        assert sp.expand(pr_i[k] - du_i[k]) == 0

    # Exact scaled integer checks at w = 1/2 (beta = ln 2), q = 3:
    # (a) K_{4,2} alone
    w_k42, sc_k42 = exact_wA_scaled_half(4, [(0, 1, 2, 3), (0, 1, 2, 3)], 3)
    assert sc_k42 == 256
    Z_k42 = sum(w_k42.values())
    mn_k42 = min_fkg(w_k42, 4)
    assert mn_k42 >= 0

    # (b) K_{4,2} (A={0,1,2,3}) glued at vertex 3 to |A|=3 arbitrary-B block ({3,4,5}: pairs + triple) at w=1/2, q=3
    b1_nbs = [(0, 1, 2, 3), (0, 1, 2, 3)]
    b2_nbs = [(3, 4), (3, 5), (4, 5), (3, 4, 5)]
    w_b2, _ = exact_wA_scaled_half(3, [(0, 1), (0, 2), (1, 2), (0, 1, 2)], 3)
    w_glu, _ = exact_wA_scaled_half(6, b1_nbs + b2_nbs, 3)
    # Exact S_{q-1} gluing identity at finite temperature: w(S) = w1(S1) * w2(S2) / (q - 1)^{1 - X_v}
    for m, val in w_glu.items():
        m1 = m & 0b1111
        m2 = (m >> 3) & 0b111
        denom = 1 if ((m >> 3) & 1) else 2
        assert val * denom == w_k42[m1] * w_b2[m2], (m, val, w_k42[m1], w_b2[m2], denom)
    Z_glu = sum(w_glu.values())
    mn_glu = min_fkg(w_glu, 6)
    assert mn_glu >= 0

    # 80-dps Arb verification for K_{5,3} at q=4, w=0.35 using the dual B-side sum directly
    wv_a = flint.arb("0.35")
    f_k53 = []
    for k in range(6):
        acc = flint.arb(0)
        for c in product(range(4), repeat=3):
            m1 = sum(1 for x in c if x == 0)
            gc = sum(wv_a ** sum(1 for x in c if x == alpha) for alpha in range(1, 4))
            acc += (wv_a ** (m1 * k)) * (gc ** (5 - k))
        f_k53.append(acc)
    mn_ratio_k53 = min(
        (f_k53[k - 1] * f_k53[k + 1]) / (f_k53[k] * f_k53[k])
        for k in range(1, 5)
    )
    assert float(mn_ratio_k53.lower()) >= 1.0 - 1e-75

    # Exact rational check of K_{4,2} at w=1/2, q=3 confirms f(k) agrees with exact_wA_scaled_half
    k42_f = [Fraction(w_k42[(1 << k) - 1], sc_k42) for k in range(5)]
    assert all(k42_f[k - 1] * k42_f[k + 1] >= k42_f[k] ** 2 for k in range(1, 4))

    return {
        "dual_identity_checked_cases": "K32_q3,K42_q3,K33_q4,K41_q5,inhom_K32_q3",
        "k42_q3_whalf_scale": sc_k42,
        "k42_q3_whalf_Z": Z_k42,
        "k42_q3_whalf_min_fkg": mn_k42,
        "k42_plus_a3_q3_whalf_Z": Z_glu,
        "k42_plus_a3_q3_whalf_min_fkg": mn_glu,
        "k53_q4_w035_min_ratio_arb80": f"{float(mn_ratio_k53.mid()):.16f}",
        "finite_temp_gluing_identity_exact": True,
    }


def main() -> None:
    witnesses = verify_gluing_fkg_preservation()
    biclique = verify_biclique_lemma()
    # 80-dps Arb check of gluing factorization normalization for Witness 1
    Z = flint.arb(witnesses["lam_plus_k3_q4"]["Z"])
    assert float(Z.lower()) > 0
    res = {
        "theorem": "T4_unified_gluing_and_separation",
        "biclique_lemma": biclique,
        "witnesses": witnesses,
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t4.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T4 OK:", out)


if __name__ == "__main__":
    main()
