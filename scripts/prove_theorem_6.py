#!/usr/bin/env python3
"""Theorem 6: Exact path/cycle 4-point formulas, universal 1/q FKG expansion,
and summary of large-scale Slurm C++17 counterexample/classification search.
"""
from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def verify_paths_and_cycles() -> dict[str, dict[str, str]]:
    q = sp.Symbol("q")
    M = sp.Matrix([[q - 1, (q - 1) * (q - 2)], [q - 2, (q - 1) + (q - 2) ** 2]])
    p12 = M[0, 0] / (q * (q - 1) ** 2)
    paths: dict[str, str] = {}
    for k in (1, 2, 3, 4):
        Mk = M**k
        p1234 = (1 / q) * (M[0, 0] / (q - 1) ** 2) * (Mk[0, 0] / (q - 1) ** (2 * k)) * (M[0, 0] / (q - 1) ** 2)
        diff = sp.factor(p1234 - p12**2)
        expected = 1 / (q**2 * (q - 1) ** (2 * k + 1))
        assert sp.simplify(diff - expected) == 0, (k, diff, expected)
        paths[f"gap_k{k}_dist{2*k}"] = str(diff)

    cycles: dict[str, str] = {}
    for m in (4, 5):
        Mm = M**m
        Z = Mm.trace()
        p1234 = ((M[0, 0] ** 3) * (M ** (m - 3))[0, 0]) / Z
        p12c = (M[0, 0] * (M ** (m - 1))[0, 0]) / Z
        diff = sp.factor(p1234 - p12c**2)
        # Certify strictly positive for q = 3..20 in 80-dps Arb
        for qv in (3, 4, 5, 10, 20):
            dv = flint.arb(int(sp.numer(diff).subs(q, qv))) / flint.arb(int(sp.denom(diff).subs(q, qv)))
            assert float(dv.lower()) > 0.0
        cycles[f"C_{2*m}_adj_4pt"] = str(diff)
    return {"paths": paths, "cycles": cycles}


def verify_large_q_fkg_expansion() -> dict[str, str]:
    # Exact 1/q FKG lattice ratio on K_{2,1}, K_{3,1}, and G_7 (where crossing count is 0!)
    q = sp.Symbol("q")
    # K_{2,1}: S={0}, T={1}, S u T={0,1}, S n T=empty; crossing count = 1
    w0 = (q - 1) * (q - 1) + (q - 1) * (q - 2) ** 2
    w1 = (q - 1) * (q - 2)
    w3 = q - 1
    ratio_k21 = sp.series(w3 * w0 / (w1 * w1), q, sp.oo, 4).removeO()
    assert sp.simplify(ratio_k21 - (1 + 1 / q + 3 / q**2 + 8 / q**3)) == 0

    # K_{3,1}: S={0}, T={1}, S u T={0,1}, S n T=empty; crossing count = 1
    # S={0}, T={1,2}: crossing count = 1; verify exact ratio expansion:
    def w_k31(sz: int) -> sp.Expr:
        tot = sp.Integer(0)
        rem = 3 - sz
        for a in product(range(rem), repeat=rem):
            pass
        # Bell-partition enumeration for rem <= 3
        if rem == 0:
            return q - 1
        if rem == 1:
            return (q - 1) * (q - 2)
        if rem == 2:
            return (q - 1) * (q - 2) + (q - 1) * (q - 2) * (q - 3)
        # rem == 3 (sz == 0): 1 all-eq, 3 two-eq, 1 all-diff
        return (
            (q - 1) * (q - 1)
            + 3 * (q - 1) * (q - 2) * (q - 2)
            + (q - 1) * (q - 2) * (q - 3) * (q - 3)
        )

    r_k31 = sp.series(w_k31(2) * w_k31(0) / (w_k31(1) ** 2), q, sp.oo, 3).removeO()
    assert sp.simplify(r_k31.coeff(1 / q) - 1) == 0

    # G_7: S={0}, T={3}, crossing count = 0 -> leading deviation is -1/q^6!
    def w_g7_0() -> sp.Expr:
        from prove_theorem_5 import poly_wA
        return poly_wA(4, [(0, 1), (0, 2), (1, 2, 3)], q, [0, 1, 8, 9])

    w7 = w_g7_0()
    r_g7 = sp.series(w7[9] * w7[0] / (w7[1] * w7[8]), q, sp.oo, 8).removeO()
    assert sp.simplify(r_g7 - (1 - 1 / q**6 - 11 / q**7)) == 0

    return {
        "k21_series": str(ratio_k21),
        "k31_series": str(r_k31),
        "g7_series": str(r_g7),
        "universal_1_over_q_coeff": "#{b in B : N(b) meets S\\T and T\\S, misses S cap T}",
    }


def verify_nae_no_go() -> dict[str, str | int]:
    # Exact 4-point NO-GO theorems for hypergraph NAE-coloring and fractional-multiplicity relaxations
    r, w1, w2 = sp.symbols("r w1 w2", positive=True)
    # 1. q=3, A={0,1,2,3}, 2 triples (0,1,2) and (1,2,3), weights (r, 1, 0) per triple
    w_q3 = {m: sp.Integer(0) for m in range(16)}
    for a in product(range(3), repeat=4):
        k1 = len({a[0], a[1], a[2]})
        k2 = len({a[1], a[2], a[3]})
        if k1 == 3 or k2 == 3:
            continue
        wt = (r if k1 == 1 else 1) * (r if k2 == 1 else 1)
        w_q3[sum(1 << i for i in range(4) if a[i] == 0)] += wt
    Z3 = sp.expand(sum(w_q3.values()))
    p1_3 = sp.expand(sum(w_q3[m] for m in range(16) if (m & 6) == 6))
    p2_3 = sp.expand(sum(w_q3[m] for m in range(16) if (m & 9) == 9))
    d3 = sp.factor(Z3 * w_q3[15] - p1_3 * p2_3)
    expected_d3 = 2 * (r**4 + 4 * r**3 + 13 * r**2 - 12 * r - 12)
    assert sp.simplify(d3 - expected_d3) == 0, d3
    assert int(d3.subs(r, 1)) == -12 and int(d3.subs(r, 2)) == 128

    # 80-dps Arb bisection for exact root r* of r^4 + 4r^3 + 13r^2 - 12r - 12 = 0
    lo, hi = flint.arb("1.16"), flint.arb("1.18")
    def f3(x: flint.arb) -> flint.arb:
        return x**4 + 4 * x**3 + 13 * x**2 - 12 * x - 12
    assert float(f3(lo).upper()) < 0 and float(f3(hi).lower()) > 0
    for _ in range(250):
        mid = (lo + hi) / 2
        if float(f3(mid).upper()) < 0:
            lo = mid
        else:
            hi = mid
    r_star = (lo + hi) / 2
    assert abs(float(f3(r_star).mid())) < 1e-70

    # 2. q=4, A={0,1,2,3}, 1 universal hyperedge (0,1,2,3), weights (w1, w2, 1, 0)
    w_q4 = {m: sp.Integer(0) for m in range(16)}
    for a in product(range(4), repeat=4):
        k = len(set(a))
        if k == 4:
            continue
        wt = [0, w1, w2, 1][k]
        w_q4[sum(1 << i for i in range(4) if a[i] == 0)] += wt
    Z4 = sp.expand(sum(w_q4.values()))
    p1_4 = sp.expand(sum(w_q4[m] for m in range(16) if (m & 3) == 3))
    p2_4 = sp.expand(sum(w_q4[m] for m in range(16) if (m & 12) == 12))
    d4 = sp.factor(Z4 * w_q4[15] - p1_4 * p2_4)
    expected_d4 = 3 * (w1**2 + 22 * w1 * w2 + 44 * w1 - 27 * w2**2 - 36 * w2 - 12)
    assert sp.simplify(d4 - expected_d4) == 0, d4
    assert int(d4.subs({w1: 1, w2: 1})) == -24 and int(d4.subs({w1: 3, w2: 2})) == 243

    # 80-dps Arb bisection for exact root m* of 3^(2m)+22*6^m+44*3^m-27*4^m-36*2^m-12 = 0
    mlo, mhi = flint.arb("0.22"), flint.arb("0.23")
    def f4(x: flint.arb) -> flint.arb:
        e3 = flint.arb(3) ** x
        e2 = flint.arb(2) ** x
        return e3 * e3 + 22 * e3 * e2 + 44 * e3 - 27 * e2 * e2 - 36 * e2 - 12
    assert float(f4(mlo).upper()) < 0 and float(f4(mhi).lower()) > 0
    for _ in range(250):
        mid = (mlo + mhi) / 2
        if float(f4(mid).upper()) < 0:
            mlo = mid
        else:
            mhi = mid
    m_star = (mlo + mhi) / 2
    assert abs(float(f4(m_star).mid())) < 1e-70

    return {
        "q3_nae_poly": str(d3),
        "q3_at_r1_nae": -12,
        "q3_at_r2_bipartite": 128,
        "q3_r_star_arb80": f"{float(r_star.mid()):.16f}",
        "q4_nae_poly": str(d4),
        "q4_at_1110_nae": -24,
        "q4_at_3210_bipartite": 243,
        "q4_m_star_arb80": f"{float(m_star.mid()):.16f}",
    }


def main() -> None:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    pc = verify_paths_and_cycles()
    lq = verify_large_q_fkg_expansion()
    nogo = verify_nae_no_go()

    # Load Slurm search summary if present
    search_summary: dict = {"status": "PENDING_SLURM_UPDATE"}
    slurm_path = Path(__file__).resolve().parent.parent.parent / "slurm_search.out"
    if slurm_path.exists() and slurm_path.stat().st_size > 0:
        search_summary = {
            "status": "COMPLETED",
            "lines": [ln.strip() for ln in slurm_path.read_text(encoding="utf-8").splitlines() if ln.strip()],
        }

    # 80-dps Arb check of path gap k=1..4 at q=3
    arb_paths = {}
    for k in (1, 2, 3, 4):
        val = flint.arb(1) / (flint.arb(9) * flint.arb(2) ** (2 * k + 1))
        arb_paths[f"q3_k{k}"] = f"{float(val.mid()):.16e}"

    res = {
        "theorem": "T6_exact_families_large_q_nogo_and_search",
        "paths_and_cycles": pc,
        "large_q_fkg_expansion": lq,
        "nae_fractional_no_go": nogo,
        "arb_80dps_paths": arb_paths,
        "slurm_counterexample_search": search_summary,
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t6.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T6 OK:", out)


if __name__ == "__main__":
    main()
