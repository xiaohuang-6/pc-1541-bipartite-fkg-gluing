#!/usr/bin/env python3
"""Theorem 1 (corollary of Haggstrom 1999; NOT claimed as a new result):
Strong FKG lattice condition for bipartite graphs with deg_B(b) <= 2.

Summing out degree-2 B-vertices reduces the marginal law on A to a ferromagnetic
q-state Potts model (Edwards-Sokal coupling of random-cluster measure phi_{p,q}),
so X_A is precisely the fuzzy Potts measure nu_{phi_{p,q}, alpha} with alpha = 1/q.
Since alpha * q = 1 >= 1 and (1 - alpha) * q = q - 1 >= 1 for all q >= 2, the
positive (FKG) lattice condition follows directly from Haggstrom (1999),
DOI 10.1214/aoap/1029962867 (as stated in Kahn-Weininger, arXiv:0711.3136v1, p. 2).
A self-contained FK proof of this alpha = 1/q special case is kept for completeness
and independent verification only.
"""
from __future__ import annotations

import json
import math
from itertools import product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def num_components(verts: list[int], edges: list[tuple[int, int]]) -> int:
    idx = {v: i for i, v in enumerate(verts)}
    parent = list(range(len(verts)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u, v in edges:
        pu, pv = find(idx[u]), find(idx[v])
        if pu != pv:
            parent[pu] = pv
    return len({find(i) for i in range(len(verts))})


def verify_coupling_ratio_sympy() -> dict[str, str]:
    q, w1, w2 = sp.symbols("q w1 w2")
    alpha = q - 1 + w1 * w2
    gamma = q - 2 + w1 + w2
    diff = sp.factor(alpha - gamma)
    assert diff == (w1 - 1) * (w2 - 1), diff
    # Uniform coupling w = exp(-beta)
    w = sp.Symbol("w")
    ratio_minus_1 = sp.factor(((q - 1 + w**2) / (q - 2 + 2 * w)) - 1)
    assert ratio_minus_1 == (w - 1) ** 2 / (q + 2 * w - 2), ratio_minus_1
    # Zero-temp limit w=0 gives (q-1)/(q-2)
    assert sp.simplify(((q - 1 + w**2) / (q - 2 + 2 * w)).subs(w, 0) - (q - 1) / (q - 2)) == 0
    # Haggstrom (1999) fuzzy Potts condition at alpha = 1/q: alpha*q = 1, (1 - alpha)*q = q - 1 >= 1
    alpha = 1 / q
    assert sp.simplify(alpha * q - 1) == 0
    assert sp.simplify((1 - alpha) * q - (q - 1)) == 0
    for qv in range(2, 11):
        assert sp.Rational(1, qv) * qv >= 1 and (1 - sp.Rational(1, qv)) * qv >= 1
    # Edwards-Sokal single-edge identity: lam**delta = lam * ((1 - p) + p * delta) with p = 1 - 1/lam
    lam_s = sp.Symbol("lam", positive=True)
    p_s = 1 - 1 / lam_s
    assert sp.simplify(lam_s * ((1 - p_s) + p_s * 0) - 1) == 0
    assert sp.simplify(lam_s * ((1 - p_s) + p_s * 1) - lam_s) == 0
    return {
        "alpha_minus_gamma": str(diff),
        "edwards_sokal_p": "1 - 1/lam",
        "haggstrom_alpha": "1/q",
        "haggstrom_conditions": "alpha*q = 1 >= 1 and (1 - alpha)*q = q - 1 >= 1 (q >= 2)",
        "uniform_ratio_minus_1": str(ratio_minus_1),
        "zero_temp_lambda": "(q - 1)/(q - 2)",
    }


def verify_fk_identity_and_dominance() -> dict[str, int | bool]:
    # R = {0, 1, 2}, x = 3, y = 4, r = q - 1 in {1, 2, 3}
    eR = [(0, 1), (1, 2), (0, 2)]
    ex_all = [(0, 3), (1, 3)]
    ey_all = [(1, 4), (2, 4)]
    lam = {(0, 1): 2, (1, 2): 3, (0, 2): 2, (0, 3): 4, (1, 3): 2, (1, 4): 3, (2, 4): 5, (3, 4): 2}
    checked_states = 0
    for r in (1, 2, 3):
        Z_potts = sum(
            math.prod(lam[e] if a[e[0]] == a[e[1]] else 1 for e in lam)
            for a in product(range(r), repeat=5)
        )
        Z_fk = 0
        for sR in range(1 << len(eR)):
            curR = [eR[i] for i in range(len(eR)) if (sR >> i) & 1]
            kR = num_components([0, 1, 2], curR)
            wR = math.prod(lam[e] - 1 for e in curR) * (r**kR)
            Ax = sum(
                math.prod(lam[ex_all[i]] - 1 for i in range(2) if (sx >> i) & 1)
                * (r ** (num_components([0, 1, 2, 3], curR + [ex_all[i] for i in range(2) if (sx >> i) & 1]) - kR))
                for sx in range(4)
            )
            Ay = sum(
                math.prod(lam[ey_all[i]] - 1 for i in range(2) if (sy >> i) & 1)
                * (r ** (num_components([0, 1, 2, 4], curR + [ey_all[i] for i in range(2) if (sy >> i) & 1]) - kR))
                for sy in range(4)
            )
            Axy0 = sum(
                math.prod(lam[e] - 1 for e in [ex_all[i] for i in range(2) if (sx >> i) & 1] + [ey_all[i] for i in range(2) if (sy >> i) & 1])
                * (r ** (num_components([0, 1, 2, 3, 4], curR + [ex_all[i] for i in range(2) if (sx >> i) & 1] + [ey_all[i] for i in range(2) if (sy >> i) & 1]) - kR))
                for sx in range(4)
                for sy in range(4)
            )
            assert Axy0 >= Ax * Ay, (r, sR, Axy0, Ax, Ay)
            # Check monotonicity of Ax in curR
            for bit in range(len(eR)):
                if not ((sR >> bit) & 1):
                    curR2 = curR + [eR[bit]]
                    kR2 = num_components([0, 1, 2], curR2)
                    Ax2 = sum(
                        math.prod(lam[ex_all[i]] - 1 for i in range(2) if (sx >> i) & 1)
                        * (r ** (num_components([0, 1, 2, 3], curR2 + [ex_all[i] for i in range(2) if (sx >> i) & 1]) - kR2))
                        for sx in range(4)
                    )
                    assert Ax2 >= Ax, (r, sR, bit, Ax2, Ax)
            # Accumulate full FK expansion including edge (3, 4)
            inner = 0
            for sx in range(4):
                ex = [ex_all[i] for i in range(2) if (sx >> i) & 1]
                for sy in range(4):
                    ey = [ey_all[i] for i in range(2) if (sy >> i) & 1]
                    for exy in (0, 1):
                        etot = curR + ex + ey + ([(3, 4)] if exy else [])
                        wt = math.prod(lam[e] - 1 for e in ex + ey) * ((lam[(3, 4)] - 1) if exy else 1)
                        inner += wt * (r ** (num_components([0, 1, 2, 3, 4], etot) - kR))
            Z_fk += wR * inner
            checked_states += 1
        assert Z_potts == Z_fk, (r, Z_potts, Z_fk)
    return {"checked_eta_states": checked_states, "exact_potts_fk_match": True}


def exact_wA(A: int, edges: list[tuple[int, int, int]], q: int) -> dict[int, int]:
    w: dict[int, int] = {}
    for a in product(range(q), repeat=A):
        wt = 1
        for u, v, m in edges:
            wt *= (q - 1 if a[u] == a[v] else q - 2) ** m
        if wt == 0:
            continue
        mask = sum(1 << i for i in range(A) if a[i] == 0)
        w[mask] = w.get(mask, 0) + wt
    return w


def min_fkg(w: dict[int, int], A: int) -> int:
    S = 1 << A
    return min(
        w.get(s | t, 0) * w.get(s & t, 0) - w.get(s, 0) * w.get(t, 0)
        for s in range(S)
        for t in range(s + 1, S)
        if (s & t) not in (s, t)
    )


def arb_cert_pos_temp() -> dict[str, str]:
    # 80-dps Arb interval certification for lambda(beta, q) = (q - 1 + exp(-2*beta)) / (q - 2 + 2*exp(-beta))
    out: dict[str, str] = {}
    for qv in (2, 3, 4, 6):
        for bstr in ("0.2", "1.0", "3.0"):
            b = flint.arb(bstr)
            w = (-b).exp()
            lam = (flint.arb(qv - 1) + w * w) / (flint.arb(qv - 2) + flint.arb(2) * w)
            assert float(lam.lower()) > 1.0
            rhs = flint.arb(1) + (w - 1) * (w - 1) / (flint.arb(qv - 2) + flint.arb(2) * w)
            err = abs(lam - rhs)
            assert float(err.upper()) < 1e-75
            out[f"q{qv}_b{bstr}"] = f"{float(lam.mid()):.16f}"
    # Verify exact Arb FKG ratio for K_4 1-subdivision at q=4, m=[(0,1,2),(0,2,1),(0,3,3),(1,2,1),(1,3,2),(2,3,1)]
    edges = [(0, 1, 2), (0, 2, 1), (0, 3, 3), (1, 2, 1), (1, 3, 2), (2, 3, 1)]
    w = exact_wA(4, edges, 4)
    Z = sum(w.values())
    mn_ratio = min(
        flint.arb(w.get(s | t, 0) * w.get(s & t, 0)) / flint.arb(w[s] * w[t])
        for s in w
        for t in w
        if (s & t) not in (s, t)
    )
    assert float(mn_ratio.lower()) >= 1.0 - 1e-75
    out["k4m_q4_Z"] = str(Z)
    out["k4m_q4_min_fkg_ratio"] = f"{float(mn_ratio.mid()):.16f}"
    return out


def main() -> None:
    sym = verify_coupling_ratio_sympy()
    fk = verify_fk_identity_and_dominance()
    cases = [
        ("C6_q3", 3, [(0, 1, 1), (1, 2, 1), (0, 2, 1)], 3),
        ("C8_q3", 4, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 0, 1)], 3),
        ("K4_subdiv_q3", 4, [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 2, 1), (1, 3, 1), (2, 3, 1)], 3),
        ("K4_subdiv_q4", 4, [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 2, 1), (1, 3, 1), (2, 3, 1)], 4),
        ("K4_mult_q4", 4, [(0, 1, 2), (0, 2, 1), (0, 3, 3), (1, 2, 1), (1, 3, 2), (2, 3, 1)], 4),
        ("K3_mult_q5", 3, [(0, 1, 2), (1, 2, 3), (0, 2, 1)], 5),
    ]
    exact_checks = {}
    for name, A, es, qv in cases:
        w = exact_wA(A, es, qv)
        mn = min_fkg(w, A)
        assert mn >= 0, (name, mn)
        exact_checks[name] = {"A": A, "q": qv, "Z": sum(w.values()), "min_fkg_diff": mn}
    arb = arb_cert_pos_temp()
    res = {
        "theorem": "T1_degB_le_2_strong_FKG",
        "attribution": "corollary_of_Haggstrom_1999_not_claimed_new",
        "haggstrom_doi": "10.1214/aoap/1029962867",
        "haggstrom_source_ref": "arXiv:0711.3136v1 p. 2",
        "sympy": sym,
        "fk_proof_verification": fk,
        "exact_instances": exact_checks,
        "arb_80dps": arb,
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t1.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T1 OK:", out)


if __name__ == "__main__":
    main()
