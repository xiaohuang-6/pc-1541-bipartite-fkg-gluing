#!/usr/bin/env python3
"""Theorem 3: Strong FKG lattice condition for ALL laminar B-neighborhoods, ALL q >= 2.

Strictly strengthens prior PA-only result (#12371 Section 2) by proving the full FKG lattice
condition (hence arbitrary multi-site pinning stability on A) via a 5-invariant (P1)-(P5)
bottom-up induction featuring the exact convex-combination identity for
Delta_d = (q - 1 - d) * (1 - r_d).
"""
from __future__ import annotations

import json
import random
from itertools import product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def verify_sympy_identities() -> dict[str, str | bool]:
    a, b, d, u, v, h0, h1, h2 = sp.symbols("a b d u v h0 h1 h2", positive=True)
    gam, al, rS, rT = sp.symbols("gam al rS rT", positive=True)
    g, A, R = sp.symbols("g A R", nonnegative=True)

    # (P5) convex combination identity
    t0 = a * h0 + b * h1
    t1 = (a + 1) * h1 + (b - 1) * h2
    D0 = b * (1 - h1 / h0)
    D1 = (b - 1) * (1 - h2 / h1)
    Dt0 = b * (1 - t1 / t0)
    assert sp.simplify(Dt0 - (a * D0 + b * (h1 / h0) * D1) / (a + b * (h1 / h0))) == 0

    # (P2) partial derivatives of g_d(u, v) = u*(d+1 + (b-1)*v)/(d + b*u)
    gd = u * ((d + 1) + (b - 1) * v) / (d + b * u)
    dg_du = sp.factor(sp.diff(gd, u))
    dg_dv = sp.factor(sp.diff(gd, v))
    assert sp.simplify(dg_du - d * (d + 1 + (b - 1) * v) / (b * u + d) ** 2) == 0
    assert sp.simplify(dg_dv - u * (b - 1) / (b * u + d)) == 0

    # (P2) S=empty vs T!=empty reduction directly to (P5):
    gd1 = u * ((d + 2) + (b - 1) * v) / (d + 1 + b * u)
    diff_g = sp.factor(gd - gd1)
    assert sp.simplify(sp.numer(diff_g) / u - (b * (1 - u) - (b - 1) * (1 - v))) == 0

    # (P1) cross-term lower bound: alpha*(u+v) - (rS+rT) >= 0 when alpha>=1, v=gamma*rT>=rT, rT>=rS, alpha*u*v>=rS*rT
    cross = sp.simplify(rS * rT / (gam * rT) + al * gam * rT - rS - rT)
    cross_num = sp.expand(cross * gam).subs({gam: 1 + g, al: 1 + A, rT: rS + R})
    cross_num = sp.expand(cross_num)
    # Check exact SOS-like nonnegative expansion:
    target = A * (1 + g) ** 2 * (rS + R) + R * g * (1 + g) + rS * g**2
    assert sp.simplify(cross_num - target) == 0

    # (P3) log-concavity boundary factor: L^2 - (1-r)^2 = (L - 1 + r)*(L + 1 - r)
    L, r = sp.symbols("L r", real=True)
    assert sp.expand((L - 1 + r) * (L + 1 - r) - (L**2 - (1 - r) ** 2)) == 0

    return {
        "p5_convex_identity": "(a*D_d + b*r_d*D_{d+1}) / (a + b*r_d)",
        "p2_dg_du": str(dg_du),
        "p2_dg_dv": str(dg_dv),
        "p2_gap_numerator_over_u": "b*(1 - u) - (b - 1)*(1 - v) == Delta(d) - Delta(d+1)",
        "p1_cross_bound": "A*(1+g)^2*(rS+R) + R*g*(1+g) + rS*g^2 >= 0",
        "all_identities_exact_zero": True,
    }


def rec_laminar_check_p1_p5(root: tuple, q: int) -> list[dict[int, int]]:
    m_v, mult_v, children = root
    c_Us = [rec_laminar_check_p1_p5(c, q) for c in children]

    def sz(node: tuple) -> int:
        return node[0] + sum(sz(c) for c in node[2])

    cszs = [sz(c) for c in children]
    H: list[dict[int, int]] = [{} for _ in range(q)]
    for k in range(q):
        cur = {0: 1}
        shift = 0
        for _ in range(m_v):
            nxt: dict[int, int] = {}
            for m, wt in cur.items():
                nxt[m | (1 << shift)] = nxt.get(m | (1 << shift), 0) + wt
                if q - 1 - k > 0:
                    nxt[m] = nxt.get(m, 0) + wt * (q - 1 - k)
            cur = nxt
            shift += 1
        for cu, csz in zip(c_Us, cszs):
            nxt = {}
            dm = cu[k]
            for m1, w1 in cur.items():
                for m2, w2 in dm.items():
                    nxt[m1 | (m2 << shift)] = nxt.get(m1 | (m2 << shift), 0) + w1 * w2
            cur = nxt
            shift += csz
        H[k] = cur

    def assert_invariants(arr: list[dict[int, int]]) -> None:
        # (P1)
        for d in range(q):
            wd = arr[d]
            keys = list(wd)
            for i, s in enumerate(keys):
                for t in keys[i + 1 :]:
                    if (s & t) in (s, t):
                        continue
                    assert wd.get(s | t, 0) * wd.get(s & t, 0) >= wd[s] * wd[t]
        # (P2)
        for d in range(q - 1):
            u0, u1 = arr[d], arr[d + 1]
            for s in u0:
                for t in u0:
                    if (s & t) == s and s != t:
                        assert u1.get(s, 0) * u0.get(t, 0) <= u0.get(s, 0) * u1.get(t, 0)
        # (P3) & (P4) & (P5)
        for d in range(q - 1):
            for s in arr[d]:
                assert arr[d + 1].get(s, 0) <= arr[d][s]
        for d in range(q - 2):
            b = q - 1 - d
            for s in arr[d]:
                h0 = arr[d][s]
                h1 = arr[d + 1].get(s, 0)
                h2 = arr[d + 2].get(s, 0)
                assert h1 * h1 >= h0 * h2
                if h1 > 0:
                    assert b * h1 * h1 <= h0 * h1 + (b - 1) * h0 * h2

    assert_invariants(H)
    U = H
    for _ in range(mult_v):
        nxtU: list[dict[int, int]] = [{} for _ in range(q)]
        for d in range(q):
            res: dict[int, int] = {}
            keys = set(U[d]) | (set(U[d + 1]) if d + 1 < q else set())
            for m in keys:
                val = ((d + 1) if m == 0 else d) * U[d].get(m, 0)
                if d + 1 < q:
                    val += (q - 1 - d) * U[d + 1].get(m, 0)
                if val > 0:
                    res[m] = val
            nxtU[d] = res
        U = nxtU
        assert_invariants(U)
    return U


def brute_wA(A: int, nbs: list[tuple[int, ...]], q: int) -> dict[int, int]:
    w: dict[int, int] = {}
    for col in product(range(q), repeat=A):
        wt = 1
        for nb in nbs:
            k = len({col[i] for i in nb})
            if k >= q:
                wt = 0
                break
            wt *= q - k
        if wt == 0:
            continue
        m = sum(1 << i for i in range(A) if col[i] == 0)
        w[m] = w.get(m, 0) + wt
    return w


def main() -> None:
    sym = verify_sympy_identities()
    # Cross-check exact recurrence against brute force on #12371's non-biclique laminar example and deeper trees
    ex_nbs = [(0, 1, 2, 3, 4), (0, 1, 2, 3, 4), (0, 1), (2, 3)]
    ex_tree = (1, 2, [(2, 1, []), (2, 1, [])])  # root leaf=4, kid1={0,1}, kid2={2,3}
    wr = rec_laminar_check_p1_p5(ex_tree, 4)[0]
    wb = brute_wA(5, ex_nbs, 4)
    # Remap brute order [4, 0, 1, 2, 3]
    order = [4, 0, 1, 2, 3]
    wb_map = {sum((1 << ni) for ni, oi in enumerate(order) if (m >> oi) & 1): v for m, v in wb.items()}
    assert wr == wb_map
    Z_ex = sum(wr.values())
    mn_ex = min(wr.get(s | t, 0) * wr.get(s & t, 0) - wr[s] * wr[t] for s in wr for t in wr if (s & t) not in (s, t))
    assert mn_ex >= 0

    # Random stress test of all 5 invariants (P1)-(P5)
    rng = random.Random(20261541)
    checked = 0
    for qv in (2, 3, 4, 5, 6):
        for _ in range(20):
            rem = [4 if qv >= 5 else 5]

            def build(depth: int) -> tuple | None:
                if rem[0] <= 0:
                    return None
                if depth >= 3 or (depth >= 1 and rng.random() < 0.45):
                    m = rng.randint(1, min(2, rem[0]))
                    rem[0] -= m
                    return (m, rng.randint(1, 3), [])
                m = rng.randint(0, min(1, rem[0]))
                rem[0] -= m
                nk = rng.randint(1, min(3, max(1, rem[0])))
                kids = [c for _ in range(nk) if rem[0] > 0 and (c := build(depth + 1)) is not None]
                if m == 0 and not kids:
                    return None
                return (m, rng.randint(1, 3), kids)

            tr = build(0)
            if tr is not None:
                rec_laminar_check_p1_p5(tr, qv)
                checked += 1

    # 80-dps Arb check of min FKG ratio for the #12371 non-biclique laminar example at q=4
    mn_ratio = min(
        flint.arb(wr.get(s | t, 0) * wr.get(s & t, 0)) / flint.arb(wr[s] * wr[t])
        for s in wr
        for t in wr
        if (s & t) not in (s, t)
    )
    assert float(mn_ratio.lower()) >= 1.0 - 1e-75

    res = {
        "theorem": "T3_laminar_strong_FKG_all_q",
        "sympy": sym,
        "random_trees_all_p1_p5_passed": checked,
        "ma_12371_nonbiclique_q4": {
            "Z": Z_ex,
            "min_fkg_diff": mn_ex,
            "min_fkg_ratio_arb80": f"{float(mn_ratio.mid()):.16f}",
        },
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T3 OK:", out)


if __name__ == "__main__":
    main()
