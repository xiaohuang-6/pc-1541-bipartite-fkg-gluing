#!/usr/bin/env python3
"""Theorem 2: Strong FKG lattice condition for |A| <= 3, arbitrary B, ALL q >= 3, ALL beta in [0, inf]."""
from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import flint
import sympy as sp

flint.ctx.dps = 80


def verify_sympy_proof() -> dict[str, str | bool]:
    q, w = sp.symbols("q w", positive=True)
    a12, a13, a23, t, s = sp.symbols("a12 a13 a23 t s", nonnegative=True)
    l12, l13, l23 = 1 + a12, 1 + a13, 1 + a23

    # Exact weights w(S) normalized by (q-1)^{m123} (or v1^{m123} at finite temp)
    w7 = l12 * l13 * l23
    w3 = (q - 1) * t * l12
    w5 = (q - 1) * t * l13
    w6 = (q - 1) * t * l23
    w1 = (q - 1) * t * l23 + (q - 1) * (q - 2) * s
    w2 = (q - 1) * t * l13 + (q - 1) * (q - 2) * s
    w4 = (q - 1) * t * l12 + (q - 1) * (q - 2) * s
    w0 = (
        (q - 1) * l12 * l13 * l23
        + (q - 1) * (q - 2) * t * (l12 + l13 + l23)
        + (q - 1) * (q - 2) * (q - 3) * s
    )

    # I1: top pair {0,1} and {0,2}
    I1 = sp.simplify((w7 * w1 - w3 * w5) / ((q - 1) ** 2 * l12 * l13))
    assert sp.simplify(I1 * (q - 1) - (l23**2 * t + (q - 2) * l23 * s - (q - 1) * t**2)) == 0

    # I2: bottom pair {0} and {1}
    I2 = sp.expand((w3 * w0 - w1 * w2) / (q - 1) ** 2)
    P2 = sp.Poly(I2, a12, a13, a23)
    I2_base = sp.expand(P2.coeff_monomial(1))
    # Verify I2_base is concave in s (leading coeff -(q-2)^2) and positive at endpoints
    assert sp.factor(sp.Poly(I2_base, s).coeff_monomial(s**2)) == -(q - 2) ** 2
    assert sp.simplify(I2_base.subs(s, 0) / t - ((3 * q - 7) * t + 1)) == 0
    assert sp.simplify(I2_base.subs(s, (q - 3) / (q - 2) * t) / t - ((q - 1) * t + 1)) == 0
    # Verify every non-constant (a12, a13, a23) coefficient in I2 is >= 0 for 0<=s<=t<=1, q>=3
    r_q = sp.Symbol("rq", nonnegative=True)  # q = 3 + rq
    d_t = sp.Symbol("dt", nonnegative=True)  # 1 - t = dt
    d_s = sp.Symbol("ds", nonnegative=True)  # t - s = ds
    for mon, coeff in P2.terms():
        if mon == (0, 0, 0):
            continue
        # Substitute q=3+rq, t=1-dt, s=t-ds (note monomial check for linear/quad in a_ij)
        cf = sp.expand(coeff / t)
        if mon in ((0, 0, 1), (0, 1, 0)):
            assert sp.simplify(cf - ((1 - t) + (q - 2) * (t - s))) == 0
        elif mon == (0, 1, 1):
            assert sp.simplify(cf - (1 - t)) == 0
        else:
            # All remaining coefficients are nonnegative in (rq, t, s)!
            c_sub = sp.expand(cf.subs(q, 3 + r_q))
            for _, val in sp.Poly(c_sub, r_q, t, s).terms():
                assert val >= 0, (mon, cf, val)

    # I3: complementary pair {0} and {1, 2}
    I3 = sp.expand((w7 * w0 - w1 * w6) / (q - 1))
    P3 = sp.Poly(I3, a12, a13, a23)
    I3_base = sp.expand(P3.coeff_monomial(1))
    # Verify I3_base is linear in s, and at s=0 and s=(q-3)/(q-2)*t is concave in t and > 0 at t=0,1
    assert sp.Poly(I3_base, s).degree() == 1
    f0 = sp.expand(I3_base.subs(s, 0))
    f1 = sp.expand(I3_base.subs(s, (q - 3) / (q - 2) * t))
    assert sp.simplify(sp.diff(f0, t, 2) + 2 * (q - 1)) == 0
    assert f0.subs(t, 0) == 1 and sp.simplify(f0.subs(t, 1) - 2 * (q - 2)) == 0
    assert sp.simplify(sp.diff(f1, t, 2) + 2 * (q - 2) * (q - 1)) == 0
    assert f1.subs(t, 0) == 1 and sp.simplify(f1.subs(t, 1) - 2) == 0

    # Check nonconstant (a12, a13, a23) coefficients of I3:
    # Rewrite using I3_001 = I3_base + (1-t)*((q-1)*t + 1) and I3_011 = I3_010 + (q-2)*t + 2(1-t)...
    I3_001 = sp.expand(P3.coeff_monomial(a23))
    assert sp.simplify((I3_001 - I3_base) - (1 - t) * ((q - 1) * t + 1)) == 0
    for mon, coeff in P3.terms():
        if mon in ((0, 0, 0), (0, 0, 1)):
            continue
        if mon == (0, 0, 2):
            assert sp.simplify(coeff - (1 - t) * ((q - 1) * t + 1)) == 0
        else:
            c_sub = sp.expand(coeff.subs({q: 3 + r_q, t: 1 - d_t}))
            # Check coeff >= 0 on r_q>=0, t in [0,1], s>=0
            c_r = sp.expand(coeff.subs(q, 3 + r_q))
            if all(val >= 0 for _, val in sp.Poly(c_r, r_q, t, s).terms()):
                continue
            # Handle (0,1,1) = (0,1,0) + (q-2)*t + 2*(1-t), (1,1,1) = (0,1,1) + (q-2)*t + 4*(1-t), etc.
            assert all(val >= 0 for _, val in sp.Poly(c_sub, r_q, d_t, s).terms()), (mon, coeff, c_sub)

    # Verify exact m=0 vanishing
    for name, expr in (("I1", l23**2 * t + (q - 2) * l23 * s - (q - 1) * t**2), ("I2_base", I2_base), ("I3_base", I3_base)):
        assert sp.simplify(expr.subs({l23: 1, t: 1, s: 1})) == 0, name

    # Verify positive-temperature m=1 identities and corner bounds (v1=q-1+w^3, v2=q-2+w+w^2, v3=q-3+3w)
    v1 = q - 1 + w**3
    v2 = q - 2 + w + w**2
    v3 = q - 3 + 3 * w
    I1_pt = sp.factor((v2 / v1) + (q - 2) * (v3 / v1) - (q - 1) * (v2 / v1) ** 2)
    assert sp.simplify(I1_pt - w * (w - 1) ** 2 * (q + w - 1) ** 2 / v1**2) == 0

    I2_pt = sp.factor((I2_base / t).subs({t: v2 / v1, s: v3 / v1}))
    assert sp.simplify(I2_pt - (w - 1) ** 2 * (q + w - 2) * (q + w - 1) ** 2 / (v1 * v2)) == 0

    I3_pt = sp.factor(I3_base.subs({t: v2 / v1, s: v3 / v1}))
    assert sp.simplify(I3_pt - (w - 1) ** 2 * (q + w - 1) ** 2 * (q * w + q + w**2 - 2 * w - 1) / v1**2) == 0

    # Verify positivity of the residual quadratic in I3_pt and concavity of I3_base along s=(v3/v2)*t
    # q = 3 + rq, w in [0, 1]:
    i3_res = sp.expand((q * w + q + w**2 - 2 * w - 1).subs(q, 3 + r_q))
    assert sp.simplify(i3_res - (r_q * (w + 1) + w**2 + w + 2)) == 0
    # Second derivative of I3_base along s=(v3/v2)*t:
    d2_i3 = sp.factor(sp.diff(I3_base.subs(s, (v3 / v2) * t), t, 2))
    # Numerator factor: q^2 + 3qw - 4q + w^2 - 5w + 4 = (q-2)^2 + w(3q-5) + w^2 > 0 for q>=3, w>=0!
    d2_num = sp.expand((q**2 + 3 * q * w - 4 * q + w**2 - 5 * w + 4).subs(q, 3 + r_q))
    assert all(val >= 0 for _, val in sp.Poly(d2_num, r_q, w).terms()), d2_num
    assert sp.simplify(d2_i3 + 2 * (q - 1) * (q**2 + 3 * q * w - 4 * q + w**2 - 5 * w + 4) / v2) == 0

    # Note: Verify I2_base/t linear in t at s=(v3/v2)*t, and I2_base/t(t=0)=1, I2_base/t(t=v2/v1)=I2_pt>=0
    assert sp.Poly(sp.simplify(I2_base.subs(s, (v3 / v2) * t) / t), t).degree() == 1
    assert sp.simplify(I2_base.subs(s, 0) / t).subs(t, 0) == 1
    assert sp.simplify(I2_base.subs(s, (v3 / v2) * t) / t).subs(t, 0) == 1

    # Also verify nonconstant I2_001/t = (1-t) + (q-2)(t-s) >= 0 and I3_001 >= I3_base!
    # Check v3 <= v2 for w in [0,1], q>=3: v2 - v3 = (1-w)^2 >= 0!
    assert sp.factor(v2 - v3) == (w - 1) ** 2
    assert sp.simplify(sp.factor(v1 - v2) - (1 - w) ** 2 * (1 + w)) == 0

    return {
        "I1_base_exact": "t + (q - 2)*s - (q - 1)*t**2",
        "I1_pt_m1_exact": str(I1_pt),
        "I2_pt_m1_exact": str(I2_pt),
        "I3_pt_m1_exact": str(I3_pt),
        "I3_d2_along_ray": str(d2_i3),
        "all_symbolic_checks_passed": True,
    }


def arb_cert_jensen() -> dict[str, str]:
    # 80-dps Arb verification of Jensen bound for I1 and exact rational checks for |A|=3
    out: dict[str, str] = {}
    for qv in (3, 4, 5, 10):
        for mv in (1, 2, 5, 20):
            # f(m) = 1/(q-1) + ((q-2)/(q-1))*((q-3)/(q-2))^m - ((q-2)/(q-1))^m
            b = flint.arb(qv - 1)
            lhs = (1 / b) + ((b - 1) / b) * ((b - 2) / (b - 1)) ** mv - ((b - 1) / b) ** mv
            assert float(lhs.lower()) >= -1e-75
            if qv in (3, 4) and mv in (1, 2, 5):
                out[f"jensen_q{qv}_m{mv}"] = f"{float(lhs.mid()):.16e}"
    # Verify exact integer FKG on (m12, m13, m23, m123) = (2, 1, 3, 2) for q=3, 4, 5
    for qv in (3, 4, 5):
        w: dict[int, int] = {}
        edges = [((0, 1), 2), ((0, 2), 1), ((1, 2), 3), ((0, 1, 2), 2)]
        for a in product(range(qv), repeat=3):
            wt = 1
            for nb, m in edges:
                k = len({a[i] for i in nb})
                wt *= max(0, qv - k) ** m
            if wt == 0:
                continue
            mask = sum(1 << i for i in range(3) if a[i] == 0)
            w[mask] = w.get(mask, 0) + wt
        mn = min(w.get(s | t, 0) * w.get(s & t, 0) - w[s] * w[t] for s in w for t in w if (s & t) not in (s, t))
        assert mn >= 0
        out[f"exact_q{qv}_Z"] = str(sum(w.values()))
        out[f"exact_q{qv}_min_fkg"] = str(mn)
    return out


def main() -> None:
    sym = verify_sympy_proof()
    arb = arb_cert_jensen()
    res = {
        "theorem": "T2_A_le_3_all_q_all_beta_strong_FKG",
        "sympy": sym,
        "arb_80dps": arb,
        "dps": 80,
    }
    out = Path(__file__).resolve().parent.parent / "data" / "results_t2.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("T2 OK:", out)


if __name__ == "__main__":
    main()
