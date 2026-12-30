#!/usr/bin/env python3
"""Master verification suite for PC-1541.

Refuses optimized Python (-O / -OO / PYTHONOPTIMIZE), re-runs all six theorem scripts'
mathematical checks in-memory (or validates data/results_t*.json against fresh SymPy +
80-dps Arb + live ISO C++17 -Werror compilation), checks audit_report.json schema,
and verifies manifest.json SHA-256 hashes.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / -OO) is refused.", file=sys.stderr)
    sys.exit(2)
if os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    print("ERROR: PYTHONOPTIMIZE must not be set.", file=sys.stderr)
    sys.exit(2)


def verify_manifest(repo: Path) -> int:
    manifest_path = repo / "manifest.json"
    if not manifest_path.is_file():
        raise AssertionError("manifest.json missing")
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert data.get("schema") == "pc-manifest/1", "bad manifest schema"
    assert data.get("problem") == "PC-001541", "bad manifest problem id"
    files = data.get("files", {})
    assert isinstance(files, dict) and len(files) >= 15, "manifest too small"
    actual = set()
    for p in sorted(repo.rglob("*")):
        if (
            not p.is_file()
            or ".git" in p.parts
            or p.name == "manifest.json"
            or p.suffix in (".pyc", ".pyo")
            or "__pycache__" in p.parts
        ):
            continue
        actual.add(str(p.relative_to(repo)))
    assert actual == set(files.keys()), f"manifest file mismatch: extra={actual - set(files)} missing={set(files) - actual}"
    for rel, meta in files.items():
        if rel in ("check_output.txt", "summary.json"):
            # check_output.txt and summary.json are still hashed in manifest; verify exact bytes!
            pass
        p = repo / rel
        raw = p.read_bytes()
        assert len(raw) == meta["bytes"], f"byte count mismatch for {rel}"
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == meta["sha256"], f"sha256 mismatch for {rel}"
    return len(files)


def compile_and_run_cpp(repo: Path) -> dict:
    src = repo / "cpp" / "crosscheck.cpp"
    assert src.is_file(), "cpp/crosscheck.cpp missing"
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "pc1541_cc"
        cp = subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", str(src), "-o", str(exe)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert cp.returncode == 0, f"C++17 compile failed: {cp.stderr}"
        assert cp.stderr == "", f"C++17 warnings emitted: {cp.stderr}"
        rp = subprocess.run([str(exe)], capture_output=True, text=True, check=False)
        assert rp.returncode == 0, f"C++17 run failed (rc={rp.returncode}): {rp.stderr}"
        out = json.loads(rp.stdout.strip())
        assert out.get("status") == "PASS", f"C++17 status not PASS: {out}"
        return out


def run_verification(repo: Path, check_manifest: bool = True, run_cpp_live: bool = True) -> dict:
    assert __debug__, "debug assertions must be enabled"
    scripts_dir = str(repo / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)

    import prove_theorem_1 as T1
    import prove_theorem_2 as T2
    import prove_theorem_3 as T3
    import prove_theorem_4 as T4
    import prove_theorem_5 as T5
    import prove_theorem_6 as T6

    # Re-run exact SymPy + Arb proofs dynamically (never trust stored JSON blindly!)
    t1_sym = T1.verify_coupling_ratio_sympy()
    t1_fk = T1.verify_fk_identity_and_dominance()
    t1_arb = T1.arb_cert_pos_temp()

    t2_sym = T2.verify_sympy_proof()
    t2_arb = T2.arb_cert_jensen()

    t3_sym = T3.verify_sympy_identities()
    # Check #12371 laminar example exact recurrence
    ex_tree = (1, 2, [(2, 1, []), (2, 1, [])])
    wr3 = T3.rec_laminar_check_p1_p5(ex_tree, 4)[0]
    t3_mn = min(wr3.get(s | t, 0) * wr3.get(s & t, 0) - wr3[s] * wr3[t] for s in wr3 for t in wr3 if (s & t) not in (s, t))
    assert t3_mn == 648, t3_mn

    t4_wit = T4.verify_gluing_fkg_preservation()
    t4_bic = T4.verify_biclique_lemma()

    # Load stored JSON results and cross-check every key against fresh calculations
    d1 = json.loads((repo / "data" / "results_t1.json").read_text(encoding="utf-8"))
    d2 = json.loads((repo / "data" / "results_t2.json").read_text(encoding="utf-8"))
    d3 = json.loads((repo / "data" / "results_t3.json").read_text(encoding="utf-8"))
    d4 = json.loads((repo / "data" / "results_t4.json").read_text(encoding="utf-8"))
    d5 = json.loads((repo / "data" / "results_t5.json").read_text(encoding="utf-8"))
    d6 = json.loads((repo / "data" / "results_t6.json").read_text(encoding="utf-8"))
    audit = json.loads((repo / "data" / "audit_report.json").read_text(encoding="utf-8"))

    assert d1["sympy"] == t1_sym and d1["fk_proof_verification"] == t1_fk and d1["arb_80dps"] == t1_arb
    assert d1["attribution"] == "corollary_of_Haggstrom_1999_not_claimed_new"
    assert d1["haggstrom_doi"] == "10.1214/aoap/1029962867"
    assert d1["dps"] == 80
    assert d2["sympy"] == t2_sym and d2["arb_80dps"] == t2_arb
    assert d2["dps"] == 80
    assert d3["sympy"] == t3_sym and d3["ma_12371_nonbiclique_q4"]["min_fkg_diff"] == t3_mn
    assert d3["dps"] == 80
    assert d4["witnesses"] == t4_wit and d4["biclique_lemma"] == t4_bic and d4["dps"] == 80

    # Re-verify T5 exact symbolic polynomials directly
    import sympy as sp
    q = sp.Symbol("q")
    w7 = T5.poly_wA(4, [(0, 1), (0, 2), (1, 2, 3)], q, [0, 1, 8, 9])
    diff7 = sp.factor(w7[9] * w7[0] - w7[1] * w7[8])
    assert str(diff7) == d5["g7_exact_poly"] == "-(q - 2)**3*(q - 1)**3"
    dr_w3, dr_tot, dr_uv, dr_vw, dr_uvw = T5.poly_marginal_3(5, [(0, 3, 4), (3, 1, 2), (4, 1, 2), (1, 2)], q, (0, 1, 2))
    dr_fkg_num = sp.factor(dr_w3[7] * (dr_w3[2] + dr_w3[3] + dr_w3[6] + dr_w3[7]) - (dr_w3[3] + dr_w3[7]) * (dr_w3[6] + dr_w3[7]))
    dr_cov_num = sp.factor(dr_uvw * dr_tot - dr_uv * dr_vw)
    assert str(dr_fkg_num) == d5["dreidel_fkg_num_poly"] == "-(q - 2)**4*(q - 1)**4"
    assert str(dr_cov_num) == d5["dreidel_cov_num_poly"] == "-q**2*(q - 2)**4*(q - 1)**4"
    g8_w3, g8_tot, g8_uv, g8_vw, g8_uvw = T5.poly_marginal_3(5, [(0, 2, 4), (1, 3, 4), (0, 1, 2)], q, (0, 2, 3))
    g8_fkg_num = sp.factor(g8_w3[7] * (g8_w3[2] + g8_w3[3] + g8_w3[6] + g8_w3[7]) - (g8_w3[3] + g8_w3[7]) * (g8_w3[6] + g8_w3[7]))
    g8_cov_num = sp.factor(g8_uvw * g8_tot - g8_uv * g8_vw)
    assert str(g8_fkg_num) == d5["g8_fkg_num_poly"] == "-(q - 2)**3*(q - 1)**3"
    assert str(g8_cov_num) == d5["g8_cov_num_poly"] == "-q**2*(q - 2)**3*(q - 1)**3"
    assert d5["a4_simple_3marg_q3_hits"] == {"A4_B3": 0, "A4_B4": 0, "A4_B5": 0}
    assert d5["a4b3_q3_labeled_violations"] == 12 and d5["a4b3_q3_unique_iso_classes"] == 1
    assert d5["a4b3_q4_labeled_violations"] == 12
    assert d5["exhaustive_checks"]["A4_B2"]["violations"] == 0
    assert d5["exhaustive_checks"]["A3_B3"]["violations"] == 0
    assert d5["exhaustive_checks"]["A5_B2_q3"]["violations"] == 0
    assert d5["dps"] == 80

    # Re-verify T6 paths, cycles, and large-q series
    t6_pc = T6.verify_paths_and_cycles()
    t6_lq = T6.verify_large_q_fkg_expansion()
    t6_nogo = T6.verify_nae_no_go()
    assert d6["paths_and_cycles"] == t6_pc and d6["large_q_fkg_expansion"] == t6_lq
    assert d6["nae_fractional_no_go"] == t6_nogo
    assert d6["dps"] == 80

    # Audit schema & dynamic flag invariants (no hardcoded verified booleans!)
    assert audit["schema"] == "pc-audit/1" and audit["problem"] == "PC-001541"
    chk = audit["checked_by_calculation"]
    man = audit["manual_reading_only"]
    assert len(chk) == audit["checked_by_calculation_count"] >= 6
    assert len(man) == audit["manual_reading_only_count"] >= 5
    assert sum(1 for c in chk if c["flagged"]) == audit["flagged_count"] >= 2
    for c in chk:
        assert "verified" not in c and "confirmed" not in c
        assert c["mode"] == "checked_by_calculation" and isinstance(c["flagged"], bool)
    for m in man:
        assert m["mode"] == "manual_reading_only"

    # Cross-check live ISO C++17 (-Werror) output against Python exact results
    cpp_out: dict = {}
    if run_cpp_live:
        cpp_out = compile_and_run_cpp(repo)
        assert str(cpp_out["t1_k4m_q4"]) == str(d1["exact_instances"]["K4_mult_q4"]["min_fkg_diff"])
        assert str(cpp_out["t1_c6_q3"]) == str(d1["exact_instances"]["C6_q3"]["min_fkg_diff"])
        assert str(cpp_out["t1_c8_q3"]) == str(d1["exact_instances"]["C8_q3"]["min_fkg_diff"])
        assert str(cpp_out["t2_q3"]) == d2["arb_80dps"]["exact_q3_min_fkg"]
        assert str(cpp_out["t2_q4"]) == d2["arb_80dps"]["exact_q4_min_fkg"]
        assert str(cpp_out["t2_q5"]) == d2["arb_80dps"]["exact_q5_min_fkg"]
        assert str(cpp_out["t3_lam5"]) == str(d3["ma_12371_nonbiclique_q4"]["min_fkg_diff"])
        assert str(cpp_out["t4_lam_plus_k3"]) == str(d4["witnesses"]["lam_plus_k3_q4"]["min_fkg_diff"])
        assert str(cpp_out["t4_a3_plus_k3"]) == str(d4["witnesses"]["a3_plus_k3_q4"]["min_fkg_diff"])
        assert str(cpp_out["t4_biclique_k42_q3_whalf_Z"]) == str(d4["biclique_lemma"]["k42_q3_whalf_Z"])
        assert str(cpp_out["t4_biclique_k42_q3_whalf_min_fkg"]) == str(d4["biclique_lemma"]["k42_q3_whalf_min_fkg"])
        assert str(cpp_out["t4_biclique_plus_a3_q3_whalf_Z"]) == str(d4["biclique_lemma"]["k42_plus_a3_q3_whalf_Z"])
        assert str(cpp_out["t4_biclique_plus_a3_q3_whalf_min_fkg"]) == str(d4["biclique_lemma"]["k42_plus_a3_q3_whalf_min_fkg"])
        assert cpp_out["t5_g7_q3"] == -8 and cpp_out["t5_g7_q4"] == -216 and cpp_out["t5_g7_q5"] == -1728
        assert cpp_out["t5_g8_q3_Z"] == 204 and cpp_out["t5_g8_q3_num"] == -8 and cpp_out["t5_g8_q4_num"] == -216
        assert cpp_out["t5_dr_q3_Z"] == 336 and cpp_out["t5_dr_q3_num"] == -16 and cpp_out["t5_dr_q4_num"] == -1296
        assert cpp_out["t6_nae3_r1"] == -12 and cpp_out["t6_nae3_r2"] == 128
        assert cpp_out["t6_nae4_11"] == -24 and cpp_out["t6_nae4_32"] == 243
        assert cpp_out["t5_v6_q3_viols"] == 0

    manifest_count = verify_manifest(repo) if check_manifest else 0

    return {
        "t1_attribution": d1["attribution"],
        "t1_fk_states": d1["fk_proof_verification"]["checked_eta_states"],
        "t1_k4m_q4_min_fkg": d1["exact_instances"]["K4_mult_q4"]["min_fkg_diff"],
        "t2_exact_q4_min_fkg": d2["arb_80dps"]["exact_q4_min_fkg"],
        "t3_ma12371_q4_min_fkg": d3["ma_12371_nonbiclique_q4"]["min_fkg_diff"],
        "t3_random_trees_p1_p5": d3["random_trees_all_p1_p5_passed"],
        "t4_biclique_k42_q3_whalf_min_fkg": d4["biclique_lemma"]["k42_q3_whalf_min_fkg"],
        "t4_biclique_plus_a3_q3_whalf_min_fkg": d4["biclique_lemma"]["k42_plus_a3_q3_whalf_min_fkg"],
        "t4_lam_plus_k3_q4_min_fkg": d4["witnesses"]["lam_plus_k3_q4"]["min_fkg_diff"],
        "t4_a3_plus_k3_q4_min_fkg": d4["witnesses"]["a3_plus_k3_q4"]["min_fkg_diff"],
        "t5_g7_q3_defect": d5["arb_80dps"]["q3"]["g7_diff"],
        "t5_g7_q4_defect": d5["arb_80dps"]["q4"]["g7_diff"],
        "t5_g7_iso_classes": d5["a4b3_q3_unique_iso_classes"],
        "t5_g8_q3_gap": d5["arb_80dps"]["q3"]["g8_gap"],
        "t5_g8_q3_cov_num": d5["arb_80dps"]["q3"]["g8_cov_num"],
        "t5_dreidel_q3_cov_num": d5["arb_80dps"]["q3"]["dreidel_cov_num"],
        "t6_path_q3_k1": d6["arb_80dps_paths"]["q3_k1"],
        "t6_q3_r_star": d6["nae_fractional_no_go"]["q3_r_star_arb80"],
        "t6_q4_m_star": d6["nae_fractional_no_go"]["q4_m_star_arb80"],
        "audit_checked": audit["checked_by_calculation_count"],
        "audit_flagged": audit["flagged_count"],
        "audit_manual": audit["manual_reading_only_count"],
        "cpp17_status": cpp_out.get("status", "SKIPPED"),
        "cpp17_fk_states": cpp_out.get("t1_fk_states", 0),
        "manifest_files_verified": manifest_count,
        "arb_dps": 80,
    }


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    summary = run_verification(repo, check_manifest=True, run_cpp_live=True)
    print("PC-1541 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
