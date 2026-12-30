#!/usr/bin/env python3
"""35 adversarial math, code, audit, and SHA-256 manifest tamper tests for PC-1541."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_all as CA


def expect_fail(name: str, repo_src: Path, mutator, check_manifest: bool = True, run_cpp: bool = False) -> None:
    with tempfile.TemporaryDirectory() as td:
        dst = Path(td) / "repo"
        shutil.copytree(repo_src, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
        mutator(dst)
        try:
            CA.run_verification(dst, check_manifest=check_manifest, run_cpp_live=run_cpp)
        except Exception:
            print(f"  [PASS] rejected tamper: {name}")
            return
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")


def jmod(path: Path, fn) -> None:
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    tests = [
        # Data / math mutations (no manifest check so verifier logic itself must catch them!)
        ("01_t1_ratio_formula", lambda r: jmod(r / "data/results_t1.json", lambda d: d["sympy"].update({"zero_temp_lambda": "(q-1)/(q-3)"})), False, False),
        ("02_t1_fk_states", lambda r: jmod(r / "data/results_t1.json", lambda d: d["fk_proof_verification"].update({"checked_eta_states": 23})), False, False),
        ("03_t1_fk_match_flag", lambda r: jmod(r / "data/results_t1.json", lambda d: d["fk_proof_verification"].update({"exact_potts_fk_match": False})), False, False),
        ("04_t1_arb_value", lambda r: jmod(r / "data/results_t1.json", lambda d: d["arb_80dps"].update({"q3_b1.0": "1.2345678901234567"})), False, False),
        ("05_t1_dps_downgrade", lambda r: jmod(r / "data/results_t1.json", lambda d: d.update({"dps": 53})), False, False),
        ("06_t2_i1_formula", lambda r: jmod(r / "data/results_t2.json", lambda d: d["sympy"].update({"I1_base_exact": "t + s"})), False, False),
        ("07_t2_jensen_arb", lambda r: jmod(r / "data/results_t2.json", lambda d: d["arb_80dps"].update({"jensen_q4_m2": "9.9999999999999999e-01"})), False, False),
        ("08_t2_exact_q4_fkg", lambda r: jmod(r / "data/results_t2.json", lambda d: d["arb_80dps"].update({"exact_q4_min_fkg": "-1"})), False, False),
        ("09_t2_dps_downgrade", lambda r: jmod(r / "data/results_t2.json", lambda d: d.update({"dps": 30})), False, False),
        ("10_t3_p5_identity", lambda r: jmod(r / "data/results_t3.json", lambda d: d["sympy"].update({"p5_convex_identity": "wrong"})), False, False),
        ("11_t3_ma12371_fkg", lambda r: jmod(r / "data/results_t3.json", lambda d: d["ma_12371_nonbiclique_q4"].update({"min_fkg_diff": 647})), False, False),
        ("12_t3_dps_downgrade", lambda r: jmod(r / "data/results_t3.json", lambda d: d.update({"dps": 40})), False, False),
        ("13_t4_witness_lam_k3", lambda r: jmod(r / "data/results_t4.json", lambda d: d["witnesses"]["lam_plus_k3_q4"].update({"min_fkg_diff": 1})), False, False),
        ("14_t4_witness_k4", lambda r: jmod(r / "data/results_t4.json", lambda d: d["witnesses"]["k4_subdiv_q4"].update({"Z": 999})), False, False),
        ("15_t4_dps_downgrade", lambda r: jmod(r / "data/results_t4.json", lambda d: d.update({"dps": 16})), False, False),
        ("16_t5_g7_poly", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"g7_exact_poly": "-(q - 2)**2*(q - 1)**2"})), False, False),
        ("17_t5_dreidel_fkg_poly", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"dreidel_fkg_num_poly": "-(q - 2)**3*(q - 1)**3"})), False, False),
        ("18_t5_dreidel_cov_poly", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"dreidel_cov_num_poly": "-q*(q - 2)**4*(q - 1)**4"})), False, False),
        ("19_t5_iso_classes", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"a4b3_q3_unique_iso_classes": 2})), False, False),
        ("20_t5_v6_violations", lambda r: jmod(r / "data/results_t5.json", lambda d: d["exhaustive_checks"]["A4_B2"].update({"violations": 1})), False, False),
        ("21_t5_a4b3_q4_count", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"a4b3_q4_labeled_violations": 11})), False, False),
        ("22_t6_path_formula", lambda r: jmod(r / "data/results_t6.json", lambda d: d["paths_and_cycles"]["paths"].update({"gap_k1_dist2": "1/q"})), False, False),
        ("23_t6_k21_series", lambda r: jmod(r / "data/results_t6.json", lambda d: d["large_q_fkg_expansion"].update({"k21_series": "1 + 2/q"})), False, False),
        ("24_t5_g8_fkg_poly", lambda r: jmod(r / "data/results_t5.json", lambda d: d.update({"g8_fkg_num_poly": "-(q - 2)**4*(q - 1)**4"})), False, False),
        ("25_t6_nae_r_star", lambda r: jmod(r / "data/results_t6.json", lambda d: d["nae_fractional_no_go"].update({"q3_r_star_arb80": "1.2000000000000000"})), False, False),
        ("26_audit_hardcoded_verified", lambda r: jmod(r / "data/audit_report.json", lambda d: d["checked_by_calculation"][0].update({"verified": True})), False, False),
        ("27_audit_flagged_count_mismatch", lambda r: jmod(r / "data/audit_report.json", lambda d: d.update({"flagged_count": 0})), False, False),
        ("28_audit_bad_schema", lambda r: jmod(r / "data/audit_report.json", lambda d: d.update({"schema": "fake/0"})), False, False),
        # Live C++17 mismatch tamper
        ("29_cpp_g7_tamper", lambda r: (r / "cpp/crosscheck.cpp").write_text((r / "cpp/crosscheck.cpp").read_text(encoding="utf-8").replace("g7_q3 != -8", "g7_q3 != -9"), encoding="utf-8"), False, True),
        # SHA-256 manifest tamper tests
        ("30_manifest_byte_flip_readme", lambda r: (r / "README.md").write_text((r / "README.md").read_text(encoding="utf-8") + " ", encoding="utf-8"), True, False),
        ("31_manifest_extra_untracked_file", lambda r: (r / "rogue.txt").write_text("tamper\n", encoding="utf-8"), True, False),
        ("32_manifest_bad_hash", lambda r: jmod(r / "manifest.json", lambda d: d["files"]["LICENSE"].update({"sha256": "0" * 64})), True, False),
        # Revision-1 tamper tests (Haggstrom attribution + Lemma 4.1 biclique finite-beta checks)
        ("33_t1_attribution_tamper", lambda r: jmod(r / "data/results_t1.json", lambda d: d.update({"attribution": "new_theorem"})), False, False),
        ("34_t4_biclique_min_fkg", lambda r: jmod(r / "data/results_t4.json", lambda d: d["biclique_lemma"].update({"k42_q3_whalf_min_fkg": -1})), False, False),
        ("35_cpp_biclique_tamper", lambda r: (r / "cpp/crosscheck.cpp").write_text((r / "cpp/crosscheck.cpp").read_text(encoding="utf-8").replace("t4_k42_h_fkg < 0", "t4_k42_h_fkg < 999999999999"), encoding="utf-8"), False, True),
    ]
    print(f"Running {len(tests)} adversarial tamper tests...")
    for name, fn, chk_m, run_c in tests:
        expect_fail(name, repo, fn, check_manifest=chk_m, run_cpp=run_c)
    print(f"ALL {len(tests)}/{len(tests)} TAMPER TESTS REJECTED")


if __name__ == "__main__":
    main()
