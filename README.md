# PC-1541 — Strong FKG Classes, Unified Gluing, Minimal Violations ($G_7$, $G_8$), and Hypergraph No-Go Theorems

Partial result for OpenRSI Physics Commons problem **PC-1541** (`PC-001541`): *Positive association of single-color vertex sets on one side of a bipartite graph under uniform proper colorings* (Peled & Spinka, `arXiv:2001.11566v2`, p. 48, Eq. (66)).

The general conjecture (including the unrestricted 4-point inequality with hidden vertices on $A$) remains **strictly open**. This work builds on accepted prior partial results `#7410` (F.-Y. Kuang) and `#12371` (Y. Ma), as well as Häggström (1999) for the $\deg_B \le 2$ fuzzy Potts reduction (Theorem 1, explicitly **not** claimed as new).

## Headline Results

- **Theorem 1 (corollary of Häggström 1999; not claimed as new):** Summing out $\deg_B \le 2$ vertices reduces the marginal law on $A$ to the ferromagnetic $q$-state Potts model, so $X_A$ is precisely the fuzzy Potts measure $\nu_{\phi_{p,q}, \alpha}$ with $\alpha = 1/q$ ($\alpha q = 1 \ge 1$, $(1 - \alpha)q = q - 1 \ge 1$ for all $q \ge 2$). The full FKG lattice condition (and multi-site pinning stability) follows directly from Häggström (1999), DOI `10.1214/aoap/1029962867` (as stated in Kahn–Weininger, `arXiv:0711.3136v1`, p. 2); our earlier novelty claim is withdrawn. A self-contained FK proof of this $\alpha = 1/q$ special case is retained for completeness and verification.
- **Theorem 2 ($|A| \le 3$, arbitrary $B$, all $q \ge 3$, all $\beta \in [0, \infty]$):** Full FKG lattice condition (with arbitrary multi-site pinning stability) proved in closed form via exact SymPy polynomial factorization, Jensen's inequality, and endpoint concavity.
- **Theorem 3 (Laminar $B$-neighborhoods, all $q \ge 2$):** Strictly upgrades `#12371` Section 2 from positive association to the **full FKG lattice condition** (with arbitrary multi-site pinning stability) via a 5-invariant (P1)–(P5) induction using the exact convex-combination identity $\Delta^U_S(d) = \frac{a_S \Delta^H_S(d) + b_d r_S(d) \Delta^H_S(d+1)}{a_S + b_d r_S(d)}$.
- **Theorem 4 & Lemma 4.1 (Unified multi-class gluing and finite-temperature bicliques):** **Lemma 4.1** proves the full FKG lattice condition for arbitrary bicliques $K_{n, m}$ for all $q \ge 2$ and all $\beta \in (-\infty, \infty]$ (even with per-$B$-vertex couplings $w_b \in [0, \infty)$) via the exact dual expansion $w(S) = \sum_c p_1(c)^{|S|} g(c)^{n-|S|}$, Cauchy–Schwarz, and continuity as $w_b \to 0^+$. **Theorem 4** combines Theorem 1 (Häggström 1999), Theorems 2–3, Lemma 4.1 bicliques, and (at $q = 3, \beta = \infty$) Kuang blocks (`#7410`) at single $A$-vertex attachments, with exact zero- and finite-temperature witnesses (`k4_subdiv_q4`, `lam_plus_k3_q4`, `a3_plus_k3_q4`, `biclique_k42_q3_whalf`, `biclique_k42_plus_a3_q3_whalf`).
- **Theorem 5 (Minimal FKG violations for all $q \ge 3$):**
  - Full FKG lattice: `0` simple violations for $|V| \le 6$ ($q = 3, 4, 5$); unique 7-vertex graph $G_7$ (masks `[3, 5, 14]`, 2 vertices smaller than Peled–Spinka's 9-vertex dreidel) gives $w(\{0,3\})w(\varnothing) - w(\{0\})w(\{3\}) = -(q - 1)^3(q - 2)^3 < 0$ for all $q \ge 3$.
  - 3-vertex marginal FKG & equality-pair correlation: `0` simple violations for $|A| = 4, |B| \in \{3, 4, 5\}$ ($q = 3$); 8-vertex graph $G_8$ (masks `[21, 26, 7]`, 1 vertex smaller than dreidel) violates **both** for all $q \ge 3$ with numerators $-(q - 1)^3(q - 2)^3$ and $-q^2(q - 1)^3(q - 2)^3$ (`Z = 204`, `11/17 > 9/14`, gap `2.59x` stronger than dreidel, `Cov = -1/578` at $q = 3$).
  - Exact universal polynomials for Peled–Spinka's 9-vertex dreidel: $-(q - 1)^4(q - 2)^4$ and $-q^2(q - 1)^4(q - 2)^4$.
- **Theorem 6 (Exact families, $1/q$ scaling, NAE no-go theorems, and search):** Exact path 4-point $1/(q^2(q-1)^{2k+1})$, cycle 4-point formulas, universal $1/q$ FKG crossing-count expansion (`G_7` fails at $-q^{-6}$), exact 4-point **no-go theorems** for hypergraph NAE-coloring and fractional multiplicities ($q = 3$: $-12$ at $r = 1$, $r^* = 1.1691257380249043\dots$; $q = 4$: $-24$ at $(1,1,1,0)$, $m^* = 0.2263012478775270\dots$), and `35,000+` integer-multiplicity trials with `0` PA/4-point violations (plus `2,500` joint $(X_A, Y_B)$ trials with `0` violations).

## Verification

```bash
bash verify.sh
```

`verify.sh` refuses `-O` / `-OO` and `PYTHONOPTIMIZE=1` (`exit 2`), re-runs exact `SymPy` and 80-dps `python-flint` Arb proofs, compiles and executes the zero-dependency ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`), checks `data/audit_report.json` (`8` `checked_by_calculation`, `4` flagged, `6` `manual_reading_only`), and verifies `manifest.json` SHA-256 hashes. Adversarial tamper tests: `python3 -B scripts/tamper_test.py` (`35/35` rejected).

See [proof.md](proof.md), [sources.md](sources.md), and [log.md](log.md).

## Licensing

Code is licensed under Apache-2.0; proofs, text, and generated data are licensed under CC BY 4.0. Zero third-party PDFs or `.tex` sources are redistributed in this repository.
