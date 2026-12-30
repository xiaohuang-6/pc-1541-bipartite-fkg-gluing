# Strong FKG Lattice Inequalities, Unified Gluing, Minimal Counterexamples, and Hypergraph No-Go Theorems for PC-1541

Let $G = (A, B; E)$ be a finite simple bipartite graph and let $q \ge 2$ be an integer. For a proper $q$-coloring $f : A \cup B \to \{1, \dots, q\}$ sampled uniformly (or, at inverse temperature $\beta \in (-\infty, \infty]$, weighted by $\prod_{uv \in E} w_{uv}^{\delta_{f(u), f(v)}}$ with $w_{uv} = e^{-\beta_{uv}} \ge 0$, where $\beta = \infty$ recovers uniform proper $q$-colorings), define the single-color indicator vector
$$X_a := \mathbf{1}\{f(a) = 1\} \qquad (a \in A),$$
and denote the unnormalized marginal weight of $S \subseteq A$ by $w(S) := \sum_{a : \{i \in A : a_i = 1\} = S} \operatorname{wt}(a)$, where $\operatorname{wt}(a) = \prod_{b \in B} \sum_{c=1}^q \prod_{i \in N(b)} w_{bi}^{\delta_{c, a_i}}$.

We recall that $w : 2^A \to [0, \infty)$ satisfies the **FKG lattice condition** (Fortuin–Kasteleyn–Ginibre 1971) if
$$w(S \cup T)\,w(S \cap T) \ge w(S)\,w(T) \qquad \forall S, T \subseteq A.$$
By the FKG theorem, the lattice condition implies **positive association** (Eq. (66) of Peled–Spinka, `arXiv:2001.11566v2`):
$$\mathbb{E}[F(X)\,H(X)] \ge \mathbb{E}[F(X)]\,\mathbb{E}[H(X)]$$
for all coordinatewise nondecreasing $F, H : \{0, 1\}^A \to \mathbb{R}$. Moreover, unlike positive association alone, the FKG lattice condition is **closed under arbitrary multi-site conditioning** ($X_i = c_i$ for any $i \in C \subseteq A$ and $c \in \{0, 1\}^C$).

This document addresses OpenRSI Physics Commons problem **PC-1541** (`PC-001541`, Peled–Spinka `arXiv:2001.11566v2`, p. 48, Eq. (66)). Prior accepted partial results establish:
- **Issue `#7410` (F.-Y. Kuang):** For $q = 3$ and $\beta = \infty$, positive association (with one-bit pins) for $|A| \le 4$ (arbitrary $B$) via a Bernstein polynomial certificate, and for arbitrary $|A|$ when no $A$-coloring uses all three colors (FKG lattice condition), plus single-$A$-vertex gluing; also a 7-vertex FKG violation at $q = 3$.
- **Issue `#12371` (Y. Ma):** For all $q \ge 3$ and $\beta = \infty$, joint $(X_A, Y_B)$ positive association for trees of bicliques glued at single vertices on either side, and $X_A$ positive association (without FKG or pinning claims) for laminar $B$-neighborhoods.

Below, **Theorem 1** is recalled as a **direct corollary of Häggström (1999)** — we explicitly **withdraw** the earlier claim that it is a new theorem — and we prove **five new theorems (Theorems 2–6)** together with **Lemma 4.1** (strong FKG for general bicliques at all $\beta \in (-\infty, \infty]$) strictly extending both prior submissions. All symbolic identities are verified in `SymPy`, numerical bounds in 80-dps `python-flint` Arb, and exact integer instances independently in zero-dependency ISO C++17 (`-Wall -Wextra -Werror`).

---

## Theorem 1 (Corollary of Häggström 1999; not claimed as new) — Degree-$\le 2$ Class: Strong FKG for All $q \ge 2$ and All Couplings

*Attribution:* This result is a **direct consequence of Häggström (1999)** (*Ann. Appl. Probab.* **9**, 1149–1159, DOI `10.1214/aoap/1029962867`, as stated in the introduction of Kahn–Weininger, `arXiv:0711.3136v1`, p. 2) and is **not claimed as a new theorem** (withdrawing our earlier novelty claim).

**Theorem 1 (Häggström 1999, $\alpha = 1/q$).** *Let $G = (A, B; E)$ be any finite bipartite graph with $\deg_B(b) \le 2$ for every $b \in B$ (arbitrary $|A|$, arbitrary cycles, cliques, expanders, and parallel $B$-vertices sharing the same pair in $A$). Let $q \ge 2$, and let edge weights satisfy $w_{bu}, w_{bv} \in [0, 1]$ (antiferromagnetic Potts, including uniform proper $q$-colorings at $w = 0$) or $w_{bu}, w_{bv} \in [1, \infty)$ (ferromagnetic Potts) for every degree-2 vertex $b \in B$ with $N(b) = \{u, v\}$. Then $X_A$ satisfies the full FKG lattice condition on $2^A$, hence positive association under arbitrary multi-site pinnings on $A$.*

**Proof (direct reduction to Häggström 1999).** Vertices $b \in B$ with $\deg_B(b) = 0$ contribute constant factor $q$, and those with $\deg_B(b) = 1$ contribute constant factor $q - 1 + w_{bu}$. For $b \in B$ with $N(b) = \{u, v\}$, summing over $c \in \{1, \dots, q\}$ gives
$$\alpha_b = q - 1 + w_{bu} w_{bv} \quad (a_u = a_v), \qquad \gamma_b = q - 2 + w_{bu} + w_{bv} \quad (a_u \ne a_v).$$
Since $\alpha_b - \gamma_b = (w_{bu} - 1)(w_{bv} - 1) \ge 0$, we have $\alpha_b \ge \gamma_b \ge 0$. Note that $\gamma_b = 0$ occurs precisely when $q = 2$ and $w_{bu} = w_{bv} = 0$ (the hard equality limit $a_u = a_v$), which follows from the strictly positive case by continuity upon replacing $w_{bu}, w_{bv}$ with $\varepsilon \to 0^+$ (since every $w_\varepsilon(S)$ is a polynomial in $\varepsilon$ and the FKG lattice condition is a closed inequality). Assume henceforth $\gamma_b > 0$, so $\lambda_b := \alpha_b / \gamma_b \ge 1$ is finite (for proper $q$-colorings with $w = 0$ and $q \ge 3$, $\lambda_b = (q - 1)/(q - 2) > 1$). Drop any decoupled vertex $b$ with $\lambda_b = 1$ (i.e., $w_{bu} = 1$ or $w_{bv} = 1$). Multiplying parallel $B$-vertices sharing the same unordered pair $e = \{u, v\}$ yields a finite **simple** graph $H = (A, E_H)$ with edge weights $\lambda_e := \prod_{b : N(b) = e} \lambda_b > 1$ (retaining any isolated vertices in $A$) such that
$$\mathbb{P}(f|_A = a) \propto \prod_{e = \{u,v\} \in E_H} \lambda_e^{\delta_{a_u, a_v}},$$
the ferromagnetic $q$-state Potts model on $H$. Setting $p_e := 1 - \lambda_e^{-1} \in (0, 1)$, the single-edge identity $\lambda_e^{\delta_{a_u, a_v}} = \lambda_e\big((1 - p_e) + p_e \delta_{a_u, a_v}\big)$ gives the Edwards–Sokal coupling: $f|_A$ is generated by sampling $\eta \subseteq E_H$ from the random-cluster measure $\phi_{p, q}(\eta) \propto \big(\prod_{e \in E_H} p_e^{\eta_e}(1 - p_e)^{1 - \eta_e}\big) q^{k(\eta)}$ and assigning an independent uniform color in $\{1, \dots, q\}$ to each connected component of $(A, \eta)$.

Consequently, identifying $\{0, 1\}$ with $\{-1, +1\}$ via $0 \leftrightarrow -1$, the indicator vector $X_A = (\mathbf{1}\{f(a) = 1\})_{a \in A}$ is **precisely** the fuzzy Potts measure $\nu_{\phi_{p,q}, \alpha}$ with parameter $\alpha = 1/q$ (spin $+1$ with probability $1/q$ and $-1$ with probability $(q - 1)/q$ independently on each cluster of $\eta$). As recalled in the introduction of Kahn–Weininger (`arXiv:0711.3136v1`, p. 2), Häggström (1999) proved that $\nu_{\phi_{p,q}, \alpha}$ satisfies the positive (FKG) lattice condition whenever $\alpha q \ge 1$ and $(1 - \alpha)q \ge 1$ (and Kahn–Weininger note that these conditions are also necessary). Here, for every integer $q \ge 2$,
$$\alpha q = \frac{1}{q}\cdot q = 1 \ge 1, \qquad (1 - \alpha)q = \frac{q - 1}{q}\cdot q = q - 1 \ge 1,$$
so the full FKG lattice condition on $2^A$ (and hence positive association under arbitrary multi-site pinnings on $A$) follows immediately from Häggström (1999). $\square$

*Self-contained proof of the $\alpha = 1/q$ case (included for completeness and independent verification only; not claimed as new).* On the reduced simple graph $H = (A, E_H)$ with $\lambda_e > 1$ (again assuming $\gamma_b > 0$, with $q = 2, w = 0$ by $\varepsilon \to 0^+$), fixing $a|_S \equiv 1$ and summing over $a|_{A \setminus S} \in \{2, \dots, q\}^{A \setminus S}$ gives
$$w(S) = \left(\prod_{e \subseteq S} \lambda_e\right) Z_r(H[A \setminus S]; \lambda), \qquad r := q - 1 \ge 1,$$
where $Z_r(H[W]; \lambda) := \sum_{\sigma \in \{1,\dots,r\}^W} \prod_{e=\{u,v\} \subseteq W} \lambda_e^{\delta_{\sigma_u, \sigma_v}}$ is the ferromagnetic $r$-state Potts partition function.

For the binary lattice $2^A$, the FKG lattice condition is equivalent to the adjacent-pair inequality
$$w(U \cup \{x, y\})\,w(U) \ge w(U \cup \{x\})\,w(U \cup \{y\})$$
for all disjoint $x, y \in A$ and $U \subseteq A \setminus \{x, y\}$. Let $R := A \setminus (U \cup \{x, y\})$. Factors for edges inside $U$ and between $U$ and $\{x, y\}$ cancel identically between both sides (edges from $U$ to $x$ multiply $w(U \cup \{x\})$ and $w(U \cup \{x, y\})$ equally, and similarly for $y$). Writing $\lambda_{xy} := \lambda_{\{x,y\}} > 1$ if $\{x, y\} \in E_H$ and $\lambda_{xy} := 1$ otherwise, the ratio reduces to
$$\frac{w(U \cup \{x, y\})\,w(U)}{w(U \cup \{x\})\,w(U \cup \{y\})} = \lambda_{xy} \cdot \frac{Z_r(H[R \cup \{x, y\}])\,Z_r(H[R])}{Z_r(H[R \cup \{x\}])\,Z_r(H[R \cup \{y\}])}.$$
Expand $Z_r$ in the Fortuin–Kasteleyn (FK) random-cluster representation:
$$Z_r(H[R]; \lambda) = \sum_{\eta \subseteq E(H[R])} w_R(\eta), \qquad w_R(\eta) := r^{k_R(\eta)} \prod_{e \in \eta} (\lambda_e - 1),$$
where $k_R(\eta)$ is the number of connected components of $(R, \eta)$, defining the probability measure $\phi_{p, r}(\eta) \propto w_R(\eta)$ with $p_e = 1 - \lambda_e^{-1} \in (0, 1)$. For each fixed $\eta$, write $S_x \subseteq E(x, R)$ and $S_y \subseteq E(y, R)$ for open edges from $x, y$ to $R$, and define
$$A_x(\eta) := \sum_{S_x} \left(\prod_{e \in S_x} (\lambda_e - 1)\right) r^{k(\eta \cup S_x) - k_R(\eta)},$$
and analogously $A_y(\eta)$, while $A_{xy}(\eta)$ sums over $(S_x, S_y, \eta_{xy})$ (with $\eta_{xy} \in \{0, 1\}$ contributing factor $\lambda_{xy} - 1$ when open and $1$ when closed, or only $\eta_{xy} = 0$ if $\{x, y\} \notin E_H$). Let $m_x, m_y$ be the numbers of $\eta$-components touched by $S_x, S_y$, and let $m_{xy}$ be the number touched by both. Then:
- $k(\eta \cup S_x) - k_R(\eta) = 1 - m_x$, and $k(\eta \cup S_y) - k_R(\eta) = 1 - m_y$;
- if $m_{xy} = 0$, then $k(\eta \cup S_x \cup S_y) - k_R(\eta) = 2 - m_x - m_y = (1 - m_x) + (1 - m_y)$;
- if $m_{xy} \ge 1$, then $x, y$ merge all $m_x + m_y - m_{xy}$ touched components into one, so $k(\eta \cup S_x \cup S_y) - k_R(\eta) = 1 - (m_x + m_y - m_{xy}) = (2 - m_x - m_y) + (m_{xy} - 1) \ge (1 - m_x) + (1 - m_y)$.

Since $r = q - 1 \ge 1$ and $\lambda_{xy} - 1 \ge 0$ (dropping the nonnegative $\eta_{xy} = 1$ contribution), every $\eta$ satisfies
$$A_{xy}(\eta) \ge A_x(\eta)\,A_y(\eta).$$
Moreover, adding an open edge to $\eta$ can only merge components of $(R, \eta)$, so $m_x$ can only decrease; because $r \ge 1$ and $\lambda_e - 1 > 0$, both $A_x(\eta)$ and $A_y(\eta)$ are nondecreasing functions of $\eta$. Since $\phi_{p, r}$ satisfies the FK lattice condition for all $r \ge 1$, the FKG inequality gives $\mathbb{E}_{\phi_{p,r}}[A_x A_y] \ge \mathbb{E}_{\phi_{p,r}}[A_x]\,\mathbb{E}_{\phi_{p,r}}[A_y]$. Combining yields
$$\frac{Z_r(H[R \cup \{x, y\}])\,Z_r(H[R])}{Z_r(H[R \cup \{x\}])\,Z_r(H[R \cup \{y\}])} = \frac{\mathbb{E}_{\phi_{p,r}}[A_{xy}(\eta)]}{\mathbb{E}_{\phi_{p,r}}[A_x(\eta)]\,\mathbb{E}_{\phi_{p,r}}[A_y(\eta)]} \ge 1,$$
and multiplying by $\lambda_{xy} \ge 1$ establishes the inequality. $\square$

*Numerical check.* For $K_4$ 1-subdivision with edge multiplicities $(2, 1, 3, 1, 2, 1)$ at $q = 4$, `Z = 1137732` and the exact minimum FKG defect is `365285376` (min ratio `1.7500000000000000`).

---

## Theorem 2 — Observed Triples ($|A| \le 3$): Strong FKG for All $q \ge 3$ and All $\beta \in [0, \infty]$

**Theorem 2.** *Let $G = (A, B; E)$ be any finite bipartite graph with $|A| \le 3$ and completely arbitrary $B$ (arbitrary degrees and parallel multiplicities $m_{12}, m_{13}, m_{23}, m_{123} \in \mathbb{Z}_{\ge 0}$). Let $q \ge 3$ and let $\beta \in [0, \infty]$ ($w := e^{-\beta} \in [0, 1]$, uniform across all edges). Then $X_A$ satisfies the full FKG lattice condition on $2^A$, hence positive association under arbitrary multi-site pinnings on $A$.*

**Proof.** For $|A| \le 2$, the condition reduces to $w(\varnothing)w(\{1,2\}) \ge w(\{1\})w(\{2\})$, which is a special case of $|A| = 3$ by adding an isolated vertex (or directly by Theorem 1). For $|A| = 3$, let
$$v_1 := q - 1 + w^3, \qquad v_2 := q - 2 + w + w^2, \qquad v_3 := q - 3 + 3w,$$
and set $t := (v_2/v_1)^{m_{123}}$, $s := (v_3/v_1)^{m_{123}}$, $\lambda_{ij} := R^{m_{ij}} =: 1 + a_{ij}$ ($a_{ij} \ge 0$), where $R := (q - 1 + w^2)/(q - 2 + 2w) \ge 1$. Note that $v_1 - v_2 = (1 - w)^2(1 + w) \ge 0$ and $v_2 - v_3 = (1 - w)^2 \ge 0$, so $0 \le s \le t \le 1$. Counting partitions of $\{1, 2, 3\}$ (normalizing by $v_1^{m_{123}} \prod (q - 2 + 2w)^{m_{ij}}$) gives
$$w(111) = \lambda_{12}\lambda_{13}\lambda_{23}, \qquad w(110) = (q - 1)t\lambda_{12},$$
$$w(100) = (q - 1)t\lambda_{23} + (q - 1)(q - 2)s,$$
$$w(000) = (q - 1)\lambda_{12}\lambda_{13}\lambda_{23} + (q - 1)(q - 2)t(\lambda_{12} + \lambda_{13} + \lambda_{23}) + (q - 1)(q - 2)(q - 3)s,$$
with symmetric expressions for $w(101), w(011), w(010), w(001)$.

If $m_{123} = 0$, then $t = s = 1$ and the result follows from Theorem 1. Assume $m_{123} \ge 1$. Up to permutation of $\{1, 2, 3\}$, there are three incomparable pairs:

1. **Top pair ($\{1, 2\}$ and $\{1, 3\}$).** Exact factorization gives
   $$\frac{w(111)w(100) - w(110)w(101)}{(q - 1)^2 \lambda_{12}\lambda_{13}} = \frac{\lambda_{23}^2 t + (q - 2)\lambda_{23} s - (q - 1)t^2}{q - 1} \ge \frac{t + (q - 2)s - (q - 1)t^2}{q - 1}.$$
   At $m_{123} = 1$,
   $$\frac{v_2}{v_1} + (q - 2)\frac{v_3}{v_1} - (q - 1)\left(\frac{v_2}{v_1}\right)^2 = \frac{w(1 - w)^2(q + w - 1)^2}{v_1^2} \ge 0.$$
   Hence the mean $\mu := \frac{1}{q-1}\cdot 1 + \frac{q-2}{q-1}\cdot \frac{v_3}{v_2}$ satisfies $\mu \ge v_2/v_1$. By Jensen's inequality on the convex function $x \mapsto x^{m_{123}}$ ($m_{123} \ge 1$ integer),
   $$\frac{1}{q - 1}\cdot 1^{m_{123}} + \frac{q - 2}{q - 1}\left(\frac{v_3}{v_2}\right)^{m_{123}} \ge \mu^{m_{123}} \ge \left(\frac{v_2}{v_1}\right)^{m_{123}},$$
   which after multiplying by $(q - 1)t$ yields $t + (q - 2)s - (q - 1)t^2 \ge 0$. (Equality holds at $w = 0, m_{123} = 1$.)

2. **Bottom pair ($\{1\}$ and $\{2\}$).** Set $I_2 := (w(110)w(000) - w(100)w(010))/(q - 1)^2$ and expand in $(a_{12}, a_{13}, a_{23})$ (verified in `scripts/prove_theorem_2.py`). Every nonconstant monomial coefficient divided by $t$ is nonnegative for $q \ge 3$ and $0 \le s \le t \le 1$: specifically, the coefficients of $a_{13}$ and $a_{23}$ equal $(1 - t) + (q - 2)(t - s) \ge 0$, the coefficient of $a_{13}a_{23}$ equals $1 - t \ge 0$, and all remaining coefficients have manifestly nonnegative terms in $(q - 3, t, s)$. For the constant term $I_2^{\mathrm{base}} := -(q - 2)^2 s^2 + (q - 2)(q - 5)st + (3q - 7)t^2 + t$, $I_2^{\mathrm{base}}/t$ is concave in $s$ (leading coefficient $-(q - 2)^2 < 0$). On $s \in [0, (v_3/v_2)t]$:
   - at $s = 0$: $I_2^{\mathrm{base}}/t = (3q - 7)t + 1 \ge 1 > 0$;
   - at $s = (v_3/v_2)t$: $I_2^{\mathrm{base}}/t$ is **linear** in $t \in [0, v_2/v_1]$, equals $1 > 0$ at $t = 0$, and equals
     $$\frac{(1 - w)^2(q + w - 2)(q + w - 1)^2}{v_1 v_2} \ge 0$$
     at $t = v_2/v_1$.
   Thus $I_2^{\mathrm{base}} \ge 0$ and hence $I_2 \ge 0$.

3. **Complementary pair ($\{1\}$ and $\{2, 3\}$).** Set $I_3 := (w(111)w(000) - w(100)w(011))/(q - 1)$ and expand in $(a_{12}, a_{13}, a_{23})$. The constant term is $I_3^{\mathrm{base}} := -(q - 1)(q - 2)st + (q - 2)(q - 3)s - (q - 1)t^2 + 3(q - 2)t + 1$, the coefficient of $a_{23}$ equals $I_3^{\mathrm{base}} + (1 - t)((q - 1)t + 1) \ge I_3^{\mathrm{base}}$, the coefficient of $a_{23}^2$ equals $(1 - t)((q - 1)t + 1) \ge 0$, and every remaining coefficient is nonnegative in $(q - 3, 1 - t, s)$. Moreover, $I_3^{\mathrm{base}}$ is linear in $s$, so its minimum on $s \in [0, (v_3/v_2)t]$ lies at an endpoint:
   - at $s = 0$: $f_0(t) = -(q - 1)t^2 + 3(q - 2)t + 1$ is concave ($f_0'' = -2(q - 1) < 0$), with $f_0(0) = 1 > 0$ and $f_0(1) = 2(q - 2) > 0$;
   - at $s = (v_3/v_2)t$: $f_1(t)$ has second derivative
     $$f_1''(t) = -\frac{2(q - 1)\big((q - 2)^2 + w(3q - 5) + w^2\big)}{v_2} < 0,$$
     with $f_1(0) = 1 > 0$ and
     $$f_1(v_2/v_1) = \frac{(1 - w)^2(q + w - 1)^2\big((q - 3)(w + 1) + w^2 + w + 2\big)}{v_1^2} \ge 0.$$
   Hence $I_3^{\mathrm{base}} \ge 0$ and therefore $I_3 \ge 0$. $\square$

*Remark.* Theorem 2 is sharp in multiplicity: for fractional $m_{123} \in (0, 1)$ at $w = 0, q \ge 4$, $I_1$ becomes strictly negative (e.g., $q = 4, m_{123} = 1/2$: $1 + \sqrt{2} - \sqrt{6} < 0$).

---

## Theorem 3 — Laminar $B$-Neighborhoods: Strong FKG for All $q \ge 2$

**Theorem 3.** *Let $G = (A, B; E)$ be any finite bipartite graph whose $B$-neighborhoods $\{N(b) : b \in B\}$ are laminar (any two are nested or disjoint, equality allowed), and let $q \ge 2$ with uniform proper $q$-colorings ($\beta = \infty$). Then $X_A$ satisfies the full FKG lattice condition on $2^A$, hence positive association under arbitrary multi-site pinnings on $A$.*

This strictly strengthens `#12371` Section 2 (which proved positive association without the FKG lattice condition or pinning stability) by proving all five inductive invariants below simultaneously.

**Proof.** Discard isolated $B$-vertices; isolated $A$-vertices contribute independent $\mathrm{Bernoulli}(1/q)$ factors preserving the FKG lattice condition. Build the inclusion forest as in `#12371`, chaining equal copies so each node $v$ corresponds to one $b_v \in B$ with directly hanging set $M_v \subseteq A$ ($m_v := |M_v|$), children $\mathrm{ch}(v)$, and nonempty subtree vertex set $A_v = M_v \sqcup \bigsqcup_{w \in \mathrm{ch}(v)} A_w$.

For each node $v$, $S \subseteq A_v$, and $d \in \{0, \dots, q - 1\}$, let $U_v(d, S)$ count proper colorings of the subtree rooted at $v$ such that $\{a \in A_v : f(a) = 1\} = S$, given that strict $B$-ancestors of $v$ use $d$ distinct colors all in $\{2, \dots, q\}$ (set $U_v(q, S) := 0$ and $0^0 := 1$). Note that since $B$ is an independent set, when $S = \varnothing$ the vertex $b_v$ may take color $1$ without constraining any descendant $b_w$ from taking color $1$. Thus, letting $c(S) := \mathbf{1}\{S = \varnothing\}$, $b_d := q - 1 - d$, and
$$H_v(k, S) := b_k^{m_v - |S \cap M_v|} \prod_{w \in \mathrm{ch}(v)} U_w(k, S \cap A_w) \qquad (0 \le k \le q - 1), \qquad H_v(q, S) := 0,$$
we have the exact recurrence
$$U_v(d, S) = (d + c(S))\,H_v(d, S) + b_d\,H_v(d + 1, S).$$
At each root $r$, $d = 0$, and $w(S) = \prod_r U_r(0, S \cap A_r)$. Since products over disjoint subsets preserve the lattice condition, it suffices to prove the following five properties inductively from the leaves for every function $F(d, S)$ (noting $F(d, S) > 0$ for all $d \le q - 2$, $F(q - 1, A_v) > 0$, and $F(q - 1, S) = 0$ for $S \subsetneq A_v$; write $r_S(d) := F(d + 1, S)/F(d, S)$ and $\Delta_S(d) := b_d(1 - r_S(d))$ for $0 \le d \le q - 2$, with $r_S(q - 1) := 0$, $\Delta_S(q - 1) := 0$):

- **(P1)** $F(d, S \cup T)\,F(d, S \cap T) \ge F(d, S)\,F(d, T)$ for all $d \in \{0, \dots, q - 1\}$ and $S, T \subseteq A_v$.
- **(P2)** $r_S(d) \le r_T(d)$ for all $d \in \{0, \dots, q - 2\}$ and $S \subseteq T \subseteq A_v$.
- **(P3)** $r_S(d) \ge r_S(d + 1)$ for all $d \in \{0, \dots, q - 3\}$ and $S \subseteq A_v$.
- **(P4)** $r_S(d) \le 1$ (i.e., $\Delta_S(d) \ge 0$) for all $d \in \{0, \dots, q - 2\}$ and $S \subseteq A_v$.
- **(P5)** $\Delta_S(d) \ge \Delta_S(d + 1)$ for all $d \in \{0, \dots, q - 3\}$ and $S \subseteq A_v$.

(For $q = 2$, $U_v(0, \varnothing) = U_v(0, A_v) = 1$ and $U_v(0, S) = 0$ otherwise, so (P1) holds directly and (P2)–(P5) hold vacuously/trivially. Assume $q \ge 3$ below.)

**Base factor (single hanging vertex).** $f(k, x) = b_k^{1 - x}$ ($x \in \{0, 1\}$). (P1) is equality; $r_0(k) = (b_k - 1)/b_k < 1 = r_1(k)$ gives (P2)–(P4); $\Delta_0(k) = 1$ and $\Delta_1(k) = 0$ are constant in $k$, giving (P5).

**Product step ($H_v = \prod_i F_i$ on disjoint sets).** (P1)–(P4) follow immediately because ratios multiply and preserve nonnegativity, $[0, 1]$-boundedness, and monotonicity. For (P5), fix $0 \le d \le q - 3$ and write $u_i := r^{(i)}_{S_i}(d) \in [0, 1]$ and $v_i := r^{(i)}_{S_i}(d + 1) \in [0, 1]$. Each factor satisfies $u_i \le \frac{1}{b_d} + \frac{b_d - 1}{b_d} v_i$. Let $Z \sim \mathrm{Bernoulli}(1/b_d)$ and set $Y_i(Z) := 1$ if $Z = 1$ and $Y_i(Z) := v_i$ if $Z = 0$. Since $v_i \le 1$, every $Y_i$ is nondecreasing in $Z$. By positive association of a single variable (Harris/Chebyshev),
$$\prod_i u_i \le \prod_i \mathbb{E}[Y_i(Z)] \le \mathbb{E}\left[\prod_i Y_i(Z)\right] = \frac{1}{b_d} + \frac{b_d - 1}{b_d} \prod_i v_i,$$
which rearranges to $\Delta_S(d) \ge \Delta_S(d + 1)$.

**Node step ($U_v(d, S) = a_S H_v(d, S) + b_d H_v(d + 1, S)$, $a_S := d + c(S)$).** Suppress subscript $v$ and let $r_S(d), \Delta_S(d)$ refer to $H$.

- **(P1):** Take incomparable $S, T$ (so $S, T, S \cup T \ne \varnothing$, hence $a_S = a_T = a_{S \cup T} = d$ and $a_{S \cap T} \ge d$). Drop the nonnegative $c(S \cap T) H(d, S \cap T)$ term. For $d = q - 1$, $b_d = 0$ and (P1) reduces to (P1) of $H$. For $d = q - 2$, $S, T \subsetneq A_v$ imply $H(q - 1, S) = H(q - 1, T) = 0$, so the RHS reduces to $d^2 H(d, S) H(d, T) \le d^2 H(d, S \cup T) H(d, S \cap T)$. For $d \le q - 3$, all $H(d, \cdot), H(d + 1, \cdot) > 0$. Expanding in $d^2, d b_d, b_d^2$, the $d^2$ and $b_d^2$ terms are nonnegative by (P1) of $H$. For the $d b_d$ cross term, divide by $H(d, S)H(d, T)$ and set $\alpha := \frac{H(d, S \cup T)H(d, S \cap T)}{H(d, S)H(d, T)} \ge 1$, $u := r_{S \cap T}(d)$, $v := r_{S \cup T}(d)$, $r_S := r_S(d)$, $r_T := r_T(d)$ (assume WLOG $r_S \le r_T$). By (P2), $u \le r_S \le r_T \le v$; by (P1) at $d + 1$, $\alpha u v \ge r_S r_T$. Writing $v = (1 + g) r_T$, $\alpha = 1 + A$, $r_T = r_S + R$ with $g, A, R \ge 0$, we obtain
  $$\alpha(u + v) - (r_S + r_T) \ge \frac{r_S}{1 + g} + (1 + A)(1 + g)(r_S + R) - (2r_S + R) = \frac{A(1 + g)^2(r_S + R) + R g(1 + g) + r_S g^2}{1 + g} \ge 0.$$

- **(P2):** Take $S \subsetneq T$ (so $T \ne \varnothing$, $a_T = d$). If $d = q - 2$, $U(q - 1, S) = 0$ so $r^U_S(q - 2) = 0 \le r^U_T(q - 2)$. For $d \le q - 3$, write $r^U_X(d) = g_{a_X}(r_X(d), r_X(d + 1))$ where $g_a(u, v) := u\big((a + 1) + (b_d - 1)v\big)/(a + b_d u)$. Its partial derivatives are
  $$\frac{\partial g_a}{\partial u} = \frac{a\big(a + 1 + (b_d - 1)v\big)}{(a + b_d u)^2} \ge 0, \qquad \frac{\partial g_a}{\partial v} = \frac{(b_d - 1)u}{a + b_d u} \ge 0.$$
  If $S \ne \varnothing$, then $a_S = a_T = d$ and (P2) of $H$ gives $g_d(r_S(d), r_S(d + 1)) \le g_d(r_T(d), r_T(d + 1))$. If $S = \varnothing$, then $a_S = d + 1$, $a_T = d$, and
  $$g_d(u, v) - g_{d+1}(u, v) = \frac{u\big(b_d(1 - u) - (b_d - 1)(1 - v)\big)}{(d + b_d u)(d + 1 + b_d u)}.$$
  Applying (P2) of $H$ to $g_{d+1}$ and then (P5) of $H$ at $T$ gives $g_{d+1}(r_S(d), r_S(d + 1)) \le g_{d+1}(r_T(d), r_T(d + 1)) \le g_d(r_T(d), r_T(d + 1))$.

- **(P3):** Fix $S$ and write $a = d + c(S)$, $b = b_d$. For $1 \le d \le q - 2$, let $r := H(d + 1)/H(d)$ and $L := a + b r$. If $r = 0$, $U(d + 1) = 0$ and (P3) is trivial. Otherwise (P3) of $H$ gives $H(d - 1) \le H(d)/r$ and $H(d + 2) \le H(d) r^2$, so
  $$U(d - 1)\,U(d + 1) \le \frac{H(d)}{r}(L - 1 + r)\cdot H(d)r(L + 1 - r) = H(d)^2\big(L^2 - (1 - r)^2\big) \le U(d)^2.$$

- **(P4):** $U(d) - U(d + 1) = a(H(d) - H(d + 1)) + (b_d - 1)(H(d + 1) - H(d + 2)) \ge 0$ by (P4) of $H$.

- **(P5):** Fix $S$ and $0 \le d \le q - 3$ (so $b_d \ge 2$). Using $U(d) - U(d + 1) = a_S(H(d) - H(d + 1)) + (b_d - 1)(H(d + 1) - H(d + 2))$, we obtain the exact convex-combination identity
  $$\Delta^U_S(d) = \frac{a_S\,\Delta^H_S(d) + b_d r_S(d)\,\Delta^H_S(d + 1)}{a_S + b_d r_S(d)}.$$
  (Note $a_S + b_d r_S(d) > 0$ since $d \le q - 3 \implies r_S(d) > 0$.) Thus $\Delta^U_S(d) \ge \Delta^H_S(d + 1)$. Applying the same identity at $d + 1$ (with the convention $\Delta^H_S(q - 1) = 0$ when $d = q - 3$, where $U(q - 2) = (a_S + 1)H(q - 2) + H(q - 1)$ and $U(q - 1) = (a_S + 2)H(q - 1)$ give $\Delta^U_S(q - 2) = \frac{(a_S + 1)\Delta^H_S(q - 2)}{(a_S + 1) + r_S(q - 2)} \le \Delta^H_S(q - 2)$) yields $\Delta^U_S(d + 1) \le \Delta^H_S(d + 1) \le \Delta^U_S(d)$. $\square$

---

## Theorem 4 — Unified Multi-Class Gluing and Strict Separation

**Lemma 4.1 (Bicliques at arbitrary temperature).** *Let $G = K_{n, m} = (A, B; E)$ be any complete bipartite graph ($|A| = n \ge 0$, $|B| = m \ge 0$), let $q \ge 2$, and for each $b \in B$ let every edge incident to $b$ carry the same weight $w_b \in [0, \infty)$ (in particular, any uniform inverse temperature $\beta \in (-\infty, \infty]$ with $w_b = w = e^{-\beta} \in [0, \infty)$). Then $X_A$ satisfies the full FKG lattice condition on $2^A$, hence positive association under arbitrary multi-site pinnings on $A$.*

**Proof.** If $n \le 1$, there are no incomparable pairs in $2^A$. If $m = 0$, $w(S) = (q - 1)^{n - |S|}$, which satisfies the lattice condition with equality. Assume $n \ge 2$, $m \ge 1$, and first take $w_b > 0$ for all $b \in B$. For any $S \subseteq A$ with $|S| = k$, expanding $\prod_{b=1}^m \sum_{c_b=1}^q$ and interchanging the sums over $a \in \{1, \dots, q\}^n$ and $c \in \{1, \dots, q\}^m$ decouples the $A$-coordinates:
$$w(S) = \sum_{c \in \{1, \dots, q\}^m} \sum_{\substack{a \in \{1, \dots, q\}^n \\ \{i : a_i = 1\} = S}} \prod_{i=1}^n \prod_{b=1}^m w_b^{\delta_{a_i, c_b}} = \sum_{c \in \{1, \dots, q\}^m} p_1(c)^k\,g(c)^{n - k} =: f(k),$$
where $p_1(c) := \prod_{b=1}^m w_b^{\delta_{1, c_b}} > 0$ and $g(c) := \sum_{\alpha=2}^q \prod_{b=1}^m w_b^{\delta_{\alpha, c_b}} > 0$ (nonempty since $q \ge 2$). For every $k \in \{1, \dots, n - 1\}$, applying Cauchy–Schwarz to $u_c := p_1(c)^{(k-1)/2} g(c)^{(n-k+1)/2}$ and $v_c := p_1(c)^{(k+1)/2} g(c)^{(n-k-1)/2}$ gives
$$f(k)^2 = \left(\sum_c u_c v_c\right)^2 \le \left(\sum_c u_c^2\right)\left(\sum_c v_c^2\right) = f(k - 1)\,f(k + 1).$$
Since $f(k) > 0$ for all $k \in \{0, \dots, n\}$, the ratio $f(k + 1)/f(k)$ is nondecreasing in $k$. For any $S, T \subseteq A$, let $r := |S \cap T|$, $s := |S|$, $t := |T|$, $u := |S \cup T|$, so $r \le s \le u$ and $u - s = t - r =: d \ge 0$; multiplying consecutive nondecreasing ratios yields
$$\frac{f(u)}{f(s)} = \prod_{j=0}^{d-1} \frac{f(s + j + 1)}{f(s + j)} \ge \prod_{j=0}^{d-1} \frac{f(r + j + 1)}{f(r + j)} = \frac{f(t)}{f(r)},$$
i.e., $w(S \cup T)\,w(S \cap T) \ge w(S)\,w(T)$ (equality when $d = 0$). Finally, the boundary case where some or all $w_b = 0$ (including uniform $\beta = \infty$) follows immediately by continuity as $w_b \to 0^+$, since every $w(S)$ is a polynomial in $(w_1, \dots, w_m)$. $\square$

**Theorem 4.** *Let $G = (A, B; E)$ be formed by taking disjoint blocks and repeatedly identifying a single $A$-vertex of a fresh block with an existing $A$-vertex (disjoint unions allowed):*
1. *For **all** $q \ge 3$ and $\beta = \infty$, allowing blocks from **Theorem 1** ($\deg_B \le 2$; Häggström 1999), **Theorem 2** ($|A| \le 3$), **Theorem 3** (laminar $B$-neighborhoods), and bicliques (covered by both Theorem 3 and Lemma 4.1; cf. `#12371`), $X_A$ satisfies the **full FKG lattice condition** (hence positive association under arbitrary multi-site pinnings on $A$).*
2. *For **all** $q \ge 3$ and **all** $\beta \in [0, \infty]$, allowing blocks from **Theorem 1** (Häggström 1999), **Theorem 2**, and general bicliques (**Lemma 4.1**), $X_A$ satisfies the **full FKG lattice condition** (hence positive association under arbitrary multi-site pinnings on $A$). (Without Theorem 2 blocks, items from Theorem 1 and Lemma 4.1 even extend to all $q \ge 2$ and all $\beta \in (-\infty, \infty]$.)*
3. *For $q = 3$ and $\beta = \infty$, one may additionally include all Kuang blocks (`#7410`: $|A| \le 4$ arbitrary $B$, and no-3-color-image blocks); $X_A$ satisfies positive association.*

**Proof.** When block 2 is glued to block 1 at $v \in A$ (with $A_1 \cap A_2 = \{v\}$ and $B_1 \cap B_2 = \varnothing$), by $S_{q-1}$ permutation symmetry of colors $\{2, \dots, q\}$ (which preserves uniform proper $q$-colorings as well as any Potts edge weights $w_{uv}^{\delta_{f(u), f(v)}}$ at any $\beta \in (-\infty, \infty]$), every coloring of block 2 with $f(v) = c \ne 1$ has the same completion weight $w_2(S_2)/(q - 1)$, while $f(v) = 1$ has completion weight $w_2(S_2)$. Writing $S_i := S \cap A_i$, this yields the exact factorization
$$w(S) = w_1(S_1)\,w_2(S_2)\,(q - 1)^{-(1 - X_v(S))}.$$
For any $S, T \subseteq A_1 \cup A_2$, we have $(S \cup T)_i = S_i \cup T_i$, $(S \cap T)_i = S_i \cap T_i$, and
$$\big(1 - X_v(S \cup T)\big) + \big(1 - X_v(S \cap T)\big) = \big(1 - X_v(S)\big) + \big(1 - X_v(T)\big).$$
Hence multiplying the nonnegative lattice inequalities $w_1(S_1 \cup T_1)\,w_1(S_1 \cap T_1) \ge w_1(S_1)\,w_1(T_1)$ and $w_2(S_2 \cup T_2)\,w_2(S_2 \cap T_2) \ge w_2(S_2)\,w_2(T_2)$ by the positive scalar $(q - 1)^{-((1 - X_v(S)) + (1 - X_v(T)))}$ yields $w(S \cup T)\,w(S \cap T) \ge w(S)\,w(T)$ directly (even when some $w_i$ vanish at $\beta = \infty$). When non-FKG blocks (such as Kuang's $|A| \le 4$ blocks at $q = 3$) are included, the same symmetry gives conditional independence given $X_v$, stochastic monotonicity in $X_v$ from unpinned association, and total covariance yields positive association by induction as in `#7410` Section 1. $\square$

**Explicit separation and finite-$\beta$ witnesses (verified exactly in Python and ISO C++17):**
- `k4_subdiv_q4`: 1-subdivision of $K_4$ ($|A| = 4, |B| = 6, q = 4$; 2-connected, no cut vertex, non-laminar, non-biclique): `Z = 33828`, `min_fkg_diff = 314928`.
- `lam_plus_k3_q4`: 1-subdivision of $K_3$ glued at one $A$-vertex to the non-biclique laminar block $[1234, 12, 34]$ ($|A| = 6, |B| = 6, q = 4$): `Z = 322812`, `min_fkg_diff = 0`, exact gluing identity verified for all $S$.
- `a3_plus_k3_q4`: 1-subdivision of $K_3$ glued at one $A$-vertex to the $|A| = 3$ arbitrary-$B$ block with triple + parallel edges ($|A| = 5, |B| = 7, q = 4$): `Z = 261324`, `min_fkg_diff = 0`.
- `biclique_k42_q3_whalf` (Lemma 4.1, exact scaled integer check at $w = 1/2, \beta = \ln 2$, scale $2^8 = 256$): $K_{4,2}$ at $q = 3$: `Z = 44259`, `min_fkg_diff = 297824`.
- `biclique_k42_plus_a3_q3_whalf` (Theorem 4 item 2, exact scaled integer check at $w = 1/2, \beta = \ln 2$, scale $2^8 \cdot 2^9 = 131072$): $K_{4,2}$ glued at one $A$-vertex to an $|A| = 3$ block with all pairs and triple at $q = 3$: `Z = 3233783835`, `min_fkg_diff = 0`, exact finite-temperature gluing identity verified for all $64$ subsets.
- `biclique_k53_q4_w035` (Lemma 4.1, 80-dps Arb dual-sum check): $K_{5,3}$ at $q = 4, w = 0.35$ has minimum consecutive ratio $f(k - 1)f(k + 1)/f(k)^2 = 1.0724262244987155 > 1$.

---

## Theorem 5 — Minimal FKG Lattice Violations Across All $q \ge 3$

**Theorem 5.** *(a) **Full FKG lattice condition:** No simple bipartite graph with $|V| \le 6$ violates the FKG lattice condition of $X_A$ at $q = 3$ (nor at $q = 4, 5$). At $|V| = 7$, the **unique** (up to isomorphism) simple bipartite graph violating FKG at $q = 3$ (and uniquely among $(|A|, |B|) \in \{(3,4),(4,3),(5,2)\}$ for $q = 3, 4, 5$) is $G_7 = (\{0,1,2,3\}, \{b_0, b_1, b_2\})$ with masks $[3, 5, 14]$, i.e., $N(b_0)=\{0,1\}, N(b_1)=\{0,2\}, N(b_2)=\{1,2,3\}$ (two vertices smaller than Peled–Spinka's 9-vertex dreidel graph). It violates FKG for **every** $q \ge 3$ via the exact universal polynomial*
$$w(\{0, 3\})\,w(\varnothing) - w(\{0\})\,w(\{3\}) = -(q - 1)^3(q - 2)^3 < 0.$$
*(At $q = 3$: $w(\varnothing)=46, w(\{0\})=w(\{3\})=10, w(\{0,3\})=2$, defect $-8$; at $q = 4$: $-216$; at $q = 5$: $-1728$.)*

*(b) **3-vertex marginal FKG & equality-pair correlation:** No simple bipartite graph with $|A| = 4$ and $|B| \in \{3, 4, 5\}$ violates the 3-vertex marginal FKG inequality $\mathbb{P}(f(u)=1 \mid f(v)=f(w)=1) \ge \mathbb{P}(f(u)=1 \mid f(v)=1)$ at $q = 3$. At $|A| = 5, |B| = 3$ (**8 vertices**, one vertex smaller than Peled–Spinka's 9-vertex dreidel graph!), the graph $G_8$ with masks $[21, 26, 7]$ ($N(b_0)=\{0,2,4\}, N(b_1)=\{1,3,4\}, N(b_2)=\{0,1,2\}$) and $(u, v, w) = (0, 2, 3)$ violates **both** 3-vertex marginal FKG and positive correlation of equality events for **every** $q \ge 3$ via the exact universal numerators*
$$\mathbb{P}(f(u)=1 \mid f(v)=f(w)=1) - \mathbb{P}(f(u)=1 \mid f(v)=1) = \frac{-(q - 1)^3(q - 2)^3}{D_8(q)} < 0,$$
$$\operatorname{Cov}\big(\mathbf{1}\{f(u)=f(v)\},\,\mathbf{1}\{f(v)=f(w)\}\big) = \frac{-q^2(q - 1)^3(q - 2)^3}{Z_8(q)^2} < 0.$$
*At $q = 3$: $Z_8 = 204$, $\mathbb{P}(u=1 \mid v=1) = 11/17 > 9/14 = \mathbb{P}(u=1 \mid v=w=1)$ (gap $-4.2016806722689074 \times 10^{-3}$, $2.59\times$ stronger than dreidel), and $\operatorname{Cov}(\{u=v\}, \{v=w\}) = -1/578$.*

*(c) **Exact universal polynomials for Peled–Spinka's 9-vertex dreidel graph** (Fig. 13 of `arXiv:2001.11566v2`, $A = \{u, v, w, a_1, a_2\}$, $B = \{\{u, a_1, a_2\}, \{a_1, v, w\}, \{a_2, v, w\}, \{v, w\}\}$): for **every** $q \ge 3$,*
$$\text{num}\big[\mathbb{P}(u=1 \mid v=w=1) - \mathbb{P}(u=1 \mid v=1)\big] = -(q - 1)^4(q - 2)^4 < 0,$$
$$\text{num}\big[\operatorname{Cov}(\{u=v\}, \{v=w\})\big] = -q^2(q - 1)^4(q - 2)^4 < 0,$$
*reproducing $Z = 336$, $23/56 > 9/22$ (gap $-1.6233766233766235 \times 10^{-3}$), and $\operatorname{Cov} = -1/784$ at $q = 3$.*

**Proof.** Partition-enumeration identities over Bell partitions of $A$ are computed exactly in `scripts/prove_theorem_5.py` using `SymPy`, independently verified at $q = 3, 4, 5$ by exact `__int128` enumeration in `cpp/crosscheck.cpp`, and evaluated in 80-dps Arb. Exhaustive enumeration over simple bipartite graphs verifies zero violations for $|V| \le 6$ at $q = 3$ ($|A| \le 2$ and $|B| \le 1$ are trivial, $|A| = 3$ is covered by Theorem 2, and $(4,2)$ has $55$ graphs, $(3,3)$ has $4$), zero violations for $(5,2)$ ($325$ graphs), exactly $12$ labeled violations for $(4,3)$ forming $1$ unique isomorphism class ($[3, 5, 14]$), and zero 3-marginal violations for $|A| = 4, |B| \in \{3, 4, 5\}$ at $q = 3$. $\square$

---

## Theorem 6 — Exact Path/Cycle 4-Point Formulas, Large-$q$ Scaling, Hypergraph NAE No-Go Theorems, and Large-Scale Search

1. **Exact 4-point formulas on paths and even cycles.** Using the $2 \times 2$ transfer matrix $M = \begin{pmatrix} q-1 & (q-1)(q-2) \\ q-2 & (q-1)+(q-2)^2 \end{pmatrix}$ on $\{\text{color } 1, \text{other}\}$ along $A$, on any path $P_{2n+1}$ with $u, v$ and $x, y$ separated by $k$ edges of $A$-distance $2k$,
   $$\mathbb{P}(f(u)=f(v)=f(x)=f(y)=1) - \mathbb{P}(f(u)=f(v)=1)\mathbb{P}(f(x)=f(y)=1) = \frac{1}{q^2(q - 1)^{2k + 1}} > 0.$$
   For $C_8$ and $C_{10}$ (adjacent pairs), exact rational functions (`data/results_t6.json`) are certified strictly positive in 80-dps Arb.

2. **Universal $1/q$ FKG lattice expansion.** For any finite bipartite graph $G = (A, B; E)$ and incomparable $S, T \subseteq A$,
   $$\frac{w(S \cup T)\,w(S \cap T)}{w(S)\,w(T)} = 1 + \frac{1}{q}\,\#\big\{b \in B : N(b) \cap (S \setminus T) \ne \varnothing,\; N(b) \cap (T \setminus S) \ne \varnothing,\; N(b) \cap (S \cap T) = \varnothing\big\} + O(q^{-2}).$$
   When the crossing count vanishes (such as $S = \{0\}, T = \{3\}$ on $G_7$), violations can appear at higher order: on $G_7$, the ratio expands as $1 - q^{-6} - 11 q^{-7} + O(q^{-8})$ (whereas $K_{2,1}$ gives $1 + q^{-1} + 3 q^{-2} + 8 q^{-3} + O(q^{-4})$ and $K_{3,1}$ gives $1 + q^{-1} + 4 q^{-2} + O(q^{-3})$).

3. **Hypergraph NAE-coloring and fractional-multiplicity 4-point no-go theorems.** Any proof of Eq. (66) — even just the 4-point inequality — *cannot* relax each $B$-vertex merely to a no-all-$q$-colors hyperedge constraint, nor to an arbitrary fractional multiplicity $m \in (0, 1)$ in $w_k = ((q - k)/(q - 1))^m$:
   - **$q = 3$ (4 vertices, 2 triples $\{0,1,2\}, \{1,2,3\}$, weights $(r, 1, 0)$):**
     $$Z\,\mathbb{P}(f(0)=f(1)=f(2)=f(3)=1) - \mathbb{P}(f(1)=f(2)=1)\mathbb{P}(f(0)=f(3)=1) = 2(r^4 + 4r^3 + 13r^2 - 12r - 12).$$
     At $r = 1$ (uniform no-rainbow 3-coloring): **$-12 < 0$** (violates 4-point). Negative for all $0 < r < r^* = 1.1691257380249043\dots$ (80-dps Arb certified root). Positive ($+128$) at $r = 2$ (actual bipartite $B$-vertex).
   - **$q = 4$ (4 vertices, 1 universal hyperedge $\{0,1,2,3\}$, weights $(w_1, w_2, 1, 0)$):**
     $$Z\,\mathbb{P}(f(0)=f(1)=f(2)=f(3)=1) - \mathbb{P}(f(0)=f(1)=1)\mathbb{P}(f(2)=f(3)=1) = 3(w_1^2 + 22w_1w_2 + 44w_1 - 27w_2^2 - 36w_2 - 12).$$
     At $(1, 1, 1, 0)$ (uniform no-4-color 4-coloring): **$-24 < 0$** (violates 4-point). For fractional multiplicities $w_k = ((4 - k)/3)^m$, negative for all $0 \le m < m^* = 0.2263012478775270\dots$ (80-dps Arb certified root). Positive ($+243$) at $m = 1$, i.e. $(3, 2, 1, 0)$.

4. **Large-scale C++17 integer-multiplicity search (Slurm compute node).** Exhaustive and randomized search over finite bipartite graphs with integer multiplicities found **zero** violations of positive association or the 4-point inequality:
   - $q = 4, 5, 6$, $|A| = 4$ (all $6{,}615$ incomparable up-set pairs): `4,000 + 2,500 + 1,500 = 8,000` trials, `0` violations;
   - $q = 3$, $|A| = 5$ (`12,000` trials), $q = 3$, $|A| = 6$ (`4,000` trials), $q = 4$, $|A| = 5$ (`3,000` trials): `0` violations;
   - `deg_B <= 2` + universal $B$-vertex at $q = 4, |A| = 5$ (`4,000` trials) and $q = 5, |A| = 5$ (`2,000` trials): `0` violations (note: FKG fails here at $q = 4, |A| = 5$, while PA showed zero hits);
   - Joint $(X_A, Y_B)$ positive association at $q = 3$ (`2,500` trials): `0` violations (even though joint FKG fails on $C_6$).
   - Continuous-weight simulated annealing *did* trigger genuine violations at fractional multiplicities (e.g., $q = 4, |A| = 4, m_{15} = 0.05902$: `-0.0003381`, matching the no-go theorem above below $m^*$; and $q = 3, |A| = 5$, fractional triples $m \approx 0.014, 0.164$: `-0.002885`), confirming sharpness of the integrality requirement.

---

## Scope and Open Status

The general conjecture **PC-1541** (Eq. (66) for arbitrary finite bipartite graphs $G = (A, B; E)$ and $q \ge 3$, including the general 4-point inequality with unrestricted hidden vertices in $A$) remains **strictly open**. No counterexample exists among integer-multiplicity bipartite graphs searched here; our results recall the $\deg_B \le 2$ strong FKG class as a direct corollary of Häggström (1999) (Theorem 1, not claimed as new), prove the **strong FKG lattice condition** on Theorems 2–3 and on finite-temperature bicliques (Lemma 4.1, enabling unified multi-class gluing in Theorem 4), establish exact minimal FKG counterexamples $G_7$ (7v) and $G_8$ (8v) across **all** $q \ge 3$ (Theorem 5), and identify exact NAE/fractional-multiplicity 4-point no-go thresholds (Theorem 6).
