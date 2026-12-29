# PC-2233 Proof & Quantitative Analysis

**Problem:** [PC-2233 (`PC-002233`) — Relative gap signs ($s_+$ versus frustrated $s_-$) and time-reversal-symmetry breaking in multi-band superconducting $\mathrm{SrTiO}_3$](https://openrsi.foundation/openrsi-physics/commons/p/PC-002233/)  
**Status:** Honest **partial result** (`still_open`). Every equation, figure, and table reference below cites the verified PDF-printed numbering of the primary sources.

---

## 1. Exact Scope & Honesty Statement

Following upheld challenge [`#4754`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4754) (upheld 2026-12-22, live 2026-12-24), the scalar sheet gaps $d_j(\mathbf{k})$ must be defined in the **time-reversal-paired operator basis**

$$P_j^\dagger(\mathbf{k}) = \sum_a c_{j,\mathbf{k},a}^\dagger \bigl(\Theta c_{j,\mathbf{k},a}^\dagger \Theta^{-1}\bigr),$$

where $\Theta$ is physical electronic time reversal ($\Theta^2 = -1$) and $a$ runs over the states on sheet $j$ at $\mathbf{k}$ (including both members of a Kramers doublet in centrosymmetric bulk $\mathrm{SrTiO}_3$).

- **What this submission rigorously establishes:**
  1. Complete gauge-invariance proof ($U(1)$ nondegenerate and $U(2)$ Kramers-degenerate), exact $\mathbf{L}\cdot\mathbf{S}$ verification of `arXiv:1912.01509v2` Eq. (6), and exact $O_h \to D_{4h}$ double-valued corep assignment for all three Ti $t_{2g}$ sheets (**Theorem 1**).
  2. Exact closed-form three-band phase diagram, vanishing-gap frustration rays, first-order gap-suppression scaling, and a temperature-dependent diagnostic distinguishing frustrated $s_-$ from unequal-$v_j$ $s_+$ (**Theorem 2**). **Important limitation:** the rebound-versus-persistent-suppression test requires **nearly equal densities of states ($\nu_1 \approx \nu_2 \approx \nu_3$) as well as nearly equal intraband couplings ($v_1 \approx v_2 \approx v_3$)** (see Sec. 3), and it does **not** separate frustrated $s_-$ from $s_+$ at the $\mathrm{SrTiO}_3$ densities of states used here ($\nu_1:\nu_2:\nu_3 = 1:0.1503:0.0846$ at $\mu = 40\,\mathrm{meV}$): our `sto40_kanamori_asym` ($s_-$) run keeps $|d_2|/|d_1| = 0.116 \to 0.126$ and $|d_3|/|d_1| = 0.115 \to 0.119$ from $T/T_c = 0.98$ down to $0.02$ (`sto40_eq_v_rep_u`: $0.116 \to 0.127$, $0.115 \to 0.120$) with no rebound and no TRSB.
  3. Exact $\mathbb{Z}_2$ frustration index $\mathcal{F} = \mathrm{sgn}(V_{12}V_{13}V_{23})$, exact $\mathcal{V}^{-1}$ Josephson triangle-inequality TRSB criterion, GL quartic chiral selection, full nonlinear BCS $(n,T)$ phase diagrams comparing equal-DOS models vs actual $\mathrm{SrTiO}_3$ $t_{2g}$ DOS, and three-band dirty SCBA calculations across $n_{c1}$ and $n_{c2}$ (**Theorem 3**).
  4. Exact microscopic band projections in the $P_j^\dagger(\mathbf{k})$ basis — full $15\times 15$ Slater–Kanamori ($U, U', J_H, J'$), orbital-diagonal polar Fröhlich/RPA three-mode kernel from `arXiv:2607.18757v1` Eqs. (2)–(6), matrix Coulomb pseudopotential $U^*$, and $\Theta$-even/$\Theta$-odd mediator sign theorem (**Theorem 4**).
- **What remains strictly open:** No phase-sensitive experiment (e.g., $\mu$SR/Kerr TRSB, phase-sensitive Josephson junctions, Leggett-mode spectroscopy, or spin-resonance neutron scattering) has yet directly measured $\mathrm{sgn}(d_i d_j^*)$ or $\mathrm{Im}(d_i d_j^*)$ in bulk three-band $\mathrm{SrTiO}_3$. Furthermore, a full *ab initio* three-band vertex-corrected $GW\Gamma$ calculation (extending the one-band sc$GW$ benchmark of `arXiv:2607.18757v1` Sec. V) remains undone.

---

## 2. Theorem 1 — Gauge-Invariant Time-Reversal Pairing Frame & $D_{4h}$ Coreps

**Certificates:** `data/results_t1.json` (SymPy + 80-dps `python-flint 0.9.0` Arb + 80-dps `mpmath`), `data/cpp_gauge_invariance.json` (2000-trial `SplitMix64` C++17 stress test).

### 2.1 Nondegenerate $U(1)$ Frame (`arXiv:1511.07493v1`)

In a nondegenerate Bloch frame (`arXiv:1511.07493v1` Eqs. (2), (5)–(7), (18)–(21), (26)), define $\Theta |j,\mathbf{k}\rangle = t_j(\mathbf{k}) |j,-\mathbf{k}\rangle$ with $|t_j(\mathbf{k})|=1$ and $t_j(-\mathbf{k}) = -t_j(\mathbf{k})$ (from $\Theta^2 = -1$). Under an arbitrary momentum- and band-dependent $U(1)$ Bloch rephasing $c^\dagger_{j,\mathbf{k}} \to e^{i\theta_j(\mathbf{k})} c^\dagger_{j,\mathbf{k}}$, the bare pairing coefficient $\Delta_j(\mathbf{k})$ and sewing phase $t_j(\mathbf{k})$ transform identically:

$$\Delta_j'(\mathbf{k}) = e^{-i[\theta_j(\mathbf{k})+\theta_j(-\mathbf{k})]}\Delta_j(\mathbf{k}), \qquad t_j'(\mathbf{k}) = e^{-i[\theta_j(\mathbf{k})+\theta_j(-\mathbf{k})]} t_j(\mathbf{k}).$$

Therefore, the amplitude multiplying $P_j^\dagger(\mathbf{k}) = c^\dagger_{j,\mathbf{k}}(\Theta c^\dagger_{j,\mathbf{k}}\Theta^{-1})$ is

$$d_j(\mathbf{k}) = \frac{\Delta_j(\mathbf{k})}{t_j(\mathbf{k})}, \qquad d_j'(\mathbf{k}) = d_j(\mathbf{k}) \quad (\text{exact SymPy residual } 0).$$

Fermionic anticommutation enforces even parity $d_j(-\mathbf{k}) = +d_j(\mathbf{k})$, and antiunitarity yields $\Theta: d_j(\mathbf{k}) \mapsto d_j^*(\mathbf{k})$ (`arXiv:1511.07493v1` Eq. (26)). Setting $\theta_2 = 0, \pi/2, \pi/4$ on a state with true $d = (1, 1, 1)$ reproduces challenge `#4754` exactly: bare $\Delta_2 / t_2^{(0)} \in \{1, -1, -i\}$ while invariant $d_2 \equiv 1$.

### 2.2 Kramers-Degenerate $U(2)$ Frame (`arXiv:1907.08080v1`)

In centrosymmetric bulk $\mathrm{SrTiO}_3$ ($I4/mcm$, point group $D_{4h}$ below $T_{\mathrm{AFD}} = 105\,\mathrm{K}$), both inversion $I$ and time reversal $\Theta$ hold, enforcing twofold Kramers degeneracy at every $\mathbf{k}$. Under an arbitrary local $U(2)$ rotation $c'^\dagger_{j,\mathbf{k}} = c^\dagger_{j,\mathbf{k}} U_j(\mathbf{k})$:

$$P_j^\dagger(\mathbf{k}) = \sum_{a,b,c=1}^2 \bigl(U_j(\mathbf{k}) U_j(\mathbf{k})^\dagger\bigr)_{bc} c'^\dagger_{j,\mathbf{k},b}\bigl(\Theta c'^\dagger_{j,\mathbf{k},c}\Theta^{-1}\bigr) = P_j'^\dagger(\mathbf{k}).$$

Thus $P_j^\dagger(\mathbf{k})$ is **strictly $U(2)$-invariant** (not merely covariant up to $\det U_j$). With sewing matrix $\Theta c^\dagger_{j,\mathbf{k}}\Theta^{-1} = c^\dagger_{j,-\mathbf{k}} w_j(\mathbf{k})$ (satisfying $w_j(-\mathbf{k}) = -w_j(\mathbf{k})^T$), the transformations $w_j'(\mathbf{k}) = U_j(-\mathbf{k})^\dagger w_j(\mathbf{k}) U_j(\mathbf{k})^*$ and $\hat{\Delta}_j'(\mathbf{k}) = U_j(\mathbf{k})^\dagger \hat{\Delta}_j(\mathbf{k}) U_j(-\mathbf{k})^*$ leave the scalar singlet projection strictly invariant and orthogonal to all triplet components $\mathbf{d}_{j,\mathrm{trip}}(\mathbf{k})\cdot\boldsymbol{\sigma}$:

$$d_j(\mathbf{k}) = \frac{1}{2}\,\mathrm{Tr}\!\left[(w_j(\mathbf{k})^T)^\dagger \hat{\Delta}_j(\mathbf{k})\right], \qquad d_j'(\mathbf{k}) = d_j(\mathbf{k}) \quad (\text{exact SymPy residual } 0).$$

Moreover, $\Theta P_j^\dagger(\mathbf{k})\Theta^{-1} = +P_j^\dagger(\mathbf{k})$ ($\Theta$-even), so any Hermitian, TR-invariant interaction $\hat{V} = \sum_{i,j,\mathbf{k},\mathbf{k}'} V_{ij}(\mathbf{k},\mathbf{k}') P_i^\dagger(\mathbf{k}) P_j(\mathbf{k}')$ has **strictly real, symmetric, gauge-invariant** matrix elements $V_{ij}(\mathbf{k},\mathbf{k}') = V_{ji}(\mathbf{k}',\mathbf{k}) \in \mathbb{R}$.

Over `2000` deterministic `SplitMix64` random $U(1)$ and $U(2)$ gauge trials (`data/cpp_gauge_invariance.json`), C++17 confirms:
- $\max|d_j' - d_j|_{U(1)} = 3.72 \times 10^{-16}$,
- $\max|d_j' - d_j|_{U(2)} = 8.33 \times 10^{-16}$,
- $\max\|w_j'^\dagger w_j' - I_2\|_\infty = 1.44 \times 10^{-15}$,
- $\max|(d_i' d_j'^*) - (d_i d_j^*)| = 8.57 \times 10^{-16}$.

**Exact TRSB criterion:** Time reversal holds if and only if a single global condensate phase $\phi_0$ renders $e^{-i\phi_0} d_j(\mathbf{k}) \in \mathbb{R}$ for all $j, \mathbf{k}$, equivalently $\mathrm{Im}[d_i(\mathbf{k}) d_j(\mathbf{k}')^*] = 0$ for all $i, j, \mathbf{k}, \mathbf{k}'$.

### 2.3 Exact $6$-Band $t_{2g}$ SOC Match & $D_{4h}$ Corep Assignment

In the real Ti $t_{2g}$ basis $(d_{yz}, d_{xz}, d_{xy}) \otimes (\uparrow, \downarrow)$, using effective orbital angular momentum $\mathbf{l}_{\mathrm{eff}} = -\mathbf{L}_{t_{2g}}$ (so $H_{\mathrm{SO}} = +\xi\,\mathbf{l}_{\mathrm{eff}}\cdot\mathbf{S} = -\xi\,\mathbf{L}_{t_{2g}}\cdot\mathbf{S}$), the $6\times 6$ matrix block-diagonalizes identically into $(d_{yz}\downarrow, d_{xz}\downarrow, d_{xy}\uparrow)$ and $(d_{yz}\uparrow, d_{xz}\uparrow, d_{xy}\downarrow)$ with zero off-diagonal coupling and exact time-reversal conjugation $U_\Theta \mathcal{H}_+^* U_\Theta^\dagger = \mathcal{H}_-$ ($U_\Theta = \mathrm{diag}(-1,-1,1)$). The upper $3\times 3$ block matches `arXiv:1912.01509v2` Eq. (6) **identically** with phase matrix $P_t = I_3$:

$$\mathcal{H}_\xi = \frac{\xi}{2}\begin{pmatrix} 0 & -i & 1 \\ i & 0 & i \\ 1 & -i & 0 \end{pmatrix}.$$

Applying the $D_{4h}$ double-group generators $C_{4z}$ and $C_{2y}$ (`arXiv:1907.08080v1` Tables I–II) and using `arXiv:1912.01509v2` Table I(b) ($\xi = 19.3\,\mathrm{meV}$, $\Delta = -2.2\,\mathrm{meV}$, $\epsilon_0 = 12.2\,\mathrm{meV}$) yields:

| Sheet | $\Gamma$ energy $E_j$ (meV, Arb 80-dps) | Relative $\mu_{cj}$ (meV) | $D_{4h}$ corep ($O_h \to D_{4h}$) | Pseudospin? |
| --- | --- | --- | --- | --- |
| Sheet 1 (lowest) | $-11.850000\dots$ | $0$ | $\Gamma_6^+$ (from $\Gamma_8^+$) | Yes ($\hat{\mathcal{D}}(C_{4z}) = +\hat{D}^{(1/2)}(C_{4z})$) |
| Sheet 2 (middle) | $-7.807102\dots$ | $4.042898\dots$ | $\Gamma_7^+$ (from $\Gamma_8^+$) | **No** ($\hat{\mathcal{D}}(C_{4z}) = -\hat{D}^{(1/2)}(C_{4z})$) |
| Sheet 3 (upper) | $+19.657102\dots$ | $31.507102\dots$ | $\Gamma_7^+$ (from $\Gamma_7^+$) | **No** ($\hat{\mathcal{D}}(C_{4z}) = -\hat{D}^{(1/2)}(C_{4z})$) |

Two subtleties verified by calculation:
- **Table I(b) offset:** Adding printed $\epsilon_0 = 12.2\,\mathrm{meV}$ shifts the lowest band bottom to $+0.35\,\mathrm{meV}$ and places band 3 at $+31.8571\,\mathrm{meV}$ (matching printed $\mu(n_{c2}) = 31.8\,\mathrm{meV}$ within $0.06\,\mathrm{meV}$, while relative splittings are $4.0429\,\mathrm{meV}$ and $27.4642\,\mathrm{meV}$). Shifting by $E_{\mathrm{shift}} = +11.85\,\mathrm{meV}$ puts band 1 bottom at $\mu = 0$, yielding Lifshitz carrier densities $n_{c1} = 6.900\times 10^{17}\,\mathrm{cm}^{-3}$ and $n_{c2} = 4.723\times 10^{19}\,\mathrm{cm}^{-3}$ (bare TB model without mass enhancement; cf. experimental $1.2\times 10^{18}$ and $1.6\times 10^{20}\,\mathrm{cm}^{-3}$ in `arXiv:1912.01509v2` Sec. II.B).
- **Non-pseudospin interband factor:** Because sheets 2 and 3 carry $\Gamma_7^+$ (`arXiv:1907.08080v1` Table II), $\hat{\mathcal{D}}_{\Gamma_6^+}(C_{4z})\hat{\mathcal{D}}_{\Gamma_7^+}^\dagger(C_{4z}) = -\sigma_0$ while $\hat{\mathcal{D}}_{\Gamma_6^+}(C_{2y})\hat{\mathcal{D}}_{\Gamma_7^+}^\dagger(C_{2y}) = +\sigma_0$. Thus single-particle interband pairing $\hat{\Delta}_{12}(\mathbf{k})$ transforms nontrivially, whereas intraband scalar amplitudes $d_j(\mathbf{k})$ in the $P_j^\dagger(\mathbf{k})$ basis remain strictly $A_{1g}$-invariant scalars on all three sheets.

---

## 3. Theorem 2 — Exact Three-Band Frustration Rays & Gap-Suppression Dichotomy

**Certificates:** `data/results_t2.json`, `data/cpp_suppression_test.csv`.

In the linearized three-band gap equation (`arXiv:1912.01509v2` Eqs. (23)–(24)) with equal DOS $\nu$ and $\mathcal{V} = v I - u M$, where $a = 1+\delta_{13} > 0$, $b = 1+\delta_{23} > 0$,

$$M = \begin{pmatrix} 0 & 1 & a \\ 1 & 0 & b \\ a & b & 0 \end{pmatrix}, \qquad \det(\lambda I - M) = \lambda^3 - (1+a^2+b^2)\lambda - 2ab.$$

- **Attractive interband ($u < 0$):** By the Perron–Frobenius theorem on nonnegative irreducible matrices (for general $\nu_j > 0$, $v_j$, and $\delta_{ij}$), the leading eigenvector is strictly unique and positive ($s_+$, all $d_i d_j^* > 0$) at $T_c$ and remains $s_+$ for all $T < T_c$.
- **Repulsive interband ($u > 0$):** Maximizing $\lambda(\mathcal{V}) = v - u\mu$ minimizes $\mu_{\min}(M)$. The symmetric point $\delta_{13}=\delta_{23}=0$ gives the frustrated doublet $\lambda_- = v+u$ spanned by $(1,-1,0)$ and $(1,0,-1)$. Away from the origin, three exact vanishing-gap rays partition the $(\delta_{13}, \delta_{23})$ plane (reproducing `arXiv:1912.01509v2` Fig. 12):
  1. $d_1 = 0$ on $\delta_{13}=0,\;\delta_{23}>0$ ($\mu_{\min} = -(1+\delta_{23})$, separating $(+,+,-)$ and $(+,-,+)$),
  2. $d_2 = 0$ on $\delta_{23}=0,\;\delta_{13}>0$ ($\mu_{\min} = -(1+\delta_{13})$, separating $(+,+,-)$ and $(+,-,-)$),
  3. $d_3 = 0$ on $\delta_{13}=\delta_{23}<0$ ($\mu_{\min} = -1$, separating $(+,-,-)$ and $(+,-,+)$).
- **Certified eigenvalues (80-dps Arb):** At $(\delta_{13}, \delta_{23}) = (0.02, 0.10)$, $\mu_{\min} = -1.10114766\dots$ and $\hat{d} = (+0.08077, +0.66676, -0.74088)$ (`+,+,-`). At $(0.00, -0.10)$, $\mu_{\min} = -1.03408221\dots$ and $\hat{d} = (+0.80722, -0.41737, -0.41737)$ (`+,-,-`).
- **Exact first-order suppression law near Ray 1:**

$$d_1 = \frac{\delta_{13}(1+\delta_{23})}{\sqrt{2}\,\delta_{23}(2+\delta_{23})} + \mathcal{O}(\delta_{13}^2) \quad (\text{exact SymPy residual } 0).$$

At $\delta_{23}=0.10$, the exact slope is $3.70389266\dots$, matching the exact root at $\delta_{13}=10^{-6}$ to relative error $4.76\times 10^{-6}$.

### Temperature-Dependent Gap-Suppression Test (`data/cpp_suppression_test.csv`)

For equal densities of states ($\nu_1 = \nu_2 = \nu_3$), $v=0.25$, $|u|=0.025$ ($v/|u|=10$), comparing frustrated $s_-$ (equal $v_j$, $\delta_{23}=0.10$) against unequal-$v_j$ $s_+$ ($v_1=v_2=0.25$, $u=-0.025$) gives a temperature diagnostic in the equal-DOS, equal-$v_j$ regime:

| Mechanism | Parameter | $d_{\min}/d_{\max}$ at $T/T_c = 0.98$ | $d_{\min}/d_{\max}$ at $T/T_c = 0.10$ | Low-$T$ phase |
| --- | --- | --- | --- | --- |
| Frustrated $s_-$ | $\delta_{13}=0.00$ | $2.32\times 10^{-5}$ | $0.9388$ | TRSB $s+is$ |
| Frustrated $s_-$ | $\delta_{13}=0.01$ | $0.0572$ | $0.9383$ | TRSB $s+is$ |
| Frustrated $s_-$ | $\delta_{13}=0.02$ | $0.1163$ | $0.9378$ | TRSB $s+is$ |
| Frustrated $s_-$ | $\delta_{13}=0.10$ | $0.5223$ | $0.9341$ | TRSB $s+is$ |
| Unequal-$v_j$ $s_+$ | $v_3=0.05$ | $0.2172$ | $0.2348$ | $s_+$ (no TRSB) |
| Unequal-$v_j$ $s_+$ | $v_3=0.10$ | $0.2757$ | $0.3252$ | $s_+$ (no TRSB) |
| Unequal-$v_j$ $s_+$ | $v_3=0.15$ | $0.3742$ | $0.4694$ | $s_+$ (no TRSB) |

A gap that appears nearly absent near $T_c$ solely due to interband frustration **rebounds to $\sim 94\%$ of $d_{\max}$** upon cooling toward $T \to 0$ (when $v_1 \approx v_2 \approx v_3$ and $\nu_1 \approx \nu_2 \approx \nu_3$), triggering spontaneous TRSB. In contrast, a gap suppressed by weaker intraband pairing $v_3 \ll v_1, v_2$ stays suppressed all the way to $T \to 0$. Consequently, this rebound-versus-persistent-suppression test **requires nearly equal densities of states as well as nearly equal intraband couplings**, and it does **not** separate frustrated $s_-$ from $s_+$ at the $\mathrm{SrTiO}_3$ densities of states used here: in `data/cpp_trsb_curves.csv` (Sec. 4.2, $\mu = 40\,\mathrm{meV}$, $\nu_1:\nu_2:\nu_3 = 1:0.1503:0.0846$), the `sto40_kanamori_asym` $s_-$ run keeps $|d_2|/|d_1| = 0.116 \to 0.126$ ($|d_3|/|d_1| = 0.115 \to 0.119$) from $T/T_c = 0.98$ down to $0.02$ (`sto40_eq_v_rep_u`: $0.116 \to 0.127$ and $0.115 \to 0.120$) with no rebound and no TRSB.

---

## 4. Theorem 3 — $\mathbb{Z}_2$ Frustration Index, TRSB Triangle Law, Real-DOS Effect & Disorder

**Certificates:** `data/results_t3.json`, `data/cpp_phase_diagram_3band.csv`, `data/cpp_trsb_curves.csv`, `data/cpp_dirty_scba_3band.csv`, `data/cpp_dirty_scba_crossover.csv`.

### 4.1 Exact $\mathbb{Z}_2$ Frustration Index & Josephson Triangle Criterion

Under discrete band sign flips $P_j^\dagger \to s_j P_j^\dagger$ ($s_j \in \{\pm 1\}$), $V_{ij} \to s_i s_j V_{ij}$, leaving the frustration index

$$\mathcal{F} \equiv \mathrm{sgn}(V_{12} V_{13} V_{23})$$

strictly invariant (exact SymPy residual `0`). $\mathcal{F} = -1$ (3 attractive, or 2 repulsive + 1 attractive) is **unfrustrated** and strictly forbids TRSB at all $T < T_c$. $\mathcal{F} = +1$ (3 repulsive, or 1 repulsive + 2 attractive) is **frustrated** and permits TRSB.

For positive-definite $\mathcal{V} = vI - uM$ ($\det\mathcal{V} = v^3 - u^2 v(1+a^2+b^2) - 2abu^3 > 0$), the exact off-diagonal Josephson couplings of $\mathbf{d}^\dagger \mathcal{V}^{-1}\mathbf{d}$ are strictly positive:

$$J_{12} = \frac{u(v + uab)}{\det\mathcal{V}}, \qquad J_{13} = \frac{u(av + ub)}{\det\mathcal{V}}, \qquad J_{23} = \frac{u(bv + ua)}{\det\mathcal{V}}.$$

Setting $A_1 = J_{23}|d_2||d_3|$, $A_2 = J_{13}|d_1||d_3|$, $A_3 = J_{12}|d_1||d_2|$ and $w_k = 1/A_k$, minimizing $E_J = 2[A_3\cos(\phi_1-\phi_2) + A_2\cos(\phi_1-\phi_3) + A_1\cos(\phi_2-\phi_3)]$ yields a unique (up to $\mathbb{Z}_2$ conjugation) TRSB $s+is$ ground state **if and only if** $(w_1, w_2, w_3)$ satisfy the strict triangle inequality, with $E_J^{\mathrm{TRSB}} = -A_1 A_2 A_3(w_1^2 + w_2^2 + w_3^2)$ and exact energy gain below the best collinear state ($E_J^{\mathrm{col}} = 2(A_3 - A_2 - A_1)$ when $w_3$ is largest, etc.):

$$\Delta E_J = -A_1 A_2 A_3 \bigl(w_1 + w_2 - w_3\bigr)^2 < 0 \quad (w_3 = \max_k w_k), \qquad \Delta E_J = -A_1 A_2 A_3 \bigl(w_1 + w_2 + w_3 - 2\max(w_1, w_2, w_3)\bigr)^2 < 0$$

(exact SymPy residual `0` for all three orderings; at $A_1 = A_2 = A_3 = 1$, $E_J^{\mathrm{TRSB}} = -3$, $E_J^{\mathrm{col}} = -2$, and $\Delta E_J = -1$).

At the degenerate point $\delta_{13}=\delta_{23}=0$, Ginzburg–Landau quartic energy $\beta\sum_j |d_j|^4$ gives $1/3$ for the chiral state $(1, \omega, \omega^2)/\sqrt{3}$ ($\omega = e^{\pm 2\pi i/3}$, $\phi_{12} = \pm 2.09439510\dots\,\mathrm{rad}$) versus $1/2$ for both real eigenvectors $(1,-1,0)/\sqrt{2}$ and $(1,1,-2)/\sqrt{6}$, uniquely selecting TRSB immediately at $T_c$.

### 4.2 Equal-DOS vs Realistic $\mathrm{SrTiO}_3$ DOS (`data/cpp_trsb_curves.csv`)

In the exact nonlinear three-band BCS variational functional (valid for any symmetric $V_{ij}$, including indefinite matrices),

$$E_{\mathrm{BCS}} = \sum_{j=1}^3 \nu_j \left[2|d_j|^2 I_j(|d_j|, T) - 4T\int_0^\Lambda \ln\frac{\cosh(\beta E_j/2)}{\cosh(\beta\xi/2)}\,d\xi\right] + \sum_{i,j=1}^3 V_{ij} F_i^* F_j,$$

with $F_j = \nu_j d_j I_j(|d_j|, T)$:
- **Equal-DOS frustrated model** ($v=0.25, u=0.025, \delta_{13}=\delta_{23}=0.10$): Condenses into collinear $s_-$ near $T_c$, then spontaneously enters **TRSB $s+is$ below $T_{\mathrm{TRSB}}/T_c \approx 0.92$**. At $T/T_c = 0.02$, C++17 yields $(|d_1|, |d_2|, |d_3|) = (0.0527326, 0.0527326, 0.0564557)$, $|\phi_{12}| = 1.909528686\,\mathrm{rad}$ (matching 80-dps Arb Josephson angle $1.9095286857260\,\mathrm{rad}$ to $<10^{-9}$!), $|\phi_{13}| = 2.186828311\,\mathrm{rad}$, and $\Delta E_{\mathrm{TRSB}} = -6.554\times 10^{-4}$ ($-17.7\%$ below the best collinear state). Both unfrustrated controls (`eq_splus_u_neg` and `eq_unfrustrated_2rep_1att`) have **zero** TRSB points across all $T/T_c \in [0.02, 0.98]$.
- **Realistic $\mathrm{SrTiO}_3$ DOS at $\mu = 40\,\mathrm{meV}$** (`sto40_kanamori_asym`, $n = 7.66\times 10^{19}\,\mathrm{cm}^{-3}$, where Module B gives $\nu_1:\nu_2:\nu_3 = 0.18426 : 0.02769 : 0.01558 = 1 : 0.1503 : 0.0846$): Because sheet 1 outweighs sheets 2 and 3 by $6.7\times$ and $11.8\times$, **equal $v_j$ stabilizes strictly collinear $s_-$ `(+, -, -)` down to $T/T_c = 0.02$** with $(|d_1|, |d_2|, |d_3|) = (0.03732, 0.00472, 0.00446)$ ($|d_2|/|d_1| = 0.116 \to 0.126$ and $|d_3|/|d_1| = 0.115 \to 0.119$ from $T/T_c = 0.98$ down to $0.02$; `sto40_eq_v_rep_u` gives $|d_2|/|d_1| = 0.116 \to 0.127$ and $|d_3|/|d_1| = 0.115 \to 0.120$) and **zero rebound or TRSB**! Thus the strong DOS hierarchy of bulk $\mathrm{SrTiO}_3$ provides a natural non-TRSB suppression mechanism for $d_2, d_3$ in the $s_-$ regime unless intraband couplings $v_j$ compensate $\nu_1 \gg \nu_2, \nu_3$.

### 4.3 Three-Band Dirty SCBA Across $n_{c1}$ and $n_{c2}$ (`data/cpp_dirty_scba_3band.csv`, `data/cpp_dirty_scba_crossover.csv`)

Extending `arXiv:1803.02389` (PRL 121, 127002) Eqs. (1)–(2) to three bands with exact 3D DOS edges $E_b = (0, 4.0429, 31.5071)\,\mathrm{meV}$, $\Omega_0 = 100\,\mathrm{meV}$, $\epsilon_{\mathrm{ref}} = 25\,\mathrm{meV}$, $\lambda_{ii} = 0.20$, $|\lambda_{ij}| = 0.020$ (frustration asymmetry $1, 1.08, 1.15$), and `160`-term exact Matsubara sum + `48`-point log-GL tail:
- **Moderate-disorder sweep (`data/cpp_dirty_scba_3band.csv`, $\tau^{-1} \le 10\,T_{c0}(3.5\,\mathrm{meV}) = 0.00685\,\mathrm{meV}$):** Just above the first Lifshitz transition ($\mu = 4.2, 4.8\,\mathrm{meV}$), switching nonmagnetic disorder from $\tau^{-1}=0$ to $\tau^{-1}=10\,T_{c0}$ suppresses $T_c$ by **`-14.4%` and `-19.3%`** in the repulsive $s_-$ channel (`0.001691 -> 0.001447 meV` and `0.003219 -> 0.002599 meV`), versus **`-6.6%` and `-7.1%`** in the attractive $s_+$ channel. **No gap sign change occurs anywhere in `data/cpp_dirty_scba_3band.csv`** (`dirty_crossover_seen_tau5 = 0` in `data/cpp_summary.json`), because $\tau^{-1} \le 10\,T_{c0}(3.5\,\mathrm{meV})$ is only $0.003\text{–}4.7\,T_c(\mu)$ in the two- and three-band regimes.
- **Committed strong-disorder crossover sweep (`data/cpp_dirty_scba_crossover.csv`, `run_module_d_crossover` in `src/srtio3_multiband.cpp`):** Holding the exact same SCBA equations and parameters ($\Omega_0 = 100\,\mathrm{meV}$, $\epsilon_{\mathrm{ref}} = 25\,\mathrm{meV}$, $\lambda_{ii} = 0.20$, $|\lambda_{ij}| = (1, 1.08, 1.15)\times 0.020$, bisection bracket $[10^{-4}, 50]\,\mathrm{meV}$, up to `200` SCBA fixed-point iterations with max relative residual $< 10^{-11}$) and sweeping $\tau^{-1}/T_{c,\mathrm{clean}}(\mu)$ directly at fixed $\mu \in \{4.2, 4.8, 32.5, 40.0\}\,\mathrm{meV}$ (all clean-limit $T_c \le 2.189\,\mathrm{meV} \ll 50\,\mathrm{meV}$) cleanly drives the exact $s_- \to s_+$ crossover:

| $\mu$ (meV) | Bands | $T_{c,\mathrm{clean}}$ (meV) | Clean $(d_1, d_2, d_3)$ | First sign flip (`+,-` → `+,+` or `+,-,-` → `+,+,-`) | Full $s_+$ (`phase=0`) row | $T_c$ at $s_+$ row (meV) | Max SCBA rel. res. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $4.2$ | 2 | $0.001691$ | $(0.9840, -0.1780, 0)$ | $\tau^{-1}/T_{c,\mathrm{clean}} = 500$: $(0.99999, +0.00504, 0)$ | $500$ ($1000$: $+0.0670$) | $0.000356$ ($0.000209$) | $9.87\times 10^{-12}$ |
| $4.8$ | 2 | $0.003219$ | $(0.9756, -0.2198, 0)$ | $\tau^{-1}/T_{c,\mathrm{clean}} = 50$: $(0.99981, +0.01967, 0)$ | $50$ ($1000$: $+0.2419$) | $0.000711$ ($0.000168$) | $9.37\times 10^{-12}$ |
| $32.5$ | 3 | $1.4320$ | $(0.8060, -0.5910, -0.0345)$ | $\tau^{-1}/T_{c,\mathrm{clean}} = 1$: $(0.9203, +0.3528, -0.1694)$ | $10$: $(0.7589, +0.6482, +0.0623)$ | $0.09920$ | $9.94\times 10^{-12}$ |
| $40.0$ | 3 | $2.1893$ | $(0.7951, -0.6054, -0.0360)$ | $\tau^{-1}/T_{c,\mathrm{clean}} = 1$: $(0.8609, +0.4953, -0.1162)$ | $5$: $(0.7568, +0.6475, +0.0897)$ | $0.2191$ | $9.76\times 10^{-12}$ |

In the three-band regime ($\mu = 32.5, 40.0\,\mathrm{meV}$), interband scattering flips sheet 2 first (`(+, -, -) -> (+, +, -)`) and then sheet 3 (`(+, +, +)`), while $T_c$ continues to drop at large $\tau^{-1}$ due to unequal gap amplitudes and finite energy-dependent $\tilde{f}_j(\tilde{\omega}_j)$ near the band edges. (At the single extreme row $\mu = 4.2\,\mathrm{meV}$, $\tau^{-1}/T_{c,\mathrm{clean}} = 2000$, $T_c$ falls below the $10^{-4}\,\mathrm{meV}$ bisection floor and is recorded as `0`; all crossover rows quoted above satisfy $10^{-4} < T_c < 50\,\mathrm{meV}$.)

---

## 5. Theorem 4 — Microscopic Origin, Three-Mode Audit & $\Theta$-Mediator Sign Theorem

**Certificates:** `data/results_t4.json`, `data/cpp_t2g_bands.csv`, `data/cpp_t2g_projections.csv`, `data/cpp_dynamic_3mode.csv`.

### 5.1 $\Theta$-Even vs $\Theta$-Odd Bosonic Mediator Sign Theorem

In the $P_j^\dagger(\mathbf{k})$ basis, for any single-particle coupling vertex $\hat{A}$ mediated by a boson with susceptibility $\chi(\mathbf{q}, i\nu) \ge 0$, time reversal maps $\langle \Theta(i,\mathbf{k},a)|\hat{A}|\Theta(j,\mathbf{k}',b)\rangle = \eta_\Theta \langle j,\mathbf{k}',b|\hat{A}|i,\mathbf{k},a\rangle$ with $\eta_\Theta = +1$ ($\Theta$-even) or $-1$ ($\Theta$-odd):
- **$\Theta$-even ($\eta_\Theta = +1$):** Density-density Fröhlich LO phonons, Ngai two-phonon $\mathbf{u}^2$, $A_{1g}$ deformation potential, **and** the Rashba-SOC polar TO coupling $\lambda_{\mathrm{SOC}}(\mathbf{k}\times\boldsymbol{\sigma})\cdot\mathbf{u}$ (`arXiv:1912.01509v2` Eq. (22); since both $\mathbf{k}$ and $\boldsymbol{\sigma}$ are $\Theta$-odd, their product is $\Theta$-even, matching `arXiv:2001.04919`!) all yield $V_{ij} = -|\langle i|\hat{A}|j\rangle|^2 \chi \le 0$ (**purely attractive**).
- **$\Theta$-odd ($\eta_\Theta = -1$):** Magnetic/spin-fluctuation exchange $\mathbf{S}\cdot\boldsymbol{\sigma}$ yields $V_{ij} = +|\langle i|\boldsymbol{\sigma}|j\rangle|^2 \chi_s \ge 0$ (**purely repulsive**).

**Consequence:** Purely attractive phonon exchange (LO, TO-Rashba, or 2-phonon) alone **cannot** produce $V_{ij} > 0$. Subleading interband repulsion requires either short-range Coulomb / multi-orbital Slater–Kanamori interactions or $\Theta$-odd spin fluctuations.

### 5.2 Exact $15\times 15$ Slater–Kanamori Projection & Matrix Pseudopotential $U^*$

In the exact $6$-state Ti $t_{2g}$ basis with $SU(2)\times SO(3)$-invariant Kanamori parameters ($U' = U - 2J_H$, $J' = J_H$; 15 two-electron eigenvalues $9\times(U-3J_H)$, $5\times(U-J_H)$, $1\times(U+2J_H)$):
1. **Exact $A_{1g}$ trace identity:** For any $\mathbf{k}$, $\sum_{j=1}^3 \Phi_{j,\mathbf{k}} = \sum_\alpha c_{\alpha\uparrow}^\dagger c_{\alpha\downarrow}^\dagger |0\rangle$, an exact eigenstate with eigenvalue $U + 2J_H$. Hence $\sum_{j=1}^3 V_{ij}^{\mathrm{HK}}(\mathbf{k},\mathbf{k}') = U + 2J_H$ identically for all $\mathbf{k}, \mathbf{k}'$ (verified in C++17 across fixed-$(\mathbf{k}_1,\mathbf{k}_2)$ pairs on the $\mu=40\,\mathrm{meV}$ Fermi surface with max residual $2.44\times 10^{-15}$ and max $|\mathrm{Im}\,V_{ij}^{\mathrm{HK}}| = 0$).
2. **Exact pair-hopping amplification ($J'$):** At $\Gamma$ (with band 2/3 mixing angle $\theta$), $V_{11}^{\mathrm{HK}}(\mathbf{0},\mathbf{0}) = U - J_H$, while for pure pair-hopping $J'$,

$$V_{11}^{J'}(\mathbf{0},\mathbf{0}) = \frac{J'}{2}, \qquad V_{12}^{J'}(\mathbf{0},\mathbf{0}) = \frac{J'}{2}\bigl(1 + \sin^2\theta\bigr) > V_{11}^{J'}(\mathbf{0},\mathbf{0}) \quad (\forall\,\theta \neq 0).$$

3. **Exact matrix Coulomb pseudopotential:** For $U_{\mathrm{mat}} = U_0 I + J'(J_3 - I)$ with $U_0 > J' > 0$ and logarithmic window $L > 0$, $U^* = U_{\mathrm{mat}}(I + L U_{\mathrm{mat}})^{-1}$ obeys:

$$\mu_+^* = \frac{U_0 + 2J'}{1 + L(U_0 + 2J')}, \qquad \mu_-^* = \frac{U_0 - J'}{1 + L(U_0 - J')} < \mu_+^*, \qquad U_{ij}^* = \frac{\mu_+^* - \mu_-^*}{3} > 0, \qquad U_{ii}^* - U_{ij}^* = \mu_-^* > 0.$$

Because $\mu_-^* < \mu_+^*$, positive $J' > 0$ suppresses $s_+$ **more strongly** than $s_-$. At the benchmark $(U_0, J', L) = (0.30, 0.08, 2.0)$, 80-dps Arb certifies $\mu_+^* = 0.23958333\dots$, $\mu_-^* = 0.15277778\dots$, $U_{ii}^* = 0.18171296\dots$, and $U_{ij}^* = 0.02893519\dots$. Whenever $v_{ij} < U_{ij}^* < U_{ii}^* < v_{ii}$, **subleading interband repulsion coexists with dominant intraband attraction** ($V_{ii}^{\mathrm{eff}} < 0 < V_{ij}^{\mathrm{eff}}$).

### 5.3 Band-Projected Overlaps, `arXiv:2607.18757v1` Audit & Dynamic Three-Mode Eliashberg

- **Primary-source LST audit (`arXiv:2607.18757v1` Eqs. (2)–(6), (A3)–(A4)):** Using the printed poles $\omega_{\mathrm{TO}} = (1.24, 22.39, 73.24)\,\mathrm{meV}$, $\omega_{\mathrm{LO}} = (21.80, 55.72, 102.14)\,\mathrm{meV}$, $\epsilon_\infty = 6.16$, $\epsilon_0 = 2.3\times 10^4$, 80-dps Arb gives $\prod(\omega_{\mathrm{LO},j}/\omega_{\mathrm{TO},j})^2 = 3722.8769\dots$ vs $\epsilon_0/\epsilon_\infty = 3733.7662\dots$ and printed Eq. (A4) `3731.90` ($0.292\%$ rounding from $\omega_{\mathrm{TO},1}=1.24\,\mathrm{meV}$; exact $\omega_{\mathrm{TO},1}=1.2382\,\mathrm{meV}$). Partial fractions match printed $\Omega_{\mathrm{eff}} = 84.26\,\mathrm{meV}$ (`84.25894572...`) and $\omega_{\mathrm{TO,eff}} = 1.38\,\mathrm{meV}$ (`1.38094595...`) exactly.
- **Exact $q\to 0$ suppression vs high-frequency screening (`data/cpp_t2g_projections.csv`, $\mu = 40\,\mathrm{meV}$):** Orthogonality forces $O_{ij}(\mathbf{k},\mathbf{k}+\mathbf{q}) = \mathcal{O}(q^2)$ (relative scaling check $1.78\%$). At static polar screening ($q_{\mathrm{TF},0} a = 0.0214$), the interband Fröhlich kernel is strongly suppressed: $K_{12}^{\mathrm{TF}}/K_{11}^{\mathrm{TF}} = 0.0861$ ($11.6\times$ reduction), $K_{13}^{\mathrm{TF}}/K_{11}^{\mathrm{TF}} = 0.0381$, and $K_{23}^{\mathrm{TF}}/K_{33}^{\mathrm{TF}} = 0.0089$ ($112\times$ reduction). Conversely, at high-frequency screening ($q_{\mathrm{TF},\infty} a = 1.309$), the flat $1/(q^2+q_{\mathrm{TF},\infty}^2)$ propagator loses the small-$q$ selectivity and gives $K_{12}^{\infty}/K_{11}^{\infty} = 1.143$ ($O_{12} = 0.378$ vs $O_{11} = 0.357$, $O_{23} = 0.044$, $O_{33} = 0.978$). Meanwhile, the Fermi-surface-averaged Kanamori elements ($U=1, J_H=J'=0.2$) are **all strictly positive and real**: $V_{11}^{\mathrm{HK}}=0.4793$, $V_{22}^{\mathrm{HK}}=0.5211$, $V_{33}^{\mathrm{HK}}=0.7304$, $V_{12}^{\mathrm{HK}}=0.4854$, $V_{13}^{\mathrm{HK}}=0.4215$, $V_{23}^{\mathrm{HK}}=0.3495$.
- **Dynamic RPA-screened three-mode Eliashberg (`data/cpp_dynamic_3mode.csv`, $\mu = 40\,\mathrm{meV}$):** Solving the $60\times 60$ Matsubara eigenproblem with $W_{ij}^{\mathrm{RPA}}(\nu) = \frac{4\pi e^2}{\epsilon_\infty}\langle F_3(\nu) O_{ij}/(q^2 + q_{\mathrm{TF},\infty}^2 F_3(\nu))\rangle$ plus local Slater–Kanamori $U \in [0, 8]\,\mathrm{eV}$ ($J_H/U \in \{0, 0.20\}$) shows a Tolmachev–Morel–Anderson sign-reversal node at $\omega_{\mathrm{node}} = 26.0\text{–}36.7\,\mathrm{meV}$ (inside the $\mathrm{LO}_1$–$\mathrm{LO}_2$ polar window) and **strictly $s_+$ low-frequency gap symmetry across all 14 runs** ($\lambda_{\max}$ falls from $0.5866$ at $U=0$ to $0.4982$ at $U=8\,\mathrm{eV}, J_H/U=0.20$). **Key negative/nuanced finding:** Because strong SOC hybridization ($\xi = 19.3\,\mathrm{meV} \sim \mu$) keeps $O_{12} \approx O_{11}$ and dynamical $\epsilon_\infty$-scale screening lifts $K_{12}^\infty/K_{11}^\infty$ to $1.143$, local Slater–Kanamori repulsion alone does **not** reverse $s_+ \to s_-$ in this isotropic RPA three-mode model at $\mu = 40\,\mathrm{meV}$; an additional interband-suppressing mechanism (e.g., $\Theta$-odd spin fluctuations, weak-SOC orbital selectivity, momentum-dependent vertex corrections beyond RPA, or unscreened small-$q$ pairing weight) is needed to stabilize $s_-$.

---

## 6. Experimental Probe Audit (`arXiv:1912.01509v2` & `arXiv:2607.18757v1`)

| Experiment / Ref. | Observable | Phase-sensitive? | Interpretation / Caveat |
| --- | --- | --- | --- |
| Binnig et al. (1980), PRL 45, 1352 | Two-gap tunneling | No (amplitude only) | Consistent with multi-gap $s_+$ or $s_-$; surface effects debated |
| Lin et al. (2014), PRB 90, 140508(R) | Thermal conductivity $\kappa(T)$ | No (nodeless amplitude) | Rules out symmetry-imposed line nodes; blind to $\mathrm{sgn}(d_i d_j^*)$ |
| Thiemann et al. (2018), PRL 120, 237002 | Microwave conductivity | No (amplitude only) | Single-gap behavior; consistent with homogenized dirty $s_+$ or tiny suppressed $d_j$ |
| Swartz et al. (2018); Yoon et al. (2021) | Tunneling spectroscopy | No (amplitude only) | BCS-like $\Delta/T_c$ ratio; blind to relative phase |
| Lin et al. (2015), PRB 92, 174504 | Electron irradiation | Indirect | $T_c$ unchanged (favors $s_+$ *if* interband scattering is large) |
| Ayino et al. (2018), `arXiv:1812.02875` | Nd-doped $H_{c2}(T)$ | Indirect | Convex $H_{c2}$ + weak magnetic suppression (favors $s_-$ *if* Nd$^{3+}$ scatters interband) |
| Trevisan et al. (2018), PRL 121, 127002 | Lifshitz $T_c$ dip at $n_{c1}$ | Indirect | Explained by dirty $s_-$ with subleading interband repulsion (sample-dependent) |
| $\mu$SR / Kerr / Josephson / neutron resonance | Direct phase or TRSB | **Yes** | **Not yet reported for bulk three-band $\mathrm{SrTiO}_3$** |

---

## 7. Primary-Source Integrity & Verification Summary

All four card sources (`arXiv:1912.01509v2`, `arXiv:2607.18757v1`, `arXiv:1907.08080v1`, `arXiv:1511.07493v1`) were downloaded, parsed from exact `.tex`/PDF sources, and audited strictly under `checked_by_calculation` in `data/primary_sources_audit.json`, separated from `manual_reading_only` supporting references (`arXiv:1803.02389`, `arXiv:2001.04919`, `arXiv:2106.10802`, and Crossref-verified DOIs). No third-party PDFs or `.tex` files are redistributed.
