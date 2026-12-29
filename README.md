# PC-2233: Relative Gap Signs ($s_+$ vs Frustrated $s_-$) and Time-Reversal-Symmetry Breaking in Multi-Band Superconducting $\mathrm{SrTiO}_3$

This repository contains a self-contained, machine-verified **partial result** for Physics Commons problem **[PC-2233 (`PC-002233`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002233/)**, including the revised time-reversal-paired gauge specification introduced after upheld challenge [`#4754`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4754).

## Honest Scope

Whether real bulk electron-doped $\mathrm{SrTiO}_3$ in the three-sheet regime ($n > n_{c2}$) realizes $s_+$ (all pairwise $d_i d_j^* > 0$), collinear frustrated $s_-$ (all real with some $< 0$), or spontaneous time-reversal-symmetry breaking (TRSB) $s+is$ ($\mathrm{Im}(d_i d_j^*) \neq 0$) **remains experimentally open**: no phase-sensitive experiment (e.g., $\mu$SR/Kerr TRSB, phase-sensitive Josephson junctions, or spin-resonance neutron scattering) has yet measured the relative phases of $d_j$ in bulk three-band $\mathrm{SrTiO}_3$, and a full *ab initio* three-band vertex-corrected $GW\Gamma$ calculation remains undone.

This package certifies four theorems and a five-module zero-dependency ISO C++17 numerical suite addressing every structural, diagnostic, and microscopic part of the problem statement:

1. **Theorem 1 — Gauge-invariant TR-paired frame & $D_{4h}$ coreps (`data/results_t1.json`, `data/cpp_gauge_invariance.json`):** Exact SymPy proofs of $U(1)$ invariance of $d_j(\mathbf{k}) = \Delta_j(\mathbf{k})/t_j(\mathbf{k})$ (`arXiv:1511.07493v1`) and strict $U(2)$ invariance of $P_j^\dagger(\mathbf{k}) = \sum_{a=1}^2 c_{j,\mathbf{k},a}^\dagger(\Theta c_{j,\mathbf{k},a}^\dagger\Theta^{-1})$ and $d_j(\mathbf{k}) = \frac{1}{2}\mathrm{Tr}[(w_j^T)^\dagger \hat{\Delta}_j]$ (`arXiv:1907.08080v1`), exact reproduction of challenge `#4754`, exact $-\mathbf{L}\cdot\mathbf{S} = +\mathbf{l}_{\mathrm{eff}}\cdot\mathbf{S}$ match to `arXiv:1912.01509v2` Eq. (6), and exact $O_h \to D_{4h}$ corep assignment (sheet 1: $\Gamma_6^+$ pseudospin; sheets 2, 3: $\Gamma_7^+$ non-pseudospin; interband $\hat{\mathcal{D}}_{\Gamma_6^+}(C_{4z})\hat{\mathcal{D}}_{\Gamma_7^+}^\dagger(C_{4z}) = -\sigma_0$).
2. **Theorem 2 — Three-band linearized gap eigenproblem & suppression diagnostic (`data/results_t2.json`, `data/cpp_suppression_test.csv`):** Exact characteristic polynomial, three vanishing-gap frustration rays, first-order suppression slope law near $\delta_{13}=0, \delta_{23}>0$, and temperature-dependent dichotomy separating frustrated $s_-$ (suppressed gap rebounds to $\sim 94\%$ of $d_{\max}$ at $T/T_c = 0.10$) from unequal-$v_j$ $s_+$ (gap remains suppressed as $T \to 0$). **Scope limit:** this rebound-versus-persistent-suppression test requires **nearly equal densities of states ($\nu_1 \approx \nu_2 \approx \nu_3$) as well as nearly equal intraband couplings ($v_1 \approx v_2 \approx v_3$)**, and it does **not** separate frustrated $s_-$ from $s_+$ at the $\mathrm{SrTiO}_3$ densities of states used here ($\nu_1:\nu_2:\nu_3 = 1:0.1503:0.0846$ at $\mu = 40\,\mathrm{meV}$): in `data/cpp_trsb_curves.csv`, the `sto40_kanamori_asym` ($s_-$) run keeps $|d_2|/|d_1| = 0.116 \to 0.126$ and $|d_3|/|d_1| = 0.115 \to 0.119$ from $T/T_c = 0.98$ down to $0.02$ (`sto40_eq_v_rep_u`: $0.116 \to 0.127$, $0.115 \to 0.120$) with no rebound and no TRSB.
3. **Theorem 3 — $\mathbb{Z}_2$ frustration index, Josephson triangle law, TRSB boundary & disorder (`data/results_t3.json`, `data/cpp_phase_diagram_3band.csv`, `data/cpp_trsb_curves.csv`, `data/cpp_dirty_scba_3band.csv`, `data/cpp_dirty_scba_crossover.csv`):** Exact $\mathbb{Z}_2$-invariant frustration index $\mathcal{F} = \mathrm{sgn}(V_{12}V_{13}V_{23})$, exact $\mathcal{V}^{-1}$ Josephson couplings, triangle-inequality TRSB criterion (with $\Delta E_J = -A_1 A_2 A_3(w_1+w_2+w_3-2\max(w_1,w_2,w_3))^2 < 0$), GL quartic selection of chiral $(1,\omega,\omega^2)$, full nonlinear BCS $(n,T)$ phase diagrams comparing equal-DOS models vs actual $\mathrm{SrTiO}_3$ $t_{2g}$ DOS ($\nu_1:\nu_2:\nu_3 \approx 1:0.150:0.085$ at $\mu = 40\,\mathrm{meV}$), and a three-band dirty SCBA solver across both Lifshitz transitions $n_{c1}, n_{c2}$ plus a converged strong-disorder $s_- \to s_+$ crossover sweep at $\mu \in \{4.2, 4.8, 32.5, 40.0\}\,\mathrm{meV}$.
4. **Theorem 4 — Microscopic origin & $\Theta$-even/$\Theta$-odd sign theorem (`data/results_t4.json`, `data/cpp_t2g_bands.csv`, `data/cpp_t2g_projections.csv`, `data/cpp_dynamic_3mode.csv`):** Exact $15\times 15$ Slater–Kanamori projection ($U, U', J_H, J'$) into $P_j^\dagger(\mathbf{k})$ (exact $U+2J_H$ trace identity; pure pair-hopping satisfies $V_{12}^{J'}(\mathbf{0},\mathbf{0}) = \frac{J'}{2}(1+\sin^2\theta) > V_{11}^{J'}(\mathbf{0},\mathbf{0}) = \frac{J'}{2}$), exact 3-band Tolmachev–Morel–Anderson matrix pseudopotential $U^*$, 80-dps Arb audit of `arXiv:2607.18757v1` Eq. (A3)–(A4) (catching the $0.292\%$ rounding between printed $3731.90$ and rounded-pole $3722.88$), $\Theta$-even vs $\Theta$-odd mediator sign theorem, and dynamic RPA-screened three-mode Matsubara Eliashberg calculations.

## Repository Layout

| Path | Description |
| --- | --- |
| `proof.md` | Full mathematical proofs, numerical tables, primary-source audit, experimental probe audit, and open questions. |
| `log.md` | Chronological discovery, bug-fix, and verification log. |
| `src/srtio3_multiband.cpp` | Zero-dependency ISO C++17 engine (Modules A–E, deterministic `SplitMix64`, fixed-order reductions). |
| `scripts/prove_theorems.py` | SymPy + 80-dps `python-flint` (Arb) + 80-dps `mpmath` theorem prover writing `data/results_t[1-4].json`. |
| `scripts/build_audit.py` | Primary-source audit builder writing `data/primary_sources_audit.json`. |
| `scripts/build_manifest.py` | Deterministic SHA-256 manifest builder writing `manifest.json`. |
| `verify.py` | Independent verifier (refuses `python3 -O`/`PYTHONOPTIMIZE`, 29 adversarial tamper tests, hygiene/math checks). |
| `verify.sh` | Strict C++17 compile + byte-identical 10/10 rebuild diff + `python3 -B verify.py`. |
| `data/` | Certified JSON/CSV outputs from Python/Arb and C++17. |
| `trace/events.jsonl` | Redacted `pc-trace/1` research tool-call trace. |
| `manifest.json` | SHA-256 manifest of repository files. |
| `check_output.txt` | Captured stdout of `./verify.sh`. |

## Reproduction

Requires Python 3.13 with `python-flint==0.9.0`, `sympy==1.14.0`, `mpmath==1.4.1`, `numpy==2.5.4`, and a C++17 compiler (`g++`).

```bash
./verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O`, compiles `src/srtio3_multiband.cpp` with `-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, asserts byte-identical diffs on all 10 C++17 output files, verifies all symbolic/Arb/mpmath/C++17 checks, verifies `manifest.json` SHA-256 digests, checks balanced math delimiters and zero leaks/bytecode, and runs `29/29` adversarial tamper tests.

## Licensing

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code and verification scripts are licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). No third-party PDFs or `.tex` sources are redistributed.
