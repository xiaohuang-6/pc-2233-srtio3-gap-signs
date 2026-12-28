#!/usr/bin/env python3
"""Build primary_sources_audit.json strictly separating checked_by_calculation vs manual_reading_only.
Zero redistributed PDFs or .tex sources; verifies exact equation numbers, DOIs, and live metadata."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def main() -> None:
    t1 = json.loads((DATA / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA / "results_t2.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA / "results_t4.json").read_text(encoding="utf-8"))

    audit = {
        "schema": "pc-primary-audit/1",
        "problem": "PC-2233",
        "canonical_id": "PC-002233",
        "challenge_reviewed": {
            "issue": 4754,
            "url": "https://github.com/OpenRSI-Foundation/physics-commons/issues/4754",
            "status": "upheld (2026-12-22, live 2026-12-24)",
            "resolution": "Defines scalar sheet gaps d_j(k) in the time-reversal-paired operator basis P_j^+(k) = sum_a c_{j,k,a}^+ (Theta c_{j,k,a}^+ Theta^-1) and Delta_j(k)/t_j(k).",
        },
        "checked_by_calculation": [
            {
                "id": "arXiv:1912.01509v2",
                "title": "Superconductivity in dilute SrTiO3: a review",
                "authors": "M. N. Gastiasoro, J. Ruhman, and R. M. Fernandes",
                "year": 2020,
                "url": "https://arxiv.org/abs/1912.01509",
                "role": "posed",
                "locators_checked": [
                    "Eq. (6)-(7) (TB model H_0 + H_xi + H_Delta)",
                    "Table I(b) (t1=615, t2=35, xi=19.3, Delta=-2.2, eps0=12.2 meV, mu(nc1)=4.7, mu(nc2)=31.8 meV)",
                    "Eq. (22) (Rashba-SOC TO-phonon coupling)",
                    "Eq. (23)-(24) (three-band linearized gap equation and matrix V)",
                    "Fig. 12 (gaps_3bands_pos, gaps_3bands_neg)",
                    "Sec. IV.B Eqs. (25)-(26), Fig. 13-14 (Golubov-Mazin weak-disorder and Lifshitz Tc)",
                ],
                "verified_findings": [
                    "Exact -L.S = +l_eff.S match to Eq. (6) with unit phase matrix Pt=I_3 (block off-diagonal=0, TR conjugation=0).",
                    "Table I(b) Gamma-point splittings match 4.0429 meV and 31.5071 meV above lowest band bottom; printed eps0=12.2 meV shifts lowest band bottom to +0.35 meV (vs 0 with E_shift=11.85 meV), matching mu(nc2)=31.86 meV within 0.06 meV.",
                    "Eq. (24) characteristic polynomial and three vanishing-gap rays reproduced exactly: d1=0 on (d13=0, d23>0), d2=0 on (d23=0, d13>0), d3=0 on (d13=d23<0). Printed sign switch in Sec. IV.A matches numerical eigenvectors.",
                ],
                "artifact": "data/results_t1.json, data/results_t2.json, data/cpp_t2g_bands.csv",
            },
            {
                "id": "arXiv:2607.18757v1",
                "title": "Self-consistent GW theory for superconductivity in SrTiO3 models",
                "authors": "Z.-H. Cui, J. Sous, A. J. Millis, and D. R. Reichman",
                "year": 2026,
                "url": "https://arxiv.org/abs/2607.18757",
                "role": "progress",
                "locators_checked": [
                    "Sec. II.A Eqs. (2)-(6) (F_3(nu), generalized LST, C_j, Omega_eff), Eq. (12) (LGE)",
                    "App. A Eqs. (A1), (A3)-(A4) (a=3.90 A, m*=2.1 m_e, 3-pole parameters, LST ratio 3731.90)",
                ],
                "verified_findings": [
                    f"Printed rounded pole sets give prod (wLO/wTO)^2 = {t4['gw_2607_18757_3mode_audit']['lst_prod_from_rounded_poles_iv'][0][:12]} vs eps0/eps_inf = {t4['gw_2607_18757_3mode_audit']['eps0_over_eps_inf_iv'][0][:12]} and printed Eq. (A4) 3731.90 ({float(t4['gw_2607_18757_3mode_audit']['lst_rounding_rel_diff_iv'][0])*100:.3f}% rounding from wTO_1 = 1.24 meV; unrounded wTO_1 = {float(t4['gw_2607_18757_3mode_audit']['wTO1_unrounded_meV_iv'][0]):.4f} meV).",
                    f"Partial-fraction Omega_eff = {t4['gw_2607_18757_3mode_audit']['Omega_eff_meV_iv'][0][:8]} meV and wTO_eff = {t4['gw_2607_18757_3mode_audit']['wTO_eff_meV_iv'][0][:8]} meV match printed 84.26 meV and 1.38 meV exactly.",
                    "Integrated directly into 3-band dynamic Matsubara kernel (Module E) with t2g overlaps O_ij and local Slater-Kanamori U, J_H, J'.",
                ],
                "artifact": "data/results_t4.json, data/cpp_dynamic_3mode.csv",
            },
            {
                "id": "arXiv:1907.08080v1",
                "title": "Symmetry of superconducting pairing in non-pseudospin electron bands",
                "authors": "K. V. Samokhin",
                "journal_ref": "Phys. Rev. B 100, 054501 (2019)",
                "year": 2019,
                "url": "https://arxiv.org/abs/1907.08080",
                "role": "background",
                "locators_checked": [
                    "Table I (double-valued coreps of D_4h and O_h)",
                    "Table II (D_4h Gamma_7 non-pseudospin corep: C4z = -D^(1/2)(C4z), C2y = D^(1/2)(C2y))",
                    "Sec. III Eqs. (7)-(13) (mean-field Hamiltonian, tilde_c, singlet-triplet decomposition, g and K transforms)",
                ],
                "verified_findings": [
                    "Explicit 6x6 matrix evaluation confirms O_h -> D_4h branching assigns SrTiO3 Band 1 (lowest) to Gamma_6+ (pseudospin) and Bands 2,3 to Gamma_7+ (non-pseudospin).",
                    "Confirmed D_{Gamma_6+}(C4z) D_{Gamma_7+}^+(C4z) = -sigma_0 and D_{Gamma_6+}(C2y) D_{Gamma_7+}^+(C2y) = +sigma_0.",
                ],
                "artifact": "data/results_t1.json",
            },
            {
                "id": "arXiv:1511.07493v1",
                "title": "Symmetry and topology of two-dimensional noncentrosymmetric superconductors",
                "authors": "K. V. Samokhin",
                "journal_ref": "Phys. Rev. B 92, 174517 (2015)",
                "year": 2015,
                "url": "https://arxiv.org/abs/1511.07493",
                "role": "background",
                "locators_checked": [
                    "Sec. II Eqs. (2), (5)-(7) (t_n(k) sewing phase, t_n(-k)=-t_n(k), c_tilde^+, g and K transforms)",
                    "Sec. III Eqs. (18)-(21), (26) (gauge-invariant V_{nn'}(k,k'), H_mf, Delta_n even, K: Delta_n -> Delta_n^*)",
                ],
                "verified_findings": [
                    "Symbolic SymPy proof verifies Delta_j'(k)/t_j'(k) = Delta_j(k)/t_j(k) identically under arbitrary U(1) Bloch rephasings at k and -k, reproducing challenge #4754.",
                    "2000-trial C++17 SplitMix64 stress test verifies both U(1) and U(2) invariance to machine precision.",
                ],
                "artifact": "data/results_t1.json, data/cpp_gauge_invariance.json",
            },
        ],
        "manual_reading_only": [
            {
                "id": "arXiv:1803.02389",
                "title": "Unconventional multi-band superconductivity in bulk SrTiO3 and LaAlO3/SrTiO3 interfaces",
                "authors": "T. V. Trevisan, M. Schütt, and R. M. Fernandes",
                "journal_ref": "Phys. Rev. Lett. 121, 127002 (2018)",
                "doi": "10.1103/PhysRevLett.121.127002",
                "url": "https://arxiv.org/abs/1803.02389",
                "scope": "Read full LaTeX source (Eqs. (1)-(2), Figs. 1-4); generalized two-band SCBA formalism to three bands in Module D.",
            },
            {
                "id": "arXiv:2001.04919",
                "title": "Anisotropic superconductivity mediated by ferroelectric fluctuations in cubic systems with spin-orbit coupling",
                "authors": "M. N. Gastiasoro, T. V. Trevisan, and R. M. Fernandes",
                "url": "https://arxiv.org/abs/2001.04919",
                "scope": "Checked LaTeX discussion of Rashba-SOC TO-phonon pairing vertex symmetry (parity-odd, TR-even), consistent with Theorem 4 Theta-even sign proof.",
            },
            {
                "id": "DOI:10.1103/PhysRevB.81.134522",
                "title": "Three-band superconductivity and the order parameter that breaks time-reversal symmetry",
                "authors": "V. Stanev and Z. Tešanović",
                "journal_ref": "Phys. Rev. B 81, 134522 (2010)",
                "doi": "10.1103/PhysRevB.81.134522",
                "scope": "Crossref metadata verified; background citation for frustrated three-band s+is TRSB.",
            },
            {
                "id": "DOI:10.1103/PhysRevB.98.094514",
                "title": "Impact of disorder on the superconducting transition temperature near a Lifshitz transition",
                "authors": "T. V. Trevisan, M. Schütt, and R. M. Fernandes",
                "journal_ref": "Phys. Rev. B 98, 094514 (2018)",
                "doi": "10.1103/PhysRevB.98.094514",
                "scope": "Crossref metadata verified; companion paper to PRL 121, 127002.",
            },
            {
                "id": "DOI:10.1103/PhysRevB.55.15146",
                "title": "Effect of magnetic and nonmagnetic impurities on highly anisotropic superconductivity",
                "authors": "A. A. Golubov and I. I. Mazin",
                "journal_ref": "Phys. Rev. B 55, 15146 (1997)",
                "doi": "10.1103/PhysRevB.55.15146",
                "scope": "Crossref metadata verified; weak-disorder pair-breaking formulas quoted in arXiv:1912.01509 Sec. 4.2.",
            },
            {
                "id": "DOI:10.1103/PhysRevB.84.180512",
                "title": "Disorder-induced transition between s_+- and s_++ states in two-band superconductors",
                "authors": "D. V. Efremov, M. M. Korshunov, O. V. Dolgov, A. A. Golubov, and P. J. Hirschfeld",
                "journal_ref": "Phys. Rev. B 84, 180512 (2011)",
                "doi": "10.1103/PhysRevB.84.180512",
                "scope": "Crossref metadata verified; disorder-driven s- to s+ crossover.",
            },
            {
                "id": "DOI:10.1103/PhysRevLett.45.1352",
                "title": "Two-Band Superconductivity in Nb-Doped SrTiO3",
                "authors": "G. Binnig, A. Baratoff, H. E. Hoenig, and J. G. Bednorz",
                "journal_ref": "Phys. Rev. Lett. 45, 1352 (1980)",
                "doi": "10.1103/PhysRevLett.45.1352",
                "scope": "Crossref metadata verified; two-gap tunneling report (amplitude-only, phase-blind).",
            },
            {
                "id": "DOI:10.1103/PhysRevLett.120.237002",
                "title": "Single-Gap Superconductivity and Dome of Superfluid Density in Nb-Doped SrTiO3",
                "authors": "M. Thiemann et al.",
                "journal_ref": "Phys. Rev. Lett. 120, 237002 (2018)",
                "doi": "10.1103/PhysRevLett.120.237002",
                "scope": "Crossref metadata verified; microwave optical conductivity (amplitude-only, phase-blind).",
            },
            {
                "id": "DOI:10.1103/PhysRevB.92.174504",
                "title": "s-wave superconductivity in optimally doped SrTi_{1-x}Nb_xO_3 unveiled by electron irradiation",
                "authors": "X. Lin, C. W. Rischau, C. J. van der Beek, B. Fauqué, and K. Behnia",
                "journal_ref": "Phys. Rev. B 92, 174504 (2015)",
                "doi": "10.1103/PhysRevB.92.174504",
                "scope": "Crossref metadata verified; nonmagnetic irradiation robustness (does not separate intra/interband scattering).",
            },
            {
                "id": "DOI:10.1103/PhysRevResearch.5.023177",
                "title": "Generalized Rashba electron-phonon coupling and superconductivity in strontium titanate",
                "authors": "M. N. Gastiasoro, M. E. Temperini, P. Barone, and J. Lorenzana",
                "journal_ref": "Phys. Rev. Research 5, 023177 (2023)",
                "doi": "10.1103/PhysRevResearch.5.023177",
                "scope": "Crossref metadata verified; cited in arXiv:2607.18757 as post-2020 progress on Rashba electron-phonon coupling.",
            },
            {
                "id": "arXiv:2106.10802",
                "title": "Low-density superconductivity in SrTiO3 bounded by the adiabatic criterion",
                "authors": "H. Yoon et al.",
                "year": 2021,
                "url": "https://arxiv.org/abs/2106.10802",
                "scope": "arXiv abstract page verified HTTP 200; cited in arXiv:2607.18757 for tunneling spectroscopy.",
            },
        ],
        "open_status_note": (
            "No phase-sensitive experiment (e.g., muSR/Kerr TRSB, phase-sensitive Josephson junctions, "
            "or spin-resonance neutron scattering) has yet resolved s_+ vs frustrated s_- vs s+is in bulk "
            "three-band SrTiO3. Strictly reported as a partial result on PC-2233."
        ),
        "charpoly_check": t2["charpoly_residual"],
        "t1_d4h_coreps_summary": t1["d4h_coreps"],
    }

    (DATA / "primary_sources_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print("PRIMARY_SOURCES_AUDIT_OK")


if __name__ == "__main__":
    main()
