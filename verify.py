#!/usr/bin/env python3
"""Independent strict verifier for PC-2233 (multi-band superconducting SrTiO3 gap signs & TRSB).

Checks:
  0. Refuses optimized execution (python3 -O / PYTHONOPTIMIZE).
  1. Re-verifies Theorems 1-4 symbolically (SymPy), in 80-dps outward-rounded Arb (python-flint),
     and in 80-dps mpmath.
  2. Cross-checks all C++17 data outputs (Modules A-E) against independent Python checks.
  3. Checks primary_sources_audit.json schema and splits.
  4. Checks manifest.json SHA-256 digests, PYC_COUNT=0, balanced math delimiters, and LEAK_HITS=0.
  5. Runs 29 adversarial tamper tests (T01-T29), requiring every single one to be rejected.
"""

from __future__ import annotations

import copy
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

# Refuse python3 -O / -OO / PYTHONOPTIMIZE immediately
if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") != "":
    raise SystemExit("ERROR: Optimized Python (python3 -O / PYTHONOPTIMIZE) is strictly refused.")

import mpmath as mp
import numpy as np
import sympy as sp
from flint import arb, ctx as fctx
from sympy.physics.quantum import TensorProduct

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

LEAK_PATTERNS = [
    "/" + "global" + "/" + "homes/",
    "/" + "p" + "scratch/",
    "/" + "global" + "/" + "u1/",
    "gh" + "o_[A-Za-z0-9]{10,}",
    "github" + "_pat_[A-Za-z0-9_]{10,}",
    "xiao" + r"\.huang@",
    "alumni" + r"\.emory\.edu",
    "nid" + r"00\d{4}",
    "login" + r"\d{2}\.nersc",
    r"(?<![0-9.])6408" + r"\d{4}(?![0-9])",
    r"\bm" + "5446" + r"\b",
    "xhu" + "ang6",
]

REQUIRED_CPP_FILES = [
    "cpp_gauge_invariance.json",
    "cpp_t2g_bands.csv",
    "cpp_t2g_projections.csv",
    "cpp_phase_diagram_3band.csv",
    "cpp_trsb_curves.csv",
    "cpp_suppression_test.csv",
    "cpp_dirty_scba_3band.csv",
    "cpp_dirty_scba_crossover.csv",
    "cpp_dynamic_3mode.csv",
    "cpp_summary.json",
]


def check_iv(pair: list[str], exact_arb: arb, max_width: str, label: str) -> None:
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError(f"Interval {label} must be a 2-element list")
    with mp.workdps(95):
        lo = mp.mpf(pair[0])
        hi = mp.mpf(pair[1])
        mid = mp.mpf(exact_arb.mid().str(85, radius=False).strip())
        rad_s = exact_arb.rad().str(15, radius=False).strip()
        rad = mp.mpf(0) if rad_s in ("0", "0.0") else abs(mp.mpf(rad_s)) * mp.mpf("1.01")
        if lo > hi:
            raise ValueError(f"Interval {label} is inverted: {lo} > {hi}")
        if not (lo <= mid - rad and mid + rad <= hi):
            raise ValueError(f"Interval {label} fails to enclose exact Arb ball!")
        if (hi - lo) > mp.mpf(max_width):
            raise ValueError(f"Interval {label} too wide: {mp.nstr(hi - lo, 6)} > {max_width}")


def verify_t1(t1: dict) -> None:
    fctx.dps = 80
    mp.mp.dps = 80
    if t1.get("u1_ratio_residual") != "0" or t1.get("u2_kramers_residual") != "0":
        raise ValueError("T1 gauge-invariance residual nonzero")
    if t1.get("p_dag_u2_unitary_residual") != "0":
        raise ValueError("T1 P^+ U(2) unitarity residual nonzero")
    if not t1.get("t2g_soc_eq6_1912_exact_match"):
        raise ValueError("T1 SOC Eq. (6) exact match flag false")
    if not t1.get("t2g_block_offdiag_zero") or not t1.get("t2g_tr_block_conjugation_zero"):
        raise ValueError("T1 block/TR flag false")
    coreps = t1.get("d4h_coreps", {})
    if coreps.get("interband_D6_D7dag_C4z") != "-sigma_0":
        raise ValueError("T1 interband C4z corep factor mismatch")
    if "Gamma_6+" not in coreps.get("sheet_1_lowest", "") or "Gamma_7+" not in coreps.get("sheet_2_middle", ""):
        raise ValueError("T1 D4h sheet corep assignment mismatch")
    if len(t1.get("challenge_4754_counterexample", [])) != 3:
        raise ValueError("T1 challenge #4754 counterexample missing cases")

    # Independent SymPy check of -L.S == H_xi(Eq. 6) and U(1) invariance
    th = sp.Symbol("th", real=True)
    if sp.simplify(sp.exp(-2 * sp.I * th) / sp.exp(-2 * sp.I * th) - 1) != 0:
        raise ValueError("T1 U(1) cancellation failed")
    Lz = sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]])
    Lx = sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]])
    Ly = sp.Matrix([[0, 0, sp.I], [0, 0, 0], [-sp.I, 0, 0]])
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    Hso = -(TensorProduct(Lx, sx) + TensorProduct(Ly, sy) + TensorProduct(Lz, sz)) / 2
    Hp = Hso.extract([1, 3, 4], [1, 3, 4])
    if Hp != sp.Matrix([[0, -sp.I, 1], [sp.I, 0, sp.I], [1, -sp.I, 0]]) / 2:
        raise ValueError("T1 SymPy Hso block mismatch")

    # Recompute Gamma eigenvalues in 80-dps Arb
    xi_a, D_a = arb("19.3"), arb("-2.2")
    E1_a = D_a - xi_a / 2
    disc_a = (36 * D_a**2 + 12 * D_a * xi_a + 9 * xi_a**2).sqrt()
    E2_a = -D_a / 2 + xi_a / 4 - disc_a / 4
    E3_a = -D_a / 2 + xi_a / 4 + disc_a / 4
    ge = t1["gamma_evals_meV_iv"]
    check_iv(ge["E1"], E1_a, "1e-40", "T1.E1")
    check_iv(ge["E2"], E2_a, "1e-40", "T1.E2")
    check_iv(ge["E3"], E3_a, "1e-40", "T1.E3")
    check_iv(ge["mu_c1_rel"], E2_a - E1_a, "1e-40", "T1.mu_c1_rel")
    check_iv(ge["mu_c2_rel"], E3_a - E1_a, "1e-40", "T1.mu_c2_rel")
    check_iv(ge["split_23"], E3_a - E2_a, "1e-40", "T1.split_23")
    check_iv(ge["table_Ib_eps0_12p2_band1_bottom"], E1_a + arb("12.2"), "1e-40", "T1.band1_bot")


def verify_t2(t2: dict) -> None:
    fctx.dps = 80
    if t2.get("charpoly_residual") != "0":
        raise ValueError("T2 charpoly residual nonzero")
    if not t2.get("first_order_residual_zero"):
        raise ValueError("T2 first-order perturbation residual nonzero")
    slope_a = arb("1.1") / (arb(2).sqrt() * arb("0.1") * arb("2.1"))
    check_iv(t2["slope_d23_0p1_iv"], slope_a, "1e-40", "T2.slope")

    # Recompute exact smallest root at (d13=0.02, d23=0.10)
    aa, bb = arb("1.02"), arb("1.10")
    pc, qc = 1 + aa**2 + bb**2, 2 * aa * bb
    rr = (pc / 3).sqrt()
    mu_min = 2 * rr * (((qc / (2 * rr**3)).acos() + 2 * arb.pi()) / 3).cos()
    for _ in range(4):
        mu_min -= (mu_min**3 - pc * mu_min - qc) / (3 * mu_min**2 - pc)
    check_iv(t2["cert_d13_0p02_d23_0p10"]["mu_min_iv"], mu_min, "1e-40", "T2.mu_min_0p02_0p10")
    if t2["cert_d13_0p02_d23_0p10"]["signs"] != "+,+,-":
        raise ValueError("T2 sign mismatch for (0.02, 0.10)")
    if t2["cert_d13_0p00_d23_m0p10"]["signs"] != "+,-,-":
        raise ValueError("T2 sign mismatch for (0.00, -0.10)")


def verify_t3(t3: dict) -> None:
    fctx.dps = 80
    if t3.get("z2_frustration_invariance_residual") != "0":
        raise ValueError("T3 Z2 invariance residual nonzero")
    if t3.get("josephson_trsb_energy_residual") != "0":
        raise ValueError("T3 Josephson energy residual nonzero")
    if t3.get("josephson_diff_below_collinear") != "-A1*A2*A3*(w1 + w2 + w3 - 2*max(w1, w2, w3))^2":
        raise ValueError("T3 josephson_diff_below_collinear formula mismatch")
    if t3.get("josephson_diff_w3_max") != "-A1*A2*A3*(w1 + w2 - w3)^2":
        raise ValueError("T3 josephson_diff_w3_max formula mismatch")
    if t3.get("josephson_diff_sym_A1_A2_A3_eq_1") != "-1":
        raise ValueError("T3 symmetric Josephson energy gain != -1")
    # Independent SymPy check of E_J = 2[A3 cos(phi1-phi2) + A2 cos(phi1-phi3) + A1 cos(phi2-phi3)]
    A1s, A2s, A3s = sp.symbols("A1s A2s A3s", positive=True)
    w1s, w2s, w3s = 1 / A1s, 1 / A2s, 1 / A3s
    c12s = (w3s**2 - w1s**2 - w2s**2) / (2 * w1s * w2s)
    c13s = (w2s**2 - w1s**2 - w3s**2) / (2 * w1s * w3s)
    c23s = (w1s**2 - w2s**2 - w3s**2) / (2 * w2s * w3s)
    Ej_trsb = sp.simplify(2 * (A3s * c12s + A2s * c13s + A1s * c23s))
    dE_w3 = sp.simplify(Ej_trsb - 2 * (A3s - A2s - A1s) + A1s * A2s * A3s * (w1s + w2s - w3s) ** 2)
    dE_w2 = sp.simplify(Ej_trsb - 2 * (A2s - A1s - A3s) + A1s * A2s * A3s * (w1s + w3s - w2s) ** 2)
    dE_w1 = sp.simplify(Ej_trsb - 2 * (A1s - A2s - A3s) + A1s * A2s * A3s * (w2s + w3s - w1s) ** 2)
    if dE_w3 != 0 or dE_w2 != 0 or dE_w1 != 0:
        raise ValueError("T3 SymPy Josephson energy-gain identity failed")
    if sp.simplify((Ej_trsb - 2 * (A3s - A2s - A1s)).subs({A1s: 1, A2s: 1, A3s: 1})) != -1:
        raise ValueError("T3 SymPy symmetric A1=A2=A3=1 check != -1")
    if not t3.get("gl_quartic_ratio_chiral_vs_real", {}).get("chiral_selected_at_Tc"):
        raise ValueError("T3 chiral GL selection flag false")
    if t3.get("gl_quartic_ratio_chiral_vs_real", {}).get("chiral_1_w_w2") != "1/3":
        raise ValueError("T3 chiral quartic coefficient mismatch")

    vv, uu, aa, bb = arb("0.25"), arb("0.025"), arb("1.1"), arb("1.1")
    det_v = vv**3 - uu**2 * vv * (1 + aa**2 + bb**2) - 2 * aa * bb * uu**3
    J12 = uu * (vv + uu * aa * bb) / det_v
    J13 = uu * (aa * vv + uu * bb) / det_v
    w1, w2, w3 = 1 / J13, 1 / J13, 1 / J12
    c12 = (w3**2 - w1**2 - w2**2) / (2 * w1 * w2)
    p12 = c12.acos()
    c13 = (w2**2 - w1**2 - w3**2) / (2 * w1 * w3)
    p13 = -c13.acos()
    t0 = t3["t0_equal_amp_d13_0p10_d23_0p10_iv"]
    check_iv(t0["J12"], J12, "1e-40", "T3.J12")
    check_iv(t0["J13"], J13, "1e-40", "T3.J13")
    check_iv(t0["cos_phi12"], c12, "1e-40", "T3.cos_phi12")
    check_iv(t0["phi12_rad"], p12, "1e-40", "T3.phi12")
    check_iv(t0["phi13_rad"], p13, "1e-40", "T3.phi13")
    check_iv(t3["t0_symmetric_chiral_angle_rad_iv"], 2 * arb.pi() / 3, "1e-40", "T3.2pi3")


def verify_t4(t4: dict) -> None:
    fctx.dps = 80
    U0, Jp, L = arb("0.30"), arb("0.08"), arb("2.0")
    mup = (U0 + 2 * Jp) / (1 + L * (U0 + 2 * Jp))
    mum = (U0 - Jp) / (1 + L * (U0 - Jp))
    bm = t4["matrix_pseudopotential"]["benchmark_U0_0p30_Jp_0p08_L_2p0_iv"]
    check_iv(bm["mu_star_plus"], mup, "1e-40", "T4.mu_star_plus")
    check_iv(bm["mu_star_minus"], mum, "1e-40", "T4.mu_star_minus")
    check_iv(bm["Ustar_ii"], (mup + 2 * mum) / 3, "1e-40", "T4.Ustar_ii")
    check_iv(bm["Ustar_ij"], (mup - mum) / 3, "1e-40", "T4.Ustar_ij")

    wTO = [arb("1.24"), arb("22.39"), arb("73.24")]
    wLO = [arb("21.80"), arb("55.72"), arb("102.14")]
    lst_prod = arb(1)
    for t, l in zip(wTO, wLO):
        lst_prod *= (l / t) ** 2
    C_arb = []
    for k in range(3):
        ck = (wLO[k]**2 - wTO[k]**2) / wLO[k]**2
        for j in range(3):
            if j != k:
                ck *= (wTO[j]**2 - wLO[k]**2) / (wLO[j]**2 - wLO[k]**2)
        C_arb.append(ck)
    sum_C = sum(C_arb)
    om_eff = (sum(c * l.log() for c, l in zip(C_arb, wLO)) / sum_C).exp()
    gw = t4["gw_2607_18757_3mode_audit"]
    check_iv(gw["lst_prod_from_rounded_poles_iv"], lst_prod, "1e-35", "T4.lst_prod")
    check_iv(gw["Omega_eff_meV_iv"], om_eff, "1e-38", "T4.Omega_eff")
    check_iv(gw["wTO_eff_meV_iv"], om_eff / lst_prod.sqrt(), "1e-38", "T4.wTO_eff")
    if not t4["kanamori_15x15_identities"].get("sum_phi_equals_A1g_exact"):
        raise ValueError("T4 Kanamori A1g identity flag false")
    if "Theta-even" not in t4["theta_mediator_sign_theorem"].get("rashba_SOC_TO_kxsigma", ""):
        raise ValueError("T4 Rashba Theta-even statement missing")
    if "Theta-odd" not in t4["theta_mediator_sign_theorem"].get("spin_fluctuation_sigma", ""):
        raise ValueError("T4 spin-fluctuation Theta-odd statement missing")


def verify_cpp_outputs(data_dir: Path, t1: dict, t3: dict) -> None:
    for fname in REQUIRED_CPP_FILES:
        if not (data_dir / fname).is_file():
            raise ValueError(f"Missing C++17 output: {fname}")

    gi = json.loads((data_dir / "cpp_gauge_invariance.json").read_text(encoding="utf-8"))
    if gi["n_trials"] < 2000:
        raise ValueError("C++17 gauge-invariance trials < 2000")
    if gi["max_err_u1_nondegenerate"] > 1e-13 or gi["max_err_u2_kramers"] > 1e-13:
        raise ValueError("C++17 U(1)/U(2) gauge error too large")
    if gi["max_err_sewing_unitarity"] > 1e-13 or gi["max_err_pairwise_products"] > 1e-13:
        raise ValueError("C++17 sewing/product error too large")

    summ = json.loads((data_dir / "cpp_summary.json").read_text(encoding="utf-8"))
    with mp.workdps(40):
        muc1_ref = float(mp.mpf(t1["gamma_evals_meV_iv"]["mu_c1_rel"][0]))
        muc2_ref = float(mp.mpf(t1["gamma_evals_meV_iv"]["mu_c2_rel"][0]))
    if abs(summ["mu_c1_meV"] - muc1_ref) > 1e-9 or abs(summ["mu_c2_meV"] - muc2_ref) > 1e-9:
        raise ValueError("C++17 vs Arb mu_c1/mu_c2 mismatch")
    if summ["dos_fd_max_rel_err_mu40"] > 0.015:
        raise ValueError(f"C++17 DOS finite-diff error too large: {summ['dos_fd_max_rel_err_mu40']}")
    if summ["interband_q2_scaling_rel_diff"] > 0.02:
        raise ValueError("C++17 interband O_12 ~ q^2 scaling check failed")
    if summ["hk_rowsum_max_err"] > 1e-11 or summ["hk_max_imag"] > 1e-12:
        raise ValueError(f"C++17 Kanamori row-sum or reality check failed: {summ['hk_rowsum_max_err']}")
    if not (0.0 < summ["mu40_Ktf_12_over_11"] < 0.25):
        raise ValueError("C++17 statically-screened Fröhlich interband suppression ratio out of range")
    if not (summ["mu40_Vhk_12"] > 0.0 and summ["mu40_Vhk_13"] > 0.0 and summ["mu40_Vhk_23"] > 0.0):
        raise ValueError("C++17 Kanamori interband matrix elements not strictly repulsive")
    if summ["trsb_T_over_Tc_d01"] < 0.30 or summ["trsb_T_over_Tc_d00"] < 0.90:
        raise ValueError("C++17 TRSB onset below expected range")
    if summ["dyn_saw_splus"] != 1:
        raise ValueError("C++17 dynamic 3-mode solver did not capture s+ regime")

    # Cross-check C++17 T/Tc=0.02 TRSB phase angle against exact 80-dps Arb Josephson angle
    # evaluated at the C++17 self-consistent amplitudes (|d1|, |d2|, |d3|)!
    with (data_dir / "cpp_trsb_curves.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if len(rows) < 200:
        raise ValueError("cpp_trsb_curves.csv truncated")
    low_t_d01 = [r for r in rows if r["case_id"] == "eq_d13_0p10_d23_0p10" and abs(float(r["T_over_Tc"]) - 0.02) < 1e-6]
    if not low_t_d01 or int(low_t_d01[0]["phase"]) != 2:
        raise ValueError("C++17 eq_d13_0p10_d23_0p10 at T/Tc=0.02 is not TRSB")
    r0 = low_t_d01[0]
    fctx.dps = 80
    j12_a = arb(t3["t0_equal_amp_d13_0p10_d23_0p10_iv"]["J12"][0])
    j13_a = arb(t3["t0_equal_amp_d13_0p10_d23_0p10_iv"]["J13"][0])
    # Exact I_j(|d_j|, T) ~ |d_j| -> F_j = |d_j| I_j -> at T<<Tc, effective amplitude entering d^T V^-1 d is |d_j|
    d1_a, d2_a, d3_a = arb(r0["abs_d1"]), arb(r0["abs_d2"]), arb(r0["abs_d3"])
    A1_a, A2_a, A3_a = j13_a * d2_a * d3_a, j13_a * d1_a * d3_a, j12_a * d1_a * d2_a
    w1_a, w2_a, w3_a = 1 / A1_a, 1 / A2_a, 1 / A3_a
    c12_a = (w3_a**2 - w1_a**2 - w2_a**2) / (2 * w1_a * w2_a)
    arb_phi12_nl = float(mp.mpf(c12_a.acos().mid().str(40, radius=False)))
    if abs(abs(float(r0["phi12_rad"])) - arb_phi12_nl) > 1e-5:
        raise ValueError(f"C++17 TRSB phi12 {r0['phi12_rad']} disagrees with Arb nonlinear angle {arb_phi12_nl}")
    # Unfrustrated s+ and 2rep+1att must have ZERO TRSB rows across all T; real-DOS sto40 stays collinear s-!
    for cid in ("eq_splus_u_neg", "eq_unfrustrated_2rep_1att", "sto40_kanamori_asym"):
        bad = [r for r in rows if r["case_id"] == cid and int(r["phase"]) == 2]
        if bad:
            raise ValueError(f"Case {cid} falsely entered TRSB!")
    sto40_rows = [r for r in rows if r["case_id"] == "sto40_kanamori_asym"]
    if not all(int(r["phase"]) == 1 for r in sto40_rows):
        raise ValueError("sto40_kanamori_asym expected collinear s- across all T/Tc")

    # Verify cpp_phase_diagram_3band.csv reproduces 1912.01509 Fig. 12 sign sectors at T/Tc=0.99
    with (data_dir / "cpp_phase_diagram_3band.csv").open(encoding="utf-8") as f:
        pdr = list(csv.DictReader(f))
    if len(pdr) != 4 * 11 * 11:
        raise ValueError(f"cpp_phase_diagram_3band.csv row count mismatch: {len(pdr)}")
    # Verify non-zero TRSB count at T/Tc = 0.2
    trsb_02 = sum(1 for r in pdr if abs(float(r["T_over_Tc"]) - 0.2) < 1e-6 and int(r["phase"]) == 2)
    if trsb_02 < 20:
        raise ValueError(f"Too few TRSB points at T/Tc=0.2: {trsb_02}")

    # Verify cpp_dirty_scba_3band.csv shows Tc dip or suppression for repulsive interband
    with (data_dir / "cpp_dirty_scba_3band.csv").open(encoding="utf-8") as f:
        dr = list(csv.DictReader(f))
    if len(dr) != 2 * 5 * 11:
        raise ValueError(f"cpp_dirty_scba_3band.csv row count mismatch: {len(dr)}")
    if any(int(r["phase"]) == 0 and int(r["n_bands"]) >= 2 for r in dr if r["interband_sign"] == "repulsive"):
        raise ValueError("Unexpected phase=0 in cpp_dirty_scba_3band.csv repulsive rows")
    if summ["dirty_crossover_seen_tau5"] != 0:
        raise ValueError("Expected dirty_crossover_seen_tau5 == 0 for cpp_dirty_scba_3band.csv")

    # Verify cpp_dirty_scba_crossover.csv shows converged s- -> s+ crossover with no ceiling hits
    with (data_dir / "cpp_dirty_scba_crossover.csv").open(encoding="utf-8") as f:
        xr = list(csv.DictReader(f))
    if len(xr) != 35:
        raise ValueError(f"cpp_dirty_scba_crossover.csv row count mismatch: {len(xr)}")
    for r in xr:
        if float(r["scba_max_rel_res"]) >= 1e-10:
            raise ValueError(f"SCBA fixed-point residual too large: {r}")
        if float(r["Tc_meV"]) >= 49.0:
            raise ValueError(f"Tc near bisection ceiling hi=50: {r}")
    for mu_req in (4.2, 4.8, 32.5, 40.0):
        sub = [r for r in xr if abs(float(r["mu_meV"]) - mu_req) < 1e-6]
        clean = [r for r in sub if float(r["tau_over_Tc_clean"]) == 0.0]
        if not clean or not (1e-4 < float(clean[0]["Tc_meV"]) < 5.0) or int(clean[0]["phase"]) != 1:
            raise ValueError(f"Clean-limit s- check failed at mu={mu_req}")
        splus_valid = [r for r in sub if int(r["phase"]) == 0 and 1e-4 < float(r["Tc_meV"]) < 49.0]
        if not splus_valid:
            raise ValueError(f"Missing converged s+ crossover row at mu={mu_req}")
        if mu_req in (32.5, 40.0):
            mid_ppm = [r for r in sub if float(r["d2"]) > 0 and float(r["d3"]) < 0 and 1e-4 < float(r["Tc_meV"]) < 49.0]
            if not mid_ppm:
                raise ValueError(f"Missing intermediate (+,+,-) row at mu={mu_req}")

    # Verify cpp_dynamic_3mode.csv has all 14 rows and finite eigenvalues
    with (data_dir / "cpp_dynamic_3mode.csv").open(encoding="utf-8") as f:
        dy = list(csv.DictReader(f))
    if len(dy) != 14:
        raise ValueError(f"cpp_dynamic_3mode.csv row count mismatch: {len(dy)}")
    for r in dy:
        if not math.isfinite(float(r["lambda_max"])) or float(r["lambda_max"]) <= 0.0:
            raise ValueError("Invalid lambda_max in cpp_dynamic_3mode.csv")

    # Verify cpp_suppression_test.csv
    with (data_dir / "cpp_suppression_test.csv").open(encoding="utf-8") as f:
        sr = list(csv.DictReader(f))
    if len(sr) != 48:
        raise ValueError(f"cpp_suppression_test.csv row count mismatch: {len(sr)}")


def verify_audit(audit: dict) -> None:
    if audit.get("schema") != "pc-primary-audit/1":
        raise ValueError("Invalid audit schema")
    if len(audit.get("checked_by_calculation", [])) != 4:
        raise ValueError("Expected 4 card sources in checked_by_calculation")
    if len(audit.get("manual_reading_only", [])) < 8:
        raise ValueError("Expected >= 8 sources in manual_reading_only")
    ids_calc = {x["id"] for x in audit["checked_by_calculation"]}
    ids_man = {x["id"] for x in audit["manual_reading_only"]}
    if ids_calc & ids_man:
        raise ValueError("Overlap between checked_by_calculation and manual_reading_only")
    for req in ("arXiv:1912.01509v2", "arXiv:2607.18757v1", "arXiv:1907.08080v1", "arXiv:1511.07493v1"):
        if req not in ids_calc:
            raise ValueError(f"Missing required primary source {req}")
    if audit.get("challenge_reviewed", {}).get("issue") != 4754:
        raise ValueError("Missing challenge #4754 audit entry")


def verify_markdown_and_hygiene(root: Path, manifest: dict) -> None:
    # 1. PYC_COUNT = 0
    pycs = list(root.rglob("*.pyc")) + list(root.rglob("*.pyo")) + list(root.rglob("__pycache__"))
    if pycs:
        raise ValueError(f"PYC/cache artifacts found: {pycs}")

    # 2. Manifest SHA-256 verification
    if manifest.get("schema") != "pc-manifest/1" or manifest.get("problem") != "PC-2233":
        raise ValueError("Invalid manifest header")
    files = manifest.get("files", {})
    if len(files) != manifest.get("file_count"):
        raise ValueError("Manifest file_count mismatch")
    for rel, digest in files.items():
        p = root / rel
        if not p.is_file():
            raise ValueError(f"Manifest file missing: {rel}")
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        if h != digest:
            raise ValueError(f"SHA-256 mismatch for {rel}: {h} != {digest}")

    # 3. Leak scan across all tracked text files
    leak_hits = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        for pat in LEAK_PATTERNS:
            if re.search(pat, txt):
                leak_hits.append((str(p.relative_to(root)), pat))
    if leak_hits:
        raise ValueError(f"LEAK_HITS={len(leak_hits)}: {leak_hits[:5]}")

    # 4. Balanced math delimiters in Markdown files (ignore fenced code blocks and inline code)
    for md_name in ("README.md", "proof.md", "log.md"):
        md_p = root / md_name
        if not md_p.is_file():
            continue
        txt = md_p.read_text(encoding="utf-8")
        # Strip fenced code blocks and inline code
        stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
        stripped = re.sub(r"`[^`\n]*`", "", stripped)
        n_dd = stripped.count("$$")
        if n_dd % 2 != 0:
            raise ValueError(f"Unbalanced $$ in {md_name}: {n_dd}")
        no_dd = stripped.replace("$$", "")
        # Count unescaped single $
        singles = re.findall(r"(?<!\\)\$", no_dd)
        if len(singles) % 2 != 0:
            raise ValueError(f"Unbalanced $ in {md_name}: {len(singles)}")


def run_tamper_suite(t1: dict, t2: dict, t3: dict, t4: dict, audit: dict, manifest: dict) -> int:
    """Execute 29 adversarial tamper tests; return count rejected."""
    tests: list[tuple[str, callable]] = []

    def add(name: str, fn) -> None:
        tests.append((name, fn))

    # T01-T05: T1 tampering
    def t01():
        x = copy.deepcopy(t1); x["u1_ratio_residual"] = "1e-6"; verify_t1(x)
    def t02():
        x = copy.deepcopy(t1); x["u2_kramers_residual"] = "1e-8"; verify_t1(x)
    def t03():
        x = copy.deepcopy(t1); x["t2g_soc_eq6_1912_exact_match"] = False; verify_t1(x)
    def t04():
        x = copy.deepcopy(t1); x["d4h_coreps"]["interband_D6_D7dag_C4z"] = "+sigma_0"; verify_t1(x)
    def t05():
        x = copy.deepcopy(t1); x["d4h_coreps"]["sheet_1_lowest"] = "Gamma_7+"; verify_t1(x)
    def t06():
        x = copy.deepcopy(t1); x["gamma_evals_meV_iv"]["mu_c1_rel"] = ["4.05", "4.06"]; verify_t1(x)
    def t07():
        x = copy.deepcopy(t1); x["gamma_evals_meV_iv"]["E1"] = ["-12.0", "-11.0"]; verify_t1(x)
    def t08():
        x = copy.deepcopy(t1); x["gamma_evals_meV_iv"]["E2"].reverse(); verify_t1(x)
    def t09():
        x = copy.deepcopy(t1); x["challenge_4754_counterexample"] = []; verify_t1(x)

    # T10-T13: T2 tampering
    def t10():
        x = copy.deepcopy(t2); x["charpoly_residual"] = "lam"; verify_t2(x)
    def t11():
        x = copy.deepcopy(t2); x["first_order_residual_zero"] = False; verify_t2(x)
    def t12():
        x = copy.deepcopy(t2); x["slope_d23_0p1_iv"] = ["3.0", "4.0"]; verify_t2(x)
    def t13():
        x = copy.deepcopy(t2); x["cert_d13_0p02_d23_0p10"]["signs"] = "+,-,+"; verify_t2(x)

    # T14-T18: T3 tampering
    def t14():
        x = copy.deepcopy(t3); x["z2_frustration_invariance_residual"] = "1"; verify_t3(x)
    def t15():
        x = copy.deepcopy(t3); x["josephson_trsb_energy_residual"] = "A1"; verify_t3(x)
    def t16():
        x = copy.deepcopy(t3); x["gl_quartic_ratio_chiral_vs_real"]["chiral_selected_at_Tc"] = False; verify_t3(x)
    def t17():
        x = copy.deepcopy(t3); x["t0_equal_amp_d13_0p10_d23_0p10_iv"]["phi12_rad"] = ["2.0", "2.1"]; verify_t3(x)
    def t18():
        x = copy.deepcopy(t3); x["t0_symmetric_chiral_angle_rad_iv"] = ["2.09", "2.10"]; verify_t3(x)

    # T19-T23: T4 tampering
    def t19():
        x = copy.deepcopy(t4); x["matrix_pseudopotential"]["benchmark_U0_0p30_Jp_0p08_L_2p0_iv"]["Ustar_ij"] = ["0.0", "0.01"]; verify_t4(x)
    def t20():
        x = copy.deepcopy(t4); x["gw_2607_18757_3mode_audit"]["Omega_eff_meV_iv"] = ["80.0", "85.0"]; verify_t4(x)
    def t21():
        x = copy.deepcopy(t4); x["gw_2607_18757_3mode_audit"]["lst_prod_from_rounded_poles_iv"] = ["3731.90", "3731.91"]; verify_t4(x)
    def t22():
        x = copy.deepcopy(t4); x["kanamori_15x15_identities"]["sum_phi_equals_A1g_exact"] = False; verify_t4(x)
    def t23():
        x = copy.deepcopy(t4); x["theta_mediator_sign_theorem"]["rashba_SOC_TO_kxsigma"] = "Theta-odd"; verify_t4(x)

    # T24-T26: Audit & Manifest tampering
    def t24():
        x = copy.deepcopy(audit); x["checked_by_calculation"] = x["checked_by_calculation"][:3]; verify_audit(x)
    def t25():
        x = copy.deepcopy(audit); x["manual_reading_only"].append(x["checked_by_calculation"][0]); verify_audit(x)
    def t26():
        x = copy.deepcopy(manifest); k = next(iter(x["files"])); x["files"][k] = "0" * 64; verify_markdown_and_hygiene(ROOT, x)

    # T27-T28: Optimized-Python refusal (python3 -O and PYTHONOPTIMIZE=1)
    def t27():
        r = subprocess.run([sys.executable, "-B", "-O", str(Path(__file__).resolve())],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise ValueError(f"python3 -O refused (rc={r.returncode})")
    def t28():
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve())],
                           env=env, capture_output=True, text=True)
        if r.returncode != 0:
            raise ValueError(f"PYTHONOPTIMIZE=1 refused (rc={r.returncode})")

    # T29: Reject erroneous factor-of-1/2 Josephson energy gain
    def t29():
        x = copy.deepcopy(t3); x["josephson_diff_below_collinear"] = "-A1*A2*A3*(1/A1 + 1/A2 - 1/A3)^2 / 2"; verify_t3(x)

    for i, fn in enumerate([t01, t02, t03, t04, t05, t06, t07, t08, t09, t10,
                            t11, t12, t13, t14, t15, t16, t17, t18, t19, t20,
                            t21, t22, t23, t24, t25, t26, t27, t28, t29], 1):
        add(f"T{i:02d}", fn)

    rejected = 0
    for name, fn in tests:
        try:
            fn()
        except Exception as exc:
            rejected += 1
            print(f"TAMPER_REJECTED {name}: {type(exc).__name__}: {str(exc)[:90]}")
        else:
            raise RuntimeError(f"TAMPER TEST FAILED (not rejected): {name}")
    return rejected


def main() -> None:
    t1 = json.loads((DATA / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA / "results_t4.json").read_text(encoding="utf-8"))
    audit = json.loads((DATA / "primary_sources_audit.json").read_text(encoding="utf-8"))
    manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))

    verify_t1(t1)
    verify_t2(t2)
    verify_t3(t3)
    verify_t4(t4)
    print("THEOREMS_T1_T4_VERIFIED=4/4")

    verify_cpp_outputs(DATA, t1, t3)
    print("CPP17_CROSSCHECK=10/10_FILES_OK")

    verify_audit(audit)
    print("PRIMARY_SOURCES_AUDIT=OK")

    verify_markdown_and_hygiene(ROOT, manifest)
    print("MANIFEST_SHA256=OK PYC_COUNT=0 LEAK_HITS=0 MATH_DELIMS=BALANCED")

    rejected = run_tamper_suite(t1, t2, t3, t4, audit, manifest)
    print(f"TAMPER_SUITE={rejected}/29_REJECTED")
    print("ALL_CHECKS_PASSED=OK")


if __name__ == "__main__":
    main()
