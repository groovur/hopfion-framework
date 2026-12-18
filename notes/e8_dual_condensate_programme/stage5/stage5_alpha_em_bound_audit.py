#!/usr/bin/env python3.11
"""stage5_alpha_em_bound_audit.py -- Stage 5 Sixth Bound:
Fine-structure constant alpha^-1 (|Delta alpha^-1| < 10^-6) & LEP-2 contact bound
for Path B (dynamical psi_B + diagonal massive U(1)_B vector B_mu).

Verifies:
  1. Exact kinetic-mixing diagonalization (massless photon + massive B_mu):
     Delta alpha^-1(q^2 = 0) = 0 identically; dark Q_B knots carry ZERO millicharge
     under the massless photon A_tilde.
  2. Exact 1-loop massive-vector Schwinger integral for electron g-2 -> a_e-extracted
     |Delta alpha^-1| across all 3 energy scales (me, hadron, ew) for BOTH:
     (a) secluded kinetic-mixing-only coupling (physical Path B case, since the
         Hopf director n_A = psi_A^dag sigma psi_A / |psi_A|^2 is U(1)_B-neutral),
     (b) maximal hypothetical direct q_A = 1 electron-B_mu coupling (plus LEP-2
         e+e- -> l+l- vector contact scale Lambda_VV = sqrt(4 pi) M_V / e_B).
  3. Whether Path B can supply the missing -6.9e-7 residual of the four-term alpha^-1
     formula (requires direct q_A = 1 at M_V ~ 1.62 GeV, incompatible with ew window).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sympy as sp

OUT_DIR = Path(__file__).resolve().parent / "data" / "stage5_alpha_em_bound_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)
STAGE5_EFT_JSON = (
    Path(__file__).resolve().parent
    / "data"
    / "stage5_alphaB_portal_cosmo_audit"
    / "stage5_eft_cosmo_summary.json"
)

PHI = (1.0 + math.sqrt(5.0)) / 2.0
LAM = PHI**6
E2_B = 1.0 / (8.0 * LAM)
E_B = math.sqrt(E2_B)
ALPHA_B_GAUGE = E2_B / (4.0 * math.pi)
ALPHA_EM_INV = 137.035999177
ALPHA_EM = 1.0 / ALPHA_EM_INV
E_EM = math.sqrt(4.0 * math.pi * ALPHA_EM)
M_E = 0.51099895e-3  # GeV
A_E_1LOOP = ALPHA_EM / (2.0 * math.pi)
BOUND_DALPHA_INV = 1.0e-6


def delta_ae_vector(alpha_x: float, m_e_GeV: float, M_V_GeV: float) -> float:
    """Exact 1-loop massive-vector vertex shift to electron (g-2)/2 (Pospelov 2009)."""
    r2 = (M_V_GeV / m_e_GeV) ** 2
    n = 2000
    acc = 0.0
    for i in range(n):
        x = (i + 0.5) / n
        acc += 2.0 * x * x * (1.0 - x) / (x * x + (1.0 - x) * r2)
    return (alpha_x / (2.0 * math.pi)) * (acc / n)


def main() -> None:
    # Gate 5B-7a: Exact symbolic kinetic-mixing diagonalization
    eps = sp.symbols("epsilon", real=True)
    K_km = sp.Matrix([[1, eps], [eps, 1]])
    M_km = sp.Matrix([[0, 0], [0, 1]])
    T_km = sp.Matrix([[1, -eps / sp.sqrt(1 - eps**2)], [0, 1 / sp.sqrt(1 - eps**2)]])
    K_diag = sp.simplify(T_km.T * K_km * T_km)
    M_diag = sp.simplify(T_km.T * M_km * T_km)
    # Check J_EM^T * (A, B) -> e_EM J_EM A_tilde + ... ; J_B^T * (0, B) -> (e_B/sqrt(1-eps^2)) J_B B_tilde (0 on A_tilde!)
    ok_km = (
        K_diag == sp.eye(2)
        and M_diag[0, 0] == 0
        and M_diag[0, 1] == 0
        and M_diag[1, 0] == 0
        and sp.simplify(M_diag[1, 1] - 1 / (1 - eps**2)) == 0
        and T_km[0, 0] == 1
        and T_km[1, 0] == 0
    )

    eps_ln10 = (E_EM * E_B) / (16.0 * math.pi**2) * 10.0
    eps_ln35 = (E_EM * E_B) / (16.0 * math.pi**2) * 35.5

    eft = json.loads(STAGE5_EFT_JSON.read_text(encoding="utf-8"))
    results = {}
    print("=" * 94)
    print("STAGE 5 SIXTH BOUND: alpha^-1 KINETIC MIXING & DIRECT B_mu AUDIT (|Delta alpha^-1| < 1e-6)")
    print("=" * 94)
    print(f"  Gate 5B-7a (exact KM diagonalization, Delta alpha^-1(0)=0, Q_dark_milli=0): {'PASS' if ok_km else 'FAIL'}")
    print(f"  Couplings: e_EM={E_EM:.5f}, e_B={E_B:.5f} (alpha_B^-1={1/ALPHA_B_GAUGE:.1f}), eps(ln=10)={eps_ln10:.3e}")

    for scale in ("me", "hadron", "ew"):
        skey = f"Regime_I__{scale}"
        rows_out = []
        print(f"\n  --- Scale: {scale} ({skey}) ---")
        print(f"  {'aB':>6s} {'M_V [GeV]':>11s} | {'KM |da^-1|':>11s} {'KM':>4s} | {'Dir |da^-1|':>11s} {'Dir':>4s} | {'LEP Lam_VV [TeV]':>16s}")
        for row in eft["slices"][skey]["rows"]:
            if row["label"] not in ("64", "phi^10", "phi^12", "phi^16", "phi^20"):
                continue
            mv = float(row["M_V_GeV"])
            dae_km = delta_ae_vector(ALPHA_EM * eps_ln10**2, M_E, mv)
            da_inv_km = ALPHA_EM_INV * (dae_km / A_E_1LOOP)
            dae_dir = delta_ae_vector(ALPHA_B_GAUGE, M_E, mv)
            da_inv_dir = ALPHA_EM_INV * (dae_dir / A_E_1LOOP)
            lam_vv_TeV = math.sqrt(4.0 * math.pi) * mv / E_B / 1000.0
            pass_km = da_inv_km < BOUND_DALPHA_INV
            pass_dir = da_inv_dir < BOUND_DALPHA_INV
            print(
                f"  {row['label']:>6s} {mv:11.4e} | {da_inv_km:11.3e} {'PASS' if pass_km else 'FAIL':>4s} | "
                f"{da_inv_dir:11.3e} {'PASS' if pass_dir else 'FAIL':>4s} | {lam_vv_TeV:16.2f}"
            )
            rows_out.append({
                "label": row["label"],
                "alpha_B": row["alpha_B"],
                "M_V_GeV": mv,
                "abs_d_alpha_inv_km": da_inv_km,
                "pass_km_1e_6": pass_km,
                "abs_d_alpha_inv_direct_qA1": da_inv_dir,
                "pass_direct_1e_6": pass_dir,
                "lep2_Lambda_VV_TeV_if_direct": lam_vv_TeV,
            })
        results[scale] = rows_out

    # Required M_V to explain -6.9e-7 residual under direct q_A=1 coupling
    mv_for_6p9e7 = M_E * math.sqrt(ALPHA_EM_INV * (ALPHA_B_GAUGE / ALPHA_EM) * (2.0 / 3.0) / 6.9e-7)
    ok_ew_pass = all(r["pass_km_1e_6"] and r["pass_direct_1e_6"] for r in results["ew"])
    ok_low_fail = all((not r["pass_km_1e_6"]) for r in results["me"]) and all(
        (not r["pass_km_1e_6"]) for r in results["hadron"] if r["label"] in ("64", "phi^10", "phi^12")
    )
    print(f"\n  M_V needed to supply -6.9e-7 residual (direct q_A=1): {mv_for_6p9e7:.3f} GeV (excluded vs ew 229-369 GeV)")
    print(f"  Gate 5B-7b (ew clears 1e-6 under both KM & direct; me/hadron core fail KM): {'PASS' if (ok_ew_pass and ok_low_fail) else 'FAIL'}")

    summary = {
        "gate_5B_7a_km_diag_passed": ok_km,
        "gate_5B_7b_alpha_bound_passed": ok_ew_pass and ok_low_fail,
        "eps_1loop_ln10": eps_ln10,
        "eps_1loop_ln35p5": eps_ln35,
        "alpha_B_gauge_inv": 1.0 / ALPHA_B_GAUGE,
        "M_V_GeV_for_minus_6p9e_7_direct": mv_for_6p9e7,
        "scales": results,
    }
    out_path = OUT_DIR / "stage5_alpha_em_summary.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved -> {out_path}")
    assert ok_km and ok_ew_pass and ok_low_fail


if __name__ == "__main__":
    main()
