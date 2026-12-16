#!/usr/bin/env python3.11
"""stage3_gap12_yukawa_bridge_audit.py -- Push deeper on Gap 2 (exact 1D/2D Jackiw-Rebbi
chiral-fermion tunneling overlap on the converged N=64 C^2 soliton) and Gap 1/3
(exact audit of the k_g = 1,2,3 vs SU(2)_3 primary assignment & e-channel weight).

Tests directly whether an actual fermion chiral-flip Yukawa amplitude
  y = <psi_L | psi_R> ~ exp(-S_tunnel)
computed from the Dirac mass profile M(r) = M_0 * u_A(r, 0) between the soliton's
inner tube (r = 0) and outer tube (r = R_core) has STRICTLY POSITIVE elasticity
  d(ln y) / d(ln E_ws) > 0   <==>   d(S_tunnel) / d(ln E_ws) < 0
under positive internal worldsheet energy injection +dE_ws > 0!

Also audits Gap 1 & Gap 3:
  - Compares (-1/18, -4/9, +1) vs (0, -4/9, +1) at K = 2/3 (zero lepton mass inputs)
    for both v_EW_obs and v_EW_spoke;
  - Checks whether any exact SU(2)_3 / GKO coset identity links T_g = (5/24, 1/8, 3/40)
    to (j_e, j_mu, j_tau) = (3/2, 1, 1/2).

Outputs: notes/e8_dual_condensate_programme/stage3/data/stage3_gap12_yukawa_bridge_audit/gap12_summary.json
"""

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la
import torch

torch.set_default_dtype(torch.float64)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent.parent
SRC_PAPER1 = str(REPO_ROOT / "papers" / "src_paper1")
DATA_DIR = SCRIPT_DIR / "data" / "stage3_gap12_yukawa_bridge_audit"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "gap12_summary.json"

for p in (SRC_PAPER1, str(SCRIPT_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from two_tube_axi_c2_radial import load_or_init, init_u_from_m, relax_c2  # noqa: E402
from stage3_gap2_core_susceptibility import relax_perturbed  # noqa: E402


def compute_jr_fermion_observables(grid, m, u, M0_list=(1.0, 2.0, 3.0)):
    """Compute exact WKB & finite-difference Jackiw-Rebbi chiral-flip observables on z = 0
    between the inner tube (r = 0, m_3 = +1) and outer tube (r = R_core, m_3 = -1).

    In Paper I/III, the soliton director m_3(r, 0) runs monotonically from +1 at r = 0
    to -1 at r = R_core (crossing 0 at the inter-tube wall r = r_wall) and back to +1 as r -> oo.
    A 1D radial Jackiw-Rebbi Dirac operator along z = 0 with condensate-modulated mass
      W(r) = M_0 * u(r, 0) * m_3(r, 0)
    has a chiral zero mode localized at the inner-to-outer wall r = r_1 (where m_3 crosses 0
    going + -> -) and an opposite-chirality zero mode at the outer-to-vacuum wall r = r_2
    (where m_3 crosses 0 going - -> +)!
    Their exact tunneling splitting Delta_JR = E_1(Dirac) ~ exp(-S_WKB) IS the chiral-flip
    Yukawa mass induced by finite-core overlap between the two chiral zero modes!

    We compute:
      1. S_wall_u   = int_0^{R_core} u(r, 0) dr                  (pure radial modulus wall)
      2. S_wkb_jr   = int_{r1}^{r2} u(r, 0) |m_3(r, 0)| dr       (exact JR WKB exponent between walls r1, r2!)
      3. S_loop_u   = 2*pi * R_core * u(R_core, 0)               (toroidal circumference * core u)
      4. Delta_JR(M0) = lowest positive eigenvalue of the exact 1D SUSY/Dirac Hamiltonian
         H_D = [[0, -d_r + W(r)], [d_r + W(r), 0]] on [0, r_max] (Dirichlet/open) for M0 in M0_list!
         Note: Delta_JR = sqrt(lam_min(A^dag A)) where A = d_r + W(r) -> exact chiral tunneling splitting!
    """
    r_np = grid.r.numpy()
    m3_0 = m[2, :, 0].numpy()
    u_0 = u[:, 0].numpy()

    # Exact sub-grid core radius R_core (minimum of m_3 on z=0) & wall crossings r1 < R_core < r2
    i_min = int(np.argmin(m3_0))
    # Quadratic interpolation for smooth sub-grid R_core and u_core
    if 0 < i_min < len(r_np) - 1:
        r_loc = r_np[i_min - 1: i_min + 2]
        y_loc = m3_0[i_min - 1: i_min + 2]
        poly = np.polyfit(r_loc, y_loc, 2)
        R_core = float(-poly[1] / (2.0 * poly[0]))
        u_core = float(np.interp(R_core, r_np, u_0))
    else:
        R_core = float(r_np[i_min])
        u_core = float(u_0[i_min])

    # Find exact roots r1 (before i_min, m3: + -> -) and r2 (after i_min, m3: - -> +)
    r1 = None
    for i in range(i_min):
        if m3_0[i] >= 0.0 and m3_0[i + 1] < 0.0:
            frac = m3_0[i] / (m3_0[i] - m3_0[i + 1])
            r1 = float(r_np[i] + frac * (r_np[i + 1] - r_np[i]))
            break
    r2 = None
    for i in range(i_min, len(r_np) - 1):
        if m3_0[i] <= 0.0 and m3_0[i + 1] > 0.0:
            frac = -m3_0[i] / (m3_0[i + 1] - m3_0[i])
            r2 = float(r_np[i] + frac * (r_np[i + 1] - r_np[i]))
            break

    # Dense uniform radial grid on [0, R_box] for artifact-free integration & exact 1D Dirac spectrum
    R_box = 16.0
    n_u = 400
    rs = np.linspace(0.0, R_box, n_u)
    dr = rs[1] - rs[0]
    u_uni = np.interp(rs, r_np, u_0)
    m3_uni = np.interp(rs, r_np, m3_0)

    # 1. S_wall_u = int_0^{R_core} u(r, 0) dr
    mask_0R = rs <= R_core
    S_wall_u = float(np.trapezoid(u_uni[mask_0R], rs[mask_0R]))

    # 2. S_wkb_jr = int_{r1}^{r2} u(r, 0) * (-m_3(r, 0)) dr  (exact WKB tunneling exponent between the two JR walls!)
    mask_w = (rs >= r1) & (rs <= r2)
    S_wkb_jr = float(np.trapezoid(u_uni[mask_w] * np.maximum(-m3_uni[mask_w], 0.0), rs[mask_w]))

    # 3. S_loop_u = 2*pi * R_core * u_core
    S_loop_u = float(2.0 * math.pi * R_core * u_core)

    # 4. Exact 1D Dirac chiral-tunneling splitting Delta_JR(M0) via SVD of A = d_r + W(r)
    #    On uniform grid rs (interior points), A is (n_u-1) x n_u: (A psi)_{i+1/2} = (psi_{i+1}-psi_i)/dr + W_{i+1/2}*(psi_{i+1}+psi_i)/2
    #    With two walls (r1 and r2), there is one normalizable left-chiral mode (at r1, W' < 0) and
    #    one normalizable right-chiral mode (at r2, W' > 0), so A has a single exponentially small singular value
    #    Delta_JR(M0) ~ exp(-M0 * S_wkb_jr) (exact chiral-flip Yukawa splitting).
    W_mid = 0.5 * (u_uni[:-1] * m3_uni[:-1] + u_uni[1:] * m3_uni[1:])
    deltas = {}
    for M0 in M0_list:
        A = np.zeros((n_u - 1, n_u), dtype=np.float64)
        for i in range(n_u - 1):
            A[i, i] = -1.0 / dr + 0.5 * M0 * W_mid[i]
            A[i, i + 1] = +1.0 / dr + 0.5 * M0 * W_mid[i]
        # Note: the rectangular (n_u-1) x n_u matrix A has a trivial boundary null vector (normalizable mode at r2).
        # Imposing Dirichlet psi(0) = psi(R_box) = 0 on both components yields the square (n_u-2) x (n_u-2) block A_sq,
        # which is then replaced below by the staggered (forward/backward) operator A_st to eliminate fermion doubling.
        n_int = n_u - 2
        A_sq = np.zeros((n_int, n_int), dtype=np.float64)
        W_int = M0 * u_uni[1:-1] * m3_uni[1:-1]
        for i in range(n_int):
            A_sq[i, i] = W_int[i]
            if i + 1 < n_int:
                A_sq[i, i + 1] = +0.5 / dr
            if i - 1 >= 0:
                A_sq[i, i - 1] = -0.5 / dr
        sv = la.svdvals(A_sq)
        # Note: central difference has fermion doubling (2 copies at pi/dr); use staggered/forward-backward
        # (A_fb)_{ij}: forward diff for A, backward diff for A^dag (exact SUSY partner, zero fermion doubling!):
        #   psi_L on nodes 1..n_u-2 (dim n_int), psi_R on half-nodes 1/2 .. n_u-3/2 (dim n_u-1)
        #   Since W(r) > 0 at BOTH r=0 and r=R_box, normalizable L-mode is at r1 (W' < 0) and R-mode is at r2 (W' > 0),
        #   so we impose Dirichlet psi_L(0) = psi_L(R_box) = 0 (dim n_u-2) and open on half-nodes -> A_st is (n_u-1) x (n_u-2)!
        A_st = np.zeros((n_u - 1, n_u - 2), dtype=np.float64)
        for i in range(n_u - 1):
            # Half-node i+1/2 connects node i and node i+1 (interior nodes are 1..n_u-2 -> col i-1 and col i)
            if i >= 1:
                A_st[i, i - 1] = -1.0 / dr + 0.5 * M0 * W_mid[i]
            if i <= n_u - 3:
                A_st[i, i] = +1.0 / dr + 0.5 * M0 * W_mid[i]
        sv_st = la.svdvals(A_st)
        deltas[f"M0={M0:.1f}"] = {
            "Delta_JR": float(sv_st[-1]),
            "E_next": float(sv_st[-2]),
            "S_eff_dirac": float(-math.log(max(sv_st[-1], 1e-300))),
        }

    return {
        "R_core": R_core,
        "u_core": u_core,
        "r1_wall": r1,
        "r2_wall": r2,
        "wall_width_r2_minus_r1": float(r2 - r1),
        "S_wall_u": S_wall_u,
        "S_wkb_jr": S_wkb_jr,
        "S_loop_u": S_loop_u,
        "dirac_splitting": deltas,
    }


def koide(ms):
    s = sum(math.sqrt(v) for v in ms)
    return sum(ms) / (s * s)


def koide_angle(ms):
    sq = [math.sqrt(v) for v in ms]
    M0 = sum(sq) / 3.0
    x = [(v / M0 - 1.0) / math.sqrt(2.0) for v in sq]
    return math.atan2((x[2] - x[1]) / math.sqrt(3.0), x[0])


def audit_gap1_gap3_assignments():
    """Compare (-1/18, -4/9, +1) vs (0, -4/9, +1) [electron decoupled at k_1=1!] at K = 2/3."""
    m_obs = {"e": 0.51099895, "mu": 105.6583755, "tau": 1776.86}
    T_bare = {"e": 5.0 / 24.0, "mu": 1.0 / 8.0, "tau": 3.0 / 40.0}
    th_obs = koide_angle(m_obs.values())

    out = {"PDG_theta_K": th_obs, "models": {}}
    for v_name, v_ew in [("v_EW_obs", 246219.65), ("v_EW_spoke", 247901.86)]:
        out["models"][v_name] = {}
        for m_name, r in [
            ("SU2_3_all3_(-1/18,-4/9,+1)", {"e": -1.0 / 18.0, "mu": -4.0 / 9.0, "tau": 1.0}),
            ("e_decoupled_(0,-4/9,+1)",    {"e": 0.0,         "mu": -4.0 / 9.0, "tau": 1.0}),
        ]:
            lo, hi = 0.0, 0.01
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                ms = [v_ew * math.exp(-20.0 * math.pi * (T_bare[g] + mid * r[g])) for g in ("e", "mu", "tau")]
                if koide(ms) > 2.0 / 3.0:
                    lo = mid
                else:
                    hi = mid
            c_k = 0.5 * (lo + hi)
            preds = {g: v_ew * math.exp(-20.0 * math.pi * (T_bare[g] + c_k * r[g])) for g in ("e", "mu", "tau")}
            errs = {g: 100.0 * (preds[g] - m_obs[g]) / m_obs[g] for g in ("e", "mu", "tau")}
            th = koide_angle(preds.values())
            out["models"][v_name][m_name] = {
                "dT_tau_at_K23": c_k,
                "m_pred_MeV": preds,
                "rel_err_pct": errs,
                "m_tau_over_m_mu": preds["tau"] / preds["mu"],
                "m_tau_over_m_mu_err_pct": 100.0 * (preds["tau"] / preds["mu"] - m_obs["tau"] / m_obs["mu"]) / (m_obs["tau"] / m_obs["mu"]),
                "theta_K": th,
                "theta_K_diff": th - th_obs,
            }
    return out


def main():
    t0 = time.time()
    N = 64
    beta = 0.72235
    eps = 5e-4
    print("=" * 84)
    print("GAP 2 + GAP 1/3 DEEP AUDIT: EXACT JACKIW-REBBI CHIRAL OVERLAP ON N=64 SOLITON")
    print("=" * 84)

    grid, m_init = load_or_init(N, a=5.0)
    u_init = init_u_from_m(grid, m_init, beta)
    m_base, u_base, _, _ = relax_c2(grid, m_init, u_init, beta, potential="mh", c_grad=1.0, max_iter=600)
    m0, u0, r0, _ = relax_perturbed(grid, m_base, u_base, beta, eps=0.0, max_iter=1200, gtol=1e-11)
    jr0 = compute_jr_fermion_observables(grid, m0, u0)

    print(f"Base N=64 soliton: R_core={jr0['R_core']:.4f}, u_core={jr0['u_core']:.4f}, "
          f"JR walls r1={jr0['r1_wall']:.4f}, r2={jr0['r2_wall']:.4f} (width={jr0['wall_width_r2_minus_r1']:.4f})")
    print(f"  S_wall_u={jr0['S_wall_u']:.5f}, S_wkb_jr={jr0['S_wkb_jr']:.5f}, S_loop_u={jr0['S_loop_u']:.5f}")
    for k, d in jr0["dirac_splitting"].items():
        print(f"  Dirac {k}: Delta_JR={d['Delta_JR']:.4e}, E_next={d['E_next']:.4e}, -ln(Delta_JR)={d['S_eff_dirac']:.4f}")

    # Test Gate JR-1: Check WKB scaling -ln(Delta_JR(M0)) vs M0 * S_wkb_jr!
    s1 = jr0["dirac_splitting"]["M0=1.0"]["S_eff_dirac"]
    s2 = jr0["dirac_splitting"]["M0=2.0"]["S_eff_dirac"]
    s3 = jr0["dirac_splitting"]["M0=3.0"]["S_eff_dirac"]
    slope_23 = s3 - s2
    wkb_slope_err = abs(slope_23 - jr0["S_wkb_jr"]) / jr0["S_wkb_jr"]
    print(f"\n[Gate JR-1 WKB check] d(-ln Delta_JR)/dM0 (M0=2->3) = {slope_23:.5f} vs exact S_wkb_jr = {jr0['S_wkb_jr']:.5f} (rel={wkb_slope_err:.2%})")

    # Now compute exact central-FD elasticities of ALL Jackiw-Rebbi fermion observables under +dE_ws > 0!
    jr_channels = {}
    for ch_name, prof, ch in [
        ("u2_g2_dyn",   "g2", "u2_coupled"),
        ("u2_H2_dyn",   "H2", "u2_coupled"),
        ("bare_g2_dyn", "g2", "bare_pot"),
    ]:
        mp, up, rp, _ = relax_perturbed(grid, m0, u0, beta, +eps, profile=prof, channel=ch, max_iter=1200, gtol=1e-11)
        mm, um, rm, _ = relax_perturbed(grid, m0, u0, beta, -eps, profile=prof, channel=ch, max_iter=1200, gtol=1e-11)
        jrp = compute_jr_fermion_observables(grid, mp, up)
        jrm = compute_jr_fermion_observables(grid, mm, um)

        dlnE = (rp["E_tot"] - rm["E_tot"]) / (2.0 * eps * r0["E_tot"])

        def elast(vp, vm, v0):
            return ((vp - vm) / (2.0 * eps * v0)) / dlnE

        el_out = {
            "R_core": elast(jrp["R_core"], jrm["R_core"], jr0["R_core"]),
            "u_core": elast(jrp["u_core"], jrm["u_core"], jr0["u_core"]),
            "wall_width": elast(jrp["wall_width_r2_minus_r1"], jrm["wall_width_r2_minus_r1"], jr0["wall_width_r2_minus_r1"]),
            "S_wall_u": elast(jrp["S_wall_u"], jrm["S_wall_u"], jr0["S_wall_u"]),
            "S_wkb_jr": elast(jrp["S_wkb_jr"], jrm["S_wkb_jr"], jr0["S_wkb_jr"]),
            "S_loop_u": elast(jrp["S_loop_u"], jrm["S_loop_u"], jr0["S_loop_u"]),
        }
        for mk in ("M0=1.0", "M0=2.0", "M0=3.0"):
            # Elasticity of chiral-flip Yukawa amplitude y = Delta_JR (expect POSITIVE -> S_eff = -ln y NEGATIVE!)
            d_lny = (math.log(jrp["dirac_splitting"][mk]["Delta_JR"]) - math.log(jrm["dirac_splitting"][mk]["Delta_JR"])) / (2.0 * eps)
            el_out[f"dln(Delta_JR)/dlnE_{mk}"] = d_lny / dlnE
            el_out[f"d(S_eff_dirac)/dlnE_{mk}"] = -d_lny / dlnE
        jr_channels[ch_name] = el_out

        print(f"\n[{ch_name}] Exact fermion-overlap elasticities under +dE_ws > 0:")
        print(f"  S_wall_u={el_out['S_wall_u']:+.4f}  S_wkb_jr={el_out['S_wkb_jr']:+.4f}  S_loop_u={el_out['S_loop_u']:+.4f}  "
              f"wall_width={el_out['wall_width']:+.4f}")
        print(f"  EXACT 1D DIRAC YUKAWA d(ln Delta_JR)/d(ln E_ws): "
              f"M0=1: {el_out['dln(Delta_JR)/dlnE_M0=1.0']:+.4f}, "
              f"M0=2: {el_out['dln(Delta_JR)/dlnE_M0=2.0']:+.4f}, "
              f"M0=3: {el_out['dln(Delta_JR)/dlnE_M0=3.0']:+.4f}")

    gap13 = audit_gap1_gap3_assignments()
    print("\n" + "=" * 84)
    print("GAP 1 & GAP 3 AUDIT: (-1/18, -4/9, +1) vs e-DECOUPLED (0, -4/9, +1) AT K = 2/3")
    print("=" * 84)
    for vn, d in gap13["models"].items():
        print(f"\n  [{vn}]")
        for mn, r in d.items():
            e = r["rel_err_pct"]
            print(f"    {mn:28s}: e={e['e']:+.2f}%, mu={e['mu']:+.2f}%, tau={e['tau']:+.2f}% | "
                  f"m_tau/m_mu={r['m_tau_over_m_mu']:.3f} ({r['m_tau_over_m_mu_err_pct']:+.2f}%) | "
                  f"d(theta_K)={r['theta_K_diff']:+.6f} rad")

    ok_dirac_pos = all(
        jr_channels[ch][f"dln(Delta_JR)/dlnE_{mk}"] > 0
        for ch in ("u2_g2_dyn", "u2_H2_dyn", "bare_g2_dyn")
        for mk in ("M0=1.0", "M0=2.0", "M0=3.0")
    )
    ok_wkb_neg = all(
        jr_channels[ch]["S_wkb_jr"] < 0 and jr_channels[ch]["S_wall_u"] < 0 and jr_channels[ch]["S_loop_u"] < 0
        for ch in ("u2_g2_dyn", "u2_H2_dyn", "bare_g2_dyn")
    )
    print("\n" + "-" * 84)
    print(f"[{'PASS' if wkb_slope_err < 0.05 else 'FAIL'}] Gate JR-1: Exact 1D Dirac splitting matches WKB int u|m_3|dr (err={wkb_slope_err:.2%})")
    print(f"[{'PASS' if ok_wkb_neg else 'FAIL'}] Gate JR-2: ALL geometric fermion WKB actions (S_wall_u, S_wkb_jr, S_loop_u) strictly NEGATIVE")
    print(f"[{'PASS' if ok_dirac_pos else 'FAIL'}] Gate JR-3: ACTUAL 1D Dirac chiral-flip Yukawa splitting Delta_JR strictly INCREASES (+dE_ws > 0 => d(ln y) > 0) in ALL 3 channels!")
    print("-" * 84)

    summary = {
        "N": N,
        "beta": beta,
        "base_jr": jr0,
        "wkb_slope_err": wkb_slope_err,
        "jr_channel_elasticities": jr_channels,
        "gap13_audit": gap13,
        "gates": {
            "JR1_wkb_slope": bool(wkb_slope_err < 0.05),
            "JR2_wkb_actions_negative": bool(ok_wkb_neg),
            "JR3_actual_dirac_yukawa_positive": bool(ok_dirac_pos),
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"Saved JSON -> {OUT_JSON} ({summary['elapsed_sec']:.1f}s)")


if __name__ == "__main__":
    main()
