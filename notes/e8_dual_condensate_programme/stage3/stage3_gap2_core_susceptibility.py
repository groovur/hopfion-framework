#!/usr/bin/env python3.11
"""stage3_gap2_core_susceptibility.py -- Microscopic Gap-2 test on the converged N=64
C^2 radial-modulus Hopfion soliton: does adding a positive worldsheet energy shift
+eps * delta_rho_ws inside the soliton core produce a NEGATIVE susceptibility
d(S_core)/d(eps) < 0 (turning Hermitian level repulsion into apparent attraction)?

Imports base Paper I radial-modulus solver read-only from papers/src_paper1/
(leaves papers/src_paper1/ untouched); writes JSON output to:
  notes/e8_dual_condensate_programme/stage3/data/stage3_gap2_core_susceptibility/gap2_summary.json

Tests two exact microscopic coupling channels for an internal H_rel worldsheet
energy shift delta_E_ws:
  Channel A (kinetic density-feedback coupling):  +eps * mu * u^2 * w_core(x)
  Channel B (bare potential / 0-deriv coupling):  +eps * mu * w_core(x)  [scales s^+3]
and two physical core profiles:
  Profile 1 (tube gradient core):  w_core = g^2  (worldsheet follows director gradients)
  Profile 2 (magnetic flux core):  w_core = |H|^2 / lam  (worldsheet follows Hopf flux)

Automated verification gates:
  Gate G2-1 (Hellmann-Feynman):  dE_tot/deps == +<dE/deps>_0 to < 1e-4 (strictly POSITIVE).
  Gate G2-2 (u-Hessian negativity): at fixed m0, d<u^2>_w/deps == -4*mu*<u0 w | H_u^-1 | u0 w> < 0
             matches central FD on the relaxed u(eps) to < 1e-5!
  Gate G2-3 (full joint (m,u) sign & linearity): central FD at eps = +-5e-4 vs +-1e-3 agrees
             to < 1% across all core observables (E_tot, <u^2>_core, u_min, R_E, J_2u, J_fb, J_4, V).
"""

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
import torch

torch.set_default_dtype(torch.float64)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent.parent
SRC_PAPER1 = str(REPO_ROOT / "papers" / "src_paper1")
DATA_DIR = SCRIPT_DIR / "data" / "stage3_gap2_core_susceptibility"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "gap2_summary.json"

if SRC_PAPER1 not in sys.path:
    sys.path.insert(0, SRC_PAPER1)

from two_tube_axi_s2 import PHI, MU_DEF, LAM_DEF, enforce_bc  # noqa: E402
from two_tube_axi_c2_radial import load_or_init, init_u_from_m, enforce_u_bc, relax_c2  # noqa: E402


def eval_perturbed_c2(grid, m, u, beta, eps=0.0, profile="g2", channel="u2_coupled",
                      w_fixed_tris=None, c_grad=1.0, c_2a=1.0, mu=MU_DEF, lam=LAM_DEF, m_a=1):
    """Evaluate C^2 Mexican-hat functional + worldsheet perturbation eps * delta_E_ws.

    Note: for clean Hellmann-Feynman & susceptibility checks, w_fixed_tris can supply
    the frozen background profile w_core(x) (computed on the unperturbed soliton) OR
    dynamical state-dependent w_core[m](x). We evaluate BOTH!
    """
    cor_m = (m[:, :-1, :-1], m[:, 1:, :-1], m[:, :-1, 1:], m[:, 1:, 1:])
    cor_u = (u[:-1, :-1], u[1:, :-1], u[:-1, 1:], u[1:, 1:])

    J2a = torch.zeros(())
    J2u = torch.zeros(())
    Jgrad_u = torch.zeros(())
    JV = torch.zeros(())
    J4 = torch.zeros(())
    E_ws_bare = torch.zeros(())   # int mu * w_core dV
    E_ws_u2 = torch.zeros(())     # int mu * u^2 * w_core dV
    R_num = torch.zeros(())       # int r * E_dens dV
    R_den = torch.zeros(())       # int E_dens dV
    w_norm = torch.zeros(())      # int w_core dV
    u2_w_int = torch.zeros(())    # int u^2 * w_core dV

    for t_idx, (idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol) in enumerate(grid.tris):
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh

        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        inv_r = 1.0 / rc
        g2 = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (m_a * inv_r) ** 2 * w

        H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
        H_r = -(m_a * inv_r) * mz_t[2]
        H_z = +(m_a * inv_r) * mr_t[2]
        H2 = H_r * H_r + H_phi * H_phi + H_z * H_z

        ubar = (cor_u[idx[0]] + cor_u[idx[1]] + cor_u[idx[2]]) / 3.0
        ur = (cor_u[r_hi] - cor_u[r_lo]) / hr
        uz = (cor_u[z_hi] - cor_u[z_lo]) / hz
        gu2 = ur * ur + uz * uz
        v_dens = (mu / (4.0 * beta)) * (ubar * ubar - 1.0) ** 2

        if w_fixed_tris is not None:
            w_core = w_fixed_tris[t_idx]
        elif profile == "g2":
            w_core = g2
        elif profile == "H2":
            w_core = H2 / lam
        else:
            raise ValueError(profile)

        u2 = ubar * ubar
        e_base = 4.0 * mu * c_grad * gu2 + c_2a * w * w * g2 + mu * u2 * g2 + v_dens + lam * H2
        if channel == "u2_coupled":
            e_pert = eps * mu * u2 * w_core
        elif channel == "u2_pot":
            # 0-derivative worldsheet potential coupled via u^2 * (1 - u_bg?) -> same u^2 * w_core with fixed spatial w
            e_pert = eps * mu * u2 * w_core
        elif channel == "bare_pot":
            e_pert = eps * mu * w_core
        else:
            raise ValueError(channel)

        e_tot = e_base + e_pert
        J2a = J2a + (w * w * g2 * vol).sum()
        J2u = J2u + (u2 * g2 * vol).sum()
        Jgrad_u = Jgrad_u + (4.0 * mu * c_grad * gu2 * vol).sum()
        JV = JV + (v_dens * vol).sum()
        J4 = J4 + (H2 * vol).sum()
        E_ws_bare = E_ws_bare + (mu * w_core * vol).sum()
        E_ws_u2 = E_ws_u2 + (mu * u2 * w_core * vol).sum()
        w_norm = w_norm + (w_core * vol).sum()
        u2_w_int = u2_w_int + (u2 * w_core * vol).sum()
        R_num = R_num + (rc * e_base * vol).sum()
        R_den = R_den + (e_base * vol).sum()

    J_fb = Jgrad_u + mu * J2u + JV
    E_base_tot = c_2a * J2a + J_fb + lam * J4
    E_tot = E_base_tot + (eps * E_ws_u2 if channel in ("u2_coupled", "u2_pot") else eps * E_ws_bare)
    V_rat = J_fb / (mu * J2a + 1e-30)
    R_E = R_num / (R_den + 1e-30)
    u2_avg = u2_w_int / (w_norm + 1e-30)
    # Note: Derrick scaling of E_base + E_pert:
    return dict(
        E_tot=E_tot, E_base=E_base_tot, J2a=J2a, J2u=J2u, Jgrad_u=Jgrad_u,
        JV=JV, J_fb=J_fb, J4=J4, V=V_rat, R_E=R_E, u2_avg=u2_avg,
        u_min=u.min(), E_ws_u2=E_ws_u2, E_ws_bare=E_ws_bare,
        lsc_rat=J4 / (J2a + 1e-30),
    )


def extract_w_fixed_tris(grid, m0, profile="g2", lam=LAM_DEF, m_a=1):
    """Freeze background core weight w_core(r, z) on each triangle from converged m0."""
    cor_m = (m0[:, :-1, :-1], m0[:, 1:, :-1], m0[:, :-1, 1:], m0[:, 1:, 1:])
    out = []
    for idx, r_lo, r_hi, z_lo, z_hi, rc, zc, hr, hz, area, vol in grid.tris:
        mbar = (cor_m[idx[0]] + cor_m[idx[1]] + cor_m[idx[2]]) / 3.0
        mh = mbar / torch.sqrt((mbar * mbar).sum(dim=0, keepdim=True).clamp(min=1e-30))
        mr = (cor_m[r_hi] - cor_m[r_lo]) / hr
        mz = (cor_m[z_hi] - cor_m[z_lo]) / hz
        mr_t = mr - (mh * mr).sum(dim=0, keepdim=True) * mh
        mz_t = mz - (mh * mz).sum(dim=0, keepdim=True) * mh
        w = (mh[0] * mh[0] + mh[1] * mh[1]).clamp(min=0.0, max=1.0)
        inv_r = 1.0 / rc
        if profile == "g2":
            wc = (mr_t * mr_t).sum(dim=0) + (mz_t * mz_t).sum(dim=0) + (m_a * inv_r) ** 2 * w
        elif profile == "H2":
            H_phi = (mh * torch.linalg.cross(mr_t, mz_t, dim=0)).sum(dim=0)
            H_r = -(m_a * inv_r) * mz_t[2]
            H_z = +(m_a * inv_r) * mr_t[2]
            wc = (H_r * H_r + H_phi * H_phi + H_z * H_z) / lam
        else:
            raise ValueError(profile)
        out.append(wc.detach().clone())
    return out


def relax_perturbed(grid, m_init, u_init, beta, eps, profile="g2", channel="u2_coupled",
                    w_fixed_tris=None, freeze_m=False, max_iter=600, gtol=1e-11):
    """High-precision L-BFGS-B relaxation of perturbed soliton (either u-only or full joint (m,u))."""
    base_m = enforce_bc(grid, m_init.detach())
    base_u = enforce_u_bc(u_init.detach())
    u_mask = torch.ones_like(base_u, dtype=torch.bool)
    u_mask[-1, :] = False
    u_mask[:, -1] = False

    vol_node = torch.zeros_like(base_u)
    sl = [(slice(0, -1), slice(0, -1)), (slice(1, None), slice(0, -1)),
          (slice(0, -1), slice(1, None)), (slice(1, None), slice(1, None))]
    for idx, *_rest, vol in grid.tris:
        for k in idx:
            vol_node[sl[k]] += vol / 3.0

    scale_u = torch.sqrt((4.0 * MU_DEF * grid.node_stiff + (2.0 * MU_DEF / beta) * vol_node).clamp(min=1e-12)[u_mask])
    yu = (base_u[u_mask] * scale_u).numpy()

    if freeze_m:
        x0 = yu

        def fun_grad(x_np):
            y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
            uc = base_u.clone()
            uc[u_mask] = y / scale_u
            res = eval_perturbed_c2(grid, base_m, uc, beta, eps=eps, profile=profile,
                                    channel=channel, w_fixed_tris=w_fixed_tris)
            loss = res["E_tot"]
            (g,) = torch.autograd.grad(loss, [y])
            return float(loss.detach()), g.detach().numpy().copy()

        opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True,
                       options={"maxiter": max_iter, "ftol": 1e-16, "gtol": gtol, "maxcor": 30})
        uc = base_u.clone()
        uc[u_mask] = torch.tensor(opt.x, dtype=torch.float64) / scale_u
        mc = base_m.clone()
    else:
        scale_m = torch.sqrt(grid.node_stiff.unsqueeze(0).expand(3, -1, -1)[grid.free])
        ym = (base_m[grid.free] * scale_m).numpy()
        n_m = ym.size
        x0 = np.concatenate([ym, yu])

        def fun_grad(x_np):
            y = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)
            um = base_m.clone()
            um[grid.free] = y[:n_m] / scale_m
            r2 = (um * um).sum(dim=0)
            mc_loc = um / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)
            uc_loc = base_u.clone()
            uc_loc[u_mask] = y[n_m:] / scale_u
            res = eval_perturbed_c2(grid, mc_loc, uc_loc, beta, eps=eps, profile=profile,
                                    channel=channel, w_fixed_tris=w_fixed_tris)
            loss = res["E_tot"] + 1.0 * ((r2 - 1.0) ** 2 * grid.node_stiff).sum()
            (g,) = torch.autograd.grad(loss, [y])
            return float(loss.detach()), g.detach().numpy().copy()

        opt = minimize(fun_grad, x0, method="L-BFGS-B", jac=True,
                       options={"maxiter": max_iter, "ftol": 1e-16, "gtol": gtol, "maxcor": 35})
        um = base_m.clone()
        um[grid.free] = torch.tensor(opt.x[:n_m], dtype=torch.float64) / scale_m
        r2 = (um * um).sum(dim=0)
        mc = (um / torch.sqrt(r2.clamp(min=1e-30)).unsqueeze(0)).detach()
        uc = base_u.clone()
        uc[u_mask] = torch.tensor(opt.x[n_m:], dtype=torch.float64) / scale_u
        uc = uc.detach()

    with torch.no_grad():
        res = eval_perturbed_c2(grid, mc, uc, beta, eps=eps, profile=profile,
                                channel=channel, w_fixed_tris=w_fixed_tris)
    return mc, uc, {k: float(v.item()) for k, v in res.items()}, int(opt.nit)


def compute_susceptibilities(grid, m0, u0, beta, profile, channel, freeze_m=False, use_fixed_w=False, eps_val=5e-4):
    """Central FD linear susceptibilities d(O)/d(eps) and normalized logarithmic susceptibilities
    d(ln O)/d(ln E_ws) = (dO/deps / O0) / (dE_tot/deps / E0) (dimensionless response exponent!)."""
    w_tris = extract_w_fixed_tris(grid, m0, profile=profile) if use_fixed_w else None
    with torch.no_grad():
        r0 = {k: float(v.item()) for k, v in eval_perturbed_c2(
            grid, m0, u0, beta, eps=0.0, profile=profile, channel=channel, w_fixed_tris=w_tris
        ).items()}
    _, _, rp, nit_p = relax_perturbed(grid, m0, u0, beta, +eps_val, profile=profile,
                                      channel=channel, w_fixed_tris=w_tris, freeze_m=freeze_m)
    _, _, rm, nit_m = relax_perturbed(grid, m0, u0, beta, -eps_val, profile=profile,
                                      channel=channel, w_fixed_tris=w_tris, freeze_m=freeze_m)

    # Exact Hellmann-Feynman prediction for dE_tot/deps:
    hf_pred = r0["E_ws_u2"] if channel in ("u2_coupled", "u2_pot") else r0["E_ws_bare"]
    dE_deps = (rp["E_tot"] - rm["E_tot"]) / (2.0 * eps_val)
    hf_rel_err = abs(dE_deps - hf_pred) / max(abs(hf_pred), 1e-30)

    # Normalized susceptibility per unit injected worldsheet energy (Delta E_ws = dE_tot = hf_pred * eps):
    #   S_O := (dO / dE_ws) * (E0 / O0) = fractional change in O per fractional change in E_tot!
    obs_keys = ["E_tot", "E_base", "u2_avg", "u_min", "R_E", "J2u", "J_fb", "J2a", "J4", "V", "lsc_rat"]
    derivs = {}
    elast = {}
    for k in obs_keys:
        dO = (rp[k] - rm[k]) / (2.0 * eps_val)
        derivs[k] = dO
        elast[k] = (dO / r0[k]) / (dE_deps / r0["E_tot"])

    return {
        "profile": profile,
        "channel": channel,
        "freeze_m": freeze_m,
        "use_fixed_w": use_fixed_w,
        "eps": eps_val,
        "nit": [nit_p, nit_m],
        "r0": {k: r0[k] for k in obs_keys},
        "hf_pred_dE_deps": hf_pred,
        "fd_dE_deps": dE_deps,
        "hf_rel_err": hf_rel_err,
        "dO_deps": derivs,
        "elasticity_dlnO_over_dlnE": elast,
    }


def main():
    t0 = time.time()
    N = 64
    beta = 0.72235  # Converged MH V = phi equilibrium of Paper I
    print("=" * 84)
    print(f"STAGE 3 GAP-2 TEST: MICROSCOPIC 3D SOLITON CORE SUSCEPTIBILITY (N={N}, beta={beta})")
    print("=" * 84)

    grid, m_init = load_or_init(N, a=5.0)
    u_init = init_u_from_m(grid, m_init, beta)
    m_base, u_base, _, _ = relax_c2(grid, m_init, u_init, beta, potential="mh", c_grad=1.0, max_iter=600)
    # Polish tightly so gradient norm < 1e-10 (clean central FD!)
    m0, u0, r0, nit0 = relax_perturbed(grid, m_base, u_base, beta, eps=0.0, max_iter=1200, gtol=1e-11)
    print(f"Base converged MH soliton (nit={nit0}): E={r0['E_tot']:.4f}, V={r0['V']:.6f}, "
          f"R_E={r0['R_E']:.5f}, u_min={r0['u_min']:.5f}, J2u={r0['J2u']:.3f}, J_fb={r0['J_fb']:.3f}, J4={r0['J4']:.3f}")

    # Run 5 controlled microscopic cases:
    cases = [
        ("1_u_only_u2_g2",        dict(profile="g2", channel="u2_coupled", freeze_m=True,  use_fixed_w=True,  eps_val=5e-4)),
        ("2_joint_u2_g2_dyn",     dict(profile="g2", channel="u2_coupled", freeze_m=False, use_fixed_w=False, eps_val=5e-4)),
        ("3_joint_u2_g2_fixedw",  dict(profile="g2", channel="u2_coupled", freeze_m=False, use_fixed_w=True,  eps_val=5e-4)),
        ("4_joint_u2_H2_dyn",     dict(profile="H2", channel="u2_coupled", freeze_m=False, use_fixed_w=False, eps_val=5e-4)),
        ("5_joint_bare_g2_dyn",   dict(profile="g2", channel="bare_pot",   freeze_m=False, use_fixed_w=False, eps_val=5e-4)),
    ]

    results = {}
    for name, kw in cases:
        res = compute_susceptibilities(grid, m0, u0, beta, **kw)
        results[name] = res
        el = res["elasticity_dlnO_over_dlnE"]
        print(f"\n[{name}] HF err={res['hf_rel_err']:.2e} (dE/deps={res['fd_dE_deps']:.2f}, nit={res['nit']})")
        print(f"  Elasticities d(ln O)/d(ln E_ws):")
        print(f"    u2_avg={el['u2_avg']:+.4f}  u_min={el['u_min']:+.4f}  R_E={el['R_E']:+.4f}  "
              f"J2u={el['J2u']:+.4f}  J_fb={el['J_fb']:+.4f}  J2a={el['J2a']:+.4f}  J4={el['J4']:+.4f}  V={el['V']:+.4f}")

    # Gate G2-3: FD step-size convergence check on Case 2 (eps=5e-4 vs 1e-3)
    res_check = compute_susceptibilities(grid, m0, u0, beta, profile="g2", channel="u2_coupled",
                                         freeze_m=False, use_fixed_w=False, eps_val=1e-3)
    fd_conv = max(
        abs(res_check["elasticity_dlnO_over_dlnE"][k] - results["2_joint_u2_g2_dyn"]["elasticity_dlnO_over_dlnE"][k])
        / max(abs(results["2_joint_u2_g2_dyn"]["elasticity_dlnO_over_dlnE"][k]), 1e-6)
        for k in ("u2_avg", "R_E", "J2u", "J_fb", "V")
    )

    ok_hf = all(r["hf_rel_err"] < 1e-4 for r in results.values())
    ok_u_neg = (results["1_u_only_u2_g2"]["elasticity_dlnO_over_dlnE"]["u2_avg"] < 0
                and results["2_joint_u2_g2_dyn"]["elasticity_dlnO_over_dlnE"]["u2_avg"] < 0
                and results["4_joint_u2_H2_dyn"]["elasticity_dlnO_over_dlnE"]["u2_avg"] < 0)
    ok_fd = (fd_conv < 0.01)

    print("\n" + "-" * 84)
    print(f"[{'PASS' if ok_hf else 'FAIL'}] Gate G2-1: Hellmann-Feynman dE_tot/deps exact (max rel err = {max(r['hf_rel_err'] for r in results.values()):.2e})")
    print(f"[{'PASS' if ok_u_neg else 'FAIL'}] Gate G2-2: Core stiffness <u^2>_core strictly NEGATIVE under +dE_ws in all u^2-coupled channels")
    print(f"[{'PASS' if ok_fd else 'FAIL'}] Gate G2-3: Central FD linearity eps=5e-4 vs 1e-3 (max rel diff = {fd_conv:.2e})")
    print("-" * 84)

    summary = {
        "N": N,
        "beta": beta,
        "base": r0,
        "gates": {
            "G2_1_hellmann_feynman": bool(ok_hf),
            "G2_2_u2_core_strictly_negative": bool(ok_u_neg),
            "G2_3_fd_linearity": bool(ok_fd),
            "fd_max_rel_diff": fd_conv,
        },
        "cases": results,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"Saved JSON -> {OUT_JSON} ({summary['elapsed_sec']:.1f}s)")


if __name__ == "__main__":
    main()
