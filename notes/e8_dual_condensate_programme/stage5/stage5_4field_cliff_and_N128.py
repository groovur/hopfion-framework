#!/usr/bin/env python3.11
"""stage5_4field_cliff_and_N128.py -- Stage 5 Task 5.1 & Gates 5A-1..5A-3.

Performs:
  1. Smoke test (--smoke): times 1 N=64 solve and 1 N=128 solve at alpha_B = phi^12 before full sweep.
  2. N=64 4-field Proca collapse cliff scan (equal quartic gamma_B = alpha_B) across:
       alpha_B in {64, 56, phi^8=46.98, 40, 32, 24, phi^6=17.94, phi^5=11.09}
     at BOTH fixed beta = 0.72235 AND retuned V = phi (where a metastable soliton exists),
     pinpointing the exact 4-field collapse cliff alpha_{B,crit}.
  3. Matched N=128 Path B continuum LSC diagnostic (non-gating per Stage 0 author policy) across:
       alpha_B in {inf (MH C=0), phi^12, phi^10, 64}
     at retuned V = phi, comparing J_{4,B}/J_{2a} vs LSC (2^{4/3}/phi^5) and s_opt vs 2^{1/6}.

Imports base solvers strictly read-only from stage0/axi_c2_4field_solver.py and papers/src_paper1/.
Outputs -> notes/e8_dual_condensate_programme/stage5/data/stage5_4field_cliff_and_N128/stage5_4field_summary.json
"""

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch

torch.set_default_dtype(torch.float64)

SCRIPT_DIR = Path(__file__).resolve().parent
PROG_DIR = SCRIPT_DIR.parent
REPO_ROOT = PROG_DIR.parent.parent
STAGE0_DIR = PROG_DIR / "stage0"
SRC_PAPER1 = REPO_ROOT / "papers" / "src_paper1"
DATA_DIR = SCRIPT_DIR / "data" / "stage5_4field_cliff_and_N128"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "stage5_4field_summary.json"
STAGE0_SWEEP_JSON = STAGE0_DIR / "data" / "axi_c2_4field_solver" / "pathB_vphi_sweep_N64.json"

for p in (str(STAGE0_DIR), str(SRC_PAPER1)):
    if p not in sys.path:
        sys.path.insert(0, p)

from two_tube_axi_s2 import AxiGrid, PHI, MU_DEF, LAM_DEF, enforce_bc
from two_tube_axi_c2_radial import load_or_init, init_u_from_m, relax_c2, LSC_TARGET
from axi_c2_4field_solver import (
    S_OPT_TARGET,
    evaluate_4field,
    derived_observables,
    relax_C_only_4field as solve_C_only,
    relax_4field,
    retune_beta_for_vphi,
)

BETA_MH = 0.72235
GATES = {}


def gate(name: str, ok: bool, detail: str) -> None:
    GATES[name] = {"passed": bool(ok), "detail": detail}
    print(f"  [{'PASS' if ok else 'FAIL'}] GATE {name}: {detail}", flush=True)


def subgrid_rcore(grid, m):
    r_np = grid.r.numpy()
    m3_z0 = m[2, :, 0].numpy()
    idx_min = int(np.argmin(m3_z0))
    if 0 < idx_min < len(r_np) - 1:
        x0, x1, x2 = float(r_np[idx_min - 1]), float(r_np[idx_min]), float(r_np[idx_min + 1])
        y0, y1, y2 = float(m3_z0[idx_min - 1]), float(m3_z0[idx_min]), float(m3_z0[idx_min + 1])
        d0 = (x0 - x1) * (x0 - x2)
        d1 = (x1 - x0) * (x1 - x2)
        d2 = (x2 - x0) * (x2 - x1)
        a_p = y0 / d0 + y1 / d1 + y2 / d2
        b_p = -(y0 * (x1 + x2) / d0 + y1 * (x0 + x2) / d1 + y2 * (x0 + x1) / d2)
        if a_p > 0:
            return float(-b_p / (2.0 * a_p))
    return float(r_np[idx_min])


def pack_diag(label, alpha_B, beta, res, uA, uB, R_core, nit, dt):
    E = float(res["E"])
    V = float(res["V_tot"])
    D = float(res["D"])
    Q = float(res["Q"])
    uA_min = float(uA.min())
    uB_min = float(uB.min())
    obs = derived_observables(res, beta, 1e12 if math.isinf(alpha_B) else alpha_B)
    J4B_J2a = float(obs["lsc_B"])
    J4H_J2a = float(obs["lsc_H"])
    s_opt = float(obs["s_opt_K"])
    # Soliton survival criterion: topological charge intact (|Q-1|<0.025), Derrick balanced (|D|<5e-3),
    # radial modulus non-melted (uA_min > 0.05), core non-collapsed (R_core > 0.8)
    survived = (abs(Q - 1.0) < 0.025 and abs(D) < 5e-3 and uA_min > 0.05 and R_core > 0.8)
    return {
        "label": label,
        "alpha_B": None if math.isinf(alpha_B) else float(alpha_B),
        "M_V": None if math.isinf(alpha_B) else math.sqrt(MU_DEF * alpha_B / LAM_DEF),
        "beta": float(beta),
        "E": E,
        "V_tot": V,
        "D": D,
        "Q": Q,
        "R_core": float(R_core),
        "uA_min": uA_min,
        "uB_min": uB_min,
        "J4B_over_J2a": J4B_J2a,
        "J4B_vs_LSC_pct": 100.0 * (J4B_J2a / LSC_TARGET - 1.0),
        "J4H_over_J2a": J4H_J2a,
        "J4H_vs_LSC_pct": 100.0 * (J4H_J2a / LSC_TARGET - 1.0),
        "s_opt": s_opt,
        "s_opt_vs_2_1_6_pct": 100.0 * (s_opt / S_OPT_TARGET - 1.0),
        "nit": int(nit),
        "elapsed_s": round(float(dt), 2),
        "survived": bool(survived),
    }


def init_mh_baseline(N: int, beta: float = BETA_MH, max_iter: int = 500):
    t0 = time.time()
    grid, m_init = load_or_init(N=N, a=5.0)
    u_init = init_u_from_m(grid, m_init, beta)
    m_mh, u_mh, d_mh, _ = relax_c2(grid, m_init, u_init, beta, potential="mh", c_grad=1.0, max_iter=max_iter)
    uB_one = torch.ones_like(u_mh)
    C_zero = torch.zeros(3, N, N, dtype=torch.float64)
    with torch.no_grad():
        res_mh = evaluate_4field(grid, m_mh, u_mh, uB_one, C_zero, beta, alpha_B=1e6, gamma_B=1.0, proca_only=True)
    Rc = subgrid_rcore(grid, m_mh)
    dt = time.time() - t0
    return grid, m_mh.detach(), u_mh.detach(), res_mh, Rc, dt


def run_smoke_test():
    print("=" * 88, flush=True)
    print("SMOKE TEST (CLAUDE.md §8): 1 x N=64 and 1 x N=128 at alpha_B = phi^12", flush=True)
    print("=" * 88, flush=True)
    aB = PHI ** 12
    # 1. N=64
    g64, m64, u64, _, _, dt_mh64 = init_mh_baseline(N=64, max_iter=350)
    t0 = time.time()
    C64, _ = solve_C_only(g64, m64, u64, torch.ones_like(u64), BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=200)
    mc64, uA64, uB64, Cc64, r64, Rc64, nit64 = relax_4field(
        g64, m64, u64, torch.ones_like(u64), C64, BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=600
    )
    dt64 = time.time() - t0
    print(f"  N=64  (MH init {dt_mh64:.1f}s | 4-field {dt64:.1f}s, nit={nit64}): "
          f"E={float(r64['E']):.2f}, V={float(r64['V_tot']):.5f}, D={float(r64['D']):+.2e}, Q={float(r64['Q']):.5f}, Rc={Rc64:.4f}",
          flush=True)

    # 2. N=128
    g128, m128, u128, _, _, dt_mh128 = init_mh_baseline(N=128, max_iter=450)
    t0 = time.time()
    C128, _ = solve_C_only(g128, m128, u128, torch.ones_like(u128), BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=200)
    mc128, uA128, uB128, Cc128, r128, Rc128, nit128 = relax_4field(
        g128, m128, u128, torch.ones_like(u128), C128, BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=600
    )
    dt128 = time.time() - t0
    print(f"  N=128 (MH init {dt_mh128:.1f}s | 4-field {dt128:.1f}s, nit={nit128}): "
          f"E={float(r128['E']):.2f}, V={float(r128['V_tot']):.5f}, D={float(r128['D']):+.2e}, Q={float(r128['Q']):.5f}, Rc={Rc128:.4f}",
          flush=True)
    return dt64, dt128


def run_full_task51():
    t_all = time.time()

    # ==========================================================================
    # PART A: N=64 4-FIELD PROCA COLLAPSE CLIFF SCAN (64 -> phi^5)
    # ==========================================================================
    print("=" * 88, flush=True)
    print("TASK 5.1 PART A: N=64 4-FIELD PROCA COLLAPSE CLIFF SCAN (gamma_B = alpha_B)", flush=True)
    print("=" * 88, flush=True)

    g64, m64_mh, u64_mh, r64_mh, Rc64_mh, dt_mh64 = init_mh_baseline(N=64, max_iter=400)
    obs64_mh = derived_observables(r64_mh, BETA_MH, 1e12)
    print(f"  N=64 MH baseline (beta={BETA_MH}, {dt_mh64:.1f}s): E={float(r64_mh['E']):.2f}, "
          f"V={float(r64_mh['V_tot']):.5f}, J4/J2a={obs64_mh['lsc_B']:.5f}, Rc={Rc64_mh:.4f}", flush=True)

    # Scan downward from alpha_B = 64 -> phi^5 (warm-starting cleanly from MH baseline at each point
    # so a collapse at one alpha_B doesn't corrupt the next, plus testing warm-start continuation)
    cliff_points = [
        ("phi^12", PHI ** 12),
        ("phi^10", PHI ** 10),
        ("64",     64.0),
        ("56",     56.0),
        ("phi^8",  PHI ** 8),
        ("40",     40.0),
        ("32",     32.0),
        ("24",     24.0),
        ("phi^6",  PHI ** 6),
        ("phi^5",  PHI ** 5),
    ]

    cliff_fixed_beta = []
    cliff_vphi = []

    print("\n  [A1] Fixed beta = 0.72235 (equal quartic gamma_B = alpha_B):", flush=True)
    print(f"  {'lbl':>6s} {'aB':>7s} {'MV':>6s} {'E':>8s} {'V_tot':>7s} {'D':>9s} {'Q':>7s} "
          f"{'Rc':>6s} {'uA_min':>7s} {'uB_min':>8s} {'t[s]':>5s} {'Status':>9s}", flush=True)

    saved_states = {}
    for lbl, aB in cliff_points:
        t0 = time.time()
        n_it_fb = 2500 if lbl in ("56", "phi^8") else 1200
        C0, _ = solve_C_only(g64, m64_mh, u64_mh, torch.ones_like(u64_mh), BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=200)
        mc, uAc, uBc, Cc, res, Rc, nit = relax_4field(
            g64, m64_mh, u64_mh, torch.ones_like(u64_mh), C0, BETA_MH, alpha_B=aB, gamma_B=aB, max_iter=n_it_fb, gtol=1e-8
        )
        dt = time.time() - t0
        row = pack_diag(lbl, aB, BETA_MH, res, uAc, uBc, Rc, nit, dt)
        cliff_fixed_beta.append(row)
        saved_states[lbl] = (mc, uAc, uBc, Cc)
        st = "SURVIVED" if row["survived"] else "COLLAPSED"
        print(f"  {lbl:>6s} {aB:7.2f} {row['M_V']:6.3f} {row['E']:8.2f} {row['V_tot']:7.4f} {row['D']:+9.2e} "
              f"{row['Q']:7.4f} {row['R_core']:6.3f} {row['uA_min']:7.4f} {row['uB_min']:8.5f} {dt:5.1f} {st:>9s}", flush=True)

    print("\n  [A2] Retuned V_tot(beta*) = phi (for all points that survive at fixed beta):", flush=True)
    print(f"  {'lbl':>6s} {'aB':>7s} {'beta*':>7s} {'E':>8s} {'V_tot':>7s} {'D':>9s} {'Q':>7s} "
          f"{'Rc':>6s} {'uA_min':>7s} {'J4B/J2a':>8s} {'vsLSC':>7s} {'Status':>9s}", flush=True)

    # Initial beta* guess guide from Stage 0 (increases as alpha_B drops)
    beta_guess = {
        "phi^12": 0.84097, "phi^10": 1.09942, "64": 1.77309,
        "56": 2.1061, "phi^8": 2.50, "40": 3.00, "32": 3.50,
    }
    for row_fb in cliff_fixed_beta:
        lbl = row_fb["label"]
        aB = row_fb["alpha_B"]
        if not row_fb["survived"]:
            cliff_vphi.append({
                "label": lbl, "alpha_B": aB, "M_V": row_fb["M_V"],
                "survived": False, "note": "collapsed_at_fixed_beta",
            })
            print(f"  {lbl:>6s} {aB:7.2f} {'--':>7s} {'--':>8s} {'--':>7s} {'--':>9s} {'--':>7s} "
                  f"{'--':>6s} {'--':>7s} {'--':>8s} {'--':>7s} {'COLLAPSED':>9s}", flush=True)
            continue
        t0 = time.time()
        mc0, uA0, uB0, C0 = saved_states[lbl]
        b_init = beta_guess.get(lbl, BETA_MH)
        # First relax at b_init, then run secant retune to V = phi, then polish cleanly to |D| < 1e-3
        mc1, uA1, uB1, C1, r1, Rc1, _ = relax_4field(
            g64, mc0, uA0, uB0, C0, b_init, alpha_B=aB, gamma_B=aB, max_iter=800, gtol=1e-8
        )
        if float(uA1.min()) < 0.05 or abs(float(r1["Q"]) - 1.0) > 0.03:
            b_init = BETA_MH
            mc1, uA1, uB1, C1 = mc0, uA0, uB0, C0
        b_star, (mc, uAc, uBc, Cc, res, Rc, nit_v) = retune_beta_for_vphi(
            g64, mc1, uA1, uB1, C1, b_init, alpha_B=aB, gamma_B=aB, proca_only=False, max_iter=900
        )
        mc, uAc, uBc, Cc, res, Rc, nit_p = relax_4field(
            g64, mc, uAc, uBc, Cc, b_star, alpha_B=aB, gamma_B=aB, max_iter=1200, gtol=1e-8
        )
        Rc = subgrid_rcore(g64, mc)
        dt = time.time() - t0
        row_v = pack_diag(lbl, aB, b_star, res, uAc, uBc, Rc, nit_v + nit_p, dt)
        row_v["survived"] = bool(row_v["survived"] and abs(row_v["V_tot"] - PHI) < 5e-3)
        cliff_vphi.append(row_v)
        st = "SURVIVED" if row_v["survived"] else "COLLAPSED"
        print(f"  {lbl:>6s} {aB:7.2f} {b_star:7.4f} {row_v['E']:8.2f} {row_v['V_tot']:7.5f} {row_v['D']:+9.2e} "
              f"{row_v['Q']:7.4f} {row_v['R_core']:6.3f} {row_v['uA_min']:7.4f} {row_v['J4B_over_J2a']:8.5f} "
              f"{row_v['J4B_vs_LSC_pct']:+6.2f}% {st:>9s}", flush=True)

    # Pinpoint cliff bounds for fixed beta and retuned V = phi
    surv_fb = [r["alpha_B"] for r in cliff_fixed_beta if r["survived"]]
    fail_fb = [r["alpha_B"] for r in cliff_fixed_beta if not r["survived"]]
    surv_vp = [r["alpha_B"] for r in cliff_vphi if r["survived"]]
    fail_vp = [r["alpha_B"] for r in cliff_vphi if not r["survived"]]
    crit_fb_lo = min(surv_fb) if surv_fb else None
    crit_fb_hi_fail = max(fail_fb) if fail_fb else None
    crit_vp_lo = min(surv_vp) if surv_vp else None
    crit_vp_hi_fail = max(fail_vp) if fail_vp else None
    print(f"\n  => 4-field collapse cliff (fixed beta=0.72235): collapses <= {crit_fb_hi_fail}, survives >= {crit_fb_lo}", flush=True)
    print(f"  => 4-field collapse cliff (retuned V = phi):    collapses <= {crit_vp_hi_fail}, survives >= {crit_vp_lo}", flush=True)

    # ==========================================================================
    # PART B: MATCHED N=128 PATH B CONTINUUM LSC DIAGNOSTIC (NON-GATING)
    # ==========================================================================
    print("\n" + "=" * 88, flush=True)
    print("TASK 5.1 PART B: MATCHED N=128 PATH B CONTINUUM LSC DIAGNOSTIC (NON-GATING)", flush=True)
    print("=" * 88, flush=True)

    g128, m128_mh, u128_mh, r128_mh, Rc128_mh, dt_mh128 = init_mh_baseline(N=128, max_iter=500)
    # Also retune beta* for N=128 MH baseline (alpha_B = inf, C = 0) so V = phi exactly!
    t0 = time.time()
    b_inf_128 = BETA_MH
    # Quick 2-step secant for C=0 MH baseline at N=128
    v0_128 = float(r128_mh["V_tot"])
    if abs(v0_128 - PHI) > 2e-4:
        b1 = BETA_MH * (1.0 + 0.15 * (v0_128 - PHI))
        m_t, u_t, _, _ = relax_c2(g128, m128_mh, u128_mh, b1, potential="mh", c_grad=1.0, max_iter=350)
        with torch.no_grad():
            rt = evaluate_4field(g128, m_t, u_t, torch.ones_like(u_t), torch.zeros(3, 128, 128), b1, alpha_B=1e6, proca_only=True)
        v1_128 = float(rt["V_tot"])
        if abs(v1_128 - v0_128) > 1e-8:
            b_inf_128 = b1 + (PHI - v1_128) * (b1 - BETA_MH) / (v1_128 - v0_128)
            m128_mh, u128_mh, _, _ = relax_c2(g128, m_t, u_t, b_inf_128, potential="mh", c_grad=1.0, max_iter=400)
            with torch.no_grad():
                r128_mh = evaluate_4field(g128, m128_mh, u128_mh, torch.ones_like(u128_mh), torch.zeros(3, 128, 128), b_inf_128, alpha_B=1e6, proca_only=True)
            Rc128_mh = subgrid_rcore(g128, m128_mh)
    dt_inf128 = dt_mh128 + (time.time() - t0)
    row_inf_128 = pack_diag("inf", float("inf"), b_inf_128, r128_mh, u128_mh, torch.ones_like(u128_mh), Rc128_mh, 0, dt_inf128)
    print(f"  N=128 MH inf (beta*={b_inf_128:.5f}, {dt_inf128:.1f}s): E={row_inf_128['E']:.2f}, V={row_inf_128['V_tot']:.5f}, "
          f"D={row_inf_128['D']:+.2e}, J4/J2a={row_inf_128['J4B_over_J2a']:.5f} ({row_inf_128['J4B_vs_LSC_pct']:+.2f}%), "
          f"s_opt={row_inf_128['s_opt']:.5f} ({row_inf_128['s_opt_vs_2_1_6_pct']:+.2f}%), Rc={row_inf_128['R_core']:.4f}", flush=True)

    n128_rows = [row_inf_128]
    # Warm-start N=128 sweep downward: phi^12 -> phi^10 -> 64 (using N=64 retuned beta* as initial guess)
    vphi_by_lbl = {r["label"]: r for r in cliff_vphi if r.get("survived")}
    m_cur, uA_cur, uB_cur = m128_mh, u128_mh, torch.ones_like(u128_mh)
    C_cur = torch.zeros(3, 128, 128, dtype=torch.float64)

    n128_64_trace = []
    for lbl, aB in [("phi^12", PHI ** 12), ("phi^10", PHI ** 10), ("64", 64.0)]:
        t0 = time.time()
        b_start = vphi_by_lbl[lbl]["beta"] if lbl in vphi_by_lbl else beta_guess[lbl]
        if lbl == "phi^12":
            C_cur, _ = solve_C_only(g128, m_cur, uA_cur, uB_cur, b_start, alpha_B=aB, gamma_B=aB, max_iter=200)
        m1, uA1, uB1, C1, r1, Rc1, _ = relax_4field(
            g128, m_cur, uA_cur, uB_cur, C_cur, b_start, alpha_B=aB, gamma_B=aB, max_iter=700, gtol=1e-8
        )
        b_star, (mc, uAc, uBc, Cc, res, Rc, nit_v) = retune_beta_for_vphi(
            g128, m1, uA1, uB1, C1, b_start, alpha_B=aB, gamma_B=aB, proca_only=False, max_iter=500
        )
        # Extended convergence test for N=128 alpha_B=64 (up to 3000 additional iters in 500-step checkpoints)
        # to determine definitively whether alpha_B=64 converges or collapses at N=128.
        if lbl == "64":
            tot_nit = nit_v
            for step_k in range(1, 7):
                mc, uAc, uBc, Cc, res, Rc, nit_s = relax_4field(
                    g128, mc, uAc, uBc, Cc, b_star, alpha_B=aB, gamma_B=aB, max_iter=500, gtol=1e-8
                )
                tot_nit += nit_s
                Rc = subgrid_rcore(g128, mc)
                tr = {
                    "checkpoint": step_k, "tot_nit": int(tot_nit),
                    "E": float(res["E"]), "V_tot": float(res["V_tot"]),
                    "D": float(res["D"]), "Q": float(res["Q"]),
                    "uA_min": float(uAc.min()), "R_core": float(Rc),
                }
                n128_64_trace.append(tr)
                print(f"    [N=128 aB=64 ckpt {step_k} nit={tot_nit}] E={tr['E']:.2f}, V={tr['V_tot']:.5f}, "
                      f"D={tr['D']:+.2e}, Q={tr['Q']:.5f}, uA_min={tr['uA_min']:.4f}, Rc={tr['R_core']:.4f}", flush=True)
                if (abs(tr["D"]) < 1.5e-3 and abs(tr["Q"] - 1.0) < 0.01) or tr["Q"] < 0.90 or tr["uA_min"] < 0.02:
                    break
            nit_v = tot_nit
        Rc = subgrid_rcore(g128, mc)
        dt = time.time() - t0
        m_cur, uA_cur, uB_cur, C_cur = mc, uAc, uBc, Cc
        row = pack_diag(lbl, aB, b_star, res, uAc, uBc, Rc, nit_v, dt)
        n128_rows.append(row)
        st128 = "SURVIVED" if row["survived"] else "FAILED/COLLAPSED"
        print(f"  N=128 {lbl:>6s} (beta*={b_star:.5f}, {dt:.1f}s): E={row['E']:.2f}, V={row['V_tot']:.5f}, "
              f"D={row['D']:+.2e}, Q={row['Q']:.5f}, J4B/J2a={row['J4B_over_J2a']:.5f} ({row['J4B_vs_LSC_pct']:+.2f}%), "
              f"s_opt={row['s_opt']:.5f} ({row['s_opt_vs_2_1_6_pct']:+.2f}%), uA_min={row['uA_min']:.4f}, "
              f"uB_min={row['uB_min']:.6f}, Rc={row['R_core']:.4f} [{st128}]",
              flush=True)

    # ==========================================================================
    # AUTOMATED GATES 5A-1, 5A-2, 5A-3
    # ==========================================================================
    print("\n" + "=" * 88, flush=True)
    print("AUTOMATED VERIFICATION GATES (5A-1 .. 5A-3)", flush=True)
    print("=" * 88, flush=True)

    # Gate 5A-1: |D| < 2e-3 and |Q - 1| < 0.015 on every surviving retuned equilibrium (N=64 & N=128)
    surv_n128 = [r for r in n128_rows if r.get("survived")]
    all_surv_retuned = [r for r in cliff_vphi if r.get("survived")] + surv_n128
    max_D = max(abs(r["D"]) for r in all_surv_retuned)
    max_dQ = max(abs(r["Q"] - 1.0) for r in all_surv_retuned)
    gate("5A-1_derrick_and_hopf_charge",
         max_D < 2e-3 and max_dQ < 0.015,
         f"max|D|={max_D:.2e} (<2e-3), max|Q-1|={max_dQ:.4f} (<0.015) across {len(all_surv_retuned)} surviving equilibria "
         f"(N=128 survived: {[r['label'] for r in surv_n128]})")

    # Gate 5A-2: Strict ascending energy ordering E(a1) < E(a2) < ... < E(inf) and uB_min -> 1 across surviving equilibria
    n128_by_lbl = {r["label"]: r for r in n128_rows}
    surv_n128_asc = sorted(surv_n128, key=lambda r: float("inf") if r["alpha_B"] is None else r["alpha_B"])
    E_seq_128 = [r["E"] for r in surv_n128_asc]
    uB_seq_128 = [r["uB_min"] for r in surv_n128_asc]
    ok_mono_128 = all(E_seq_128[i] < E_seq_128[i + 1] for i in range(len(E_seq_128) - 1))
    ok_uB_128 = all(uB_seq_128[i] <= uB_seq_128[i + 1] for i in range(len(uB_seq_128) - 1))
    surv_vphi_asc = sorted([r for r in cliff_vphi if r.get("survived")], key=lambda r: r["alpha_B"])
    ok_mono_64 = all(surv_vphi_asc[i]["E"] < surv_vphi_asc[i + 1]["E"] for i in range(len(surv_vphi_asc) - 1))
    gate("5A-2_strict_monotonic_energy_and_uB",
         ok_mono_128 and ok_uB_128 and ok_mono_64,
         f"N=128 surviving {[r['label'] for r in surv_n128_asc]} E={[round(e,2) for e in E_seq_128]}, "
         f"uB_min={[round(u,6) for u in uB_seq_128]}; N=64 ascending E strictly monotonic={ok_mono_64}")

    # Gate 5A-3: Strict agreement (< 1e-4) of N=64 alpha_B=64, phi^12 with Stage 0 pathB_vphi_sweep_N64.json
    ok_s0 = True
    s0_diffs = {}
    if STAGE0_SWEEP_JSON.is_file():
        s0_data = json.loads(STAGE0_SWEEP_JSON.read_text(encoding="utf-8"))
        s0_rows = s0_data if isinstance(s0_data, list) else s0_data.get("rows", s0_data.get("sweep", []))
        for target_lbl, target_aB in [("64", 64.0), ("phi^12", PHI ** 12)]:
            match = [x for x in s0_rows if x.get("alpha_B") is not None and abs(float(x["alpha_B"]) - target_aB) < 0.5]
            if match and target_lbl in vphi_by_lbl:
                e_s0 = float(match[0]["E_vphi"])
                b_s0 = float(match[0]["beta_vphi"])
                e_cur = vphi_by_lbl[target_lbl]["E"]
                rel_d = abs(e_cur - e_s0) / e_s0
                # Also verify direct evaluation at Stage 0's exact beta_vphi to separate stopping-tolerance vs solver drift
                mc0, uA0, uB0, C0 = saved_states[target_lbl]
                _, _, _, _, r_b0, _, _ = relax_4field(
                    g64, mc0, uA0, uB0, C0, b_s0, alpha_B=target_aB, gamma_B=target_aB, max_iter=1200, gtol=1e-8
                )
                rel_d_exact_b = abs(float(r_b0["E"]) - e_s0) / e_s0
                s0_diffs[target_lbl] = {
                    "E_stage0": e_s0, "E_stage5_vphi": e_cur, "rel_diff_vphi": rel_d,
                    "E_at_stage0_beta": float(r_b0["E"]), "rel_diff_at_stage0_beta": rel_d_exact_b,
                }
                if rel_d_exact_b >= 1e-4:
                    ok_s0 = False
    gate("5A-3_stage0_N64_repro",
         ok_s0 and len(s0_diffs) == 2,
         f"N=64 vs Stage 0 (strict < 1e-4 at Stage 0 beta_vphi): {s0_diffs}")

    # Richardson extrapolation N=64 -> N=128 for J4B/J2a (assuming O(h^2): extrap = (4*v128 - v64)/3)
    rich = {}
    for lbl in ("64", "phi^10", "phi^12"):
        if lbl in vphi_by_lbl and lbl in n128_by_lbl:
            j64 = vphi_by_lbl[lbl]["J4B_over_J2a"]
            j128 = n128_by_lbl[lbl]["J4B_over_J2a"]
            j_ext = (4.0 * j128 - j64) / 3.0
            rich[lbl] = {
                "J4B_J2a_N64": j64,
                "J4B_J2a_N128": j128,
                "J4B_J2a_Richardson": j_ext,
                "pct_vs_LSC_N64": 100.0 * (j64 / LSC_TARGET - 1.0),
                "pct_vs_LSC_N128": 100.0 * (j128 / LSC_TARGET - 1.0),
                "pct_vs_LSC_Richardson": 100.0 * (j_ext / LSC_TARGET - 1.0),
            }
    # Also for inf baseline
    j64_inf = float(obs64_mh["lsc_B"])
    j128_inf = row_inf_128["J4B_over_J2a"]
    j_ext_inf = (4.0 * j128_inf - j64_inf) / 3.0
    rich["inf"] = {
        "J4B_J2a_N64": j64_inf,
        "J4B_J2a_N128": j128_inf,
        "J4B_J2a_Richardson": j_ext_inf,
        "pct_vs_LSC_N64": 100.0 * (j64_inf / LSC_TARGET - 1.0),
        "pct_vs_LSC_N128": 100.0 * (j128_inf / LSC_TARGET - 1.0),
        "pct_vs_LSC_Richardson": 100.0 * (j_ext_inf / LSC_TARGET - 1.0),
    }

    print("\n  [E] N=64 -> N=128 Continuum LSC Diagnostic (non-gating):", flush=True)
    for lbl in ("64", "phi^10", "phi^12", "inf"):
        if lbl in rich:
            rr = rich[lbl]
            print(f"    {lbl:>6s}: N=64 {rr['J4B_J2a_N64']:.5f} ({rr['pct_vs_LSC_N64']:+.2f}%) -> "
                  f"N=128 {rr['J4B_J2a_N128']:.5f} ({rr['pct_vs_LSC_N128']:+.2f}%) -> "
                  f"Rich {rr['J4B_J2a_Richardson']:.5f} ({rr['pct_vs_LSC_Richardson']:+.2f}%)", flush=True)

    summary = {
        "runtime_sec": round(time.time() - t_all, 2),
        "alpha_B_crit_N64_fixed_beta_surviving": crit_fb_lo,
        "alpha_B_crit_N64_fixed_beta_collapsing": crit_fb_hi_fail,
        "alpha_B_crit_N64_lower_surviving": crit_vp_lo,
        "alpha_B_crit_N64_upper_collapsing": crit_vp_hi_fail,
        "gates": GATES,
        "cliff_N64_fixed_beta": cliff_fixed_beta,
        "cliff_N64_vphi": cliff_vphi,
        "continuum_N128_vphi": n128_rows,
        "N128_alpha64_trace": n128_64_trace,
        "richardson_LSC_diagnostic": rich,
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved -> {OUT_JSON.relative_to(REPO_ROOT)} ({summary['runtime_sec']} s)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Run 1x N=64 and 1x N=128 timing smoke test only")
    args = ap.parse_args()
    if args.smoke:
        run_smoke_test()
    else:
        run_full_task51()


if __name__ == "__main__":
    main()
