#!/usr/bin/env python3.11
"""stage1_subgroup_and_dark_audit.py -- Stage 1 audit for the E_8 dual-condensate programme.

Brief: notes/e8_dual_condensate_programme/01_stage1_dark_sector_and_2T_quarks.md
Outputs: notes/e8_dual_condensate_programme/stage1/data/stage1_subgroup_and_dark_audit/stage1_summary.json

Audits:
  Task 1.1: Exact group-theoretic structure of 2T (5 copies), 2D_5 (6 copies), and 2D_3 (10 copies,
            6+4 split) under the E_8 twin pair (2I_A, 2I_B), Out(2I_A), and Stage 0's cubic H_rel
            locking potential V_lock = eps_lock*(I_3(H_rel) + 1):
            - 5-way bijection: 5 copies of 2T <-> 5 twin 600-cells <-> 5 global minima of I_3;
            - Exact restriction of the Z_4 dark-number abelianization Hom(2D_n, U(1)) = Z_4 onto
              H cap 2T_fixed for both the 4 (Z_6-aligned) and 6 (Z_4-aligned) families of 2D_3, and 2D_5;
            - Twisted vacuum-jump orbits |H.(H_rel=1)| and exact S^3 geodesic barrier height Delta I_3
              between distinct minima of I_3;
            - Exact check against Paper XVI Prop. P16:prop:five_copies and Paper XXI/XXII ADM r = 5/6.
  Task 1.2: Heavy Q_B != 0 dark-knot mass scaling (Derrick scaling E_cl ~ sqrt(alpha_B) vs EW/tower [I])
            and BBN / SIDM relic caveats across Path A (v_B/v_A = phi) and Path B (alpha_B = 64, phi^10, phi^12).
  Task 1.3: Paper VII / Paper XXII cosmology, chameleon/Vainshtein screening, and 5-vacuum domain-wall check.

Tags: [E] exact verified math/numerics; [I] physical identification; [O] open; [C] cited.
"""

import itertools
import json
import math
import os
import sys

import numpy as np
import sympy as sp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
STAGE0_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "stage0"))
DATA_DIR = os.path.join(SCRIPT_DIR, "data", "stage1_subgroup_and_dark_audit")
if STAGE0_DIR not in sys.path:
    sys.path.insert(0, STAGE0_DIR)

from stage0_eft_audit import PHI, MU_SOL, LAM_SOL, qmul, qconj, icosians, find, lr_matrix, sym_cubic_basis

GATES = []


def gate(name, ok, detail=""):
    GATES.append((name, bool(ok), detail))
    print(f'    GATE {name}: {"PASS" if ok else "FAIL"}  {detail}')
    return ok


def hdr(s):
    print("\n" + "=" * 100 + f"\n{s}\n" + "=" * 100)


def build_group_tables(U, S):
    key = lambda q: tuple(np.round(q, 5))
    idx_of = {key(u): i for i, u in enumerate(U)}
    mul_tbl = [[idx_of[key(qmul(U[i], U[j]))] for j in range(120)] for i in range(120)]
    inv_idx = [idx_of[key(qconj(U[i]))] for i in range(120)]
    id_i = idx_of[key(np.array([1.0, 0.0, 0.0, 0.0]))]
    neg_i = idx_of[key(np.array([-1.0, 0.0, 0.0, 0.0]))]
    setB = {key(s) for s in S}
    alpha_idx = [idx_of[key(np.array([s[0], -s[1], -s[3], -s[2]]))] for s in S]

    def gen_sub(gens):
        G = {id_i}
        q = list(gens)
        G.update(gens)
        while q:
            a = q.pop()
            for b in list(G):
                for c in (mul_tbl[a][b], mul_tbl[b][a]):
                    if c not in G:
                        G.add(c)
                        q.append(c)
        return frozenset(G)

    def elem_order(i):
        c, k = i, 1
        while c != id_i:
            c = mul_tbl[c][i]
            k += 1
        return k

    orders = [elem_order(i) for i in range(120)]
    return dict(key=key, idx_of=idx_of, mul=mul_tbl, inv=inv_idx, id_i=id_i, neg_i=neg_i,
                setB=setB, alpha=alpha_idx, gen_sub=gen_sub, orders=orders)


def build_I3_tensor(U, S):
    """Exact Reynolds-averaged cubic invariant I_3 on S^3 under twisted action H -> g H sigma(g)^-1."""
    tw = [lr_matrix(g, s) for g, s in zip(U, S)]
    basis = sym_cubic_basis()
    inv = []
    for T in basis:
        R = sum(np.einsum("ai,bj,ck,abc->ijk", Mg, Mg, Mg, T) for Mg in tw) / len(tw)
        if np.linalg.norm(R) > 1e-9:
            inv.append(R.ravel())
    Tinv = inv[int(np.argmax([np.linalg.norm(v) for v in inv]))].reshape(4, 4, 4)
    # Normalize so I_3(1) = -1.0 exactly
    f_raw = lambda x: float(np.einsum("ijk,i,j,k->", Tinv, x, x, x))
    one = np.array([1.0, 0.0, 0.0, 0.0])
    Tinv = Tinv * (-1.0 / f_raw(one))
    return Tinv, tw


def commutator_subgroup(H, tbl):
    mul, inv = tbl["mul"], tbl["inv"]
    comms = {mul[mul[mul[a][b]][inv[a]]][inv[b]] for a in H for b in H}
    return tbl["gen_sub"](comms)


def abelianization_image_order(sub, H, tbl):
    """Order of the image of subgroup `sub` subset H in the abelianization H / [H, H]."""
    D = commutator_subgroup(H, tbl)
    mul = tbl["mul"]
    cosets = {frozenset(mul[x][d] for d in D) for x in sub}
    return len(cosets)


def task11(U, S, tbl):
    hdr("TASK 1.1  2T (5 copies), 2D_5 (6 copies), 2D_3 (6+4 split), Z_4 dark parity & I_3 barrier")
    mul, inv, orders = tbl["mul"], tbl["inv"], tbl["orders"]
    gen_sub = tbl["gen_sub"]
    H_2T_fixed = frozenset(i for i in range(120) if tbl["key"](U[i]) in tbl["setB"])

    ord10 = [i for i in range(120) if orders[i] == 10]
    ord6 = [i for i in range(120) if orders[i] == 6]
    ord4 = [i for i in range(120) if orders[i] == 4]

    def conj_class(tord, p1, p2):
        seed = next(gen_sub([a, b]) for a in p1 for b in p2 if len(gen_sub([a, b])) == tord)
        return sorted(
            {frozenset(mul[mul[g][x]][inv[g]] for x in seed) for g in range(120)},
            key=lambda G: sorted(G),
        )

    c2T = conj_class(24, ord6, ord4)
    c2D5 = conj_class(20, ord10, ord4)
    c2D3 = conj_class(12, ord6, ord4)

    # 1. Exact 5-way bijection: 5 copies of 2T <-> 5 twin 600-cells <-> 5 minima of I_3(H_rel)
    Tinv, tw = build_I3_tensor(U, S)
    f_I3 = lambda x: float(np.einsum("ijk,i,j,k->", Tinv, x, x, x))
    one = np.array([1.0, 0.0, 0.0, 0.0])
    vacua = []
    for i in range(120):
        v = qmul(U[i], qconj(S[i]))
        if not any(np.linalg.norm(v - w) < 1e-9 for w in vacua):
            vacua.append(v)
    stabs = []
    for v in vacua:
        st = frozenset(i for i in range(120) if np.linalg.norm(qmul(qmul(U[i], v), qconj(S[i])) - v) < 1e-8)
        stabs.append(st)
    gate("five_I3_vacua_biject_five_2T",
         len(vacua) == 5 and set(stabs) == set(c2T) and all(abs(f_I3(v) + 1.0) < 1e-12 for v in vacua),
         "5 global minima {g sigma(g)^-1} of I_3 have stabilizers = exact 5 conjugate copies of 2T")

    # Verify Paper XVI Prop P16:prop:five_copies: unique phi-free copy == H_2T_fixed, pairwise intersections = 6
    phi_free_copies = [G for G in c2T if all(
        all(abs(abs(c) - 0.5 * PHI) > 1e-5 and abs(abs(c) - 0.5 / PHI) > 1e-5 for c in U[x]) for x in G)]
    pair_inters = sorted({len(G1 & G2) for i, G1 in enumerate(c2T) for G2 in c2T[i + 1:]})
    gate("matches_Paper16_five_copies",
         len(phi_free_copies) == 1 and phi_free_copies[0] == H_2T_fixed and pair_inters == [6],
         "unique phi-free 2T == Fix(sigma) == Stab(H_rel=1); all pairwise intersections have order 6")

    # 2. Exact geodesic barrier height Delta I_3 between any two distinct minima of I_3 on S^3
    dots = sorted({round(float(np.dot(vacua[i], vacua[j])), 6) for i in range(5) for j in range(i + 1, 5)})
    gate("five_vacua_regular_4simplex", dots == [-0.25], f"all pairwise inner products = {dots} (exact regular 4-simplex in R^4!)")
    # Geodesic x(t) = (sin((1-t)*th)*v0 + sin(t*th)*v1) / sin(th), th = arccos(-1/4)
    th = math.acos(-0.25)
    ts = np.linspace(0.0, 1.0, 2001)
    v0, v1 = vacua[0], vacua[1]
    curve = (np.sin((1.0 - ts) * th)[:, None] * v0 + np.sin(ts * th)[:, None] * v1) / math.sin(th)
    I3_curve = np.einsum("ijk,ni,nj,nk->n", Tinv, curve, curve, curve)
    mid_val = float(I3_curve[len(ts) // 2])
    peak_val = float(I3_curve.max())
    # Exact analytical midpoint: (v0+v1)/|v0+v1|, I_3(midpoint) = -sqrt(6)/9, Delta I_3 = 1 - sqrt(6)/9
    vmid = (v0 + v1) / np.linalg.norm(v0 + v1)
    mid_exact = f_I3(vmid)
    mid_closed = -math.sqrt(6.0) / 9.0
    barrier_dI3 = peak_val - (-1.0)
    print(f"  [E] Regular 4-simplex vacua of I_3 on S^3: pairwise dot = -1/4 (angle {math.degrees(th):.2f} deg).")
    print(f"  [E] Geodesic barrier between any two vacua: I_3(min) = -1 -> I_3(mid) = -sqrt(6)/9 = {mid_exact:+.6f} "
          f"=> Delta(I_3) = 1 - sqrt(6)/9 = {barrier_dI3:.6f} > 0.")
    gate("I3_intervacuum_barrier_positive",
         barrier_dI3 > 0.5 and abs(mid_val - mid_exact) < 1e-10 and abs(mid_exact - mid_closed) < 1e-12,
         f"Delta I_3 = 1 - sqrt(6)/9 = {barrier_dI3:.6f} (exact closed form err={abs(mid_exact-mid_closed):.1e})")

    # 3. Exact Z_4 abelianization restriction & twisted vacuum-jump orbits for 2D_3 (10 copies) & 2D_5 (6 copies)
    results = {}
    for name, fam in [("2T", c2T), ("2D_5", c2D5), ("2D_3", c2D3)]:
        ab_ord = len(fam[0]) // len(commutator_subgroup(fam[0], tbl))
        rows = []
        for H in fam:
            inter = H & H_2T_fixed
            inter_ord = len(inter)
            inter_max_el_ord = max(orders[x] for x in inter)
            inter_type = f"Z_{inter_max_el_ord}" if inter_max_el_ord == inter_ord else (
                "2T" if inter_ord == 24 else f"ord{inter_ord}")
            z_img = abelianization_image_order(inter, H, tbl)
            # Twisted orbit of H_rel = 1 under H: {h sigma(h)^-1 : h in H}
            orb = []
            for h in H:
                v = qmul(U[h], qconj(S[h]))
                if not any(np.linalg.norm(v - w) < 1e-8 for w in orb):
                    orb.append(v)
            is_alpha_inv = (frozenset(tbl["alpha"][x] for x in H) == H)
            rows.append(dict(
                inter_ord=inter_ord, inter_type=inter_type, ab_ord=ab_ord,
                ab_img_ord=z_img, vac_orbit_sz=len(orb), alpha_inv=is_alpha_inv,
            ))
        # Group summary
        summary = {}
        for r in rows:
            k = (r["inter_ord"], r["inter_type"], r["ab_img_ord"], r["vac_orbit_sz"], r["alpha_inv"])
            summary[k] = summary.get(k, 0) + 1
        results[name] = dict(count=len(fam), ab_ord=ab_ord, summary=[
            dict(copies=cnt, inter_ord=k[0], inter_type=k[1], ab_img_ord=k[2],
                 vac_orbit_sz=k[3], alpha_inv=k[4]) for k, cnt in sorted(summary.items())
        ])
        print(f"\n  [E] {name} ({len(fam)} copies, order {len(fam[0])}, abelianization |H/[H,H]| = {ab_ord}):")
        for s in results[name]["summary"]:
            print(f"      {s['copies']:2d} copies: H cap 2T_fixed = {s['inter_type']:4s} (ord {s['inter_ord']:2d}), "
                  f"image in H/[H,H] has order {s['ab_img_ord']}/{ab_ord}, "
                  f"vac-jump orbit = {s['vac_orbit_sz']}/5, alpha-inv = {s['alpha_inv']}")

    # Verify the exact 6+4 split of 2D_3 (and that alpha-invariance splits independently: 4+2 and 2+2!)
    s_2D3 = results["2D_3"]["summary"]
    n_z4 = sum(r["copies"] for r in s_2D3 if r["inter_type"] == "Z_4" and r["ab_img_ord"] == 4 and r["vac_orbit_sz"] == 3)
    n_z6 = sum(r["copies"] for r in s_2D3 if r["inter_type"] == "Z_6" and r["ab_img_ord"] == 2 and r["vac_orbit_sz"] == 2)
    n_a_z4 = sum(r["copies"] for r in s_2D3 if r["inter_type"] == "Z_4" and r["alpha_inv"])
    n_a_z6 = sum(r["copies"] for r in s_2D3 if r["inter_type"] == "Z_6" and r["alpha_inv"])
    ok_2D3_split = (n_z4 == 6 and n_z6 == 4 and n_a_z4 == 2 and n_a_z6 == 2)
    gate("2D3_6plus4_Z4_restriction_split", ok_2D3_split,
         "6 Z_4-copies (full Z_4 dark charge in 2T, 3-vac jump; 2 alpha-fixed + 4 swapped) + "
         "4 Z_6-copies (Z_4 generator OUTSIDE 2T, 2-vac jump; 2 alpha-fixed + 2 swapped)")

    s_2D5 = results["2D_5"]["summary"]
    ok_2D5_all = (
        len(s_2D5) == 1
        and s_2D5[0] == dict(copies=6, inter_ord=4, inter_type="Z_4", ab_img_ord=4, vac_orbit_sz=5, alpha_inv=False)
    )
    gate("2D5_democratic_transitive_5vac", ok_2D5_all,
         "all 6 copies of 2D_5 have Z_4 cap 2T (full Z_4 image) and act TRANSITIVELY on all 5 vacua of I_3!")

    # Paper XXI/XXII ADM abundance check (central-charge ratio invariant!)
    c_SO10, c_SO14, c_E6 = sp.Integer(5), sp.Integer(7), sp.Integer(6)
    r_D3 = c_SO10 / c_E6
    r_D5 = c_SO14 / c_E6
    gate("Paper21_22_central_charge_r_invariant", r_D3 == sp.Rational(5, 6) and r_D5 == sp.Rational(7, 6),
         f"r(2D_3) = c(SO(10)_1)/c((E_6)_1) = {r_D3}, r(2D_5) = {r_D5} (independent of copy multiplicity)")
    return dict(barrier_dI3=barrier_dI3, mid_exact=mid_exact, subgroups=results)


def task12():
    hdr("TASK 1.2  Heavy Q_B != 0 dark knots inside psi_B: Derrick mass scaling [E/I] & BBN/SIDM caveats [O]")
    # Exact Derrick scaling of a Q_B = 1 soliton in psi_B:
    # Kinetic term: 4 mu_B |D psi_B|^2 = 4 mu alpha_B (|grad u_B|^2 + (1/4) u_B^2 |grad n_B|^2 + u_B^2 |C_B|^2)
    # Shared Maxwell/Skyrme term: lam |H_B + 2 curl C_B|^2  (or separate lam_B = lam).
    # Under dilation R -> s R: E_2(s) = s * E_2 (scales ~ alpha_B), E_4(s) = E_4 / s (scales ~ lam).
    # => R_eq ~ sqrt(lam / (mu alpha_B)),  E_eq = 2 sqrt(E_2 E_4) ~ sqrt(alpha_B) * E_1(psi_A)!
    # Note: if psi_B instead carries a scaled quartic/Skyrme coefficient lam_B = alpha_B * lam (matching v_B),
    # then E_eq scales as alpha_B = (v_B/v_A)^2 in dimensionless solver units (or v_B/v_A in 3+1D canonical mass units).
    # Check dimensional analysis in 3+1D:
    # In 3+1D canonical units: [psi] = M^1, [v] = M^1, [lam_Skyrme] = M^0 (dimensionless 1/e^2!).
    # Therefore E_soliton = (v / e) * E_dimless  =>  E(Q_B = 1) / E(Q_A = 1) = (v_B / v_A) * (e_A / e_B) = sqrt(alpha_B) EXACTLY!
    vA, vB, eA, eB, R = sp.symbols("v_A v_B e_A e_B R", positive=True)
    E2 = vB**2 * R
    E4 = 1 / (eB**2 * R)
    R_opt = sp.solve(sp.diff(E2 + E4, R), R)[0]
    E_opt = sp.simplify((E2 + E4).subs(R, R_opt))
    ratio_exact = sp.simplify(E_opt / E_opt.subs({vB: vA, eB: eA}))
    gate("derrick_3d_soliton_mass_scaling",
         sp.simplify(ratio_exact - (vB / vA) * (eA / eB)) == 0,
         f"exact 3+1D Derrick mass ratio M(Q_B=1)/M(Q_A=1) = {ratio_exact} (= sqrt(alpha_B) at e_B=e_A, mu_B=mu_A)")

    me_MeV = 0.51099895
    mp_GeV = 0.938272
    m_ew_GeV = 246.22
    print("  [E] Exact 3+1D Derrick scaling (fixed dimensionless e_B = e_A): M(Q_B=1)/M(Q_A=1) = v_B/v_A = sqrt(alpha_B).")
    print("  [I] Mapping dimensionless soliton energy E_cl to physical GeV is an AUTHOR identification:")
    print("      * Column (i)  [I]: classical ratio x m_e  (if Q_A=1 sets m_e directly without tower exponent);")
    print("      * Column (ii) [I]: classical ratio x m_p  (if heavy hadronic/DM scale ~ 1 GeV anchors the ratio);")
    print("      * Column (iii)[I]: EW-anchored VEV v_B    (if v_A ~ 174 GeV in Regime II, noting Task 0.1(b) obstruction).")
    print(f"  {'Benchmark':>18} {'alpha_B':>8} {'v_B/v_A':>8} {'(i) x m_e':>12} {'(ii) x m_p':>12} {'(iii) x v_A':>13}  BBN/relic note [I/O]")
    benchmarks = [
        ("Path A (phi)", PHI**2, PHI, "MeV-scale under (i) -> BBN/CMB risk if thermally populated!"),
        ("Path B (64)", 64.0, 8.0, "4.1 MeV under (i) -> STILL MeV-scale; 7.5 GeV under (ii) (ADM range!)"),
        ("Path B (phi^10)", PHI**10, PHI**5, "5.7 MeV under (i); 10.4 GeV under (ii); 1.9 TeV under (iii)"),
        ("Path B (phi^12)", PHI**12, PHI**6, "9.2 MeV under (i); 16.8 GeV under (ii); 3.1 TeV under (iii)"),
        ("Path B (phi^18)", PHI**18, PHI**9, "38.8 MeV under (i); 71.3 GeV under (ii); 13.2 TeV under (iii)"),
    ]
    rows = []
    for name, aB, rB, note in benchmarks:
        m1 = rB * me_MeV
        m2 = rB * mp_GeV
        m3 = rB * (m_ew_GeV / math.sqrt(2.0))
        print(f"  {name:>18} {aB:8.2f} {rB:8.3f} {m1:9.2f} MeV {m2:9.2f} GeV {m3:9.1f} GeV  {note}")
        rows.append(dict(name=name, alpha_B=aB, vB_over_vA=rB, m_x_me_MeV=m1, m_x_mp_GeV=m2, m_x_vA_GeV=m3))

    # Critical physical note on BBN & Paper XXI ADM:
    print("\n  [I/O] CRITICAL STAGE 1 FINDING ON Q_B != 0 DARK KNOTS:")
    print("      1. Under scaling (i) (x m_e), BOTH Path A (0.83 MeV) AND Path B at alpha_B = 64..322 (4..9 MeV)")
    print("         sit in the 0.8-10 MeV window: safe from BBN ONLY if Q_B = 1 knots are NOT thermally produced")
    print("         (e.g. non-thermal topological freeze-out with tiny portal sin^2(theta) ~ 10^-9 keeps psi_B out of")
    print("         thermal equilibrium with SM plasma below T_reh, OR Q_B = 1 annihilates efficiently via B_mu/H_rel!).")
    print("      2. Under Paper XXI/XXII's ADM co-genesis, the dark matter candidate is the 2D_3 (SO(10)_1) sector")
    print("         at m_dark ~ 5-6 GeV (NOT Q_B = 1 knots in psi_B!). Notably, if Q_B = 1 knots exist as a SECOND")
    print("         stable species (conserved pi_3(S^3_B) = Z), they must NOT overclose Omega_DM = 0.265.")
    print("      3. Bullet Cluster SIDM bound (sigma/m < 1 cm^2/g ~ 4.6e3 GeV^-3): a Q_B = 1 soliton of radius")
    print("         R_B ~ R_A / sqrt(alpha_B) has geometric cross section sigma_geom ~ pi R_B^2 ~ pi R_A^2 / alpha_B,")
    print("         so sigma/m scales as alpha_B^(-3/2) — stiff Path B (alpha_B = phi^12 = 322) suppresses geometric")
    print("         self-interaction by ~5800x relative to a psi_A soliton!")
    return rows


def task13():
    hdr("TASK 1.3  Paper VII / Paper XXII Cosmology, Screening & 5-Vacuum Domain-Wall Audit")
    # 1. Exact check of Brans-Dicke parameter omega_BD = phi^12 / (3 beta*) and gamma = (1+w)/(2+w)
    beta_paper7 = 0.694425
    wBD = PHI**12 / (3.0 * beta_paper7)
    gamma_unscreened = (1.0 + wBD) / (2.0 + wBD)
    # Check what happens if Path B's retuned beta* were plugged into omega_BD = phi^12 / (3 beta*)!
    print(f"  [E] Paper VII baseline (ungauged beta* = {beta_paper7:.6f}): omega_BD = phi^12/(3 beta*) = {wBD:.2f}, "
          f"unscreened gamma = {gamma_unscreened:.5f} (screened inside r_V to Cassini > 43,000).")
    for lbl, bstar in [("Path B alpha_B=64 (retuned)", 1.77309),
                       ("Path B alpha_B=phi^10 (retuned)", 1.09942),
                       ("Path B alpha_B=phi^12 (retuned)", 0.84097)]:
        wB = PHI**12 / (3.0 * bstar)
        gB = (1.0 + wB) / (2.0 + wB)
        print(f"  [E] If Paper VII's omega_BD = phi^12/(3 beta*) uses {lbl:32s}: omega_BD = {wB:6.2f}, gamma = {gB:.5f}")

    # 2. Decoupling of heavy h_B & gapped H_rel from late-time cosmology / screening:
    print("\n  [E/I] Late-time cosmology & screening decoupling check:")
    print("      * u_B radial mode h_B: stiff & massive (M_{H,B} >> H_0; u_{B,min} > 0.99995 at alpha_B >= phi^10),")
    print("        with zero tree-level coupling to SM matter -> drops out of late-time DE thawing, galactic RAR,")
    print("        chameleon screening, and Vainshtein radius r_V.")
    print("      * H_rel triplet: gapped by V_lock = eps_lock*(I_3 + 1) with common mass m_rel = sqrt(5 eps_lock)/f_rel (f_rel^2 = 2 v_A^2 v_B^2/(v_A^2+v_B^2), Stage 5 §2.3);")
    print("        for any m_rel >> H_0 ~ 10^-33 eV (and m_rel >> 1/r_solar ~ 10^-18 eV), H_rel is exponentially")
    print("        Yukawa-suppressed at solar-system, galactic, and cosmological scales.")
    print("      * Paper XXII co-genesis (r = 5/6) & coherent-halo SIDM kernel S_eff: strictly invariant in Q_B = 0 vacuum,")
    print("        EXCEPT that Path B's retuned beta* (0.84 at phi^12 vs 0.694) shifts beta_* rho_c(T_c) by ~+21%,")
    print("        a small O(1) adjustment well inside Paper XXII's unpinned QGP-epoch window.")
    print("      * [O] COSMOLOGICAL DOMAIN-WALL HAZARD (from Task 1.1 & Stage 0):")
    print("        V_lock(H_rel) has 5 EXACTLY DEGENERATE global minima {g sigma(g)^-1} forming a regular 4-simplex")
    print("        with exact geodesic barrier Delta I_3 = 1 - sqrt(6)/9 = 0.727834 > 0. If 2I is a GLOBAL symmetry")
    print("        and symmetry breaking occurs AFTER inflation, Kibble-Zurek populates all 5 vacua -> stable")
    print("        cosmological domain walls that overclose the universe (Zeldovich-Kobzarev-Okun bound) unless:")
    print("          (a) 2I is a gauge/orbifold identification (all 5 vacua are gauge-equivalent = 1 physical vacuum!), OR")
    print("          (b) breaking happens BEFORE inflation (1 domain inflated past our horizon), OR")
    print("          (c) a tiny explicit bias lifts the 5-fold degeneracy.")
    gate("Paper7_omegaBD_positive_and_large", wBD > 100.0, f"omega_BD(Paper VII) = {wBD:.2f}, Path B phi^12 = {PHI**12/(3*0.84097):.2f}")
    return dict(wBD_paper7=wBD, wBD_phi12=PHI**12 / (3.0 * 0.84097))


def main():
    U, S = icosians()
    tbl = build_group_tables(U, S)
    r11 = task11(U, S, tbl)
    r12 = task12()
    r13 = task13()

    hdr("STAGE 1 GATE SUMMARY")
    all_ok = True
    for name, ok, det in GATES:
        all_ok = all_ok and ok
        print(f'  {"PASS" if ok else "FAIL"}  {name:38s} {det}')

    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, "stage1_summary.json")
    with open(out_path, "w") as fh:
        json.dump(dict(task11=r11, task12=r12, task13=r13,
                       gates=[dict(name=n, passed=ok, detail=d) for n, ok, d in GATES]), fh, indent=2)
    print(f"\nSaved {out_path}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
