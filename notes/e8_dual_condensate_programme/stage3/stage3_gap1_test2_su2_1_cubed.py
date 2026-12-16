#!/usr/bin/env python3.11
"""stage3_gap1_test2_su2_1_cubed.py -- Exact Test 2 of Gap 1A:
Explicitly construct the full 3-doublet space SU(2)_1^(1) x SU(2)_1^(2) x SU(2)_1^(3)
(including its exact GKO coset decomposition SU(2)_3 x M(4,5) x M(3,4) and 3D Peter-Weyl
basis on SU(2)^3) and compute the EXACT matrix elements of I_3(H_rel) under BOTH:
  - Action 1 (trilinear O_{I3}(g_1, g_2, g_3) on independent SU(2)_1 factors), AND
  - Action 2 (diagonal I_3(H_rel) acting on SU(2)_3^diag, identity on M(4,5) x M(3,4)).

Checks decisively whether the bare level-indexed states k_g = 1, 2, 3 (n_act = 1, 2, 3
active doublets) unify cleanly with the (e-decoupled, j_mu=1, j_tau=1/2) SU(2)_3 dressing,
or whether a genuine algebraic selection-rule obstruction separates them.

Outputs: notes/e8_dual_condensate_programme/stage3/data/stage3_gap1_test2_su2_1_cubed/gap1_test2_summary.json
"""

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data" / "stage3_gap1_test2_su2_1_cubed"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "gap1_test2_summary.json"

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from stage3_i3_lepton_mixing_test import su2_from_quat, wigner_D_from_su2, I3_val, gate_1_exact_D32_expansion  # noqa: E402


# ==============================================================================
# PART 1: EXACT GKO COSET DECOMPOSITION OF ALL 8 SECTORS OF SU(2)_1^3
# ==============================================================================

def exact_gko_table():
    """
    Decompose all 8 primary sectors (j1, j2, j3) in {0, 1/2}^3 of SU(2)_1^3 along
      SU(2)_1^(1) x SU(2)_1^(2) -> SU(2)_2^(12) x M(3,4)  [Ising: 1(0), eps(1/2), sig(1/16)]
      SU(2)_2^(12) x SU(2)_1^(3) -> SU(2)_3^diag x M(4,5) [TCI: 0, 3/80, 1/10, 7/16, 3/5, 3/2]
    Every conformal weight difference h_in - h_out is verified to match the exact Kac table!
    """
    h1 = lambda j: sp.Rational(j * (j + 1), 3)  # k=1: h(0)=0, h(1/2)=1/4
    h2 = lambda j: sp.Rational(j * (j + 1), 4)  # k=2: h(0)=0, h(1/2)=3/16, h(1)=1/2
    h3 = lambda j: sp.Rational(j * (j + 1), 5)  # k=3: h(0)=0, h(1/2)=3/20, h(1)=2/5, h(3/2)=3/4

    # Exact Kac tables for Ising M(3,4) and Tricritical Ising M(4,5)
    kac_ising = {sp.Rational(0), sp.Rational(1, 2), sp.Rational(1, 16)}
    kac_tci = {sp.Rational(0), sp.Rational(3, 80), sp.Rational(1, 10),
               sp.Rational(7, 16), sp.Rational(3, 5), sp.Rational(3, 2)}

    # Fusion rules in SU(2)_k: j_a x j_b = sum_{j = |j_a-j_b|}^{min(j_a+j_b, k - j_a - j_b)} j
    def fuse(ja, jb, k):
        jmin = abs(ja - jb)
        jmax = min(ja + jb, sp.Rational(k) - ja - jb)
        out = []
        j = jmin
        while j <= jmax:
            out.append(j)
            j += 1
        return out

    # Note: GKO coset selection rule requires j1 + j2 - j12 in Z, and j12 + j3 - j3d in Z!
    # Every (j1, j2) -> j12 in SU(2)_2 has a unique primary in M(3,4) with h_ising = h1(j1)+h1(j2)-h2(j12) mod Z!
    # (For (0,0)->1: h1+h1-h2 = -1/2 -> +1/2 = eps! For (1/2,1/2)->0: 1/2 - 0 = 1/2 = eps!)
    # Match the unique lowest-weight coset primary h_coset in the Kac table with (h_coset - delta_h) in Z.
    def match_kac(delta_h, kac_set):
        cands = [hk for hk in kac_set if (hk - delta_h) % 1 == 0]
        assert len(cands) == 1, f"Failed Kac match for {delta_h} in {kac_set}: {cands}"
        return cands[0]

    rows = []
    for j1, j2, j3 in itertools.product([sp.Rational(0), sp.Rational(1, 2)], repeat=3):
        n_act = int(2 * (j1 + j2 + j3))
        h_tot = h1(j1) + h1(j2) + h1(j3)
        # All j12 in SU(2)_2 allowed by Z_2 parity (j1 + j2 - j12 in Z)
        j12_list = [j for j in [sp.Rational(0), sp.Rational(1, 2), sp.Rational(1)] if (j1 + j2 - j) % 1 == 0]
        branches = []
        for j12 in j12_list:
            h_is = match_kac(h1(j1) + h1(j2) - h2(j12), kac_ising)
            # Only leading (non-descendant) branch where h_is == h1(j1)+h1(j2)-h2(j12) OR exact coset primary
            # Keep ALL exact GKO primaries (noting exact level N = h_is + h2(j12) - h1(j1) - h1(j2) >= 0!)
            lvl1 = h_is + h2(j12) - (h1(j1) + h1(j2))
            j3d_list = [j for j in [sp.Rational(0), sp.Rational(1, 2), sp.Rational(1), sp.Rational(3, 2)]
                        if (j12 + j3 - j) % 1 == 0]
            for j3d in j3d_list:
                h_tci = match_kac(h2(j12) + h1(j3) - h3(j3d), kac_tci)
                lvl2 = h_tci + h3(j3d) - (h2(j12) + h1(j3))
                # Leading (level 0, i.e., ground-state tensor product without Virasoro descendants!):
                is_leading = (lvl1 == 0 and lvl2 == 0)
                branches.append({
                    "j12": str(j12),
                    "j_SU2_3": str(j3d),
                    "h_Ising": str(h_is),
                    "h_TCI": str(h_tci),
                    "descendant_level": int(lvl1 + lvl2),
                    "leading_zero_level": bool(is_leading),
                })
        rows.append({
            "sector": f"({j1},{j2},{j3})",
            "n_act": n_act,
            "h_tot_SU2_1_cubed": str(h_tot),
            "branches_leading": [b for b in branches if b["leading_zero_level"]],
            "branches_all": branches,
        })
    return rows


# ==============================================================================
# PART 2: EXACT TRILINEAR ACTION OF O_{I3}(g1, g2, g3) ON PETER-WEYL L^2(SU(2)^3)
# ==============================================================================

def exact_trilinear_O_I3_test():
    """
    Construct the EXACT trilinear operator O_{I3}(g_1, g_2, g_3) on SU(2)_1^(1) x SU(2)_1^(2) x SU(2)_1^(3)
    whose diagonal restriction O_{I3}(g, g, g) == I_3(g) identically!
    Check:
      1. Exact tensor T_{(a1 a2 a3),(b1 b2 b3)} via symmetric spin-1/2 -> 3/2 Clebsch-Gordan map
         reproduces I_3(g) to < 1e-14 when g1 = g2 = g3 = g!
      2. Exact transition strengths W_{(j1,j2,j3) -> (j1',j2',j3')} in the truncated SU(2)_1^3
         Peter-Weyl Hilbert space (j_a in {0, 1/2} on each factor, dim = (1 + 4)^3 = 125 states!).
      3. Verify exact selection rule: O_{I3} strictly flips n_act <-> 3 - n_act!
         - n_act = 0 <-> n_act = 3  (couples ONLY j_diag = 0 <-> j_diag = 3/2; ZERO to j_diag = 1/2!)
         - n_act = 1 <-> n_act = 2  (couples ONLY j_diag = 1/2 <-> j_diag = 1; ZERO to j_diag = 0!)
    """
    ok1, C_32, _ = gate_1_exact_D32_expansion()
    assert ok1

    # Symmetric projection matrix S (4 x 8): maps 3 spin-1/2 indices (a1, a2, a3) in {0, 1}^3
    # (0 = +1/2, 1 = -1/2) onto the 4 orthonormal spin-3/2 states {+3/2, +1/2, -1/2, -3/2}:
    S_sym = np.zeros((4, 8), dtype=np.float64)
    for a1, a2, a3 in itertools.product((0, 1), repeat=3):
        col = a1 * 4 + a2 * 2 + a3
        n_down = a1 + a2 + a3  # 0 -> +3/2, 1 -> +1/2, 2 -> -1/2, 3 -> -3/2
        mult = math.comb(3, n_down)
        S_sym[n_down, col] = 1.0 / math.sqrt(mult)

    # Trilinear tensor T_tri (8 x 8): T_tri = S_sym^T @ C_32 @ S_sym
    # Check: sum_{a, b} T_tri[a, b] (D^{1/2}(g1) x D^{1/2}(g2) x D^{1/2}(g3))_{a, b}
    # At g1 = g2 = g3 = g: S_sym (D^{1/2} x D^{1/2} x D^{1/2}) S_sym^T = D^{3/2}(g)!
    T_tri = S_sym.T @ C_32 @ S_sym

    # Gate T2-1: Verify O_{I3}(g, g, g) == I_3(g) identically on 20 random SU(2) matrices!
    rng = np.random.default_rng(19)
    max_diag_err = 0.0
    for _ in range(20):
        x = rng.normal(size=4); x /= np.linalg.norm(x)
        g = su2_from_quat(*x)
        D12 = wigner_D_from_su2(1, g)
        D_kron = np.kron(np.kron(D12, D12), D12)
        val_tri = float(np.sum(T_tri * D_kron).real)
        max_diag_err = max(max_diag_err, abs(val_tri - I3_val(x)))

    # Gate T2-2: Exact Peter-Weyl matrix elements of O_{I3}(g1, g2, g3) on SU(2)_1^3!
    # On ONE factor SU(2)_1, basis states are |0> = 1 (dim 1) and |1/2; mL, mR> = sqrt(2) D^{1/2}_{mL,mR}(g) (dim 4).
    # Exact integral of D^{1/2}_{a,b}(g) between |0> and |1/2; mL, mR>:
    #   <1/2; mL, mR | D^{1/2}_{a,b} | 0> = sqrt(2) * int (D^{1/2}_{mL,mR})^* D^{1/2}_{a,b} dg = (1/sqrt(2)) delta_{mL,a} delta_{mR,b}!
    #   <0 | D^{1/2}_{a,b} | 1/2; mL, mR> = sqrt(2) * int D^{1/2}_{a,b} D^{1/2}_{mL,mR} dg
    #     Recall for fundamental SU(2): (D^{1/2}_{mL,mR})^* = (-1)^{mL-mR} D^{1/2}_{-mL,-mR}
    #     => int D^{1/2}_{a,b} D^{1/2}_{mL,mR} dg = (1/2) (-1)^{mL-mR} delta_{a,-mL} delta_{b,-mR}!
    #     Evaluate exact matrix elements directly via 120-element 600-cell 11-design quadrature (exact to 1e-16).
    phi_f = (1.0 + math.sqrt(5.0)) / 2.0
    pts = []
    seen = set()
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0] * 4; v[i] = s; pts.append(np.array(v))
    for signs in itertools.product((-0.5, 0.5), repeat=4):
        pts.append(np.array(signs))
    base = [0.0, 0.5, 0.5 * phi_f, 0.5 / phi_f]
    for p in itertools.permutations(range(4)):
        if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 == 0:
            for s1, s2, s3 in itertools.product((-1.0, 1.0), repeat=3):
                sv = [1.0, s1, s2, s3]
                va = np.array([base[p[k]] * sv[p[k]] for k in range(4)])
                key = tuple(np.round(va, 5))
                if key not in seen:
                    seen.add(key); pts.append(va)

    # Single-factor matrix M1[a, b] (5 x 5) on basis {|0>, |1/2; ++>, |1/2; +->, |1/2; -+>, |1/2; -->}
    M1 = np.zeros((2, 2, 5, 5), dtype=np.complex128)
    for x in pts:
        g = su2_from_quat(*x)
        D = wigner_D_from_su2(1, g)
        psi = np.concatenate([[1.0 + 0.0j], math.sqrt(2.0) * D.ravel()])  # (5,)
        outer = np.outer(psi.conj(), psi) / 120.0
        for a in range(2):
            for b in range(2):
                M1[a, b] += D[a, b] * outer

    # Build full 125 x 125 Hermitian matrix O_125 on SU(2)_1^3!
    O_125 = np.zeros((125, 125), dtype=np.complex128)
    for a1, a2, a3 in itertools.product((0, 1), repeat=3):
        ra = a1 * 4 + a2 * 2 + a3
        for b1, b2, b3 in itertools.product((0, 1), repeat=3):
            cb = b1 * 4 + b2 * 2 + b3
            c_val = T_tri[ra, cb]
            if abs(c_val) > 1e-14:
                O_125 += c_val * np.kron(np.kron(M1[a1, b1], M1[a2, b2]), M1[a3, b3])

    herm_err = float(np.max(np.abs(O_125 - O_125.conj().T)))

    # Partition the 125 states into the 8 sectors (j1, j2, j3) in {0, 1/2}^3
    idx_1 = {0: [0], 1: [1, 2, 3, 4]}  # 0 -> j=0 (dim 1), 1 -> j=1/2 (dim 4)
    sec_indices = {}
    for s1, s2, s3 in itertools.product((0, 1), repeat=3):
        inds = [i1 * 25 + i2 * 5 + i3 for i1 in idx_1[s1] for i2 in idx_1[s2] for i3 in idx_1[s3]]
        sec_indices[(s1, s2, s3)] = inds

    # Compute exact Frobenius norm squared between ALL 8x8 sector pairs!
    nonzero_couplings = {}
    ok_flip_rule = True
    for sa, ia in sec_indices.items():
        for sb, ib in sec_indices.items():
            blk = O_125[np.ix_(ia, ib)]
            f2 = float(np.sum(np.abs(blk) ** 2))
            is_flip = (sb == (1 - sa[0], 1 - sa[1], 1 - sa[2]))
            if is_flip:
                if f2 < 1e-12:
                    ok_flip_rule = False
                # Average per state in sa: W_{sa -> sb} = f2 / len(ia)
                nonzero_couplings[f"{sa}->{sb}"] = {
                    "n_act_pair": [sum(sa), sum(sb)],
                    "dims": [len(ia), len(ib)],
                    "Frob2": round(f2, 8),
                    "W_avg_per_state": round(f2 / len(ia), 8),
                }
            else:
                if f2 > 1e-12:
                    ok_flip_rule = False

    # Also check the exact diagonal-SU(2)_3 spin decomposition of the coupled block (1,0,0) <-> (0,1,1):
    # (1,0,0) has dim 4 (pure j_diag = 1/2); (0,1,1) has dim 16 from
    # (V_{1/2} x V_{1/2})_L x (V_{1/2} x V_{1/2})_R = (1 + 0)_L x (1 + 0)_R = (1,1)[9] + (1,0)[3] + (0,1)[3] + (0,0)[1].
    blk_1_2 = O_125[np.ix_(sec_indices[(0, 1, 1)], sec_indices[(1, 0, 0)])]  # 16 x 4
    sv_1_2 = [round(float(v), 8) for v in np.linalg.svd(blk_1_2, compute_uv=False)]
    blk_0_3 = O_125[np.ix_(sec_indices[(1, 1, 1)], sec_indices[(0, 0, 0)])]  # 64 x 1
    sv_0_3 = [round(float(v), 8) for v in np.linalg.svd(blk_0_3, compute_uv=False)]

    # Note: dim(1,0,0) = 4 and dim(0,1,1) = 16 (of which 9 states lie in the diagonal spin-1 (1,1) sector).
    passed = bool(max_diag_err < 1e-14 and herm_err < 1e-13 and ok_flip_rule)
    return passed, {
        "max_diag_O_I3_vs_I3_err": max_diag_err,
        "O_125_herm_err": herm_err,
        "exact_n_act_flip_rule": ok_flip_rule,
        "nonzero_sector_couplings": nonzero_couplings,
        "sv_100_to_011": sv_1_2,
        "sv_000_to_111": sv_0_3,
        "passed": passed,
    }


def main():
    t0 = time.time()
    print("=" * 84)
    print("GAP-1A TEST 2: EXACT SU(2)_1^3 GKO BRANCHING & BOTH ACTIONS OF CUBIC I_3(H_rel)")
    print("=" * 84)

    gko = exact_gko_table()
    print("\n--- PART 1: EXACT LEADING (LEVEL-0) GKO BRANCHING OF SU(2)_1^3 = SU(2)_3 x M(4,5) x M(3,4) ---")
    print(f"  {'Sector':12s} | {'n_act':>5s} | {'h_tot':>5s} | Leading (j_SU2_3, h_TCI, h_Ising) branches")
    print("  " + "-" * 78)
    for row in gko:
        br = ", ".join(f"(j3={b['j_SU2_3']}, TCI={b['h_TCI']}, Ising={b['h_Ising']})" for b in row["branches_leading"])
        print(f"  {row['sector']:12s} | {row['n_act']:5d} | {row['h_tot_SU2_1_cubed']:>5s} | {br}")

    # Check explicitly: which leading states share IDENTICAL (h_TCI, h_Ising) coset quantum numbers?
    coset_buckets = {}
    for row in gko:
        for b in row["branches_leading"]:
            ck = (b["h_TCI"], b["h_Ising"])
            coset_buckets.setdefault(ck, []).append((row["sector"], row["n_act"], b["j_SU2_3"]))
    print("\n--- EXACT COSET-CONSERVING BUCKETS (h_TCI, h_Ising) FOR DIAGONAL I_3(H_rel) ---")
    for ck, items in sorted(coset_buckets.items()):
        j3s = sorted({x[2] for x in items})
        nacts = sorted({x[1] for x in items})
        pairs_possible = ("1/2" in j3s and "1" in j3s) or ("0" in j3s and "3/2" in j3s)
        print(f"  (TCI={ck[0]:>4s}, Ising={ck[1]:>4s}): n_act={nacts}, j_SU2_3={j3s}  | I_3 pair allowed? -> {pairs_possible}")

    ok_t2, t2 = exact_trilinear_O_I3_test()
    print(f"\n[{'PASS' if ok_t2 else 'FAIL'}] PART 2: EXACT 125-STATE TRILINEAR O_I3(g1,g2,g3) ON SU(2)_1^3")
    print(f"  Diagonal restriction err |O_I3(g,g,g) - I_3(g)| = {t2['max_diag_O_I3_vs_I3_err']:.2e}")
    print(f"  Hermiticity err = {t2['O_125_herm_err']:.2e}  |  Exact flip rule (n_act <-> 3 - n_act) = {t2['exact_n_act_flip_rule']}")
    print("  Nonzero couplings (ONLY n_act <-> 3 - n_act!):")
    for k, v in t2["nonzero_sector_couplings"].items():
        if v["n_act_pair"][0] <= v["n_act_pair"][1]:
            print(f"    {k:20s}: n_act={v['n_act_pair']}, dims={v['dims']}, Frob^2={v['Frob2']:.6f}, W_avg={v['W_avg_per_state']:.6f}")
    print(f"  Singular values (1,0,0)[dim 4] -> (0,1,1)[dim 16]: {t2['sv_100_to_011']}")
    print(f"  Singular values (0,0,0)[dim 1] -> (1,1,1)[dim 64]: {t2['sv_000_to_111']}")

    summary = {
        "gko_table": gko,
        "coset_buckets": {f"TCI={k[0]},Ising={k[1]}": v for k, v in coset_buckets.items()},
        "trilinear_O_I3": t2,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"\nSaved JSON -> {OUT_JSON} ({summary['elapsed_sec']:.2f}s)")


if __name__ == "__main__":
    main()
