"""Physical units for the swap dynamics (author 2026-10-30): R0 (ring radius, Paper I's r) = reduced Compton wavelength,
E_torus = m_e c^2; completion (a'): inertia density = beta (rho0 + e) <1 - n1'^2> / c^2 (heavier where denser; beta = the
feedback length^2 supplies the lever arm, no new parameter); vacuum share rho0 from T_CMB (rho_cond = 10 Lambda_cond^4,
Lambda_cond = k_B T_CMB (pi^2/150)^(1/4); Paper XII), then scanned upward to a heavy (cold-director) vacuum.
Reports: rho_cond / e_core, the volume-constrained exchange frequency omega R0 / c (compare zitterbewegung: 2), the lowest
unconstrained modes with their torus share (escape), and the vacuum gamma-wave speed.
Constants: CODATA 2022 m_e c^2 = 0.51099895069(16) MeV, hbar/(m_e c) = 3.8615926744(12)e-13 m, hbar c = 197.3269804 MeV fm;
T_CMB = 2.72548(57) K (Fixsen 2009); k_B = 8.617333262e-5 eV/K (exact).
Usage: python3.11 two_tube_swap_physical.py FIELD.npz BETA [FBANISO]"""
import json, math, sys
import numpy as np, torch
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize_scalar
import two_tube_swap_solver as S, two_tube_swap_sparse as SP
torch.set_num_threads(4)
field, beta = sys.argv[1], float(sys.argv[2]); fba = len(sys.argv) > 3 and sys.argv[3] == '1'
MEC2_EV, LBAR_M, HBARC_EVM = 0.51099895069e6, 3.8615926744e-13, 197.3269804e-9   # eV, m, eV m
T_CMB, KB = 2.72548, 8.617333262e-5
G = S.Grid(256, R0=3.0, M=8, stretch=29.0, gamma_pins=True)
f = torch.from_numpy(np.load(field)['f'])
E_s = float(S.energy(G, f, 0 * f, beta, fb_aniso=fba)[0])
es, fs, ws = [], [], []
for fv, gv, fr, fz, gr, gz, rc, zc, vol in S.p1_pieces(G, f, torch.zeros_like(f)):
    d = S._densities(fv, gv, fr, fz, gr, gz, rc, zc, 3.0, G.Phi0, beta, True, 0.0, 0.0, fba)
    es.append(d['e'].numpy().ravel()); fs.append(fv.numpy().ravel()); ws.append(vol.numpy().ravel())
e, fv_, vol_ = map(np.concatenate, (es, fs, ws)); e_core_s = float(np.average(e[fv_ > math.pi / 2], weights=vol_[fv_ > math.pi / 2]))
# units: R0 = 3 l0 = lambda-bar  ->  l0 = lbar/3; E_phys = (m_e c^2 / E_s) E_s  ->  energy density unit = m_e c^2 / (E_s l0^3)
l0 = LBAR_M / 3
e_core_phys = MEC2_EV * e_core_s / (E_s * l0 ** 3)                                  # eV / m^3
Lam = KB * T_CMB * (math.pi ** 2 / 150) ** 0.25                                     # eV
rho_cond_phys = 10 * Lam ** 4 / HBARC_EVM ** 3                                      # eV / m^3
ratio = rho_cond_phys / e_core_phys
out = dict(field=field, beta_eff=beta, fb_aniso=fba, E_s=E_s, e_core_solver=e_core_s, l0_m=l0, Lambda_cond_eV=Lam,
           rho_cond_eV_m3=rho_cond_phys, e_core_eV_m3=e_core_phys, rho_cond_over_e_core=ratio, scan=[])
print(f"Lambda_cond = {Lam:.6e} eV; rho_cond = {rho_cond_phys:.4e} eV/m^3; e_core = {e_core_phys:.4e} eV/m^3; ratio = {ratio:.4e}", flush=True)
H, Mu, C, idx = SP.assemble(G, f, beta, fb_aniso=fba); H = (H + H.T) / 2                 # C: inner-volume constraint
F = f.numpy().ravel()[idx]
out['note'] = ('rho_cond/e_core (T_CMB value) is ~1e-36: the vacuum inertia is effectively zero there and the mass matrix is '
               'numerically singular; the scan starts at 1e-12 and the T_CMB answer is the rho0 -> 0 limit of the trend')
FRACS = [float(x) for x in sys.argv[4:]] if len(sys.argv) > 4 else (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0, 1e2, 1e4)
for frac in FRACS:
  try:
      Hw, Mw, _, _ = SP.assemble_weighted(G, f, beta, frac * e_core_s, fb_aniso=fba)
      M = beta * Mw                                                                      # (a'): lever arm beta
      share = lambda v: float((v * (M @ v))[F > 0.3].sum() / (v * (M @ v)).sum())
      row = dict(rho0_over_e_core=frac, negatives=SP.count_below(H, M, 0.0))
      try:
          vals, vecs = eigsh(H, k=4, M=M, sigma=-1e-12, which='LM'); o = np.argsort(vals)
          row['unconstrained'] = [dict(eig=float(vals[i]), omega_R0_over_c=3 * math.sqrt(max(vals[i], 0)), torus_share=share(vecs[:, i])) for i in o]
      except Exception as ex:
          row['unconstrained'] = str(ex)[:120]
      lam = lambda k: float(SP.lowest_eig(H - k * C, M, lo=-1e3, hi=1e3, tol=1e-9)[0][0])
      scan = {float(k): lam(k) for k in (-100, -30, -10, -3, -1, 0, 1, 3)}; ks = sorted(scan)
      while max(scan, key=scan.get) == ks[0]:
          scan[3 * ks[0]] = lam(3 * ks[0]); ks = sorted(scan)
      i = ks.index(max(scan, key=scan.get))
      kap = float(minimize_scalar(lambda k: -lam(k), bounds=(ks[i - 1], ks[i + 1]), method='bounded', options=dict(xatol=1e-7)).x)
      vals, vecs = SP.lowest_eig(H - kap * C, M, lo=-1e3, hi=1e3, tol=1e-10); v = vecs[:, 0]
      row['volume_exchange'] = dict(kappa=kap, lambda_c=float(vals[0]), omega_R0_over_c=3 * math.sqrt(vals[0]),
                                    vCv=float(v @ (C @ v)) / float(v @ (M @ v)), torus_share=share(v))
      # vacuum gamma-wave speed (far vacuum f -> 0): energy mu |grad gamma|^2, kinetic (1/2) beta rho0 gamma_t^2 -> c_vac^2 = 2 mu/(beta rho0)
      row['c_vac_over_c'] = math.sqrt(2 * S.MU / (beta * frac * e_core_s))   # wave eq: beta rho0 gamma_tt = 2 mu lap gamma (V = mu|grad g|^2, T = (1/2) inertia g_t^2)
      out['scan'].append(row); json.dump(out, open(field.replace('.npz', '_physical' + ('_pts' if len(sys.argv) > 4 else '') + '.json'), 'w'), indent=1)
      u = row['unconstrained']
      print(f"rho0/e_core={frac:.3e}: exchange omega R0/c = {row['volume_exchange']['omega_R0_over_c']:.5f} (torus {row['volume_exchange']['torus_share']:.3f}); "
            f"c_vac/c = {row['c_vac_over_c']:.3e}; lowest unconstrained " +
            (f"omega R0/c = {u[0]['omega_R0_over_c']:.3e} torus {u[0]['torus_share']:.3f}" if isinstance(u, list) else u), flush=True)
  except Exception as ex:
    out['scan'].append(dict(rho0_over_e_core=frac, error=str(ex)[:200])); print(f'rho0/e_core={frac:.0e}: failed: {str(ex)[:100]}', flush=True)
