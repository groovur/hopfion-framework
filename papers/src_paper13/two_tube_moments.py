#!/usr/bin/env python3.11
"""
two_tube_moments.py -- magnetic dipole / toroidal (anapole) moments and Hopf
charge of a GENUINE two-tube Hopf-link field.

STATUS: UNRELAXED, CONSTRUCTED fields (no gradient flow). Nothing is tuned to
obtain a particular Q.

Field construction (reused from papers/src_paper18/hopf_link_construction_v2.py,
build_torus_knot_field): tube profile f0(r)=2*arctan(r^-C*) applied as
f0(rho*C*); inverse-square two-strand spinor superposition w_i=1/rho_i^2;
Frenet-frame poloidal angle chi_i; phase Phi_i = chi_i + w_i*tau_i; spinor
(z1,z2) -> n = z^dag sigma z.  Defaults R0=3.0, r0=0.874, C*=2.5062.

Geometry fix: the split-arc curve of that script at q_pol=2 has period pi and
its two half-arcs coincide. Here the two components are built explicitly as two
(1,1) curves on the torus offset by pi in the POLOIDAL angle:
   Gamma_1(s) = ((R0+r0 cos s) cos s, (R0+r0 cos s) sin s, r0 sin s)
   Gamma_2(s) = ((R0+r0 cos(s+pi)) cos s, (R0+r0 cos(s+pi)) sin s, r0 sin(s+pi))
Each has its own Frenet frame, KDTree, chi_i, tau_i (= s at nearest point).

Variants: A (w1=w2=+2), B (0,0), C (+2,-2), D1/D2 (single strand w=+2).

Quantities (gauge invariant, from n only):
   h_ij = n.(d_i n x d_j n),  B_k = -(1/4) eps_kij h_ij,  J = curl B
   m_B  = int B dV;  m_J = (1/2) int r x J dV
   T    = (1/10) int [(r.J) r - 2 r^2 J] dV
   toroidal / poloidal field energy about z: int B_phi^2 vs int (B_rho^2+B_z^2)
Hopf charge: (i) gauge-invariant helicity int A.B /(4 pi^2), A=curl^-1 B by FFT
(zero-padded), and (ii) whitehead_from_n logic (z1>=0 gauge) on a cropped box.
Quadrature domain: sphere |r|<R_mask (inside the box minus 5 cells so the
4th-order stencils, applied twice, are clean); 'cube' = full interior cube.

VALIDATION GATE: the identical pipeline is run on the exact degree-1 Hopf map
(exact: |Q|=1, m=0, T_z=4pi^2, E_tor=E_pol=4pi^2).

Usage: python3.11 two_tube_moments.py [--smoke] [--only validation|links]
"""
import numpy as np, json, time, argparse, os, sys
from scipy.spatial import KDTree
import scipy.fft as sfft

R0, r0, C_star = 3.0, 0.874, 2.5062
PI = np.pi
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "two_tube_moments.json")


# ---------------------------------------------------------------- stencils
def d4(f, axis, h):
    return (-np.roll(f, -2, axis) + 8*np.roll(f, -1, axis)
            - 8*np.roll(f, 1, axis) + np.roll(f, 2, axis)) / (12*h)


def grid(L, N):
    h = 2*L/N
    ax = (np.arange(N) + 0.5)*h - L          # cell-centred
    return ax, h


# ---------------------------------------------------------------- fields
def hopf_map_n(X, Y, Z):
    r2 = X*X + Y*Y + Z*Z
    z1 = (r2 - 1 + 2j*Z)/(r2 + 1)
    z2 = 2*(X + 1j*Y)/(r2 + 1)
    return spinor_to_n(z1, z2)


def spinor_to_n(z1, z2):
    w = np.conj(z1)*z2
    n = np.stack([2*w.real, 2*w.imag, np.abs(z1)**2 - np.abs(z2)**2], 0)
    return n/np.linalg.norm(n, axis=0, keepdims=True).clip(1e-12)


def curve(s, comp):
    off = 0.0 if comp == 1 else PI
    return np.stack([(R0 + r0*np.cos(s + off))*np.cos(s),
                     (R0 + r0*np.cos(s + off))*np.sin(s),
                     r0*np.sin(s + off)], 1)


def frenet(comp, NT=8000):
    s = np.linspace(0, 2*PI, NT, endpoint=False)
    G = curve(s, comp)
    ds = s[1] - s[0]
    def dper(F, k=1):
        return (np.roll(F, -1, 0) - np.roll(F, 1, 0))/(2*ds)
    dG = dper(G)
    T = dG/np.linalg.norm(dG, axis=1, keepdims=True)
    d2 = dper(dG)
    Nr = d2 - (d2*T).sum(1, keepdims=True)*T
    N = Nr/np.linalg.norm(Nr, axis=1, keepdims=True)
    B = np.cross(T, N)
    return s, G, N, B


def linking_number(M=2000):
    s = np.linspace(0, 2*PI, M, endpoint=False)
    ds = s[1]-s[0]
    G1 = curve(s, 1); G2 = curve(s, 2)
    d1 = (np.roll(G1, -1, 0)-np.roll(G1, 1, 0))/2   # dr (per index)
    d2 = (np.roll(G2, -1, 0)-np.roll(G2, 1, 0))/2
    tot = 0.0
    for i in range(M):
        r = G1[i][None, :] - G2
        c = np.cross(d1[i][None, :], d2)
        tot += (np.einsum('ij,ij->i', r, c)/np.linalg.norm(r, axis=1)**3).sum()
    return tot/(4*PI)


def min_distance():
    s = np.linspace(0, 2*PI, 8000, endpoint=False)
    t = KDTree(curve(s, 2))
    d, _ = t.query(curve(s, 1))
    return float(d.min()), float(d.max())


def build_two_tube(X, Y, Z, w1, w2, which=(1, 2)):
    """which=(1,2): superposition; (1,) or (2,): single strand."""
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    f0 = lambda r: 2*np.arctan(np.maximum(r, 1e-9)**(-C_star))
    ws = {1: w1, 2: w2}
    terms = []
    for c in which:
        s, G, N1, N2 = frenet(c)
        d, idx = KDTree(G).query(pts, workers=8)
        rel = pts - G[idx]
        chi = np.arctan2((rel*N2[idx]).sum(1), (rel*N1[idx]).sum(1))
        tau = s[idx]
        Phi = chi + ws[c]*tau
        rho = np.clip(d, 1e-6, None)
        f = f0(rho*C_star)
        terms.append((1/rho**2, f, Phi))
    z1 = sum(w*np.cos(f/2) for w, f, P in terms).astype(complex)
    z2 = sum(w*np.sin(f/2)*np.exp(1j*P) for w, f, P in terms)
    mag = np.sqrt(np.abs(z1)**2 + np.abs(z2)**2)
    sh = X.shape
    return spinor_to_n((z1/mag).reshape(sh), (z2/mag).reshape(sh))


# ---------------------------------------------------------------- pipeline
def fields_from_n(n, h):
    dn = [d4(n, a+1, h) for a in range(3)]            # dn[i][c]
    def hij(i, j):
        return (n*np.cross(dn[i], dn[j], axis=0)).sum(0)
    Bf = np.stack([-0.5*hij(1, 2), -0.5*hij(2, 0), -0.5*hij(0, 1)], 0)
    J = np.stack([d4(Bf[2], 1, h)-d4(Bf[1], 2, h),
                  d4(Bf[0], 2, h)-d4(Bf[2], 0, h),
                  d4(Bf[1], 0, h)-d4(Bf[0], 1, h)], 0)
    return Bf, J


def helicity(Bf, h, R, ax, pad=1.5):
    """int A.B with curl A = B, FFT inversion in a zero-padded box."""
    N = Bf.shape[1]
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    keep = (X*X+Y*Y+Z*Z) < R*R
    M = sfft.next_fast_len(int(N*pad))
    Bk = [sfft.fftn(np.where(keep, Bf[c], 0.0).astype(np.float32), s=(M, M, M), workers=8)
          for c in range(3)]
    k1 = 2*PI*sfft.fftfreq(M, d=h)
    kx, ky, kz = np.meshgrid(k1, k1, k1, indexing='ij', sparse=True)
    k2 = kx**2+ky**2+kz**2; k2[0, 0, 0] = 1.0
    # A_k = i k x B_k / k^2
    Ax = 1j*(ky*Bk[2]-kz*Bk[1])/k2
    Ay = 1j*(kz*Bk[0]-kx*Bk[2])/k2
    Az = 1j*(kx*Bk[1]-ky*Bk[0])/k2
    H = (np.sum((Ax*np.conj(Bk[0])+Ay*np.conj(Bk[1])+Az*np.conj(Bk[2])).real)
         * h**3/M**3)
    return float(H)


def whitehead_crop(n, h, ax, Lc=6.5):
    """whitehead_from_n logic (z1>=0 gauge, A=Im(z1* grad z1+z2* grad z2))
    on the sub-box |x_i|<Lc of this grid."""
    sel = np.abs(ax) < Lc
    nz = np.clip(n[2], -1+1e-7, 1-1e-7)
    z1 = np.sqrt((1+nz)/2).astype(complex)
    z2 = np.sqrt((1-nz)/2)*np.exp(1j*np.arctan2(n[1], n[0]))
    A = [np.imag(np.conj(z1)*d4(z1, a, h)+np.conj(z2)*d4(z2, a, h)) for a in (0, 1, 2)]
    cA = [d4(A[2], 1, h)-d4(A[1], 2, h), d4(A[0], 2, h)-d4(A[2], 0, h),
          d4(A[1], 0, h)-d4(A[0], 1, h)]
    dens = sum(A[i]*cA[i] for i in range(3))
    sub = dens[np.ix_(sel, sel, sel)]
    return float(h**3*sub.sum()/(4*PI**2))


def moments(n, h, ax, R, cubic=False, Bf=None, J=None):
    if Bf is None:
        Bf, J = fields_from_n(n, h)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    r2 = X*X+Y*Y+Z*Z
    if cubic:
        m = 5
        mask = np.zeros(X.shape, bool); mask[m:-m, m:-m, m:-m] = True
    else:
        mask = r2 < R*R
    dV = h**3
    r = np.stack([X, Y, Z], 0)
    mB = (Bf*mask).reshape(3, -1).sum(1)*dV
    rxJ = np.cross(r, J, axis=0)
    mJ = 0.5*(rxJ*mask).reshape(3, -1).sum(1)*dV
    rdJ = (r*J).sum(0)
    Tint = (rdJ*r - 2*r2*J)
    T = 0.1*(Tint*mask).reshape(3, -1).sum(1)*dV
    B2 = (Bf**2).sum(0)
    rho = np.sqrt(X*X+Y*Y).clip(1e-12)
    Bphi = (-Y*Bf[0]+X*Bf[1])/rho
    Etor = float((Bphi**2*mask).sum()*dV)
    Epol = float(((B2-Bphi**2)*mask).sum()*dV)
    Etot = float((B2*mask).sum()*dV)
    cen = [float((c*B2*mask).sum()*dV/Etot) for c in (X, Y, Z)]
    return dict(mB=mB.tolist(), mJ=mJ.tolist(), T=T.tolist(), Etor=Etor, Epol=Epol,
                Etot=Etot, centroid=cen)


def extrapolate(mom, Rlist):
    """Fit q(R) = a + b/R + c/R^3 over spheres R>=0.5L (2-term a+b/R also stored); a = R->inf estimate of the
    truncated integral (tails of B ~ r^-4, J ~ r^-5 give 1/R convergence)."""
    keys = [f"sphere_R{R:.2f}" for R in Rlist]
    out = {}
    Rr = np.array(Rlist)
    A = np.stack([np.ones_like(Rr), 1/Rr, 1/Rr**3], 1)   # tail series odd in 1/R (validated on Hopf map)
    A2 = A[:, :2]
    for q in ('mB', 'mJ', 'T'):
        v = np.array([mom[k][q] for k in keys])
        coef = np.linalg.lstsq(A, v, rcond=None)[0]
        out[q] = coef[0].tolist(); out[q+'_tailcoef_b'] = coef[1].tolist()
        out[q+'_2term'] = np.linalg.lstsq(A2, v, rcond=None)[0][0].tolist()
    return out


def analyse(label, nfun, L, N, Rs=None, with_helicity=True):
    t0 = time.time()
    ax, h = grid(L, N)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    n = nfun(X, Y, Z)
    del X, Y, Z
    Bf, J = fields_from_n(n, h)
    res = dict(label=label, L=L, N=N, h=h)
    Rmax = L - 5*h
    res['Rmax'] = Rmax
    res['mom'] = {}
    Rlist = sorted(set([round(f*L, 3) for f in (0.5, 0.6, 0.7, 0.8, 0.9) if f*L < Rmax] + [round(Rmax, 3)]))
    for R in Rlist:
        res['mom'][f"sphere_R{R:.2f}"] = moments(n, h, ax, R, Bf=Bf, J=J)
    res['extrap'] = extrapolate(res['mom'], Rlist)
    B2 = (Bf**2).sum(0)
    dv = sum(d4(Bf[c], c, h) for c in range(3))
    inner = (np.add.outer(np.add.outer(ax**2, ax**2), ax**2)) < (0.5*L)**2
    res['divB_rel_L1_r<L/2'] = float(np.abs(dv)[inner].sum()/np.sqrt(B2)[inner].sum())
    res['mom']['cube'] = moments(n, h, ax, None, cubic=True, Bf=Bf, J=J)
    if with_helicity:
        res['helicity_over_4pi2'] = helicity(Bf, h, Rmax, ax)/(4*PI**2)
    res['whitehead_crop6.5'] = whitehead_crop(n, h, ax)
    res['time_s'] = time.time()-t0
    return res, (n, Bf, ax, h)


def hopf_field_check(n, Bf, ax, h, R):
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    r2 = X*X+Y*Y+Z*Z
    D = (1+r2)**3
    Be = np.stack([-16*(X*Z+Y)/D, 16*(X-Y*Z)/D, 8*(X*X+Y*Y-Z*Z-1)/D], 0)
    mask = r2 < R*R
    e_plus = np.abs((Bf-Be)*mask).max()
    e_minus = np.abs((Bf+Be)*mask).max()
    return dict(max_abs_diff_B_vs_exact=float(e_plus), max_abs_diff_B_vs_minus_exact=float(e_minus),
                max_abs_B=float(np.abs(Be).max()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--only', default='all')
    ap.add_argument('--out', default=OUT)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    allres = {}
    if os.path.exists(a.out) and not a.smoke:
        try: allres = json.load(open(a.out))
        except Exception: allres = {}
    T0 = time.time()

    if a.smoke:
        vcfg = [(12, 96)]; tcfg = [(12, 96)]
    else:
        vcfg = [(12, 128), (12, 192), (16, 192), (16, 256)]
        tcfg = [(12, 192), (12, 256), (16, 192)]

    if a.only in ('all', 'validation'):
        vals = []
        for L, N in vcfg:
            res, (n, Bf, ax, h) = analyse('hopf_exact', hopf_map_n, L, N,
                                          Rs=None)
            res['field_check'] = hopf_field_check(n, Bf, ax, h, L-5*h)
            vals.append(res)
            c = res['mom']
            print(f"[VAL L={L} N={N}] t={res['time_s']:.0f}s hel/4pi2={res['helicity_over_4pi2']:.4f} "
                  f"wh={res['whitehead_crop6.5']:.4f}")
            print("   EXTRAP", {k: np.round(v, 3).tolist() for k, v in res['extrap'].items()}, "divB", res['divB_rel_L1_r<L/2'])
            for k, v in list(c.items())[-2:]:
                print(f"   {k}: mB={np.round(v['mB'],3)} mJ={np.round(v['mJ'],3)} T={np.round(v['T'],3)} "
                      f"Et={v['Etor']:.3f} Ep={v['Epol']:.3f}")
            print("   field:", res['field_check'])
            del n, Bf
        allres['validation'] = vals

    if a.only in ('all', 'links'):
        dmin, dmax = min_distance()
        lk = linking_number(1000 if a.smoke else 2000)
        allres['geometry'] = dict(min_distance=dmin, max_distance_at_nearest=dmax,
                                  two_r0=2*r0, linking_number=lk)
        print("geometry:", allres['geometry'])
        variants = [('A_w+2,+2', (2, 2), (1, 2)), ('B_w0,0', (0, 0), (1, 2)),
                    ('C_w+2,-2', (2, -2), (1, 2)), ('D1_strand1_w+2', (2, 0), (1,)),
                    ('D2_strand2_w+2', (0, 2), (2,))]
        out = {}
        for name, (w1, w2), which in variants:
            lst = []
            for L, N in tcfg:
                ff = lambda X, Y, Z, w1=w1, w2=w2, which=which: build_two_tube(X, Y, Z, w1, w2, which)
                h = 2*L/N
                res, _ = analyse(name, ff, L, N, Rs=None)
                lst.append(res)
                print(f"[{name} L={L} N={N}] t={res['time_s']:.0f}s hel/4pi2={res['helicity_over_4pi2']:.4f} "
                      f"wh={res['whitehead_crop6.5']:.4f}")
                print("   EXTRAP", {k: np.round(v, 3).tolist() for k, v in res['extrap'].items()}, "divB", res['divB_rel_L1_r<L/2'])
                for k, v in list(res['mom'].items())[-2:]:
                    print(f"   {k}: mB={np.round(v['mB'],3)} mJ={np.round(v['mJ'],3)} T={np.round(v['T'],3)} "
                          f"Et={v['Etor']:.3f} Ep={v['Epol']:.3f} cen={np.round(v['centroid'],3)}")
            out[name] = lst
        allres['variants'] = out

    allres['runtime_s_last_invocation'] = time.time()-T0
    allres['note'] = 'UNRELAXED constructed fields; see module docstring.'
    json.dump(allres, open(a.out, 'w'), indent=1)
    print(f"total runtime {time.time()-T0:.0f}s -> {a.out}")


if __name__ == '__main__':
    main()
