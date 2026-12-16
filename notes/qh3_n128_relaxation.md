# $N = 128$ 3D Relaxation of $Q_H = 3$ Unknot Ring vs. $Q_H = 3$ Trefoil (Additive Unweighted-$J_4$ + $2I$ Functional)

**Date:** 2026-12-08  
**Solver:** [papers/src_paper16/qh3_additive_2I_test.py](file:///Users/frederick/Dropbox/Computing/Course%20Work/Physics/PDF/Hopfion%20Series/src/hopfion-framework/papers/src_paper16/qh3_additive_2I_test.py)  
**Parameters:** $N = 128$, $h_0 = 0.125$, $\mu^* = 3 - \varphi = 1.38197$, $\lambda^* = \varphi^6 = 17.94427$, $\beta^* = 0.6855$, $\varepsilon^* = 1.42\times 10^{-4}$ ($I_6$ potential), `max_dth = 0.03`, `torch.set_num_threads(4)`.  
**Reference $Q_H = 1$ lepton energy (same functional):** $E_1 = 2{,}939.8 \implies 3 E_1 = 8{,}819.4$, Vakulenko–Kapitansky bound $3^{3/4} E_1 = 6{,}701$.  
**Checkpoints:** `/tmp/qh3_n128/q3_ring_n128.npz` (step 350), `/tmp/qh3_n128/q3_trefoil_n128_step350_bak.npz` (step 350), `/tmp/qh3_n128/q3_trefoil_n128.npz` (step 800).

---

## 1. `Q3_trefoil` Continuation Trajectory ($N = 128$, Steps $350 \to 800$)

Initial trefoil prepared with flat-core super-Gaussian taper `exp(-(R/35)^4)` (`scale = 5.5`).

| Step | $E$ | $\Delta E / 50$ | $V$ | $D$ | $E_{\mathrm{pot}}$ | $\operatorname{lk}$ | $\det$ | $L_{\mathrm{len}}$ | $r_{\mathrm{mean}}$ | $z_{\mathrm{rms}}$ | $\mathrm{jump}_{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 350 | $12{,}218.56$ | — | $1.6060$ | $+0.0645$ | $26.66$ | $-3.0$ | $3$ | $199.80$ | $7.50$ | $3.980$ | $0.414$ |
| 400 | $12{,}040.34$ | $-178.2$ | $1.6064$ | $+0.1009$ | $26.66$ | $-3.0$ | $3$ | $201.14$ | $7.47$ | $3.962$ | $0.414$ |
| 450 | $11{,}987.88$ | $-52.5$ | $1.6063$ | $+0.1124$ | $26.65$ | $-3.0$ | $3$ | $201.14$ | $7.48$ | $3.958$ | $0.414$ |
| 500 | $11{,}952.34$ | $-35.5$ | $1.6063$ | $+0.1201$ | $26.65$ | $-3.0$ | $3$ | $201.14$ | $7.48$ | $3.953$ | $0.414$ |
| 550 | $11{,}820.71$ | $-131.6$ | $1.6062$ | $+0.1505$ | $26.65$ | $-3.0$ | $3$ | $201.14$ | $7.48$ | $3.946$ | $0.415$ |
| 650 | $11{,}615.99$ | $-102.4$ | $1.6060$ | $+0.2018$ | $26.65$ | $-3.0$ | $3$ | $201.75$ | $7.47$ | $3.925$ | $0.415$ |
| 700 | $11{,}520.34$ | $-95.7$ | $1.6062$ | $+0.2273$ | $26.65$ | $-3.0$ | $3$ | $201.75$ | $7.48$ | $3.918$ | $0.415$ |
| 750 | $11{,}449.94$ | $-70.4$ | $1.6067$ | $+0.2467$ | $26.65$ | $-3.0$ | $3$ | $201.75$ | $7.49$ | $3.907$ | $0.415$ |
| **800** | **$11{,}398.07$** | **$-51.9$** | **$1.6072$** | **$+0.2610$** | **$26.65$** | **$-3.0$** | **$3$** | **$201.75$** | **$7.49$** | **$3.900$** | **$0.415$** |

Component breakdown at step 800: $J_{2a} = 1{,}818.81$, $J_{2\mathrm{iso}}^{\mathrm{fb}} = 2{,}923.23$, $J_4 = 307.22$ ($\lambda J_4 = 5{,}512.81$), $J_{\mathrm{vir}} = 3{,}656.39$, $E_{\mathrm{pot}} = 26.65$, $V = 1.6072$, $D = +0.2610$.

---

## 2. Exact 1D Spatial Derrick Rescaling $\mathbf{n}_s(\mathbf{x}) = \mathbf{n}(\mathbf{x}/s)$

Because local gradient flow relaxes the tube cross-section rapidly while the global spatial dilation mode contracts slowly (causing $D$ to climb to $+0.261$ while $r_{\mathrm{mean}} \approx 7.49$ barely shifts), we performed an exact 1D spatial rescaling sweep ($s < 1$ shrinks the soliton) on both $N = 128$ checkpoints:

| Configuration | $s$ | $E$ | $V$ | $D$ | $E_{\mathrm{pot}}$ | $E / (3 E_1)$ |
|---|---:|---:|---:|---:|---:|---:|
| **`Q3_ring` (step 350)** | $1.00$ | $6{,}764.54$ | $1.6148$ | $+0.1225$ | $5.11$ | $0.7670$ |
| **`Q3_ring` (Derrick opt.)** | **$0.90$** | **$6{,}759.92$** | **$1.5456$** | **$-0.0958$** | **$3.74$** | **$0.7665$** |
| *(interpolated $D = 0$)* | *$\approx 0.94$* | *$\approx 6{,}756$* | *$\approx 1.58$* | *$0$* | *$\approx 4.3$* | *$0.766$* |
| **`Q3_trefoil` (step 800)** | $1.00$ | $11{,}398.07$ | $1.6072$ | $+0.2610$ | $26.65$ | $1.2924$ |
| **`Q3_trefoil` (Derrick opt.)** | **$0.90$** | **$11{,}304.80$** | **$1.5616$** | **$+0.0131$** | **$19.66$** | **$1.2818$** |
| **`Q3_trefoil`** | $0.85$ | $11{,}317.77$ | $1.5380$ | $-0.0997$ | $16.42$ | $1.2833$ |
| **`Q3_trefoil`** | $0.80$ | $11{,}370.80$ | $1.5097$ | $-0.2064$ | $13.76$ | $1.2893$ |

---

## 3. Physics Verdict

1. **Topological integrity at $N = 128$:** Through 800 steps the $Q_H = 3$ trefoil stays completely intact (`nc = 1, nbr = 0, nodd = 0, lk = -3.0, det = 3, pole_links = 0, jump_max = 0.415`), confirming that the earlier $N = 64$ step-150 pinch/unknotting was a coarse-grid artifact.
2. **Ground state is definitively the twisted unknot ring $\mathcal{A}_{3,1}$:** `Q3_ring` sits at $E_{\mathrm{ring}}(D=0) \approx 6{,}756$ ($-23.4\%$ bound below $3 E_1 = 8{,}819.4$, right on the Vakulenko–Kapitansky scaling $3^{3/4} E_1 = 6{,}701$).
3. **Trefoil is high-lying and unbound against 3-lepton fission:** Even after exact Derrick rescaling removes the global contraction mode ($s = 0.90$, $D = +0.013$), `Q3_trefoil` sits at $E_{\mathrm{trefoil}} = 11{,}305 = 1.673 \times E_{\mathrm{ring}} = 1.282 \times (3 E_1)$ — still gently relaxing (`-52` per 50 steps, $z_{\mathrm{rms}}: 3.98 \to 3.90$). Whether continuing from the $s = 0.90$ rescaled state plateaus at a high-lying metastable trefoil minimum ($\sim 10.5\text{--}11\text{k}$) or eventually reconnects to the unknot ring remains an open continuation check, but the $Q_H = 3$ global ground state in the additive unweighted-$J_4$ + $2I$ functional is conclusively the twisted unknot ring (mirroring standard Faddeev–Niemi, where the trefoil first becomes the global ground state at $Q_H = 7$).

---

## 4. Follow-Up Addendum (2026-12-14/15): Dynamical $\mathbb{C}^2$ Radial Modulus & QGP Dense-Medium / Lobe-Binding Tests `[E]`

Full details and automated gates are logged in [two_tube_swap_solver.md](two_tube_swap_solver.md) entries `(aaa)` and `(bbb)`:

1. **Dynamical $\mathbb{C}^2$ Mexican-hat rescue of `Q3_ring` (`papers/src_paper16/qh3_c2_radial_3d_test.py`):** Replacing algebraic $P(X)$ with the dynamical radial modulus $u(x) = \rho/\rho_0$ ($\beta = 0.720$) eliminates the $\beta g^2 > 1/3$ gradient-sheet fracture at $N = 64$, yielding a smooth, strictly bound 3D $Q_H = 3$ unknot ring (`E = 6534 = 2.23 E_1`, `lk = -3.000`, `u_min = 0.494 > 0`, `D = +0.031`), while confirming that the isolated vacuum trefoil remains strictly excited above both the ring and $3 E_1$.
2. **QGP ambient density feedback (`papers/src_paper16/qh3_qgp_intact_verdict.py`, `SGrid(80, 0.18)`, 15/15 intact `det = 3, lk = -3.00`):** Raising ambient density to Paper XXII's QGP value $\beta^*\rho_c(T_c) \sim 15$ (`u_inf = 1/(1 + beta*rho_env)`) cuts `Q3_trefoil` formation energy by **$-46.3\%$** (`12,510 → 6,720`) and swells its equilibrium radius by **$+82\%$** (`7.13 → 12.95+`, $\sim 6\times$ volume), though isolated ratios barely shift (`tref/ring: 1.810 → 1.748`, `tref/(3Q1): 1.308 → 1.371`).
3. **Dense multi-trefoil lobe-to-lobe attraction (`N = 64` periodic vs. $R_z(\pi)$ $xy$-twisted lattice):** Opposite-phase $R_z(\pi)$ lobe contact produces genuine binding (`-4.6%` at $L=26.0$, `-5.3%` at $L=23.5$) and, combined with $\beta\rho_{\mathrm{env}} = 5$, narrows `tref/ring` by **$-24\%$** (`1.810 → 1.383`) at equal Hopf-charge density, while `tref/(3Q1)` stays at `1.31–1.32` (consistent with physical baryons having $m_p \gg 3 m_e$ and relying on topological/chiral selection + internal dynamical/fermion/colour-flux barriers rather than static energy inversion below $3 E_1$).
