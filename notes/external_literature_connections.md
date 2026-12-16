# External-literature connections (2026-09-22): framework structures already established

Web search (user's segue: is the framework's CFT/topological content established in the broader
literature?). Answer: YES, three core structures are mainstream, and one is a hot active program the
framework parallels. This is VALIDATION (the ingredients are not ad hoc) AND a citation/positioning
to-do. Reference note; verify against the papers' existing citations.

## 1. phi = SU(2)_3 WZW = Fibonacci anyon quantum dimension [ESTABLISHED, TQC]
SU(2)_3 WZW / level-3 Chern-Simons IS the Fibonacci anyon theory; the non-trivial anyon tau has
quantum dimension = golden ratio phi=(1+sqrt5)/2 (fusion tau x tau = 1 + tau). Omitting j=1/2,3/2 from
SU(2)_3 leaves the Fibonacci {1=j0, tau=j1}. So the framework's V*=phi (the virial, S_{0,1/2}/S_{0,0})
IS the SU(2)_3/Fibonacci quantum dimension -- a standard TQC result, not a framework peculiarity. The
j=0,1 vs j=1/2,3/2 split the framework uses is the standard Fibonacci/Ising substructure of SU(2)_3.
(refs: arXiv 1802.06176, 0707.1889; ETH CFT notes.)

## 2. Icosahedral A_5 + golden ratio SOLAR NEUTRINO mixing [ESTABLISHED -- framework's solar angle is KNOWN]
The framework's solar angle theta_12 = arctan(1/phi) = 31.72 deg (Paper XIX l.1811) is an ESTABLISHED
prediction of A_5 (icosahedral) family symmetry: "golden ratio mixing", tan theta_12 = 1/phi, from the
icosahedral geometry. Everett & Stuart, "Icosahedral (A_5) Family Symmetry and the Golden Ratio
Prediction for Solar Neutrino Mixing" (arXiv:0812.1057); and modern MODULAR A_5 realisations (King et
al., arXiv:2206.14869; JHEP04(2019)174) get golden-ratio mixing from fixed points of the modulus.
=> the framework's icosahedral/golden-ratio neutrino mixing is NOT novel -- it is the known A_5
golden-ratio-mixing result. IMPLICATION: the framework MUST cite this precedent (verify Papers XVII/XIX
do); its CONTRIBUTION is the deeper TOPOLOGICAL origin (2I hopfion/WZW/McKay), not the mixing prediction
itself. Claiming the solar angle as a framework prediction without citing A_5 golden-ratio mixing would
be an over-claim.

## 3. MODULAR FLAVOR SYMMETRY (Feruglio 2017+) -- the mainstream analog of "CFT for masses"
The framework's CFT/modular-data-for-fermion-masses approach parallels the active MODULAR FLAVOR
SYMMETRY program: Yukawas are modular forms of a modulus tau; finite modular groups Gamma_N (Gamma_3=A_4,
Gamma_4=S_4, **Gamma_5=A_5 icosahedral**) organise flavour; and the MASS HIERARCHY arises from tau near
the fixed points (i, i.infty, omega). This is directly analogous to the framework's tower + RG-fixed-point
(zeta=phi, Paper VI) hierarchy, and uses the SAME icosahedral A_5=Gamma_5. (refs: arXiv 2506.23343,
2312.09255 "Quark-lepton mass relations from modular flavor symmetry", 2112.14761, PRD 103.056016.)
=> the framework can be positioned as a TOPOLOGICAL/CONDENSATE realisation of modular flavour symmetry;
worth citing to locate it in the literature and to borrow techniques (fixed-point mass hierarchy, vvmf).

## 4. Fractional charge from the Z_6 = Z_3(colour) x Z_2 x U(1)_Y quotient [STANDARD -- confirms sec.47 caveat]
The SM has a global Z_6 center symmetry combining the SU(3) colour center (Z_3), SU(2) (Z_2), and U(1)_Y;
it forces hypercharge Y to be multiples of 1/3 for colour non-singlets -- exactly sec.47's derivation
(Y = triality/3). So sec.47's fractional-charge result is the STANDARD Z_6-quotient hypercharge
quantisation (as sec.47's caveat stated); the framework-native part is only that SU(3)_1 comes from the
trefoil. (refs: arXiv 2404.03438, hep-ph/9209259, 2411.18160.)

## 5. Amplituhedron / positive geometry (UPDATE 2026-12-10) -- amplituhedron proper NOT applicable; positivity bounds PASS
SCOPE [E]: the amplituhedron proper is the positive geometry of PLANAR N=4 SYM amplitudes (massless,
on-shell, momentum twistors, loop INTEGRANDS). It does not apply directly to the framework (non-SUSY
sigma-model solitons; matter = classical configurations, not perturbative quanta), and it does NOT give
the one-loop fluctuation determinant around the N=256 soliton (the +0.68% v_EW programme). What is
additive is the wider positive-geometry programme it spawned; four branches assessed, ranked:

(5a) POSITIVITY BOUNDS / EFT-hedron [N, verified by script] -- the one near-term, concrete connection.
Unitarity + causality + analyticity of a Lorentz-invariant UV completion force sign constraints on the
low-energy 4-derivative coefficients (Adams et al. 2006; EFT-hedron, Arkani-Hamed-Huang-Huang
arXiv:2012.15849; SAGEX review ch.7 arXiv:2203.13018). For an O(3) field n (mostly-minus,
X = d_m n.d^m n, Y = (d_m n.d_n n)(d^m n.d^n n)): L4 = c1 X^2 + c2 Y, bounds c2 >= 0, c1 + c2 >= 0
(forward elastic 2->2 over all two-flavour Goldstone states).
MAP of the solver functional (two_tube_axi_s2.py: E = c_2a J_2a + mu J_2iso_fb + lam J_4, p4=0):
  - FN term: J_4 = int sum_{i<j} F_ij^2; identity H_mn H^mn = X^2 - Y for unit n (checked, 1e-14);
    L ⊃ -(lam/2)(X^2 - Y) -> c1 = -lam/2, c2 = +lam/2. Pure FN sits EXACTLY ON the boundary
    c1 + c2 = 0 -- the O(3) analog of "the Skyrme model saturates the pion bounds" (arXiv:2203.11950).
  - Density feedback: mu g^2/(1+beta g^2) = mu(g^2 - beta g^4 + ...) -> c1 += mu*beta (the DBI/Born-Infeld
    sign; cf. P7's "J_fb acts as a Born-Infeld saturation", main_paper7.tex l.1275-1278).
  - J_2a = int w^2 g^2, w = 1 - m_3^2 ~ pi^4 near the vacuum m = e_3: no 4-point vertex, invisible to 2->2.
  => c2 = lam/2 = phi^6/2 > 0 and c1 + c2 = mu*beta; bound <=> beta >= 0. Framework values (lam = phi^6,
     mu = 3 - phi, beta = 0.696727): c1 = -8.009, c2 = +8.972, c1 + c2 = +0.963 -> STRICTLY INSIDE.
  READING: density feedback is exactly the term that lifts the bare FN model off the marginal boundary
  of the allowed region into its interior.
  LORENTZ PREMISE: the author states Lorentz is recovered in this framework (author, 2026-12-10); in the
  papers this is P7:rem:lorentz (main_paper7.tex l.588-604): the preferred direction e_r decouples at
  high density (S_eff -> 0), local Lorentz invariance restored to O((beta_* rho)^-1); also
  P7:prop:2I_isotropy_semidirac (exact 2I isotropy through rank 4). So the covariant completion used
  here is the framework's own; the bound holds to the precision of that recovery (residual
  Lorentz-violating O((beta_* rho)^-1) terms, ~1e-3 in voids per P7, are not covered by the bound).
  SCRIPT: notes/positivity_eft_verify.py (FN identity; forward s^2 coefficient scan: pure FN min = 0,
  FN+fb > 0, c2 < 0 -> negative; framework values INSIDE).
  CAVEATS: (i) sign-only -- says nothing about the values of mu, beta, lam, nor the +0.68% residual;
  (ii) NOT a second confirmation of P7's c_s^2: P(X) = X/(1+beta X) reproduces P7's
  c_s^2 = (1 + beta X)/(1 - 3 beta X) (P7:rem:cs_de, timelike (1 - beta rhodot^2)/(1 + 3 beta rhodot^2)),
  but subluminality and positivity are the same P_XX-sign fact (CLAUDE.md sec.3), and P7's formula is for
  the magnitude field rho, not n; (iii) higher X^n terms of 1/(1 + beta X) enter only >= 6-point, so the
  4-point EFT-hedron's higher-order bounds do not constrain them.
  POSSIBLE USE: a one-paragraph remark (Paper I or P7) that the FN + density-feedback EFT is
  positivity-consistent, with pure FN marginal. Not yet in any paper / proof graph.

(5b) GRASSMANNIAN CLUSTER ALGEBRAS + TORUS KNOTS [E facts, E confirmed dictionary, LABEL CONFLICT].
  [E] Scott: C[Gr(k,n)] is a cluster algebra; finite types Gr(2,n) = A_{n-3}, Gr(3,6) = D4,
  Gr(3,7) = E6, Gr(3,8) = E8 (Grabowski-Launois arXiv:0912.4397).
  [E] Gr(2,5) = A_2 pentagon; its Y-system has constant solution Y = phi (Y^2 = 1 + Y). This is the SAME
  pentagon / level-3 fact as phi = SU(2)_3 Fibonacci qdim (sec.1) -- a restatement, NOT new evidence.
  [E, confirmed] Galashin-Lam (arXiv:2012.09745, Duke Math. J. 173 (2024)) relate top-cell open positroid
  varieties Pi^o_{k,n} of Gr(k,n) to Khovanov-Rozansky homology of the torus link T(k, n-k) (rational
  q,t-Catalan numbers; confirmed in notes/poincare_sphere_and_eft_hedron_audit.md sec.3).
  CONFIRMED CONFLICT: trefoil T(2,3) <-> Gr(2,5) -> labelled A_2; E6/E8 go with T(3,4)/T(3,5)
  (Gr(3,7)/Gr(3,8)). The framework labels the trefoil 2T <-> E6 via McKay (claude-hopfion.md sec.8).
  Different ADE assignments -- this route does NOT support the framework's labels as they stand.

(5c) NLSM FROM Tr(phi^3) / hidden zeros / surfaceology [O, judgement, not verified].
  Arkani-Hamed-Cao-Dong-Figueiredo-He (arXiv:2312.16282; NLSM subset Tr(phi^3) arXiv:2401.05483; loops
  arXiv:2403.04826): pion amplitudes from Tr(phi^3) by a kinematic delta-shift; Adler zero from hidden
  zeros. Requires colour-ordered U(N) pions; the framework's S^2 target has no colour ordering -> expected
  not to transfer. Not checked in detail.

(5d) COSMOLOGICAL POLYTOPES / wavefunction of the universe [low priority].
  Assumes perturbative phi^3-type fields on FRW; the condensate cosmology is not in that form.
  "Locality/unitarity emerge from geometry" matches the framework's monism only interpretively [I].

Other refs: Gudnason-Nitta O(3) sigma-model EFT (arXiv:2110.15038, no positivity bounds there);
amplituhedron -> positive geometry survey (arXiv:2509.25372).

## NET (validation + to-do)
VALIDATION: phi (Fibonacci qdim), icosahedral golden-ratio mixing, and fractional charge (Z_6) are all
ESTABLISHED -- the framework's ingredients are mainstream, not ad hoc. This is reassuring, not deflating:
the framework sits at the intersection of TQC (anyons/WZW), modular flavour symmetry (A_5), and the SM
Z_6 structure, and unifies them with a topological (hopfion/McKay) origin + gravity/cosmology.
DONE (2026-09-22): citations ADDED TO PAPER XX -- intro positioning paragraph citing Nayak2008
(0707.1889, Fibonacci/anyons), Everett2009 (0812.1057, A_5 golden ratio), Feruglio2017 (1706.08749) +
ModFlavHierarchy2025 (2506.23343) (modular flavour), FracCharge2024 (2404.03438, Z_6); plus the Z_6 cite
on P20:rem:charge_cs. 5 new bibitems; verified (cites resolve, 19/19 thm-likes, 0 backslashed underscores).
CAVEAT: arXiv numbers -- Everett 0812.1057, Nayak 0707.1889 solid (search-confirmed); Feruglio 1706.08749
(landmark, confident); ModFlavHierarchy 2506.23343 + FracCharge 2404.03438 (search-confirmed, but author
lists left blank in the bibitems -> USER fill on finalise). USER TO COMPILE.
STILL PENDING (other papers, forward-ref-deferred/finalisation): (a*) Paper XIX -- the solar-angle
theta_12=arctan(1/phi) statement (l.1811) should cite Everett2009 (A_5 golden-ratio mixing) AT the claim,
to avoid over-claiming the specific prediction; (b*) Paper III / XIX -- note phi = SU(2)_3 Fibonacci qdim
where V*=phi is established.
ORIGINAL TO-DO list (for reference): (a) cite the A_5 golden-ratio solar-mixing
literature (Everett-Stuart etc.) wherever the framework states theta_12=arctan(1/phi) -- do NOT claim it
as novel; (b) cite the modular flavour symmetry program and position the framework as its topological
realisation; (c) note phi = SU(2)_3 Fibonacci quantum dimension explicitly (a clean established anchor for
V*=phi); (d) sec.47 fractional charge = the standard Z_6 quotient (already caveated). VERIFY which the
papers already cite.
