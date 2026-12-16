# proof/src_old2 — provenance of μ* = 3−φ, λ = φ⁶, the "10", β* (2026-11-01)

Material: sessions 10–24 of the early program (files dated 2026-04-01/02): journals
11/12/13/20, `beta0_fn_derivation.md` (session 10), 17 scripts, 9 tex drafts, 12 npy.
Extends the src-old deep dive (memory `src-old-solver-provenance`). Every number below was
either read from the file named or recomputed from the npy with the old solver's own
integrals (`compute()` in `fn_hopfion_solver.py`, 256² h=0.12 R0=3; 96² h=0.1 R0=3).

## UPDATE 2026-11-01 (a) -- where each "golden" parameter entered: all are inputs or fit targets; none emerges from a minimisation in this material.

1. **The 10 [E, provenance].** `beta0_fn_derivation.md` §1: β₀ρ_CMB = 10 comes from sessions 6–9
   phenomenology ("soup is active at recombination"), with β₀ = 5.8×10³⁸ GeV⁻⁴. Recomputed: that β₀
   gives β₀ρ_CMB = 1.2×10⁻¹² today and 1.7 at z=1100, so the session-10 β₀ does not reproduce
   its own 10 [O, unreconciled]. The later reading 10 = ord(q_2I) (v3 Thm "Charge quantisation")
   is a re-identification of a target that already existed. Λ_cond = T_CMB(π²/150)^{1/4} is
   ρ_CMB/Λ_cond⁴ = 10 solved for Λ_cond (recomputed: exactly 10); Paper XII Thm A already states it
   as an arithmetic identity, so Paper XII is consistent with this.
2. **λ = φ⁶ [E, provenance].** Input from session 10 on: c₂ = M_Pl²/φ⁶ (the 1/φ⁶ of the
   anisotropic kinetic term), `lam = phi**6` in every script from session 14. The "φ⁹" in
   β₀ρ = φ⁹√(J2a·J4)·0.6143/gm_iso is `phi9 = lam**1.5` in the code (sessions 14, 21, 22, 23), so it
   is λ^{3/2}, not an independent power. v3 Cor. "uniqueness of λ=φ⁶" (λ=φ⁵ → Q≈8.7, φ⁷ → 11.3)
   uses the same target 10 that fixed μ* (item 3). One target can fix one of (μ, λ) given the other,
   not both.
3. **μ* = 3−φ [E, provenance].** `fn_hopfion_session21/22/23.py`: μ is scanned and μ* is the
   crossing of br(μ) = 10 (TARGET_BR = 10.0). Session 23's docstring: "Analytic estimate μ* ≈ 1.53
   gives br=10"; the dense scan put the crossing near 1.382, which was then identified as
   3−φ = 1+φ⁻² (br = 10.008 / 10.012 at μ = 3−φ). μ* is the value of μ that meets the target 10. It is
   not a minimisation output.
   - The "three conditions in one parameter" claim (`hopfion_section.tex` §mustar) does not count three
     constraints:
     - (i) s_opt = 1 is met by construction, since the snapshot is chosen as the step where s_opt
       crosses 1 (the src-old replay shows E_geom falling monotonically and s_opt passing 1 once).
     - (ii) the Ĵ2iso matching misses by 3.5% in `hopfion_section.tex` Table (0.592809), but is
       quoted at −0.077% (0.61383) in `hopfion_bootstrap_result.tex`. The two drafts disagree.
     - So (iii), br = 10, is the one condition that constrains μ.
   - **Recomputed br on the stored μ* field [E].** The script's own normalisation is gm_iso = 703.785,
     from the q = 0.82 rational ansatz on the 256² h=0.12 grid with the pin. With it:
     - grid-normalised br = φ⁹√(J2a·J4)·0.6143/gm_iso = **9.6615** (−3.4%).
     - The 10.012 is the "physically normalised" φ⁹·0.6143·√(r*(r*+μ*)/λ), with r* = 0.45023. It equals the
       grid value divided by Ĵ2iso/0.6143 = 0.965, which reproduces the Table's Ĵ2iso = 0.5928.
     - So br ≈ 10 at μ = 3−φ holds only after setting Ĵ2iso to the BS value 0.6143, i.e. imposing (ii).
   - With the session-23 docstring point (μ = 2: br = 11.11), a two-point linear estimate puts the
     grid-normalised crossing at μ ≈ 1.53, the docstring's own "analytic estimate" [O, two points only].
   - No scan log or CSV exists in src_old2, and `MU_VALUES` (1.30, 1.40, …) does not contain 1.382.
     "The scan found the crossing near 1.382" is asserted by the tex; there is no data for it here.
4. **V = φ and β* [E].** `f_fb_beta0.45200.npy` ≡ `hopfion_saddle_profile.npy` (md5 c62994d3…, max diff 0). It
   is the μ*-snapshot, so the stored field has β = 0 shape (no feedback in its flow). Recomputed on it: J2iso/J2a = 2.2211,
   V(β=0.452) = 1.6182, J4/J2a = 0.22717, s_opt_reg = 1.0008, s_opt_fb⁶ = 1.9983, r* = 0.45023 (= README/draft
   values). `fn_hopfion_feedback_overnight.py` docstring itself: "beta*=0.452 … known from fixed-profile
   analysis … s_opt_fb = 1.122, so the profile is not a minimum of E_fb". β* is the root of V(β) = φ on that
   fixed field (procedure, per author not "tuned").
5. **s_opt⁶ = 2 / LSC is the same data point [E].** With V=φ and 1+μφ = 2φ, s_opt_fb⁶ =
   [(1+μ·J2iso/J2a)/(2φ)]³ at s_opt_reg = 1; from J2iso/J2a = 2.2211 this gives 1.9887 (measured 1.9983, the
   residual is s_opt_reg = 1.0008). So "s_opt = 2^{1/6}", "K_fb/J4 = λ/2^{1/3}" and "J4/J2a = 2^{4/3}/φ⁵"
   are one statement: J2iso/J2a ≈ 2.229 at the μ* snapshot (CLAUDE.md §3).
6. **No minimisation to φ in this material [E for what is here; O for earlier].**
   - `fn_standard_minimise_v3.py` targets J2iso/J2a → 2φ for the standard FN functional. The saved
     `f_fn_standard_60k.npy` (256²) has unwound: f(R0,0) = 0.32, J2iso/J2a = 80.5, s_opt = 0.22. So the target was not reached.
   - Sessions 14–22 96²/192² fields (f_s18/20/21/22, f_at_br10, f_at_brmin, f_ED_pinned*,
     f_constrained*, f_aniso/iso_s14/s16) are collapsed, unwound or not Derrick-balanced. None has V ≈ φ.
     The closest is `f_constrained.npy` (pinned): ratio 0.495, s_opt_reg = 1.077, V(0.452) = 0.67.
   - Sessions 1–9 scripts are not in src_old2.
7. **R0 universality fails as stated [E, README numbers].**
   - β* = 0.452 / 0.483 / 1.154 at R0 = 3/4/5.
   - β is length², and β/R0² = 0.050 / 0.030 / 0.046, so it is not universal in R0 units either.
   - J4/J2a = 0.2272 / 0.2174 / 0.2316, i.e. −0.02% / −4.3% / +1.9% vs 2^{4/3}/φ⁵.
8. **Formula drift [O].**
   - Session 10: β₀ρ = J2²/J4, the size-substituted Derrick form.
   - Session 12: β₀ρ = E_min·φ⁶/2.
   - Sessions 13–23: λ^{3/2}√(J2a·J4)·0.6143/gm_iso. Here gm_iso is a q=0.82 rational-ansatz
     reference that drifts as R_max^{1.9} (bootstrap draft).
   - These are not shown equivalent in the material.
9. Also confirmed [E]:
   - The Weinberg RGE (route B) reproduces the observed 0.23122, not 3/(8φ). v3 states this.
   - Ward-identity S-invariance fails (φ² = 1 contradiction), per `ward_identity_proof_program.txt`.

CHAIN: [[src-old-solver-provenance]] (same field, same β* procedure), [[proof-graph-root]] (μ = 3−φ,
λ = φ⁶ are Paper I inputs, not graph-derived), [[two-tube-swap-solver]].
CAVEATS [O]:
- Earlier sessions (1–9) are absent. The author recalls scripts that minimised to φ before it was imposed, and none is in this material.
- The β₀ = 5.8×10³⁸ GeV⁻⁴ ↔ 10 mismatch may be a unit or epoch convention in sessions 6–9.
STATUS: in sessions 10–24, μ* = 3−φ is a fit to br = 10 (grid-measured br there is 9.66; the 10.01 needs the
BS substitution Ĵ2iso → 0.6143), λ = φ⁶ is an input, 10 is a phenomenological target
later identified with ord(q_2I), and V = φ is a target that defines β* on a fixed (β = 0) snapshot. The φ-relations
among them (s_opt⁶ = 2, J4/J2a = 2^{4/3}/φ⁵) are one data point.

## UPDATE 2026-11-01 (b) -- full read of the journals and the drafts I had only searched: the φ-target came from a plain-virial hypothesis that failed (2.22, not φ), and feedback was introduced to restore it.
Sources: journals 11/12/13/20, `beta0_fn_derivation.md` §§4–10, `semidirac_hopfion_bps.tex`, `fn_hopfion_proof.tex`,
`fn_hopfion_confirmed.tex`, `semidirac_hopfion_v3.tex` §§Numerics/Status, `hopfion_group_theory.tex` §§5–6. Recomputations by sympy/numpy as noted.
1. **Origin of the φ target [E, provenance].**
   - `fn_hopfion_confirmed.tex` (Open problems #1, #7) states the original hypothesis as a plain virial identity at μ*:
     J2a/J2iso + μ* = 2 ⟺ J2iso/J2a = φ, with no feedback.
   - Open problem #7 is "μ-scan … verify J2iso/J2a crosses φ at μ = 3−φ".
   - On the μ* snapshot this ratio is 2.2211, not φ: J2a/J2iso + μ* = 1.832, not 2.
     `fn_hopfion_feedback_overnight.py` says so ("virial BROKEN, 37% off φ").
   - The feedback kernel kern/(1+β·kern) and β* were then introduced so that the dressed ratio J2iso_fb/J2a = φ.
   - v3's "virial sum 1.99992" is this dressed ratio, 1/V + μ* (recomputed 1.99994), so it is the V = φ fit restated.
   - So φ was expected as an output of the plain problem, came out wrong, and was then imposed through β*. This
     matches the author's recollection "minimised to φ, later imposed", though here the minimisation missed φ.
2. **Origin of the feedback form [E, provenance; O consequences].**
   - `beta0_fn_derivation.md` §4 introduces the k-essence L_k = c₂X/(1+AX), A = c₄/c₂, as the "resummation"
     of the FN series, with β₀ = A·φ⁶/M_Pl² = c₄φ¹²/M_Pl⁴.
   - So the denominator constant was originally c₄/c₂, which in solver units is λ.
   - The series as written there, c₂X + c₄X² + c₄²/c₂X³, has the wrong signs: sympy gives c₂X − c₄X² + c₄²X³/c₂ for
     c₂X/(1+AX). So FN with +c₄X² resums to 1/(1−AX), not 1/(1+AX).
   - Whether the solver's β* should be tied to λ through this origin was never followed up [O].
3. **Session-10/13/20 internal inconsistencies [E].**
   - §8 of the β₀ note says the isotropic BS Hopfion already gives J2²/J4 ≈ 10 (J2 ≈ 1.0, J4 ≈ 0.1). The journals'
     own BS values (J2iso = J4 = 0.6143) give 0.614.
   - The required equatorial weight is 0.907 in session 13 and 0.214 in session 20. Session 20's formula has
     √(J2a/J2iso), so its own requirement is √ratio = 0.214, i.e. ratio 0.046. Its 0.214 drops the square root.
   - Session 20 itself: the unpinned flow "passes through β_ρ = 10 transiently at step ~8600" and "the physical soup
     condensate must be dynamically stabilised (not just static)". The saddle-snapshot method grew from this
     transient crossing, the same picture as the author's oscillating-torus brainstorm.
4. **BPS / Linking-Scale draft [E].**
   - Thin-torus Lemma (i) Ib/Ia = 3/(4C²) is correct: sympy gives Ia = 64π/15, Ib = 16π/(5C²), and quadrature agrees.
     The draft places the C² in Ia instead of Ib, but the ratio is right.
   - Lemma (ii) is not a derivation: it inserts λ_eff = λ/2^{1/3}, the conjectured value, and solves for C*. The ratio
     2^{4/3}/φ⁵ is then the input re-expressed. "Proved unconditionally within the thin-torus family" overstates it.
   - The Existence and Monotonicity theorems assume the non-degeneracy of δ²G (that is, a minimum of G). The deposited
     field is an E_geom snapshot, not a critical point of G, so the numerical support cited for both is the same one snapshot.
5. **Same quantity, different reported values [E].**
   - s_opt_fb⁶ is reported as 1.987 (BPS draft), 1.9988 (s_opt = 1.122350, proof draft), 1.9983 (README;
     recomputed on the npy) and 2.006 (step2 / Ward files, "0.32%").
   - J4/J2a at R0 = 4/5 is 0.201/0.196 (v3, "IC value, not converged") vs 0.2174/0.2316 (README, BPS draft).
   - v3 says stage-1 E_geom gives J4/J2a ≈ 0.2175 and feedback refined it to 0.2272. By hash the deposited field is the
     stage-1 snapshot, so the 0.2272 belongs to a field that saw no feedback; 0.2175 matches the R0 = 4 number.
   - v3 also describes the deposited profile as gradient descent on E_fb with β ramped 0 → 0.452, which the hash
     contradicts (see [[src-old-solver-provenance]]).
6. **Framework content that has since changed [E, for the author].**
   - `fn_hopfion_confirmed.tex` assigns generations as 2T/E₆ (k=1), 2O/E₇ (k=2), 2I/E₈ (k=3). The current base has no
     E₇/2O matter, and 2T is the baryon sector. This is the "generation model (levels k_g = 1, 2, 3)" decision still open.
   - The same draft gives α ≈ sin⁴(π/5+δ)/φ⁶, i.e. S_eff at θ = π/5+δ with δ fitted. This is a different α formula from
     the current four-term one.
   - It also records μ* = 4 sin²(π/5) (exact, recomputed).
   - It expands FN as "Foster–Nuktu". That is an error; FN is Faddeev–Niemi.
   - Weinberg: `hopfion_group_theory.tex` calls 3/(8φ) "a motivated observation, not a derivation". The coupling
     substitution g → g√φ gives 0.186, not 3/(8φ).
CAVEATS [O]: the step2 / Ward plans are proof strategies with no results beyond those in (a). The Q=1 test has no output in src_old2.
STATUS: (a) stands. New: the φ target was first an expected plain-virial output that failed (J2iso/J2a = 2.22), then imposed through β*. The feedback
denominator's original constant was c₄/c₂, which is λ in solver units.

## UPDATE 2026-11-02 (c) -- author: what the old solver's field and V = phi were.
Author (2026-11-02): the old solver set V(beta) = phi because of the phi circle locus (the rotate-and-shrink circle, layer 14
`circle_locus_selects_inverse_phi`); its field is the density-feedback energy profile of the two-tube hopfion -- a torus --
and "is not trying to be a hopfion": it need not and should not match a Hopf-map field. So beta* is the coupling that meets
the target V = phi on that torus profile, and phi is the target, not a fit.
RETRACTION (my 2026-11-02 measurement): testing the field against Hopf level tori (is f a function of the Hopf level eta
alone; does its tube lie on one Hopf torus) is the wrong instrument for this object. The numbers remain descriptive only:
the old snapshot's energy sits in a band of Hopf levels, J4 median eta = 0.534, J2iso median 0.620, tube f = pi/2 at
eta = 0.536 +- 0.064; the 0.2 rad spread of f at fixed eta is not a defect. The numerical match beta* = 0.452 = eta at
R0 = 3 is a units coincidence (beta* is length^2: 0.452 / 0.483 / 1.154 at R0 = 3 / 4 / 5; eta is scale-free).
Author (2026-11-02, cont.): "The hopfion is the vortex, the energy profile is what is the visible smoke ring." Paper I was
solving the energy profile of the two-tube density-feedback 2I hopfion, which is why it is called a torus; there was some
confusion in the series between the Q_H = 2 energy profile and the hopfion structure. Vortex = the Hopf structure (topology,
fibres, two tubes); torus = its energy profile, the object the solver relaxes.

## UPDATE 2026-11-03 (d) -- author hypothesis: lambda = phi^6 comes from the golden partition of the two tubes.
Author (2026-11-03): lambda = phi^6 is likely from the golden partition of the two tubes -- possibly the part missing with
the lost sessions 1-9 scripts; the two-tube weight may have been glossed over by the circle locus. [I, author hypothesis]
EXACT [E, sympy]: on the golden level torus sin eta0 = 1/phi the inner/outer tube fractions are 1/phi^2 and 1/phi
(r^2 + r = 1, r = 1/phi), (f_in f_out)^2 = phi^-6, so the two-tube weight sin^4 theta = 16 (f_in f_out)^2 = 16/phi^6
there; equivalently 1/phi^6 = sin^4 theta_golden / 16, so S_eff = sin^4 theta/phi^6 = (local two-tube weight) x (its
golden-torus value)/16. Also phi^6 = 8 phi + 5 = 9 + 4 sqrt5, phi^6 + phi^-6 = 18 (Lucas L6).
SUPPORT [O]: session 10 introduces phi^6 via S_eff "from the semi-Dirac axioms" (sin^4 theta IS the two-tube weight,
layer 3 sin4_is_tube_product_squared); the old energy profile's tube has rho/R0 = 0.621 vs 1/phi = 0.618 (one snapshot).
TEST (after the edge question): balance the profile at lambda = phi^5, phi^6, phi^7; measure rho/R0; does rho/R0 = 1/phi
select phi^6? Also read Paper IV: is delta_QED = 1/(3k phi^6) derived as 1/(3k lambda) from the J4 term, or inserted?

## UPDATE 2026-11-05 (e) -- mu* = 3 - phi: input in Papers I-III; author hypothesis "two tubes x quantum dimension".
Paper I eq. P1:eq:params states mu* = 3 - phi "fixed by the group theory of 2I (Section P1:sec:group)", but that section
contains no derivation of mu*. P1:lem:golden (1 + mu* phi = 2 phi), P1:lem:virial (1/phi + mu* = 2) and Paper III
P3:lem:bridge (mu* = sqrt(k+2)/phi, k = 3) all START from mu* = 3 - phi; given phi^2 = phi + 1 they are mutually equivalent
restatements (one fact), not independent confirmations. History (sessions 21-23): mu* found by fitting beta0 rho = 10.
Reverse direction: if ANY of them has an independent physical reason, mu* = 3 - phi follows. Candidates: (1) virial sum = 2;
(2) K_fb = 2 phi J2a; (3) Paper III's bosonization fixing the J2iso^fb coefficient (as written, it takes mu* as given).
AUTHOR HYPOTHESIS (2026-11-05) [I]: the "2" is the two tubes / double cover and phi = d_{1/2} the quantum dimension in 2I,
so K_fb = 2 d_{1/2} J2a -> 1 + mu phi = 2 phi -> mu = (2 phi - 1)/phi = sqrt5/phi = 3 - phi. The tubes must ADD
(2 x d_{1/2}); FUSING them (1/2 x 1/2 = 0 + 1, d_0 + d_1 = phi^2) would give 1 + mu phi = phi^2 -> mu = 1.
TEST on the old snapshot (papers/src_paper1/f_fb_beta0.45200.npy, V = phi imposed): K_fb share by sublattice
0.493/0.507 (r-index) and 0.498/0.502 (checkerboard), each ~ phi J2a_total -- but interleaved sublattices split almost
any smooth field ~50/50, so this is NOT independent evidence; split inside/outside the f = pi/2 tube 0.365/0.635
(K_fb(part)/J2a(part) 2.75 / 3.60) -- does not support equal shares. STATUS [O]: an independent reason that each tube
carries d_{1/2} is missing; this field cannot supply it (V = phi was put in).
CORRECTION (2026-11-05, my own claim): I suggested "the two tubes are the two preimages of the double cover". FALSE.
The double cover's deck map q -> -q acts on S^3 as z -> -z = z e^{i pi}, a common phase ALONG the Hopf fibre: |z1|^2 =
cos^2 eta is unchanged, so each tube maps to ITSELF (checked in sympy). The tubes are exchanged by z1 <-> z2 (cos^2 eta ->
sin^2 eta), the pi rotation about n1 (layer 13 swap_is_tube_exchange), which is a different map. So there are two different
"2"s: the two complementary tubes of one level torus (layer 3), and the two lifts +-q of each rotation (layer 3 double_cover).
The author's "two tubes x d_{1/2}" hypothesis must rest on the TUBES' 2, not on the double cover's. What does hold: the
double cover is what makes the spin-1/2 (defining 2-dim) representation of 2I exist (it is not a representation of I), and
d_{1/2} = phi is that primary's quantum dimension at k = 3 (layer 7) -- but nothing yet ties one factor d_{1/2} to each tube.
