# Writhe / CP in the baryon reconnection (Paper XXII baryogenesis CP source)
Current position (2026-10-20). Scripts: `src_paper23/writhe_cp_audit.py` (+ data/writhe_cp_audit.json).
This file states only the corrected conclusions; superseded attempts are listed as FAILURE MODES at the bottom.

## Established [E]
1. **The chiral writhe is a baryon/antibaryon LABEL only -- it supplies no rate asymmetry by itself.**
   This is a symmetry IDENTITY, not a computation (Hopf (deg)^2 rule: H(g o f)=(deg g)^2 H(f) for a target
   map g; H(f o s)=deg(s) H(f) for a spatial map s):
   - No internal charge conjugation exists on the knot sector: conj u->ubar is a degree -1 TARGET map,
     (deg)^2=+1, so Q_H is UNCHANGED.
   - Only a spatial reflection flips Q_H. So Q_H (= baryon number) is a PSEUDOSCALAR here (parity maps
     B->Bbar), UNLIKE real baryon number (odd under C, even under P). No independent "C" on the knot sector.
   - E_fb (reflection-even Faddeev) and the Jones modulus |V| are EQUAL for the trefoil and its mirror.
   => CP violation must come from a PHASE, never from the knot geometry.
2. **delta_CP=65 deg (Paper V).** [I] This note's reading: it is a 2I-VACUUM WZW T-matrix phase -- the
   2I-orbifold E_8 twisted sectors + the generation topological spins theta_g=e^{2pi i h_g}, using the vacuum
   2I<->E_8 McKay (NOT the superseded quark-mass E_8). Matches PDG (65.4 +- 3.3 deg). NB this vacuum-phase
   reading is the notes' interpretation (per P22 l.180); Paper V itself IDENTIFIES delta=arg(Omega) with the
   standard CKM phase rather than DERIVING it from vacuum texture (V=U_u^dag U_d=1 at LO) -- which is exactly
   why the magnitude question below (A Jarlskog vs B O(1)) stays open.
3. **theta_QCD = 0** in the framework (Paper V, "Strong CP") -- no theta-term CP source.
4. The reconnection 2+2->3+1 maps Q_H=2 (2I, E_8-bridge, DOWN-type) to Q_H=3 (2T, (E_6)_1-native, UP-type)
   = the E_8<->E_6 (down<->up) interface where CKM misalignment lives (Paper XX, l.230,733). [I]

## The open question [O] -- how does delta_CP enter the baryon reconnection?
Two incompatible readings, UNRESOLVED:
- **(A) a quark MASS-MATRIX (CKM) phase.** Then by Jarlskog's theorem the CP asymmetry ~
  Im det[M_u M_u^dag, M_d M_d^dag] = J * (mass-squared splittings); the physical J~3e-5 (PDG, reproduced by the
  framework regardless of the E_8->E_6 up-mass revision) and the light-quark splittings push it lower -> P22
  would UNDER-produce eta.
- **(B) a 2I-VACUUM WZW phase, accessed directly** -> eps_CP ~ O(delta_CP) ~ O(0.1), NOT Jarlskog-suppressed.
  This is P22's intent (P22 l.180).
WHAT MAKES IT UNRESOLVED (Paper V's OWN construction, not the E_8 revision): Paper V builds the quark mass
matrices DIAGONAL at Lambda_UV, so V_CKM = U_u^dag U_d = 1 at leading order (P5 l.1717-1729), and delta =
arg(Omega_phys) is IDENTIFIED with the standard CKM phase (P5 l.2065) WITHOUT ever showing it arises from the
mass-matrix texture. So it is undetermined whether delta genuinely lives in the matrices (=> (A), Jarlskog) or
is a separately-realised vacuum phase (=> (B)). The E_8->E_6 revision changes mass VALUES, NOT whether the phase
is in the matrices, so it does not decide this.
Even under (B), a real rate asymmetry still needs a two-amplitude sum with a nonzero CP-EVEN phase difference
(the geometry alone gives none, item 1). No paper supplies that second amplitude -- it must NOT be invented.
The Q_H=3 satellite monodromy q5^3/phi is complex and conjugates under the B<->Bbar mirror -- a CANDIDATE
non-flavour phase, but untested.

## Status in the papers
P22:sec:baryo sources baryogenesis CP from "delta_CP + chiral writhe" and takes eps_CP ~ O(1) (reading B,
c_int~0.6). The explicit Jarlskog caveat (eps_CP's size, sin delta vs J, "is not settled") was ADDED then
REMOVED from P22:sec:open (2026-10-20, user) pending further verification -- so P22 now simply ASSERTS CP via
delta_CP + chiral writhe, with no in-paper hedge. Do NOT re-add or strengthen a P22 caveat without the user;
this file is the sole home of the open eps_CP-size question. eta's magnitude remains open (-> beta_*rho)
regardless. No other paper edit.

## FAILURE MODES -- do NOT re-walk (each was tried this session and is wrong)
- The C/P/CP table is the (deg)^2 IDENTITY, not a finding. Running it yields identities; don't read a result.
- "writhe->CP is not in the papers" -- FALSE; it is P22:sec:baryo l.163-167.
- "the reconnection monodromy is CP-even / there is no strong-sector phase" -- FALSE; q5^3/phi is a CP-odd
  CANDIDATE (complex, conjugates under the mirror).
- Asserting EITHER branch as settled -- "it inherits J (mass-matrix, A)" OR "it is O(1) (vacuum, B)". Both are
  UNRESOLVED (see open question): Paper V identifies delta=arg(Omega_phys) with the standard CKM phase without
  deriving it from its (V=1-at-LO) texture, so which branch holds is undetermined. (The E_8->E_6 up-mass revision
  does NOT decide it -- that was a non-sequitur; J~3e-5 is the PDG observable regardless.)
- "an inherited suppression HELPS the overproduction budget" -- no; it would UNDER-produce eta.
- Do NOT invent a two-amplitude interference model to manufacture a rate asymmetry.
- CLAUDE.md sec.13: CHECK the notes / later papers before grounding anything in Paper V -- its whole-scale
  E_8 quark-mass assignment is stale (E_6-native up / E_8-bridge down). This caused the loop above.
