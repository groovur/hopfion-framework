# Master Conventions, Sector Dictionary, and Epistemic Discipline (Papers I–XXIII)

Status: **ACTIVE STANDARD** (established 2026-12-07 to unify Papers I–XVII with Papers XVIII–XXIII).

---

## 1. Epistemic Three-Tier Discipline (Separating Math from Math $\leftrightarrow$ Physical Bridges)

Every paper in the series — and the corresponding derivation graph (`proof/layer1.py`–`layer22.py`) — enforces a strict three-tier separation:

| Paper environment | Derivation graph `kind` | Scope & rule |
|---|---|---|
| **`Theorem` / `Proposition` / `Lemma` / `Corollary`** | `DERIVED` (`PROVEN`) | Strictly mathematical or numerically verified statements. A theorem **may** sit downstream of a `Physical Identification` — in which case it states its hypothesis explicitly (*"Under Physical Identification X, ..."*): the implication is an exact mathematical theorem while the premise stays visibly quarantined. |
| **`Physical Identification`** (`\begin{physid}` / labelled box) | `AUTHOR-DEFINITION` | Any bridge mapping a physical system, particle, scale, or reaction to a mathematical object (or vice versa), e.g., $2I$ vacuum symmetry, subgroup-to-sector assignments, Route D Born-partition matching $V(\tilde\beta^*)=p_1/p_0$, or trefoil features $\leftrightarrow$ quark flavours. Never disguised inside a `Theorem`. |
| **`Conjecture` / `Remark`** | *(open / exploratory)* | Empirical fits, scale-dependent observations (e.g., mixed-scale $\sqrt{\varphi}$ quark ladder), heuristic order-of-magnitude estimates, or formally retracted earlier claims. |

---

## 2. Master McKay-to-CFT Dictionary (Subgroups $G \subset 2I$)

Three incompatible level rules previously collided across Papers XV–XXII:
- **Rule 1 (Hopfion holonomy rule):** $2(k+2) = Q_{\mathrm{group}}(G) \equiv \max_{g\in G}\operatorname{ord}(g) \implies \mathrm{SU}(2)_k$.
- **Rule 2 (CIZ ADE modular invariant):** $k_{\mathrm{CIZ}}(\mathfrak{g}) = h(\mathfrak{g}) - 2 \implies \mathrm{SU}(2)_{k_{\mathrm{CIZ}}}$ (gives $k=28$ for $E_8$, $10$ for $E_6$, $6$ for $D_5$, $10$ for $D_7$ — **RETIRED** from framework claims; never attributed to the lepton convention).
- **Rule 3 (Level-1 McKay WZW):** $\mathfrak{g}(G)_1$.

**Master Rule (Rule 3 + Rule 1 for $2I$):** Every finite subgroup $G \subset 2I$ carries its canonical level-1 McKay WZW algebra $\mathfrak{g}(G)_1$ (Rule 3). For $2I$ ($\widehat{E}_8$), $(E_8)_1$ has only $1$ primary (modularly trivial), so the $2I$ charged-lepton sector uses the Hopfion holonomy rule (Rule 1: $2(k+2) = Q_{\mathrm{group}}(2I) = 10 \implies \mathrm{SU}(2)_3$).

| Subgroup $G \subset 2I$ | Order | McKay $\widehat{\mathfrak{g}}$ | $Q_{\mathrm{group}}$ | Master CFT | Primaries / Fusion | Colour $\mathbb{Z}_3$ |
|---|---|---|---|---|---|---|
| $2I = \mathrm{SL}(2,5)$ | $120$ | $\widehat{E}_8$ ($h=30$) | $10$ | $\mathrm{SU}(2)_3$ (Rule 1; $(E_8)_1$ trivial) | $j\in\{0,\tfrac12,1,\tfrac32\}$, $c=\tfrac95$, Fibonacci $\tau$ | Invisible ($\operatorname{Hom}(2I,U(1))=\{1\}$, $\operatorname{Aut}(\widehat{E}_8)=\{1\}$) |
| $2T = \mathrm{SL}(2,3)$ | $24$ | $\widehat{E}_6$ ($h=12$) | $6$ | $(E_6)_1 \supset \mathrm{SU}(3)_1^{\times 3}$ (Rule 3) | $h\in\{0,\tfrac23,\tfrac23\}$, $c=6$, $\mathbb{Z}_3$ | Active via $\operatorname{Hom}(2T,U(1))\cong\mathbb{Z}_3$ & $\operatorname{Aut}(\widehat{E}_6)\supset\mathbb{Z}_3$ ($\operatorname{Out}(2T)\cong\mathbb{Z}_2$, NOT $\mathbb{Z}_3$) |
| $\mathbb{Z}_2$ | $2$ | $\widehat{A}_1$ ($h=2$) | $2$ | $\mathrm{SU}(2)_1 = (A_1)_1$ (Rule 3) | $j\in\{0,\tfrac12\}$, $h\in\{0,\tfrac14\}$, $c=1$, $\mathbb{Z}_2$ | Absent ($\operatorname{Aut}(\mathbb{Z}_2)=\{1\}$, $\gcd(2,3)=1$) |
| $2D_3 = \mathrm{Dic}_3$ | $12$ | $\widehat{D}_5$ ($h=8$) | $6$ | $\mathrm{SO}(10)_1$ (Rule 3) | $\{1,v,s,c\}$, $h\in\{0,\tfrac12,\tfrac58,\tfrac58\}$, $c=5$, $\mathbb{Z}_4$ | Absent ($\operatorname{Hom}(2D_3,U(1))\cong\mathbb{Z}_4$, $\gcd(4,3)=1$) |
| $2D_5 = \mathrm{Dic}_5$ | $20$ | $\widehat{D}_7$ ($h=12$) | $10$ | $\mathrm{SO}(14)_1$ (Rule 3) | $\{1,v,s,c\}$, $h\in\{0,\tfrac12,\tfrac78,\tfrac78\}$, $c=7$, $\mathbb{Z}_4$ | Absent ($\operatorname{Hom}(2D_5,U(1))\cong\mathbb{Z}_4$, $\gcd(4,3)=1$; $\operatorname{Out}(2D_5)\cong\mathbb{Z}_2\times\mathbb{Z}_2$) |
| $Q_8 = 2D_2 \subset 2T$ | $8$ | $\widehat{D}_4$ ($h=6$) | $4$ | $\mathrm{SO}(8)_1$ (Rule 3; inside $2T$) | $\{1,v,s,c\}$, $h\in\{0,\tfrac12,\tfrac12,\tfrac12\}$, $c=4$, $\mathbb{Z}_2\times\mathbb{Z}_2$ | Inside $2T$ ($\operatorname{Out}(Q_8)\cong S_3$; not an independent sideways branch) |

*(Note: No other $2D_n$ embeds in $2I$ — $2D_6, 2D_{10}, 2D_{15}, 2D_{30} \not\subset 2I$. Also, $\mathrm{SU}(2)_3/\mathrm{SU}(2)_1$ is invalid; the genuine GKO coset is $(\mathrm{SU}(2)_3\times\mathrm{SU}(2)_1)/\mathrm{SU}(2)_4 = M(5,6)$, $c=4/5$. And $\mathrm{SU}(3)_1 \subset (E_6)_1$ is a conformal subfactor with $c=2, h=1/3$, NOT equal to $(E_6)_1$ with $c=6, h=2/3$. The Coxeter phase ansatz $h_m^{\mathrm{Cox}} = m/(k\,h(E_8)) = m/90$ is always distinguished from CIZ $E_8$ at $k=28$.)*

---

## 3. Master Topological Charge & Sector Dictionary ($Q_H$ vs. $Q_{\mathrm{DFH}}$)

Never use bare `Q`. Always distinguish:
- **$Q_H \in \pi_3(S^2) = \mathbb{Z}$:** True additive Faddeev–Niemi Hopf invariant,
  $$Q_H = \operatorname{lk}(\mathbf{n}^{-1}(p),\mathbf{n}^{-1}(q)) = \sum_a \operatorname{slk}(\gamma_a) + 2\sum_{a<b}\operatorname{lk}(\gamma_a,\gamma_b).$$
- **$Q_{\mathrm{DFH}}$:** Non-additive $S^3$ Heegaard two-tube count (inner core solid torus $\mathbf{n}^{-1}(-\mathbf{e}_3)$ + complementary outer vacuum solid torus $\mathbf{n}^{-1}(+\mathbf{e}_3)$). For the elementary axisymmetric PDE soliton (charged lepton), **$Q_H = 1$** and **$Q_{\mathrm{DFH}} = 2$** (one localized energy torus in $\mathbb{R}^3$, two complementary linked solid tori in $S^3$).
- **$N_{\mathrm{sec}} \in \{1, 2, 3\}$:** Matter sector-ladder index ($N_{\mathrm{sec}}=1$ neutrino $\mathbb{Z}_2$, $N_{\mathrm{sec}}=2$ charged lepton $2I$, $N_{\mathrm{sec}}=3$ baryon trefoil $2T$). Use $N_{\mathrm{sec}}$ (never bare `Q`) when referring to the 1–2–3 sector ladder, because the charged lepton and neutrino share true Hopf charge $Q_H = 1$ (distinguished by $2I$-locking / $Q_{\mathrm{DFH}}=2$ vs. unlocked $\mathbb{Z}_2$ tube).
- **$Q_{\mathrm{group}} = \max_{g\in G}\operatorname{ord}(g)$:** Maximal element order of $G$ ($10$ for $2I$, $6$ for $2T$, $2$ for $\mathbb{Z}_2$).
- **$Q_{\mathrm{em}}$:** Electric charge (satisfying $\frac{t}{3} + I + \frac{Y}{2} \in \mathbb{Z} \implies Q_{\mathrm{em}} \equiv -t/3 \pmod 1$).

| Sector | True $Q_H$ | Core geometry in $\mathbb{R}^3$ | Subgroup / CFT | Notes |
|---|---|---|---|---|
| **Charged lepton** ($e,\mu,\tau$) | **$1$** | 1 localized core torus + vacuum tube ($Q_{\mathrm{DFH}} = 2$) | $2I$ / $\mathrm{SU}(2)_3$ | Anchor of Papers I–XIV ($N=256$ continuum equilibrium) |
| **Neutrino** ($\nu$) | **$1$** *(or $0$ if unframed)* | Single uncoupled $\mathbb{Z}_2$ tube (no $2I$ two-tube locking) | $\mathbb{Z}_2$ / $\mathrm{SU}(2)_1$ | Majorana ($j^*=j=\tfrac12$, $C=S^2=I$), Paper XVII |
| **Two-component Hopf link** $T(2,2)$ | **$2$** | 2 linked localized core tori ($\operatorname{lk}=1$, $\operatorname{slk}=0$) | Composite $Q_H=2$ sector | Carries **twice** the Hopf charge of a single charged lepton ($Q_H=1$); NOT a single $e^-$ |
| **Baryon** ($p,n,\dots$) | **$3$** | 1 localized trefoil core $T(2,3)$ ($\operatorname{slk}=3$; Seifert framing $=6$) | $2T$ / $(E_6)_1$ | Free trefoil has $\operatorname{Norm}_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(V(q_5))=11$; 2-component satellite has unit norm $1$ |
| **Pion / meson** ($\pi, q\bar q$) | **$0$** | Soliton–antisoliton ($T(2,3)\#\overline{T(2,3)}$), spin-$0$ boson | Colour singlet | Distinct from the $Q_H=1$ Majorana neutrino; $2+2\to 3+1$ is a composite $Q_H$-charge reconnection ($T(2,2)+T(2,2)\to T(2,3)+U$) |
| **Dark sector** | *(uncomputed)* | Sideways $D$-type branches | $2D_3, 2D_5$ / $\mathrm{SO}(10)_1, \mathrm{SO}(14)_1$ | $\mathbb{Z}_4$ fusion symmetry ($s^*=c$, $s^4=1$); $T$-closure fails for all $r$ |

---

## 4. Standard Energy Functional, Scales, and Reserved Symbols

- **Physical 3D energy functional:** Strictly the **additive, unweighted-$J_4$** density-feedback functional $E = J_{2a} + \mu^* J_{2\mathrm{iso}}^{\mathrm{fb}}(\beta) + \lambda J_4$ ($\mu^* = 3-\varphi = 1+p_0$, $\lambda = \varphi^6$, continuum $\beta^* = 0.6944 \implies V = \varphi$, $C^*$ flexible). The product functional $E = K\cdot J_4$ and weighted-$J_4$ roots $C_2^* = 3.4318$, $C_3^* = 2.5062$, $b^* = 0.0672$ are **permanently retired** (cited only as historical benchmarks).
- **Temperature-tracking condensate scale:** $\Lambda_{\mathrm{cond}}(T) = (\pi^2/150)^{1/4} T \approx 0.5065\,T$ ($118.95\,\mu\mathrm{eV}$ at $T_{\mathrm{CMB}} = 2.7255\,\mathrm{K}$; MeV-scale at $T_{\mathrm{QCD}}$). Because $T/\Lambda_{\mathrm{cond}} = (150/\pi^2)^{1/4} \approx 1.974$ holds identically at every radiation-dominated epoch, $T/\Lambda_{\mathrm{cond}} \approx 2$ never by itself locates a phase transition temperature $T_c$.
- **Reserved symbols (avoid local collisions):**
  - $\kappa_{\mathrm{Frenet}}$ vs. $|\nabla\mathbf{n}|^2$ (gradient density);
  - $\rho_{\perp}$ (toroidal minor radius) vs. $\rho_{\mathrm{cond}}$ (condensate density);
  - $\lambda = \varphi^6$ (Skyrme coupling) vs. $s$ (reaction coordinate or dilation parameter);
  - $n_{\mathrm{cl}}$ (trial closing integer) vs. $Q_{\mathrm{em}}$ (electric charge) vs. $Q_H, Q_{\mathrm{DFH}}, Q_{\mathrm{group}}$.
