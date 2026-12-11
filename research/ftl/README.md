# Humanity Beyond Earth — FTL theoretical research
**Status: exploratory, not peer reviewed. Experimental construction: NO-GO.** Started 2026-12-11. Objective: seek effective superluminal transportation consistent with a complete physical theory, Earth-obtainable materials and attainable energy production. No claimed breakthrough. Negative results count as results.

## Reproduce
Node.js 18+: `node research/ftl/002-geometry.mjs` and `node research/ftl/003-materials.mjs`. Recorded JSON files contain outputs and assertions. No third-party dependencies. Seven geometry checks and four material checks are limited consistency checks, not independent review or validation of a physical starship.

## 001–002: geometry and causal reachability
Metric ds²=-c²dt²+(dx-v f dt)²+dy²+dz², flat spatial slices, lapse 1. Eulerian energy density = -c⁴ beta²/(32 pi G) [(∂y f)²+(∂z f)²]. Its volume integral is not ADM mass, power, or total conserved energy. For a sphere, magnitude = c⁴ beta²/(12G) ∫ r² f'² dr. With inner/outer radii a,b, the infimum is c⁴ beta² ab/[12G(b-a)] from harmonic profile; smooth quintic in inverse radius multiplies this by 10/7. Baseline a=1 m, b=10 m, beta=1.1: 1.93705e43 J.
Axisymmetric ellipsoids obtained by equal transverse scaling at fixed longitudinal scale leave the integral invariant analytically; no independent 3-D solver used. For cylinder core |x|<=a, s<=a, exterior f=0 at s=B, Cauchy-Schwarz on each radial slice gives ∫ s f_s² ds >= 1/ln(B/a). Integrating x and angle gives |E| >= c⁴ beta² a/[8G ln(B/a)]. Separable smooth candidate uses quintic transitions in x (1 m) and ln(s/a). B=1000 m gives 5.26874e42 J; the bound is 2.64994e42 J. Transverse size explodes for logarithmic gains; huge B cases are formal extrapolations, not cosmological solutions.
On the symmetry axis the forward null characteristic in the comoving coordinate is dx/d(ct)=1-beta+beta f. RK4 with steps 0.04 and 0.02 m reaches front boundary at beta=.9 but approaches a root at x=3.185994 m at beta=1.1. This is a one-dimensional stationary causal-control obstruction, not a full dynamical stability simulation.

## 003: physical sources
Ideal Casimir density at 10 nm: -4.33375e4 J/m³. At that gap, two sheets of graphene used as a deliberately optimistic mass proxy outweigh the magnitude of the ideal vacuum energy by ~3e14 in mass-energy, excluding all supports. Graphene is not an ideal conducting plate. The 1 Å ideal formula is not a physically realistic extrapolation. Classical Maxwell fields have nonnegative energy and obey NEC; increasing magnetic field or fusion output cannot supply the prescribed negative density. A static Morris-Thorne throat with finite redshift and b'=0 has rho+p_r=-c⁴/(8 pi G r0²), negative for every tested radius. Choosing b' near 1 reduces this local quantity but does not establish a finite, stable or constructible shortcut.
## Literature cross-checks
- Olum (1998), https://doi.org/10.1103/PhysRevLett.81.3567 — conditional superluminal energy-condition obstruction.
- Santiago, Schuster & Visser (2022), https://doi.org/10.1103/PhysRevD.105.064038 — generic warp energy conditions.
- Fuchs et al. (2024), https://doi.org/10.1088/1361-6382/ad26aa — positive-energy *subluminal* metric.
- Pfenning & Ford (1997), https://doi.org/10.1088/0264-9381/14/7/011 — quantum inequalities.
- Finazzi et al. (2009), https://doi.org/10.1103/PhysRevD.79.124017 — semiclassical instability.
- https://doi.org/10.1103/PhysRevD.105.085016 — complete Casimir apparatus mass.
- Maldacena et al. (2023), https://doi.org/10.1088/1361-6382/acde30 — long wormholes, not ambient FTL.
- Celmaster & Rubin (2025 preprint), https://arxiv.org/abs/2511.18251 — negative energy in Lentz geometry.
## Gate for any physical prototype
All must pass: invariant FTL arrival comparison; full Einstein/source equations with conserved physically realizable stress tensor; quantum-state construction and valid energy inequalities; finite achievable resource/energy/power/heat budget; formation, acceleration, steering, stopping and causal control; absence of fatal tidal/radiation/backreaction instabilities; causal consistency; numerical convergence and independent reproduction; concrete falsifiable measurement and safety review. No experimental construction authorization at this stage.
## Next work
004 full tensor and invariant checks on candidate families with varied lapse and spatial metric; 005 quantum state/source matching and sampled bounds; 006 wormhole traversal/formation and modified gravity constrained by tests; 007 dynamical stability and closed causal curves; 008 energy and material budget only for surviving solutions. Maintain an auditable log, avoid repeatedly optimizing ruled-out metrics, and report if all plausible candidates fail. Do not equate solving field equations for an arbitrary source with showing that source exists. No guaranteed solution or claim of novelty without literature review.
