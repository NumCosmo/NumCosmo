# WL Shape-Factor / Ellipticity: Design History

This is the consolidated development history for the
`nc_galaxy_shape_factor_*` classes, `nc_wl_ellipticity`, and
`nc_galaxy_shape_intrinsic_mode` — bugs found and fixed, approaches tried
and rejected, and the verification evidence behind non-obvious design
choices. The technical docs (gtk-doc comments, the `wl_shape_marginalization_*.qmd`
pages) state current facts and point here for the "why" behind them; this
file is not rendered into the Quarto site and is not meant to be read
top-to-bottom — it's a reference for "why does the code do X" questions.

## `NcGalaxyShapeFactorSeries` (noise-side) and `NcGalaxyShapeFactorKnots`: removed

Both classes were removed from the codebase (kept: `Quad`, `FixedQuad`,
`SeriesLensed`, `VarAdd`, `Laplace`).

- `NcGalaxyShapeFactorSeries` expanded the *noise kernel* in powers of $g$.
  Its Taylor coefficients scale like $1/\sigma_\mathrm{noise}^{2n}$ and
  combinatorially blow up whenever a galaxy's per-object `std_noise`
  (observational data, unbounded, no prior) is small relative to $g$ — not
  roundoff (reproduced with 50-digit `mpmath`, still wrong at high order),
  a genuine slow-convergence catastrophe, the same cancellation mechanism as
  reconstructing $e^{-x}$ from its own Taylor series.
  `NcGalaxyShapeFactorSeriesLensed` (kept) sidesteps this by expanding the
  *population* term instead, whose coefficients scale with
  $1/\sigma_\mathrm{pop}^2$ — a population/prior parameter this project
  already hard-constrains to $(0.2,0.4)$, never per-galaxy data.
  `NcGalaxyShapeFactorFixedQuad` (kept) avoids the whole failure family
  structurally, since it has no series in $g$ at all.
- `NcGalaxyShapeFactorKnots` did fixed-node quadrature in $\chi_I$-space via
  a $(u,v)$-plane compactification, requiring the box to be re-centered on
  every evaluation because the integrand's peak moves with $g$. It was
  explicitly documented as "not a recommended likelihood backend... meant to
  be poked at", with no accuracy validation. `NcGalaxyShapeFactorFixedQuad`
  is the validated version of the same underlying idea (fixed-node
  quadrature), with a $g$-independent domain that needs no re-centering.

Removal (this pass): deleted `.c`/`.h`, build registrations, Python test
files; `numcosmo/ncm/algebra/ncm_laurent_series.c` (used by `SeriesLensed`)
and `numcosmo/nc/lss/galaxy/nc_galaxy_shape_intrinsic_mode.h` (used by
`Laplace`) only referenced the removed classes in doc comments, no
functional dependency.

## Noise-side `Series`: the arbitrary-order engine

Both ellipticity conventions' own map series
$f_g(\chi_I) = \chi_I + \sum_n F_n(\chi_I) g^n$ satisfy a short linear
recursion (verified against `mpmath` 50-digit Taylor coefficients of the
exact maps through order 8):

$$
\text{TRACE\_DET:}\quad F_n = -\chi_I F_{n-1}\ (n\ge2), \quad F_1 = 1-\chi_I^2.
$$
$$
\text{TRACE:}\quad F_n = -2sF_{n-1} - F_{n-2}\ (n\ge3,\ s=\mathrm{Re}\,\chi_I),
\quad F_0=\chi_I,\ F_1=2-2s\chi_I,\ F_2=\bar\chi_I-2sF_1-F_0.
$$

This recursion is what made an arbitrary truncation order practical in the
shipped `NcGalaxyShapeFactorSeries`: $\Delta$ and $\exp\Delta$ were built
generically from Laurent-in-$\theta$ coefficient arrays (same
add/scale/convolve/conjugate operations for both conventions, only the
$F_n$ recursion differing), with $\exp\Delta$'s coefficients from the
standard formal-power-series-exponentiation recursion,
$c_m = \tfrac1m\sum_{k=1}^m k\,\tilde\delta_k\,c_{m-k}$
($\tilde\delta_k=\delta_k/2\sigma_\mathrm{noise}^2$, $c_0=1$) — see
`verify_Fn_recursions`, `F_list_eps`/`F_list_chi`, `marginal_generic` in
`dev-notes/wl_shape_series_marginalization_derivation.py`.

Higher truncation order helped substantially, for both conventions
(disc-integrated, $\sigma_\mathrm{noise}=0.30$, $\sigma_\mathrm{pop}=0.25$):

| $g$ | $\epsilon$, $N{=}4$ | $\epsilon$, $N{=}8$ | $\epsilon$, $N{=}20$ | $\chi$, $N{=}4$ | $\chi$, $N{=}8$ | $\chi$, $N{=}20$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | $6.0\times10^{-3}$ | $3.7\times10^{-6}$ | $3.0\times10^{-15}$ | $3.1\times10^{-1}$ | $2.5\times10^{-2}$ | $1.0\times10^{-8}$ |
| 0.5 | $9.2\times10^{-2}$ | $4.5\times10^{-4}$ | $1.9\times10^{-10}$ | $6.3\times10^{0}$ | $5.0\times10^{0}$ | $6.3\times10^{-3}$ |
| 0.8 | $2.5\times10^{0}$ | $9.0\times10^{-2}$ | $1.3\times10^{-5}$ | $1.3\times10^{2}$ | $9.1\times10^{2}$ | (not converged by $N{=}20$) |

$\epsilon$ converged cleanly and fast — usably accurate even at $g=0.8$ by
$N\sim20$. $\chi$ converged too (poles at exactly $|g|=1$, the same radius
as $\epsilon$'s), but far more slowly, needing roughly $2$–$3\times$ the
order for comparable accuracy at $g\lesssim0.5$; at $g=0.8$ it had not
converged by $N=20$ in double precision, with non-monotonic intermediate
orders — a genuinely convergent but very slowly-convergent series being
evaluated where floating-point roundoff competes with the terms' own size,
not a settled result. Not chased further since it was far outside this
project's actual $g$ range.

The shipped class dispatched both conventions once at construction, had a
`trunc-order` construct property (default 4) and an `n-nodes` property for
the fixed Gauss-Legendre $\rho$-quadrature (default 60), windowed to
$\rho\in[\max(0,R-8\sigma_\mathrm{noise}),\min(1,R+8\sigma_\mathrm{noise})]$
around the noise envelope's peak at $\rho=R$. Per-order radial integrals
were cached per galaxy (depend only on $(R,\sigma_\mathrm{noise})$ and the
population, never on $g$), turning a whole `NcDataClusterWLFactor`
$z$-integral's cost from *(per-node full radial integral)* into *(one
radial integral per galaxy) + (per-node cheap polynomial evaluation)*.
Verified against the Python reference to $\sim10^{-12}$ for both
conventions and several orders before removal.

## `NcGalaxyShapePopBeta`: alpha's floor loosened below 1

$\alpha$'s floor was originally $\ge 1$, matching $\beta$'s (both avoid a
divergence, at $x=0$ resp. $x=1$). Loosened to $\ge 0.5001$ after a real
fit's posterior concentrated its mass right at $\alpha=1$ under
`FixedQuad`: a hard floor sitting exactly where the data want the posterior
to be would truncate/bias the inferred $\alpha$ one-sidedly, worse than
allowing the (`FixedQuad`-safe) divergent regime the data are actually
pointing to. `SeriesLensed` still needs $\alpha\ge1$ in practice — its
Taylor expansion's radius of convergence shrinks below that, since the
population stops being analytic at $x=0$ — but that is a `SeriesLensed`
limitation, not a reason to keep the class-wide floor at 1.

## `NcGalaxyShapePopBeta`: reparametrized to $r=|\chi_I|$ (2026)

Switched the model's own variable from $x=|\chi_I|^2\sim\mathrm{Beta}(\alpha,\beta)$
to $r=|\chi_I|\sim\mathrm{Beta}(\alpha,\beta)$ directly. Motivation: nearly
every weak-lensing paper reporting/fitting an ellipticity distribution does
so against $|\chi_I|$, not its square, so this way $\alpha$/$\beta$ are
directly comparable to those fits and $\mathrm{mode}(r)=(\alpha-1)/(\alpha+\beta-2)$
is literally the "peak ellipticity" number such papers quote — and a real
fit's posterior wanting $\alpha_\mathrm{old}<1$ (see the section above) was
itself a symptom of fitting the wrong (squared) coordinate: under the new
parametrization that same population lands at
$\alpha_\mathrm{new}\approx2\alpha_\mathrm{old}\ge1$ (this class's own
default moved $0.7\to1.4$ accordingly), inside $r$-space's ordinary,
non-divergent region.

`eval_p(x)` still reports the density w.r.t. $x$ (the base class's vfunc
contract), composing $P(r)$ with the $r=\sqrt{x}$ Jacobian:
$P(x)=x^{\alpha/2-1}(1-\sqrt{x})^{\beta-1}/[2B(\alpha,\beta)]$. Two
consequences worth recording, both found only by testing against a
brute-force/numerical cross-check rather than trusting the derivation on
its face (see `verify-closed-form-derivations-numerically` house rule):

- The $x$-divergence threshold moved from $\alpha<1$ to $\alpha<2$.
  $P(r)$ itself is non-divergent for $\alpha\ge1$ (why the floor could go
  back to the clean, symmetric $\alpha,\beta\ge1$, no more loosening below
  1), but the extra $x^{-1/2}$ Jacobian factor means $P(x)$ — what
  `eval_p()`/every numerical consumer actually integrates — still has a
  genuine pole at $x=0$ for any $\alpha<2$. This is not a wider bug surface
  than before (the *same* previously-divergent populations, e.g. old
  $\alpha=0.7$, are still exactly the ones divergent now, at
  $\alpha_\mathrm{new}=1.4$) — it only looks wider if the raw threshold
  numbers are compared without rescaling.
- `SeriesLensed`'s usable range shrank from $\alpha\ge1$ (practical
  guidance) to $\alpha\ge2$ (much stronger). `eval_p_rho2_g_series()`
  needs $\sqrt{x(g)}$ unconditionally now, even at integer $\alpha$ where
  the old $x^{\alpha-1}$ term was an entire function with no singularity at
  all (e.g. $\alpha=4$ used to compose to arbitrary order with no issue).
  $\sqrt{\cdot}$'s branch point at $x=0$ shrinks the $g$-Taylor series'
  radius of convergence to wherever $x(g)$ first reaches 0 in the complex
  $g$-plane, which empirically collapses to unusably small for any
  $\alpha<2$ — increasing `trunc_order` makes a previously-passing
  regression test (`alpha=beta=3`, chosen specifically as a "safe, no
  branch point" case pre-reparametrization) diverge by 16 orders of
  magnitude rather than converge, the classic non-roundoff
  outside-the-radius-of-convergence signature. This class's own default
  ($\alpha=1.4$) is now *inside* the broken region for `SeriesLensed` —
  `FixedQuad`/`Quad` have no such restriction (no series in $g$, or an
  entire-function exponent respectively) and remain the ones to trust for
  $\alpha<2$ Beta populations with this shape factor.

## `NcGalaxyShapeFactorQuad`: known accuracy bug for alpha<2 Beta populations

For a Beta population with $\alpha<2$ ($P(x)$ diverges at $x=0$ — see the
reparametrization entry above for why the threshold is 2, not 1), `Quad`'s
adaptive Divonne cubature loses accuracy against an independent scipy
oracle in a $g\sim[0.14,0.19]$ window, while `FixedQuad` stays accurate
throughout at the same configuration. Suspected cause: the singularity
isn't resolved by Divonne's adaptive subdivision of the generic box `Quad`
integrates over, unlike `FixedQuad`'s fixed lens-domain nodes. Not yet
fixed; `test_marginal_alpha_below_one_known_accuracy_bug`
(`test_galaxy_shape_factor_quad.py`) and
`test_marginal_matches_scipy_truth_table_beta_alpha_below_one_g_scan`
(`test_galaxy_shape_factor_fixed_quad.py`) pin the current behavior against
regression. `FixedQuad` is the one to trust for this population today.

## `NcGalaxyShapeFactorQuad`: rejected implementations

Before settling on Divonne cubature over the lensed frame $\chi_L$ with
explicit peak hints, two earlier approaches were tried and rejected:

1. Evaluating $P_\mathrm{pop}$ directly at $\chi_I$ (not $\chi_L$) via
   h-adaptive `NcmIntegralND` cubature.
2. Cuba's Cuhre (fixed-degree base rule, no explicit peak hints) with a box
   scaled to $\sigma_\mathrm{noise}$.

Both silently returned confidently wrong results — off by orders of
magnitude, at tight `reltol` — whenever the population was narrow relative
to the integration box and off-center: neither has a mechanism to notice an
isolated feature it never samples near. Divonne's explicit peak hints solve
this directly by telling the search where to look.

A related mistake: the second peak hint ($f_g(0)$, the population's peak
location under the disc) was briefly hardcoded as $g$. This is only correct
in the TRACE_DET convention ($f_g(0)=g$); the TRACE convention's map gives
$2g/(1+|g|^2)$, and the hardcoded version silently missed the peak for
narrow, off-center TRACE-convention populations. Fixed by computing $f_g(0)$
via the actual forward map.

## `NcGalaxyShapeFactorFixedQuad`: the "no overlap" boundary bug

The originally-shipped domain construction had a fourth branch, "no
overlap" ($d\ge R_1+R_2$, i.e. the fixed $n_\sigma$ noise-disk window misses
the unit disc entirely), returning a fixed `1e-300` floor regardless of how
close $d$ was to that threshold. This produced an arbitrary, discontinuous
jump in the marginal: at `std_noise=0.03`, `R=1.239999 → R=1.240000` (an
infinitesimal change) jumped `-2lnL` by over 1000 for that one galaxy —
a real risk for any MC-style analysis where galaxies in different
realizations land on either side of this arbitrary, unphysical threshold
(the true noise kernel has infinite support).

First fix attempt, wrong: fall back to full-disc quadrature
(`_regen_unit_contained`) near that boundary. Looked fine at
`std_noise=0.03` (checked, a few percent error) but failed badly at smaller
`std_noise`: off by ~2350× at `std_noise=0.01`, ~10^14 at
`std_noise=0.005`, at the same node count that looked fine at 0.03. The
surviving probability there is a deep `exp(-x^2)` tail concentrated in a
narrow sliver near the disc edge closest to the observation — narrower the
smaller `std_noise` is — and a full-disc grid with a modest, uniformly-spaced
node count has no reason to sample near an exponentially-localized peak it
was never aimed at.

Lesson: validating a fix at only one parameter value is not validation,
especially near a domain boundary or an asymptotic/tail regime. Sweep the
actual parameter range that matters before declaring a fix good.

Correct fix: don't switch quadrature schemes — grow the lens branch's
own effective noise-disk radius (`R2_eff`, used only for domain
construction, not the fixed window used for branch-selection checks) so it
always reaches at least `NSIGMA_TAIL` (=8) sigma of noise-kernel tail depth
into the unit disc: `R2_eff = max(R2, (d-R1) + NSIGMA_TAIL*std_noise)`. Since
`R1+R2_eff > d` whenever `std_noise>0`, the old threshold is never reached,
so the separate "no overlap" branch was removed entirely (three branches,
not four). Guard: if this growth would itself make `R2_eff` fully contain
the unit disc, fall through to the full-disc branch instead. Verified
smooth and accurate (sub-percent to a few percent, down to `~1e-130`-scale
deep-tail values) against scipy across the actual `std_noise` range this
project uses (0.03–0.3); residual jump at the old boundary reduced to a few
tenths of a unit in `-2lnL`.

The genuine-lens branch's own parametrization degenerates at exactly
$d=R_1+R_2$ (both two-arc half-angles go to zero, collapsing the $(u,v)$
grid onto a single point regardless of node count — a parametrization
degeneracy, not a resolution one); the `R2_eff` fix keeps this threshold
permanently out of reach rather than trying to resolve through it.

## `NcGalaxyShapeFactorFixedQuad`: narrow-population limitation

A fixed grid cannot resolve a population much narrower than its node
spacing ($\sigma_\mathrm{pop}\lesssim0.05$, or a sharply concentrated Beta
population). Tried `ncm_spectral_compute_chebyshev_coeffs_adaptive_weighted`
(an adaptive weighted Chebyshev quadrature, since removed) as a
possible fix: it fails identically to the plain fixed grid (converges
confidently to an answer wrong by dozens of orders of magnitude), because
it's *passive* refinement (doubles resolution once its own coefficients
haven't decayed enough), not *active* peak-seeking like Divonne's explicit
hints — if the initial grid never samples near an isolated narrow peak, it
sees "nothing here" and stops. Not pursued further; use `Quad` for
narrower/more exotic populations. Production only ever uses Gaussian
populations with $\sigma_\mathrm{pop}\in(0.2,0.4)$, well inside `FixedQuad`'s
validated regime.

## `NcGalaxyShapeFactorFixedQuad`/`SeriesLensed`: branch-cost cliff

At `std_noise` roughly in $[0.09, 0.2]$ (where the noise-disk radius
$R_2=8\sigma_\mathrm{noise}$ is close to the unit-disc radius $R_1=1$),
nearly every galaxy in a realistic population lands in `FixedQuad`'s
expensive genuine-lens branch (1681 nodes at the default `n-lens=41`)
instead of the cheap contained branches (~225–961 nodes) — measured
directly: 198/200 galaxies at `std_noise=0.12`. This project's actual
production regime, `std_noise~0.3`, is outside this range and is in fact
`FixedQuad`'s cheapest, cleanest regime.

An adaptive-`n_lens` calibration (minimal node count reaching a target
`reltol`, ported from the `pz_auto_nodes` branch's `ncm_integral_fixed_calibrate`
pattern) was prototyped in Python across 21 configs in the expensive middle
range: calibrated `n_lens` ranged 23–29 (529–841 nodes) vs. the fixed
default 41 (1681 nodes) — mean 2.70× fewer nodes. Prototype scripts:
`dev-notes/wl_fixed_quad_lens_nlens_calibration.py`,
`dev-notes/wl_fixed_quad_lens_domain_prototype.py`.

Shipped as the opt-in `auto-lens-nodes`/`lens-node-reltol` properties on
`NcGalaxyShapeFactorFixedQuad` (default off, so the existing `rtol=2e-4`
`n_lens=41` behavior is unchanged unless a caller opts in). A full
mass-recovery sweep with `auto-lens-nodes` enabled shows 0 crashed cells
across the previously-affected `std_noise` range, at 1.3-1.75× lower cost.

## `SeriesLensed`/`Series`: large-$g$ crash (fixed, commit `f3f6db7b`)

Found via a broad mass-recovery Monte-Carlo sweep (true cluster mass up to
$3\times10^{15}\,M_\odot$, `std_noise`$\in[0.03,0.3]$,
$N_\mathrm{gal}\in[3000,15000]$): both `SeriesLensed` and the (now-removed)
noise-side `Series` could fatally abort the whole fitting process — not
just return an inaccurate number — for a small tail of galaxies at high
enough cluster mass.

Root cause: $J(g)$ is evaluated by Horner's rule on cached, $g$-independent
coefficients — an exact degree-$N$ polynomial in $g$. Any nonconstant
polynomial satisfies $J(g)\to\pm\infty$ as $g\to\infty$; if $J(g)$ starts
positive at $g=0$ (it must) and trends downward as $g$ grows (the common
case), it is *guaranteed* to cross zero at some finite $g$ and diverge to
$-\infty$ beyond that. At the crash-triggering configuration
($R=0.3825$, $\sigma_\mathrm{noise}=0.03$, $\sigma_\mathrm{pop}=0.28$, $N=4$),
$J(g)$ crosses zero at $g\approx0.29$–$0.30$. Once $J(g)<0$,
`eval_ln_marginal`'s $\log J(g)$ is `NaN`, which reaches
`NcDataClusterWLFactor`'s adaptive redshift integral and aborts the whole
process (`ncm_integral1d_eval_lnint`'s `g_error()` path, uncatchable from
Python). Checked directly: the crossing is not an artifact of the
$\rho$-integration — a single isolated $(\rho,\theta)=(R,\phi)$ term of the
sum crosses zero at essentially the same $g$, since the noise envelope's
weight is concentrated right around $\rho\approx R$.

A candidate fix that didn't pan out: reparametrizing $g=\tanh(\zeta/2)$
(a "rapidity", linearizing shear composition the way it linearizes
relativistic velocity addition). Tested at a single isolated near-disc-edge
point ($\rho=0.99$): a real, order-of-magnitude improvement. But pushed
through the actual radial quadrature at the real crash configuration, it is
*slightly worse*, not better — the rapidity substitution's benefit lives at
the disc edge, but the integral's weight lives near $R$, which for this
(and most) configurations isn't there.

The fix actually shipped: guard $J(g)$'s sign (and NaN) directly —
`J(g) > 0 ? J(g) : 1e-300`, a comfortably positive floor ($\log\approx-691$,
never $-\infty$). A first attempt used a smooth window in $g$ instead
(worried a bare clamp's slope discontinuity would defeat the caller's
adaptive integrator), but that broke the test asserting a *higher*
truncation order stays accurate further out than a lower one — a fixed
$g$-window isn't order-aware, since the crossing point depends on both $N$
and $(R,\phi,\sigma_\mathrm{noise})$. The bare sign/NaN guard is
order-agnostic and was applied identically to both `SeriesLensed` and the
(now-removed) `Series`.

## `SeriesLensed` derivation: rejected approaches and a bug

- A first naive attempt at the population-side Taylor coefficients used a
  $g$-Taylor extraction via fixed-step central differences; turned out to
  be numerically unstable at high order for an unrelated reason ($h^n$
  cancellation, not a convergence failure of the true series — confirmed
  with `mpmath`'s adaptive-precision differentiation). Fixed by using the
  closed-form $\chi_I(\chi_L,g)$/Jacobian series instead (no finite
  differences anywhere).
- The guard on $J(g)$'s sign is checked against a fixed threshold in
  principle simpler than a $g$-magnitude cutoff — see the crash section
  above for why a fixed $g$-window doesn't work (order-dependent crossing
  point).

## Noise-side `Series` derivation: bugs found during derivation

- Rotation-covariance bug: the first version of the noise-kernel series
  (Step 2 in `docs/theory/nc/lss/galaxy/wl_shape_marginalization_series.qmd`) assumed
  $f_g$ commutes with rotating $\chi_I$ (equivalently, rotating
  $\epsilon_\mathrm{obs}$ to lie on the real axis before expanding) while
  keeping $g$ real and fixed. It does not — full rotation covariance
  requires $g$ to rotate too. The mistake produced $O(g)$ truncation
  "errors" against the brute-force integral that did *not* shrink as
  $g\to0$ — the tell that something was structurally wrong, not just
  imprecise. Fixed by keeping $\epsilon_\mathrm{obs}$ as a general complex
  parameter throughout instead of rotating it away. Lesson: this is exactly
  the class of mistake that demands checking every closed-form derivation
  step against a brute-force numerical reference before trusting it.
- Sympy extraction bug (TRACE/$\chi$ convention derivation): a first
  attempt used `sp.fraction()` + `Poly(den,w).degree()` to auto-detect how
  much to clear denominators by, which silently dropped the
  $\sigma_\mathrm{noise}^2$ part of a mixed $(w,\sigma^2)$ denominator for
  $m\ge2$ — the $w$-structure of the printed coefficients looked plausible,
  but the $1/\sigma^{2m}$ factor was missing. Caught by an explicit
  cross-check ($c_1$ recomputed two ways), not by inspection. Fixed by
  clearing with an explicit $w^{2m}$ instead of auto-detecting.

## `nc_galaxy_shape_intrinsic_mode.c` (TRACE closed-form mode-finder): off-by-factor-of-2

The TRACE-convention closed-form theta-profile solves a quartic in
$t=\tan(\theta_B/4)$ (a Weierstrass-substitution variable). The actual angle
is $\theta_B/2$, not $\theta_B$ itself — i.e. the correct recovery is
$2\arctan(t)+\text{branch}\cdot\pi$, not $4\arctan(t)+\text{branch}\cdot2\pi$.
The wrong (factor-of-2) version caused a ~45% NaN-mismatch rate on the
first C implementation; caught by re-deriving from the verified Python
reference.

## `NcGalaxyShapeFactorFixedQuad`/shared header: performance work

Two rounds of profiling (`perf record`) on `FixedQuad`'s lens-branch hot
loop found and fixed three real costs, combined ~3.2× fewer perf samples
(26384 → 8164), bit-identical output throughout:

1. `exp(lndet_jac(...))`: the shared `nc_wl_ellipticity_lndet_jac_*_c()`
   computes the Jacobian via `log1p` then `FixedQuad` immediately
   exponentiated back to linear scale (it sums linearly, not in log-space)
   — roughly a quarter of runtime. Fixed by adding direct (non-log) variants
   `nc_wl_ellipticity_det_jac_{trace,trace_det}_c()` to the shared header
   (verified to match `exp(lndet_jac(...))` to `1e-9` relative precision).
2. `hypot`/`atan2` were recomputed on every `eval_marginal` call just to
   check cache validity, even though `eps_obs` is fixed per galaxy across a
   fit. Fixed by comparing the raw `epsilon_obs_1`/`epsilon_obs_2` doubles
   directly, computing `R`/`phi` only inside the actual domain-rebuild path.
3. `apply_shear_inv`'s `cabs(g)<=1.0` branch check (a `hypot`-style sqrt)
   runs every call since `g` changes every call and can't be cached like the
   Jacobian round-trip. Fixed by comparing `|g|^2<=1.0` instead (identical
   since `sqrt` is monotonic) — in the shared header, so this also benefited
   `Quad`, `VarAdd`, `Laplace`, and the since-removed `Knots`.

Separately, `nc_wl_ellipticity.c`'s naive complex division
(`_nc_wl_ellipticity_cdiv`, skipping the overflow/underflow guards libc's
`__divdc3` provides) was added because those guards dominated runtime in
`nc_galaxy_shape_intrinsic_mode.c`'s per-galaxy mode search, which calls
`apply_shear`/`apply_shear_inv` repeatedly inside a finite-difference Newton
search — unneeded here since $g$/$\chi$ values are always within or near the
unit disk.

## `NcGalaxyShapeFactor`: rotate the shear, not the observed ellipticity

The per-galaxy cache used to store `epsilon_obs_t`/`epsilon_obs_x` (the
observed ellipticity pre-rotated into the tangential/cross frame) and
`c1_rot`/`c2_rot` (the calibration bias, same rotation). Both were rebuilt
on every `marginal()` call because the rotation angle $\phi$ depends on the
cluster's `ra`/`dec` — a free parameter in a real fit — so `epsilon_obs`,
which should be a fixed per-galaxy datum, silently changed with every model
state. This forced `FixedQuad`'s marginal-spline cache (keyed on
`epsilon_obs`) to rebuild from scratch on every evaluation instead of once
per thread.

Fixed by rotating the reduced shear into the data frame instead: the
marginal is exactly rotation-covariant
($P(\epsilon_\mathrm{obs}e^{ia}\mid ge^{ia})=P(\epsilon_\mathrm{obs}\mid g)$),
so rotating `gt+bias` by $e^{2i\phi}$ gives the identical answer as the old
convention, while `data->epsilon_obs_1/2` never changes. Verified against
the frozen legacy-oracle tests (rtol=1e-12), which caught a bug in an
earlier draft: only `gt` (tangential-native) should rotate — the
calibration bias is already expressed in `data->coord` and must be added
unrotated.

## Mass-recovery sweep: representative numbers

An initial full sweep (`N_\mathrm{gal}\times\text{std\_noise}\times\text{true\_mass}\times\text{method}`),
run before `NcDataClusterWLFactor` had `FIXED_NODES`/`auto-nodes` support
and before the `auto-lens-nodes` branch-cost-cliff fix above, found 109/120
cells converged cleanly and 11 timed out (all `n_gal>=12000`,
`std_noise=0.09–0.12`, the branch-cost-cliff zone above), with `LNINT` as
the only available redshift-integration method. At `std_noise=0.3`
(production regime), averaged across `n_gal`: VarAdd 3.83s/-27.0% bias,
`Series` (removed) 6.08s/-9.8%, `SeriesLensed` 8.68s/-9.8%, `Laplace`
23.37s/-9.2%, `FixedQuad` 59.32s/-7.6% (best accuracy, but slowest of the
well-behaved methods at this specific regime — a nuance against
overselling `FixedQuad` purely on the `Quad`-comparison speedup headline,
since `Quad` itself is infeasible at this scale: a feasibility demo found
no detectable mass signal out of `Quad` at `std_noise=0.3` even at 3000
galaxies, ~57 minutes of compute).

`NcDataClusterWLFactor` now also implements `FIXED_NODES` (with the
`auto-nodes` calibration) and `CUBATURE`, matching `NcDataClusterWL`'s own
integ-method options. Switching the sweep to `FIXED_NODES` (verified to
match `LNINT` to machine precision) and applying the `auto-lens-nodes` fix
above brought the full 480-cell sweep to 0 crashed cells across all four
methods, with `SeriesLensed` the standout cost/accuracy pick (~1.9x
VarAdd's cost, matching `Laplace`/`FixedQuad`'s accuracy).

## `NcGalaxyShapeFactorFixedQuad`: replaced with a two-branch psi/native-chi_I design (2026)

The domain-intersection design above (three geometry branches: noise-
contained, unit-contained, genuine-lens, plus the effective-radius boundary
fix) is superseded. `Quad` was independently redesigned first (same
session) to integrate $\psi=f_h^{-1}(\chi_L)$ in exact finite polar
coordinates with a puncture correction, fixing a real `Quad` accuracy bug
for $\alpha<2$ Beta populations near $g\sim0.18$ (see above). Porting the
same $\psi$-reparametrization to `FixedQuad` as a single fixed polar grid
(replacing all three geometry branches) fixed that class' own long-standing
narrow-population/branch-cost-cliff issues above as a side effect — but
introduced a NEW failure at $|\epsilon_\mathrm{obs}|$ close to 1 combined
with broad $\sigma_\mathrm{noise}$ (worst case ~16% at $n=15$), traced to
the $\psi$-reparametrization's own Jacobian developing a huge
($\sim10^6\times$) dynamic range near the disc boundary there — a
structural property of the reparametrization itself, not fixable by more
radial resolution alone.

A radial two-panel split (exact split radius via a Möbius circumcircle
construction — three boundary points of the physical noise disc mapped
through $f_h^{-1}$ and circumscribed, since Möbius maps send circles to
circles exactly) fully fixed the "far from pop pull" / small-noise regime,
but not this new one: the difficulty there is the Jacobian itself, not
where the noise kernel's mass sits within the disc. The fix was a second,
complementary scheme instead: integrate directly in $\chi_I$'s own polar
coordinates when the noise kernel is broad enough to cover the whole disc
($1+|\epsilon_\mathrm{obs}|\le8\sigma_\mathrm{noise}$) — no
reparametrization, no Jacobian for the population term (the quadrature
measure's own $r\,\mathrm{d}r$ cancels $P_\mathrm{pop}(r)/(2\pi r)$'s $1/r$
analytically), and, found while implementing it, no puncture correction
either: unlike $\psi$-space, this grid is centered on $\chi_I=0$ itself, so
the noise kernel can be evaluated plainly and safely with no unrelated
singular point to protect against. Confirmed empirically: the plain
(uncorrected) form matches the corrected form's accuracy on the very case
that originally motivated the correction (Beta $\alpha=1.55$), converging
cleanly with node count — the correction was only ever needed because the
OLD geometry-branch design gridded in $\chi_L$-space and inverted to
$\chi_I$, unevenly sparsifying nodes near the singularity; gridding
natively in $\chi_I$ from the start never has that problem.

An 840-case sweep (7 Beta $\alpha$ values, both ellipticity conventions, 5
$|\epsilon_\mathrm{obs}|$, 4 $\sigma_\mathrm{noise}$, 3 shears) confirmed
the two-branch switch closes essentially the whole gap: single-panel and
two-panel alone both peak at 15–17% error, always in the same
$|\epsilon_\mathrm{obs}|\approx0.95,\sigma_\mathrm{noise}=0.35$-type
corner; the switch brings the worst case down to 2.0% (a Beta
$\alpha=3$/tiny-$\sigma_\mathrm{noise}$ resolution edge, not the puncture
problem), median error $\sim10^{-6}$. A third candidate (stereographic
$(u,v)$-plane substitution applied to $\psi$, hypothesized to have its own
Jacobian cancel the reparametrization's) was tried and rejected: it neither
fixes the boundary regime cleanly nor preserves the small-noise regime's
accuracy (up to 600% error on unrelated cases).

See `docs/theory/nc/lss/galaxy/wl_shape_marginalization_fixed_quad.qmd` for the shipped
design.

## `NcGalaxyShapeFactor`/`NcDataClusterWLFactor`: cache-invalidation bugs from pkey hashes (2026-07)

The Factor classes detect model changes with hashes built from
`ncm_model_state_get_pkey ()` values, by design, instead of `NcmModelCtrl`. Six staleness
bugs came out of that during the `galaxy-sd-calculators` work. Each was reproduced with a
minimal script against the real object before it was fixed, and each became a regression
test in `tests/python/nc/data/test_data_cluster_wl_factor_parity.py` or
`tests/python/nc/lss/galaxy/test_galaxy_shape_factor_cache_consistency.py`.

**Facts about the pkey that the bugs depend on.** The pkey of a model reflects only that
model's own parameters. It does not recurse into submodels
(`ncm_model_add_submodel`/`ncm_model_peek_submodel`); only `ncm_model_ctrl_update ()` does.
It is one counter per object, so it bumps when any parameter of the model changes. Plain
GObject properties bump nothing. The `ncm_model_param_set` family bumps it even when the
value assigned equals the current one.

**1. A submodel's parameter.** `optzs_hash` in `nc_galaxy_shape_factor.c` combined the
pkeys of `cosmo`, `density_profile` and `surface_mass_density`. The mass lives on
`NcHaloMassSummary`, a submodel of `NcHaloDensityProfile`
(`nc_halo_density_profile_peek_mass_summary`). Changing the mass bumped the mass
summary's pkey every time; the profile's own pkey bumped only the first few times, as a
side effect of `nc_halo_density_profile_r_s_rho_s`'s lazy recompute, and then stayed
constant for any mass value already visited. After one `resample ()` plus refit cycle the
likelihood stayed at whatever mass had last triggered the recompute. Found by a test that
asserts `m2lnL` changes when the mass changes and prints the raw pkeys at each step. Fix:
hash the submodel's own pkey directly.

**2. A model the block reads but the hash omits.** The same `optzs_hash` left out
`halo_position`, although the refresh block reads `z_cl` from it and uses it for
`lens_ctx`, `r_s` and `rho_s`. No submodel involved: the hash under-covered what the
guarded block reads. The audit that finds this greps the block body for every
`ncm_mset_peek` and model getter, not only the function's arguments.

**3. Over-invalidation from a borrowed flag.** In the `FIXED_NODES` port
(`nc_data_cluster_wl_factor.c`), `fixed_grid_changed` was first derived from
`radius_changed`, itself a hash over `halo_position` and `cosmo`. That hash bumps on any
`halo_position` parameter, so a miscentering model moving RA and Dec rebuilt the
per-galaxy quadrature grid on every fit iteration although the grid depends on `z_cl`
alone. Fix: a dedicated scalar sentinel `fixed_nodes_zcl`, seeded with `GSL_NAN`, the same
device the legacy `NcDataClusterWL` already had for the same reason. Sandro found this one
in review.

**4. A cache that no model hash can see.** `sigma_cache` was gated on
`radius_changed || optzs_changed`. Switching `integ-method` from `LNINT` to `FIXED_NODES`
in the middle of a run, with no change to the mset, raises neither flag, because the
`LNINT` path had kept both hashes current. Whether a given consumer has ever computed its
cache is not a property of the source model. Fix: a per-consumer sentinel, as in 3.

**5. A grid sized from properties.** The grid was sized from `n_nodes` and `rule_n`,
orchestrator properties rather than model parameters. Changing them bumps no pkey, so the
grid went stale and a size-mismatched subvector reached
`ncm_integral_fixed_integ_vec_mult`, corrupting the heap. Fix: last-seen values with zero
forcing the first rebuild, independent of any model pkey.

**6. A flag read after its reset.** `self->obs_changed` was read in five `*_changed`
computations a few lines after `prepare ()` had set it to `FALSE` in the same function, so
the `obs_changed ||` term was dead in all five. It stayed invisible there because each
hash field starts at 0 and a real hash differs from 0, so the first evaluation was caught
anyway. It was visible for the new `fixed_grid_changed`, whose comparisons (`z_cl`,
`n_nodes`, `rule_n`) all matched their last-seen values after a `set_obs ()` catalog swap
touched no model: every galaxy came out at `NC_GALAXY_LOW_PROB`. This bug predates the
`FIXED_NODES` work. Fix: capture the flag in a local before the reset and read the local.
The audit here is about when a mutable flag is reset relative to each read, not whether
it is read.

**The probe that catches staleness.** Set parameter A, read the hash or `m2lnL`; set A to
a value not yet seen, read again and expect a change; set A back to the first value and
expect a change again. The return to a visited value is the step that exposes bugs 1 and
2; a test that only moves to new values passes with them present.

**A test-harness caution.** Because `param_set` bumps the pkey unconditionally, a
regression test that keeps one model instance and re-sets every knob at every step makes
every consumer's hash change at every step, and reported bugs 1 and 2 as passing until it
was changed to touch only the knobs that differ from the previous configuration
(`_set_config` against `prev_config` in the cache-consistency test). In a fit or MCMC only
the varied models are touched, so this concerns test harnesses only (Sandro, 2026-07-05).

**Open.** NumCosmo has no per-parameter change detection: a consumer that depends on one
parameter of a model either accepts over-invalidation from the whole-model pkey or keeps a
last-seen copy of that parameter. A general structure for this is part of the planned
snapshot/calculator protocol (`dev-notes/snapshot_calc_protocol.md`), not something to
build per call site.

## Cross-check against the legacy classes (2026-07-16)

Scope agreed with Sandro: the legacy `nc_galaxy_sd_shape_*`, `nc_galaxy_sd_obs_redshift_*`
and `nc_galaxy_position_*` classes provide an oracle only for the variance-add shape
approximation (`VarAdd`, `GaussGlobal` or per-galaxy `GaussLocal` sigma), the `Composed`
and `Spline` redshift schemes, and the `Flat` position. The schemes without a legacy
oracle (`Quad`, `SeriesLensed`, `FixedQuad`, `Laplace`; the Beta population) were excluded
from this pass and are validated elsewhere in this document. `NcGalaxyRedshiftFactorSpec`
(legacy `NcGalaxySDObsRedshiftSpec`, fixed redshift) has no new-side equivalent and was
not implemented.

Before this pass one combination had been checked at the orchestrator level
(`NcDataClusterWLFactor` against `NcDataClusterWL`): VarAdd+GaussGlobal x Composed x Flat.
Added:

- `tests/python/nc/lss/galaxy/test_galaxy_redshift_factor_spline_legacy_parity.py`:
  bit parity between `NcGalaxyRedshiftFactorSpline` and legacy `NcGalaxySDObsRedshiftPz`
  (same `-2 log(y + 1e-5)` inverse-CDF transform, same `NcmStatsDist1dSpline` with
  reltol 1e-5, same `nc_galaxy_wl_obs_{peek,set}_pz` slot; the only difference is when
  the lazy distribution is built). This corrects the docstring of
  `test_galaxy_redshift_factor_spline.py`, which claimed no legacy class shares the math.
  Removed in 2026-11 with the frozen tables it read: `NcGalaxyRedshiftFactorSpline` now
  evaluates $s^2$, with $s$ the order-6 B-spline of $\sqrt{p}$ through the table, and no
  longer shares the legacy cubic or its sampler.
- `test_resample_matches_legacy` in `test_data_cluster_wl_factor_parity.py`: same-seed
  `resample ()` on both engines, raw regenerated columns compared bit for bit; every
  earlier resample test compared new against new.
- `tests/python/nc/data/test_data_cluster_wl_factor_parity_combinations.py`:
  orchestrator-level parity for `(GaussGlobal, Spline)`, `(GaussLocal, Spline)`,
  `(GaussLocal, Composed)`, each with `m2lnL_val` at three masses, per-galaxy breakdown,
  `FIXED_NODES` against the legacy default, and resample parity, with nonzero
  multiplicative and additive calibration bias on every galaxy. `shape = global` is
  bit-exact; `shape = local` uses rtol 1e-8 on `epsilon_obs` (bisection against Newton).

Result: all pass, no product bug. Two fixture-side facts: a synthetic p(z) spline whose
domain is much wider than its peak (25 sigma) aborts inside `ncm_ode_spline_prepare` when
`NcmStatsDist1dSpline` builds its inverse CDF, so size the domain from `zp +/- 6 sigma`;
and a galaxy whose `zp - 6 sigma` lands exactly on `z_cl` puts the adaptive integrator's
lower bound on the shear step and `ncm_integral1d_eval_lnint` fails for `GaussLocal`
(legacy `hsm_gauss.c` nudges `z_cl` by `1 + GSL_DBL_EPSILON` for the same reason).

Real-data check the same day (student's HWL16a-002 catalog, 15011 galaxies): the
"different best fits between the two infrastructures" were `SeriesLensed + GaussLocal +
Spline` against the legacy variance-add approximation, a method difference (+0.0225 dex,
matching the documented `SeriesLensed` correction). On the same catalog `VarAdd` equals
legacy to the last digit on one realization and on 150 of 150 row-paired MC realizations,
and a full posterior comparison with the Stretch walker (16 walkers x 3200 steps) agreed
in mean to 0.45 sigma of the standard error and in quantiles to 0.001-0.006 dex against a
0.11 dex posterior width. A KS test on the raw autocorrelated samples reports p = 0.00027
and is not meaningful; the autocorrelation-corrected comparison is.

## Mass-recovery sweep at N = 200 realizations per cell (2026-07)

Driven by `numcosmo run mc` (`Ncm.FitMC`) rather than a custom harness: an experiment
YAML and a fiducial model set per (method, std_noise, true_mass) cell, `--nmc 200`, a
cell-unique seed, called unconditionally so the native `.mc.fits` resume handles
restarts. 216 cells: 9 masses from 1e14 to 3e15, 8 `std_noise` values from 0.03 to 0.3,
three methods (`VarAdd`, `SeriesLensed`, legacy `NcDataClusterWL`), `FIXED_NODES` with 20
nodes and rule 5, 8000 galaxies; no crash in 43,200 realizations. Exclusion: recovered
`log10M` within 0.01 of the lower bound (0.13 % of realizations at this catalog size).

- `VarAdd` equals legacy in 67 of 72 cells to 15 significant figures in the mean
  recovered `log10M`; the other five differ at the 1e-6 to 1e-4 dex level (optimizer
  tolerance).
- At `std_noise = 0.30`, averaged over the nine masses, `VarAdd` and legacy are biased by
  about -24.7 % in mass and `SeriesLensed` by about -3.2 %; at `std_noise = 0.03` all three
  agree at -1.1 to -1.3 %.

Two facts about `Ncm.FitMC` from this run: the per-realization resample step is always
serialized (`#pragma omp critical(resample_phase)`), and `resample ()` costs 0.15-0.22 s
per call at 8000 galaxies in the high-mass cells, so for cheap methods the wall time is
set by that serial floor, not by the thread count; and its `--nthreads` flag has no effect
above 1, the concurrency is `OMP_NUM_THREADS`.

## `NcGalaxyShapeFactorMomentSeries`: a map error in its own design note, found before implementation (2026)

The design note this class was built from (`MOMENT_SERIES.md`, repository
root) gives the TRACE_DET forward map's series recursion as
$c_j = n_j - \bar\epsilon_s\,c_{j-1}$ (denominator $D=1+g\bar\epsilon_s$),
implying $\langle\epsilon_\mathrm{obs}\rangle=(1-M_2)g$. The map this
codebase actually implements
(`nc_wl_ellipticity_apply_shear_trace_det_ptr`/the inline
`nc_wl_ellipticity_apply_shear_trace_det`, both in `nc_wl_ellipticity.h`) is
`(e + g) / (1.0 + conj(g) * e)`, holomorphic in the intrinsic ellipticity,
with the conjugate on $g$, not on $\epsilon$. Under the class's own
tangential gauge fix ($g$ real) the correct recursion is
$c_j = n_j - \epsilon_s\,c_{j-1}$ instead, giving
$\langle\epsilon_\mathrm{obs}\rangle=g$ **exactly** (the responsivity term
vanishes identically, not just at $n=1$).

Found by cross-checking both candidate recursions against two independent
sources before writing any C: a brute-force 2D quadrature of the true map
(reproducing $g$ exactly, not $(1-M_2)g$); and
`nc_galaxy_shape_factor_direct_estimate()`'s TRACE_DET branch, whose
comment already states "epsilon convention: `<epsilon> = g`, no
responsivity factor R". Both agree with the corrected recursion and neither
agrees with the note's stated one.

The TRACE recursion in the same note is correct as written and needed no
change; it was checked the same way, against
`nc_wl_ellipticity_apply_shear_trace_ptr` and against
`direct_estimate()`'s TRACE responsivity $R=1-\langle e_\mathrm{rms}^2\rangle$,
which is exactly the corrected $m_1=2-M_2$.

A second departure from the note: its own step ordering (§4.1) builds the
coefficient tables "per population, in `prepare()`". The tables are
rational functions of `(ellip-conv, trunc-order)` alone (the population
enters only through radial moments contracted against them afterward), so
building them in `prepare()` would repeat that $O(n^3)$ work once per
galaxy per MCMC step under a per-galaxy population
(`NcGalaxyShapePopGaussLocal`, whose `prepare()` runs per galaxy, unlike a
global population's). They are built once in `constructed()` instead,
alongside the convention dispatch; the per-galaxy contraction against that
galaxy's moments still happens in `prepare()`'s usual cache-refresh slot.

## `NcGalaxyShapeFactorTiltedSeries`: three departures from its design notes (2026)

The design notes this class was built from (`TILT_SERIES.md` and
`tilt_series.tex`, repository root) leave the tilt parameter's higher-order
coefficients $\lambda^{(p)}$ as "computed numerically here; for production
[they] should be reduced symbolically to rational functions of
$(M_2,M_4,M_6,\dots,\sigma_\nu^2)$ and hardcoded, matching how $m_j/v_j/w_j$
already ship" (`TILT_SERIES.md` §8). That production plan was not followed.
Hardcoding a fixed symbolic form freezes both the truncation order (unlike
`NcGalaxyShapeFactorMomentSeries`, whose target-series tables are already
built to arbitrary order at construction time) and the population's
functional form, which reopens the population-genericity question that
§6/§8 of the same note close. Instead, $\lambda(g)$ and $W(g)$
are solved via a noise-integrated generating function
$Z(\lambda)=\mathbb{E}_{P_0}[e^{\lambda\cdot T}]$, expanded as a formal power
series in $g$ using the population's own radial moments
(`nc_galaxy_shape_pop_moment_2k()`) at each order: this is exact, reaches any
`trunc-order` with the same code, and works for every population the class
docs claim to support (`NcGalaxyShapePopBeta` included), which a fixed
symbolic reduction for one population parametrization could
not. See `nc_galaxy_shape_factor_tilted_series.c`'s own top-of-file and
`_tilted_series_solve()`/`_tilted_series_compute_D()` comments for the
derivation.

Validated against the design notes before this was trusted: a from-scratch
Python re-derivation (not sharing any code with either the tex or the C
class) reproduced `TILT_SERIES.md`'s published $V$ matrix
($0.183144, 0.050334, -0.005583$) and the full $\lambda^{(1..5)}$ table
exactly, to six significant figures. The one number that did *not* match
was the tex's printed Gaussian-core value at $|g|=0.25$, $N=9$:
$m=\lambda_1 c_t = 0.595680$ (tex §4.2). Both the from-scratch Python
re-derivation and this class's own evaluated $\lambda(g)$ agree with each
other exactly on $m=0.595548$, a $0.022\%$ discrepancy from the tex's
printed value, while $c_t=0.253087$ and $c_x=0.224074$ (the other two
numbers in the same tex sentence) match exactly. Two independent
implementations agreeing with each other and disagreeing with a single
printed reference number is evidence the *reference* value is itself
series/precision-limited (the tex's own §8 repeatedly documents comparably
small residuals as "series-limited, not quadrature-limited" for adjacent
quantities), not evidence of a bug here. It is recorded rather than chased
further; see the test suite's module docstring
(`tests/python/nc/lss/galaxy/test_galaxy_shape_factor_tilted_series.py`).

**Second departure.** `TILT_SERIES.md` §6 claims the per-evaluation cost is
"cheaper than the Gaussian... No `log`, no division, no `exp`". That is true
only of `eval_ln_marginal`. `eval_marginal` needs a final `exp()` to undo the
log-domain evaluation, and it is `eval_marginal`, not `eval_ln_marginal`,
that the fixed-nodes pipeline path
(`nc_galaxy_shape_factor_eval_at_nodes()`) actually calls
(`nc_galaxy_shape_factor.c:1488`). So on the path the pipeline runs, this
class is not cheaper than `MomentSeries`' Gaussian evaluation; the class
docs state the operation count of that path instead of repeating the note's claim.

**Third departure, a convention mismatch rather than a design choice.**
`tilt_series.tex`'s closed form for $\ln P_0$ (Remark 3.5) uses $P_\text{pop}$
as the population's raw 2-D area density. NumCosmo's own
`nc_galaxy_shape_pop_eval_p()` is instead the *radial marginal*, with the disc
measure $2\pi r$ already included (`nc_galaxy_shape_pop.h`'s own doc
comment). Substituting NumCosmo's convention into the tex's polar-coordinate
convolution derivation changes which exponential form is stable to evaluate:
the raw form needs $I_0(Rr/\sigma_\nu^2)$ against $\exp[-(R^2+r^2)/2\sigma_\nu^2]$,
while NumCosmo's convention (after the $2\pi r$ cancels against the r-Jacobian
already in the tex's own integral) is best evaluated as
$I_{0,\text{scaled}}(Rr/\sigma_\nu^2)$ against $\exp[-(R-r)^2/2\sigma_\nu^2]$,
the same numerical-stability form tex Remark 3.4 already states for the
Marcum-$Q$ closed form, but it has to be re-derived from scratch for the
radial-marginal convention rather than copied, because the prefactor and the
exponent both change, not just the prefactor. Getting this wrong would not
error: it silently returns $\ln P_0$ for the wrong radial convention.
Verified against an independent from-scratch trapezoid reference to six
decimal digits across the full catalog $\sigma_\nu$ range, including the
sharp small-$\sigma_\nu$, near-disc-boundary corner where
`NcGalaxyShapeFactorFixedQuad`'s own default resolution (`n-radial=n-angular=21`)
is under-converged (confirmed by re-running `FixedQuad` at much
higher resolution, which converges toward this class's answer).

## `NcGalaxyShapeFactorTiltedSeries`: default `trunc-order` lowered to 5, exact-truncation and cache-split optimizations (2026)

An externally measured bias comparison across `trunc-order` $\in\{5,7,9\}$
(medians and the hardest small-$\sigma_\nu$ corner of the catalog box)
found the remaining calibration bias numerically negligible at every one of
these orders once the solve is correct: $N=7$ within $0.005\%$ of $N=9$ on
calibration and $0.004\%$ on bias everywhere including the hardest corner,
and even $N=5$ at only $+0.061\%$ bias in that corner. Since the class's own
default was originally set an order of magnitude above
`NcGalaxyShapeFactorMomentSeries`' default of 5 purely on a *convergence
speed* argument, not a measured-bias one (see the departure recorded above),
and the measured bias changes by only a fraction of a percent with $N$ in
the worst cell, the default was lowered to match `MomentSeries`' own: **5**.
`trunc-order` remains a `CONSTRUCT_ONLY` property, so any caller needing the
old behavior can still request `trunc-order=9` explicitly.

Two optimizations landed alongside the default change:

- **Exact order-truncation in the solve.** At order $p$ in
  `_tilted_series_solve()`'s order-by-order loop, only the $g^p$ coefficient
  of each generating-function series is ever consumed, and every series
  operation in this file (`series_mul`, `series_recip`, `series_log`) is
  lower-triangular: coefficient $p$ of the output depends only on input
  coefficients $\le p$. The loop previously called
  `_tilted_series_compute_D()` and every series op after it at the full
  `trunc-order` $N$ on every pass; it now truncates the entire loop body to
  the *current* order $p$, which is exact, not approximate (only the final
  post-loop pass, which reads off the complete $W(g)$, still runs at the
  full $N$). Measured setup cost after this change: 94 $\mu$s/galaxy at
  $N=5$ (was 159 $\mu$s pre-optimization, externally measured), 226 $\mu$s at
  $N=7$, 506 $\mu$s at $N=9$ (was 1246 $\mu$s); combined with the default
  change, a 41k-galaxy cluster's one-time setup cost drops from roughly 52 s
  to under 4 s.
- **Split per-galaxy cache.** `NcGalaxyShapeFactorTiltedSeriesLData`
  previously invalidated $\lambda(g)$, $W(g)$ *and* $\ln P_0$ together on any
  change to `(pop_hash, sn, R)`, even though $\lambda(g)$/$W(g)$ never depend
  on $R$ (`_tilted_series_solve()`'s inputs carry no $R$ dependence at all).
  The cache is now two independently validated groups,
  $(\lambda,W,\text{lam\_bound})$ keyed on `(pop_hash, sn)` and $\ln P_0$
  keyed on `(pop_hash, sn, R^2)`, so an $R$-only change at fixed `sn` no
  longer re-runs the $3\times3$-solve-per-order loop. This is a
  correctness-preserving refactor with no effect on the fixed-nodes pipeline
  path (where $R$ is constant per galaxy for the life of a fit); its benefit
  is confined to multi-$R$ evaluation paths (a scan at fixed noise,
  `nc_galaxy_shape_factor_gen()` sweeping `epsilon_obs` at fixed
  `std_noise`).

A third proposal from the same external review, replacing the
order-by-order solve with Newton's method on the formal power series, using
the true series-valued Jacobian $\nabla^2W(\lambda(g))=\mathrm{Cov}_\lambda(T)$
to double the number of correct orders per pass ($\approx\log_2 N$ passes
instead of $N$), was *not* implemented. The review itself only recommended
it "if (1) and (2) aren't enough", conditioned on the old $N=9$ default;
under the new $N=5$ default, order-by-order truncated to the working order
is already a handful of cheap linear passes ($p=1..5$), while Newton would
need a doubled-order Jacobian series (new quartic-moment machinery: $D_{3,0}$,
$D_{4,0}$, $D_{0,4}$, $D_{1,2}$, $D_{2,2}$) and a $3\times3$ series-matrix
inversion for a routine this class already validates against the tex's own
published $\lambda^{(1..5)}$ table to six figures: not a trade worth making
at this order for savings the measurement above shows are already small.

One low-order correctness fix was found by testing `trunc-order` down to 1
(not just the default) rather than by the optimization work itself:
`_tilted_series_solve()` unconditionally reads `M[1]` and `M[2]` to build the
closed-form $V=\mathrm{Cov}_{P_0}(T)$ regardless of `trunc-order`, but
`n_M = MAX(n_moments, trunc-order/2 + 2)` could give `n_M=2` at
`trunc-order=1`, an out-of-bounds read of `M[2]` (manifesting as a spurious
`det2 > 0.0` assertion failure, not a crash at the actual read). Fixed by
flooring `n_M` at 3 unconditionally.

## `NcGalaxyShapeFactorTiltedSeries`: ordered in $\delta$, with an endpoint-corrected target (2026)

The class used to keep the **$g$-coefficients** of the target moments and
evaluate them at $s_K(\delta)$, a truncated Taylor section of the inverse map
$g(\delta)$. That made the model bounded and invariant under $g\to1/g$, which
was the point, but it left the coefficients expressed in a variable the exact
answer is not a function of. It is now ordered in $\delta = 2g/(1+g^2)$
throughout: the coefficients are the $\delta$-coefficients of the same exact
moments, and the argument is $\delta$ itself.

### Why the re-expansion needs an endpoint correction

Ordering in $\delta$ alone is *inadmissible*, not merely less accurate. The
discarded tail of $C_t$ is positive term by term, so every truncation
undershoots it; and the exact $C_t$ vanishes at $\delta=1$, where the shear
map sends the whole unit disc to the single point $\chi=1$ and the marginal
is exactly the noise kernel centered on $(1,0)$. The undershoot therefore
makes $C_t$ negative near the critical curve, and a target with $C_t<0$ is
not the moment vector of any distribution: the moment conditions then have
no solution at all, at any order.

The individual omitted coefficients are unknown; their *sum* is not, because
the endpoint is known in closed form. In the increment convention the target
uses, $\Delta_1\to1$, $\Delta_2\to1-M_2/2$, $\Delta_3\to-M_2/2$. Adding
(endpoint $-$ retained sum) at the first unused order of each parity leaves
every retained coefficient untouched and makes the truncation exact at
$\delta=1$. This is exactly the truncation of $\Delta = E + (1-\delta^2)H$
with $H$ truncated: telescoping that product reproduces the retained
coefficients plus one leftover term whose coefficient is precisely the
correction. (The commonly stated $(1-\delta^2)G(\delta)$ form applies only to
a quantity that *vanishes* at $\delta=1$, which $\Delta_2$ and $\Delta_3$ do
not.)

The endpoint values need no branch on `ellip-conv`: at $g=1$ both the `TRACE`
and the `TRACE_DET` maps collapse to 1 identically, whatever the source
ellipticity.

### The change of basis is folded into the shared tables

The correction is placed two orders above the truncation, so `trunc-order` keeps
its meaning (the number of true moment orders) and a derived
`solve_order = trunc_order + 2` carries the endpoint terms.

`MomentSeries`' shared table build produces $g$-coefficients. Both that
contraction and the change of basis are linear, so they commute, and the
conversion is done **once at construction**, on the tables, rather than per
galaxy on the contracted series. The row layout is unchanged, because
$g(\delta)$ is odd with no constant term and the row index is the same
function of the exponent in both variables. Two facts make this exact:
$\delta$-coefficient $p$ of $f(g(\delta))$ depends only on $g$-coefficients
$\le p$, so rows $0..N$ come out as the exact $\delta$-coefficients; and the
tables stop at $N$, so the two correction slots fall in an all-zero region.

### What was measured

Against `NcGalaxyShapeFactorFixedQuad` at a resolution verified converged
(identical through $1600\times1024$):

- **Accuracy improves in some cases and worsens in others.** Over a 36-point box (two
  populations $\times$ three noise levels $\times$ six shears, worst case over
  four observed ellipticities) the $\delta$ ordering is better in 23 cases and
  worse in 13. The gains are at large shear on narrow populations (up to
  $6\times$); the losses are on the wide population at large noise and large
  shear (up to $1.5\times$ worse).
- **At the critical curve it is closer in every case.** Against the exact
  $\mathcal{N}(\chi;(1,0),\sigma_\nu^2)$ limit, over twelve
  (population, $\sigma_\nu$, order) combinations, the new ordering is closer
  in all twelve, by $1.4\times$ to $21\times$. The old ordering's error there
  often *grew* with order; the new one's does not.
- **Both orderings converge to the same limit.** At $|g|=0.25$ the recovered
  Gaussian core agrees to nine significant figures between the two schemes at
  high order, from opposite sides, which is what justifies treating those
  numbers as a reference rather than a recording of current output. The old
  ordering converges *faster* at that moderate shear.
- **Cost rises $1.29\times$** on the cold per-galaxy path at the default
  order ($5.6\to7.2\,\mu$s), and $1.16$–$1.46\times$ over trunc-order 3–15.
  The new class at trunc-order $N$ costs what the old one cost at $N+2$,
  which is the expected cost of the two extra solve orders.

- **The growth of the error with order remains, much reduced.** On the narrow,
  low-noise corner ($\sigma_e=0.3$, $\sigma_\nu=0.05$,
  $|\chi_\mathrm{obs}|=0.8$, swept in $|g|$) the peak excess over the exact
  ceiling still grows with order, $+0.7$, $+2.4$, $+4.1$, $+5.8$ nats at
  orders 5, 9, 15, 21, so the standing advice that raising `trunc-order`
  can increase the error near $|g|\simeq1$ still holds. Under the old ordering the same
  sweep gave $+3.1$ nats at order 5 and then triggered the guard
  57 times at order 9 rising to 146 at order 21; the new ordering triggers it
  zero times at every order tested.

### The ceiling on what this ordering can do

Worth recording next to the gains, because it bounds them. $\delta$ is
stationary in $\hat g=\min(g,1/g)$ at $\hat g=1$, so the inverse
$\hat g(\delta)=(1-\sqrt{1-\delta^2})/\delta$ has a square-root branch
point at $\delta=1$; numerically, $\hat g \simeq 1-\sqrt2\sqrt{1-\delta}$
there. $\lambda$ is analytic in $\hat g$ and therefore *not* analytic in
$\delta$, so its $\delta$-coefficients decay only algebraically near the
critical curve no matter how many are kept.

The endpoint correction fixes the *value* at $\delta=1$, which is what
restores admissibility, but it does not change the approach to it. That is the
structural reason the gains above concentrate at the endpoint itself while
moderate-shear accuracy slightly regresses, and the reason raising
`trunc-order` changes little near $|g|\simeq1$. Removing it needs an exact,
non-perturbative solve interpolated in $\hat g$: a different construction,
not a deeper truncation of this one.

### The one regression

With `TRACE_DET`, a narrow population ($\sigma_e=0.3$), the **default**
trunc-order 5, and noise comparable to the population width
($\sigma_\nu\gtrsim0.31$), the solve returns $\lambda_2$ above the
natural-domain bound for $|g|\gtrsim0.8$, and the guard fires. The old
ordering never reached that region, because $s_K$ caps its argument near
$0.69$ and the series is never evaluated close to $\delta=1$.

This is a limitation of the perturbative solve, not of the correction or of
the implementation: the endpoint correction fixes the *target* value at $\delta=1$, and
when the retained partial sum is still far from the endpoint the single
correction coefficient is large, which distorts the target just below
$\delta=1$. The truncation error was checked to fall like $g^{N+1}$ for both
conventions and all orders tested, so the retained $\delta$-coefficients are
exact as claimed and the change of basis is not the cause. Raising
trunc-order to 9 removes the region entirely. `TRACE` is unaffected across
the same box.

## `NcGalaxyShapeFactorMomentsTilt` and `NcGalaxyShapeFactorMomentsGauss` replace the series classes (2026)

The truncated-series classes `NcGalaxyShapeFactorMomentSeries` and
`NcGalaxyShapeFactorTiltedSeries` were removed. Both approximated the same
exact moments of the lensed, noisy marginal by a series in the shear; the
replacements compute those moments in closed form and use them directly:
`MomentsGauss` for a matched Gaussian, `MomentsTilt` for the exponential
tilt, now solved exactly rather than order by order. Before the removal, the
old classes' values at $g\le0.2$ were frozen in
`data/truth_tables/moments/golden.json`
(`tests/tools/make_moments_compat_fixtures.py`, written once and not meant
to be re-run), and the new classes' tests assert against them with a
tolerance of ten times the gap measured when they were written.

### The exact tilt, solved and interpolated on a dyadic mesh

The order-by-order recursion is a Taylor section of the inverse map with
radius $\hat g\simeq0.62$. The exact solve is a damped Newton iteration at
Chebyshev–Lobatto nodes in $\hat g=\min(|g|,1/|g|)$, interpolated on panels
$p_j=1-2^{-j}$ whose count $K=\max(2,\mathrm{round}(\log_2 1/\sigma_\nu))$
follows the boundary layer of $\lambda_1$ at $\hat g=1$. Worst model mass
$|\ln Z|$ over two population widths and both conventions stays below
$4.6\times10^{-4}$ for $\sigma_\nu$ from 0.008 to 0.31, with zero Newton
failures, and the interpolation error against a fully refined table stays
below $8\times10^{-5}$ in $\ln P$.

Several departures from the design notes followed from measurement:

- **The degree criterion.** The notes' signed tail, weighted by the target
  moments at the panel midpoint, measures the mass error. It cannot determine
  the resolution on its own: the exact solve satisfies
  $\mathrm dW/\mathrm d\hat g=t\cdot\mathrm d\lambda/\mathrm d\hat g$, so
  where $t$ barely varies across a panel the coefficients of $W$ cancel those
  of $t\cdot\lambda$ term by term. It stopped one panel at degree 7 whose
  worst $|\ln Z|$ was 9.3 nats. Resolution is now determined per component,
  comparing successive refinement levels, and the signed tail (taken over
  four representative statistic vectors, not one) only truncates what is
  already resolved, with the truncation confirmed at the panel's own nodes.
- **The Newton acceptance** was at the attainable residual floor (1.3 to
  $2.4\times10^{-9}$, flat in $|\lambda|$ from 284 to 7900), so converged
  solves were reported as failures; it is $10^{-8}$. Stopping once the
  residual is both acceptable and no longer improving cut builds 10 to 15
  times at the small-noise end.
- **Warm starts** are clamped to the natural domain, and a failed solve is
  retried from the nearest solved node before it is counted.

The panels are built by `NcmSpectral`, whose Lobatto nodes, nested doubling
and DCT match the construction above to roundoff. It visits nodes in
descending order within a panel while the continuation needs to run from
$\hat g=0$ upward, so a memo of solved nodes is filled first with each panel's first
level in ascending order; this also shares each panel's first node with the
previous panel's last. At steady state the build is as fast as the
hand-written one or faster.

### The TRACE_DET moments

The first version computed the TRACE moments under both conventions: the
target used $\delta=2\hat g/(1+\hat g^2)$, which is the $\chi$ map. The
normalization check could not detect it. For $\epsilon$ the map is the disc
automorphism $w=(z+\hat g)/(1+\hat g z)$, so by the mean-value property
$\langle w\rangle=\hat g$ and $\langle w^2\rangle=\hat g^2$ over every
source circle, and the automorphism identity with the Poisson integral gives
$\langle|w|^2\rangle=1-(1-\hat g^2)(1-r^2)/(1-\hat g^2r^2)$:
$$
\mathrm E[x]=\hat g,\qquad
\mathrm E[x^2]=\tfrac12(\hat g^2+\langle A\rangle)+\sigma_\nu^2,\qquad
\mathrm E[y^2]=\tfrac12(\langle A\rangle-\hat g^2)+\sigma_\nu^2 .
$$
Checked three ways: against a two-dimensional quadrature through the
engine's own shear map (agreement to $10^{-15}$); against the removed
`TiltedSeries` and `MomentSeries`, whose gap to the new classes falls with
both $g$ and truncation order, while a deliberate convention mismatch leaves
an $O(g)$ gap that no order removes; and by $P(g)=P(1/g)$ at observed
ellipticities with a cross component, the fold conjugating the observed
ellipticity for $|g|>1$. Under TRACE_DET the matched Gaussian is centered on
$\hat g$ with an isotropic covariance.

### Preparing a dataset once

`nc_data_cluster_wl_factor_data_prepare()` runs every per-galaxy
precomputation and leaves it in serializable properties
(`NcDataClusterWLFactor:node-config`, `NcGalaxyShapeFactorMomentsTilt:tables`),
so it can be saved and reused. On HWL16a-002 (15011 galaxies, TRACE,
auto-nodes) it takes 83 s on one thread and 12 s on sixteen, bitwise
identical at every thread count; a dataset reloaded from it evaluates with
no calibration and no table build. Two findings determined its design: the per-galaxy
range step has to run before the auto-node calibration, which probes the
shape integrand and would otherwise build full-mesh tables nothing reads
(that halved the time), and the parallel loop runs serially until one
galaxy has exercised every step, because several models update shared state
lazily on the first call after a parameter change.

Parallel preparation was first limited to shape factors that declared
themselves safe for it (only the two moments classes did). An audit of every
position, redshift and shape factor, and of the models they reach, found all
of them safe per galaxy: the only shared writes are the models' lazy
first-call updates (halo-position rotation, LSST-SRD constants, the
numerically integrated profiles' splines, Cuba's settings), which the serial
warm-up triggers before the parallel loop. The declaration was removed; thread safety is now part of each
factor base class's contract, and every factor is prepared in parallel. On
HWL16a-002, `FixedQuad`'s preparation went from 98 s on one thread to 15 s on
sixteen, bitwise identical to serial, and
a test prepares every shape factor on one and four threads from cold models and
requires identical results.

## `Quad`, `FixedQuad`, `SeriesLensed` and `Laplace`: removed (2026)

`NcGalaxyShapeFactorSpectral` (adaptive Chebyshev panels in polar coordinates, see
`wl_shape_marginalization_spectral.qmd`) replaced the four classes. Kept: `VarAdd`,
`MomentsGauss`, `MomentsTilt`, `Spectral`.

- `Quad` and `FixedQuad`: Spectral agrees with the Arb reference within 6.9e-9 (TRACE)
  and 3.9e-9 (TRACE_DET) in $\ln P$ on the 20,062 certified points within eight noise
  standard deviations of the disk. On HWL16a-094 (2,200 galaxies, MCMC of 150,000
  points) the posterior of Spectral with its interpolant in $g$ agreed with the one of
  `FixedQuad` within 0.002 posterior standard deviations in mass, in 943 s against
  15,409 s on 12 threads.
- `SeriesLensed`: its $g$-Taylor composition needs $\sqrt{x(g)}$ and diverges for a Beta
  population with $\alpha < 2$; on HWL16a-094 with the Beta population fitted to the
  catalog its MCMC ran to the upper bound of the mass.
- `Laplace`: it requires `nc_galaxy_shape_pop_get_sigma` and refuses the Beta population.
- The theory pages `wl_shape_marginalization_fixed_quad.qmd` and
  `wl_shape_marginalization_series.qmd` were removed with the classes.
- Removed with them, having no other user: the $g$-series of the populations
  (`nc_galaxy_shape_pop_eval_p_rho2_g_series` and its Gauss and Beta implementations),
  `NcWLEllipticitySeriesTrace` and `NcWLEllipticitySeriesTraceDet`, `NcmLaurentSeries`
  and `NcmLaurentSeriesTPS`, the fused kernels of `nc_wl_ellipticity`
  (`nc_wl_ellipticity_trace_kernel`, `_trace_kernel_prepare`, `_trace_kernel_apply`,
  `_trace_det_kernel`, `NcWLEllipticityTraceKernelPrep`), the linear Jacobians
  `nc_wl_ellipticity_det_jac_trace` and `_trace_det`, `nc_wl_ellipticity_shear_at_origin_*`,
  and `NcGalaxyShapeIntrinsicMode`.

## The $p(z)$ of a galaxy becomes `NcGalaxyPz` (2026)

Until 2026-11 the `pz` column of `NcGalaxyWLObs` held one `NcmSplineCubicNotaknot` per
galaxy, the table $(z_j, p_j)$ of its photometric redshift density. The likelihood had
stopped evaluating that spline when `NcGalaxyRedshiftFactorSpline` changed to the
density $s^2$, with $s$ the order-6 B-spline through $(z_j, \sqrt{p_j})$: from then on it
read the knots and values only, and the catalog kept, for every galaxy, the coefficients
of a cubic spline that nothing evaluated. The redshift factor fitted $s$ for each table
when it read the rows, and shared the fit between the copies of a dataset through data
attached to the spline, a hash of the table and a lock.

The column now holds a `NcGalaxyPz`, the density itself. `NcGalaxyPzBSplineSqrt` is the
density $s^2$: it holds $s$ as a `NcmBSpline` (order, knots and control points) and
computes the normalization and the integrals used for sampling when it is built. A
`NcGalaxyPz` does not change after construction, so the copies of a dataset reference
the same objects, and `NcGalaxyRedshiftFactorSpline` only reads the object of each row.

- The density of a catalog is unchanged: the spline cases of
  `tests/python/nc/data/test_data_cluster_wl_factor_parity_combinations.py` keep their
  values.
- A catalog written before the change holds `NcmSpline` objects and aborts on load.
  `tools/nc_galaxy_pz_update_catalog.py` rewrites its `pz` property. The five catalogs of
  the data file release were replaced by updated files.
- A catalog no longer holds the tables. `tests/tools/make_hsc_pz_test_data.py` rebuilds
  them from the densities.

## `NcGalaxyShapeFactorMomentsTilt`: removed (2026)

`NcGalaxyShapeFactorMomentsTilt` was removed. `NcGalaxyShapeFactorSpectral` evaluates the
exact marginal and takes its place. Kept: `VarAdd`, `MomentsGauss`, `Spectral`, `WtG`.

- The class was the only shape factor whose `data_prepare` read the bound of the reduced
  shear (the `bound_*` fields of `NcGalaxyShapeFactorData`) during a fit: it cut each table
  at the folded shear the bound allows. `NcGalaxyShapeFactorSpectral` reads the bound only
  in `nc_galaxy_shape_factor_spectral_build_interp()`.
- Removed with it, having no other user: the argument `z_max` of
  `nc_galaxy_shape_factor_data_prepare()` and of the `data_prepare` virtual method; in
  `nc_galaxy_shape_factor_moments_private.c`, the serialized form of a table
  (`_table_to_vector`, `_table_from_vector`), `_clenshaw`, and the accessors of the memo of
  solved nodes (`_memo_len`, `_memo_x`, `_memo_vals`); the choice `moments_tilt` of
  `--shape-factor`; and the MomentsTilt section of the benchmark page
  `wl_shape_marginal.qmd`.
- A serialized object that names the class no longer loads.
- The values `tilted_series` of `data/truth_tables/moments/golden.json` have no reader
  left; `moment_series` is read by the tests of `MomentsGauss`.

## The range of an interpolant becomes `NcGalaxyShapeInterpRange` (2026)

The range of the interpolant of a galaxy is an argument of its build, given by a
`NcGalaxyShapeInterpRange`; `NcGalaxyShapeInterp` is the interpolant of one galaxy and
`NcGalaxyWLObsShapeInterp` holds one per row of a catalog.

- Removed: the property `NcGalaxyShapeFactorSpectral:restrict-range`, the `bound_*` fields
  of `NcGalaxyShapeFactorData`, the bound functions of `NcGalaxyHaloWL`
  (`nc_galaxy_halo_wl_prepare_bound()`, `nc_galaxy_halo_wl_set_shape_bound()` and four
  others) and `_range_holds`, `_centre_delta` and `_set_box_corner` of
  `nc_galaxy_shape_factor_moments_private.c`. No shape factor reads a bound in a fit.
- `NcGalaxyShapeInterpRangeHalo` computes the bound of the halo at the build. It supports
  a free concentration, by the largest value over a grid, which the removed code did not.
  It takes the smallest radius over the limits of the halo center from the angular
  distance to the box of the limits, in place of the radius minus the largest displacement
  of the center.
- `nc_data_cluster_wl_factor_build_shape_interp()` replaces
  `nc_data_cluster_wl_factor_write_shape_interp()` and
  `nc_data_cluster_wl_factor_write_shape_interp_file()`. It builds every row of the catalog
  into an object the caller creates, and a galaxy holds an interpolant only when its row
  of the catalog has one.
- `numcosmo wl-catalog tables` builds the tables of an experiment, in place of those of a
  catalog, and `numcosmo generate cluster-wl-load` no longer reads the shape factor and the
  population from the record of the interpolants.
- A catalog or an interpolants file written with interpolants before this change does not
  load.
