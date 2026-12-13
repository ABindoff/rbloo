# What should a smoothed hierarchical change-point model be scored on?

Working notes, 2026-08-06. Prompted by the observation that PSIS-LFO, as
implemented in `bjlm/R/lfo.R`, is not obviously the right quantity when the
inference rests on a model's ability to predict growth curves: it is very
conservative, and it leaves real choices to the analyst.

Nothing here is implemented. This is a document to argue with.

---

## 0. Where things actually stand in the code

Worth stating precisely, because it bears on the diagnosis.

| package | what is shipped | estimand it targets |
|---|---|---|
| `smoothbp` | `loo.smoothbp_fit()` -> `loo::loo(log_lik(x))`, and `log_lik.smoothbp_fit()` evaluates `dnorm(y, fitted(includes u_j), sigma)` | **conditional** predictive: a new observation from an *already observed* subject |
| `bjlm` | `lfo_cv(object, t_var, t_grid, min_tau, k_threshold, ...)`, expanding-window with PSIS and exact refit above `k_threshold` | **forecast** predictive: the next block of one subject's series |
| `rbloo` | `rb_loo()` marginalises `u_j` analytically | **marginal** (integrated-over-RE) predictive |

The three target three different things. That is the whole subject of this
document. Note that no LFO exists in `smoothbp/R/` — the implementation is
`bjlm`'s.

The arbitrary decisions are not vague: they are the arguments `t_grid` (where
to split), `min_tau` (how much history before scoring starts — Bürkner et al.'s
`L`), and `k_threshold` (when to stop trusting the importance sampling).

---

## 1. Diagnosis: why LFO feels wrong here

LFO was designed for a single long series where forecasting forward is the
entire point and the only structure is temporal (Bürkner, Gabry & Vehtari
2020). A hierarchical random change-point model violates every part of that
description: the data are *J* short series, the structure is as much
between-subject as within, and the quantity carrying the inference (ω, and the
slope change δ) is a latent feature of a curve rather than an observable.

Three specific mismatches:

**1.1 The early folds are impossible, not hard.** Rolling forward inside a
subject, the model is asked to forecast across a break it has not yet observed.
It is *correctly* uncertain, and gets charged for it. Summing those folds into
a scalar elpd mixes "the model is wrong" with "the break was not yet
identifiable". This is the conservatism, and it is structural, not a tuning
failure. Raising `min_tau` reduces it only by discarding folds, which is a
different arbitrary choice, not a solution.

**1.2 The knobs are the estimand, not tuning parameters.** Vehtari & Ojanen
(2012) is the reference that reframes this: there is no answer to "which CV is
right" until the prediction task is fixed. `t_grid` and `min_tau` are not
nuisances to be defaulted away — they *are* the specification of the question.
This converts the complaint from "annoyingly arbitrary" into "the question is
under-specified", which is at least tractable, because the application usually
determines the task.

**1.3 Neither task LFO offers is the one growth-curve inference rests on.**
The two that usually matter are: does the population curve structure generalise
to a *new subject*; and can we predict *this subject's* future from their
history plus the population. LFO within a subject answers neither cleanly.

---

## 2. The estimand ladder

Naming the options makes the choice a scientific one rather than a default.

| # | Prediction task | Predictive quantity | Notes |
|---|---|---|---|
| A | New obs, observed subject | p(ỹ \| y, u_j) | what `smoothbp::loo()` gives; `u_j` swamps it; nearly powerless for change-point structure |
| B | New obs, marginalising the RE | ∫ p(ỹ \| u) p(u \| y_j) du | what `rb_loo()` gives; still conditions on subject j's other points |
| C | **New subject** | p(y_j \| y_₋ⱼ) | "does the population growth curve generalise" |
| D | **This subject's future, given history + population** | p(y_j,fut \| y_j,past, y_₋ⱼ) | prognosis; the landmark/dynamic-prediction target |
| E | Next block of this subject only | LFO as implemented | what we have |

For a paper whose claim is "this population's trajectory breaks at ω", **C** is
the honest target. For a paper whose claim is "we can prognose an individual",
it is **D**. E is a proxy for D that throws away the population information a
real prognosis would use.

---

## 3. Candidate improvements

### 3.1 Leave-one-subject-out via the closed-form group marginal (target C)

**Idea.** The leave-one-group-out predictive is

&nbsp;&nbsp;&nbsp;&nbsp;p(y_j | y_₋ⱼ) = ∫ p(y_j | φ) p(φ | y_₋ⱼ) dφ

and the importance weight for dropping subject *j* wholesale from a fit to all
the data is w_j⁽ˢ⁾ ∝ 1 / p(y_j | φ⁽ˢ⁾), where the group marginal likelihood

&nbsp;&nbsp;&nbsp;&nbsp;p(y_j | φ) = ∫ ∏_{i∈j} N(y_i | f(t_i; θ) + u_j, σ²) · N(u_j | 0, σ_u²) du_j

is, for the Gaussian random-intercept case, **available in closed form**: y_j |
φ ~ N(f_j(θ), σ²I + σ_u²11ᵀ). Compound symmetry, so Sherman–Morrison and the
matrix determinant lemma give both the quadratic form and |Σ_j| in O(n_j) per
draw:

&nbsp;&nbsp;&nbsp;&nbsp;Σ_j⁻¹ = σ⁻²[I − (σ_u²/(σ² + n_j σ_u²))·11ᵀ],&nbsp;&nbsp;
|Σ_j| = σ^{2n_j}(1 + n_j σ_u²/σ²)

The non-linearity of the change-point mean is irrelevant, for exactly the
reason recorded in `rbloo/R/extract_smoothbp.R`: conditional on a draw of θ,
f(t_i; θ) is just a number. So LOSO is: compute the group marginal per draw,
then run PSIS on group-level weights. Same scope boundary as `rb_loo` — a
random intercept on b0 only; random ω breaks it.

**Why this is the interesting one.** Leave-one-cluster-out is not new (Vehtari's
hierarchical CV notes; Merkle, Furr & Rabe-Hesketh 2019; Liu & Rue 2023). What
is specific here is that (a) the group marginal is *exact and cheap* for this
model class, and (b) **the triage transfers**. Dropping a whole subject is a
much larger perturbation than dropping one point, so group-level k̂ will fail far
more often — and the pooling factor π_j already predicts precisely which
subjects dominate their own estimates and will therefore blow up the weights.
The subjects it flags can be refit exactly with the `update()` path added in
August 2026. The whole triage-and-cure story moves from LOO to LOSO with the
machinery already written.

**Cost.** Small. The group marginal is ~20 lines; the PSIS call is `loo::psis`
on a J-column weight matrix; the refit loop already exists.

**Open question.** With J ≈ 30 and n_j ≈ 4, is *any* importance sampling
viable for LOSO, or does this collapse into honest K-fold with J refits? If the
latter: J refits of a Rust sampler is minutes, not hours. Maybe the right answer
is to skip the importance sampling entirely and just do exact LOSO, using the
pooling factor only to *order* the refits so the analyst can stop early.

### 3.2 Stop summing; profile (target: interpretability of E)

The conservatism is informative if you do not collapse it.

- Report elpd as a function of horizon *h* and of `min_tau`, as a curve rather
  than a scalar. Model differences in change-point models concentrate at
  specific horizons and vanish elsewhere.
- Better: align folds to the *estimated* break and plot pointwise elpd
  difference against (t − ω̂). A model that gets the break right should gain
  sharply in a window around ω and be indistinguishable elsewhere.

With 3–5 observations per subject and one break, most points carry no
information about the break at all, so an unweighted sum is dominated by
nuisance and dilutes exactly the signal the inference rests on.

**Open question / hazard.** Aligning to ω̂ estimated from the same data is
post-selection: the alignment is chosen using the thing being tested. Aligning
to a prespecified clinical landmark, or to the prior mean of ω, is defensible;
aligning to the posterior is a diagnostic plot, not evidence.

### 3.3 Automatic group construction (Liu & Rue) — the direct answer to "arbitrary"

Liu & Rue's leave-group-out CV constructs the left-out group for each
observation *automatically* from the correlation structure of the linear
predictor η, replacing the analyst's choice of fold with one interpretable knob
(m, the number of correlation level sets; default 3). For a hierarchical model,
m = 1 with the posterior correlation matrix automatically recovers "leave out
this subject": the method *derives* the fold rather than making you pick it.

Why it is interesting for *this* model specifically: correlation of η is high
among observations on the same side of the same subject's break, so automatic
grouping would naturally leave out "this subject's post-break segment" — which
is arguably the ideal fold for a change-point model, and is not a fold anyone
would have thought to specify by hand.

**Caveats, stated plainly.** It is built on INLA-specific approximations (a
Gaussian latent field and a low-rank correction to the posterior precision), so
it will not drop into a Rust/HMC sampler unchanged. The authors themselves note
that the automatic construction sacrifices interpretability and that manual
groups are preferable when the prediction task *is* known. So the transferable
part is the **principle** — define the fold from the model's own correlation
structure — not the implementation.

### 3.4 Weighted proper scoring rules (a single number that is not diluted)

If the inference is about the break, score the region that carries it — while
staying *proper*. **The axis the weight lives on decides whether this is hard.**
Weighting on the **outcome** axis (score only when y lands in some region of the
response space, using the unnormalised density) is improper: a forecaster
improves the score by shifting mass into the region without paying for what was
taken from outside. That is the case the machinery below exists to fix.
Weighting on the **design** axis (score the full predictive density of every
observation whose *time* falls in a window) is proper without any correction —
see §3.5, which is the cheaper and more directly applicable idea.

For outcome-axis weighting, the literature that does it correctly:

- threshold- and quantile-weighted CRPS (Gneiting & Ranjan 2011)
- censored likelihood score (Diks, Panchenko & van Dijk 2011)
- regions-of-interest framing (Holzmann & Klar 2017)
- a recent generalisation, localizing strictly proper scoring rules (de Punder,
  Diks et al., JASA 2025)
- `scoringRules` implements the weighted scores; see its weighted-scores vignette

The weight can live on the **time axis** (a kernel around the break) or the
**outcome axis** (a threshold on y). Same double-dipping hazard as 3.2: define
the weight from the prior or a prespecified window, not from ω̂.

### 3.5 Regional elpd: score only where it matters, and where it is hard

**Provenance.** This is not a suggestion from the literature; it predates
Bürkner et al. in this project's history. It came out of a non-linear model of
cognitive reserve, where the practical failure was a GAMM going almost uselessly
wiggly once it left the range of the observed data, and where *leave last
observation out* (LLOO) was what exposed it. The generalisation: define the
region you actually care about, score elpd only there, and pick the model that
does best on that region — the part of the curve that is neither trivial to fit
nor irrelevant to the claim.

**It is proper, and this is not a close call.** Per §3.4, restricting on the
design axis is not the improper construction. For each observation in the region
R you evaluate the *entire* predictive density of y_i with a strictly proper
rule; summing strictly proper scores over a subset of prediction tasks is still
strictly proper. What changes is the estimand — expected log predictive density
over the sub-population of tasks in R rather than over all of them — and that is
a feature, since §1.2 says the estimand is what we were supposed to be choosing
anyway. No twCRPS, no censored likelihood, no correction machinery.

**LLOO is exactly the terminal fold of the LFO sequence.** Expanding-window LFO
with horizon 1 scores p(y_{t+1} | y_{1:t}) for t = `min_tau` … n−1. The last
element of that sequence is p(y_n | y_{1:n−1}) — leave-last-observation-out,
conditioned on everything prior. So the conservatism complaint (§1.1) and this
idea are the same observation from opposite ends: LFO averages its
best-identified fold together with all the early folds where the break has not
yet been seen. **LLOO is what you get by keeping the one fold where the model has
enough information to be judged fairly.** That also sharpens §3.2 from "report a
profile" to "the tail of the profile is the quantity; the mean of it is not".

**The power argument, which is stronger than "it is more relevant".**
`loo_compare` reports Δ = Σᵢ dᵢ with SE = √n · sd(d) over the pointwise elpd
differences dᵢ, so the z-statistic is √n · mean(d) / sd(d). Suppose m of the n
observations carry a systematic difference δ (within-region sd s) and the other
n−m differ only by noise (mean 0, sd s₀ — two models that both fit the flat
parts still differ *randomly* there). Then

&nbsp;&nbsp;&nbsp;&nbsp;mean(d) ≈ mδ/n,&nbsp;&nbsp; sd(d) → s₀,&nbsp;&nbsp;
**z_full ≈ mδ / (√n · s₀) → 0** as n grows with m fixed

whereas restricting to R gives

&nbsp;&nbsp;&nbsp;&nbsp;**z_R = √m · δ / s**, independent of n.

So the trivially-easy observations do not merely fail to help: they *actively
destroy* the comparison, accumulating variance without accumulating signal, and
the damage grows as 1/√n. For a change-point model with 3–5 points per subject
and one break, m/n is small and this is most of the data. This is the formal
content of "most of my elpd is dominated by points that were never in question".

(Caveat: that SE is itself the normal approximation whose calibration Sivula
et al. (2025) study, and it is known to be unreliable for small differences and
small n. The argument above is about how the approximation *degrades* with
null-but-noisy observations, which is a separate matter from whether it is
trustworthy at any given n, but both point the same way — do not dilute.)

**It is cheaper than anything else here, and it deletes a knob.** If R is small,
you refit exactly — no importance sampling, no Pareto k̂, no `k_threshold` to
choose. For LLOO on this data it is one refit per subject. Note what happens to
the complaint that started this document: an arbitrary tuning parameter is
*removed*, not replaced by a different one.

**Not a new rung on the ladder — a modifier on any of them.** Regional
restriction composes with §2: leave-one-subject-out restricted to each subject's
final segment, or LFO restricted to the post-break window, are both coherent.
The choice of row (whose future, which conditioning set) and the choice of
region (which part of the curve) are orthogonal.

**Convergent evidence that this is the right instinct.** Liu & Rue's stated
motivation for leave-group-out is verbatim the GAMM observation: LOO "mimics
interpolation rather than prediction" for dependent data, because the neighbours
on both sides pin down the smooth. Ecology arrived at it independently — Roberts
et al. (2017) on blocked CV, and *buffered LOO* as implemented in `blockCV`,
which excludes a buffer around each held-out point precisely to stop the model
interpolating its way to a good score. LLOO is the temporal, boundary-located
special case, and arguably the sharpest, because the boundary is where
extrapolation behaviour is both worst and most clinically interesting.

**The one real hazard: choosing R using the data.** "The last observation" is
design-based and safe. "The small region following a bend" is *not*, if the bend
is ω̂ from the fit being scored — you would be choosing where to look using the
thing under test, and a model whose break happens to land where it fits well is
flattered. Defensible versions: a prespecified clinical landmark; a window
derived from the *prior* for ω; cross-fitting (locate the bend on one fold,
score on another); or reporting the score as a function of the window, which is
honest and also more informative than a point.

**Alternative that avoids choosing R at all: a skill score.** Instead of drawing
a boundary around the interesting region, score everywhere *relative to a
trivial baseline* — a flat line, the subject mean, a linear trend. Easy
observations contribute near-zero skill automatically, so the dilution problem
solves itself without anyone specifying where the interesting part is. This is
the standard fix in forecast verification for exactly this complaint (Murphy
1988). One caution: ratios of proper scores are not automatically proper
(Gneiting & Raftery 2007 §2.4 discuss this), so a difference-based skill measure
is safer than a ratio-based one. The two compose — a skill score computed on R
is perfectly sensible, and is probably the sharpest single number available
here.

**Open questions.** (i) Is the m in the power argument big enough? With J ≈ 30
subjects and LLOO, m = J = 30 and z_R = √30·δ/s ≈ 5.5·δ/s — fine if δ ≈ s,
useless if δ ≪ s. Worth simulating before believing. (ii) Does a regional elpd
have a defensible *interpretation* as an expected utility, or only as a
comparison statistic? (iii) If reporting the score as a function of window
width, what is the multiple-comparisons story?

### 3.6 Question whether CV is the right instrument at all

If the claim is "the break is real, and sits at ω with this much uncertainty",
that is a **calibration** claim, not a predictive-accuracy claim. Two
complements that answer it more directly than any CV variant:

- **SBC on the functionals that carry the claim** — see §4, since this is
  already built.
- **Posterior predictive checks on trajectory functionals** rather than
  pointwise density: per-subject peak velocity, break-location dispersion,
  plateau level, time-to-plateau. A model can have unremarkable elpd and still
  get the distribution of *curve shapes* badly wrong, because elpd is a weak
  detector of shape misfit when σ is large relative to δ.

There is also a decision-theoretic route: if the downstream decision is "does
this subject break", elpd is a poor proxy for the utility of that decision, and
the projection-predictive literature (Piironen & Vehtari 2017) is the place to
look for doing selection against the actual decision rather than against elpd.

---

## 4. The precedent: `bjlm`'s SBC-on-functionals harness

This is not a new idea to be argued for — it is already built, in
`bjlm/R/sbc.R`, and it is the strongest reason to think §3.6 is the right
instinct.

What is there: `sbc()` runs Talts et al. (2018) simulation-based calibration and
scores **rank uniformity per functional**, with simultaneous ECDF bands
(Säilynoja, Bürkner & Vehtari 2022) rather than an eyeballed histogram —
`sbc-explained.md` documents the ∩ / ∪ / slope vocabulary. The default
functionals (`.sbc_default_functionals`) deliberately span both halves of the
model in one namespace: the piecewise structure (b1, δ_k, ω_k, ρ_k,
σ_re_om_k) *and* the GP block (α, lengthscale ρ, σ_x, and the **loading**
coefficient). Spike-eligible coefficients are excluded, because their marginal
has an atom at zero and belongs to `pip()` instead.

That design is exactly what makes it a variance-absorption detector: if the
latent GP is soaking up variance that belongs to the piecewise outcome model,
the ranks for the piecewise functionals (and/or the loading) go non-uniform in a
readable direction, while nothing about any individual fit looks wrong.
`.sbc_identifiability_note()` is the same instinct applied to the prior — it
warns when the ω prior puts >25% of its mass outside the observed time range, so
that a calibration verdict there is not mistaken for a sampler verdict.

Two consequences for this document:

1. **The infrastructure for §3.6 exists.** `sbc()` already accepts user-supplied
   functionals as closures over a named parameter vector
   (`.sbc_wrap_user_functionals`), so scoring calibration of *derived trajectory
   features* — time-to-plateau, peak velocity, the break's location relative to
   a landmark — requires writing closures, not machinery.
2. **The failure mode SBC catches is one CV structurally cannot.** Variance
   absorption between two flexible components (GP vs piecewise) leaves elpd
   almost unchanged: the fit is equally good either way. It is a *decomposition*
   failure, not a prediction failure. No amount of LFO tuning will surface it,
   and SBC surfaces it immediately. This is worth being explicit about, because
   it means the two tools are answering genuinely non-overlapping questions and
   the choice between them is not a matter of taste.

---

## 5. Ranking, if forced to choose

1. **LOSO via the closed-form group marginal** (§3.1) — the estimand the science
   needs, and ~90% of the code already exists in `rbloo`.
2. **Regional elpd / LLOO** (§3.5) — proper, needs no new theory, *removes* a
   tuning knob instead of adding one, exact by refit because R is small, and it
   attacks the conservatism directly. Cheapest real win here.
3. **Profile instead of summing** (§3.2) — free, and now sharper: §3.5 says the
   tail of the LFO profile is the quantity and its mean is not.
4. **SBC on trajectory functionals** (§3.6 / §4) — extends a harness already
   validated, and catches what CV structurally cannot.
5. **Automatic group construction** (§3.3) — the principled answer to
   arbitrariness, but needs transplanting out of INLA.
6. **Weighted (outcome-axis) proper scoring rule** (§3.4) — worth it only if the
   region of interest is genuinely defined on the response scale; otherwise §3.5
   does the job without the machinery.

Note that 1 and 2 compose: leave-one-subject-out scored on each subject's final
segment is a single coherent estimand, and is close to what a growth-curve paper
usually claims.

---

## 6. Deeper questions worth actually pondering

**6.1 Does the pooling factor bound CV's *power*, not just its reliability?**
This may be the most interesting thought here. In `rbloo` and `fibr`, π_j
predicts when PSIS-LOO *fails*. But consider what it means for the information
content of a fold. When π_j → 1 (fully pooled), subject j's own data says almost
nothing about subject j; leaving them out barely perturbs anything, and the fold
carries almost no information about whether the change-point structure is right.
When π_j → 0, the subject is estimated almost entirely from its own data, and
leaving it out is informative but also unstable. If that is right, then π_j
predicts not only the *reliability* of a fold but its *evidential value*, and
the aggregate elpd is a sum over folds of wildly varying and *knowable*
informativeness. That would suggest a precision-weighted elpd (weights a
function of π_j), and it would give a principled answer to "why is my CV so
uninformative" that is computable before any importance weight is formed. It
would also be a genuine extension of the triage story rather than an
application of it. Is this already known? I could not find it, but I would
search Gelman & Pardoe (2006) forward before believing that.

**6.1b And is §3.5's power argument the same phenomenon?** The dilution result
(null-but-noisy observations degrade z as 1/√n) and the π_j conjecture are both
statements that folds carry unequal evidential weight and that the aggregate
elpd sums them as if they did not. One is indexed by *position on the curve*,
the other by *position in the hierarchy*. If they are two faces of one thing,
the right object might be a single evidence-weighted elpd with weights derived
from both. That would be worth more than either separately.

**6.2 Every CV scheme scores observables; the claim is about a latent feature.**
With 3–5 observations per subject, an individual's data barely constrains their
own break — the break is a *population-level* claim learned by pooling. A
per-subject predictive score therefore tests the wrong level of the hierarchy.
Is there a coherent way to cross-validate at the level of the population claim,
short of full SBC? (Leave-one-subject-out is closer to this than LFO, which is
part of why §3.1 ranks first, but it is still an observable-level score.)

**6.3 Is elpd even the right utility for a break?** "Is there a break" is a
model-selection decision, and elpd differences are a famously blunt instrument
for it — especially here, where the break contributes to only a handful of
points per subject. What is the actual decision the growth-curve inference
feeds, and what is its utility function?

**6.4 M-open vs M-closed.** LFO's conservatism is partly the honest price of
M-open evaluation. If the real question is "is the *smoothed* break better than
a linear trend", both models are in the same small family and a
Bayes-factor/marginal-likelihood route (already available via
`bridge_sampling.R` in both packages) answers a well-posed M-closed question
without any fold choices at all. When is that the more honest framing?

---

## References

- Bürkner, P.-C., Gabry, J. & Vehtari, A. (2020). Approximate leave-future-out
  cross-validation for Bayesian time series models. *Journal of Statistical
  Computation and Simulation*. arXiv:1902.06281.
  <https://arxiv.org/abs/1902.06281> — vignette:
  <https://mc-stan.org/loo/articles/loo2-lfo.html>
- de Punder, R., Diks, C., et al. (2025). Localizing strictly proper scoring
  rules. *JASA*. <https://www.tandfonline.com/doi/full/10.1080/01621459.2025.2576189>
- Diks, C., Panchenko, V. & van Dijk, D. (2011). Likelihood-based scoring rules
  for comparing density forecasts in tails. (Censored likelihood score.)
- Gelman, A. & Pardoe, I. (2006). Bayesian measures of explained variance and
  pooling in multilevel models. *Technometrics* 48(2):241–251.
- Gneiting, T. & Ranjan, R. (2011). Comparing density forecasts using threshold-
  and quantile-weighted scoring rules. *JBES*.
- Holzmann, H. & Klar, B. (2017). Focusing on regions of interest in forecast
  evaluation. *Annals of Applied Statistics* 11(4).
  <https://projecteuclid.org/journals/annals-of-applied-statistics/volume-11/issue-4/Focusing-on-regions-of-interest-in-forecast-evaluation/10.1214/17-AOAS1088.pdf>
- Liu, Z. & Rue, H. (2023). Leave-group-out cross-validation for latent Gaussian
  models. *SORT* 49(1). arXiv:2210.04482. <https://arxiv.org/html/2210.04482v5>
- Gneiting, T. & Raftery, A. E. (2007). Strictly proper scoring rules,
  prediction, and estimation. *JASA* 102(477):359–378. (§2.4 on skill scores and
  propriety.)
- Merkle, E. C., Furr, D. & Rabe-Hesketh, S. (2019). Bayesian comparison of
  latent variable models: conditional versus marginal likelihoods.
  *Psychometrika*.
- Murphy, A. H. (1988). Skill scores based on the mean square error and their
  relationships to the correlation coefficient. *Monthly Weather Review*
  116:2417–2424.
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with
  temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40(8).
  <https://nsojournals.onlinelibrary.wiley.com/doi/10.1111/ecog.02881> —
  buffered LOO / spatial blocking implemented in `blockCV`,
  <https://github.com/rvalavi/blockcv>
- Sivula, T., Magnusson, M., Alonzo Matamoros, A. & Vehtari, A. (2025).
  Uncertainty in Bayesian leave-one-out cross-validation based model comparison.
  *Bayesian Analysis*. arXiv:2008.10296.
  <https://projecteuclid.org/journals/bayesian-analysis/volume--1/issue--1/Uncertainty-in-Bayesian-Leave-One-Out-Cross-Validation-Based-Model/10.1214/25-BA1569.full>
- Piironen, J. & Vehtari, A. (2017). Comparison of Bayesian predictive methods
  for model selection. *Statistics and Computing* 27:711–735.
- Säilynoja, T., Bürkner, P.-C. & Vehtari, A. (2022). Graphical test for
  discrete uniformity and its applications in goodness-of-fit evaluation and
  multiple sample comparison. *Statistics and Computing*. (Simultaneous ECDF
  bands.)
- Talts, S., Betancourt, M., Simpson, D., Vehtari, A. & Gelman, A. (2018).
  Validating Bayesian inference algorithms with simulation-based calibration.
  arXiv:1804.06788.
- Vehtari, A. Cross-validation for hierarchical models.
  <https://avehtari.github.io/modelselection/rats_kcv.html>
- Vehtari, A. & Ojanen, J. (2012). A survey of Bayesian predictive methods for
  model assessment, selection and comparison. *Statistics Surveys* 6:142–228.
  <https://projecteuclid.org/journals/statistics-surveys/volume-6/issue-none/A-survey-of-Bayesian-predictive-methods-for-model-assessment-selection/10.1214/12-SS102.full>
- Yates, L. A. et al. (2023). Cross validation for model selection: a review
  with examples from ecology. *Ecological Monographs*.
  <https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecm.1557>
- `scoringRules` weighted-scores vignette.
  <https://cran.r-project.org/web/packages/scoringRules/vignettes/article_weighted_scores.pdf>

## Related notes in this repo

- `analysis/NOTES_bjlm_changepoint.md` — RB-PIT in the bjlm setting; the
  non-linear change-point coordinate.
- `analysis/THEORY_base_leverage.md` — structural leverage and the pooling
  factor.
- `bjlm/sbc-explained.md` — the SBC harness and its ECDF-band reading.
