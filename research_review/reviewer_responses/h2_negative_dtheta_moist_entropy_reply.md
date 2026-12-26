# Reviewer response — negative path-integrated dθ, pre-ridge heating, and the moist-entropy framing

**Date:** 2026-12-18
**Thread:** Hypothesis 2 (March 2026 trough–ridge / deep-tropical inflow)
**Notebooks referenced:**
- `notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb` (§6 dose-response plot, §7 origin latitude)
- `notebooks/CA_ridging_persistence_population_phase_decomposition.ipynb` (§5 validation, §6 phase table, §8–§9 caveats, §10 population kinematic split, §11 conclusion)

**Every number below traces to a cell output or to the cached CSVs**
`population_trajectory_summary_n48.csv` / `population_phase_decomposition_n48.csv`
(and `kinematic_entry_n48_split.csv` / `kinematic_entry_2026_paths.csv`), all under
`DATA_DIR = /glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking/` (not in-repo; the in-repo
derivative is `research_review/kinematic_entry_n48_episode_means.csv`).

---

## Reviewer comment (paraphrased)

Population-scale plot — what went into it? It does not make sense that diabatic heating is
negative in so many ridge events. Negative diabatic heating is expected from radiational cooling,
but primarily *after* parcels reach the ridge and circulate within it. There is likely diabatic
heating *before* parcels enter the ridge, and the trajectory sampling may not be capturing it.
This, combined with the low latitude of origin, is a potentially interesting result. This process
is better viewed in terms of moist entropy / moist static energy — approximately conserved during
moist ascent — the same concept as asking whether vapor loss is balanced by a gain of potential
temperature, but far more elegant.

---

## Response to reviewer

We thank the reviewer — this comment identified the right weakness in the population plot and
pointed to the better diagnostic, and following it changed what we can say. Taking the points in
turn.

**1. What went into the plot, and why so many negative values.** The y-axis
(`CA_ridging_persistence_population_trajectory_ensemble.ipynb` §6) is the **net θ change summed
over each parcel's entire 10-day backward path**, averaged over 25 seeds initialized at 400 hPa
over the ridge at day-5. It is an endpoint-minus-origin quantity, so it collapses the whole
trajectory to one number and shows no phase structure. The reviewer is correct that this is why
**21 of the 48 plotted episodes** come out net-negative: any cooling leg drags the path-integral
down. The negative values are a property of the summary variable, not evidence that diabatic
heating is absent.

**2. The reviewer's hypothesis — pre-ridge heating missed, residence cooling dominating the net —
tested directly.** We added a phase decomposition
(`CA_ridging_persistence_population_phase_decomposition.ipynb`) that retains per-step θ, q, and θ_e
and splits each back-trajectory by the ridge's calendar onset into approach (pre-onset) /
active-residence / post-decay. It passes two validation gates (§5): the telescoping identity
approach+active+post-decay ≡ endpoint-dθ holds for every row, and the endpoint dθ/dq reproduce the
summary used in the plot to 0.000000. For the **31 "clean" episodes** (those whose day-5 seed time
falls on or before the episode's end date, so an active-residence window is actually defined; §6):

| phase | mean dθ | mean dθ_e | mean dq |
|---|---|---|---|
| approach (pre-ridge) | **−0.54 K** (median −0.64; 10/31 +) | +0.46 K (median −0.02; 15/31 +, ≈conserved) | +0.38 g/kg |
| active-residence (in ridge) | **+2.40 K** (19/31 +) | **−2.42 K** (28/31 −) | −1.78 g/kg |

Under this *calendar* split, for the historical population the approach phase — where the missed
heating was expected — shows **no substantial diabatic signal in *either* variable**: θ is slightly
net-cooling (median −0.64 K, ~68% of episodes negative) and θ_e is near-conserved (median −0.02 K,
sign split ~50/50) — both small and near-adiabatic (the means, −0.54 and +0.46 K, are nearly
mirror-image small values, so this is not a θ-vs-θ_e contrast). The θ–θ_e **divergence** that marks
non-moist-conserving warming appears not here but in the **active-residence** window (θ +2.40 vs
θ_e −2.42 K, the latter negative in 28/31 episodes). (This refutes the
*sampling-artifact* reading, but not the reviewer's *before-entry* reading, which is confirmed for
March once a kinematic entry definition replaces the calendar onset — see the Net and §9; the two
are reconciled there.) The back-trajectories do
sample the pre-ridge inflow and ascent, so pre-ridge heating is not clipped out of the sampling (the
domain truncation discussed below shortens the *deep upstream origin*, not this near-ridge segment);
for the typical historical ridge the approach segment simply is not where the heating lives. (Caveat below:
"active-residence" is a calendar label, so a parcel heating while still upstream-but-post-onset
would be re-labeled into this bin rather than excluded — see point 4.)

**3. The moist-entropy / MSE framing — adopted, and it is what makes the result physical.** The
reviewer is right that θ_e / MSE is the more elegant and more revealing variable, and it reframes
point 2 rather than merely confirming it. During active residence θ *rises* (+2.40 K) while θ_e
*falls* (−2.42 K), with dq = −1.78 g/kg. A θ rise with a simultaneous θ_e fall is the signature of
**non-moist-conserving warming** — moist static energy is lost while sensible θ climbs. We
deliberately do **not** attribute the mechanism of that θ gain: it is diabatic by construction
(adiabatic motion, including subsidence, conserves θ), but this analysis does not separate
radiation, turbulent mixing, residual latent heating, and kinematic-trajectory error, so we state
only what the θ_e signature licenses — warming that does not conserve moist entropy, i.e. not
ongoing latent heating. In raw θ this phase reads as "warming"; θ_e correctly diagnoses it as
moist-entropy depletion.

One scope limit on how far θ_e can be leaned on: it is conserved under moist ascent, so it is
robust to the *diabatic-attribution* error (latent vs. radiative) — but it is evaluated at the
*same trajectory positions* as θ and therefore inherits the full *path-position* error of the dry
kinematic integration. θ_e closes "what kind of heating," not "did the parcel actually go there,"
so it is **not independent corroboration** of the Δθ outlier — it rides the identical trajectories
(consistent with the H2 report's Test 7 caveat).

**4. What singles March out — a θ_e-gaining ascent *from a deep, well-sampled origin*, as a
conjunction.** Neither half alone is unique. *Moist-entropy gain* is not: 9 of 48 episodes have
positive net dθ_e, and the sign of the *ascent* gain — March's distinctive feature (+5.0 K, 98th
percentile) against a population that overwhelmingly loses θ_e on ascent (8/48 gain; mean −2.72 K) —
is itself *exceeded* by one episode, **Feb 2015** (ascent +11.3 K, net +11.4 K), so the ascent sign
alone does **not** single March out. *Deep origin* is not unique either: under an in-domain-only
recomputation several episodes reach as deep as March (truncation caveat below). What is distinctive is
the **pairing**, and it survives the truncation correction as a *pairwise* statement even though the
population *ranking* does not:

- The one episode that beats March on ascent θ_e, **Feb 2015**, does so from the **subtropics**: origin
  23.2 °N all-seed / **16.9 °N** in-domain (poorly sampled — only 5/25 seeds complete — but clearly
  subtropical), vs March's **10.3 °N** from 21/25 completing seeds.
- Every episode that reaches March's depth in-domain (7 of 45, deeper than March's 10.3 °N) **loses**
  θ_e on ascent — none gains (the four well-sampled ones: 2002-04-10 −4.9, 2004-03-14 −8.2,
  2012-01-01 −2.2, 2019-01-23 −2.4 K). The nearest-depth *gainers* sit just *shallower* than March and
  gain far less: 2011-01-13 (10.8 °N, +1.0 K) and 2018-01-28 (12.0 °N, +0.4 K) — a fifth or less of
  March's +5.0 K.

So among the 48, March is the only episode pairing a *strong* θ_e-gaining ascent with a *robustly
deep* origin. This is exactly the reviewer's "loss of water vapour balanced by gain of potential
temperature," recast as one conserved variable: March's ascent is *out of balance in the warming
direction* (θ_e rises, so the θ gain exceeds what the lost vapour supplies) and does so while drawing
from the deep tropics — opposite in sign to Late Feb's drying ascent (dθ_e −4.4 K). The population
"deeper than 47/48 / essentially unique" ranking is **not** robust (demoted — see truncation caveat);
the *conjunction*, stated pairwise against the strongest θ_e-gainer and the deepest in-domain episodes,
is.

**5. *Why* so many episodes are net-negative — the feeding pathway (the reviewer's actual question).**
The population statistics give the physical reason directly: the mean ascending fraction of the
sampled path is only **0.30**, and only **~34%** of parcels are WCB-like (`wcb_like`). The typical
late-season CA ridge at 400 hPa is fed mostly (~70%) by quasi-horizontal / gently subsident
upper-tropospheric air, **not** boundary-layer moist (warm-conveyor-belt) ascent. Adiabatic
subsidence conserves θ, so the small net-negative dθ is residual radiative cooling aloft along that
feed. That is *why* 21/48 are net-negative — the reviewer's expected pre-ridge latent heating
requires a WCB feed that most of these ridges simply do not have. March 2026 is the minority case
that *did* draw a moist-entropy-gaining ascent, which is precisely what its θ_e-gain sign registers.
This converts the response from "we observe θ_e-losing ascents" to a mechanism, and it vindicates the
reviewer's intuition rather than merely refuting the sampling-artifact reading.

**Honest caveats, not papered over.**

- **Onset is a calendar cutoff, not each parcel's true ridge-entry time** (§8 caveat 2). A parcel
  doing its diabatic heating while still geographically upstream but after the onset date lands in
  the +2.40 K "active" bin — so the reviewer's "pre-ridge heating" is re-labeled, not cleanly
  excluded. The result refutes the missed-heating conjecture at the calendar-split level; it is now
  also tested under a **kinematic** ridge-entry definition for the two 2026 cases (Update below).
- **March and Late Feb are endpoint-only** under the *calendar* split — neither is in the 1990–2025
  catalog, so neither has an onset. This is now closed for both with a kinematic entry split
  (new §9; see Update below): March's moist-entropy gain is ~98% *before* ridge entry.
- Simplified θ_e (`θ·exp(Lv·q/cp·T)`, no Bolton LCL terms — adequate for the conserved-vs-not
  question, not for absolute MSE budgets); 400 hPa only (500/600 hPa checked separately, null);
  kinematic RK4 with no sub-grid mixing.
- **Domain/time truncation — material for the origin comparison.** Back-trajectories terminate on
  leaving the integration domain, so only **28% of seeds complete the full 10 days** (median ~6.7
  days; **63%, 759/1200, exit the western boundary at 140 °E**). The path-integral y-axis is therefore
  a ~6.7-day-average, domain-truncated window, not a clean 10-day integral. More consequentially,
  "origin latitude = deepest latitude reached" is operationally "deepest reached *before* exiting at
  140 °E," and the shallow/subtropical episodes are precisely the ones that exit west early
  (corr(min_lat, west-exit frac) = +0.57; corr with days-completed = −0.64). Recomputing origin on
  **in-domain (≈10-day-completing) seeds only** flips the ranking — **7 of 45 episodes reach deeper than
  March** (vs 1 of 48 on all-seed means; 4 of those 7 have ≥5 completing seeds, so not noise), and all 7
  *lose* θ_e on ascent. So the deep-origin "essentially unique" *population
  ranking* is **metric-dependent and not robust**; the discriminator we report is the *conjunction* of
  a strong θ_e-gaining ascent with a deep origin (point 4), stated *pairwise* (March vs the strongest
  θ_e-gainer and vs the deepest in-domain episodes) rather than as a 1-of-48 ranking. March's own
  ~11 °N origin is itself solid (21/25 of its seeds complete).
- **The path-error caveat applies symmetrically to θ, not only θ_e.** We call the net dθ "diabatic by
  construction" — true for a *material* trajectory, but for a dry-kinematic one the sampled dθ =
  material heating + cross-isentrope interpolation/path error, the same caveat we state for the
  ascent-θ_e gain. The net-negative dθ is "diabatic *plus* path error," not purely diabatic.
  (Empirically consistent: ascent-θ_e-gain episodes show *more* drying — dq_ascent −1.91 vs −1.71 —
  yet gain θ_e, a cross-gradient/mixing signature.)

**Net.** The reviewer's comment bundles three separable sub-claims, which land differently — stating
them separately avoids an apparent contradiction between point 2 and the Update:

1. *Missed pre-ridge heating is a sampling artifact* — **refuted.** The back-trajectories do sample
   the pre-ridge inflow and ascent — that segment is exactly where ~95% of the θ_e change sits (point 2)
   — so the pre-ridge heating is captured, not clipped out. (Trajectories *do* terminate on leaving the
   domain, median ~6.7 days — see the truncation caveat — but that truncates the *deep upstream origin*,
   not the pre-ridge heating segment, which is sampled regardless.) Under the calendar split the
   pre-onset approach is net-cooling for the historical population, not warming.
2. *Diabatic input occurs before the parcel enters the ridge* — **confirmed, and now at population
   scale.** For March ~98% of its θ_e gain is before kinematic ridge-entry; and the full 48-episode
   kinematic split (Update 2) shows this is **structural for every episode** — the approach
   (inflow+ascent) carries a median ~95% of net θ_e and the post-arrival residence is ≈0 (|dθ_e|<0.5 K
   for 43/48), because ridge-seeded back-trajectories end at arrival. This is *not* in tension with
   (1): the calendar "approach" (pre-*onset*) is not the kinematic "before-entry" (inflow+ascent, which
   can be post-onset). What the population split adds is that *where* the input sits is general, but its
   **sign** is not: the typical episode *loses* θ_e before entry (mean approach −2.68 K), whereas March
   *gains* it.
3. *Radiative cooling occurs after parcels reach the ridge* — **now tested, and CONFIRMED (Update 4).**
   The original back-trajectories end at arrival, so this clause was unsampled here. **Update 4** closes
   it with *forward* trajectories seeded at ridge arrival: in-ridge residence loses θ_e in **48/48**
   historical episodes (median −1.35 K day⁻¹) and in March 2026 (−2.13 K day⁻¹) — the reviewer's
   radiative/subsident cooling-after-arrival is real and **universal**. It does not, however, become a
   *discriminator* (every ridge cools in residence; 0/48 gain), so it complements rather than displaces
   the ascent-leg result.

The moist-entropy framing the reviewer recommended is what makes this legible — historical ridge
residence *loses* moist entropy even while sensible temperature rises (mechanism unattributed), and
**March 2026 is distinctive for a strong θ_e-*gaining* ascent drawn from a robustly deep origin.**
Among the 48 historical episodes (1990–2022) the ascent gains θ_e in only **8**; of those the only one
stronger than March (Feb 2015, +11.3 K) originates in the subtropics (16.9 °N in-domain, 5 seeds),
while the only episodes as deep as March *lose* θ_e on ascent — so it is the **pairing** that is rare,
not either leg. We deliberately *stop short* of the original population-ranking claim ("θ_e-gaining
ascent **deeper than 47 of 48**"): that rested on a 10-day `min_lat` confounded by domain truncation
(63% of seeds exit the 140 °E western boundary early), and an in-domain-only recomputation overturns
the ranking (7 of 45 reach deeper than March, all losing θ_e on ascent). What is robust is the **pairwise** conjunction — March
against the strongest θ_e-gainer and against the deepest in-domain episodes — anchored on March's own
well-sampled ~11 °N origin (21/25 seeds complete). The headline is the conjunction, not either leg
alone.

**The reviewer's two-sided picture is now complete (Update 4).** The reviewer attributed the negative
values to radiative cooling *after* parcels reach the ridge. The *backward* diagnostic could not speak
to that — seeded at the ridge, it ends at arrival, so its net-negative dθ is entirely a *pre-arrival*
(approach-phase) property, and the in-ridge phase was simply not in the sample. We closed that half with
**forward** trajectories seeded at ridge arrival and integrated through the residence window (Update 4):
in-ridge residence does cool in θ_e, universally (48/48 historical, median −1.35 K day⁻¹; March −2.13),
confirming the reviewer's attribution for the *post-arrival* phase. The complete two-sided picture is
therefore: diabatic input (sign-variable, March-distinctive) *before* entry → radiative/subsident
cooling (ubiquitous, non-discriminating) *after* arrival.

---

## Update 1 (2026-12-18): kinematic entry split for the 2026 cases

Added as **§9** of `CA_ridging_persistence_population_phase_decomposition.ipynb`. Instead of the
calendar onset, each 2026 back-trajectory is split by its **own vertical motion** (ascending when
`w_mid < −0.05 Pa/s`, the same convention as `CA_ridging_persistence_400hpa_warming_decomposition.ipynb`
§8) into contiguous **inflow → ascent → residence** segments; "entry to the ridge" = end of ascent.

- **March's +7.8 K θ_e gain is ~98% *before* ridge entry** (approach = inflow+ascent = +7.60 K;
  post-ascent residence +0.17 K), **robust** across w ∈ {−0.03, −0.05, −0.10}. The reviewer's
  "diabatic input before the parcel enters the ridge" is confirmed for March, free of the onset≠entry
  ambiguity.
- **Two diabatic steps:** low-level tropical **moistening** during inflow (dq +1.2 g/kg, θ ~flat →
  θ_e +2.7) then an **ascent that itself gains θ_e** (+5.0 K — not a pure moist-adiabat, which would
  conserve θ_e). The inflow-vs-ascent boundary is threshold-sensitive; the two-step picture is not.
  **Caveat on the +5.0 K:** because the integration is dry-kinematic, this gain is operationally
  "the ascent path crosses from lower- to higher-θ_e air," and this diagnostic **cannot distinguish
  an in-situ diabatic θ_e source from a trajectory cutting across a θ_e gradient** (mixing / path
  error). The two-step picture is robust; the *diabatic* reading of the ascent gain is not.
- **The discriminator vs Late Feb is the ascent, not residence:** Late Feb's ascent *loses* θ_e
  (−4.4 K) — a drying/mixing ascent — the opposite sign to March.
- **Not a θ_e-formula artifact (new §9b).** Recomputing the ascent change with the full **Bolton
  (1980) θ_e** (same T/q/p, different formula, no geopotential) reproduces both sign and near-magnitude
  — March +3.3 K, Late Feb −5.2 K — so the ascent gain is a property of the air mass, not of the
  simplified θ_e form. (§9b also carries a moist-static-energy version, same sign; it inherits the
  dry-kinematic path-error caveat.)
- **Structural caveat (new):** these are back-trajectories seeded *at the ridge at day-5*, so they
  end at arrival — the post-arrival "circulating within the ridge" phase (the radiative cooling the
  reviewer attributes the negative dθ to) is *forward* of the seed time and is essentially **not
  sampled** (residence θ, θ_e ≈ 0 for both). This criterion confirms the *before-entry* clause but
  cannot test the *in-ridge cooling* clause — that needs forward integration past day-5. It also
  shows the earlier calendar "active-residence" cooling (−2.4 K) was largely the *ascent* window, not
  a true post-arrival residence.

Validation: net θ/θ_e reproduce §6 endpoints (March +18.14 / +7.77; Late Feb +1.31 / −5.05) and the
θ ascent/other split reproduces warming-decomposition §8 — same integrator, same seeds.

---

## Update 2 (2026-12-22): the kinematic entry split, now for all 48 historical episodes

Added as **§10** of `CA_ridging_persistence_population_phase_decomposition.ipynb`. The identical
kinematic split (inflow → ascent → residence, `w_mid < −0.05 Pa/s`) was run on all **48 historical
ridge episodes** (400 hPa, 25 seeds each; re-integration cached to `kinematic_entry_n48_split.csv`).
This moves the "before-entry" and "ascent-gains-θ_e" results from n=2 to population scale. Net θ_e per
episode reproduces §6 endpoints to **<10⁻³ K** across all 48.

- **"Diabatic input before ridge entry" is structural for the whole population.** Approach
  (inflow+ascent) carries a **median ~95%** of each episode's net θ_e; the post-arrival **residence is
  ≈0** (|dθ_e| < 0.5 K for **43/48**, mean −0.21 K) — because ridge-seeded back-trajectories end at
  arrival, the in-ridge phase is simply not sampled for *any* episode. (So the reviewer's in-ridge
  radiative-cooling clause stays structurally untestable here at n=48, and the 21/48 net-negative dθ is
  a pre-arrival property across the board.)
- **The sign is what distinguishes March, not the location.** For the *typical* historical episode the
  approach **loses** moist entropy (mean −2.68 K) and the ascent itself is a drying/mixing ascent that
  **loses** θ_e (ascent dθ_e > 0 in only **8/48**; mean −2.72 K) — the Late Feb pattern. March's ascent
  **gains** +5.0 K θ_e, the **98th percentile** of the 48.
- **The discriminator is the *conjunction* (strong θ_e-gaining ascent + deep origin); the population
  *ranking* of origin is not robust.** The ascent-gain sign is population-scale (8/48 gain; March 98th
  pct) but does **not** by itself single March out — Feb 2015's ascent gains more (+11.3 K). What
  distinguishes March is pairing a *strong* ascent gain with a *deep* origin: Feb 2015 gains more but
  from 16.9 °N (in-domain, 5 seeds) vs March's 10.3 °N (21 seeds), and every episode deeper than March
  in-domain *loses* θ_e on ascent (the nearest gainers, 2011-01-13 +1.0 K and 2018-01-28 +0.4 K, sit
  *shallower* than March and gain ≤⅕ as much). The all-seed `min_lat` "deeper than 47/48" is confounded
  by truncation (in-domain recompute: 7 of 45 deeper than March, all losing θ_e on ascent), so we drop
  the population-ranking form and report the conjunction as a pairwise
  statement. Figure: `research_review/kinematic_entry_ascent_thetae_vs_origin_n48.png`
  (the origin axis is subject to the truncation caveat above).

This upgrades Update 1: the *location* of the diabatic input (before entry) is a general property of
ridge-seeded back-trajectories, while what singles out March 2026 is the **conjunction** of a strong
moist-entropy-*gaining* ascent with a robustly deep origin — neither leg alone is unique (Feb 2015
gains more θ_e; several episodes reach as deep in-domain), but only March pairs them. (The *population
ranking* of origin depth is **not** robust — see the truncation caveat; the same dry-kinematic
path-error caveat as Update 1 applies to the ascent θ_e reading.)

---

### Provenance of each number

| Claim | Source |
|---|---|
| 21 of 48 plotted episodes net-negative | `population_trajectory_summary_n48.csv`, level==400, per-case mean dθ, historical only |
| approach −0.54 / active +2.40 K (θ); +0.46 / −2.42 K (θ_e); +0.38 / −1.78 g/kg (q), n=31 clean | phase-decomp §6 (cell 14) |
| telescoping + 0.000000 cross-validation | phase-decomp §5 (cell 12) |
| 9 of 48 positive net dθ_e; Feb 2015 = +11.41 K | `population_phase_decomposition_n48.csv`, level==400, per-case mean dθ_e |
| March dθ_e +7.77, Late Feb −5.05; θ +18.1 / +1.3 | phase-decomp §6 (cell 14) |
| Feb 2015 origin 23.2 °N; March 11.0 °N, deeper than 47/48 *(all-seed 10-day min_lat — truncation-sensitive, see below)* | ensemble §7 (cell 18) |
| March θ_e approach +7.60 / residence +0.17 (98% before entry); inflow +2.65, ascent +4.95, dq_inflow +1.2 | phase-decomp §9 (kinematic split; cache `kinematic_entry_2026_paths.csv`) |
| Late Feb ascent θ_e −4.40 (loses); approach −5.12 | phase-decomp §9 |
| Bolton-θ_e cross-check: ascent March +3.3 / Late Feb −5.2 (sign + near-magnitude match simplified θ_e) | phase-decomp §9b (from `kinematic_entry_2026_paths.csv`) |
| w-threshold robustness (−0.03/−0.05/−0.10): approach ≈ net, residence ≈ 0 both cases | phase-decomp §9 (sensitivity cell) |
| n=48: approach ~95% of net θ_e; residence ≈0 (43/48); approach mean −2.68 K | phase-decomp §10 (cache `kinematic_entry_n48_split.csv`) |
| n=48: ascent gains θ_e in 8/48 (mean −2.72); March ascent +4.95 = 98th pct | phase-decomp §10 |
| n=48 (all-seed min_lat): deeper than March 1/48; ascent-gain + deep(<15 °N) origin only 2018-01-28 (+0.4 K) | phase-decomp §10 (origin from `population_trajectory_summary_n48.csv`) |
| **Truncation:** 28% complete 10 d; median 6.7 d; 759/1200 exit 140 °E (`lon_low`); corr(min_lat, west-exit)=+0.57, corr(min_lat, days)=−0.64 | `population_trajectory_summary_n48.csv` `exit_reason`/`days_completed` |
| **In-domain-only origin:** 7/45 episodes deeper than March (4 with ≥5 seeds), **all lose θ_e on ascent** | `population_trajectory_summary_n48.csv` regrouped on `days_completed>=9.9`; March 10.3 °N / 21 seeds under both this and `exit_reason=='completed_10days'` |
| **Pairwise conjunction:** Feb 2015 ascent θ_e +11.3 K (strongest; beats March +4.95) but origin 16.9 °N in-domain / 5 seeds vs March 10.3 °N / 21 seeds; every episode deeper than March in-domain loses θ_e on ascent (nearest gainers 2011-01-13 +1.0 K at 10.8 °N, 2018-01-28 +0.4 K at 12.0 °N, both shallower than March) | `kinematic_entry_n48_split.csv` (ascent dθ_e) + `population_trajectory_summary_n48.csv` `days_completed>=9.9` `min_lat` |
| feeding pathway: mean `frac_asc` 0.30; `wcb_like` 0.34 | `kinematic_entry_n48_split.csv` / summary CSV |
| dq_ascent −1.91 (ascent-gain) vs −1.71 (rest) | `kinematic_entry_n48_split.csv` |
| net θ_e(kinematic) reproduces §6 to <10⁻³ K over 48 | phase-decomp §10 (validation cell) |

**Figure:**

![Ascent moist-entropy change vs. origin latitude, 48 historical episodes + 2026. Only 8/48 ascents gain θ_e (above the zero line); March 2026 (red star, +5.0 K) pairs a strong gain with a deep ~11°N origin, essentially alone in the upper-left. The one episode that out-gains it, 2015-02-11 (labelled, +11.3 K), does so from the subtropics (~23°N); Late Feb 2026 (blue diamond) reaches even deeper (~7°N) yet loses θ_e (−4.4 K).](../kinematic_entry_ascent_thetae_vs_origin_n48.png)

---

## Update 3 (2026-12-24): the reviewer's "report the *peak* heating, not the *net*" — tested, and it does **not** strengthen March

The reviewer's sharpest alternative was that a *net* path-integrated θ_e is the wrong statistic: any
cooling leg drags it negative, so the physically meaningful quantity is the **maximum diabatic heating
over any 24-h window** along the path, and *every* ridge-ending trajectory should show one somewhere en
route. We implemented this literally (`scripts/peak_24h_thetae_n48.py`), on the **same** Section-10
integrator and the same 48 historical episodes + the 2026 pair (400 hPa, 25 seeds; θ_e **primary** —
θ rises in any latent-heating ascent, so peak-dθ is near-trivial — and a dry-kinematic **noise-floor
null**, the max 24-h θ_e jump over windows lying entirely in *non-ascending* steps). Net θ_e per
episode reproduces `kinematic_entry_n48_split.csv` to <10⁻³ K (validation gate passed).

**The premise holds — and that is exactly why it does not discriminate.** 47 of 48 episodes have a
positive seed-median peak-24h θ_e pulse (median 90 % of seeds positive); the reviewer is right that
*every* ridge experiences a heating pulse somewhere. But the population net θ_e is negative for all but
2/48 (median −3.8 K), so swapping net→peak **inflates every episode**, not just March — and March's
rank *falls*:

| statistic | March | rank / 49 | strongest historical |
|---|---|---|---|
| **net θ_e** (whole path) | **+7.28 K** | **1** | 2015-02-11 +5.23 |
| peak-24h θ_e (full path, reviewer-literal) | +7.34 K | **2** | 2015-02-11 **+9.73** |
| peak-24h θ_e (length-matched, final 5 d / equal #windows) | +5.26 K | **7** | 1990-03-19 +15.0 |

**Why the peak metric demotes March, and why that vindicates reporting the net.** The length-matched
leaders are noise, not physics: 1990-03-19 (+15.0 K) and 2003-01-02 (+12.1 K) each retain only **n=3**
seeds and both have **net-negative** θ_e (−2.6, −1.6 K) — a single large isolated window buried inside a
net-cooling path, which is precisely the artifact the net statistic was guarding against. So the
reviewer's concern cuts both ways: net under-counts a heating pulse followed by cooling, but peak
*over*-counts a cooling path with one noisy spike. March is the one episode that is rank-1 on **net**
*because* its warming is coherent — a run of same-signed windows, not one spike.

**The one robust competitor is the already-known runner-up.** 2015-02-11 is rank-1 on the full-path
peak (+9.73 K), rank-3 length-matched (+10.0 K, n=15 retained — not a 3-seed fluke), **and** the #2 net
episode (+5.23 K). It is the same 2015-02-11 flagged by the outlier-permutation and ridge-thermal
checks, and the same "Feb 2015" whose *ascent* gains more θ_e than March from a shallower origin in
Update 2. The peak metric re-identifies it independently — consistent, not a new finding.

**Noise-floor caution.** March's per-seed peak clears the dry-kinematic null in only **68 %** of seeds
(Late Feb 84 %, 2015-02-11 64 %), so on dry-kinematic paths a non-trivial share of even March's peak
windows are not distinguishable from cross-gradient interpolation error — the same single-point-of-
failure caveat (no independent/isentropic trajectory cross-check) carries through unchanged.

**Net.** Re-specifying the diagnostic from net to peak diabatic heating confirms the reviewer's premise
(all ridges heat somewhere) but **relocates** March's distinctiveness rather than amplifying it: March
is rank-1 on the **coherent net** θ_e gain, not on any single peak pulse (rank 2 full / 7 length-
matched). This reinforces the outlier-permutation conclusion — March's exceptionalism lives in
**collectively-timed, coherent** warming, not in peak magnitude — instead of overturning it.

Outputs: `research_review/peak24h_thetae_n48_{perseed,episode}.csv`. Script: `scripts/peak_24h_thetae_n48.py`.

### Provenance of each number (Update 3)

| Claim | Source |
|---|---|
| 47/48 episodes seed-median peak θ_e > 0; median frac-of-seeds-positive = 0.90 | `peak24h_thetae_n48_episode.csv` `peak_the_full_med`, `frac_seed_pos_peak` |
| population net θ_e median −3.8 K; only 2/48 net-positive | `peak24h_thetae_n48_episode.csv` `net_the_med` |
| March net θ_e +7.28 rank 1/49; full peak +7.34 rank 2/49; length-matched +5.26 rank 7/49 | `peak24h_thetae_n48_episode.csv` ranks over 48 hist + march_day5 |
| LM leaders 1990-03-19 +15.0 (n=3, net −2.6), 2003-01-02 +12.1 (n=3, net −1.6) | `peak24h_thetae_n48_episode.csv` `peak_the_lm_med`, `n_retained_lm`, `net_the_med` |
| 2015-02-11: full peak +9.73 (rank 1), LM +10.0 (rank 3, n=15), net +5.23 (rank 2) | `peak24h_thetae_n48_episode.csv` |
| clears-null fraction: March 0.68, Late Feb 0.84, 2015-02-11 0.64 | `peak24h_thetae_n48_episode.csv` `frac_seed_peak_gt_null` |
| net θ_e reproduces `kinematic_entry_n48_split.csv` to <10⁻³ K | `peak_24h_thetae_n48.py` validation gate (stdout) |

---

## Update 4 (2026-12-25): the in-ridge cooling clause, closed with forward trajectories

This closes clause 3 above — the one part of the reviewer's picture the backward diagnostic structurally
could not reach. We seeded the **same** day-5 400-hPa CA ridge-box parcels (the ridge-*arrival* air) and
integrated them **forward** through the residence window, carrying θ, θ_e and literal MSE (= cₚT + gz +
L_vq, gz from cumulative hydrostatic integration along each path). The forward integrator is the §10
backward integrator with the time step sign flipped; the leg split is the same `w_mid < −0.05 Pa s⁻¹`
ascent convention.

**The 2026 pair** (from the existing wide 2026 field file, no new fetch): March's in-ridge residence
loses θ_e at **−2.1 K day⁻¹** (all 25 seeds cooling; 80 % of the time non-ascending; parcels descend
400 → ~770 hPa, so this is subsidence **plus** radiative, not pure radiation), and MSE at −1.7 kJ kg⁻¹
day⁻¹. This is exactly the sign the reviewer predicted for the post-arrival phase. Over the 16 % of seeds
that survive the full 10 days, θ_e falls ~16 K and MSE ~13 kJ kg⁻¹ monotonically.

![Fig 4a — Forward in-ridge residence, 2026 pair. θ_e (left) and MSE (middle) decline monotonically after ridge arrival; the per-leg tendency (right) shows residence legs cool (the reviewer's radiative/subsident clause), with little ascent after arrival.](../forward_inridge_residence_2026.png)

**The 48-episode population** (new forward-field fetch, east-extended to 300 °E to follow residence past
the 110 °W edge; PBS array, 48/48 succeeded):

- **The clause is CONFIRMED and UNIVERSAL: 48/48 episodes lose θ_e in residence** (median −1.35 K day⁻¹,
  range −0.58 to −2.22; **0/48** gain). In-ridge residence cooling is a *generic* ridge property.
- **March 2026 (−2.13 K day⁻¹) sits at the 94th percentile** — upper tail but **not unique**; three
  episodes cool more (2019-01-23 −2.22, 2011-01-13 −2.17, 2021-01-13 −2.15). So the reviewer's mechanism
  is real for March and *stronger than typical*, but it is not what singles March out.
- **Residence is not the discriminator; the ascent is.** Residence cools for every episode (0/48 gain),
  whereas the (post-arrival) ascent leg splits 16/48 gaining — consistent with the central result that
  March's distinctiveness lives in the **ascent** θ_e gain, not in residence. (This forward post-arrival
  ascent is a different quantity from the backward *pre-arrival* ascent that is March's actual
  discriminator; we do not conflate them — the point is only that residence is uniformly cooling.)

![Fig 4b — Historical population (n=48). Left: residence θ_e tendency is negative for all 48 episodes (median −1.35 K day⁻¹); March (red, −2.13) sits in the cooling tail but is not unique. Right: residence always cools (y<0, 48/48); the episode-separating variability is in the ascent leg (x).](../forward_inridge_residence_n48.png)

**Honest limitation — residence *time* is not yet comparable across the two runs.** The 48-episode fetch
extends east to 300 °E (historical residence median 4.4 d in-domain), but the 2026 pair ran on the
pre-existing wide file capped at 250 °E (= 110 °W), where 84–100 % of parcels exit the east edge — March
after ~3.5 d, Late Feb after only ~7 h. That March-blocks / Late-Feb-transient contrast is real *within*
the 2026 run and consistent with their 19-d vs 5-d durations, but its percentile against the population
is **not established** because of the domain mismatch; settling it needs a 2026 refetch to 300 °E.

**Net:** the heating-before / cooling-after picture the reviewer sketched is now two-sided and complete.
The cooling-after half is confirmed (universal, 48/48) — which *answers* the reviewer while *reinforcing*
that the discriminating physics is the pre-arrival ascent, not the residence.

Scripts: `scripts/forward_inridge_residence_2026.py` (`--historical` for the population),
`scripts/get_forward_residence_fields.py` + `job_array_get_forward_residence_fields.pbs` (forward fields).
Outputs: `research_review/forward_inridge_residence_2026_{perseed,summary}.csv` + `.png`;
`research_review/forward_inridge_residence_n48_{perseed,summary}.csv` + `forward_inridge_residence_n48.png`.

### Provenance of each number (Update 4)

| Claim | Source |
|---|---|
| March residence dθ_e −2.1 K day⁻¹, dMSE −1.7 kJ kg⁻¹ day⁻¹, 25/25 seeds cooling, frac_resid 0.80 | `forward_inridge_residence_2026_summary.csv` `march_day5` |
| March seeds descend 400→~770 hPa; 84 % exit 250 °E east edge after median 3.5 d; 16 % survive 10 d | `forward_inridge_residence_2026_perseed.csv` `p_end`, `lon_end`, `exit_day` |
| Late Feb exits in ~7 h (median 0.31 d), 100 % east edge | `forward_inridge_residence_2026_perseed.csv` `latefeb_day5` |
| 48/48 episodes residence dθ_e < 0; median −1.35 K day⁻¹; range −0.58 to −2.22 | `forward_inridge_residence_n48_summary.csv` `dthe_resid_perday_med` |
| March −2.13 K day⁻¹ = 94th pct; 3 cool more (2019-01-23, 2011-01-13, 2021-01-13) | n48 vs 2026 summaries |
| residence leg 0/48 gain; (post-arrival) ascent leg 16/48 gain | `forward_inridge_residence_n48_summary.csv` `dthe_resid_perday_med`, `dthe_asc_perday_med` |
| historical residence time median 4.4 d (lon ≤ 300°E) vs 2026 lon ≤ 250°E (not comparable) | `forward_inridge_residence_n48_summary.csv` `median_days_valid` + domain note |
| 48/48 forward-field fetch succeeded | PBS array `7305500[]` outputs `forward_residence_fields_*.nc` |
