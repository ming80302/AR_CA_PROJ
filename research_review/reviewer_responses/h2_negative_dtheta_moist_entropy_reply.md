# Reviewer response — negative path-integrated dθ, pre-ridge heating, and the moist-entropy framing

**Date:** 2026-12-18
**Thread:** Hypothesis 2 (March 2026 trough–ridge / deep-tropical inflow)
**Notebooks referenced:**
- `notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb` (§6 dose-response plot, §7 origin latitude)
- `notebooks/CA_ridging_persistence_population_phase_decomposition.ipynb` (§5 validation, §6 phase table, §8–§9 caveats, §10 population kinematic split, §11 conclusion)

**Every number below traces to a cell output or to the cached CSVs**
`population_trajectory_summary_n48.csv` / `population_phase_decomposition_n48.csv`.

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
| approach (pre-ridge) | **−0.54 K** (10/31 +) | +0.46 K (≈conserved) | +0.38 g/kg |
| active-residence (in ridge) | **+2.40 K** (19/31 +) | **−2.42 K** (28/31 −) | −1.78 g/kg |

Under this *calendar* split, for the historical population the approach phase — where the missed
heating was expected — is on average *slightly net-cooling* in θ and near-conserved in θ_e, while
what modest warming exists occurs *during* the active-residence window. (This refutes the
*sampling-artifact* reading, but not the reviewer's *before-entry* reading, which is confirmed for
March once a kinematic entry definition replaces the calendar onset — see the Net and §9; the two
are reconciled there.) The back-trajectories
integrate the full 10 days, so no pre-ridge heating is being clipped by the sampling; for the
typical historical ridge the approach segment simply is not where the heating lives. (Caveat below:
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

**4. The low-latitude-origin connection — the genuinely distinctive result.** Moist-entropy gain
by itself is *not* unique to March: 9 of the 48 historical episodes have positive net dθ_e, and one
(Feb 2015, +11.4 K) exceeds March's +7.8 K. What singles March out is the **combination** of that
gain with a deep inflow. Feb 2015 gains moist entropy but from a **subtropical origin** (mean
deepest latitude 23.2 °N); March gains it from a **deep-tropical origin** (11.0 °N, deeper than 47
of 48 historical episodes, §7). Net along the inflow: March dθ_e = **+7.8 K**, Late Feb = **−5.1 K**
(loss, matching the typical historical residence pattern), where θ alone separates them only by
magnitude (+18.1 vs +1.3). So the rare feature is not θ_e gain per se but **θ_e gain fed by a deep
low-latitude inflow** — exactly the "loss of water vapour balanced by gain of potential
temperature" question the reviewer posed, recast as one conserved variable, and it is a cleaner
discriminator than θ.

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

**Net.** The reviewer's comment bundles three separable sub-claims, which land differently — stating
them separately avoids an apparent contradiction between point 2 and the Update:

1. *Missed pre-ridge heating is a sampling artifact* — **refuted.** The back-trajectories integrate
   the full 10 days, so nothing is clipped; and under the calendar split the pre-onset approach is
   net-cooling for the historical population, not warming.
2. *Diabatic input occurs before the parcel enters the ridge* — **confirmed, and now at population
   scale.** For March ~98% of its θ_e gain is before kinematic ridge-entry; and the full 48-episode
   kinematic split (Update 2) shows this is **structural for every episode** — the approach
   (inflow+ascent) carries a median ~95% of net θ_e and the post-arrival residence is ≈0 (|dθ_e|<0.5 K
   for 43/48), because ridge-seeded back-trajectories end at arrival. This is *not* in tension with
   (1): the calendar "approach" (pre-*onset*) is not the kinematic "before-entry" (inflow+ascent, which
   can be post-onset). What the population split adds is that *where* the input sits is general, but its
   **sign** is not: the typical episode *loses* θ_e before entry (mean approach −2.68 K), whereas March
   *gains* it.
3. *Radiative cooling occurs after parcels reach the ridge* — **untested.** These ridge-seeded
   back-trajectories end at arrival, so the post-arrival in-ridge phase is forward of the seed time and
   is not sampled; the sampled net-negative dθ is therefore a *pre-arrival* property, and the in-ridge
   cooling clause can neither be confirmed nor refuted here (needs forward integration past day-5).

The moist-entropy framing the reviewer recommended is what makes this legible — historical ridge
residence *loses* moist entropy even while sensible temperature rises (mechanism unattributed), and
**March 2026 is distinctive for *gaining* moist entropy along a deep-tropical inflow.** That headline
discriminator rests on *net* (endpoint) θ_e gain + deep origin, which is **split-independent** and
population-scale (9 of 48 gain θ_e, but March is the only one pairing that gain with a deep-tropical
inflow). The population kinematic split (Update 2) sharpens it further: among the 48, the ascent itself
*gains* θ_e in only **8**, and **only one** historical episode pairs an ascent-gain with a
deep (<15 °N) origin — and that one marginally (+0.4 K vs March's +5.0 K). So March's
moist-entropy-gaining *ascent from the deep tropics* is essentially unique in the 36-year record.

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
- **The discriminator is a θ_e-gaining ascent from a deep-tropical origin — essentially unique.** Deep
  origin alone is not it (March's 11 °N is deeper than 47/48, yet Late Feb is deeper and barely warms);
  θ_e-gain alone is not it (8/48, mostly subtropical origins). Only **one** historical episode
  (2018-01-28) pairs an ascent-gain with a deep (<15 °N) origin, and marginally (+0.4 K vs March's
  +5.0 K). Figure: `research_review/kinematic_entry_ascent_thetae_vs_origin_n48.png` — March sits alone
  in the upper-left (deep origin + strong ascent θ_e gain); Late Feb is deeper still but its ascent
  loses θ_e.

This upgrades Update 1: the *location* of the diabatic input (before entry) is a general property of
ridge-seeded back-trajectories, while what singles out March 2026 is the **sign and depth** — a
moist-entropy-*gaining* ascent from the deep tropics, against a population whose ascents overwhelmingly
*lose* moist entropy. (Same dry-kinematic path-error caveat as Update 1 applies to the ascent θ_e
reading.)

---

### Provenance of each number

| Claim | Source |
|---|---|
| 21 of 48 plotted episodes net-negative | `population_trajectory_summary_n48.csv`, level==400, per-case mean dθ, historical only |
| approach −0.54 / active +2.40 K (θ); +0.46 / −2.42 K (θ_e); +0.38 / −1.78 g/kg (q), n=31 clean | phase-decomp §6 (cell 14) |
| telescoping + 0.000000 cross-validation | phase-decomp §5 (cell 12) |
| 9 of 48 positive net dθ_e; Feb 2015 = +11.41 K | `population_phase_decomposition_n48.csv`, level==400, per-case mean dθ_e |
| March dθ_e +7.77, Late Feb −5.05; θ +18.1 / +1.3 | phase-decomp §6 (cell 14) |
| Feb 2015 origin 23.2 °N; March 11.0 °N, deeper than 47/48 | ensemble §7 (cell 18) |
| March θ_e approach +7.60 / residence +0.17 (98% before entry); inflow +2.65, ascent +4.95, dq_inflow +1.2 | phase-decomp §9 (kinematic split; cache `kinematic_entry_2026_paths.csv`) |
| Late Feb ascent θ_e −4.40 (loses); approach −5.12 | phase-decomp §9 |
| w-threshold robustness (−0.03/−0.05/−0.10): approach ≈ net, residence ≈ 0 both cases | phase-decomp §9 (sensitivity cell) |
| n=48: approach ~95% of net θ_e; residence ≈0 (43/48); approach mean −2.68 K | phase-decomp §10 (cache `kinematic_entry_n48_split.csv`) |
| n=48: ascent gains θ_e in 8/48 (mean −2.72); March ascent +4.95 = 98th pct | phase-decomp §10 |
| n=48: deeper than March 1/48; ascent-gain + deep(<15 °N) origin only 2018-01-28 (+0.4 K) | phase-decomp §10 (origin from `population_trajectory_summary_n48.csv`) |
| net θ_e(kinematic) reproduces §6 to <10⁻³ K over 48 | phase-decomp §10 (validation cell) |

**Figure:**

![Ascent moist-entropy change vs. origin latitude, 48 historical episodes + 2026](../kinematic_entry_ascent_thetae_vs_origin_n48.png)
