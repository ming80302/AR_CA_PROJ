# Reviewer response — SST at trajectory origin, diabatic heating, and the ">26 °C" claim

**Date:** 2026-12-22
**Thread:** Hypothesis 2 (March 2026 deep-tropical inflow / moisture-source SST)
**Notebooks & scripts referenced:**
- `notebooks/CA_ridging_persistence_sst_moisture_source.ipynb` (§3–§4 within-event SST test, §4.5 reviewer diagnostics, §6 point-by-point reply, §7 subtropical Eulerian closing test, §8 deep-tropical origin test, §9 ENSO pathway)
- `notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb` (§7 origin latitude, §10 cross-episode proxy test)
- `scripts/eulerian_source_sst.py` → `research_review/eulerian_source_sst_n48.{csv,png}` (subtropical staging SST)
- `scripts/eulerian_source_sst_deeptropical.py` → `research_review/eulerian_source_sst_deeptropical_n48.{csv,png}` (deep-tropical 0–15 °N origin SST; `scripts/get_sst_south_ext.py` fetches the −5..16 °N ERA5 SST band)
- `scripts/enso_pathway.py` → `research_review/enso_pathway_n48.{csv,png}` (ERA5-derived Niño 3.4)
- `scripts/sst_frac_wcb_mediation.py` → `research_review/sst_frac_wcb_mediation_n48.{csv,png}` (SST→frac_WCB→heating mediation + origin-dq correlate)
- `scripts/latent_closure_scatter.py` → `research_review/latent_closure_scatter_n48.png` (per-parcel Δθ vs −(L/c_p)·Δq latent line, n=1200)
- `scripts/dynamical_forcing_ascent.py` → `research_review/dynamical_forcing_ascent_n48.{csv,png}` (upstream trough/jet/divergence → kinematic ascent → heating; the positive dynamical test)
- `scripts/frac_asc_dynamical_composite.py` → `research_review/frac_asc_dynamical_composite.png` (high- vs low-frac_asc Z300/jet/PV composite); `scripts/frac_asc_composite_fieldsig.py` → `research_review/frac_asc_composite_fieldsig.csv` (1000-reshuffle field-significance)
- `scripts/lagrangian_pv_forcing.py` → `research_review/lagrangian_pv_forcing_n48.{csv,png}` (upper-level PV′ sampled along each parcel's ascent)
- `scripts/lagrangian_pv_forcing_upstream.py` → `research_review/lagrangian_pv_forcing_upstream_n48.{csv,png}` (PV′ sampled upstream/west of each parcel — forcing-side refinement, null)
- `scripts/origin_thetae_clean_test.py` → `research_review/origin_thetae_clean_test_n48.{csv,png}` **(added 2026-12-24)** — absolute origin θ_e (moist static energy) vs absolute ridge warmth θ_400, the follow-up test for the "origin latitude / initial MSE" comment; reconstructs origin θ_e from the cached Δθ_e + arrival sampling, validated against the 2026 path cache (`kinematic_entry_2026_paths.csv`)

**Every number below traces to a printed cell output or to the cached summaries**
`population_trajectory_summary_n48.csv` / `eulerian_source_sst_n48.csv` /
`eulerian_source_sst_deeptropical_n48.csv` / `enso_pathway_n48.csv` /
`kinematic_entry_n48_split.csv` (kinematic ascent fraction + θ/θ_e ascent/residence split) /
`trough_2d_population.csv` (upstream sub-20 °N trough metrics).

---

## Reviewer comment (verbatim)

> I do not understand the calculations related to SST origin. If these trajectories all end up at
> 400 mb or higher, and they all originate in the boundary layer, how can they not all experience
> large diabatic heating? Thermodynamics says this must be true. Furthermore, I do think there would
> be a relationship between SST at trajectory origin (for trajectories that experience the greatest
> ascent) and diabatic heating, among all the 48 ridge episodes. Most of the trajectories arise from
> SST greater than 26C. I doubt that is true of many cases.

---

## Response to reviewer

We thank the reviewer. The thermodynamic reasoning is correct, and it prompted the stronger
cross-episode test we had only approximated before. Our data confirm the thermodynamics but locate
the heating control in *ascent*, not origin SST — with one honest qualification we flag in point 3.
Taking the points in turn.

### 1. The premise "they all originate in the boundary layer" does not hold

These are **back-trajectories seeded at the ridge at 400 hPa**, so the 400-hPa arrival is fixed by
construction — not a finding. The question is where they *originate*, 10 days back. For the March-20
swarm (`sst_moisture_source.ipynb` §4.5-A, 38 full-length seeds):

- origin pressures span **217–983 hPa (median 734)** — i.e. the free troposphere, not the boundary layer;
- only **5 of 38** start near the boundary layer (p > 850 hPa);
- **14 of 38** begin already aloft (p < 700 hPa) and never had a moist low-level leg — they drift/subside to arrival.

So the parcels do **not** all rise from the surface; a substantial minority barely ascend at all. The
reviewer's conditional ("*if* they all originate in the boundary layer") is therefore not satisfied,
which is why they do not all heat strongly.

### 2. Where parcels do ascend, they heat exactly as the thermodynamics requires

The ascent↔heating relationship is strong and in the expected direction
(`sst_moisture_source.ipynb` §4.5-B, March-20, per seed). Here "ascent" is the **true kinematic
ascent** (pressure rise Δp from origin to the 400-hPa seed), independent of the heating:

- **Spearman(ascent magnitude Δp, net Δθ) = +0.91** (n = 38 seeds; the seeds are non-independent, so
  treat the p-value as a large-effect indicator, not literal), net Δθ spanning **−17.2 to +29.7 K**;
- at population scale the latent-heat relation holds with the correct sign: **Spearman(dq, Δθ) = −0.59**
  over all 1200 historical 400-hPa parcels (§10) — more condensation, more heating. This is a
  correct-sign *correlate*, not a literal closure: the per-parcel latent line has near-unit slope
  (0.93) but a −2.3 K radiative offset and real scatter, and net Δq under-counts gross condensation for
  the deepest ascenders (Fig. 5).

Deep ascenders heat strongly; parcels that start aloft and barely ascend heat little or cool. The
Δθ spread across parcels is set by **ascent**, not by origin SST. We note that this correlation
*confirms* the thermodynamics but does **not** by itself distinguish March — it is near-tautological for
any diabatically-heated ascent. The discriminating evidence is in point 3.

*A note on terminology used below.* The metric we call **"greatest-ascent (WCB-like)"** parcels
(`wcb_like`) is defined by the heating signature **Δθ > 0 and Δq < 0** — net warming with net drying —
so it is a *heating-defined proxy for ascent*, not an independent kinematic measure. A true
Δθ-independent **kinematic** ascent fraction (`frac_asc`, by pressure rise) **is** available for the 48
historical episodes (`kinematic_entry_n48_split.csv`), and the within-March Δp ranking gives
ρ(ascent, Δθ) = +0.91 (§4.5-B); we use the clean kinematic mediator in point 4 / Fig. 4 and find it
changes the mediation materially (ascent→heating +0.32, not +0.84; SST→ascent null).

### 3. "A relationship between origin SST (greatest-ascent parcels) and heating across the 48 episodes" — now tested with actual SST

This is the stronger test, and we have now run it two ways.

**(a) Within-episode (March-20), actual sampled SST** (`sst_moisture_source.ipynb` §4, coverage gap
closed to −5 °N, n = 23 of 23 usable seeds): correlating pre-ascent low-level SST against the
quadrant-matched ascent warming is a **clean null** — `dtheta_warm` raw ρ = +0.14 (p = 0.51),
partialled on `min_lat` ρ = −0.25 (p = 0.25); the two moisture outcomes likewise null
(`dq_pre_total` −0.21/−0.07; `dq_total` −0.13/+0.14).

**(b) Cross-episode, all 48 ridge episodes — now tested two ways with actual SST.** Our earlier
version (§10) used a `min_lat` (deepest-latitude) **proxy**, because the integrator never saved SST;
you are right that a latitude proxy cannot see the interannual warm-water signal. We have since run
the test with actual ERA5 SST over fixed source footprints — first for the **subtropical staging
region** (`eulerian_source_sst.py`, §7), and then, after fetching the ERA5 SST band south to −5 °N
for all 36 years, for the **deep-tropical origin region (0–15 °N)** you actually asked about
(`eulerian_source_sst_deeptropical.py`, §8).

- **Subtropical staging SST — null for the greatest-ascent parcels.** **|ρ| < 0.1** across three
  fixed boxes (all p > 0.6); **+0.15 to +0.19** (IVT-weighted; +0.23 trend-in), none significant;
  reproducing the proxy null (§10: ρ = −0.18) with real SST. The *all-parcel-mean* metric shows two
  adjacent positive cells (subtrop_EC and central_deep, both ρ = +0.25, p ≈ 0.09). These are **not
  spurious** — they are the surface signature of a genuine but *dynamically-mediated* pathway we had
  missed, which we now resolve explicitly in point 4 below. (We previously reported the +0.25 as
  "failing controls"; that was true only for the subtrop_EC box — the neighbouring central_deep cell
  *strengthens* to ρ = +0.33, p = 0.024 under the same ridge-strength/duration/season controls. We
  correct that over-generalization here.)
- **Deep-tropical origin SST (your exact question) — a cleaner null.** Over the 0–15 °N band where the
  greatest-ascent parcels' low-level legs actually sit (66% of March's p > 700 hPa trajectory steps are
  south of 15 °N — from the March-20 swarm paths in `sst_moisture_source.ipynb` §4.5, not the n=48
  Eulerian CSVs), SST does **not** predict heating on any metric: greatest-ascent ρ = +0.05 to +0.15 (all
  p > 0.3), all-parcel ρ = −0.06 to +0.09 (all n.s.). Crucially, **the weak subtropical all-parcel
  hint vanishes here** (ρ = −0.02) — it was a subtropical-corridor artefact, not a deep-tropical-origin
  signal. (This supersedes the earlier within-March-only, n = 23 deep-tropical test; it is now a full
  48-episode result.)
- **Where you are right: March *did* source anomalously warm deep-tropical water.** Its 0–15 °N source
  SST is **+0.66 to +0.83 °C — the 98th–100th percentile** of the 48 episodes (vs a merely 79th-pct
  *subtropical* value), genuinely anomalous rather than "27 °C by geography." So your ">26 °C / warm
  origin" reading is literally correct *for March*. But it is **non-causal**: across the 48 there is no
  SST→heating relationship, and **Late Feb 2026 is also warm-sourced (81st–92nd pct) yet its ridge
  barely warms**.
- **And it is not ENSO (we checked).** We built a Niño 3.4 index from the same ERA5 SST (which reaches
  5 °S) and found **March 2026 was ENSO-neutral** (Niño 3.4 +0.19 °C, 67th pct) — *not* El Niño. The
  deep-tropical source box is ENSO-coupled in general (Niño 3.4 ↔ source SST ρ = +0.88), but March is
  an outlier: 98th–100th-pct source warmth on a neutral ENSO state — an **off-equatorial** anomaly
  beyond what ENSO explains. ENSO is also a **non-cause of the heating** (Niño 3.4 ↔ heating ρ ≈ −0.03,
  n.s.); it does modestly predict ridge *duration* (ρ = +0.35, p = 0.015), but March set its 19-day
  record while ENSO-neutral — i.e. without that help.
- **The Late Feb counterexample, by the right metric.** Late Feb's *greatest-ascent* parcels heat as
  strongly as March's (wcb-median Δθ **19.4 vs 17.4 K**) despite warm-but-unexceptional source SST — a
  clean counterexample on your conditioned metric — even though its *ridge* barely warms overall
  (all-parcel mean Δθ **1.3 vs March's 18.1 K**) because far fewer of its parcels ascend (frac_WCB 0.36
  vs 0.92). Either way, warm source water does not buy the warming. (These Late Feb vs March per-parcel
  figures come from the population/dense-ensemble trajectory runs — `population_trajectory_summary_n48.csv`
  and the `..._dense_ensemble` notebooks — not the n=48 Eulerian SST CSVs.)

March's heating instead comes from **near-universal deep ascent** (frac_WCB ≈ 0.92, vs ≈ 0.36 for
Late Feb), i.e. the fraction of the inflow that undergoes precipitating ascent — not a warm origin.

### 4. The physical chain in full: SST sets a moisture *ceiling*; the circulation decides how much is cashed as latent heat

You pressed us on *why* the direct SST→heating test is flat when the thermodynamics seems to demand a
link, so we traced the physical chain leg by leg rather than stopping at the direct correlation
(`sst_frac_wcb_mediation.py` → `sst_frac_wcb_mediation_n48.{csv,png}`). The chain the thermodynamics
actually implies is **SST → boundary-layer vapor → *ascent through the condensation level* → latent
heating → warm ridge**, and the middle leg — the ascent — is a dynamical gate, not a thermodynamic one.

**One clarification up front, because it bounds what this mediation can and cannot claim.** It explains
the **ridge-mean** heating (`allseed_mean`) — i.e. how many parcels get *recruited* into the moist
conveyor — **not** how hot an individual ascender gets. On the reviewer's own conditioned
*greatest-ascent* metric (`wcb_median`) there is simply **no SST total effect to mediate**: SST →
greatest-ascent heating is null at the outset (point 3, both regions), and frac_WCB → greatest-ascent
heating is also null (ρ = −0.04; Fig. 4, leg b). So the SST→frac_WCB→heating story below is strictly a
*recruitment* story about the ridge mean; the per-parcel intensity you asked about has no SST signal to
begin with.

- **The heating tracks *condensed* water, not SST — a correct-sign correlate, not a literal closure.**
  Per parcel, Δθ follows the net-moisture-loss latent line −(L/c_p)·Δq with **near-unit slope and a
  radiative offset** (slope **0.93**, r **0.61**, intercept **−2.3 K**, n = 1200; Fig. 5), and the
  rank correlation is real and correctly signed (dq→Δθ ρ = **−0.48** greatest-ascent, **−0.52**
  all-parcel; p ≤ 0.001). This is your Clausius–Clapeyron chain — but it operates one physical step
  **downstream** of SST, on the water that condensed, and it is a *correlate*, not a closure: **net Δq
  systematically under-counts gross condensation for the deepest ascenders** (moisture is replenished,
  condensed, and rained out repeatedly along a 10-day inflow). March is exactly that tail — its mean
  Δθ = **18.1 K** sits **~8 K above** its net-Δq latent prediction of 9.7 K (Fig. 5). The under-closure
  is itself a deep-ascent signature, reinforcing the ascent-control reading rather than a
  moisture-supply one.
- **What governs how much condenses is the ascent fraction — a circulation property.** frac_WCB (the
  fraction of inflow carried through moist ascent) sets the ridge-mean heating: more of the air mass
  processed through the warm conveyor → warmer ridge. This is dynamics (where the ridge sits relative
  to the ascent region; how coherent the conveyor is), not ocean temperature.
- **Does warm source water force that ascent? There is an apparent link — but it is subtropical, weak,
  largely an artefact of the heating-defined mediator, and *does not operate in March*.** Warmer
  **subtropical staging** SST accompanies a larger *heating-defined* ascent fraction (central_deep SST →
  frac_WCB ρ = **+0.36**, rising to **+0.43** under ridge-strength/duration/season controls). **But this
  link evaporates under a kinematic ascent fraction** (SST → `frac_asc` ρ = **+0.006**, n.s.; see the
  leg-b caveat under Fig. 4): warm SST raises the fraction of parcels that *condense and heat* at fixed
  kinematic ascent, not the ascent itself. Even taken at face value, three things stop it from rescuing
  origin SST as the driver:
    1. **The warm water you identified is in the wrong place.** March's anomalous warmth is
       *deep-tropical* (0–15 °N, 98th pct); **deep-tropical SST shows no link to ascent** (ρ ≈ −0.14,
       n.s.). The deep-tropical SST only sets the air's *initial* θ_e at last surface contact — whether
       that air is then lifted is decided far downstream.
    2. **March was anomalously *cold* in the box that does predict ascent.** Its subtropical
       central_deep SST is **−0.33 °C, 12th percentile** — yet it lifted **92%** of its inflow (the
       maximum of all 48). March's heating ascent was **not thermally bought** — it happened over a cool
       staging ocean; the complementary *positive* dynamical attribution is only partly in hand (March
       has 98th-pct upper-level divergence but median trough depth; Fig. 6). *(Caveat: this is an
       **Eulerian** fixed-box statement — it assumes the
       15–30 °N / 160–210 °E box is March's actual staging corridor. The Lagrangian within-March test of
       point 3(a), which samples SST along the parcels' own pre-ascent legs, independently returns the
       same null, so the fixed-box reading is corroborated rather than assumed; but a parcel-following
       origin-SST sampling — pending the re-integration that re-saves origin position — would settle it
       cleanly.)*
    3. **Net of the ascent fraction, SST adds nothing to the heating.** The direct effect
       SST→heating *given* frac_WCB collapses to ρ = **−0.11** (n.s.); a joint rank regression gives
       frac_WCB a standardized slope of **+0.86** (t = 10) and SST **−0.06** (n.s.), R² = 0.71. SST is
       upstream of the rate-limiting step.

So the physical reason the direct test is flat is not that moisture is irrelevant — it is that ridge
heating is **rate-limited by the *ascent fraction* — a dynamical rather than thermodynamic gate — not by
the moisture supply** (though which circulation sets that ascent is itself only partly pinned down;
Fig. 6).
SST sets a ceiling on available vapor; the circulation decides how much of that ceiling is cashed as
latent heat. For March, a near-complete inflow was cashed — over a cool subtropical ocean — which is
why the heating is extreme without a warm *staging* origin, and why the warm *deep-tropical* origin you
correctly flagged rode along as a passenger.

**Open edge, stated plainly — and now tested (`dynamical_forcing_ascent.py`, Fig. 6).** "Dynamically
forced" was so far an argument *by elimination* (SST is cold in the ascent-gating box, so the ascent
must be circulation-forced), not a positive diagnosis. We ran the positive test — regressing the clean
kinematic ascent fraction `frac_asc` on upstream circulation predictors across all 48 — and report the
result honestly, including that **it is largely null**:

- Upstream **trough depth** (Z300 min anomaly) → `frac_asc` ρ = **−0.27 (p = 0.07)** and the
  **deepest sub-20 °N trough latitude** → `frac_asc` ρ = **−0.45 (p = 0.05, n = 19)** are the only
  signals, both **marginal** and in the expected direction (deeper / more-equatorward trough → more
  ascent). The most direct QG forced-ascent diagnostic — **corridor 300 hPa divergence** — is **null**
  (ρ = +0.02), as is jet strength (ρ = +0.19, n.s.). **None of the upstream metrics predicts heating
  directly** (all |ρ| ≤ 0.16, n.s.).
- March itself is a **98th-percentile corridor-divergence** outlier (strong upper-level divergence →
  forced ascent *in this case*) but only **median** on upstream trough depth (40th pct) and jet (38th
  pct). So the forcing is visible for March individually, yet does **not** generalize into a
  cross-episode law.

But the fixed-box scalar is exactly the wrong tool if the forcing is *spatially organized and displaced*
from a static box (the same Eulerian limitation as the SST test). So we also **composited the full
upstream anomaly fields** for the high- vs low-`frac_asc` terciles (`frac_asc_dynamical_composite.py`,
Fig. 7, n = 16 vs 17) — and there the signal is **coherent and significant** where the scalar washed it
out: high-ascent episodes sit under a **stronger, more amplified wave** — an upstream **PV streamer /
trough** (positive PV′ ≈ 30–48 °N, 160–210 °E), a **strengthened subtropical jet** on its flank
(~25–35 °N), and a **stronger downstream ridge** (Z300 over the ridge box) — with ~20–27 % of each map
significant at p < 0.10 in physically coherent (not scattered) patterns. This is the H2 trough–ridge
mechanism showing through: the parcels that ascend most do so in the warm-conveyor/jet-exit ahead of a
deeper upstream trough.

Honest reading: **ascent is the leading surviving correlate of the heating** (frac_asc → heating +0.32
raw, but **+0.19 n.s.** under duration/season controls — a modest effect, ~10 % of variance, partly
confounded), and the *forcing of that ascent* is **organized upstream trough/jet structure** (Fig. 7,
composite) that a **fixed-box scalar cannot resolve** (Fig. 6, null) — so "dynamically forced" is **supported at the composite level**
but **not yet a clean per-episode effect size** (the structure is real; its projection onto a single
scalar, and onto heating, is weak). The composite is **field-significant** against reshuffle nulls, but
under the stricter **winter-block** null (respecting the 48-episodes-in-29-winters clustering) only the
**upstream PV streamer survives** (field-p = 0.032); the ridge/jet become non-significant (0.064/0.085).
So the block-robust forcing evidence is specifically the PV trough (Fig. 7); remaining caveats are
n = 16/17 and that it is a structural contrast, not a strong heating predictor.

We also ran the **Lagrangian** version — upper-level PV′ sampled along each parcel's actual ascent
(`lagrangian_pv_forcing.py`, Fig. 8) — and report it with the interpretive caveat it demands. The
correlations are strong (PV′ → frac_asc ρ = −0.36, p = 0.01; PV′ → heating ρ = −0.55, p < 0.001), but
PV′ is uniformly **negative** (mean −0.47 PVU): the parcels ascend *into* low-PV ridge air. That is the
**outflow ridge the warm conveyor builds** — diabatic PV destruction aloft — i.e. a *consequence/co-
product of the latent heating itself*, partly circular with heating, **not** the upstream forcing. So
Fig. 8 confirms the WCB→ridge-building *structure* (and that heating episodes are the ridge-building
ones) but does **not** independently demonstrate forcing. The clean forcing evidence remains the
composite (Fig. 7), where the positive-PV trough/streamer sits displaced *upstream* of the parcels. Net:
the forcing is **organized and visible in the composite but not cleanly reducible to a single Lagrangian
or Eulerian scalar** — "dynamically forced" is supported structurally, unproven as a per-episode law.

### 5. "Most trajectories arise from SST > 26 °C — I doubt that is true of many cases"

Your doubt is well-founded (`sst_moisture_source.ipynb` §4.5-C). For March-20 specifically — the warm,
deep extreme — SST at each seed's lowest-altitude step has median 27.4 °C, with **> 26 °C in 24 of 35
valid seeds (0.69)**; but even here the biggest ascenders are **not** the warmest (among the 10
greatest-ascent seeds, only 0.50 exceed 26 °C). The block is descriptive: SST is sampled wherever the
parcel is deepest-tropical, where SST ≈ 27 °C by geography, so "> 26 °C" largely restates "these
parcels go deep-tropical." **Across the population it does not generalise** — March's mean origin
latitude (11.0 °N) is deeper than 47 of 48 historical episodes, so a > 26 °C origin is a property of
this one warm case, not of the 48. And consistent with (b), March's deep-tropical source was not
merely > 26 °C by geography but **anomalously warm for the season** (98th–100th percentile of the 48) —
a genuine feature of this case, which (b) nonetheless shows did not drive the heating.

---

## Follow-up (2026-12-24): "origin *latitude* may matter via initial MSE, even without a boundary-layer origin"

> I understand the issue with sea surface temperature. I do think the origin latitude may make a
> difference just because the initial moist static energy is higher at lower latitudes on average,
> even if the parcel does not originate in the boundary layer.

This is a sharper and better-posed variable than SST, and we had **not** tested it. Two distinctions
make it a genuinely separate question from everything above:

1. **It is about moist static energy (MSE ≈ θ_e), not SST.** MSE declines poleward *in the free
   troposphere*, not only at the surface — so a parcel entering at 11 °N / 700 hPa can carry more MSE
   than one at 30 °N / 700 hPa with **no boundary-layer contact**. Our §1 finding that parcels
   originate at a median 734 hPa (14/38 never touch the low levels) is exactly why SST is the wrong
   proxy and MSE is the right one. You are correct on this.
2. **It targets the *absolute* ridge warmth θ_400, not the diabatic increment Δθ.** Everything in
   §1–§5 above tested Δθ (the heating increment) or Δq. Your argument is about the *level*:
   θ_400 = θ_origin + Δθ, with a ceiling θ_400 ≲ θ_e,origin for ascent + rainout. Testing Δθ cannot
   see this — a warmer origin even gives a *smaller* Δθ for the same θ_400. So the §1–§5 nulls do not
   address it.

We built the clean test (`origin_thetae_clean_test.py`, Fig. 9). We sample the absolute arrival state
(T, q) at each 400-hPa seed from the same field files the trajectories were integrated from, then
reconstruct, per parcel,

&nbsp;&nbsp;&nbsp;&nbsp;θ_400 = θ(arrival) &nbsp;&nbsp;|&nbsp;&nbsp; θ_e,origin = θ_e(arrival) − Δθ_e &nbsp;&nbsp;|&nbsp;&nbsp; θ_origin = θ_400 − Δθ

using the cached along-trajectory changes (Δθ, Δθ_e), with the notebook's own constants
(κ = 0.2854, simplified θ_e). The reconstruction is **validated**: for the two 2026 cases it
reproduces the independent trajectory-path cache (`kinematic_entry_2026_paths.csv`) to the decimal
(origin θ_e: March 322.1 K, Late Feb 330.7 K). Four results, in order:

**(a) Your premise is right (clean).** Deeper (lower-latitude) origin → higher absolute origin θ_e:
**ρ(origin latitude, origin θ_e) = −0.45** (p = 0.001, n = 48; −0.35 on the greatest-ascent subset).
Low-latitude inflow genuinely carries more moist static energy, free-tropospheric or not.

**(b) But the direct origin-θ_e → θ_400 correlation is circular — we flag it, we do not use it.**
It looks strong (ρ = +0.53 to +0.59) and even "survives" controls, but it is an artefact: origin θ_e
is reconstructed as θ_e(arrival) − Δθ_e, and θ_e(arrival) ≈ θ_400 (water vapour is negligible at
400 hPa). Since Δθ_e is nearly independent of θ_400 (ρ = +0.10, n.s.), correlating θ_400 against
(θ_400 − Δθ_e) is positive **by construction**. A truly independent origin θ_e needs the pending
re-integration that re-saves origin position — but, as (c)–(d) show, we do not need it to answer you.

**(c) The real, non-circular finding: the ceiling *leaks*.**
**ρ(origin θ_e, Δθ_e en route) = −0.70** (p < 0.001) — strong compensation: high-θ_e origins **lose**
moist entropy on the way to the ridge, low-θ_e origins **gain** it. This collapses a 24 K spread in
episode-mean origin θ_e into a 12 K spread in arrival θ_400. θ_e is strongly non-conserved (consistent
with the active-residence moist-entropy loss reported elsewhere in H2), so **a warm origin does not
deliver a proportionally warm ridge.** Correspondingly, none of the clean predictors sets θ_400 in a
simple monotone way: Δθ (increment) +0.18 (n.s.), origin latitude −0.25 (p = 0.09), frac_asc −0.29
(p = 0.04, weakly *negative*). Absolute ridge warmth is a tightly-constrained property of the ridge,
not an inheritance from the origin air mass.

**(d) The decider — the two 2026 cases, fully clean (origin θ_e read at the true trajectory origin):**

| | origin θ_e | → ridge θ_400 | Δθ_e en route |
|---|---|---|---|
| **March 2026** | 322.1 K (*lower*) | **327.0 K (*warmer*)** | **+7.5 K (gains)** |
| Late Feb 2026 | 330.7 K (*higher*) | 323.9 K (*cooler*) | −5.0 K (loses) |

The **warmer** ridge (March) had the **lower** origin θ_e. March built the hottest ridge from a
merely-median origin by *gaining* moist entropy on ascent; Late Feb started hotter and lost it. So the
discriminator is the **sign of the θ_e change on ascent**, not the origin level — the same
ascent/diabatic signature the rest of H2 identifies, now shown with *absolute* θ_e.

**(e) The fully clean, non-circular cross-episode test — origin θ_e vs an *independent* ridge
metric.** To sidestep the (b) circularity entirely we regressed origin θ_e against the catalog's
**Eulerian `peak_sanom`** (the ridge's standardized Z/T anomaly, computed from gridded fields and
sharing no term with the parcel arrival state). It is a **clean null**: origin θ_e → peak_sanom
**ρ = +0.14** (all-parcel) / **+0.11** (greatest-ascent), both p > 0.35, and still null controlling
frac_asc (+0.14 to +0.20); origin latitude → peak_sanom **ρ = +0.06** (p = 0.70); origin θ_e →
event duration **ρ = −0.16** (n.s.). So how strong/warm the ridge became is **unrelated to the inflow's
origin θ_e** — and, consistent with (d), March (the record ridge) sat at a **below-median** origin θ_e
(35th pct) while Late Feb (weak ridge) sat at the **96th**. This is the test the arrival-anchored θ_400
version could not do cleanly, and it needs **no re-integration**: a fresh integration reproduces the same
origin θ_e (validated to the decimal) and cannot break the θ_400 ≈ origin θ_e + Δθ_e *budget identity* —
the fix is an independent target, not a cleaner origin.

**Net of the follow-up.** Your premise is correct and better-posed than SST — low-latitude inflow does
carry higher MSE, aloft as well as at the surface. But the ceiling it sets is **loose**: moist-entropy
loss en route compensates the origin spread (ρ = −0.70), so origin θ_e does not set ridge warmth, and
the exceptional case (March) reached its warmth from an unexceptional origin by ascent. We therefore
read origin θ_e, like origin SST, as a **passenger** — with the honest refinement that the *premise*
(low-latitude → higher initial MSE) is real, whereas it is the *realization* (ascent + the sign of the
moist-entropy change on it), not the origin level, that distinguishes the warm ridges.

---

## Net

The thermodynamics you invoke is confirmed — but the physical control sits one step past the ocean.
Ridge heating is latent-heat release: per parcel Δθ follows the −(L/c_p)·Δq latent line with near-unit
slope (0.93, r = 0.61; Fig. 5), i.e. the heating **correlates with the vapor condensed** along the
inflow (correct sign, ρ ≈ −0.5), not with the SST that supplied it — though net Δq is a correlate, not
a literal closure (it under-counts gross condensation in the deep-ascent tail, which is why March heats
~2× its net-Δq prediction). How much condenses is governed by the **fraction of inflow carried through
moist ascent** (frac_WCB 0.92 for March vs 0.36 for Late Feb) — a *dynamical* gate. SST only sets a
ceiling on available vapor; the circulation decides how much of that ceiling is cashed as heat.

Tested leg by leg with **actual SST, not a latitude proxy** — within March-20 and across all 48
episodes, for the subtropical staging region and the **deep-tropical (0–15 °N) origin region you asked
about** — origin SST never drives the heating:

- On the greatest-ascent parcels you specified, SST→heating is null everywhere (deep-tropical and
  subtropical alike).
- Your intuition that there *should* be a moisture link has a weak, **non-robust** population footprint:
  warmer **subtropical staging** SST predicts a larger *heating-defined* ascent fraction (central_deep →
  frac_WCB ρ = +0.36→+0.43), **but the link vanishes under a kinematic ascent fraction** (SST → frac_asc
  ρ = +0.006, n.s.) — i.e. SST raises the fraction that *condenses*, not the fraction that *ascends*.
  Even the heating-defined pathway **does not operate in March**: the warm water you identified is
  *deep-tropical*, and deep-tropical SST shows no link to ascent; the subtropical box that carries the
  weak signal is one where **March was anomalously cold (12th pct)** — yet it still lifted 92% of its
  inflow. March's ascent was thus **not thermally bought** (it occurred over a cool staging ocean); its
  positive dynamical driver is only partly demonstrated (Fig. 6, discussed in point 4).
- Net of the ascent fraction, origin SST adds nothing (direct effect −0.11 n.s.; joint regression
  SST β = −0.06 n.s. vs frac_WCB β = +0.86). And Late Feb 2026 is also warm-sourced in the deep tropics
  yet its ridge barely warms — because it lifted only a third of its inflow.

We therefore read origin SST as a **passenger**: March did source anomalously warm *deep-tropical*
water (98th–100th pct — your ">26 °C" reading is correct for this case), but that warmth rode along; the
heating's leading surviving correlate is the ascent fraction (a dynamical gate, not the ocean — a
**modest** effect, +0.19 n.s. under controls, whose *own* forcing is only partly demonstrated across the
48, Figs. 6–8). We also closed the interannual
**ENSO** avenue: March 2026 was **ENSO-neutral**, so its warm deep-tropical source is an off-equatorial
anomaly, not El Niño; ENSO does not predict the heating (ρ ≈ −0.03), though it modestly predicts ridge
*duration* (ρ = +0.35) — a teleconnection March defied by setting its record while neutral. The one
apparent ocean↔circulation link (subtropical SST ↔ ascent fraction) proves to be a mediator artefact —
it holds for the heating-defined fraction (+0.36) but vanishes for a kinematic ascent fraction (+0.006,
n.s.) — so SST does not even force the ascent, and no ocean avenue makes origin SST the driver of
March's heating.

The same verdict extends to the better-posed **origin-MSE (θ_e)** variable raised in the 2026-12-24
follow-up (see the dedicated section above, Fig. 9): the *premise* is correct — low-latitude inflow
carries higher moist static energy, aloft as well as at the surface (origin-latitude ↔ origin θ_e
ρ = −0.45) — but the ceiling it sets is **loose**. Moist-entropy loss en route compensates the origin
spread (origin θ_e ↔ Δθ_e ρ = −0.70), collapsing a 24 K origin-θ_e range into a 12 K ridge-θ_400 range,
and the clean 2026 comparison is decisive: the **warmer** March ridge (θ_400 = 327 K) had the **lower**
origin θ_e (322 vs Late Feb's 331 K), reaching its warmth by *gaining* θ_e on ascent (+7.5 K) where
Late Feb lost it (−5.0 K). The fully clean, non-circular cross-episode test confirms it: origin θ_e
does **not** predict the ridge's independent Eulerian strength (`peak_sanom` ρ = +0.14, n.s.). So origin
θ_e, like origin SST, is a **passenger**; the discriminator is the realization — ascent and the sign of
the moist-entropy change on it — not the origin level.

*Statistical caveat (applies to every 48-episode p-value above).* The 48 episodes fall in only **29
distinct winters** (1990/2012/2022 contribute 3 each; 13 years contribute 2), so they are **not
independent** — effective N is well below 48 — and we ran **~20+ correlations** across boxes, metrics,
controls and predictors. Both effects inflate nominal significance, so the **marginal** positives
(leg-a +0.36/p=0.013; central_deep-ctrl +0.33/p=0.024; frac_asc→heating +0.32/p=0.026; ENSO→duration
+0.35/p=0.015) should be read as *suggestive, not established*. Crucially this cuts **toward** our
conclusion: it down-weights the surviving positive signals while leaving the **nulls** (origin
SST→heating; SST→kinematic ascent) untouched — i.e. it strengthens the passenger reading rather than
threatening it.

## Figures — the actual values (n = 48 historical episodes; Spearman ρ)

**Fig. 1 — Subtropical staging SST → heating** (`research_review/eulerian_source_sst_n48.png`,
`.csv`). Source SST over three fixed subtropical boxes + an IVT-weighted footprint vs. per-episode
heating. Greatest-ascent parcels (`wcb_median`) are the metric the reviewer specified; all-parcel is
the ridge-mean.

![Subtropical staging SST vs heating, 48 episodes](../eulerian_source_sst_n48.png)

| ρ(SST, Δθ) | subtrop_EC | nearcoast | central_deep | IVT-weighted |
|---|---|---|---|---|
| **greatest-ascent** | −0.02 | −0.08 | −0.03 | +0.15 |
| all-parcel | **+0.25** (p=0.09) | +0.08 | **+0.25** (p=0.09) | −0.00 |

Greatest-ascent: null everywhere (all p > 0.3). The two all-parcel positives (+0.25) are the surface
signature of the dynamically-mediated SST→frac_WCB→heating pathway resolved in point 4 / Fig. 4; the
central_deep cell strengthens under ridge-strength/season controls (to +0.33, p = 0.024), contrary to
our earlier "fails controls" wording for the subtrop_EC box alone. March's subtrop_EC SST = **79th
pct**, but its central_deep SST = **12th pct** (cold) — see Fig. 4.

**Fig. 2 — Deep-tropical origin SST, 0–15 °N → heating** (the reviewer's exact question;
`eulerian_source_sst_deeptropical_n48.png`, `.csv`).

![Deep-tropical (0-15N) origin SST vs heating, 48 episodes](../eulerian_source_sst_deeptropical_n48.png)

| ρ(SST, Δθ) | dt_core | dt_central | dt_east |
|---|---|---|---|
| **greatest-ascent** | +0.08 | +0.11 | +0.05 |
| all-parcel | −0.02 | +0.06 | −0.06 |

All null (all p > 0.4); the weak subtropical all-parcel hint **vanishes** here (dt_core −0.02). Source-SST
anomaly of the two 2026 cases (°C above seasonal climatology / percentile among the 48):

| | dt_core | dt_central | dt_east |
|---|---|---|---|
| **March 2026** | +0.66 °C (**98th**) | +0.83 °C (**100th**) | +0.52 °C (83rd) |
| Late Feb 2026 | +0.39 °C (81st) | +0.49 °C (92nd) | +0.39 °C (75th) |

March sourced genuinely anomalous deep-tropical warmth — yet Late Feb was also warm-sourced, and the
48-episode SST→heating relation is flat: warm origin is a **passenger**, not the driver.

**Fig. 3 — ENSO pathway** (`enso_pathway_n48.png`, `.csv`; Niño 3.4 built from the same ERA5 SST).

![ENSO pathway: Nino 3.4 vs source SST, heating, and ridge duration](../enso_pathway_n48.png)

| quantity | value |
|---|---|
| March 2026 Niño 3.4 | **+0.19 °C (67th pct) — ENSO-neutral** |
| Niño 3.4 ↔ deep-tropical source SST | ρ = **+0.88** (p < 0.001) |
| Niño 3.4 ↔ heating (all-parcel / greatest-ascent) | ρ = −0.04 / −0.03 (n.s.) |
| Niño 3.4 ↔ ridge duration | ρ = **+0.35** (p = 0.015) |

ENSO modulates source SST and modestly predicts ridge *duration*, but **not heating** — and March set
its 19-day record while ENSO-neutral, i.e. its 98th–100th-pct deep-tropical warmth is an
**off-equatorial** anomaly beyond what ENSO explains.

**Fig. 4 — The mediation chain: SST acts on heating *through* the ascent fraction, not beyond it**
(`sst_frac_wcb_mediation_n48.png`, `.csv`). Three legs: (a) subtropical staging SST → frac_WCB; (b)
frac_WCB → heating; (c) SST → heating total, with the direct effect net of frac_WCB.

![Mediation: SST acts on heating through the ascent fraction](../sst_frac_wcb_mediation_n48.png)

| leg | relationship | ρ (or β) | p |
|---|---|---|---|
| **a** | subtropical central_deep SST → frac_WCB | +0.36 (ctrl +0.43) | 0.013 (0.003) |
| a | deep-tropical (0–15 °N) SST → frac_WCB | −0.07 to −0.18 | n.s. |
| **b** | frac_WCB → heating (all-parcel)†| **+0.84** | <0.001 |
| b | frac_WCB → heating (greatest-ascent) | −0.04 | 0.81 |
| **c** | central_deep SST → heating (total) | +0.25 | 0.09 |
| **c′** | central_deep SST → heating \| frac_WCB (direct) | **−0.11** | 0.46 |
| joint | heating ~ frac_WCB (β=+0.86) + SST (β=−0.06), R²=0.71 | — | SST n.s. |
| phys | origin dq → heating (net moisture loss) | −0.48 / −0.52 | ≤0.001 |

† partly a definitional identity — see *Caveat on leg b* below.

The pathway is real at population scale (a significant, b strong) but **does not drive March**: March's
anomalous warmth is deep-tropical (where leg a is null), and in the subtropical box that *does* gate
ascent March is **cold (12th pct)** yet lifts 92% of its inflow. Net of frac_WCB, SST contributes
nothing (c′ ≈ 0; joint β ≈ 0). Heating tracks *condensed water* (dq), one step downstream of SST — a
correct-sign correlate quantified in Fig. 5.

*Caveat on leg b, now resolved with a kinematic mediator.* `frac_WCB` is defined by the heating sign
(Δθ > 0 & Δq < 0), and the target `allseed_mean` is the mean of the same Δθ distribution, so the
+0.84 / R² = 0.71 is partly a sign-fraction↔mean identity, not an independent dynamics→heating link.
We can now replace it with a **kinematic ascent fraction `frac_asc`** (fraction of the inflow path
spent ascending by pressure, **independent of Δθ**), which is already available for all 48 historical
episodes in `kinematic_entry_n48_split.csv` — *contrary to our earlier statement that it needed a
re-integration*. With this clean mediator:

- **frac_asc → heating ρ = +0.32 (p = 0.03)**, weakening to +0.19 (n.s.) under peak+duration+month
  controls — i.e. the *genuine* non-circular dynamics→heating effect is **real but modest**, roughly a
  third of the definitional +0.84, and partly confounded with ridge duration/season. The clean mediator
  confirms ascent matters, at a far smaller effect size than the heating-defined fraction implied.
- **Critically, the SST→ascent link does *not* survive the clean mediator: central_deep SST → `frac_asc`
  ρ = +0.006 (p = 0.97)**, versus +0.36 for the heating-defined `frac_WCB`. So leg a (the one apparent
  ocean↔circulation link) was itself inflated by the heating-defined mediator — warmer SST raises the
  *heating-defined* fraction (more condensation crosses the Δθ>0 & Δq<0 threshold at fixed kinematic
  ascent), not the *kinematic* ascent fraction. This **strengthens the passenger conclusion**: SST does
  not force ascent at all. (March/Late Feb are absent from this historical file, so placing them on the
  clean mediator still needs the 2026 re-integration — the only part that does.)

**Fig. 5 — Per-parcel latent-heat closure *test*: Δθ vs −(L/c_p)·Δq** (`latent_closure_scatter_n48.png`;
all 1200 historical 400-hPa inflow parcels). The reviewer's thermodynamics, made quantitative.

![Per-parcel heating vs net-moisture-loss latent prediction](../latent_closure_scatter_n48.png)

| quantity | value |
|---|---|
| fit Δθ ~ −(L/c_p)·Δq (n = 1200) | slope **0.93**, r **0.61**, intercept **−2.3 K** (p < 1e-100) |
| March 2026 mean Δθ vs net-Δq prediction | **18.1 K vs 9.7 K** (Δq = −3.9 g/kg) → **+8.4 K, 1.87×** |
| Late Feb 2026 mean Δθ vs prediction | 1.3 K vs 6.0 K (barely ascends → net cooling wins) |

Heating follows a latent line with **near-unit slope** — the reviewer is right that ascending parcels
heat thermodynamically — but it is a **correlate, not a closure**, and the slope is *not uniquely
identified*. The exact per-parcel relation carries an Exner factor, Δθ = (θ/T)·(L/c_p)·(−Δq_cond), and
θ/T runs **1.13 (650 hPa) → 1.30 (400 hPa)**; our predictor sets θ/T ≡ 1, so the fitted 0.93 is the net
of three effects pulling oppositely — θ/T (pushes slope > 1), net-Δq under-counting gross condensation
(pushes > 1 at the high end), and radiative/mixing cooling (pushes < 1). So the −2.3 K intercept is
*consistent with* a radiative/mixing offset but cannot be cleanly attributed to it from this fit alone;
an Exner-corrected predictor (θ/T near the condensation level) would make the intercept interpretable.
Two things are nonetheless robust and sign-unambiguous: (i) net Δq **under-counts gross condensation in
the deep-ascent tail** — March sits ~8 K above the 1:1 line because a single end-to-end Δq cannot see
repeated condense–replenish–rainout; and (ii) that under-closure is a deep-ascent signature, consistent
with ascent — not moisture supply — as the control.

**Fig. 6 — The positive dynamical test (mostly null): upstream forcing → kinematic ascent → heating**
(`dynamical_forcing_ascent_n48.png`, `.csv`; n = 48). Top row: upstream predictors vs `frac_asc`;
bottom row: vs ridge heating. The honest cross-episode result — the forcing of the ascent is *not*
pinned down.

![Upstream dynamical forcing vs kinematic ascent and heating, 48 episodes](../dynamical_forcing_ascent_n48.png)

| predictor (episode-window anomaly) | → frac_asc | → heating |
|---|---|---|
| corridor 300 hPa divergence (QG forced-ascent) | +0.02 (n.s.) | +0.11 (n.s.) |
| upstream trough depth (Z300 min) | **−0.27 (p=0.07)** | +0.11 (n.s.) |
| deepest sub-20 °N trough latitude (n=19) | **−0.45 (p=0.05)** | −0.16 (n.s.) |
| jet-max u300 | +0.19 (n.s.) | +0.07 (n.s.) |
| anchor: frac_asc → heating | — | **+0.32 (p=0.03)** |

Only upstream **trough geometry** (depth, sub-20 °N latitude) shows even a *marginal* tie to the ascent
fraction (deeper / more-equatorward → more ascent), the direct divergence diagnostic is null, and
**nothing predicts heating directly**. March is a **98th-pct corridor-divergence** outlier (forced
ascent in the case) but **median** on trough depth (40th) and jet (38th). So "dynamically forced" holds
for March individually but is **not demonstrated as the cross-episode control** — consistent with these
fixed-box upstream metrics sharing the corridor/timing mismatch that limits the Eulerian SST test. The
ascent is the **leading (but modest, +0.19 n.s. under controls) surviving correlate**; the forcing of
that ascent is resolved further by the composite (Fig. 7) and the Lagrangian PV test (Fig. 8), which
recover the organized signal the scalar misses.

**Fig. 7 — High vs low ascent-fraction composite: the organized forcing the scalar misses**
(`frac_asc_dynamical_composite.png`; high n = 16 vs low n = 17 `frac_asc` terciles). Episode-window
Z300 / U300 / 300-hPa-PV anomalies; green = ridge box, magenta-dash = ascent corridor; stipple p < 0.10.

![High vs low frac_asc upstream Z300/jet/PV composite](../frac_asc_dynamical_composite.png)

Unlike the fixed-box scalar (Fig. 6), the composite difference (HIGH − LOW) is **coherent and
significant**: high-ascent episodes have an **upstream PV streamer/trough** (PV′ > 0, ~30–48 °N /
160–210 °E), a **strengthened subtropical jet** on its flank (~25–35 °N), and a **stronger downstream
ridge** (Z300 over the ridge box) — the amplified trough–ridge wave that lifts the inflow in its
warm-conveyor/jet-exit. The signal is spatially organized (not scattered), which is why a static-box
mean washes it out. **Field significance** (`frac_asc_composite_fieldsig.py`, 1000 reshuffles): the
significant area (27 % Z300, 24 % U300, 21 % PV) beats an episode-level random-split null (mean ~10 %)
at field-p = 0.035 / 0.050 / 0.024. But because the 48 episodes cluster in only 29 winters, we also ran
the **stricter winter-block null** (whole winters kept together). Under it, **only the PV streamer
survives — field-p = 0.032** — while Z300 (0.064) and U300 (0.085) fall to **non-significant**. So the
block-robust forcing evidence narrows to the **upstream PV streamer** (the dynamically primary field);
the ridge/jet structure is suggestive but not winter-block-significant. Remaining caveats: n = 16/17 and
a structural contrast, not a strong heating effect size.

**Fig. 8 — Lagrangian PV′ along the ascent: the outflow ridge, not the forcing**
(`lagrangian_pv_forcing_n48.png`, `.csv`; n = 48). 300-hPa PV′ (anomaly vs zonal-mean day-of-year
climatology) sampled along each parcel's in-domain ascent, vs `frac_asc` and heating.

![Lagrangian PV-prime along ascent vs ascent fraction and heating](../lagrangian_pv_forcing_n48.png)

| | ρ | p |
|---|---|---|
| PV′(ascent) → frac_asc | **−0.36** | 0.011 |
| PV′(ascent) → heating | **−0.55** | <0.001 |
| PV′ mean (all 48) | −0.47 PVU | all < +0.2 |

The correlations are significant, but **PV′ is uniformly negative** — parcels ascend *into* low-PV
ridge air. That is **diabatic PV destruction at the warm-conveyor outflow**: a *consequence/co-product
of the latent heating*, partly circular with the heating it is regressed on — **not upstream forcing**.
Read correctly, Fig. 8 confirms the WCB→ridge-building structure (more-heating episodes build a stronger
low-PV ridge) but is **not** a forcing demonstration. The forcing is the *upstream* positive-PV
streamer of Fig. 7, spatially displaced from where these parcels sit.

*Forcing-side refinement (run; `lagrangian_pv_forcing_upstream.py`).* We sampled PV′ **upstream of each
parcel** (10°W, 15°W, and 12°W + 6°N) to try to isolate the trough forcing. It **does not recover a
forcing signal**: the correlation stays **negative at every offset** (PV′→heating −0.55 at-parcel →
−0.50 at 10°W → −0.38 at 15°W; PV′→frac_asc likewise). The mean PV′ *does* rise toward zero moving west
(−0.47 → −0.12), confirming the trough lies to the west — but a 10–15° parcel-relative offset still sits
inside the amplified ridge, because the Fig. 7 streamer is far upstream **and poleward** (160–210 °E,
30–48 °N) while the parcels ascend near 210–240 °E / 15–35 °N. And statistically the upstream value
carries **no independent information**: it is a smeared copy of the at-parcel outflow (corr = 0.70), and
partialling the at-parcel PV′ out of the 15°W value **kills the signal entirely** — w15 → frac_asc |
at-parcel = **−0.009** (p = 0.95), w15 → heating | at-parcel = **+0.006** (p = 0.97). Conclusion: the
forcing is **not recoverable as a parcel-local Lagrangian quantity** — it is a large-scale, displaced
feature that only the **Eulerian composite (Fig. 7) cleanly isolates**. An honest null for the
Lagrangian forcing metric.

**Fig. 9 — Origin moist static energy (θ_e) vs ridge warmth: the premise holds but the ceiling leaks**
(`origin_thetae_clean_test_n48.png`, `.csv`; n = 48 + the 2 2026 cases). The 2026-12-24 follow-up test.
Left (A): origin latitude vs absolute origin θ_e — the reviewer's premise (low latitude → higher MSE,
aloft included), ρ = −0.45. Right (B): origin θ_e vs the moist-entropy change Δθ_e en route — the
compensation (ρ = −0.70) that makes the ceiling leak; March (star) gains θ_e from a median origin,
Late Feb (diamond) loses it from the highest origin.

![Origin theta_e premise and ceiling-leak](../origin_thetae_clean_test_n48.png)

| test (n = 48 historical; Spearman ρ) | ρ | p | reading |
|---|---|---|---|
| origin latitude → origin θ_e | **−0.45** | 0.001 | premise HOLDS (low-lat → high MSE, aloft) |
| origin θ_e → θ_400 (direct) | +0.59 | <0.001 | **circular** (origin θ_e ≈ θ_400 − Δθ_e); not evidence |
| origin θ_e → Δθ_e en route | **−0.70** | <0.001 | ceiling LEAKS (strong compensation) |
| origin θ_e → peak_sanom (independent ridge metric) | **+0.14** | 0.36 | **clean null** — non-circular; reviewer's consequence fails |
| Δθ (increment) → θ_400 | +0.18 | 0.23 | increment does not set ridge warmth |
| frac_asc → θ_400 | −0.29 | 0.04 | weak, *negative* |
| origin latitude → θ_400 | −0.25 | 0.09 | weak |

2026 clean (path-cache, non-circular): March origin θ_e **322.1 K** → ridge θ_400 **327.0 K** (Δθ_e
**+7.5 K**); Late Feb origin θ_e **330.7 K** → ridge θ_400 **323.9 K** (Δθ_e **−5.0 K**). The warmer
ridge had the lower origin θ_e. Reconstruction validated: it reproduces these path-cache origin θ_e
values to the decimal.
