# Reviewer response — SST at trajectory origin, diabatic heating, and the ">26 °C" claim

**Date:** 2026-12-22
**Thread:** Hypothesis 2 (March 2026 deep-tropical inflow / moisture-source SST)
**Notebooks & scripts referenced:**
- `notebooks/CA_ridging_persistence_sst_moisture_source.ipynb` (§3–§4 within-event SST test, §4.5 reviewer diagnostics, §6 point-by-point reply, §7 Eulerian closing test)
- `notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb` (§7 origin latitude, §10 cross-episode proxy test)
- `scripts/eulerian_source_sst.py` → `research_review/eulerian_source_sst_n48.{csv,png}`

**Every number below traces to a printed cell output or to the cached summaries**
`population_trajectory_summary_n48.csv` / `eulerian_source_sst_n48.csv`.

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
(`sst_moisture_source.ipynb` §4.5-B, March-20, per seed):

- **Spearman(ascent magnitude, net Δθ) = +0.91** (n = 38 seeds; the seeds are non-independent, so
  treat the p-value as a large-effect indicator, not literal), net Δθ spanning **−17.2 to +29.7 K**;
- at population scale the latent-heat closure holds: **Spearman(dq, Δθ) = −0.59** over all 1200
  historical 400-hPa parcels (§10) — more condensation, more heating.

Deep ascenders heat strongly; parcels that start aloft and barely ascend heat little or cool. The
Δθ spread across parcels is set by **ascent**, not by origin SST. We note that this closure *confirms*
the thermodynamics but does **not** by itself distinguish March — it is near-tautological for any
diabatically-heated ascent. The discriminating evidence is in point 3.

### 3. "A relationship between origin SST (greatest-ascent parcels) and heating across the 48 episodes" — now tested with actual SST

This is the stronger test, and we have now run it two ways.

**(a) Within-episode (March-20), actual sampled SST** (`sst_moisture_source.ipynb` §4, coverage gap
closed to −5 °N, n = 23 of 23 usable seeds): correlating pre-ascent low-level SST against the
quadrant-matched ascent warming is a **clean null** — `dtheta_warm` raw ρ = +0.14 (p = 0.51),
partialled on `min_lat` ρ = −0.25 (p = 0.25); the two moisture outcomes likewise null
(`dq_pre_total` −0.21/−0.07; `dq_total` −0.13/+0.14).

**(b) Cross-episode, all 48 ridge episodes.** Our earlier version (§10) answered this with a `min_lat`
(deepest-latitude) **proxy**, because the trajectory integrator never saved SST. The reviewer is right
that a latitude proxy cannot see the interannual warm-water signal at fixed latitude, so we have now
**closed that gap with actual ERA5 SST** (`scripts/eulerian_source_sst.py`, §7): for each episode, the
detrended SST anomaly over the subtropical moisture-source region (three fixed source boxes plus an
IVT-weighted footprint) vs 400-hPa inflow heating.

- **For the greatest-ascent (WCB-like) parcels you specified, source-region SST does not predict
  heating:** **|ρ| < 0.1** across the three fixed subtropical boxes (all p > 0.6), and
  **+0.15 to +0.19** detrended (+0.23 in the trend-in flavour) for the IVT-weighted footprint (not
  significant). This reproduces, with real SST, the proxy null (§10: ρ = −0.18, p = 0.22) — using
  actual SST does not rescue the hypothesis on the conditioned metric.
- **Scope note — deep-tropical vs subtropical SST.** This cross-episode test necessarily samples
  *subtropical-corridor* SST: the historical SST files floor at 15 °N and no pre-1990 deep-tropical
  SST climatology exists. The greatest-ascent parcels' low-level moisture legs, by contrast, are
  largely *deep-tropical* (66% of March's p > 700 hPa steps are south of 15 °N). So the deep-tropical
  **origin** SST you asked about is the one tested *within-episode* in (a) above — where coverage is
  extended to −5 °N (n = 23) and the result is still a clean null — while only the *cross-episode*
  leg falls back to the subtropical proxy. Both return null/unremarkable, and the Late Feb
  counterexample sources *deeper* (warmer by geography) yet has near-median subtropical SST with the
  highest heating; we are not substituting a subtropical box for the deep-tropical question.
- **One honest qualification in your favour.** An *all-parcel-mean* heating metric does show a weak
  positive relationship — ρ = **+0.25 (p = 0.09)** detrended (primary box), reaching nominal
  significance only in the trend-in (raw) flavour (**+0.29, p = 0.046**). It does **not** robustly
  survive controls for ridge strength / duration / season (partial-r p = 0.05–0.18), it is one
  nominally-significant cell among ~27 correlations, and it flips sign under the more physical
  IVT-weighted footprint. So there is a *hint* — consistent with your thermodynamics, warmer source
  water associated with somewhat more mean warming across the whole inflow — but it acts on the
  breadth of warming across all parcels, not on the intensity of the strongest ascent, and it is too
  weak and definition-sensitive to call a result.
- **It does not explain March.** March 2026's source-region SST is **unremarkable (+0.23 °C, 79th
  percentile)**, not an extreme. And the decisive counterexample survives with actual SST:
  **Late Feb 2026 has near-median source SST (+0.04 °C, 60th percentile) yet the highest inflow
  heating of the 2026 cases** — and separately sources *deeper* than March (min_lat ≈ 5.5–7.3 °N vs
  11 °N) while barely heating. Warmer/deeper source water is neither necessary nor discriminating.

March's heating instead comes from **near-universal deep ascent** (frac_WCB ≈ 0.92, vs ≈ 0.36 for
Late Feb), i.e. the fraction of the inflow that undergoes precipitating ascent — not a warm origin.

### 4. "Most trajectories arise from SST > 26 °C — I doubt that is true of many cases"

Your doubt is well-founded (`sst_moisture_source.ipynb` §4.5-C). For March-20 specifically — the warm,
deep extreme — SST at each seed's lowest-altitude step has median 27.4 °C, with **> 26 °C in 24 of 35
valid seeds (0.69)**; but even here the biggest ascenders are **not** the warmest (among the 10
greatest-ascent seeds, only 0.50 exceed 26 °C). The block is descriptive: SST is sampled wherever the
parcel is deepest-tropical, where SST ≈ 27 °C by geography, so "> 26 °C" largely restates "these
parcels go deep-tropical." **Across the population it does not generalise** — March's mean origin
latitude (11.0 °N) is deeper than 47 of 48 historical episodes, so a > 26 °C origin is a property of
this one warm case, not of the 48.

---

## Net

The thermodynamics you invoke is confirmed (heating ∝ ascent/condensation), and we have now tested
origin SST with **actual SST rather than a latitude proxy**, both within March-20 and across all 48
episodes. On the greatest-ascent parcels you specified it is a null; the only positive signal is a
weak, non-robust, trend-dependent hint in the *all-parcel-mean* heating that does not survive controls
and does not distinguish March. March's own source SST is unremarkable, and the one 2026 case that
sources warmer/deeper (Late Feb) produces none of the warming. We therefore read source-region SST as
a **passenger / at most a minor modulator** of the March-2026 inflow heating, with the heating
controlled by deep ascent. The one remaining untested avenue is the interannual ENSO pathway, which we
flag as out of current scope.

**Figure:** `research_review/eulerian_source_sst_n48.png` (left: greatest-ascent parcels, ρ = −0.02;
right: all-parcel mean, ρ = +0.25, with March and Late Feb marked).
