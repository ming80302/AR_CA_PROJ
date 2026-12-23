# Reviewer response — SST at trajectory origin, diabatic heating, and the ">26 °C" claim

**Date:** 2026-12-22
**Thread:** Hypothesis 2 (March 2026 deep-tropical inflow / moisture-source SST)
**Notebooks & scripts referenced:**
- `notebooks/CA_ridging_persistence_sst_moisture_source.ipynb` (§3–§4 within-event SST test, §4.5 reviewer diagnostics, §6 point-by-point reply, §7 subtropical Eulerian closing test, §8 deep-tropical origin test, §9 ENSO pathway)
- `notebooks/CA_ridging_persistence_population_trajectory_ensemble.ipynb` (§7 origin latitude, §10 cross-episode proxy test)
- `scripts/eulerian_source_sst.py` → `research_review/eulerian_source_sst_n48.{csv,png}` (subtropical staging SST)
- `scripts/eulerian_source_sst_deeptropical.py` → `research_review/eulerian_source_sst_deeptropical_n48.{csv,png}` (deep-tropical 0–15 °N origin SST; `scripts/get_sst_south_ext.py` fetches the −5..16 °N ERA5 SST band)
- `scripts/enso_pathway.py` → `research_review/enso_pathway_n48.{csv,png}` (ERA5-derived Niño 3.4)

**Every number below traces to a printed cell output or to the cached summaries**
`population_trajectory_summary_n48.csv` / `eulerian_source_sst_n48.csv` /
`eulerian_source_sst_deeptropical_n48.csv` / `enso_pathway_n48.csv`.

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

**(b) Cross-episode, all 48 ridge episodes — now tested two ways with actual SST.** Our earlier
version (§10) used a `min_lat` (deepest-latitude) **proxy**, because the integrator never saved SST;
you are right that a latitude proxy cannot see the interannual warm-water signal. We have since run
the test with actual ERA5 SST over fixed source footprints — first for the **subtropical staging
region** (`eulerian_source_sst.py`, §7), and then, after fetching the ERA5 SST band south to −5 °N
for all 36 years, for the **deep-tropical origin region (0–15 °N)** you actually asked about
(`eulerian_source_sst_deeptropical.py`, §8).

- **Subtropical staging SST — null for the greatest-ascent parcels.** **|ρ| < 0.1** across three
  fixed boxes (all p > 0.6); **+0.15 to +0.19** (IVT-weighted; +0.23 trend-in), none significant;
  reproducing the proxy null (§10: ρ = −0.18) with real SST. An *all-parcel-mean* metric shows one
  weak, non-robust positive cell (ρ = +0.25, p = 0.09; significant only trend-in; fails
  ridge-strength/season controls; 1 of ~27 correlations; flips sign under the IVT footprint) — a hint
  consistent with your thermodynamics, not a result.
- **Deep-tropical origin SST (your exact question) — a cleaner null.** Over the 0–15 °N band where the
  greatest-ascent parcels' low-level legs actually sit (66% of March's p > 700 hPa steps are south of
  15 °N), SST does **not** predict heating on any metric: greatest-ascent ρ = +0.05 to +0.15 (all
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
  vs 0.92). Either way, warm source water does not buy the warming.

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
this one warm case, not of the 48. And consistent with (b), March's deep-tropical source was not
merely > 26 °C by geography but **anomalously warm for the season** (98th–100th percentile of the 48) —
a genuine feature of this case, which (b) nonetheless shows did not drive the heating.

---

## Net

The thermodynamics you invoke is confirmed (heating ∝ ascent/condensation), and we have now tested
origin SST with **actual SST rather than a latitude proxy** — within March-20, and across all 48
episodes for *both* the subtropical staging region and the **deep-tropical (0–15 °N) origin region you
asked about**. On the greatest-ascent parcels you specified it is a null in every case; the only
positive signal — a weak, non-robust all-parcel hint in the subtropical test — **vanishes** when the
actual deep-tropical origin SST is used. We concede the premise where it holds: **March did source
anomalously warm deep-tropical water (98th–100th pct)** — your ">26 °C" intuition is correct for this
case. But it is **non-causal**: the 48-episode relationship is flat, and Late Feb 2026 is also
warm-sourced yet its ridge barely warms. We therefore read origin SST as a **passenger** of the
March-2026 inflow heating, with the heating controlled by the *fraction* of inflow that undergoes deep
ascent (frac_WCB 0.92 vs 0.36). We also tested the interannual **ENSO** pathway and closed it: March
2026 was **ENSO-neutral**, so its warm deep-tropical source is an off-equatorial anomaly, not El Niño;
ENSO does not predict the heating (ρ ≈ −0.03), though it modestly predicts ridge *duration* (ρ = +0.35)
— a teleconnection March defied by setting its record while neutral. No ocean avenue — subtropical,
deep-tropical, or ENSO — makes origin SST a driver of the heating.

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

Greatest-ascent: null everywhere (all p > 0.3). The only positive is the weak all-parcel hint
(+0.25, not significant, fails ridge-strength/season controls). March's subtropical SST = **79th pct**.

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
