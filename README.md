# AR/CA snowpack-heatwave project

**Status: ongoing, exploratory work.** Methodology, parameter choices, and even
headline event counts have changed multiple times as stress-testing has turned up
issues (see `proj_note.ipynb`); treat anything here as current best understanding,
not a finished result.

Use ERA5 to identify late-season heat waves over the West Coast: periods marked by
both a pronounced atmospheric anomaly -- high-amplitude ridging or a blocking
anticyclone -- and high temperatures in the lower troposphere, occurring late enough
in the winter that there isn't much chance to make up the resulting snow loss before
the full onset of spring. Find all such ridging/blocking-and-warm periods, find
periods of unusually rapid snow decrease, and explore the relationship between them.

Two halves of one question, covered by two notebook families that share a data period
(water years 1990-2025 fit, 2026 held out and scored out-of-sample) and a common
analysis pattern (detrended calendar-day climatology, gap-tolerant multi-day
persistence rule, bootstrap CIs).

**A third thread, opened after March 2026 set records on both sides of that
question simultaneously:** *why* do some ridging episodes persist far longer than
others? The detection/matching work above treats every heat-wave event the same way
regardless of duration; the March 2026 episode (19 days, vs. 7-9 days for its three
WY2026 predecessors) motivated pulling upstream Pacific-basin fields and comparing
them against the companion synoptic analyses this project is built on (see
`## Mechanism` below and `## Related literature`).

See `proj_note.ipynb` for the running, dated log of decisions, findings, and
follow-ups -- it's the most detailed record of *why* things are the way they are.
This README is an orientation map, not a substitute for it.

## Methodological caveats from a fresh-eyes review (2026-11-26)

A peer-review pass separate from the code-correctness audits documented throughout
this file -- not "is the code right" but "is the statistics and physical reasoning
sound." Below are the new, confirmed concerns; most of the project's own extensive
self-correction (box-placement knife-edges, Bonferroni discipline, detrending choices)
was already caught by this project itself and isn't repeated here.

**The single biggest gap: a project-level multiple-hypothesis problem that no
per-notebook Bonferroni bar can fix.** The mechanism thread alone has now tested
roughly a dozen hypotheses -- upstream jet speed/structure, WAF convergence, phase
speed, QRA, trough latitude, DT-theta, DT-pressure, land-atmosphere feedback,
antecedent snowpack, stratosphere coupling, MJO phase, Kona-low/back-trajectory,
compound conjunction -- against the same single March 2026 case. Each notebook
diligently corrects for its own internal tests, but nothing corrects for picking one
"winning" predictor (`dt_press_early_slope`) out of roughly ten independently tested
mechanisms, which is close to the false-positive rate expected from that many
independent 0.05-level tests. Read every surviving lead in the mechanism thread --
including the gap-trough-depth and DT-pressure leads below -- with this in mind: they
are the most promising *candidates*, not confirmed findings elevated above chance by
the number of alternatives tried. Two concrete instances: the whole-field phase-speed
"slowdown"/"gaps propagate faster" result (`CA_2026_dynamic_tropopause_diagnosis.ipynb`,
`CA_ridging_persistence_season_hovmoller.ipynb`) is fit on windows as short as ~19
strongly autocorrelated daily values -- exactly the regime where a short, smooth
series produces spuriously sharp optima. **[Fixed 2026-11-26]** Both notebooks now
carry a circular-shift permutation null (exhaustive non-adjacent day-pairing), and the
result is worse than this paragraph originally warned: `dt_diagnosis.ipynb`'s single
March case is MARGINAL (p=0.12, not comfortably clear), and `season_hovmoller.ipynb`'s
population-level claim does not survive at all -- **0 of 17 fit-period historical gaps
individually clear their own null**, and 3 of 4 WY2026 episodes / 2 of 3 WY2026 gaps
don't either. The "gap speed predicts duration" lead (rho=-0.47) is downgraded from
fragile-but-real to a methodological artifact candidate; see each notebook's own
conclusion for the full breakdown. And the WAF convergence test's
(`CA_2026_wave_activity_flux.ipynb`) "basic state" is the Jan-Apr 2026 mean, which
itself contains all four 2026 episodes including all 19 March days -- mechanically
damping the measured anomaly for the one episode the notebook was built to test, a
plausible reason that specific result came back null. **[Checked 2026-11-26]** A
leave-episode-out basic state (excluding each episode's own days from its baseline)
confirms this is not the deciding factor here: March's convergence moves by ~19% once
its own circularity is removed, but not enough to change its rank among the four
episodes (still 3rd of 4) or the notebook's "no stable ranking emerges" conclusion --
the basic-state circularity is a real, named concern but not what's driving this
particular null result.

**Collinearity in the drivers/SST threads cuts toward the bar being too strict, not
too lenient.** `CA_ridging_persistence_drivers_upstream.ipynb` treats 5 predictors
sharing |rho| up to 0.89 as independent for its Bonferroni count; with that much shared
variance the effective number of tests is closer to 2-3, meaning T700's
`event_mean_jet_domain` predictor (p=0.0062, just missing the nominal-count bar) would
plausibly clear a bar correctly scaled to the real collinearity. The same pattern
recurs in `CA_ridging_persistence_sst_patterns.ipynb`'s 16-test bar over correlated
outcomes/boxes.

**Event independence is assumed, not checked, in several significance tests.** Events
cluster by year (e.g. 3 of 48 Z500 events alone in 2022) and some predictors (PDO,
ONI, regional SST) are tested contemporaneously with the episode rather than as true
precursors, re-opening the cause-vs-co-occurrence confound this project explicitly
designed its precursor-window convention to avoid elsewhere. Day-of-year Spearman
tests on snowmelt-timing notebooks (`CA_t2m_local_heatwave_vs_snowmelt.ipynb`,
`CA_snowmelt_intensity_vs_duration_test.ipynb`) have the same issue: multiple events
drawn from the same year share a seasonal background state and are not independent
draws, so reported p-values there are likely anticonservative. **[Checked 2026-11-26]**
Both notebooks now carry a year-clustered bootstrap CI (`lib.bootstrap_by_cluster`)
alongside the original event-level one for their headline match-rate/Spearman results --
the conclusions hold up (e.g. the 90th-pct `max_matched_duration` decline stays
significant, year-clustered 90% CI excludes zero), so the clustering concern doesn't
overturn anything here, but it was worth checking rather than assuming.

**Specific, notebook-level findings worth flagging (nearly all checked or implemented
2026-11-26; two genuinely remain open):**
- **[Fixed 2026-11-26]** `CA_t2m_local_heatwave_vs_snowmelt.ipynb`: the stated
  criterion for picking the headline 90th-pct/2-day threshold setting didn't actually
  select the grid cell closest to that criterion -- 90th-pct/3-day (7.6% footprint)
  is the real density match to Method A's 8%, not the 9.2%-footprint setting used as
  headline. Section 3/5 now state this plainly; the 2-day setting is kept as headline
  (it's independently the loosest setting in the cited literature range), but the
  "apples-to-apples on density" framing is retracted.
- **[Fixed 2026-11-26]** `CA_ridging_persistence_mjo_phase.ipynb`: added a
  circular-linear correlation test (Section 4b, `lib.circular_linear_corr`) using
  each event's continuous phase angle instead of 7-9 discrete bins. All four tests
  are null (R2=0.01-0.04, p=0.49-0.86); in particular the one nominal discrete-bin
  hit (Z500 precursor, p=0.020) does **not** replicate (p=0.492) -- further evidence
  it was a thin-bin artifact, not a genuine phase effect.
- **[Fixed 2026-11-26]** Two related reporting gaps in `CA_z500_t700_blocking_events_detrend_5day.ipynb`
  Section 7: the per-decade Kruskal-Wallis sweep (4 tests) now carries an explicit
  Bonferroni bar (one of the four, snowfall/T700, clears it: p=0.008 < 0.0125); and
  the one-sample Wilcoxon precip/snowfall tests now flag when every event falls on
  one side of the null (complete separation), noting the asymptotic p-value there
  reflects sample size/consistency, not a precise tail probability.
- **[Fixed 2026-11-26]** `CA_z500_t700_methodC_5daymean_std.ipynb` Section 9's
  percentile-based cross-check pooled raw, non-detrended values while the sigma-based
  comparison it's checked against uses the detrended basis; now both run on the same
  detrended series (`standardize_with_trend`'s `detrended_vals`). The "broadly agree"
  conclusion is unchanged, now on a consistent basis.
- `CA_ridging_persistence_trough_latitude.ipynb`: the newly-discovered March
  instability (flips between the 0th and 4th percentile depending on trough-finding
  band) looks structural -- two genuinely distinct troughs (29N and 65N) competing for
  one scalar metric -- not resolvable by a better-chosen band, which is this notebook's
  own stated next step.
- `CA_ridging_persistence_dt_pressure_early_slope.ipynb`: even after the window-
  contamination fix, the regression window length still varies mechanically with
  event duration (5 points for a 5-day event, 7 for longer ones), a second,
  un-discussed form of predictor/outcome coupling distinct from the fixed bug.
- **[Attempted 2026-11-26]** `CA_ridging_persistence_back_trajectory.ipynb`: all six
  trajectories share one fixed horizontal seed point, varying only time and level -- no
  check of sensitivity to the exact seed location, a standard back-trajectory caveat
  for a box-scale ridge. A seed-location sensitivity ensemble (east/west offsets around
  each seed) is now coded and committed but **could not be executed in this
  environment**: this notebook's data load alone (~27.5 GB, five variables held
  simultaneously) sits right at this session's ~30 GB memory ceiling, confirmed via a
  direct non-Jupyter rerun that hit a hard OOM kill during the data load itself, before
  reaching any new code. A real memory inefficiency was found and fixed along the way
  (an unnecessary float32-to-float32 copy), but it wasn't sufficient on its own. Left as
  a documented, unexecuted addition -- rerun on a machine with more available memory to
  get an actual answer.
- `CA_ridging_persistence_compound_conjunction.ipynb`: the permutation null shuffles
  each diagnostic independently across all events, which can't detect regime-level
  co-elevation among temporally adjacent episodes (this project's own
  `dt_pressure_evolution.ipynb` found Late Feb and March were two phases of one
  longer blocked regime) -- a necessary but not sufficient independence check.
- **[Checked 2026-11-26]** `CA_ridging_persistence_joint_season_significance.ipynb`:
  p_joint rises monotonically with block length (5->20 days) with no sign of
  convergence, and the record's own persistence/clustering scales exceed the largest
  block length tested -- the reported range's upper bound may still understate true
  rarity. Extended to L=25 and L=30: **still rising, still not converged**
  (0.000300 at L=25 -> 0.000555 at L=30, nearly doubling in the final step), widening
  the honest range to roughly 1-in-1,800 to 1-in-40,000 rather than the original
  1-in-4,000 to 1-in-40,000. The true asymptotic rate at block lengths long enough to
  capture this record's own ~120-day season-wide clustering is plausibly higher still
  (i.e. *less* rare) than even the L=30 estimate -- this is a genuinely weaker rarity
  claim than originally stated, not a resolved one.
- **[Checked 2026-11-26]** `CA_z500_t700_methodA_vs_methodB.ipynb`: fixed a
  self-contradiction (an early conclusion stated "no sustained >=2-sigma event under
  any reasonable definition," directly contradicted by a later section finding 13
  Z500 / 17 T700 such episodes under a 5-day running-mean definition) and added a
  caveat that this project's sigma-based rarity metric assumes near-Gaussian tails,
  which this notebook's own exceedance-rate check shows are measurably thinner at 2-3
  sigma than Gaussian predicts.
- **[Checked 2026-11-26]** `CA_z500_t700_blocking_events_mindur_comparison.ipynb`:
  added a duration-matched order-statistic null to test whether "longer events have
  higher peak_sanom" is a pure selection artifact. Partial answer: the real
  duration-vs-peak correlation (rho=0.32 Z500, 0.40 T700) exceeds the mean of 1000
  bootstrapped null correlations built from unconditional random-window draws (null
  mean rho=0.20/0.27), landing at the 93rd/94th percentile of that null -- a pure
  order-statistic process explains a substantial share of the relationship, but not
  all of it; read as "partly, but probably not entirely, an artifact," not a clean
  confirmation either way.
- **[Checked 2026-11-26]** `CA_snowmelt_events_detrend_5day.ipynb`: added a
  NETWORK_THRESH (20/30/40%) x WET_THRESH (40/50/60%) sensitivity sweep -- the event
  count is highly sensitive to NETWORK_THRESH (38-91 events, a 2.4x swing, more fragile
  than any other swept parameter in this notebook), but the headline "no significant
  dry-vs-wet difference" conclusion is robust everywhere in the 3x3 grid (p=0.31-1.00
  throughout). Also relabeled a face-validity check (flagging known-low-snow years) as
  illustrative rather than confirmatory, since it can't fail by construction.
- **[Checked 2026-11-26]** `CA_methodA_vs_methodC_match_permutation_test.ipynb`: added
  a year-structure-preserving permutation null (holds each event's real year fixed,
  only randomizes its day-of-year) alongside the original fully-reshuffled one, to
  isolate day-precision matching skill from a shared-anomalous-year confound. The
  confound is real but minor: it raises the null's chance baseline by only 3-7 points
  (~10-15% of the original excess-over-chance), leaving the "both methods clear chance
  overwhelmingly, Method C's excess is larger" conclusion intact.
- **[Checked 2026-11-26]** `CA_ridging_persistence_strat_polar.ipynb`: flagged 18 of 95
  events whose 45-day far-precursor window overlaps a different episode's own active
  span (a possible contamination of the precursor/contemporaneous distinction).
  Excluding them leaves the already-null result even flatter (full-sample p=0.26-0.94
  -> excluding contaminated events, p=0.58-0.98) -- no suppressed signal was hiding
  behind the overlap.
- **[Checked 2026-11-26]** `CA_ridging_persistence_background_state.ipynb`: added a
  30-day precursor-window (pre-onset) version of the PDO/ONI/MJO tests alongside the
  existing contemporaneous ones. PDO and ENSO survive the switch essentially unchanged
  (PDO: rho=0.463->0.431, still clears its Bonferroni bar; ENSO: rho=0.341->0.316,
  nominal either way) -- reassuring, not undermining: the relationship is already
  present in the ocean state before the ridge begins, which is what a genuine
  precursor effect (not mere contemporaneous co-occurrence) should look like.
- **[New finding, 2026-11-26]** `CA_ridging_persistence_quasi_resonance.ipynb`: checked
  whether wavenumber 6 -- this notebook's headline wavenumber for its box-free QRA
  test -- is actually a peak in the record-mean full-circle Z300 amplitude spectrum.
  **It is not:** the spectrum is dominated by planetary wavenumbers 1-3 and decays
  essentially monotonically through k=4-10; k=6 ranks 6th of 10, with no local bump.
  This doesn't overturn the notebook's box-free population-level test (which already
  checks k=4-8 for robustness), but it means the literature's k=6-8 convention is a
  theoretically-motivated prior, not something this record's own mean spectrum
  independently picks out.
- **[Fixed 2026-11-26]** The 1/36-season percentile-floor caveat (~2.8% resolution),
  already stated carefully in `CA_ridging_persistence_joint_season_significance.ipynb`,
  is now also added to the comparable season-level (`CA_ridging_persistence_qra_gap_trends.ipynb`,
  ~2.8% floor) and gap-level (`CA_ridging_persistence_season_hovmoller.ipynb`, n=17
  gaps, ~6% floor) percentile claims that previously lacked it.

None of these overturn a headline conclusion on their own -- the project's "nothing
here is confirmed, several things are suggestive" posture already accommodates most
of them -- but they sharpen *how much* weight each surviving lead can bear, especially
stacked against the project-level multiple-hypothesis point above. Three items remain
genuinely open rather than checked: `CA_ridging_persistence_trough_latitude.ipynb`'s
structural (not parametric) ambiguity, `CA_ridging_persistence_dt_pressure_early_slope.ipynb`'s
duration-coupled window length, and `CA_ridging_persistence_compound_conjunction.ipynb`'s
permutation-null blind spot -- each would need a genuine analysis-design decision, not
a mechanical check, to resolve. The back-trajectory seed point and the block-bootstrap
convergence question were both attempted above; the latter succeeded and weakened the
original rarity claim further, while the former remains unexecuted for environmental
(memory) reasons, not lack of trying.

**[Added 2026-11-27] A second, independent fresh-eyes pass -- this time explicitly reading
code and output cell-by-cell for every one of the project's 90 notebooks, not just the README's
own prose -- done deliberately without first reading the section above, then reconciled
against it afterward.** One real, consequential bug was found and fixed (not just documented):

- **[Fixed 2026-11-27] `CA_ridging_persistence_eulerian_pv_flux_budget.ipynb` had a
  south/north edge-indexing bug that invalidated its headline finding.** `lat` is descending
  in `upstream_pv_theta_2026.nc` (65N->15N), so the original `i_s, i_n = i_lat[0], i_lat[-1]`
  silently swapped the south/north edge-length and outward-sign conventions for every day of
  the budget. The notebook's claimed "clean sign reversal" of the PV-flux residual exactly at
  the warming corridor's end does not survive the fix -- the corrected residual stays negative
  throughout PRE/DURING/POST, only fading in magnitude. The notebook's own docstring also
  claimed two analytic validation cases that did not actually exist as code anywhere in the
  notebook; both are now genuinely present, including one specifically designed to discriminate
  the edge-swap bug that was actually found. The correction was propagated into
  `CA_ridging_persistence_two_stage_synthesis.ipynb` and this README's own entries for both
  notebooks, since the buggy reversal had been cited there as independent corroboration of the
  Stage 1/Stage 2 boundary. See both notebooks' own entries above for full numbers.

Two further items were found, checked directly against real computation rather than left as
untested worries, and confirmed **not** to affect any published conclusion:

- **A latent-but-harmless defect in the shared PV-sampling pattern.** The "valid" mask reused
  verbatim across `trajectory_pv_destruction.ipynb`, `march_vs_latefeb_pv_change.ipynb`,
  `pv_banded_comparison.ipynb`, `parcel_pv_pressure_histories.ipynb`, `diabatic_pv_tendency.ipynb`,
  and `march_diabatic_PV_trough_collapse.ipynb` checks pressure and time bounds but never
  latitude/longitude -- the PV field covers only 15-65N while the trajectory field covers
  -5-65N, so a parcel south of 15N while above 500 hPa would get silently clamped to the 15N
  boundary and sampled as if valid, rather than flagged NaN. Rather than leave this as a
  plausible-but-unchecked worry, the actual validated RK4 integrator was re-run directly on the
  real March 25-seed ensemble (the one every PV-destruction headline number in this project is
  built from) to check: **no trajectory's observable (p<=500 hPa) portion ever falls below
  16.5N**, across all 25 seeds. The defect is real and worth a defensive fix if a future
  ensemble seeds further south, but it has not corrupted any number currently published in this
  project.
- **An unaddressed, likely-minor leakage in the hazard model's cross-validation.**
  `CA_ridging_persistence_circulation_hazard.ipynb`'s (and
  `CA_ridging_persistence_hazard_reversal_concentration.ipynb`'s, which reuses the same
  construction) leave-one-season-out validation refits the logistic regression per fold but
  not the underlying 36-year Z500/T700/DT-pressure standardization climatology -- the
  climatology is built once on the full fit-period record. This is a genuine, not-previously-
  flagged form of leakage, though likely small in practice (removing one season is ~1/36 of the
  weight behind a smoothed 5-day-window climatology); it has not been empirically tested by
  refitting the climatology per fold, and is recorded here as an open item rather than resolved.

**Reconciling against the first pass (above): no overlap, no contradiction.** The two passes
found disjoint sets of issues -- the first pass's items were mostly statistical-design concerns
(multiple-hypothesis correction, collinearity, event independence) surfaced by reasoning about
each notebook's test design; this second pass's items were mostly code-level (an indexing bug,
a missing bounds check, an unrefit climatology) surfaced by reading implementations line-by-line
and, where a concern was concrete enough to check, re-running real computation rather than
reasoning about it in the abstract. Every other notebook in the project -- the large majority --
was read in full and found to already carry its own honest "[Fixed ...]" record for the kind of
issue this pass was looking for, each independently spot-verified against the actual code rather
than taken on faith from its own markdown claim.

## Atmospheric side: Z500 ridging / T700 warm-spell detection

- **`CA_z500_t700_blocking_events_detrend_5day.ipynb`** -- the headline notebook.
  Box-mean Z500/T700 over California, Jan-Apr, standardized against a detrended
  +/-5-day pooled calendar-day climatology (fit on 1990-2025, 2026 held out), events =
  >=5 consecutive days at/above 1/2/3 sigma.
- **`CA_z500_t700_blocking_events_detrend_3day.ipynb`** /
  **`CA_z500_t700_blocking_events_mindur_comparison.ipynb`** -- `MIN_DURATION`
  sensitivity (3-day vs. 5-day persistence threshold).
- **`CA_z500_t700_methodA_vs_methodB.ipynb`** -- average-then-standardize vs.
  standardize-then-average, tests whether per-point variability differences change
  which events get flagged.
- **`CA_z500_t700_methodC_5daymean_std.ipynb`** -- alternative event definition using
  the standard deviation of the distribution of 5-day means, instead of the
  consecutive-day persistence rule, as a robustness check on the headline method.

## Snow side: Sierra Nevada rapid snowmelt/sublimation detection

- **`CA_snowmelt_events_detrend_5day.ipynb`** -- the headline companion notebook.
  Combined SNOTEL + MSNT + CDEC daily SWE network (404 stations, 150 daily-reporting
  -- revised 2026-11-01, see station-count note below) over the Sierra box.
  Per-station decline metric: `min(SWE over a 3-day window) -
  SWE at window start` (min-in-window, `WINDOW=3` -- adopted after stress-testing;
  see `proj_note.ipynb`), standardized per calendar day, network event = >=30% of
  reporting stations simultaneously >=1 SD below normal for >=5 gap-tolerant days.
  Includes face validity, elevation-representativeness, heat-wave match-rate,
  dry/wet rain-on-snow classification (with a station-precipitation cross-check on
  the ERA5-based call), recovery analysis, and a 2026 out-of-sample score.
  **Data-quality note (2026-10-31):** the station precipitation cross-check's CDEC
  feed has a real, only partially correctable issue -- see `get_station_precip_box.py`
  -- where some stations' raw telemetry "pegs" at suspiciously round values (e.g.
  exactly 5.0 in recurs 76 times across unrelated stations/dates); a plausibility
  filter now removes the most extreme corruption (values up to several meters/day),
  but subtler round-value artifacts remain undistinguishable from genuine extremes.
  Section 5c's cross-check numbers were revised accordingly (Spearman rho 0.44, not
  the earlier ~0.5; 3 of 45 "dry" events now show a reverse disagreement against
  station gauges, not zero) -- see the notebook's own Section 5c conclusion for the
  full caveat. (Superseded again below -- see the 2026-11-05 note.)
  **Station-count note (2026-11-01):** `get_snotel_box.py`/`get_msnt_box.py` were
  fetching AWDB with `activeOnly=true`, and `get_cdec_box.py` with CDEC's equivalent
  active-station filter -- both silently drop stations decommissioned before today
  even if they have real data inside this project's 1990-2026 study window (verified
  live: 5 of 72 in-box MSNT stations and 92 of 367 in-box CDEC stations were being
  dropped this way). Fixed to filter by date-range overlap with the study period
  instead of current active status; the combined network grew from 312 to **404
  stations** (150 daily-reporting, up from 147: 36 SNTL + 72 MSNT, up from 67 + 296
  CDEC, up from 209). All headline numbers in this README and the snowmelt notebooks
  below have been recomputed against the corrected, larger network.
  **Disagreement case-study linkage (2026-11-02):** the 6 ERA5/station precip
  disagreements from Section 5c were checked against this notebook's own named case
  studies (the 1997 flood, Apr 2012) -- neither overlaps; the disagreements are 6
  different, previously undiscussed events. Per-station (not just network-mean)
  breakdown shows the two "ERA5-wet" disagreements (1991-02-21/27, 2016-04-03/08) are
  spatially coherent across the network (42/44 and 27/35 stations agree it was dry,
  station medians 5%/0%) -- genuine ERA5 overestimates, the strongest relabeling
  candidates in the record. The four "ERA5-dry" disagreements split: two
  (1992-04-26/05-01, 1994-04-14/22) look like spatial mismatch (a wet minority of
  stations skews the network mean while the station median stays dry); 1996-04-26/
  05-03 (the most extreme case, 0.2% vs. 240%) is a genuinely patchy storm (16/44
  stations wet, 20/44 near zero) that ERA5's grid simply didn't resolve; 2000-05-22/30
  is the cleanest reverse-relabeling candidate (15/27 stations and the station median
  itself both wet). Net effect on the 45/13 dry/wet split is at most 46/12 of 58 --
  too small to disturb the already-null T700/Z500 match-rate result (Fisher p=1.00),
  so not rerun quantitatively.
  **Superseded, 2026-11-05 (code-review bug fix):** the 2026-11-04 code-review pass
  (commit `61e682a`) fixed a `get_station_precip_box.py` bug where a multi-day CDEC
  telemetry outage silently collapsed into one misattributed, inflated
  accumulated-precip day instead of being dropped -- but the fix hadn't yet been
  propagated into this section's underlying data file. Re-fetched and reran: the
  aggregate cross-check got *stronger*, not weaker (Spearman rho 0.473 -> **0.549**,
  p 0.00018 -> **0.00001**; Mann-Whitney p 0.000103 -> **0.000071**), and the
  disagreement count dropped from 6 to **4**. Most notably, the single most dramatic
  disagreement reported above -- 1996-04-26/05-03, "0.2% of normal vs. 240% at the
  gauges" -- turns out to have been entirely an artifact of this bug and is no longer
  a disagreement at all once the data is corrected; 1992-04-26/05-01 and
  1994-04-14/22 likewise drop out. The two genuine "ERA5-wet" overestimates
  (1991-02-21/27, 2016-04-03/08) are unchanged, within noise (41/44 and 27/35
  stations still agree it was dry). 2000-05-22/30 remains the cleanest
  reverse-relabeling candidate, unchanged (15/27 stations and the station median
  both wet). One new disagreement appears, 2023-04-27/05-01 -- patchy rather than a
  clean relabeling candidate (9 of 36 stations wet, led by one extreme outlier at
  1218% of normal, but the median station (15%) stays dry). Net effect on the dry/wet
  split is unchanged (still 46/12 of 58 under the same three clear-cut relabeling
  candidates), so the already-null T700/Z500 match-rate result is unaffected. See
  the notebook's own Section 5c conclusions for the full, corrected breakdown.
- **`CA_snowmelt_methodC_5daymean_std.ipynb`** -- snow-side analog of the atmospheric
  Method C notebook, same 5-day-mean-std event definition applied to the network
  decline fraction, as a robustness check. **Numbers revised (2026-10-31):** its
  climatology/trend fit wasn't actually restricted to the 1990-2025 fit years the way
  the per-station layer above it was, letting WY2026 leak into the "frozen" baseline
  despite the notebook's own `YEARS` comment saying it was excluded (`ca_blocking_lib.py`
  bugfix, see commit history). Correcting that moved the headline Method C counts from
  122/56/26 to **127/64/31** (1/2/3 sigma) and the "5-day-mean narrower than daily"
  bootstrap result from 17.6% to **19.2%** (90% CI [17.9%, 20.7%]); the real-Method-A
  match rate against Method C also shifted from 55/58 (95%) to 57/58 (98%). All
  qualitative conclusions are unchanged -- Method C is still a ~5x looser event-counting
  method than its matched control and still not defensible as a sigma-based ranking
  method -- only the specific numbers moved.
  **Numbers revised again (2026-11-01):** the station-count fix above (312->404
  stations) moved the Method C counts from 127/64/31 to **129/62/29** (1/2/3 sigma)
  and the bootstrap-narrower result from 19.2% to **19.3%** (90% CI [18.0%, 20.7%]);
  the real-Method-A match rate against Method C stayed at 57/58 (98%). Again, no
  qualitative conclusion changed.
- **`CA_methodA_vs_methodC_match_permutation_test.ipynb`** -- standalone permutation/
  null test asking whether Method C's much higher heat-wave match rate (93% vs. Method
  A's 61%) is mostly base-rate inflation from its larger event list, or genuine excess
  detection. Self-contained: reads only the event CSVs the two notebooks above already
  export.
- **`CA_snowmelt_april_vs_janmar_match_test.ipynb`** -- *motivation:* a fresh-eyes
  climate-scientist review was asked to sanity-check a proposed storyline ("apart from
  a few atmospheric rivers, Z500/T700 indicates melt events well, and perhaps better
  later in the season") against the project's own numbers -- the raw month-by-month
  match rate instead showed it peaking in March and dropping sharply in April, the
  single most common onset month (59% of the Jan-Apr sample), the opposite of the
  proposed claim. This notebook puts a formal test behind that finding. Fisher exact +
  bootstrap CI confirm a real April drop for Z500 (p=0.0014) that survives
  (direction-wise) under Method C's heat-wave record too, though Method C's
  near-ceiling Jan-Mar match rate (100%) leaves little room to detect it there. Also
  tests whether unmatched April events are smaller/more routine (they aren't -- same
  size as matched ones, all magnitude comparisons indistinguishable). Discusses Guo and
  He (2026, see `## Related literature`) as a literature-backed explanation: reduced
  spring snowpack cold content may lower the physical bar for rapid melt, independent
  of whether a synoptic heat wave is detected. **Status: finished** -- executed clean,
  fresh-eyes-reviewed against both reference papers, one minor citation imprecision
  (paper says persistence is longest in spring *and winter*, tied, not spring alone)
  fixed.
- **`CA_t2m_local_heatwave_vs_snowmelt.ipynb`** -- direct follow-up testing the Guo-and-He
  explanation above rather than just citing it: builds a local (Sierra-box T2M)
  quantile-exceedance heat-wave definition, swept across the general relative-threshold
  range Guo and He cite from the broader heatwave literature (90th/95th percentile x
  2-5 day minimum persistence), and matches it against the same melt events instead of
  the synoptic Z500/T700 record. Finds the April gap nearly disappears at the loosest
  (2-day) setting but reopens at longer required persistence -- refining the
  cold-content story into a *persistence-threshold* effect (April melt needs only a
  brief warm pulse, not a sustained one) rather than a simple local-vs-synoptic scale
  effect. **Status: finished, fresh-eyes-reviewed.** One attribution fix: the
  90th/95th-percentile, 2-5-day range is the general literature context Guo and He cite
  (Robinson 2001; Perkins and Alexander 2013) while reviewing common heatwave
  definitions, not a confirmed statement of their own specific method (deferred in the
  paper to a supporting-information file this project doesn't have) -- the notebook
  originally overstated that attribution in five places, now corrected.
  **Extension (2026-11-04): does required persistence decline continuously with
  day-of-year, not just step once in April?** A literal month-by-month version of this
  question isn't answerable -- the 41 Jan-Apr melt events split 0 (Jan) / 6 (Feb) / 11
  (Mar) / 24 (Apr), too thin (or empty) for a per-month sweep -- so this tests it with a
  per-event continuous metric instead: `max_matched_duration`, the longest sustained
  top-decile-warm run actually associated with each melt event. **Yes, at the headline
  (90th pct) threshold**: rho=-0.35 (p=0.0257, 90% bootstrap CI=[-0.57,-0.08], excludes
  zero) against day-of-year; weaker and not significant at 95th pct (rho=-0.25, p=0.119) --
  direction-consistent but threshold-dependent. A Feb/Mar/Apr descriptive cross-check
  (Jan excluded) shows medians stepping down in calendar order, not just differing:
  8.5 -> 5.0 -> 3.0 days (Kruskal-Wallis p=0.0278, n=6/11/24, Feb bin thin). Sharpens
  rather than just confirms the finding above: the persistence requirement eases
  gradually across Feb-Apr, consistent with cold content as a continuously-depleting
  quantity, rather than stepping down specifically at the April calendar boundary.
  Zero new fetch -- `t2m_sierra_<year>.nc` only covers Jan-Apr, so this doesn't reach the
  17 May-onset events in the full 58-event melt record (likely the gradient's tail end).
- **`CA_snowmelt_solar_dynamics_sweetspot.ipynb`** -- **[Superseding finding, 2026-12,
  Section 9k, read this first]** This notebook never loaded actual Z500/T700 data --
  "dynamics" throughout meant a local Sierra-box T2M exceedance (`peak_sanom`) reused
  from a sibling notebook. Checked directly against this project's own Z500/T700 ridge
  record: `peak_sanom` barely tracks the real ridge (rho=0.15-0.29, ns), while the
  "solar" variable (`ssrd_anom_at_episode`) tracks it strongly instead (rho up to 0.83)
  -- physically expected, since ridge-driven subsidence both warms the column and
  suppresses cloud cover, one process with two readouts. (This decisive test runs on
  **n=25, not the headline n=30** -- Z500/T700 data only covers Jan-Apr, so the 5
  May candidates are excluded, making this the smallest-n test in the notebook.)
  Controlling for the *actual*
  ridge amplitude collapses the SSRD-vs-melt-triggering correlation from rho=0.30
  (day-of-year-controlled) to rho=-0.05 to +0.07 (p=0.76-0.83, both parametric and
  cluster-permutation) -- indistinguishable from zero. Every population-level "solar
  effect" result below is a real, carefully-validated statistical finding, but should be
  read as **"a radiative proxy for ridge strength predicts melt, net of calendar date,"
  not as independent evidence for the two-ingredient (dynamics + solar) mechanism the
  hypothesis proposes** -- this notebook's own data cannot distinguish that from one
  ingredient (ridge strength) appearing twice under two different names and measurement
  qualities. *motivation:* an externally-proposed
  hypothesis for the same Feb->Mar->Apr gradient above, but appealing to incoming solar
  radiation specifically rather than Guo and He's cold-content mechanism: "a prolonged
  March Z500/T700 anomaly may combine strong dynamical forcing over a long period and
  increased solar radiation to bring the snowpack to the melting point and beyond; April
  does not need such strong dynamics and February does not have sufficient incoming solar
  radiation" -- a sweet-spot hypothesis, but (unlike the already-rejected AR-ridging sweet
  spot above) not involving IVT. Uses the Sierra-box SSRD record fetched specifically to
  test it (`get_ssrd_sierra.py`). **Status: finished, eight rounds of testing (including
  a degrees-of-freedom correctness fix and its own follow-up recalibration, Sections
  9g-9g2, and two explicit month-stratified tests, Sections 9i-9j). Net result: a real, robust, population-level "sunshine helps
  trigger melt" effect, net of calendar date -- and the hypothesis's specific three-way
  "mechanism" claim (solar energy working differently in March than February or April)
  is now actively disconfirmed, though March's realized conditions remain descriptively
  distinctive for reasons not yet explained.**

  **Summary, in two parts:**

  **Part 1: the generic solar-energy effect holds up -- *as a statistical finding,
  superseded as a causal one by Section 9k above.*** Claim: beyond what calendar date
  alone explains, extra solar energy helps trigger melt -- a continuous, season-pooled
  effect. Every number below still reproduces; what changed is the interpretation --
  controlling for the *actual* Z500/T700 ridge instead of day-of-year collapses this
  to rho=-0.05/+0.07 (p=0.76-0.83, Section 9k.3), so read "insolation" below as "a
  radiative proxy for ridge strength," not an independent energy channel.
  - Section 8: matched episodes were measurably sunnier than their seasonal normal than
    unmatched ones (Mann-Whitney p=0.0076); dynamical intensity alone (`peak_sanom`) has
    no bearing on matching at all (p=0.76) -- insolation does the discriminating, not
    dynamics.
  - Section 9 (tercile heatmap): the lowest insolation tercile matched 0/10 episodes
    regardless of intensity -- though this specific figure is confounded with season
    (insolation is almost exactly day-of-year, Section 3) and isn't independent evidence
    on its own.
  - Section 9b (mean-rate sweep): cleared only 2 of 12 cells -- no figure, and not part of
    Fig. 2/Section 9h below (that panel is cumulative-energy only, Sections 9d/9f).
  - Sections 9d/9f (power-sweep heatmap, Section 9h): the real population-level evidence.
    Cumulative solar-energy anomaly (rate x episode duration) predicts melt-triggering in
    8 of 12 (day-of-year control) to 9 of 12 (day-of-year + duration control) catalog
    settings, every significant cell cluster-robust (year-clustered CI excludes zero).
    These 8-9 cells come from three 12-cell sensitivity sweeps (36 comparisons total) run
    without a multiple-comparisons correction -- by this project's own convention, treated
    as robustness checks on one pre-registered hypothesis, not independent discovery
    tests. The project's own single fixed test (P90 intensity, 5-day duration, n=30) does
    not itself clear p<0.05 under any formulation (p=0.07-0.10) -- the sweep is what shows
    the effect is real, not a substitute for the headline cell clearing significance on
    its own.
  - Section 9e: the obvious confound -- longer episodes just overlapping melt windows
    more often -- is ruled out directly (`duration_days` alone: rho=0.024, p=0.898).

  **Part 2: the specific March-only mechanism is disconfirmed -- but the March-specific
  pattern in the data is not, and remains unexplained.**
  - Sections 9i/9j: the outcome is a monotonic plateau, not a March-only hump, and the
    interaction model -- once actually estimable (Section 9j, P75/D3) -- finds no
    evidence solar energy's effect differs by month (likelihood-ratio p=0.604). That's
    what's disconfirmed: the claim that solar energy works differently in March.
  - Section 9i, separately: March's own five qualifying episodes (2002/04/07/15/17)
    really did sit on elevated solar anomalies relative to February's and April's
    (p=0.013), not explained by intensity or duration, and not driven by the 2026 case.
    That's a real feature of which episodes got selected into the catalog -- still
    sitting there, unexplained by anything in Section 9j. **Section 9k reframes this
    too:** since the "solar" variable tracks the real ridge strongly, March's hump may
    just mean March's five episodes had more amplified ridges, not a solar puzzle on
    top of a flat dynamical one -- still unconfirmed, now the leading candidate
    explanation pending the synoptic composite.

  The descriptive tercile-gate pattern (Section 9) remains the most visually striking
  result: splitting the candidate catalog into intensity x climatological-insolation
  terciles, the **lowest insolation tercile matched zero melt events (0/10) regardless
  of intensity**, while mid/high terciles matched 67-100% of the time. But climatological
  insolation is (Section 3) almost perfectly collinear with day-of-year (rho=0.9999), so
  this restates the project's already-confirmed seasonal decline in physical units, not
  independent evidence for solar forcing -- confirmed again on the full n=58 Jan-May
  record (Section 7: raw rho=-0.41, p=0.0013, year-clustered CI [-0.61,-0.17] excluding
  zero; day-of-year-partial rho=-0.15, p=0.26, year-clustered CI [-0.37,0.14] straddling
  zero).
  **The season-independent SSRD-anomaly chain (Sections 8c/9c/9e) is where the real
  signal lives.** On the n=30 headline candidate catalog (19 matched/11 unmatched),
  `peak_sanom` alone has no bivariate association with matching (MWU p=0.76) while
  `ssrd_anom_at_episode` does (MWU p=0.0076). Its day-of-year-partial correlation --
  mean rate rho=0.32, p=0.090; cumulative (`rate x duration_days`, operationalizing the
  hypothesis's own "over a long period" language) rho=0.32, p=0.095; duration-controlled
  too, rho=0.35, p=0.071 -- never itself clears p<0.05, but all three year-clustered 90%
  CIs now sit at [-0.05 to -0.06, 0.62-0.66], barely touching zero rather than
  comfortably straddling it the way the pre-extension version did (CI lower bound
  -0.25).
  **The population-level power sweeps are where this clears significance.** Across the
  12-cell (percentile x min-duration) grid: the mean-rate version (Section 9b) clears
  2/12 cells; the cumulative-energy version controlling day-of-year (Section 9d) clears
  **8/12** cells (P75/D3-D5, P80/D3-D4, P85/D3-D4, P90/D3); the same version additionally
  controlling for `duration_days` (Section 9f) clears **9/12** cells -- essentially
  unchanged by the duration control, since `duration_days` alone does not predict
  matching (rho=0.024, p=0.898) and barely correlates with `cumulative_ssrd_anom`
  (rho=0.021), ruling out the obvious duration-selection confound. Every significant
  cell in both sweeps clears a year-clustered 90% CI excluding zero.
  **[Section 9g, fixed 2026-12] A real degrees-of-freedom bug, confirmed and corrected.**
  Both partial-correlation helpers had inherited `scipy.stats.spearmanr`'s own
  `dof=n-2`, not accounting for the `k` covariates already consumed building the
  residuals being correlated (`k=1` for the single-covariate helper, `k=2` for the
  two-covariate one) -- a genuine, previously unflagged anti-conservative bias, confirmed
  by a null simulation (n=25, 5000 draws: empirical false-positive rate ~5.6-6.1% at
  nominal p=0.05 and ~11-12% at nominal p=0.10 pre-fix, vs. ~5.0-5.1%/~10.1-10.3% once
  `dof=n-2-k` is used). Net practical impact: **Section 9d's significant-cell count
  drops from 9/12 to 8/12** (P80/D5, n=87, flips from p=0.049 to p=0.051, right on the
  boundary); Section 9f's count is unchanged at 9/12; the headline cell's
  non-significance (already the conclusion pre-fix) is unaffected.
  **[Section 9g2, added 2026-12, per a second fresh-eyes review] The dof fix itself was
  validated against the wrong scenario.** Section 9g's null simulation used continuous
  Gaussian data; every `matched`-outcome test in this notebook actually has a **binary**
  y, never checked. Re-run with a binary y at this notebook's real class balance (n=30,
  19 matched): both the pre-fix and post-fix parametric tests are already *conservative*
  (empirical FPR ~3.1-3.5% at nominal p=0.05, not the ~5.6-6.1% found for continuous
  data), and the dof correction makes an already-conservative test slightly more so. A
  cluster-respecting permutation test was built instead (shuffling whole water-year
  blocks, not individual episodes, to avoid reintroducing the non-independence problem
  `bootstrap_by_cluster` exists to fix) and validated well-calibrated for this exact
  scenario (FPR 4.7%/10.3% at nominal 5%/10%). Applied to every partial-correlation test
  in the notebook: **Section 9d's count returns to 9/12** (P80/D5 flips back to
  significant, permutation p=0.046 vs. parametric p=0.051 -- the same cell the dof fix
  had flipped out, now flipped back in, via a properly-validated test); Section 9f's
  count is unchanged at 9/12 under either test; the headline cell stays non-significant
  under both (parametric p=0.071-0.095, permutation p=0.057-0.087) -- the one cell that
  initially read right at the p=0.05 boundary at low permutation precision was rechecked
  up to n_perm=50,000 and confirmed to be Monte Carlo noise, not a real result.
  **Section 9h**
  renders both sweeps as a 4x3 (percentile x min-duration) grid shaded by -log10(p),
  black-boxing every cell that clears p<0.05 and dashing the project's own fixed
  headline cell (P90/D5) in blue -- visually, the headline cell sits at the edge of a
  mostly-significant grid, not off on its own.
  **[Section 9i, added 2026-12 per a fresh-eyes review] An explicit month-stratified
  test, and a genuinely mixed answer.** Every test above tests a continuous,
  season-pooled relationship -- a weaker, different claim than the hypothesis's actual
  three-way structure. Tested directly: match rate by month is a monotonic plateau, not
  a March-specific hump (0% Jan, 67% Feb, **100% each for Mar/Apr/May**) -- March is not
  distinctively different from April or May on the outcome that matters, consistent with
  "generic sunshine helps, continuously across the season." But the *realized* solar
  anomaly during March's own qualifying episodes is genuinely, non-circularly elevated
  above both February's and April's (Feb +0.46, **Mar +2.38**, Apr +1.09 MJ/m^2/day,
  Kruskal-Wallis p=0.013), not explained by dynamical intensity (flat across months,
  p=0.92) or episode duration (differs, but doesn't track the same pattern) -- and not
  driven by the 2026 case (the 5 March episodes are 2002/04/07/15/17, entirely
  fit-period years; 2026 is deliberately out-of-sample here). The `matched ~ month x
  insolation` interaction model that would test the claim directly cannot be fit at all
  (singular matrix) -- March, April, and May all sit at 100% match rate, leaving zero
  within-month outcome variance to estimate a month-specific slope against, a structural
  ceiling-effect limitation of this catalog, not a power problem.
  **Bottom line:** "not involving IVT" is confirmed. The hypothesis's most literal
  reading -- accumulated solar energy over a prolonged, dynamically-forced episode,
  independent of season and not a duration-selection artifact -- is supported by a real,
  cluster-robust, population-level signal across most of a systematic sensitivity sweep
  (9 of 12 cells in both sweeps, under the properly-calibrated cluster-permutation test
  of Section 9g2). **But this is now understood to be evidence
  for a generic, continuous, season-pooled solar-energy effect, not confirmed evidence
  for the specific claim that March is a unique three-way regime** -- the one direct
  test of that claim (the outcome's month-by-month shape) shows a plateau shared with
  April and May, not a March-only peak, even though March's own realized solar
  conditions are themselves unusually elevated for reasons this notebook cannot fully
  isolate. The one cell that matters most for this project's own reporting conventions
  is consistent with, but has not itself cleared, the pooled population-level result; it
  is underpowered at n=30, not contradicted by anything found here. A further extension
  to June was considered and rejected: the melt-event record has **zero June-onset
  events across 1990-2025** (Sierra snowpack is typically already gone by June), so it
  would dilute rather than strengthen the candidate catalog.
  **[Section 9j, added 2026-12] The month x insolation interaction, retried where it's
  actually estimable.** Rather than leave Section 9i's ceiling-effect limitation as an
  open question, rebuilt the catalog at P75/D3 (checked first: every month Jan-May has
  genuine outcome variance there, no ceiling or floor anywhere) and reran the
  interaction model restricted to the hypothesis's literal three months (Feb/Mar/Apr,
  n=106). It converges cleanly. March's and April's solar-energy slopes are both
  statistically indistinguishable from February's (p=0.36, p=0.95), and a
  likelihood-ratio test confirms this isn't merely underpowered: adding month-specific
  slopes does not improve the fit over a shared-slope model (p=0.604). April does have a
  higher baseline match probability than February regardless of solar anomaly (a flat
  intercept shift, p=0.026, the already-established "April needs less help" effect), but
  there is no evidence solar energy's effect itself is March-specific.
  Read as **a real, generic solar-energy effect, directionally supported at population
  scale -- and the hypothesis's specific March-sweet-spot *mechanism* (solar energy
  working differently in March than in February or April) is now actively disconfirmed,
  not merely unconfirmed, at the one setting where it is actually testable** (one
  specific looser catalog, not yet swept across the full P75-P85 grid). The descriptive
  March-specific solar-anomaly hump (Section 9i) remains real and unexplained by this
  result -- it describes *which* episodes get selected into the headline catalog, not a
  different causal mechanism acting on them. **Deliberately out of scope here (new
  caveat 8):** *why* March's five qualifying episodes happen to draw on anomalously
  sunny conditions in the first place is a separate, not-yet-started question -- a
  synoptic composite (upstream cloud-cover/ridge-field structure for the March events
  vs. the February ones) is the natural next step, to distinguish a real
  atmospheric-pattern effect from a small-n (n=5) coincidence; that is a mechanistic
  case-study question, not a further statistical reframing of this notebook's data.
  **[Extended 2026-12, per Section 9k]** The superseding finding at the top of this
  entry reframes this caveat rather than resolving it: since `ssrd_anom_at_episode`
  itself tracks the real Z500/T700 ridge strongly (rho=0.55-0.83), March's elevated
  solar anomaly may simply mean March's five historical ridging episodes were
  themselves more amplified than February's or April's -- not a separate solar
  puzzle sitting on top of a flat dynamical signal. The synoptic composite above
  should therefore compare actual ridge amplitude/cutoff-low structure directly, not
  only cloud cover -- `peak_sanom` has already been shown not to be a reliable
  stand-in for that comparison (Section 9k.1, rho=0.15-0.29 against the real ridge,
  none significant).

**Bottom line on the declining melt-triggering-threshold hypothesis (both notebooks above).**
Supported, and sharpened in the process. The specific claim -- January near-impossible, April
needing only a brief warm pulse, March in between and needing synoptic-scale persistence to
bridge the gap -- holds up across three independent tests: the synoptic heat-wave match rate
itself drops sharply in April (88% Feb-Mar -> 38%, p=0.0014), and not because April's unmatched
events are smaller (magnitude distributions are indistinguishable from matched ones); swapping
to a local Sierra-box T2M definition shows the effect was never about *which* variable, only
*how long* the warm anomaly has to last (the April gap nearly vanishes at a loose 2-day
persistence threshold and reopens to as much as 38 points at 5 days, the same persistence
Z500/T700 require); and the 2026-11-04 extension shows this is a continuous gradient across
Feb-Apr (rho=-0.35, p=0.0257), not a step at the April calendar boundary, consistent with
snowpack cold content depleting continuously through the season rather than switching off at
one date. One real gap in the evidence: **January itself is untested, not just hard** -- zero
Jan-onset events exist in the 41-event Jan-Apr melt sample, so "practically impossible in
January" is an extrapolation of the declining-persistence trend backward through an empty bin,
not a direct observation -- and the relationship is threshold-dependent (clear at the 90th
percentile, weaker and not significant at the 95th). The mechanism this project's own data
supports -- Guo and He (2026)'s depleting snowpack cold content, a cumulative energy-balance
quantity -- is a related but distinct claim from the original hypothesis's specific appeal to
declining solar radiation, which was never the thing directly measured here.

## Mechanism: why do some ridging episodes persist longer than others?

Everything above treats heat-wave *detection* and event-level *matching* -- this new
thread asks what differentiates a 19-day record episode (March 2026) from an ordinary
7-9 day one, using upstream Pacific-basin fields the detection notebooks never pull
(they only ever look at the small CA box). Both notebooks here reproduce the four
WY2026 Z500 episode windows directly from the frozen 1990-2025 baseline (not
hardcoded), so they can't silently drift from `CA_z500_t700_blocking_events_detrend_5day.ipynb`
Section 8's own numbers.

- **`CA_2026_upstream_mechanism_composite.ipynb`** -- *motivation:* directly prompted
  by the question "what allowed the dry warm conditions to persist for so long?" after
  discussing how exceptional the March 2026 episode was. First look, using
  fixed-pressure composites (Z300, 300 hPa jet speed, SST, IVT) over a wide
  Pacific-North America domain, explicitly an n=1, non-anomaly (no historical upstream
  baseline yet) case-study -- motivates a test, isn't one. **Status: finished,
  box-free, after three successive box-mean attempts each failed for the same
  structural reason.** The first pass's apparent "weakened jet / no omega-block"
  signature turned out to be a domain-mean artifact. Three successively-refined NW
  Pacific boxes were then tried to test Davis's reported upstream omega block
  (140-180E clipped at the dateline; widened to 150-220E and initially read as robust
  under a 27-combination edge sweep; then shown to flip under a differently-shaped
  box whose edges happened to sit on March's own trough) -- **the general lesson,
  not specific to any one box choice: a fixed longitude window cannot work for this
  comparison, because the quantity that matters (where each episode's ridge builds)
  varies by 40+ degrees of longitude across episodes, so any single box edge is an
  arbitrary cut that can flip a box-mean ranking depending on which side of the cut a
  given episode happens to fall.** This is why the project moved to a box-free
  diagnostic rather than continuing to iterate on box shape -- the fixed-box approach
  for this comparison is retracted as untrustworthy. In its place, a box-free
  phase-following diagnostic (each episode's actual 45-55N-band trough and
  downstream-ridge longitude, tracked directly, no box) was stress-tested across 5
  latitude bands and 5 smoothing-window settings and its result (almost) never
  flipped: **March's onset-window trough-to-ridge amplitude is the weakest of all
  four episodes, in 4 of 5 latitude bands and every smoothing window tested at the
  originally-highlighted 45-55N band** -- the opposite of what the omega-block
  hypothesis predicts; consistent with, not a resolution of, Davis's own admission
  that "the link between simultaneous blocking events is unclear," but a validated
  negative result rather than a box-placement artifact. **[Fixed 2026-11-26]** This
  section's box/band means had the same missing-`cos(latitude)` weighting bug already
  found and fixed twice elsewhere in this notebook's Section 6. Re-run with weighting
  applied: most numbers moved by less than 1% and the headline finding is unchanged,
  but the fifth band (45-60N) now shows **Late Feb**, not March, as weakest -- traced
  to the trough-finder picking a different, shallower local minimum once the band
  profile is correctly weighted (a tie-break sensitivity in that one wide band, not a
  reversal of the underlying signal). The honest robustness statement is "4 of 5
  bands, with the fifth traced to an algorithmic edge case," not "every variant."
- **`CA_2026_dynamic_tropopause_diagnosis.ipynb`** -- follow-up using the dynamic
  tropopause (2-PVU surface) instead of a fixed pressure level, after reading the
  source analysis this project is partly built on (`March_2026_Western-US-Heat
  Wave.pdf`, see below) and realizing a fixed-level composite can't resolve ridge
  structure the way a dynamically-correct surface can. Reproduces the paper's
  theta-on-DT map and DT Hovmoller diagnostics. **Status: finished, including a
  retraction that was itself later reopened.** The theta-on-DT maps hold up well --
  March shows the broadest, smoothest amplified ridge of the four episodes. The
  Hovmoller's initial read (a normal propagating wave that "visibly stalls" into
  blocking during March) first looked like it did **not** survive quantification: a
  whole-field phase-speed scan (Section 5, after two cruder methods -- day-to-day peak
  tracking and two-point lag correlation -- failed or gave inconsistent results) found
  the *same* ~4-6 m/s eastward phase speed before and during the March episode, and
  retracted the "textbook blocking" claim as an amplitude illusion. **A fresh-eyes
  review, applying the same diagnostic-choice scrutiny that caught the companion
  notebook's box-placement knife-edge, found that retraction rested on an
  unstress-tested latitude band (25-45N, chosen for the Hovmoller figure) and a coarse
  2 m/s speed grid.** A finer grid already shows a drop in that band; rebuilding the
  diagnostic in the latitude band the companion notebook independently identifies as
  where the wave actually lives (40-55N) shows March's wave moving at roughly a third
  of its pre-March speed, confirmed as a real signal (not noise) by a sharply-peaked
  correlation curve despite a third the sample size. **Section 5's retraction is now
  itself retracted**, though "measurably slower" is short of the original "textbook
  blocking" framing's implication of a near-total stop. **[Added 2026-11-26] A
  circular-shift permutation null (exhaustive, not a generic Monte Carlo
  approximation -- every non-adjacent day-pairing available, 17 for the 19-day March
  window) complicates this without reversing it.** March's near-zero best-fit speed
  is at least as close to zero in 12% of its own null draws (empirical p=0.12,
  MARGINAL against a p=0.10 bar) -- a short, smooth, autocorrelated daily series will
  often fit best near c=0 regardless of which days get paired, and this check cannot
  rule that failure mode out here. Both periods' peak *correlation* values do clear
  their own null decisively (p=0.00 each), so the wave has one well-defined speed per
  period, not noise -- what's unconfirmed is specifically whether March's value
  landing so close to zero is itself distinguishable from chance. Net: "measurably
  slower" is suggestive, not independently confirmed by this specific check -- a
  second reason for caution alongside the band/resolution sensitivity above, not a
  reversal. **[Added 2026-11-26] Since extended to
  `CA_ridging_persistence_season_hovmoller.ipynb`'s own phase-speed-vs-duration population
  test, with a considerably worse result: 0 of 17 fit-period historical gaps individually
  clear their own null** -- see that notebook's entry below for the full breakdown; its
  rho=-0.47 "slow gaps predict longer episodes" lead is downgraded to a methodological
  artifact candidate as a result. Net result: across both
  upstream notebooks, jet speed and NW Pacific box-mean ridging still don't
  discriminate March from the other three episodes, and the companion notebook's
  box-free diagnostic finds March's upstream wave *amplitude* was the weakest of the
  four -- but this notebook now finds its *phase speed* was measurably slower, not
  unchanged, giving a coherent (if still incomplete) picture: a weaker but
  slower-moving disturbance. `CA_2026_upstream_mechanism_composite.ipynb` Section 7's
  open question (what *fully* explains the persistence) remains open.
- **`CA_ridging_persistence_drivers.ipynb`** -- *motivation:* both notebooks above test
  upstream-Pacific precursor hypotheses against a single contrast -- the four WY2026
  episodes, all from one year, because upstream Pacific fields have only ever been
  fetched for 2026. A fresh-eyes review flagged this as an n=1 case-study problem that
  more upstream diagnostics against the same contrast can't fix. This notebook pools
  the full 1990-2025 Method A event record (48 Z500 / 47 T700 events) instead, and
  tests three cheap, zero-new-fetch angles: does event intensity predict duration, does
  onset month predict duration, does local CA-box spatial structure differ between
  long- and short-duration halves. **Status: finished, null on all three.** Peak
  intensity doesn't robustly predict duration (T700's nominal Pearson r=0.33, p=0.022
  doesn't survive the more outlier-robust Spearman test, rho=0.24, p=0.10); mean
  intensity shows no relationship at all; onset month doesn't predict duration either
  (Z500 p=0.36, T700 marginal p=0.075); and long- vs. short-duration composites are
  essentially identical in amplitude (within ~1-5%, no formal difference test run).
  This is a genuinely useful negative result, not a dead end: with real statistical
  power for the first time (47-48 events, not 4), it rules out the three simplest
  possible explanations and strengthens the case that the answer, if there is one, is
  upstream rather than local -- consistent with, not a resolution of, the two notebooks
  above. Section 5's conclusion gives a concrete cost estimate (~11 GB + ~63 GB of new
  ERA5 storage, likely hours of compute) for extending the upstream-Pacific fetch to
  the full record, which this notebook deliberately does not do on its own.
- **`CA_2026_wave_activity_flux.ipynb`** -- *motivation:* re-reading
  `March_2026_Western-US-Heat Wave.pdf` closely for this thread found that Davis's own
  analysis (theta-on-DT maps, DT Hovmoller diagrams, IVT, PV-budget cross-sections)
  never computes a wave-activity flux, even though the paper's own stated "local
  cause" is a blocking anticyclone "reinforced by impinging eddies" -- exactly the
  claim a Takaya-and-Nakamura (2001) wave-activity-flux diagnostic is built to test
  directly. Computes the horizontal WAF at 300 hPa from the already-fetched
  `upstream_pacific_2026.nc` (no new fetch) for all four WY2026 episodes. **Status:
  finished, null.** (Self-corrected twice -- a missing `cos(lat)` term in the
  Takaya-Nakamura prefactor, 2026-11-04, then a separate unweighted `cos(lat)` gap
  in the box-mean reduction step, 2026-11-05; both fixes moved every number by
  <=0.1e-5 and changed no qualitative conclusion.) Post-fix, March's CA-box-mean
  convergence (+0.9e-5 m/s^2, 53% of days convergent) is weaker than the non-record,
  8-day Late Jan/Feb episode's (+3.3e-5, 62% convergent) at the baseline box -- but
  **that specific ranking does not survive box perturbation**: a 12-variant,
  5-degree sweep of the CA box's edges puts March's rank anywhere from 2nd-weakest to
  outright strongest of the four, overtaking Late Jan/Feb in 4 of 12 variants -- the
  same box-placement knife-edge found in `CA_2026_upstream_mechanism_composite.ipynb`
  Section 7 and `CA_2026_dynamic_tropopause_diagnosis.ipynb` Section 5. The honest
  reading is "no stable ranking emerges," not "Late Jan/Feb demonstrably beats
  March." Over the wider NW-Pacific-to-CA wave path (not box-swept), all four
  episodes show net *divergence* on average, with no March-specific signature either
  way. A fourth non-explanatory result for March specifically (joining intensity,
  onset timing, and local spatial structure) and a failure to find support for one of
  Davis's two proposed mechanisms -- but because the box-mean diagnostic can't
  discriminate in either direction, not because it cleanly shows the opposite of
  Davis's claim -- consistent with Davis's own admission that "the link between
  simultaneous blocking events is unclear." Real caveats stated in the notebook:
  still n=1 (one season, not the full-record test that actually worked for local
  predictors), the basic state is 2026's own seasonal mean rather than a multi-year
  climatology (no other year's upstream data exists), and the raw WAF vector field
  has a handful of extreme outlier pixels near the weak-wind mask boundary (a known
  numerical sensitivity of the Takaya-Nakamura formula, and plausibly part of why the
  box-mean turned out this sensitive to exact placement).
- **`CA_ridging_persistence_drivers_upstream.ipynb`** -- *motivation:* every upstream
  diagnostic above was an n=4 case study (one season); `CA_ridging_persistence_drivers.ipynb`
  found real statistical power only comes from the full 47-48-event record, but tested
  local-only predictors. The 1990-2025 upstream-Pacific fetch (`job_array_get_upstream_pacific.pbs`)
  closes that gap: this notebook re-tests Davis's two most concrete hypotheses --
  precursor NW-Pacific ridging (5-day pre-onset) and onset-window moisture transport --
  plus three secondary checks (onset-window subtropical jet, contemporaneous domain
  jet speed, contemporaneous CA-box Z300), against the full event record instead of 4
  cases. Five predictors x two variables = 10 pre-registered tests. **Status: finished
  -- the first real (non-null) signal in this investigation, with an important caveat.**
  Four of the five predictors turn out to be highly intercorrelated (Spearman |rho| up
  to 0.89) -- not independent confirmations, but one underlying "jet/trough state"
  measured four ways. **[Fixed 2026-11-26]** All five predictors were originally computed
  with an unweighted `.mean()` over boxes spanning 10-20 degrees of latitude -- the same
  `cos(latitude)` bug this project had already fixed twice elsewhere (the WAF notebooks,
  `CA_2026_upstream_mechanism_composite.ipynb`). Re-run with weighting applied: for T700,
  only **one** of the two predictors originally reported as Bonferroni-robust still is --
  precursor NW-Pac Z300 rho=-0.48 (p=0.0008, essentially unchanged). Event-mean domain jet
  speed weakened from rho=0.43 (p=0.0024, Bonferroni-robust) to rho=0.39 (p=0.0062, no
  longer clears the bar) -- the opposite direction from Z500's same predictor, which
  *strengthened* from null (p=0.066) to nominally significant (rho=0.32, p=0.028). Z500's
  precursor Z300 is essentially unchanged (p=0.15, still not significant).
  Local CA-box Z300 (the one independent predictor) stays null, consistent with every
  intensity-vs-duration test elsewhere in this project. Two things keep this honest
  rather than a clean win: the sign is opposite both Davis's precursor-ridging framing
  and the informal "weak jet lets blocking persist" read of the n=4 case study; and it
  does not explain March 2026 itself -- March's own jet speed (26.8 m/s) sits at the
  31st percentile of the 48-event distribution (below average), yet March set the
  all-time duration record by a wide margin over the previous record (12 days, which
  did have an above-median jet, consistent with the general relationship). Real at the
  population level, but March is an outlier with respect to it, not a confirming case.
- **`CA_ridging_persistence_drivers_waf.ipynb`** -- *motivation:* `CA_2026_wave_activity_flux.ipynb`'s
  wave-activity-flux (WAF) diagnostic was the other upstream notebook still stuck at
  n=4 after the full-record Pacific fetch fixed it for scalar predictors; this notebook
  extends it the same way, computing the same Takaya-Nakamura formula independently per
  year (1990-2026, proxy per-year basic state kept for continuity, not switched to a
  pooled climatology) and testing three convergence-based predictors (CA-box mean,
  wider NW-Pac-to-CA path mean, fraction of event-days convergent) against the full
  47-48-event record. Weak-wind mask tightened (2 to 3 m/s) plus a new outlier backstop
  per the n=4 notebook's own flagged caveat -- confirmed to exclude only ~4.5 extra grid
  points/day, a handful-scale correction. **Status: finished, sixth (and, extended
  below, seventh) null/non-explanatory result.** (Self-corrected twice for the same
  `cos(lat)` bug family as its n=4 sibling -- a missing prefactor term, 2026-11-04,
  then a separate unweighted box-mean reduction step, 2026-11-05 -- together moving
  every number by <0.03 in rho and crossing no significance threshold either fix
  introduced.) Post-fix, Z500 duration shows no relationship to any of the three WAF
  predictors at the baseline CA box (rho=0.14/0.03/-0.02, p=0.35/0.81/0.92). T700 is
  null at the baseline box (rho=-0.24/-0.30, p=0.11/0.038) but **this null is itself
  not fully box-robust**: a 5-degree, 6-variant sweep of the CA box's edges leaves
  Z500 null everywhere, but shifting the box 5 degrees east turns the baseline T700
  null into rho=-0.32 (p=0.027-0.031, both predictors) -- every other variant stays
  null, so this isn't "the box is always wrong," but T700/WAF-convergence sits right
  at the edge of detectability, where a fixed-box statistic can land on either side
  depending on exactly where the box sits. March 2026 itself sits at the 79th-83rd
  percentile on all three measures (above-average, not a weak outlier) but since Z500
  duration doesn't relate to these measures at all, that doesn't explain its record
  duration either -- the non-record 8-day Late Jan/Feb episode outranks March on two
  of three measures. Flags a possible, untested connection to the jet/trough finding
  above (a troughier precursor could be a wave-energy source rather than a local
  convergence zone), and flags the T700/box-mean relationship as a real, open
  possibility worth a proper multi-box or box-free re-analysis, not a settled null,
  if this mechanism is ever revisited.
  **Extended (Section 7): repeated reinforcement vs. a single decaying trigger.**
  Section 4/5 only tested time-*averaged* convergence; Section 7 asks whether a long
  episode is long because it gets re-forced partway through (several discrete pulses)
  rather than triggered once and decaying, using rate/fraction-based predictors
  specifically to avoid the tautology that a longer event mechanically fits more raw
  pulse counts. Null for Z500 (rho=-0.08 p=0.60, rho=0.01 p=0.93) and for T700 (pulse
  rate rho=-0.21 p=0.15, second-half-convergent fraction rho=-0.25 p=0.09) -- the one
  place this notebook's pre-fix pass found a predictor near significance turns out to
  have been the missing `cos(lat)` term, not a real near-miss. March's 19-day
  sequence shows 5 distinct pulses (more than any WY2026 sibling in raw count) but
  its rate-normalized pulse rate (71st percentile) and second-half-convergent
  fraction (63rd percentile, *lower* than the short Late Jan/Feb episode's 83rd) are
  both unremarkable -- the "recharging" hypothesis is closed out as a seventh
  null/non-explanatory result.
- **`CA_ridging_persistence_background_state.ipynb`** -- *motivation:* every notebook
  above tests an instantaneous precursor or contemporaneous field; none test
  *background* conditions -- the slower large-scale state an episode happens to occur
  within. Davis flags "an inactive MJO" for March 2026 as a single-case observation;
  ENSO and PDO were never tested at all. First use of non-ERA5, non-station data in
  this project (`get_mjo_enso_pdo_indices.py` fetches public NOAA ONI/PDO/OMI indices).
  **Status: finished -- the strongest statistical result in the mechanism thread, and
  the first one that can't be checked against March at all.** PDO event-mean rho=0.46
  (p=0.0009, n=48) clears an 8-test Bonferroni bar (p<0.00625, **[Fixed 2026-11-26]**
  corrected from a stated 6 tests/p<0.0083 -- this section actually runs 3 Spearman
  tests x 2 variables plus 2 Mann-Whitney MJO active/inactive splits, 8 total; PDO
  clears either bar with room to spare, so no conclusion changes) with room to spare -- a
  warm PDO phase predicts longer Z500 ridging persistence specifically (T700: rho=0.17,
  not significant) -- physically plausible given the literature's association of
  warm-PDO/El-Nino-like regimes with persistent West Coast ridging (e.g. 2013-2015's
  "Ridiculously Resilient Ridge"). But NOAA's PDO series currently ends August 2025 --
  there is no 2026 value, so this one Bonferroni-robust predictor cannot be evaluated
  for March 2026 itself; not a null result, a data-availability gap. ENSO (ONI) is
  nominally significant for Z500 (rho=0.34, p=0.018) but does not survive correction,
  and March's own ONI (0.11, ENSO-neutral) sits at exactly the 50th percentile -- dead
  center, not an outlier. MJO shows no relationship to duration at all (continuous or
  active/inactive split, p=0.32-0.67), and March's own mean OMI amplitude (1.02,
  range 0.91-1.07, 63% of days "active") is a weak but not clearly inactive signal --
  a direct, mild correction to the qualitative claim that motivated this check.
  (MJO *phase*, as opposed to amplitude, is tested separately and also not
  supported -- see `CA_ridging_persistence_mjo_phase.ipynb` below.)
  **[Checked 2026-11-26]** All of the above tests each index *contemporaneously*
  (its own mean during the episode's own window) -- a genuine precursor/co-occurrence
  confound this project's own precursor-window convention elsewhere exists to avoid.
  A new Section 5 reruns the same tests using each index's 30-day pre-onset mean
  instead: PDO and ENSO survive the switch essentially unchanged (PDO: rho=0.463 ->
  0.431, still comfortably clears its Bonferroni bar; ENSO: rho=0.341 -> 0.316,
  nominal either way), and MJO stays null in both windows. **This strengthens, not
  undercuts, the PDO finding** -- the relationship is already present in the ocean
  state before the ridge even begins, which is what a genuine background-state
  precursor effect should look like, not merely contemporaneous co-occurrence.
- **`CA_ridging_persistence_sst_patterns.ipynb`** -- *motivation:* two gaps pointing at the same
  missing piece. PDO is this thread's strongest, Bonferroni-robust predictor (above), but NOAA's
  PDO series ends August 2025, so March 2026 itself can't be checked against its own best
  finding. Separately, `CA_2026_upstream_mechanism_composite.ipynb` composited raw SST for
  WY2026's four episodes and found "no difference worth reading into... needs the historical
  baseline before it can say anything" -- that baseline was never built. Both gaps trace back to
  the same fact: this project only ever tested ENSO/PDO as pre-computed scalar indices, never
  the actual gridded SST field they summarize, even though it's already sitting in
  `upstream_pacific_<year>.nc` (1990-2026, zero new fetch). Builds a genuine, data-driven leading
  EOF of North Pacific SST (20-65N, the literal spatial-pattern analog of PDO, not a pre-picked
  box) plus three literature-motivated regional boxes (Gulf of Alaska "Blob," Kuroshio
  Extension, and the domain's southern edge at 15-25N as a stand-in for tropical forcing, since
  the fetched domain doesn't reach the true Nino3.4 box). **Status: finished -- the EOF proxy
  closes the PDO/2026 data gap and replicates PDO's Bonferroni-robust relationship, but like
  every background-state finding in this thread, doesn't discriminate March from Late Feb.** The
  EOF (22.2% variance explained) correlates strongly with real PDO over the 1990-2025 overlap
  (|rho|=0.75), validating it as a genuine PDO analog computable from ERA5 alone -- and it
  replicates PDO's own relationship to Z500 duration (rho=0.425, p=0.003, clears a 16-test
  Bonferroni bar). **[Fixed 2026-11-26]** The domain-mean SST removal step (approximating PDO's
  "remove the global-mean signal" convention) was unweighted, inconsistent with the EOF's own
  cos(lat) weighting two lines later; now area-weighted too. Every number in this entry moved by
  less than 0.01 in rho and less than 0.3 points on the PC1 scale -- no qualitative conclusion
  changes, numbers below are post-fix. Projected onto 2026 (which real PDO cannot be), March sits at the **69th
  percentile** -- modestly elevated, far short of the 90s-100th-percentile records found
  elsewhere in this thread. But WY2026's own four episodes on this index (Jan -14.02, Late
  Jan/Feb +18.09, **Late Feb +27.45**, March +25.28) show Late Feb -- the short, 7-day episode --
  scoring marginally *higher* than March: a favorable background state was present for both of
  the season's second-half episodes, not a discriminator between them. The southern-edge
  tropical-forcing proxy validates against both real ONI (rho=0.37) and PDO (rho=0.52) but is
  only nominally significant for duration (rho=0.392, p=0.006, does not clear Bonferroni); unlike
  the EOF, it does rank March as the standout among its own four siblings (1.61, highest). The
  two hand-picked single boxes (Blob, Kuroshio) show no population-level relationship at all
  (p=0.17-0.96), suggesting the real signal depends on the full spatial pattern, not any one
  region. The historical-baseline SST maps `CA_2026_upstream_mechanism_composite.ipynb` flagged
  as missing are now built: all four WY2026 episodes sit within a genuine, strong (>1.8degC)
  persistent warm anomaly in the central North Pacific (35-50N, 160-200E) -- a real season-long
  signature, not the ordinary seasonal warming cycle that notebook worried about -- but present
  in all four episodes, not unique to March. A visually distinct cool patch appears to emerge
  further north (~55-65N) specifically by March, poleward of the tested 40-50N Blob box (whose
  own series stays positive throughout) -- quantified in `CA_ridging_persistence_npac_cool_patch.ipynb`
  below (see its entry: real and a genuine March-vs-Late-Feb separator, but wrong-signed at
  population level). Net: SST-based background state
  joins PDO itself as real but non-discriminating between March and Late Feb -- reinforcing,
  not resolving, this thread's central open question. **[Added 2026-11-26] Split-half stability
  check: the EOF is real but only moderately stable across the 36-year record, not a fixed
  pattern.** PC1's variance share drifts across halves (27.3% in 1990-2007 vs. 23.9% in
  2008-2025, both near the full-record 22.2%) and its spatial loading correlates at only
  rho=0.57 between the two independently-derived 18-year halves (after sign alignment) --
  consistent with the motivating North et al. (1982) concern that ~22% variance explained sits
  close enough to the next modes for sampling to reshape the pattern. Tempers, without
  overturning, the `pc1_proxy` findings and their precursor-window replication below: both
  reflect a real relationship to *a* leading, reasonably-but-not-perfectly-consistent North
  Pacific SST mode, not one pattern proven stable over the full record.
- **`CA_ridging_persistence_npac_cool_patch.ipynb`** -- *motivation:* the notebook above's
  Section 8 spatial composites visually flagged "a visually distinct cool patch appears to
  emerge further north (~55-65N) specifically by March... not yet quantified" -- notable
  because every other background-state finding in this sub-thread (PDO, the leading SST EOF,
  every regional box) turned out to be real but **non-discriminating between March and Late
  Feb**, this project's central open question. Quantifies the patch with a new box
  (55-62N, 170-220E, chosen from the existing composite figure), built with the identical
  construction/validation rigor as every other SST box in this project. No new fetch.
  **Status: finished -- the patch is real and is this sub-thread's first genuine
  March-vs-Late-Feb separator, but it does not explain March's record duration: the
  population-level relationship runs the opposite direction from what March's own position
  would need.** WY2026's four episodes show a monotonic within-season cooling (Jan -0.69,
  Late Jan/Feb -0.56, Late Feb -0.35, March -1.39 sanom) -- March is substantially colder
  than Late Feb, the first clean separation found anywhere in this sub-thread. But the one
  population-level relationship this index produces (Z500 duration, rho=+0.287, p=0.0477,
  n=48 -- nominal only, not Bonferroni-robust, null for Z500 peak intensity and both T700
  metrics) is **positive**: a *warmer* patch predicts *longer* duration historically, so
  March's own cold value (14.6th percentile) should, if anything, predict a shorter-than-
  average episode, not its actual 19-day record -- March runs backwards relative to the one
  weak signal this index carries. Validated against real PDO (rho=0.604, p<0.0001) and ONI
  (rho=0.330, p<0.0001): a genuine, substantial North Pacific SST signal, but one that
  overlaps PDO rather than adding an independent predictor. Net: resolves the specific
  "not yet quantified" loose end honestly without resolving the thread's actual open
  question -- a real, quantifiable, March-specific cool anomaly that, on closer
  examination, does not mechanistically account for March's exceptional duration. Caveats:
  the box was chosen by eye from one composite figure, not an independent clustering/EOF
  method -- checking whether the leading EOF's own spatial loading places comparable weight
  on this region is a natural follow-up, not yet done; n=48 population-level, the same
  small-sample caveat every test in this thread carries.
- **`CA_ridging_persistence_cool_patch_vs_eof.ipynb`** -- *motivation:* the notebook above
  found the cool-patch box correlates strongly with real PDO (rho=0.604) and explicitly flagged
  the open question of whether this is just a restatement of the leading SST EOF, or something
  distinct -- answerable directly by reconstructing that EOF's full spatial loading map (not
  just its scalar PC1 time series) and checking the loading weight inside the box. Reuses
  `sst_patterns.ipynb`'s exact EOF construction verbatim, no new fetch. **Status: finished --
  the cool-patch box sits in a comparatively weak-loading, transitional region of the leading
  EOF, not one of its strong centers of action.** The reconstructed loading map is the textbook
  PDO horseshoe (a deep negative-loading center in the central North Pacific, 30-40N/180-220E,
  flanked by strong positive loading along the whole North American coast, including the CA
  box) -- and the cool-patch box (55-62N, 170-220E) sits almost entirely in the near-zero
  transition zone between these two strong centers: its area-weighted mean |loading| (0.0045)
  is only 0.66x the domain-wide mean (0.0069), the 39.4th percentile of all domain grid-point
  loadings. Net: neither of the two simple alternatives holds -- the cool patch is not just a
  re-discovery of EOF1's strongest signal (its loading there is weak, not strong), nor is it
  fully independent of the leading mode (its own signed loading is still positive and its time
  series correlates moderately with PDO) -- it is a peripheral, moderately-coupled region of the
  same broad covariability pattern, not a defining feature of it. Does not change
  `npac_cool_patch.ipynb`'s substantive conclusion (the box's one population-level relationship
  to duration is nominal and wrong-signed for explaining March), but clarifies that the feature
  is not simply redundant with this project's existing PDO/EOF findings even though it correlates
  with them. Caveats: the EOF itself is only moderately stable across the 36-year record
  (`sst_patterns.ipynb`'s own split-half check, rho=0.57 between independently-derived halves);
  loading magnitude is in the EOF's own arbitrary units, comparable only within this map.
- **`CA_ridging_persistence_sst_precursor.ipynb`** -- *motivation:* the notebook above (like
  `CA_ridging_persistence_background_state.ipynb`'s ONI/PDO/MJO) tested SST as an **event-window
  mean** -- fine for ONI/PDO (too slow to be moved by one episode) and already separately
  re-tested with a true precursor for MJO, but a real confound risk specifically for regional SST:
  a persistent ridge can plausibly modify the ocean underneath it within its own 1-3 week
  lifetime (the documented mechanism behind the 2013-2015 "Blob"/Ridiculously Resilient Ridge
  connecting persistent ridging to marine-heatwave formation), so an event-window correlation
  can't cleanly separate "SST enabled the ridge" from "the ridge created the SST anomaly it sat
  over." Re-tests the two predictors that showed a real population-level relationship
  (`pc1_proxy`, `subtropical_south_edge`) using a genuine 20-to-1-day pre-onset precursor window,
  the same convention `CA_ridging_persistence_mjo_phase.ipynb` used. No new fetch. **Status:
  finished -- the confound concern is largely addressed: both predictors survive the switch to a
  true precursor window, same sign, 86-95% of the contemporaneous magnitude.** `pc1_proxy`:
  rho=0.366 (p=0.011) precursor vs. rho=0.425 (p=0.003) contemporaneous; `subtropical_south_edge`:
  rho=0.374 (p=0.010) vs. rho=0.392 (p=0.006). Neither clears this notebook's own 8-test
  Bonferroni bar in the precursor version (the contemporaneous `pc1_proxy` result barely did
  against its own 16-test bar), so the relationship measurably weakens with a genuine precursor --
  but it does not evaporate, meaning the bulk of it predates onset and cannot be attributed to the
  ridge's own feedback onto the ocean, even though some additional reinforcement during the event
  itself is not ruled out by this comparison. March and Late Feb repeat the same non-discriminating
  pattern pre-onset that the contemporaneous version found (Late Feb actually scores higher on
  both predictors: pc1_proxy 72nd vs. 68th percentile, subtropical_south_edge 91st vs. 85th) --
  this pair's divergence is still not explained by SST, precursor or contemporaneous. Caveat: 17 of
  103 event-variable rows have a truncated precursor window (<15 of 20 days, all
  early-January-onset events, since the SST fetch is Jan-Apr only and doesn't reach into the
  preceding December) -- March and Late Feb themselves are unaffected (20/20 days each).
- **`CA_ridging_persistence_late_feb_vs_march.ipynb`** -- *motivation:* every notebook above
  compares March against either the full 47-48 event population or the blunt 1-vs-3 WY2026 set --
  none directly compares March, day by day, against its single most informative foil: **Late Feb**,
  embedded in the exact same persistent regime (`CA_ridging_persistence_dt_pressure_evolution.ipynb`)
  with an SST/PDO-proxy background (`CA_ridging_persistence_sst_patterns.ipynb`) that was, if
  anything, *more* favorable than March's own (PC1 27.6 vs. 25.3) -- yet one lasted 7 days and the
  other 19. Builds six daily circulation fields (Z500/T700 CA-box sanom, 300hPa PV, dynamic-
  tropopause pressure, jet double-core ratio, box-free trough-ridge amplitude) for both episodes,
  aligned by day-since-onset, zero new fetch. **Status: finished -- the earliest clean,
  outcome-associated divergence is in DT-pressure (PV-based blocking), not in intensity or wave
  amplitude, and historical analogs sharpen rather than resolve the puzzle.** March's trough-ridge
  amplitude is lower than Late Feb's from day 0 onward (a persistent offset, never a fork) and
  Z500/T700 intensity briefly *favors* Late Feb around days 3-4 -- March was not the more
  impressive ridge early on by either measure. The two episodes' DT-pressure track closely through
  day 3, then clearly bifurcate: **Late Feb's relaxes sharply (159 to 225 hPa, days 4-6) right as
  it approaches its own termination, while March's continues to deepen over the same days (211 to
  147 hPa)** -- the one field whose early trajectory actually maps onto the eventual outcome, not
  just a persistent difference. Termination dynamics confirm it directly: Late Feb's last
  in-episode days plus first gap days show DT-pressure climbing steadily (167 to 303 hPa, a clean
  fast relaxation/genuine trough passage), while March at the equivalent lag stays low and volatile
  (178 to 147 to 208 hPa), no comparable relaxation event. **Historical analogs sharpen the open
  question rather than close it**: the 8 fit-period episodes with a comparably favorable SST/PDO
  proxy (PC1 15-35) all terminated within 5-9 days (median 6.5) -- none anywhere close to 19 --
  showing a favorable background appears to cap typical duration at roughly 5-9 days historically,
  and whatever let March specifically break through that ceiling is captured by none of intensity,
  amplitude, or SST background, only by the DT-pressure divergence found here. Explicitly a single
  paired case study (n=1) plus an 8-event cross-check, not a population test of the DT-pressure-
  divergence mechanism itself -- flagged as the natural next step if this lead is pursued further.
- **`CA_ridging_persistence_dt_pressure_early_slope.ipynb`** -- *motivation:* the direct next step
  the notebook above named: does an early (days 0-6) DT-pressure trajectory *shape* -- deepening
  vs. relaxing, not a single snapshot value -- predict duration across the full record, not just
  describe it for the March/Late Feb pair? Reruns the full 1990-2026 DT-crossing search
  (`CA_ridging_persistence_dt_pressure_evolution.ipynb`'s algorithm) and fits a linear slope of
  CA-box DT-pressure sanom over a days-0-to-6 window since onset for every event in the 47-48
  event record. No new fetch.
  **Status: finished, corrected 2026-11-26 -- a window-contamination bug inflated the original
  headline correlation; the result is real but far weaker than first reported, and does not
  generalize to Z500.**
  **[Fixed 2026-11-26]** The original `early_slope()` fit its linear slope over a *fixed*
  days-0-to-6 window regardless of each event's own duration, on the stated reasoning that the
  predictor therefore "cannot mechanically depend on the duration it predicts." That reasoning
  didn't hold: since this record's minimum qualifying event duration is 5 days -- one day short of
  the 7-day window -- 47 of the record's 103 events (46%) had their fitted window reach *past their
  own end_date* into the post-episode relaxation/gap period, mechanically biasing short events
  toward a relaxing slope and long events toward a deepening one, independent of any real
  early-trajectory signal. `early_slope()` now caps the window at `min(n_days, duration_days)` for
  every event. Re-run post-fix:
  - **Originally reported: rho=-0.62 (Z500, p<0.0001) and rho=-0.61 (T700, p<0.0001), both clearing
    an 8-test Bonferroni bar (p<0.00625) -- "the first predictor in this thread to be
    Bonferroni-robust for both Z500 and T700 simultaneously."** That specific claim does not survive
    the fix.
  - **Corrected: rho=-0.18 (Z500, p=0.221, n=48) -- no longer even nominally significant -- and
    rho=-0.35 (T700, p=0.017, n=47) -- nominally significant, same direction, but does not clear the
    8-test Bonferroni bar.** The narrow (days 3-6) window is null population-wide for both variables
    post-fix (Z500 rho=+0.26 p=0.15, wrong sign; T700 rho=-0.15 p=0.34, n=31/40 after the duration
    cap drops events too short to populate it).
  - **The window-length sensitivity sweep (4-10 days, re-run with the same duration cap) reveals a
    more specific picture than a uniform collapse.** Z500 is null at every window length tested
    (p=0.085-0.38, never even nominal). T700 is weak at 4-7 days (p=0.046-0.19) but strengthens at
    longer windows and clears the sweep's own stricter 14-test Bonferroni bar (p<0.00357) at 8, 9,
    and 10 days (p=0.0017, 0.0026, 0.0032) -- the opposite pattern from the original (pre-fix) sweep,
    which peaked at 7-8 days and weakened by 10. The sign never flips, for either variable, at any
    window length.
  - **The March/Late Feb paired case study (this notebook's original motivation) is unchanged**,
    because neither event is short enough to be affected by the fix (March is 19 days, Late Feb is
    7, both at or above the window length). March's narrow (3-6d) slope remains the single most
    negative value in the 36-year record (0th percentile); Late Feb sits at the 94th percentile,
    solidly relaxing. The 0-6d window shifts modestly for March (2nd percentile -> 6th) because the
    *comparison population* changed, not because March's own value did.
  - Collinearity with this project's two existing DT-pressure predictors remains weak
    (`precursor_dt_press` rho=-0.16 p=0.29; `peak_dt_press_block` rho=-0.00 p=0.99) -- what signal
    remains is still a distinct trajectory-shape effect, not a repackaging, just a smaller one than
    originally reported.
  **Net effect:** the core idea -- an early deepening-vs-relaxing DT-pressure trajectory says
  something about eventual duration -- is not refuted, but it is T700-specific, requires an 8-10 day
  window (not the 0-6 day window this notebook was built around) to clear a strict multiple-
  comparisons bar, and does not extend to Z500 at all. It is no longer the cross-variable,
  Bonferroni-robust, "strongest finding in the thread" result originally reported here, and any
  downstream synthesis citing the original rho=-0.6-for-both-variables number (see the mechanism
  thread's bottom line, and `CA_ridging_persistence_dt_pressure_mechanism.ipynb` below, which used
  this predictor as one of its own four pre-registered tests) should be re-checked against these
  corrected values.
- **`CA_ridging_persistence_dt_pressure_mechanism.ipynb`** -- *motivation:* the direct *why*
  question the two notebooks above left open. Tests one specific, falsifiable mechanism: upstream
  wave *reinforcement* -- a trough not re-fed by a renewed disturbance should decay within about a
  week (Late Feb), while one that keeps getting fed from further upstream can stay deep much longer
  (March). Reuses this project's own validated whole-field lag-1 phase-speed scan
  (`CA_2026_dynamic_tropopause_diagnosis.ipynb` Section 5, also reused unchanged by
  `CA_ridging_persistence_season_hovmoller.ipynb`), applied separately to days 0-3 vs. days 3-9
  since onset -- the exact window the paired comparison identified as the fork -- rather than to a
  whole episode as one block. No new fetch. **Status: finished -- refuted for the specific
  March/Late Feb pair; a weak, same-direction, non-Bonferroni-robust hint survives population-wide.**
  March's days-3-9 upstream pattern propagates eastward at +3.0 m/s -- not stationary or retrograde,
  indistinguishable from an ordinary moving wave -- and Late Feb's days-3-9 window scores the
  **identical** +3.0 m/s. There is no propagation-character fork between the two episodes during the
  exact window their DT-pressure trajectories diverge; both sit at the identical 36th percentile of
  the fit-period subwindow-speed distribution. Population-wide, all four pre-registered tests
  (Z500/T700 x duration/dt_press_early_slope) are same-signed and consistent with the hypothesis
  (slower propagation -> more deepening, rho=0.31-0.36) but only nominally significant (p=0.013-0.035)
  and none clear a 4-test Bonferroni bar. Net: this closes out upstream wave reinforcement as *the*
  explanation for the March/Late Feb fork specifically (both episodes look identical on this
  diagnostic), leaving `dt_press_early_slope` the best-validated *description*, still without a
  confirmed *causal* answer, of what differs between persistent and non-persistent episodes.
  **[Fixed 2026-11-26] Re-run against the corrected `dt_press_early_slope` predictor -- the case
  study above is completely unchanged (it never used the buggy predictor); the population-wide
  tests against `dt_press_early_slope` specifically weakened and lost sign-stability, while the
  tests against duration (never affected by the bug) are essentially unchanged.** The two
  pre-registered tests against duration are nominal-only as originally reported (Z500 rho=-0.31
  p=0.035; T700 rho=-0.36 p=0.015). The two against `dt_press_early_slope` weakened from the
  originally-reported rho=0.31-0.36 (p=0.013-0.035) to **rho=+0.19 (Z500, p=0.187) and rho=+0.18
  (T700, p=0.242) -- neither even nominally significant.** None of the four tests clear the 4-test
  Bonferroni bar, the same bottom line as before the fix, but now because only half the tests are
  even nominal rather than all four.
  **[Added 2026-11-26, re-run 2026-11-26 post-fix] Robustness sweep (same 4-config design as
  `CA_ridging_persistence_season_hovmoller.ipynb`'s Section 5b): the case-study refutation holds in
  3 of 4 configurations, unchanged by the fix.** Shifting the latitude band north or south leaves
  March and Late Feb indistinguishable during days 3-9 (within 1 m/s, the resolution of the
  candidate-speed grid). Only the narrower longitude window (170-230E) shows a gap in the
  hypothesis's direction (March +2.0 m/s vs. Late Feb +6.0 m/s) -- the same known knife-edge
  `CA_ridging_persistence_season_hovmoller.ipynb` already found for a related finding, not
  independent corroboration. **The population-wide duration tests remain sign-stable across all 4
  configs (Z500 -0.31/-0.28/-0.27/-0.38; T700 -0.36/-0.41/-0.20/-0.31), but the
  `dt_press_early_slope` tests no longer are**: Z500 goes +0.19/+0.28/+0.04/**-0.06** (flips sign
  under the narrow-window config), T700 stays positive but weak (+0.18/+0.33/+0.15/+0.26,
  p=0.024-0.312). The south-shift config no longer has "two tests reach p=0.005" as originally
  reported -- only the duration test does; the corresponding `dt_press_early_slope` test there is
  p=0.024, nominal but markedly weaker. Net: the duration-based population hint is real but not
  uniformly robust, exactly as before; the `dt_press_early_slope`-based hint is weaker and no
  longer sign-stable, consistent with `dt_press_early_slope` itself being a smaller, more qualified
  predictor post-fix.
- **`CA_ridging_persistence_season_clustering.ipynb`** -- *motivation:* every notebook
  above treats the *episode* as the unit of analysis -- what made March's 19 days long.
  A different framing: WY2026 had four Z500 episodes packed into a 79-day span with
  gaps of only 11, 18, and 10 days -- maybe the anomaly is the *season* regenerating
  ridges faster than normal (no recovery window), not one episode's internal dynamics.
  Tests episode count, total days-in-episode, and inter-episode gaps at the season
  level (one row per water year) against the 1990-2025 record, and whether season-mean
  ENSO/PDO predict clustering specifically (not just single-episode duration). No new
  fetch. **Status: finished -- the clearest, least caveated finding in the mechanism
  thread, but still doesn't explain 2026 itself.** 2026 is the literal record-holder
  (100th percentile of 36 fit-period seasons) on every season-coverage metric for both
  Z500 and T700: 4 episodes, 43-46 total episode-days, 36-38% of the whole Jan-Apr
  season spent in an active episode -- more than any prior year on every measure
  simultaneously, not an outlier on just one axis. Its inter-episode gaps sit in the
  tight tail (Z500: 12th percentile of 16 multi-episode seasons; T700: 6th-11th
  percentile of 18), confirming "no chance to recover" quantitatively. Season-mean
  ENSO/PDO show a real, coherent (same direction as the single-episode PDO result)
  relationship to gap tightness specifically -- T700 min-gap vs. ENSO rho=-0.61
  (p=0.0078, n=18), vs. PDO rho=-0.48 (p=0.042, n=18); Z500 weaker (p=0.06-0.09) --
  though none clear a 12-test Bonferroni bar and the multi-episode-season sample is
  small. Episode count/total days show no ENSO/PDO relationship at all (p=0.15-0.93) --
  background state, if it matters, acts on spacing, not overall frequency. But 2026's
  own season-mean ONI (-0.01) is almost exactly neutral, not the El-Nino-like state
  that would predict tight clustering, and PDO can't be checked (no 2026 data) -- so
  even this relationship fails to explain 2026's own record-breaking clustering. Across
  eight notebooks and roughly a dozen hypotheses, this sharpens *what* needs explaining
  (season-long regeneration, not single-episode decay) without yet explaining it.
- **`CA_ridging_persistence_joint_season_significance.ipynb`** -- *motivation:* the
  notebook above reports 2026 at the 100th percentile of 36 fit-period seasons on
  episode count, total episode-days, and gap tightness *individually* -- but those three
  quantities are mechanically coupled (more episodes in a fixed-length season tends to
  mean more total days and tighter gaps), so three separate "100th percentile"
  statements don't establish how rare the *joint* combination actually is; naively
  multiplying three marginal rates together would assume an independence that plainly
  doesn't hold. Builds a moving-block bootstrap on the pooled 1990-2025 daily Z500/T700
  CA-box standardized-anomaly series (blocks drawn with replacement, never crossing a
  year boundary, so every block is a real contiguous stretch that actually occurred),
  concatenated into synthetic 120-day pseudo-seasons and run through this project's own
  `lib.find_events` detector -- the same procedure that generates the real episodes,
  so synthetic and real event statistics are produced identically. Block length swept
  (5/10/15/20 days, **extended 2026-11-26 to 25/30 days to check for convergence --
  see below**) as a robustness check, 200,000 draws per configuration. No new
  fetch. **Status: finished -- genuinely rare, but roughly 150-270x less astonishing
  than an independence assumption would suggest, because the rarity reduces almost
  entirely to one binding constraint.** The joint exceedance probability (n_episodes>=4
  AND total_episode_days>=43 AND min_gap<=9, all at once) ranges from 0.000025 (90% CI
  [0.000012, 0.000051], L=5) to 0.000275 (CI [0.000220, 0.000343], L=20) -- a genuine
  ~10x block-length sensitivity reported as a range rather than resolved to one number
  -- but at every block length tested, this is 150-270x *more common* than the product
  of the three marginal rates alone would predict (which implies ~1e-6 to 1e-7),
  confirming strong real dependence among the margins. **[Extended 2026-11-26] The
  sweep was widened to L=25 and L=30 to test whether the block-length sensitivity
  above was converging -- it is not.** p_joint continues rising (0.000300 at L=25,
  0.000555 at L=30, nearly doubling in the final step), widening the honest range to
  roughly 0.000025-0.000555 (a ~22x spread, not ~10x) with still no sign of a
  plateau -- the true asymptotic rate at block lengths long enough to capture this
  record's own ~120-day season-wide clustering and 9-18 day inter-episode gaps is
  plausibly higher still (i.e. *less* rare) than even the L=30 estimate suggests. Read
  the whole range, including its upper bound, as a lower-confidence floor on rarity,
  not a resolved estimate. `total_episode_days>=43` alone
  has almost exactly the same marginal rate as the full joint condition (e.g. 0.00011
  vs. 0.00010 at L=10) -- a season that racks up 43+ total episode-days has, in this
  null, already essentially guaranteed 4+ episodes and a sub-9-day minimum gap as a
  near-automatic mechanical consequence of a fixed ~120-day season; `n_episodes>=4`
  *alone* is not especially rare (1.7-2.4%, roughly 1-in-45-60 seasons). T700
  corroborates at the same order of magnitude (p=0.00012, CI [0.000086, 0.000168],
  L=10). **Refines, not contradicts, the season-clustering framing above**: 2026 is
  still a genuine outlier, more extreme than a "best of 36" rank alone could show (this
  null has no 1/36 floor) -- but the joint occurrence should be read as one
  record-breaking total-persistence season whose count and gap tightness follow nearly
  automatically from that same persistence, not as three independent record-breaking
  coincidences stacking up. Explicitly out of scope: this null tests chance alone
  given the record's own autocorrelation, not chance conditional on 2026's own
  (near-neutral) ENSO state, a different, narrower question already addressed above.
- **`CA_ridging_persistence_antecedent_snowpack.ipynb`** -- *motivation:* a
  genuinely project-native hypothesis connecting the clustering finding to a land-
  atmosphere feedback running the opposite direction from everything else tested:
  does a ridging episode's own snowmelt leave the surface anomalously dry/depleted,
  priming the *next* episode (less evaporative cooling, more sensible heating) to
  persist longer -- and did WY2026's three pre-March episodes progressively prime
  March itself? Builds a network-mean standardized Sierra SWE-*level* anomaly (per-
  station calendar-day climatology, fit 1990-2025, averaged across stations --
  deliberately not a raw mm average, which this project's snow-side notebooks have
  repeatedly flagged as station-composition-biased) from the combined SNOTEL+MSNT+CDEC
  network already built for the snow-side notebooks -- no new fetch. **Status:
  finished -- contradicted, not just null, and the sharpest single discrepancy for
  March found so far.** The population relationship runs *opposite* to the hypothesis:
  antecedent SWE-level anomaly vs. Z500 duration is rho=0.34 (p=0.017, n=48) --
  *positive* -- events preceded by above-normal, not depleted, snowpack tend to last
  slightly longer (T700: same direction, rho=0.15, not significant). March's own
  antecedent anomaly was the most depleted of its own season (-0.87 to -0.90 sigma,
  17th-19th percentile of the full record) -- under the relationship just found, that
  should predict a *shorter* episode, not the longest on record by a wide margin. The
  within-season trajectory does trend toward depletion (Jan +0.10 -> March -0.87) but
  isn't a clean monotonic cascade (a flat step between the second and third episodes).
  Notes, without testing, that the reversed relationship could be a byproduct of the
  same PDO/ENSO background state already implicated elsewhere rather than a causal
  effect of snow abundance itself. Sets aside this specific (depletion-priming) form
  of land-atmosphere feedback as an explanation for March.
- **`CA_ridging_persistence_land_atm_flux.ipynb`** -- *motivation:* the notebook above
  tests *inter*-episode priming (does one episode's snowmelt prime the *next* one);
  this tests the more classic *within*-episode version directly -- does a ridging
  episode's own surface drying (less evapotranspiration, more sensible heating)
  progressively reinforce its own persistence? -- using actual ERA5 surface energy
  flux (SSHF, SLHF) and top-layer soil moisture (SWVL1) over this project's own CA
  box (`get_land_atm_ca.py`, `job_array_get_land_atm_ca.pbs`, 1990-2026, no prior
  fetch covered these fields over this box), not the Sierra snow network. Three
  predictor families per field (mean-during-episode and full-episode trend, both
  mechanically ambiguous about causality direction since a longer episode has more
  days to accumulate a trend in; and a first-5-day leading trend, the one design
  that isn't mechanically contaminated this way) x 3 fields x 2 event variables = 18
  pre-registered tests. **Status: finished -- not supported, and internally
  inconsistent where it looked promising.** None of the 18 clears a Bonferroni bar
  (0.0028); the 4 that clear an uncorrected 0.05 contradict each other rather than
  building one story -- SSHF and SLHF trend-based results both run positive for
  T700 (rho=0.41 p=0.0046 and rho=0.34 p=0.019), but a real soil-drying feedback
  should show them moving in *opposite* directions (SLHF weakening alongside SSHF
  *strengthening*, not both drifting the same way), and the one mean-based result
  (Z500 slhf_sanom_mean, rho=-0.32, p=0.024) runs backwards from the hypothesis
  entirely (wetter, not drier, episodes last longer). Soil moisture itself -- the
  most direct test of "did the land actually dry out" -- shows no relationship to
  duration in any of its three forms for either variable (p=0.16-0.57 throughout).
  The one first-5-day leading-indicator result that clears 0.05 (T700 SSHF,
  rho=0.29, p=0.046) is the one pointing the wrong direction. **March 2026 itself is
  unremarkable on essentially every flux metric, except one: its own mean soil-
  moisture anomaly during the 19-day episode is the single driest of any Method A
  event in the 36-year, 48-event record (0th percentile)** -- a real, striking fact,
  joining DT-theta extremity, jet-waveguide structure, and gap-trough depth as a
  population-level extreme about March specifically with no validated causal
  relationship attached to it. Net: two independent tests of land-atmosphere
  feedback, by two different methods (Sierra SWE network vs. direct ERA5 CA-box
  flux/soil-moisture fields), both fail to find a reinforcing relationship -- this
  class of explanation can be set aside with reasonable confidence, even though
  March's land surface really was parched during the record episode.
- **`CA_ridging_persistence_strat_polar.ipynb`** -- *motivation:* stratospheric
  polar-vortex disruptions (sudden stratospheric warmings, weak-vortex states) are a
  well-established driver of persistent tropospheric blocking for weeks afterward in
  the broader literature, and this dimension had never been examined anywhere in
  this project -- despite `CA_ridging_persistence_dt_theta.ipynb` finding March
  2026's DT-theta value to be the single most anomalous diagnostic in the entire
  mechanism thread, exactly the kind of signature stratosphere-troposphere coupling
  could plausibly produce. Fetches daily U_60N (classic major-SSW index) and
  60-90N polar-cap geopotential height, at 10 hPa and 50 hPa, spanning Dec(year-1)-
  Apr(year) so a precursor test has real pre-January lead time
  (`get_strat_polar.py`, `job_array_get_strat_polar.pbs`, 1990-2026, no prior fetch
  covered this). Tests precursor (two lag windows, 5-20 and 20-45 days before
  onset), contemporaneous, and a binary SSW-composite version -- 24 continuous
  tests plus the composite check. **Status: finished -- not supported, the
  cleanest null of any mechanism test in this project.** None of the 24 continuous
  tests clears even an uncorrected 0.05 bar (lowest p=0.17); the binary SSW
  composite is equally flat (p=0.61-0.94). One real caveat on the SSW catalog: it's
  a simple easterly-wind-crossing detector with no minimum-separation rule, so it
  conflates true SSWs with the climatological spring final-warming transition --
  but that imprecision would dilute a true signal toward null, not manufacture a
  spurious one, so the clean null stands. **March 2026 itself is unremarkable on
  every measure tested** (12th-85th percentile range, nothing extreme) -- the
  first mechanism test where March doesn't even present a striking anomaly in
  search of a cause. One literal fact reported with its caveat attached: an
  easterly transition occurred 7 days before March's onset (closer than for any
  other WY2026 episode), but early March sits squarely in the climatological
  final-warming window where this catalog's false-positive rate is highest -- read
  as an ordinary seasonal transition, not an anomalous precursor event.
- **`CA_ridging_persistence_mjo_phase.ipynb`** -- *motivation:*
  `CA_ridging_persistence_background_state.ipynb` tested MJO *amplitude*
  (active/inactive) and found no relationship; it never tested *phase* -- the
  standard 8-sector classification the literature more commonly links to West
  Coast circulation -- nor did it directly operationalize Davis's specific claim
  that March's MJO was "inactive" as a continuous, testable quantity. No new
  fetch (`omi_index.csv` already has daily PC1/PC2; phase is the standard
  `atan2(PC2, PC1)` transform). **Status: finished -- not supported, joining MJO
  amplitude on this project's null list.** Contemporaneous dominant phase has no
  relationship with duration for either variable (Z500 H=2.61, p=0.760; T700
  H=3.78, p=0.581, Kruskal-Wallis). The precursor-window version is nominally
  significant for Z500 alone (H=15.10, p=0.020) but does not replicate for T700
  (H=6.79, p=0.560) -- with 7-9 thin bins (several n=1-4) carved from 47-48
  events across four composite tests total, a single-variable hit against an
  uncorrected 0.05 bar reads as noise, not a genuine phase effect. The direct,
  continuous test of Davis's actual claim -- consecutive inactive days
  immediately before onset vs. duration -- is flat for both variables (Z500
  rho=0.053, p=0.721; T700 rho=0.194, p=0.191), with T700's weak signal running
  *opposite* the hypothesized direction. **March 2026 itself directly
  contradicts the inactive-MJO narrative**: all four WY2026 episodes had an
  *active* 20-1-day precursor window (March: 19/20 days active, dominant phase
  8 -- the same phase as WY2026's shortest episode), and March's own
  consecutive-inactive-days-before-onset is 1, the 58th percentile of the
  48-event record -- unremarkable, not a standout low value. Far from enabling
  March's record persistence, the month leading into it was one of the more
  MJO-active stretches of WY2026.
- **`CA_ridging_persistence_quasi_resonance.ipynb`** -- *motivation:* tests quasi-
  resonant amplification (QRA; Petoukhov et al. 2013, Coumou et al. 2014) -- a
  specific, formal mechanism distinct from two prior null results that sound similar:
  not discrete reinforcement pulses (`CA_ridging_persistence_drivers_waf.ipynb`), not
  whole-field phase speed (`CA_2026_dynamic_tropopause_diagnosis.ipynb`), but whether a
  particular large-scale wave gets trapped by a waveguide (a double jet) and amplifies
  in place with near-zero *wave-specific* phase speed. **Literature-accuracy note,
  added 2026-11-04: QRA is contested, not settled, theory** -- Petoukhov et al. (2013)
  drew a direct published rebuttal the same year (Screen & Simmonds, PNAS 110:E2327),
  and a 2026 study (Linz & Mooring, *Resonant Rossby wave mechanism for extreme
  weather performs poorly in simple model test*, Science Advances,
  doi:10.1126/sciadv.adp3054) found QRA's predictions fail in a simplified model
  test. This notebook's own findings (below) describe whether March 2026 matches the
  QRA *pattern* on this project's data, not an independent confirmation of the
  mechanism itself -- see the notebook's intro for the full discussion. **Two real
  limitations stated up front:** this project's upstream field is regional (~110
  degrees of longitude, ~30%
  of a full latitude circle), not global, so a true wavenumber-6-to-8 decomposition
  isn't possible -- this notebook instead least-squares-fits a single real zonal
  wavenumber (`WAVENUMBER=6`, the literature's lower bound, checked for robustness
  across k=4-8) within the available sector, an honestly-labeled proxy, not a genuine
  global attribution; and it uses fixed-pressure Z300 (matching the WAF/jet notebooks
  and the QRA literature's own convention) rather than the dynamic tropopause, which
  gets it a real full-record test instead of the DT notebook's unavoidable n=1.
  **Status: finished -- not supported; a regional proxy briefly looked
  QRA-consistent (2026-11-04) but a later genuine global-wavenumber test reversed
  that (2026-11-25).** The notebook's original regional harmonic fit and its
  2026-11-04 revision are superseded in full by Section 7's box-free, full-circle
  (0-360E) re-test (`get_upstream_wavenumber.py`, full 1990-2026 record) -- a true
  per-day FFT decomposition with no assumed-wavenumber window artifact and a
  genuinely box-free jet-ratio metric, replacing both the regional lstsq amplitude
  proxy and the `JET_LON`-boxed jet ratio. Neither of the regional proxy's
  QRA-consistent findings survives: the amplitude-duration relationship collapses at
  the headline wavenumber (Z500 rho=0.26 -> **-0.01**, T700 rho=0.28 -> **0.16**,
  neither significant) and March's |phase speed| moves from the regional proxy's
  headline-making 4th percentile (near-record stillness) to an unremarkable **65th**
  once the real wavenumber-6 component is isolated. The jet double-core ratio's
  apparent window-placement knife-edge is also resolved, but against QRA: the
  box-free result is *stronger* than every windowed variant tested (Z500
  rho=-0.39, p=0.0063, Bonferroni-robust across six headline full-circle tests;
  T700 rho=-0.33, p=0.022), and March's own double-jet signature drops from a
  record 100th percentile (in the now-superseded regional proxy) to a still-elevated
  but unremarkable 77th. **Net:** quasi-resonant amplification is a mechanism that
  fails to explain March 2026's persistence, with the jet-structure relationship now
  a confirmed, strengthened *backwards* result (more double-jet structure predicts
  *shorter* persistence) rather than an open question. See the notebook's Section 7
  for the full comparison table and caveats (QRA remains contested theory regardless
  of this result; the fetch is a genuine longitude circle but still only 15-65N in
  latitude). **[Checked 2026-11-26] Wavenumber 6 is not actually a spectral peak in
  this record.** A new Section 7.1 computes the record-mean full-circle Z300 amplitude
  at every wavenumber (1990-2026, Jan-Apr): the spectrum is dominated by the
  planetary-scale wavenumbers 1-3 and decays essentially monotonically through k=4-10,
  with k=6 ranking 6th of 10 and no local bump or plateau around it -- a smooth,
  broadband spectrum, not a line spectrum. This doesn't change any population-level
  result above (which already checks k=4-8 for robustness and finds the headline
  amplitude result null regardless of k), but it means the literature's k=6-8
  convention should be read as a theoretically-motivated prior being tested against
  this data, not a feature this record's own spectrum independently singles out.
- **`CA_ridging_persistence_trough_latitude.ipynb`** -- *motivation:* an externally-proposed
  hypothesis, distinct from the AR/IVT-magnitude angle already rejected above: maybe March's
  ridge was intense and warm not because of moisture transport, but because its upstream
  trough reached unusually far into the subtropics/tropics, importing warm, low-PV air whose
  poleward advection directly built a more amplified, warmer ridge (and would explain why
  `CA_2026_dynamic_tropopause_diagnosis.ipynb` finds March's potential temperature on the
  dynamic tropopause so extreme). Visual inspection of
  `CA_2026_upstream_mechanism_composite.ipynb`'s own Z300/IVT composites motivated a
  quantitative test: March's trough axis does visibly dip further equatorward than the Jan
  and Late Feb episodes', and the fetched domain reaches 15N, so the claim is resolvable, not
  a domain-edge artifact. Builds a new metric -- at each event's onset-window trough longitude
  (found via the already-validated, cos(lat)-weighted 45-55N band-mean method from
  `CA_2026_upstream_mechanism_composite.ipynb` Section 7), the latitude where the meridional
  Z300 anomaly profile first turns from trough (negative) to ridge/background (positive) --
  against the full 48-event (Z500) / 47-event (T700) record, using a new frozen 1990-2025
  gridded Z300 climatology (no gridded Z300 climatology existed before this notebook). No new
  fetch. **Status: finished, null -- but a confirmed-independent, not redundant, new
  diagnostic axis; March's own status on it is now an open question, not a settled
  "not a standout."**
  **[Fixed 2026-11-26]** `equatorward_extent()`'s core-latitude search was a plain
  `argmin` restricted to a fixed 20-60N window with no check for whether the true minimum
  lay outside it (the south-side case already flagged this correctly via `hit_floor`; the
  north side didn't). Widened to the true fetched-domain edge (65N) with a new
  `hit_north_ceiling` flag. **This did not just catch an edge case -- it revealed that
  March 2026's own equatorward-extent value is a coin flip, not a stable number.** March's
  meridional Z300 profile has two comparably-deep troughs (one near 29N, one at the
  domain's 65N edge); across this notebook's own 5-band trough-finding sweep, March lands
  on the southern trough (core 29N, hits the 15N floor -- the single most extreme value
  possible) in 2 of 5 bands and the northern one (core 65N, crossing ~52N -- 4th
  percentile, unremarkable) in the other 3. Pre-fix, the old 60N cap silently forced
  every band onto the southern trough regardless, manufacturing a false stability. Read
  plainly: for this specific event, whether the metric says "most extreme equatorward
  reach on record" or "unremarkably shallow" depends on an unrelated band-choice
  parameter -- genuinely unresolved, not a settled null. A second, independent instance
  of the same `cos(latitude)` weighting bug (a duplicated, unweighted recomputation of
  `precursor_nwpac_z300` for the Section 6 collinearity check) was fixed at the same time.
  The metric is essentially uncorrelated
  with the strongest member of the already-established "troughy NW Pacific" predictor cluster
  (`CA_ridging_persistence_drivers_upstream.ipynb`'s precursor NW-Pac Z300: Z500 rho=0.07
  p=0.64, T700 rho=0.20 p=0.20, post-fix) -- genuinely new information, not a sixth view of
  the same signal. But none of 4 pre-registered tests (duration/peak-intensity x Z500/T700)
  clears a
  Bonferroni bar, and the one nominally-closest-to-significant result (Z500 peak intensity,
  rho=+0.26, p=0.069, post-fix) points the **wrong** direction -- a trough staying *more*
  confined to midlatitudes
  associates with slightly *higher*, not lower, intensity. A 5-band sensitivity sweep finds the
  duration correlations flip sign with band choice (the same box/band-placement knife-edge
  found repeatedly elsewhere in this thread -- now confirmed to apply to this notebook's own
  headline March 2026 case, not just the population-level test), while the intensity
  correlations stay positive
  (wrong-direction) in every band tested, at least making that one result a stable description,
  not a significant or supportive one. 20 of 95 events (21%, post-fix; was 22/23%) have a
  trough anomaly that never
  turns positive before the domain's 15N edge -- checked directly whether this censoring hides
  a masked relationship (floor-hit events could be the very deepest-reaching, most intense
  cases the metric can't actually measure): it does not -- floor-hit events are if anything
  slightly *less* intense, though less clearly post-fix (Z500 Mann-Whitney p=0.091, was
  p=0.027), not more. Explicitly does not test the hypothesis's most specific causal claim (equatorward
  reach -> DT-theta extremity directly) at full-record power -- gridded PV/theta data
  (`upstream_pv_theta_<year>.nc`) still only exists for 2026, unlike the Z300 field used here,
  which already covers 1990-2026 -- flagged as the clear next step (a fetch extension of
  similar scope to the one already done for `upstream_pacific`) if that specific link is worth
  pursuing further.
  **[Extended 2026-12-01, Section 11] The 15N floor-censoring caveat has now been tested
  directly, not just flagged.** A new lean fetch (`get_z300_south_ext.py`, Z300 only,
  -5N-16N, `job_array_get_z300_south_ext.pbs`) pushes the domain's southern edge to -5N.
  Floor-hit events drop from 20/95 (21%) to 16/95 (17%); all four primary correlations
  move only slightly (e.g. Z500 peak intensity rho=+0.26 -> +0.27, still p=0.068, still
  wrong-direction) and the floor-hit-vs-non-floor Mann-Whitney check again finds no masked
  positive relationship (Z500: 1.81 vs. 1.87, p=0.113). **The population-level null was not
  an artifact of the old 15N truncation.** March 2026's own north/south trough ambiguity is
  untouched (it's a north-edge, band-choice problem, not a southern-truncation one), but the
  southern-trough reading, where it applies, is no longer floor-capped: it now resolves to
  7.8-13.2N (band-dependent) instead of merely "hits 15N" -- deeper into the tropics than this
  notebook could previously measure, and in the same range as
  `CA_ridging_persistence_back_trajectory.ipynb`'s independently-computed deep-tropical
  trajectory minimum (13.5-20.3N). Which of the two branches (7.8-13.2N south-trough vs.
  52.5N north-trough) is the physically correct reading for March 2026 remains unresolved by
  this notebook alone.
  **[Extended 2026-12-01, Section 12] The north/south trough-identification ambiguity itself
  -- left open above -- has now been resolved algorithmically, not just diagnosed, across the
  full 95-event record.** Rather than committing to one "correct" tiebreaker, every event was
  scored under three resolution rules: the existing global-argmin pick, `band_nearest` (the
  candidate trough physically contiguous with the band used to find its longitude -- the
  least arbitrary of the three), and `most_equatorward` (always the deepest-reaching
  candidate). The population-level null survives under two of three; under `band_nearest`,
  Z500 peak intensity crosses into nominal Bonferroni significance at 2 of 5 sensitivity
  bands (p=0.0100-0.0123, right at the boundary) -- but in the same **wrong direction**
  already found throughout this notebook (more confined to midlatitudes, not deeper into the
  tropics, associates with the more intense ridge). T700 corroborates neither reading. 13 of
  95 events (14%) show a genuine second candidate trough within 50% of the deepest one's
  depth -- a structural feature of this diagnostic, not a March 2026 one-off. **[Section
  12.2]** Widening the candidate search to Section 11's full -5N domain (rather than the
  original, unrelated 20N inner bound) lets all 5 of 5 trough-finding bands agree on the
  deep-tropical reading for March 2026 under `most_equatorward` (crossing 1.5-7.8N), closing
  the one remaining band that previously had no resolvable alternative to its edge-pinned
  value -- consistent with, if a few degrees deeper than,
  `CA_ridging_persistence_back_trajectory.ipynb`'s real kinematic trajectory minimum
  (13.5-20.3N). March 2026's own individual status is still a three-way disagreement
  (old/band_nearest: 52.5N, unremarkable; most_equatorward: 1.5-21.8N depending on band,
  deep) -- but the population-level question this ambiguity was blocking no longer depends
  on resolving it: no version of the diagnostic supports the hypothesis at full-record power.
  **[Extended 2026-12-01, Sections 12.3-12.4] The 12.2 widening was only spot-checked on March
  2026; re-run across all 95 events, `band_nearest`'s one Bonferroni-crossing cell (default band,
  p=0.0123) does not survive (p=0.0444), and `most_equatorward`'s apparent cross-band stability
  was itself a search-window artifact (sign no longer stable across bands). Direction unchanged,
  no test newly significant -- "the null gets cleaner," not "unaffected" as first claimed.**
  **[Extended 2026-12-01, fresh-eyes review, Sections 12.5-13]** Two further checks, both
  resolving clean: a candidate-dedup bug that could under-merge one smoothly-varying trough into
  spurious extra "candidates" (fixed; affected 4/95 events, moved no correlation by more than
  0.005), and whether Z300's unremoved secular trend confounds this sign-sensitive result given
  the outcomes are detrended and the predictor isn't (checked via year-partial-correlation; it
  does not, nothing moves by more than 0.04). Also fixed, separately: a shared stateful bootstrap
  RNG that made reported confidence intervals depend on unrelated earlier cells rather than just
  the data -- a reproducibility issue, not one that affected any rho, p-value, or significance
  call anywhere in the notebook.
- **`CA_ridging_persistence_dt_theta.ipynb`** -- *motivation:* the specific link
  `CA_ridging_persistence_trough_latitude.ipynb` (above) could not test: the user's
  causal chain is equatorward trough reach -> elevated potential temperature on the
  dynamic tropopause (DT theta) -> a warmer, more intense ridge, and DT-theta data
  (`upstream_pv_theta_<year>.nc`) only existed for 2026 until the fetch below. Extends
  that fetch to the full 1990-2026 record (37 years, ~70 GB,
  `job_array_get_upstream_pv_theta.pbs`), builds a CA-box DT-theta standardized-
  anomaly series the same way every other CA-box field in this project is built
  (calendar-day climatology, Theil-Sen-detrended, 2026 scored out-of-sample), and
  tests both links in the chain directly against the full 95-event (48 Z500/47 T700)
  record -- reusing `CA_ridging_persistence_trough_latitude.ipynb`'s trough-latitude
  metrics (independently reimplemented, not imported -- see the fix note below).
  **Status: finished -- neither link in the chain is supported at
  the population level, but March 2026's own DT-theta value is an outright record,
  more extreme in relative terms than its own already-record Z500/T700 anomalies.**
  **[Fixed 2026-11-26]** This notebook had its own independent copy of the same
  unflagged search-window-boundary bug just fixed in
  `CA_ridging_persistence_trough_latitude.ipynb` -- a third instance of that bug
  (the second was a duplicated unweighted box mean in the same companion notebook).
  Numbers below are post-fix.
  Trough reach vs. DT-theta extremity: all 4 pre-registered tests null (p=0.27-0.51),
  sign not even consistent across variables (Z500 weakly negative as hypothesized,
  rho=-0.13 to -0.10; T700 positive, wrong direction, rho=+0.10 to +0.16). DT-theta
  extremity vs. ridge duration/intensity (the "its warmth may be related directly"
  half): also null, all 4 tests (p=0.25-0.96, unaffected by the fix -- this half never
  used the trough-latitude metric). **But March 2026's `peak_dt_theta_sanom`
  = 5.31, against a 1990-2025 historical median of 1.66 and max of 4.53** -- a new
  record beating the old one by 0.78 standardized-anomaly units, a larger relative
  margin than Z500 (beat its own record by 0.43 sigma) or T700 (by 0.70 sigma) cleared
  theirs, making DT theta the single most anomalous diagnostic found anywhere in this
  project's mechanism thread, ahead even of the QRA jet-waveguide ratio's
  100th-percentile reading -- entirely unaffected by the fix, since this specific
  number never used the trough-latitude metric. March is also the unambiguous standout among its own four
  WY2026 episodes on this measure (5.31 vs. 1.26-3.53 for the other three), confirming
  quantitatively what `CA_2026_dynamic_tropopause_diagnosis.ipynb` could previously
  only describe visually (n=4, no historical comparison). **The "interesting wrinkle"
  originally drawn here -- March's trough reach only moderately elevated (60th
  percentile) against its flat-out DT-theta record (100th percentile) -- can no longer
  be stated that way**: the fix found March's own equatorward-extent value is not a
  stable number at all, flipping between the 0th and 4th percentile depending on an
  unrelated trough-finding band choice (see the companion notebook's conclusion for the
  full account). The population-level null result above does not depend on this one
  event's own value, so "trough reach doesn't explain DT-theta extremity" still holds,
  just without the specific March comparison this entry previously leaned on. Joins the
  jet-waveguide structure and gap-trough-depth results as a third case in this thread
  where March is a genuine, measured extreme on a diagnostic without a confirmed
  population-level relationship explaining it. Caveats carried into the conclusion
  below: not yet cross-checked against the project's other live leads (QRA ratio,
  gap-trough depth) for collinearity; DT theta itself carries a modest long-term trend
  (Theil-Sen +0.58 K/decade, 90% CI [+0.02, +1.05]), detrended before standardizing; a
  genuine back-trajectory analysis (Davis's Figs. 9-12) remains the one diagnostic that
  could test the "deep tropical air" claim at the source rather than through this proxy.
  **[Superseded, 2026-11-26]** That back-trajectory analysis now exists
  (`CA_ridging_persistence_back_trajectory.ipynb`) and confirms the deep-tropical-air claim
  directly -- see its entry below.
- **`CA_ridging_persistence_gap_trough_depth.ipynb`** -- *motivation:* a specific
  refinement of a proposed hypothesis ("repeated ridge development plus insufficient
  intervening trough passage matters more than individual-ridge intensity") whose
  other two claims were already established -- repeated development is real and
  record-breaking (`CA_ridging_persistence_season_clustering.ipynb`), intensity is null
  (`CA_ridging_persistence_drivers.ipynb`). The third claim was never actually tested:
  the clustering notebook measured gap *length* only, not whether the circulation ever
  reached genuine trough conditions during those gaps. Builds two gap-depth metrics
  (minimum standardized anomaly reached in the gap; fraction of gap-days at or below
  -1 sigma, symmetric to the ridge-detection threshold) from the standardized Z500/T700
  series already used throughout this project -- no new fetch. **Status: finished --
  the first mechanism in this thread where March's own case supports, rather than
  contradicts, the pattern, though the statistical backing is suggestive, not
  confirmed.** Event-level: gap minimum anomaly predicts the *following* episode's
  duration for Z500 (rho=0.51, p=0.025, n=19) in the hypothesized direction (shallower
  trough -> longer episode); T700 weaker, not significant (rho=0.34, p=0.156). Doesn't
  clear a 4-test Bonferroni bar (p<0.0125). Season-level test (season's weakest trough
  vs. total season episode-days): consistent direction for Z500 (p=0.12-0.24, not
  significant) but T700's fraction-based metric is wrong-signed (rho=+0.21) -- not a
  clean cross-variable confirmation. **But WY2026's own three gaps illustrate the
  hypothesis cleanly:** two of three never reached -1 sigma at all, and the gap
  immediately preceding March (Mar 2-10) was the *shallowest of WY2026's own three
  gaps* (min_sanom=-0.16, 95th percentile shallow) -- immediately followed by the
  19-day record episode. Every prior mechanism in this thread (jet speed, WAF
  convergence/pulses, antecedent snowpack, QRA's jet-waveguide ratio) had March as an
  outlier *against* its own relationship; this was the first where March's case
  aligns with it. *(Note, 2026-11-04: QRA's amplitude and phase-speed measures were
  revised after a bug fix in that notebook and now also align with March's record
  duration -- see that notebook's updated entry above -- so this is no longer the
  *only* mechanism where March's case points the hypothesis-consistent direction, but
  it remains the clearest event-level statistical result of the group.)* Flagged
  explicitly as a lead worth a larger/more rigorous follow-up
  (n=19 is small, doesn't survive correction, T700 doesn't confirm), not a settled
  explanation -- but the most promising candidate this mechanism thread has produced.
  **[Checked 2026-11-26] Three fresh-eyes additions: two reassuring, one that tempers
  the lead's specificity.** A year-clustered bootstrap CI for the Z500 event-level
  result (resampling whole seasons, not individual gaps, since the 19 gaps come from
  only 16 seasons) gives [0.150, 0.756], essentially unchanged from the naive
  gap-level CI [0.105, 0.769] -- the pooled-gap test wasn't overstating its precision.
  March's own gap-shallowness claim also survives being re-benchmarked against real
  historical seasons rather than pooled gaps: comparing WY2026's own shallowest gap
  against the 16-18 real historical multi-episode seasons' own shallowest single gap,
  WY2026 still ranks at the **94th percentile** (Z500) / 83rd (T700) -- a smaller, more
  defensible claim than the original pooled 95th percentile, but it survives intact.
  **But a parsimonious partial-correlation check (adding one control at a time at
  n=19, rather than one multi-predictor regression) found `gap_min_sanom` (trough
  depth) and `gap_days` (gap length) are nearly collinear (rho=-0.84)** -- a longer
  gap mechanically gives the circulation more days to reach a lower minimum, so
  "shallow trough" and "short gap" are close to the same signal here, not two
  independent dimensions of "did the circulation reset." Once gap length is
  partialled out, trough depth's relationship with the following episode's duration
  drops from rho=+0.51 to **rho=+0.30 (90% CI [-0.08, +0.64], no longer excluding
  zero)**, while gap length itself has a similar-magnitude raw relationship
  (rho=-0.44, p=0.062). **[Checked 2026-11-26] The reverse check resolves this
  asymmetrically, not symmetrically -- gap length's relationship turns out to be
  almost entirely mediated by trough depth, not the other way around.** Controlling
  for trough depth, gap length's own relationship with duration collapses to
  essentially nothing (rho=-0.44 -> **-0.01, 90% CI [-0.45, +0.38], dead center on
  zero**) -- a far more complete collapse than trough depth's own partial
  relationship controlling for gap length (which retained rho=+0.30). Knowing a
  gap's length adds essentially nothing once you already know how deep the trough
  got, but knowing the trough's depth still carries a meaningful (if no longer
  strictly significant) signal once the gap's length is already known. This
  modestly favors trough depth over gap length as the more fundamental quantity --
  not conclusively (trough depth's own partial CI still touches zero), but the
  asymmetry points the direction the original hypothesis already favored. "Trough
  depth, specifically" is a more defensible framing than it looked after the first
  partial-correlation check alone, though still short of confirmed.
  **[Added 2026-11-26] A fourth fresh-eyes addition: leave-one-season-out robustness
  check -- the Z500 relationship is broadly present across the record, not a
  few-season artifact, but weak as a genuine out-of-sample predictor, and March still
  breaks far outside what it predicts.** Four checks, no new fetch: (1) a
  leave-one-season-out jackknife shows no sign flips across all 16 single-season
  removals (rho range [0.44, 0.60] vs. the full-sample 0.51), and the single most
  "influential" season (1996) *strengthens* the correlation when dropped, not
  weakens it -- the opposite signature of a result driven by one unusual season; (2) a
  genuine out-of-fold prediction test (fit on 15 seasons, predict the 16th, only then
  correlate predicted against actual) gives rho=0.44 (p=0.059, 90% season-clustered
  CI [0.046, 0.709] -- excludes zero, but cross-validated R^2 is only 0.09, and the
  sign-agreement rate is barely above chance at 53%); (3) splitting by season
  structure shows the same direction in both subgroups -- exactly-2-episode seasons
  (13 seasons, rho=0.54, p=0.057) and 3-episode "repeated" seasons structurally
  closest to WY2026 itself (1990, 2012, 2022; rho=0.78, p=0.069, n=3 too thin to
  bootstrap) -- not a relationship confined to one season type (the 13 fit-period
  seasons with exactly one episode produce no gap at all and are structurally outside
  this test entirely); (4) projecting the full 16-season historical relationship onto
  WY2026 nails its first two inter-episode transitions (Jan to Late Jan/Feb: 7.9d
  predicted vs. 8d actual; Late Jan/Feb to Late Feb: 6.3d predicted vs. 7d actual) but
  misses the March transition by 10.7 days (8.3d predicted vs. 19d actual) -- 2.3x the
  single worst leave-one-out residual anywhere in the 36-year fit-period record (4.7
  days, 2016). **Net: a genuine, broadly-present feature of episode transitions
  across different seasonal organizations, not a peculiarity of WY2026 or a handful
  of unusual seasons -- but a weak population-level predictor (small out-of-fold R^2)
  that still leaves March's own 19-day duration as an outlier even relative to the
  relationship's own documented historical error distribution.** Sharpens, rather
  than resolves, the central open question: a favorable gap structure existed before
  March, consistent with the broader record, but by itself does not get March to 19
  days.
- **`CA_ridging_persistence_shallow_trough_analogs.ipynb`** -- *motivation:* targets
  the unexplained 10.7-day residual above directly. Finds real historical episodes
  whose preceding gap was as shallow as, or shallower than, March's own (gap_min_sanom
  >= March's -0.16, minus a margin) but whose resulting episode had ordinary, not
  record, duration -- then compares their early PV (dynamic-tropopause pressure) and
  Z500 trajectories against March's, reusing the validated diagnostics from
  `CA_ridging_persistence_dt_pressure_evolution.ipynb` / `CA_ridging_persistence_dt_pressure_early_slope.ipynb`.
  No new fetch (the PV/theta fetch already covers 1990-2026). **Status: finished --
  DT-pressure's early trajectory, not Z500's own, differentiates March from genuine
  analogs with equally favorable preceding-gap structure.** Three analogs found: 2004
  (gap_min_sanom=+0.82, even shallower than March's -0.16 -- the single shallowest gap
  on record -- yet only a 9-day following episode), 1990 (-0.31, 6 days), 2003 (-0.47,
  9 days). March's own early (days 0-6) DT-pressure slope is -0.13 (still deepening);
  2004 and 2003 show the *opposite* sign (+0.21, +0.09, both relaxing), consistent with
  `dt_press_early_slope.ipynb`'s logic that a relaxing early trajectory goes with an
  ordinary outcome even after an equally shallow preceding trough. 1990 is a near-null
  case (-0.01, an order smaller than March's -0.13), not a genuine counter-example.
  **Z500's own early trajectory does not discriminate at all** -- all four cases
  (March plus all three analogs) cluster near zero (+0.10, +0.01, -0.03, -0.03) --
  reinforcing from an independent angle that the DT-pressure diagnostic carries an
  early signal the box-mean Z500 series itself does not show as clearly. Net: this
  does not resolve the 10.7-day residual numerically, but gives it a specific, testable
  physical interpretation (2 of 3 analogs' early-relaxing DT-pressure trajectories vs.
  March's deepening one) -- real, if modest, independent corroboration of the
  `dt_press_early_slope` lead beyond the single original Late-Feb-vs-March pairing.
  Caveats stated plainly: n=3 is a small, hand-selected sample (one threshold choice,
  not swept), and this is "2 clear + 1 ambiguous," not 3-for-3 -- a population-level
  test of early-trajectory shape specifically among shallow-gap episodes remains the
  natural next step.
- **`CA_ridging_persistence_gap_dynamics_composite.ipynb`** -- *motivation:* the
  gap-depth results above are scalar CA-box correlations -- this asks the mechanistic
  question directly with a day-aligned dynamical composite (Z300, 300 hPa PV,
  DT-pressure, jet speed/latitude, WAF convergence, 500 hPa T), splitting fit-period
  gaps into those preceding a long (>=8d, n=7) vs. short (<=6d, n=11) following episode,
  aligned both to the start of the gap (post-ridge-end) and its end (pre-onset). No new
  fetch. **Status: finished -- a shallow preceding trough corresponds to a real,
  spatially-coherent, multi-field circulation signature, not just a CA-box-mean
  coincidence, clearest in the days right after the preceding ridge ends.** Three
  independent fields agree in the post-ridge-end window: the SHORT group's Z300 drops
  (-80 to -100m) and 500 hPa T cools (-2 to -3K) while DT-pressure rises (+20 to +40 hPa,
  genuinely relaxing); the LONG group stays flat/warm/blocked on all three. Jet
  speed/latitude show only modest separation; WAF convergence shows none, consistent
  with this project's established WAF nulls. Most of this separation has converged by
  the pre-onset window (Z300 is the one field still separated there). A spatial
  composite confirms the LONG group's trough is genuinely shallower at and upstream of
  the CA box, not a box-mean artifact. **Overlaying WY2026's own three gaps, DT-pressure
  cleanly isolates March's case as more blocked than even the typical LONG composite in
  both windows** -- independent, physically-grounded corroboration of
  `CA_ridging_persistence_dt_pressure_early_slope.ipynb`'s lead and
  `CA_ridging_persistence_shallow_trough_analogs.ipynb`'s historical-analog finding.
  Z300 and T500 are messier at the individual-gap level: all three of WY2026's own gaps
  show a pronounced transient dip-and-recover pattern the smoother population composite
  doesn't capture. Caveats: a per-year (not full-climatology) anomaly convention leaves
  Z300's secular trend unremoved (same caveat as the WAF notebooks); the LONG/SHORT
  threshold is one reasonable choice, not swept.
- **`CA_ridging_persistence_gap_depth_vs_early_slope.ipynb`** -- *motivation:*
  generalizes `shallow_trough_analogs.ipynb`'s 3-case qualitative finding to the full
  fit-period record: for all 19 Z500/T700 gaps, joins trough depth (`gap_min_sanom`)
  with the *following* episode's own early DT-pressure slope
  (`dt_pressure_early_slope.ipynb`'s established method, swept 4-10 days), then tests
  via partial correlation (same method as `gap_trough_depth.ipynb` Section 6b/6c)
  whether either predicts duration independent of the other. No new fetch. **Status:
  finished -- for Z500, the two predictors are genuinely independent and both survive
  controlling for the other; for T700, they're collinear and neither does.** Z500:
  trough depth and early slope are uncorrelated with each other (rho=-0.05 to -0.25,
  never significant across all 7 windows), and both independently predict the
  following episode's duration -- trough depth's partial correlation stays at
  rho=0.46-0.60 (CI excludes zero at 6 of 7 windows) and early slope's at rho=-0.50 to
  -0.57 (CI excludes zero at every window). Notably, the Z500 early-slope raw
  relationship here (rho up to -0.59, restricted to gap-following episodes) is
  considerably stronger than `dt_pressure_early_slope.ipynb`'s own population-wide
  (all events) Z500 null -- not a contradiction (different populations tested), but a
  real, specific finding that the early-slope mechanism may behave differently for
  episodes following another episode in the same season vs. a season's first episode,
  worth its own follow-up. T700: the two predictors are significantly correlated with
  each other at longer windows (rho=-0.49 to -0.57, p=0.01-0.035, 7-10 days), and
  neither partial correlation excludes zero at any window. **March sits at the
  extreme tail of both confirmed-independent Z500 axes simultaneously** -- 95th
  percentile shallowest trough *and* 0th percentile most-deepening early slope among
  the 19 gap-following episodes -- a genuine double extreme (not one extreme counted
  twice, since the axes are confirmed orthogonal), plausibly part of why March
  persisted so far beyond `gap_trough_depth.ipynb`'s single-predictor historical fit
  (which only used trough depth and missed March's duration by 10.7 days). Caveats:
  n=19 is small for a two-predictor model; the 7-window sweep shares one underlying
  series and overlapping ranges, not 7 independent tests; restricted to
  gap-following episodes by construction (says nothing about season-opening
  episodes); the double-extreme framing for March is n=1, not a joint statistical
  test across the record.
- **`CA_ridging_persistence_gap_recovery_rate.ipynb`** -- *motivation:* turns
  `gap_dynamics_composite.ipynb`'s qualitative finding (the long-duration group's
  circulation barely leaves its ridging state during the gap, rather than the
  short-duration group's genuine reset) into an explicit atmospheric-memory scalar:
  `recovery_rate(N) = 1 - sanom(gap_start + N days) / preceding_peak_sanom`, for
  N in {2,3,4,5} days, anchored on the preceding episode's own `peak_sanom`
  (`lib.find_events`'s established field). Guards against the exact window-
  contamination bug `dt_pressure_early_slope.ipynb` found (NaN whenever N >= gap_days,
  applied from the start, not retrofitted). Tests population-wide correlation with
  following-episode duration, partial correlation against `gap_min_sanom` and
  `gap_days` jointly, a leave-one-season-out check, and where WY2026's own three gaps
  land -- then three further checks (fixed-sample lag comparison, spatial pattern
  persistence, separation from next-ridge development) interrogate whether the
  population result should be trusted at face value. No new fetch. **Status:
  finished -- the base population result is real but weak and does not clear
  significance; the three follow-up checks complicate the memory interpretation more
  than they confirm it, and point toward "faster regeneration of the next ridge"
  rather than "passive decay of the old one" as the better-supported framing.** Z500
  `recovery_rate` is wrong-signed at 2 days (rho=+0.41, p=0.095), null at 3 (rho=+0.07),
  and only turns hypothesis-consistent at 4 days (rho=-0.34, p=0.18) and 5 days
  (rho=-0.46, p=0.065) -- never clearing nominal significance. The 5-day result
  survives partial correlation against `gap_min_sanom`/`gap_days` far better than
  `gap_days` itself survived against `gap_min_sanom` (retains 88-96% of its raw
  magnitude vs. `gap_days`'s collapse to rho=-0.01 in `gap_trough_depth.ipynb` Section
  6c) and is direction-stable under leave-one-season-out (no sign flips across 14
  refits, though only 2 of 14 reach p<0.05). T700 shows no signal at any lag.
  **Check 1 (fixed-sample lag comparison) undercuts the "noise at short lags, signal
  at long lags" story that made the lag pattern look coherent**: recomputed on the
  identical 17-event sample at every lag (not one that drifts as short gaps drop out),
  the 2-day result does not weaken, it strengthens and becomes nominally significant
  (rho=+0.506, p=0.038) -- in the wrong direction. **Check 3 (separation from
  next-ridge development) is the most damaging finding**: by day 3, 5 of 6 LONG events
  (83%) already show a rising (rebuilding) local slope vs. 5 of 11 SHORT (45%), widening
  to 60% vs. 9-18% by days 4-5; restricting the recovery_rate-duration correlation to
  only events still unambiguously decaying/flat at day N recovers no clean memory
  signal at any lag (day 2 rho=+0.39 wrong-signed, day 3 rho=+0.69 p=0.083 strongly
  wrong-signed, day 4 rho=+0.06 null, day 5 rho=-0.22 right-signed but n=13, far from
  significant) -- the days-4/5 population signal substantially overlaps with events
  that have already started rebuilding, not ones still passively decaying, meaning the
  signal does not clearly exist *before* the subsequent ridge begins developing.
  `t_min_day` (the gap's own minimum day) is earlier for LONG (median day 8) than
  SHORT (median day 10), consistent with turning around sooner, but LONG's own values
  are bimodal (1, 1, 2, 8, 17, 18, 84), not one clean pattern. **Check 2 (spatial
  pattern persistence) is the clearest partial survivor**: pattern correlation between
  each event's own peak-day Z300 anomaly map and its day-N map (path-box domain) is
  indistinguishable between groups at day 2 (0.304 vs. 0.306) but separates by day 3
  (0.312 vs. 0.172) and day 4 (0.215 vs. 0.095) -- LONG's upper-level pattern does
  decorrelate more slowly, consistent with the residual anomaly staying roughly in
  place rather than the amplitude effect alone being spatially incoherent -- but
  magnitudes are modest (never above ~0.31) and individual-event behavior is not
  uniform (1996 shows the pattern reversing, 1999/2003 show genuine persistence).
  **Net: not a confirmed new predictor; the most defensible reading given all three
  checks is "some long-duration-following gaps regenerate a similarly-located ridge
  unusually early" rather than "the old ridge's anomaly simply persists and fades,"**
  a related but mechanistically distinct claim this notebook did not set out to test
  directly -- a specific, falsifiable follow-up (does earlier regeneration *onset*,
  not amplitude-decay, predict duration?) rather than a resolution. For the record,
  WY2026: March's gap sits at the 29th percentile of `recovery_rate_5d` (correct
  direction, not an extreme); the Late Feb gap (76th percentile) preceded a short
  7-day episode (consistent); the Jan gap (71st percentile) preceded a moderately long
  8-day episode (runs against the grain). The anchor choice (peak- vs.
  last-day-anchored) makes no difference at any lag.
- **`CA_ridging_persistence_two_axis_model.ipynb`** -- *motivation:* a partial
  correlation is not a validated predictive model, and "independent" (uncorrelated)
  does not by itself establish how rare a *joint* extreme is -- this formalizes
  `gap_depth_vs_early_slope.ipynb`'s Z500 orthogonality finding into (1) a bootstrap
  CI on the independence claim plus an empirical (not assumed) joint-tail frequency,
  (2) trough-only/slope-only/both regression models compared by R^2 and AICc, (3)
  leave-one-season-out validation of all three, (4) March's predicted duration and
  residual under each, and (5) a day-aligned box-mean trajectory comparison against
  March's closest real historical analogs. No new fetch. **Status: finished -- the
  combined model is a genuine, validated out-of-sample improvement, but it does not
  explain away March, because March is an outright record on the early-slope axis by
  itself and its full day-by-day trajectory runs more extreme than any historical
  comparator, not just at two scalar summary points.** Bootstrap CIs confirm Z500's
  independence with real uncertainty (CIs wide and straddling zero at every window)
  while T700's CIs now exclude zero at the established 7-10 day windows, a more
  rigorous version of the earlier collinearity finding. The joint-tail count is 0 of
  19 -- but this cannot actually test tail dependence here: March's early slope is
  *already* the single most extreme value in the 19-gap record on its own (marginal
  exceedance 0/19), so the joint count is mechanically forced to 0 regardless of
  dependence structure, a limitation stated explicitly rather than oversold. The
  combined model roughly doubles in-sample R^2 (0.475 vs. 0.25) and, critically,
  *also* wins out-of-sample (leave-one-season-out R^2=0.221, out-of-fold rho=0.645,
  p=0.0029, vs. 0.04-0.09/0.31-0.44 for either predictor alone) -- real predictive
  skill from combining genuinely independent information, not an in-sample
  partial-correlation artifact. March's predicted duration improves from 8.3
  (trough-only) to 10.3 days (both), but relative to each model's *own* historical
  error scale the miss is unchanged (2.24x vs. 2.27x the worst leave-one-out residual)
  -- better in absolute days, equally anomalous relative to what the improved model
  itself would consider normal. The three closest historical analogs on the joint
  rank axis (1990, 2022, 2016; durations 6/10/12 days) all had ordinary outcomes, and
  none approaches March's actual circulation trace: March's Z300 rises continuously to
  +2.9 by day 8 (above even the long-duration composite mean), while its DT-pressure
  deepens to -2.0 to -2.1 by days 5-6 (more blocked than the long-duration composite
  throughout nearly the entire window) -- March separates from every historical
  comparator continuously through the post-onset window, not just at the early-slope
  diagnostic day. Caveats: n=19 throughout; the joint-tail null is explained by one
  marginal already being a sample record, not an independent rarity confirmation;
  Section 6 is scoped to box-mean trajectories, not full spatial composite maps (the
  natural next step if this separation is worth characterizing spatially); "closest
  historical analog" is a rank-distance choice, not a formal clustering method.
- **`CA_ridging_persistence_matched_analog_divergence.ipynb`** -- *motivation:*
  `two_axis_model.ipynb` Section 6 showed by eye that March's Z300/DT-pressure
  trajectory separates from its three matched analogs (1990, 2022, 2016 -- closest on
  both trough depth and early DT-pressure slope jointly) "continuously through the
  post-onset window," but never pinned down *when*. This notebook answers that
  directly: day-by-day absolute difference between March and the 3-analog mean (and
  each analog individually), measured against each field's own day-to-day noise scale
  (std of first differences, full 1990-2026 record) -- the same yardstick
  `CA_ridging_persistence_late_feb_vs_march.ipynb` used for its own divergence-day
  question. Reuses the exact CA-box Z300/DT-pressure series and the exact three
  analogs, zero new fetch. **Status: finished -- both fields independently identify
  day 5 since onset as the divergence point, using a persistence-robust (not
  end-of-window) criterion; the result is cross-validated by an independent analysis
  elsewhere in this project landing on the same window.** Days 0-4 show March tracking
  the 3-analog mean within about 0-1 noise units (sign even flips at day 3 -- March
  briefly sits *closer* to normal than the analogs do); the circulation gives no clean
  early warning. At day 5 both Z300 and DT-pressure cross 1x their own noise scale and
  stay exceeded for at least 3 consecutive days (a stricter "exceeded through the end
  of the window" rule was tried first and rejected -- it flagged DT-pressure as never
  persistently diverging at all, an artifact of this diagnostic's own known day-to-day
  volatility, not a real absence of signal). **Z300's divergence is clean and
  one-way**: 100% of remaining days exceed threshold from day 5 onward, widening from
  +0.95 to +2.24 by day 7 before narrowing only slightly by day 11. **DT-pressure's is
  real but noisier**: the fraction of remaining days exceeding threshold peaks at 71%
  at day 5, dips to 33% by day 9 (one reversion toward the analog mean), then partially
  recovers. **All three analogs converge on day 4-5 individually, not just in the
  pooled mean** -- 2022 at day 4, 1990 and 2016 at day 5 -- so the result is not an
  averaging artifact. The 2016 analog (whose own 12-day following episode is the
  longest and closest in duration to March's 19) still diverges on this timeline
  despite tracking qualitatively closer to March's shape than the other two (peak
  Z300 1.66 vs. March's 2.81; most-blocked DT-pressure -1.27 vs. March's -2.12).
  **Cross-check: `CA_ridging_persistence_gap_dynamics_composite.ipynb`'s
  independently-constructed LONG-vs-SHORT composite (different population, different
  alignment -- post-ridge-end there vs. post-onset here) found its own separation
  emerging in the days 3-6 range** -- two different methods agreeing on when the
  circulation commits to March's extreme path, stronger evidence for day 5
  specifically than either analysis alone. Net: the record duration is not visible as
  an early, persistent signal; the commitment point is day 5, visible simultaneously
  in an upper-level height field and an independent PV-based diagnostic. What
  happens meteorologically around March 16 (day 5 of the March 11 onset) is the
  natural next question this notebook does not itself answer.
- **`CA_ridging_persistence_circulation_hazard.ipynb`** -- *motivation:* every prior
  notebook in this sub-thread reduces an episode to one or two scalar summaries
  (trough depth, an early-window slope); none asks the more direct dynamical
  question of how the day-by-day circulation state relates to the probability an
  episode ends the next day. Reframes "does March show slower decay, continued
  deepening, or delayed unblocking" as a genuine discrete-time survival/hazard
  question, pooled over every day of every historical episode (not one row per
  episode -- n is now ~325-400 event-days, not 19-48 episodes). Builds one row per
  (episode, days-since-onset `t`): DT-pressure anomaly level, its trailing 3-day
  slope, the event-defining variable's own level, and a binary "is this the last
  day" outcome; fits a pooled logistic hazard model with standard errors clustered
  by episode; validates with leave-one-season-out against a duration-only baseline;
  applies the fit-period model to March's own day-by-day trajectory. No new fetch
  (reuses the DT-pressure/PV pipeline and full event record). **Status: finished --
  March's termination is best described as repeated reinforcement/delayed
  unblocking, neither slow decay nor continuous deepening, and circulation state
  adds real out-of-sample termination signal beyond pure elapsed time.** The pooled
  hazard model achieves in-sample AUC=0.877 (Z500) / 0.844 (T700), and this survives
  leave-one-season-out validation: out-of-fold AUC rises from 0.825 to 0.861 (Z500)
  and 0.806 to 0.823 (T700) versus an elapsed-time-only baseline, with a matching
  log-loss improvement in both cases -- circulation state is not an in-sample
  duration-dependence artifact. Caveat: no single coefficient among `dt_level`/
  `dt_slope3` individually clears p<0.05 in the pooled fit; only `t` and the
  event-defining variable's own level do, consistent with the predictive gain
  coming from the combination (the LOSO AUC/log-loss gain, not the per-coefficient
  significance column, is the right evidence here). March's own DT-pressure
  trajectory is not monotonic in either direction: it relaxes toward a local
  maximum around day 3-4, deepens sharply back to a trough near day 6 (~-2.0 to
  -2.1 sigma), relaxes again toward day 10-11, deepens a second time to the
  episode's single deepest point around day 12-13 (~-2.4 sigma, more blocked than
  at any other time in the full 19 days), and only then relaxes toward termination
  near day 18-19. The predicted-hazard trajectory makes the dynamical consequence
  explicit: through days ~4-9 the model's hazard (driven by actual circulation
  state) sits visibly *below* the elapsed-time-only baseline hazard -- the deep
  trough is actively holding termination probability down -- and only breaks
  decisively upward starting around day 9-11; the second deepening pulse near day
  12-13 produces only a small, temporary dip in an already-high and still-rising
  hazard, not another full suppression episode like the first. Both variables agree
  qualitatively (hazard reaching 0.998 Z500 / 0.928 T700 on the actual final day).
  This sharpens, at the within-episode scale, the same "regeneration rather than
  pure decay" picture `gap_recovery_rate.ipynb` found between episodes and
  `gap_dynamics_composite.ipynb` found in its post-ridge-end composite: March looks
  less like a circulation feature that failed to decay, and more like a regime that
  kept re-generating blocked conditions each time a relaxation began, until elapsed
  time eventually won out.
- **`CA_ridging_persistence_blocking_object_tracking.ipynb`** -- *motivation:* every
  prior spatial diagnostic in this project is Eulerian (a fixed CA box or fixed grid
  point, averaged or sampled through time); none directly tests the recurring
  question of whether March's persistence is one standing feature sitting still for
  19 days or a continuously evolving pattern that stays spatially coherent near
  California without being stationary. Tracks the Z300 blocking anomaly as a
  connected spatial object (`scipy.ndimage.label` on an anomaly field thresholded at
  the fit-period CA-box Z300 standard deviation, 132.9m) through its full life
  cycle: area, centroid, peak amplitude, zonal/meridional geometry, and day-to-day
  centroid displacement. Scoped as a focused five-case comparison (March's 19-day
  episode, the preceding Late Feb 7-day episode, and the three closest historical
  analogs from `two_axis_model.ipynb`: 1990, 2022, 2016), not a population-level
  tracking run. No new fetch. **Status: finished -- March is distinguished less by
  peak amplitude than by sustained spatial coherence: it is the only case whose
  object remains continuously trackable for nearly the whole episode while still
  visibly evolving in area, amplitude, and shape.** Two real bugs were caught before
  any result could be trusted: (1) a broken numpy broadcast in the grid-area
  function that crashed object selection outright; (2) a first working version with
  no temporal-continuity constraint produced unphysical 20-85 deg/day centroid
  jumps -- on days with no coherent CA-adjacent feature, the "nearest object to the
  CA box" was often an unrelated, remote Gulf-of-Alaska or western-Pacific ridge
  (this silently inflated the 1990 analog's reported amplitude to 608m, nearly
  double March's own peak, before being traced to a misidentified object and fixed
  with a previous-day-centroid continuity constraint plus an eastern-Pacific seed-day
  sub-domain gate). After both fixes: March's object is found on 18 of 19 days
  (95%); Late Feb on 5 of 7 (71%); the 2022 analog on 7 of 10 (70%); the 2016 analog
  on 7 of 12 (58%); the 1990 analog on 1 of 6 (17%, essentially never forms a
  trackable object at all). March's own peak amplitude (mean 257m, max 353m) and
  area (mean 4.0x10^6 km^2) are not the most extreme in the comparison set -- 2022
  reaches a higher peak amplitude (max 466m) -- but 2022's object spends much of its
  life well north of the CA box (43-50N vs. March's 35-43N) and is trackable only
  70% of the time, while March's stays compact and close to California (centroid
  longitude 221-247E, almost entirely within or adjacent to the 235-246E CA box) for
  95% of its life, visible directly on the centroid-track map as a compact,
  continuously-connected loop versus the other cases' sparse, high-latitude, or
  disconnected tracks. March's object still clearly evolves, not sits still: area
  ranges over a roughly 15-fold span (5.1x10^5 to 7.6x10^6 km^2), amplitude from 172
  to 353m, aspect ratio from 0.86 to 3.15, and the centroid drifts a net +23.4 deg
  longitude (56.0 deg cumulative path length over 19 days). Answer to the motivating
  question: March's persistence looks like a single, continuously-evolving, and
  critically *continuously re-identifiable* object, not a frozen stationary feature
  and not a sequence of unrelated disturbances that merely happen to look similar.
  Caveats: the absolute-meters threshold is a deliberate simplification (no full
  gridded climatology, consistent with every other spatial notebook in this
  project) and inflates the apparent weakness of lower-detection-rate comparison
  cases to some degree; the continuity/seed-domain constraints are reasonable but
  not derived from a published tracking algorithm; this is a five-case comparison,
  not a population-level tracking study.
- **`CA_ridging_persistence_reinforcement_pulse_crosscheck.ipynb`** -- *motivation:*
  `circulation_hazard.ipynb` found two renewed-deepening pulses in March's CA-box
  DT-pressure trajectory (days ~6 and ~12-13), and `blocking_object_tracking.ipynb`
  independently tracked the gridded Z300 anomaly as a spatial object over the same
  episode, but neither notebook checked whether the two diagnostics agree on timing.
  If a PV-based CA-box diagnostic and a gridded-height-field object-tracking
  diagnostic -- different fields, different pipelines -- independently mark the same
  days as reinforcement turning points, that is much stronger evidence than either
  alone; if they disagree, that is an honest complication worth reporting. Single-
  year loads only (March 2026), reusing the exact fixed object-tracking function
  and threshold from `blocking_object_tracking.ipynb` and raw (non-standardized)
  DT-pressure -- standardization does not change which days are local extrema over
  a 19-day window, so it is not needed for a pure timing comparison. **Status:
  finished -- the two independent diagnostics agree closely: visually, the two
  series run as near-mirror images of each other through nearly the entire episode,
  not just at the two flagged pulses, and every DT-pressure reinforcement minimum
  is matched by an independent Z300 amplitude maximum within 1 day.** DT-pressure's
  deepest point (day 13, 140.4 hPa, deeper even than day 6's 147.1 hPa) and its
  first pulse (day 6) are each matched by a Z300 amplitude local maximum at day 14
  and day 5 respectively (lag +-1 day); Z300 area's local maxima (days 1, 5, 12)
  catch the same two pulses with the same 1-day lag. The relaxation side is only
  partially corroborated, and honestly so: the first two relaxation attempts (days
  3, 11) are matched almost exactly (lag -1, 0), but the later relaxation signals
  (days 14, 17) have no close Z300 counterpart -- inspecting the raw Z300 amplitude
  series directly shows it declining continuously through days 15-18 toward
  termination, an object that shrinks and weakens rather than oscillating a second
  time, not a contradiction of the DT-pressure signal. This raises confidence that
  the two reinforcement pulses are a real circulation feature of March's episode
  rather than an artifact of DT-pressure's own known day-to-day volatility (a
  caveat raised explicitly in `gap_dynamics_composite.ipynb`). Caveats: single-case
  (March only), not a population-level validation of how tightly these two fields
  generally co-vary; a +-2 day lag tolerance is generous given only 3-4 extrema per
  series; inherits `blocking_object_tracking.ipynb`'s own threshold/climatology
  simplifications.
- **`CA_ridging_persistence_day5_dipole_intensification.ipynb`** -- *motivation:*
  `CA_ridging_persistence_matched_analog_divergence.ipynb` pinned March's divergence
  from its three matched analogs to day 5 since onset (March 16); `circulation_hazard.ipynb`
  and `reinforcement_pulse_crosscheck.ipynb` independently confirmed a real renewed-
  deepening pulse around the same days from two different box-mean/object-amplitude
  diagnostics. None of the three looked at what the upstream *spatial pattern* actually
  looked like when it happened, or whether it involved one feature or two. Daily
  Z300/DT-pressure/wind/WAF maps for March 13-18, 2026, no new fetch. **Status:
  finished -- a first visual pass suggested two ridges (one over the central Pacific,
  one near California) merging into one block, but a quantitative check overturns
  that: the saddle between them deepens continuously rather than filling in -- a
  ridge-trough dipole (omega-block-like) intensification, not a merger, and not
  wave-activity-flux-driven reinforcement.** Tracking each ridge center's own
  amplitude plus the Z300 anomaly along the straight-line transect connecting them:
  the saddle goes from -58m (day 4) to -147m (day 5) to -224m (day 6) to -309m (day
  8), deepening continuously as the California-adjacent ridge itself grows from +139m
  (day 3) to +292m (day 5) to +298m (day 6), still +239m at day 9 -- both halves of
  the dipole strengthen together, the signature of an intensifying standing-wave
  pattern, not one feature absorbing or overpowering the other. **None of the three
  matched analogs sustain this**: 1990's CA-adjacent ridge collapses after day 4
  (+155 to -134 by day 6, consistent with its 6-day duration); 2022's stays flat
  throughout (+54 to +101, its saddle deep but static, not actively deepening); 2016's
  fluctuates in a moderate band (+47 to +141) without comparable amplitude or a
  monotonic saddle trend. March is the only one of the four cases where both ridge
  and flanking trough strengthen together, persistently, across days 3-9. **WAF
  convergence shows no pulse coincident with the event** (CA-box and path-box series
  stay small and sign-alternating through March 13-18), consistent with -- not
  newly contradicting -- this project's prior refutation of upstream wave
  reinforcement (`CA_ridging_persistence_dt_pressure_mechanism.ipynb`): this looks
  like in-place amplification of an existing pattern, not new wave energy arriving
  from upstream. The underlying jump is sharp, not gradual: CA-box Z300 rises +88m in
  a single day (March 15 to 16) and DT-pressure drops 28 hPa over the same span. Net:
  gives the open mechanism question a specific, falsifiable physical answer for the
  first time -- not an exceptional upstream trigger, not a merger, but a standing
  ridge-trough dipole intensifying in place and sustaining itself for days, a
  behavior none of the three best-matched historical analogs exhibit -- without
  explaining *why* March's dipole intensified while the analogs' did not, which
  remains open.
- **`CA_ridging_persistence_day12_13_pulse_mechanism.ipynb`** -- *motivation:*
  `day5_dipole_intensification.ipynb`'s detailed spatial tracking stops at day 9;
  `circulation_hazard.ipynb` and `reinforcement_pulse_crosscheck.ipynb` independently
  found a second, deeper reinforcement pulse around days 12-13 (March's single
  most-blocked day in the whole record) that neither notebook examined spatially.
  Reuses `day5_dipole_intensification.ipynb`'s exact methodology (DT-pressure, WAF,
  ridge-center/saddle-transect diagnostics) verbatim for direct comparability: extends
  the same fixed ridge-center points through day 16, adds spatial maps for days 10-15,
  extends the WAF convergence series, and re-identifies ridge/trough centers from a
  day-10 baseline as a check on whether the original fixed points still track the
  right feature. No new fetch. **Status: finished -- the second pulse is NOT a simple
  continuation of the day-5 dipole: the original upstream ridge has been replaced by
  a displaced trough system by day 12-13, and unlike day 5, this pulse coincides with
  a real WAF convergence spike -- the single largest value in the whole episode.**
  The fixed day-2 upstream point's own Z300 anomaly collapses from +444m (day 3) to
  +46m (day 13) and goes negative by day 16 -- it is sitting inside a new trough, not
  a weakened ridge -- while the CA-adjacent point holds up much better (peaks +298m
  day 6, dips to +167m day 10, a modest secondary bump to +233-234m at days 12-13).
  The saddle between the two original points reaches its deepest value in the whole
  record at day 13 (-324m), but mechanically this is because the upstream endpoint has
  been overtaken by a new disturbance, not because both halves of a standing dipole
  intensify together as at day 5 -- confirmed visually in the spatial maps (the
  original upstream star sits inside an unambiguous trough by day 12-13) and
  numerically by re-identifying centers from a day-10 baseline (7.8-11.5 degrees
  displaced from the originals, at a much higher upstream amplitude). CA-box WAF
  convergence is small and sign-alternating through day 11 (consistent with no pulse
  at day 5), then spikes to +12.8 (x1e-5) at day 13 and stays elevated through day 15
  -- a real, single-case difference from the first pulse's null WAF signature. Net:
  the two pulses differ in character -- the first looks like in-place amplification
  of an existing standing pattern, the second more like a new disturbance arriving --
  sharpening, not contradicting, the picture that March's persistence is a sequence of
  related but distinct reinforcement episodes rather than one static feature holding
  steady throughout. Caveats: this is a single-case, single-pulse WAF observation and
  does **not** reopen `CA_ridging_persistence_drivers_waf.ipynb`'s population-level
  null (WAF convergence does not predict duration across the 47-48-event record); the
  ridge-center/transect method is less suited to a displaced-feature scenario than to
  the in-place intensification it was designed for, which is exactly why the
  day-10 re-identification check and spatial maps were needed rather than trusting
  the fixed-point series alone.
- **`CA_ridging_persistence_dipole_bilateral_coherence.ipynb`** -- *motivation:*
  `day5_dipole_intensification.ipynb` found March's day-5 ridge-trough dipole
  intensifies while none of the three matched analogs sustain it, but left open *why*.
  Tests two candidates with data already on hand: (1) external forcing/moisture --
  does WAF or upstream IVT (`viwve`/`viwvn`, already fetched) show a distinguishing
  pulse; (2) bilateral structural coherence -- does March's *trough*, not just its
  already-amplifying ridge, form a genuinely persistent object, the same question
  `blocking_object_tracking.ipynb` already answered for the ridge side (95% trackable)
  but never asked of the trough. **A first attempt at (2) using simple nearest-minimum
  tracking failed outright** -- it lost the real trough and locked onto an unrelated
  feature (briefly flipping sign entirely) on exactly the day that mattered, the same
  continuity failure `blocking_object_tracking.ipynb` already diagnosed and fixed for
  the ridge; reusing that notebook's fix (connected-component labeling matched to the
  *previous day's own centroid*, not a fixed box) resolved it. No new fetch. **Status:
  finished -- March's trough is the only one of four cases to form a continuously
  trackable object, the trough-side mirror of the ridge-side finding; WAF shows no
  forcing pulse. [Added 2026-11-27] Moisture flux convergence, tested properly rather
  than by IVT magnitude alone, adds a real but narrower lead: not uniquely strong or
  long, but uniquely timed to precede/coincide with the ridge's amplification rather
  than follow its collapse.** March's trough
  object is found on 10 of 10 days tested, moving only 3.4 deg/day -- genuinely
  quasi-stationary. None of the three analogs come close: 1990's trough is found on 8
  of 10 days but shrinks continuously (13,028 to 29 pixels) and vanishes by day 8,
  consistent with that episode's own collapse at day 6; 2022's trough is found on only
  **1 of 10 days** -- it essentially never forms a coherent object near the expected
  location at all; 2016's is found on 7 of 10 days but discontinuously (missing days
  2, 5, 6), jumping 7.5 deg/day when present. March's distinguishing feature is not a
  stronger ridge or deeper trough in isolation, it is that **both halves of the dipole
  independently achieve sustained coherence**, which no analog manages for both halves
  simultaneously (and 2022 manages for neither). WAF convergence shows no pulse
  coincident with the intensification (established in the source notebook), consistent
  with bilateral coherence rather than new wave energy arriving from upstream.
  **[Added 2026-11-27] The moisture lead was re-tested properly with flux
  *convergence*, not box-mean IVT magnitude, and survives in a narrower, more specific
  form.** `MFC = -(d(viwve)/dx + d(viwvn)/dy)` (same spherical-derivative convention as
  this project's WAF code) shows March has a 3-consecutive-day positive (accumulating)
  run at days 3-5 -- but **so does the 1990 analog**, at days 5-7, same length,
  comparable peak magnitude (+3.51 vs. March's +1.88) -- raw magnitude/duration alone
  do not distinguish March. **Timing relative to each case's own ridge evolution does**:
  March's convergence run arrives *during* the ridge's amplification phase (CA-ridge
  center +139m to +298m over days 3-6) and is immediately followed by the sharpest
  *divergence* of March's own series (-4.17, day 6) right as the ridge matures -- a
  physically coherent sequence. 1990's convergence run arrives *after* its ridge has
  already collapsed (CA-ridge center already -134m by day 6) -- the opposite temporal
  relationship. 2022 and 2016 show no sustained convergence episode at all (longest
  runs: 1 day each). Net: it is the timing of convergence relative to the ridge's own
  life cycle, not the existence or size of a convergence event per se, that
  distinguishes March -- narrowing, without fully confirming, this project's
  already-partial back-trajectory warm-conveyor-belt finding (2 of 6 seeds) to a
  specific 3-day window. Net overall: a descriptive, not yet causal, answer --
  bilateral structural persistence distinguishes March from its analogs, but why
  March's trough specifically managed to cohere where the analogs' didn't remains
  open, with the MFC-timing coincidence the one candidate lead surfaced here, not a
  confirmed mechanism. **[Added 2026-11-27] Tested against the full population, the
  moisture-convergence-timing lead does not generalize as a scalar predictor, and
  March is not an outlier on either construction tried.** Two operationalizations of
  "convergence early, divergence later" against the full 48-event 1990-2026 Z500
  record, no new fetch: `mfc_early_slope` (linear slope of MFC over a duration-capped
  days-0-6 window) gives rho=-0.192 (p=0.192, n=48, 90% CI [-0.417, +0.061]) --
  correct direction, not significant, March at the 71st percentile (not extreme).
  `mfc_pre_post_diff` (mean MFC before vs. after each episode's own peak-intensity
  day) gives rho=+0.204 (p=0.185, n=44, 90% CI [-0.056, +0.422]) -- same tier, March
  at the 39th percentile, actually below the population median in the hypothesized
  direction. Both are direction-stable under leave-one-season-out (no sign flips
  across 29 refits for either) -- consistent with a real but weak population-wide
  tendency, not noise -- but neither clears even nominal significance, and neither
  places March in an extreme tail. The narrow 3-day hump (days 3-5 positive, sandwiched
  between a divergent start and a divergent crash) that distinguished March in the
  4-case comparison gets diluted by both a linear slope and a whole-window pre/post
  average, which is the specific reason this doesn't survive generalization cleanly.
  Net: the moisture lead is real and consistently-signed under every construction and
  robustness check tried, but it is population-level null and March is not an
  outlier on it -- a meaningfully more modest conclusion than the 4-case comparison
  suggested on its own, and the same evidentiary tier as several other weak-but-real
  leads elsewhere in this project. Caveats: n=4 (single case vs. three analogs) for
  the original comparison, not population-level; the -150m threshold and 12-degree
  max-jump are reasonable, not objectively derived, choices, the same caveat
  `blocking_object_tracking.ipynb` carries for its own threshold; MFC is a CA-box
  mean, not linked to actual latent heating or precipitation the way the
  back-trajectory notebook's own seeds were; the population test used two specific
  scalar constructions of "early convergence, later divergence," not an exhaustive
  search over possible operationalizations.
- **`CA_ridging_persistence_late_feb_trough_coherence.ipynb`** -- *motivation:*
  `dipole_bilateral_coherence.ipynb` found March's trough is the only one of four cases
  (itself plus three historical analogs) to form a continuously trackable object -- but
  this project's own most-repeated open question is sharper than "vs. historical analogs":
  why did March run 19 days rather than relaxing like Late Feb, which sat in the identical
  persistent NW-Pacific background regime just three weeks earlier, explicitly flagged
  "that remains open" in several places. Late Feb is a far more tightly-matched comparison
  than any external analog (same season, same background state, same source region), yet
  the bilateral-coherence trough tracker had never been applied to it. Reuses the exact
  tracker verbatim (Z300 anomaly < -150m, continuity-constrained, 12-deg max jump), with
  Late Feb's own seed box chosen by direct visual inspection of its day-0 Z300 field (shown
  before running the tracker, not guessed by analogy to March). No new fetch. **Status:
  finished -- Late Feb's own trough fails to cohere exactly the way the historical analogs'
  did, and it fails in close step with Late Feb's own 7-day lifetime, not arbitrarily --
  the clearest answer yet to "why not Late Feb."** March's result reproduces the original
  notebook almost exactly (10/10 days, 3.37 vs. the original's 3.4 deg/day), confirming
  faithful reuse. Late Feb's trough shrinks continuously from 6997 pixels (day 0) to just
  109 by day 5, is not found at all on days 6-7 -- precisely the two days bracketing its own
  episode's end -- and when an object reappears at day 8 it is at a totally different
  location (10-15 degrees north/west) and more than 10x larger, the signature of an
  unrelated feature entering the search window, not a continuation. This is the same
  documented pattern as the 1990 analog's collapse, not March's. March's own trough, by
  contrast, dips to a comparable local minimum around days 4-5 (4,343-4,407 pixels) but then
  recovers to 13,070-15,361 by days 6-9 with no gap -- the same relaxation-then-
  reinforcement shape `circulation_hazard.ipynb` and `day5_dipole_intensification.ipynb`
  already found in other diagnostics, now visible directly in the trough object's own area.
  Net: both episodes' troughs decay similarly through their first 4-5 days -- they are not
  obviously different at onset -- but Late Feb's continues to extinction exactly as its
  episode ends, while March's reverses just before the same fate; *why* March's trough
  specifically recovered remains open (no triggering mechanism identified here), but the
  divergence is now shown directly in this project's most tightly-matched comparison case,
  not only against external historical analogs. Caveats: Late Feb's seed box is a single
  analyst's visual judgment call, not automated; n=2 direct cases here, interpreted jointly
  with the three analogs' already-published results, not a population-level test; inherits
  the same threshold/max-jump caveats as `dipole_bilateral_coherence.ipynb` and
  `blocking_object_tracking.ipynb`.
- **`CA_ridging_persistence_trough_coherence_population.ipynb`** -- *motivation:*
  `dipole_bilateral_coherence.ipynb` and `late_feb_trough_coherence.ipynb` found a clean
  case-study contrast (n=5: March, Late Feb, 1990, 2022, 2016) in trough-object
  persistence, but both relied on hand-picked seed boxes -- `late_feb_trough_coherence.ipynb`
  explicitly notes this "is a single analyst's judgment call, not automated," which cannot
  scale to the full 48-event record. Builds an automated, objective seeding rule instead:
  the connected component (Z300 anomaly < -150m) nearest to a single fixed reference point
  (45N, 205E, the rough mean of the hand-picked boxes already used project-wide), tried at
  onset and up to 5 days later if nothing is found, then tracked forward with the existing
  continuity constraint -- same tracker as `dipole_bilateral_coherence.ipynb`, reused
  verbatim, just auto-seeded. **Validated against all four already-published cases before
  trusting it on 44 new ones: reproduces March (10/10, 3.37 vs. 3.4 deg/day), 1990 (8/10,
  7.09 deg/day, exact), and 2016 (7/10, 7.49 deg/day, exact) exactly, and for 2022 (whose
  hand search barely found anything, 1/10) returns the same near-total absence.** No new
  fetch. **Status: finished -- trough-object coherence does not survive generalization to
  a population-level predictor of duration; the two natural scalar constructions derived
  from the identical tracker even point in different directions.** `trough_days_found`
  (days 0-9 with a trackable object) vs. duration: rho=-0.124 (p=0.401, n=48), 90% CI
  [-0.356, +0.121] -- **wrong-signed**. `trough_mean_disp` (displacement once found) vs.
  duration: rho=-0.086 (p=0.565, n=47), 90% CI [-0.331, +0.169] -- correctly-signed (more
  quasi-stationary associates with longer duration) but equally weak. Both direction-stable
  under leave-one-season-out (no sign flips across 29 refits each) -- a real but negligible
  population tendency, not noise, but neither clears even nominal significance. **Why the
  case-study contrast doesn't carry over: most episodes already have a nearby trough most
  of the time.** Fit-period median `trough_days_found` is 8 (IQR [6,9]); March's own 10/10
  sits at only the 79th percentile, with ten other fit-period episodes also scoring a
  perfect 10/10. "Some trough exists nearby" is commonplace, not the rare, distinguishing
  property the 4-analog comparison (which specifically selected gaps matched on trough
  depth and early DT-pressure slope, a narrower subset) made it look; March's displacement
  score (13th percentile, genuinely among the most stationary) is a more extreme individual
  data point but still doesn't translate into a population relationship. Net: joins
  `dipole_bilateral_coherence.ipynb`'s own MFC-timing refinement as this project's fourth
  lead (after `gap_days` vs. `gap_min_sanom` and `recovery_rate`'s lag-dependence) to show
  the same pattern -- a clean, decisive-looking small-n contrast that substantially weakens
  once tested at population scale. The case-study findings themselves are not wrong (March's
  trough genuinely is more persistent than its three matched analogs' and Late Feb's), but
  trough coherence is not a reliable population-level *predictor* of duration. Caveats: the
  fixed reference point, 20-deg radius, -150m threshold, and 12-deg max-jump are reasonable,
  not objectively derived, choices inherited from the original hand-tuned four-case
  comparison; a fixed 10-day window was used for every episode regardless of its own
  duration (not contamination-prone the way a box-mean predictor's window would be, since
  coherence is measured through the trough's own future, but a window-length sensitivity
  sweep was not performed); `trough_mean_disp` drops the one event found only once (n=47
  of 48).
- **`CA_ridging_persistence_recovery_march_vs_latefeb.ipynb`** -- *motivation:* every
  prior March-vs-Late-Feb comparison in this sub-thread tested one diagnostic at a time
  (trough-object area only: `late_feb_trough_coherence.ipynb`; trajectory-based moisture
  only: `500hpa_dense_ensemble.ipynb`) -- none applied this project's full spatial
  toolkit (Z300/wind, DT-pressure/WAF, moisture-flux convergence, the ridge-trough
  saddle diagnostic) side by side to the two episodes at the same days, the comparison
  this project's most-repeated open question actually calls for. Reuses every validated
  piece of code from this sub-thread verbatim; evaluates both episodes at the *identical*
  fixed reference points already established for March specifically
  (`day5_dipole_intensification.ipynb`'s upstream-ridge and CA-adjacent-ridge points)
  rather than re-picking Late-Feb-specific "optimal" boxes, a deliberate choice to avoid
  the subjective-box-tuning risk this sub-thread's own trough-coherence work was built to
  avoid. No new fetch. **Status: finished -- Late Feb is not inert: it attempts its own
  ridge-trough dipole re-intensification around days 1-4, closely paralleling March's
  early build-up, but the attempt fails and reverses starting day 4-5 while March's
  succeeds and continues; the clearest concrete correlate of the asymmetry is upstream
  wave amplitude, not local forcing.** Z300/DT-pressure box-means agree cleanly: both
  episodes look similar at onset (days 0-2), Late Feb's Z300 peaks early (day 4, +172m)
  then decays to near-zero by day 7-9 while its DT-pressure relaxes sharply from day 5
  into genuinely unblocked territory (+53.7 hPa by day 7); March dips to its own low
  point at day 3 (+99m, briefly *weaker* than Late Feb's contemporaneous value) then
  surges to +250-302m by days 5-9 while its DT-pressure deepens from day 4 to its single
  most-blocked value (-86.7 hPa) at day 6 -- confirmed visually in the spatial maps, not
  a box-mean artifact (day 6 shows an isolated, intense trough dominating the CA-adjacent
  region for Late Feb vs. a large, intense ridge for March). **The ridge-trough dipole
  diagnostic reframes the open question as "sustained vs. aborted," not "intensification
  vs. none":** Late Feb's own saddle shallows substantially over days 1-3 (-420m to -88m)
  while its CA-center rises (109m to 163m by day 4) -- a genuine attempted build-up
  closely paralleling March's -- but it reverses starting day 4-5: CA-center falls to a
  genuinely negative -25m by day 7 (a true sign flip) as the saddle re-deepens to -259 to
  -285m. March's analogous attempt, beginning around day 3-4, does not reverse: CA-center
  climbs to 298m by day 6 and stays strongly positive through day 9. **The far-upstream
  reference point (54.2N/170E) is dramatically stronger throughout March's episode than
  Late Feb's**: March runs 342-457m across all 10 days (never below 300m); Late Feb runs
  18-204m at the *identical* fixed point across the same days (often below 100m) -- a
  factor of 2-4 weaker throughout, not just during the critical transition, despite both
  episodes being classified as the same persistent NW-Pacific regime
  (`dt_pressure_evolution.ipynb`) -- a real, measurable difference in the broader wave
  pattern's amplitude, and a specific, falsifiable candidate for why March's attempted
  recovery had more standing-wave support to draw on. WAF convergence shows no clean,
  sustained pulse distinguishing either episode's critical transition days, consistent
  with this project's standing refutation of active wave-energy injection. MFC shows a
  difference in character, not magnitude: Late Feb's single-day spike (day 1, +14.3) is
  larger than anything March reaches, but arrives early (3 days before its own Z300 peak)
  and is followed by eight consecutive dry days; March's smaller pulse (days 3-5,
  +1.88 peak) arrives closer to its own critical inflection -- sharpening, not
  contradicting, the already-established population-null MFC-timing lead. Caveats: n=1
  paired case study, the same tier as every other March-vs-Late-Feb comparison in this
  thread; both episodes evaluated at March's own fixed reference points, not
  independently re-verified local maxima for Late Feb; the upstream-amplitude finding is
  a single-point comparison, not domain-wide or population-level; WAF/MFC box-means are
  noisy at daily resolution, already documented elsewhere in this project.
- **`CA_ridging_persistence_hazard_reversal_concentration.ipynb`** -- *motivation:* a
  fresh-eyes framing proposal distinguishing two forms persistence can take -- slow
  termination (anomaly weakens gradually) vs. reintensification/recovery (anomaly weakens,
  then reverses and re-strengthens) -- and asking whether `circulation_hazard.ipynb`'s
  hazard-suppression effect is specifically concentrated at the moment circulation tendency
  reverses from relaxing to re-deepening, tying the structural, pulse, and hazard-model
  threads together without presupposing a shared mechanism. Reuses
  `circulation_hazard.ipynb`'s exact data construction and fitted model verbatim, no new
  fetch. One framing caveat stated up front: `dt_slope3` is a direct linear model input, so
  a reversal day (slope flips positive-to-non-positive) mechanically has lower predicted
  hazard than a relaxing day -- the genuinely informative test is reversal days vs.
  *already-deepening* days, not vs. all days. **Status: finished -- the general "suppression
  concentrates at reversal" hypothesis is null once properly controlled, but
  population-benchmarking March's own two reversals reveals a sharp, asymmetric pattern that
  independently corroborates the project's two-mechanism picture.** Reversal days do show
  lower suppression than all other days (Z500 p=0.047, T700 p=0.044), but this is the
  close-to-tautological comparison; against already-deepening days specifically, there is no
  difference (Z500 p=0.747, T700 p=0.879) -- the hazard model's suppression tracks deepening
  *magnitude*, not a discrete reversal effect. But March's day-4/day-3 reversal (the
  already-characterized day-5 "internal" dipole intensification) sits at the 84.8th (Z500) /
  50.0th (T700) percentile of the population's own reversal-day suppression -- unremarkable
  to mildly weak -- while March's day-13/day-12 reversal (the moisture/WAF-forced pulse) sits
  at the 9.1st (Z500) / **0.0th (T700, the single most suppressive reversal day in the entire
  1990-2025 population)** percentile. This independently cross-validates, via a completely
  different statistical method (a pooled logistic hazard fit, not WAF/trough-tracking/
  trajectories), that the second pulse is historically exceptional and the first is not. Net:
  the general mechanism is not supported as a population-level law, but the case-specific
  application -- benchmarking March's own reversals against history -- is a real,
  corroborating result, triangulated across four independent methods now. Caveats: the
  reversal definition (a bare sign flip) is one reasonable operationalization among several;
  n=33/32 reversal days population-wide is modest; the model's linear specification in
  `dt_slope3` limits what a reversal-specific discontinuity test can detect -- a model with an
  explicit reversal-indicator term would be a more direct test, not attempted here.
- **`CA_ridging_persistence_upstream_wave_support.ipynb`** -- *motivation:*
  `recovery_march_vs_latefeb.ipynb` found a single-point correlate for why March's day-4/5
  dipole recovery succeeds while Late Feb's fails: a far-upstream fixed point (54.2N, 170E)
  runs 2-4x stronger throughout March than Late Feb. This notebook tests that properly -- as a
  regional diagnostic, a population-level predictor, and for incremental value beyond the
  two-axis model -- with the region pre-registered from Davis (2026)'s own published NW Pacific
  "omega block" box (140-180E/40-60N) rather than tuned to March's own observed maximum, per an
  explicit methodological concern raised before any population data was examined. No new fetch.
  **Status: finished -- the amplitude contrast reproduces regionally, but it is a population-null
  predictor of persistence and makes the existing two-axis model worse, not better, out-of-sample
  -- robust across 8 independent region definitions.** The regional Davis-box mean confirms the
  single-point result (March exceeds Late Feb at all 10 days, ratio 1.2-3.6x) but pattern
  correlation between the two episodes' own upstream configurations is weak and sign-unstable
  (mean rho=0.105, range -0.37 to +0.28) -- not the same wave at different amplitudes, a
  genuinely different configuration. The pivotal result: scored as a proper detrended-climatology
  standardized anomaly against the full 1990-2026 record, Late Feb's upstream amplitude is itself
  in the **98th percentile, nearly as extreme as March's 99th** -- the raw 2-4x ratio describes
  the gap between two already-extreme values, not strong-vs-unremarkable. Accordingly,
  `upstream_amp_early` is population-null against duration (rho=0.028, p=0.85) and peak_sanom
  (rho=0.029, p=0.84), with a 90% bootstrap CI straddling zero and LOSO sign flips in 6/29 folds.
  Adding it to the two-axis model (`gap_min_sanom` + `slope_7d`) barely moves in-sample R^2
  (0.382->0.390), worsens AICc (78.83->81.86), is non-significant (p=0.676), and *drops* LOSO
  cross-validated R^2 from 0.140 to 0.069 -- the signature of adding noise, not signal. Section
  7's 8-variant robustness sweep (shifted N/S/E/W, larger, smaller, and the independently-sourced
  WAF-path box) confirms the null isn't a region-choice artifact: rho stays in [-0.125, +0.093],
  every variant non-significant (p > 0.39), sign inconsistent, while March's percentile ranking
  stays robustly extreme (81st-100th) throughout -- by any reasonable regional measure the
  upstream forcing is extreme, it just doesn't discriminate. **Interpretation: an extreme
  upstream wave amplitude looks close to a necessary backdrop for a CA persistent-ridging
  recovery attempt, but not a sufficient one** -- both of this season's attempts sit at the
  extreme tail, so the amplitude of the upstream wave cannot be what separates the one that
  persisted 19 days from the one that relaxed after 7; that discriminating role continues to
  point toward the CA-adjacent dipole's own local re-intensification dynamics, not upstream
  forcing magnitude. Joins `gap_days`/`dt_press_early_slope`'s original bug/MFC-timing/
  trough-object coherence as another case where a clean small-n case-study contrast evaporates at
  population scale. Caveats: Section 4's population (all fit-period days) and Sections 5/7's
  population (per-episode early-window means) are different reference distributions, reported as
  computed rather than reconciled; season-restriction robustness beyond the project's standard
  Jan-Apr window was not attempted given the already-exhaustive 8-variant spatial null.
- **`CA_ridging_persistence_gap_spatial_pattern.ipynb`** -- *motivation:* a direct
  methodological refinement of the gap-depth result above, proposed to resolve an
  ambiguity its CA-box scalar can't: a shallow `gap_min_sanom` is consistent with two
  physically different situations -- a genuinely persistent background regime (the
  large-scale circulation keeps a ridge-like spatial structure throughout the gap,
  just below threshold) or a sequence of individually ordinary ridges separated by a
  real but mild trough (a structurally different pattern, just not very deep).
  Distinguishing them needs the **full spatial pattern**, not a box average. Builds a
  new predictor, `pattern_corr_z300`/`pattern_corr_jet`: the cos(lat)-weighted spatial
  correlation between each gap's own Z300/jet anomaly map (relative to a new gridded
  1990-2025 climatology, no new fetch -- Z300/U300/V300 already in
  `upstream_pacific_<year>.nc`) and the onset-window anomaly map of the episode that
  follows it. High correlation = the gap looks like a weaker version of the same
  standing pattern that reappears as the next ridge; low/negative = a structurally
  different pattern passed through. Computed for all 19 fit-period gaps plus WY2026's
  three. **Two honest substitutions stated up front:** Z300 stands in for Z500 (this
  project's only wide-domain geopotential field, same convention as every other
  upstream composite notebook); and the gridded climatology is *not* detrended
  (grid-point-wise Theil-Sen over ~88,000 points was judged too large a compute cost
  for this check) -- a sanity check found this leaves a real, non-negligible
  +92.5 m uniform warm bias in 2026's raw Jan-Apr-mean anomaly, consistent with a
  genuine secular Z300 trend this notebook doesn't remove, though the pattern-
  correlation metric itself explicitly demeans each map before correlating, which
  should substantially (not perfectly) cancel a spatially-uniform bias out of the
  ranking results below. **Status: finished -- population-level support is suggestive
  only (same status as the original gap-depth finding), but the WY2026 case-level
  result is new, specific, and shows the three gaps are not alike.** `pattern_corr_jet`
  is nominally significant (rho=0.481, p=0.037, n=19) but not Bonferroni-robust;
  `pattern_corr_z300` is weaker (rho=0.355, p=0.136) and substantially collinear with
  the existing `gap_min_sanom` (rho=0.663, p=0.002) -- a refinement of the same signal,
  not an independent confirmation. **The WY2026-specific finding is the clearest result
  in this entry:** the gap immediately preceding March (Mar 2-10) has
  `pattern_corr_z300` = 0.74, the single highest value of any gap-to-episode
  transition in the 36-year, 19-gap record (100th percentile) -- its entire upstream
  spatial pattern, not just its CA-box mean, already resembled the ridge that
  followed it more than any historical gap ever has. The gap before the short,
  non-record Late Feb episode (Feb 6-22) is the clean within-season counter-example:
  a genuinely deep box-mean trough (-2.05 sigma, the deepest of WY2026's own three)
  paired with an unremarkable pattern correlation (0.41, 58th percentile) -- the
  structurally-different, real-reset case. **WY2026 itself contains both behaviors**,
  not one uniformly "stuck" season -- the specific transition into the record March
  episode shows persistent-regime characteristics the season's other two transitions
  don't share as strongly, strengthening (not merely restating) the existing
  gap-trough-depth lead specifically for March. See the notebook's own conclusion for
  the full WY2026 comparison table and caveats.
- **`CA_ridging_persistence_season_hovmoller.ipynb`** -- *motivation:* an externally-posed
  question distinct from either gap notebook above: do a Hovmoller diagram and direct
  measurement of upstream wave *propagation speed* (not depth or pattern correlation) show
  WY2026's four episodes as genuinely separate events, or as one slowly evolving background
  anomaly that periodically crossed the detection threshold without ever resetting? Builds a
  season-long (Jan 1-Apr 15 2026) Z300 Hovmoller in the 45-55N band plus a per-window
  whole-field lag-1 phase-speed scan (reusing `CA_2026_dynamic_tropopause_diagnosis.ipynb`
  Section 5's validated method), applied separately to each of WY2026's 4 episodes and 3 gaps,
  then extended to the full 1990-2026 record's gaps via the already-fetched
  `upstream_wavenumber_<year>.nc`. No new fetch. **Status: finished -- genuinely separate
  events, not one stuck anomaly, but propagating slower than normal, a real (if fragile)
  corroborating lead for the gap-trough-depth story, not a new confirmation on its own.**
  All three gaps show real eastward phase speed (+2 to +3 m/s, peak correlation 0.75-0.96, a
  well-constrained estimate) while all four episodes show a near-zero-to-slightly-negative
  mean speed (-1 to +4 m/s) -- the qualitative signature of four distinct wave events each
  following a real trough passage, not a single quasi-stationary ridge. But all three of
  WY2026's gaps rank in the lower third of the full 36-year gap-speed distribution (12th,
  24th, 12th percentile at the baseline band/window), and population-wide, slower gap phase
  speed is associated with a longer following episode (rho=-0.47, p=0.057, n=17) -- marginal,
  not Bonferroni-robust, but a genuinely independent (kinematic, not amplitude- or
  pattern-based) angle pointing the same direction as
  `CA_ridging_persistence_gap_trough_depth.ipynb`'s already-established lead. **Band-robust,
  window-fragile, the same knife-edge character found repeatedly elsewhere in this thread:**
  shifting the latitude band (35-50N, 45-60N) leaves the qualitative picture and population
  correlation (rho=-0.45 to -0.48, p=0.05-0.07) intact, but narrowing the longitude search
  window from 150-250E to 170-230E flips March's own gap from "slow" (12th percentile) to
  "above-median" (62nd) and weakens the population correlation to non-significance (p=0.33) --
  so "WY2026's gaps propagated unusually slowly on average" survives scrutiny, but "March's own
  gap was uniquely stalled" does not and should not be stated as a standalone fact. A real
  methodological finding along the way: a naive day-by-day extension of
  `CA_2026_upstream_mechanism_composite.ipynb` Section 7's box-free trough/ridge-longitude
  finder (validated only for smoothed 5-day onset-window snapshots) reproduces the exact
  extremum-switching failure `CA_2026_dynamic_tropopause_diagnosis.ipynb` Section 5 already
  found and warned about for naive peak-tracking -- retracted in this notebook's Section 3 in
  favor of the validated whole-field phase-speed scan, a reusable lesson for any future
  day-to-day propagation question in this project. **[Added 2026-11-26] Section 5c: a
  circular-shift permutation null (reusing `CA_2026_dynamic_tropopause_diagnosis.ipynb`'s own
  method, unchanged) finds this notebook's two headline claims do not survive their own
  overfitting check.** Applied to every window above: 3 of 4 WY2026 episodes and 2 of 3
  WY2026 gaps land in "DOES NOT SURVIVE" territory (real best-fit |speed| at least as close
  to zero as 50-100% of pure chance day-pairings); only the pre-March gap (Mar 2-10) clears
  its own null decisively (p=0.00). Worse, **0 of the 17 fit-period historical gaps
  individually clear their own null** -- the whole-field phase-speed scan, on windows this
  short, reliably lands near a low best-fit speed regardless of which days get paired, for
  essentially every gap in the 36-year record, not just WY2026's. With zero gaps
  individually distinguishable from chance, the rho=-0.47 population correlation cannot be
  confidently attributed to genuine kinematic variation rather than estimation noise. **Net:
  downgrade from "real (if fragile) corroborating lead" to "methodological artifact
  candidate" -- this no longer counts as independent corroboration of
  `CA_ridging_persistence_gap_trough_depth.ipynb`'s lead,** though the qualitative
  episode-vs-gap speed contrast (episodes near-zero, gaps real positive) and the finding
  that WY2026 is made of four genuinely separate events both still hold as raw
  descriptive facts.
- **`CA_ridging_persistence_dt_pressure_evolution.ipynb`** -- *motivation:* every prior
  dynamic-tropopause (DT) diagnostic in this project (`CA_2026_dynamic_tropopause_diagnosis.ipynb`,
  `CA_ridging_persistence_dt_theta.ipynb`) examined *theta on the DT* (how warm the air sitting
  on the 2-PVU surface is) -- a real, validated signature, but not the textbook PV-based blocking
  diagnostic itself (Pelly & Hoskins 2003): a sustained *drop in DT pressure* (the tropopause
  bulging upward). `p_dt` was already computed by the first DT notebook's own
  `dynamic_tropopause()` function but never separately analyzed. This notebook fills that gap and
  asks directly: did a persistent upper-level circulation configuration exist *before* March's
  episode, and how did it evolve? Extends `CA_ridging_persistence_dt_theta.ipynb`'s per-year DT
  search (already run across the full 1990-2026 `upstream_pv_theta_<year>.nc` record) to also
  extract DT pressure -- same cost, one more field through the same loop, no new fetch. Builds a
  CA-box and NW-Pacific precursor-box (140-180E/40-60N, the established box from
  `CA_ridging_persistence_drivers_upstream.ipynb`) DT-pressure standardized-anomaly series, full
  record. **Status: finished -- yes, a persistent configuration existed, roughly five weeks
  before March's onset, not a fresh precursor appearing just ahead of it; and March sets an
  outright 36-year record on this diagnostic too, joining duration and DT-theta.** The
  NW-Pacific precursor box underwent a clear regime shift around Feb 5-10, 2026: positive
  (troughy, unblocked, +1 to +1.8 sigma) through WY2026's first two episodes (Jan 10-18, Jan
  29-Feb 5), then negative (blocked) and never recovering for the rest of the season. A
  precursor-run-length count (consecutive days at or below -0.5 sigma immediately before each
  episode's onset) is 0, 0, 8, 24 days for the four episodes in order -- a graded escalation,
  moderately threshold-robust (similar at -0.3/-0.75 sigma; breaks down at a stricter -1.0
  sigma, where March's run collapses to 3 days because two specific days briefly recovered to
  -0.77/-0.93). **An important precision, not a retraction: March's 24-day run is not an
  independent signal unique to it -- a day-by-day check confirms the NW-Pacific anomaly never
  rose back above -0.66 sigma from Feb 15 through March 10, directly overlapping the Late Feb
  episode itself (Feb 23-Mar 1) and the unusually shallow/pattern-persistent gap after it
  (`CA_ridging_persistence_gap_trough_depth.ipynb`, `CA_ridging_persistence_gap_spatial_pattern.ipynb`).**
  The honest framing: the Late Feb and March episodes were two active phases of one longer-lived
  (~5-week) blocked regime, not two independently-triggered events on an otherwise-neutral
  background -- consistent with, and a sharper dating of, `CA_ridging_persistence_season_hovmoller.ipynb`'s
  finding that all three gaps kept propagating (the wave kept moving) while the broader regional
  state stayed anomalous rather than resetting. March's own `peak_dt_press_block` (the event's
  most-blocked CA-box value) sits at the **0th percentile** of the 1990-2025 distribution -- the
  single most blocked tropopause-height event in the record. Population-wide, this remains a
  marginal, not a confirmed, predictor: of 16 pre-registered tests (2 predictors x 2 outcomes x 2
  variables), only one clears a nominal 0.05 bar (T700 `peak_dt_press_block` vs. peak intensity,
  rho=-0.32, p=0.028) and none survive a 16-test Bonferroni bar (p<0.0031) -- the same
  marginal/not-Bonferroni-robust character as most leads in this thread. A gridded Hovmoller of
  the DT-pressure field (same 45-55N band and style as the companion Z300 Hovmoller) shows
  ordinary propagating-wave structure throughout, confirming the persistence found here is a
  regime-level property of the region, not a single frozen standing wave. One sharp,
  still-unanswered question this notebook surfaces explicitly: Late Feb was embedded in the
  *same* persistent regime as March yet only lasted 7 days -- "a persistent background regime
  existed" is evidently necessary-sounding but not sufficient on its own; what specifically let
  March run for 19 days rather than relaxing like Late Feb did remains open.
- **`CA_ridging_persistence_dt_theta_decomposition.ipynb`** -- *motivation:*
  `CA_ridging_persistence_dt_theta.ipynb`'s `peak_dt_theta_sanom`=5.31 (a 36-year record) is a
  single scalar -- the maximum of the CA-box DT-theta anomaly *over the whole 19-day episode* --
  and says nothing about which day produced it or where the warm air actually sat. This notebook
  decomposes it both ways: a continuous day-by-day CA-box DT-theta series (not just the
  event-window maximum) compared to Z500/T700's own daily series, and a day-by-day track of the
  domain-wide theta-on-DT maximum's location and distance from the CA box. No new fetch (reruns
  the same DT-crossing search as the two notebooks above, needed to reproduce the calendar-day
  climatology for a continuous 2026 series rather than just the published single-event peak).
  **Status: finished -- the record followed both ridge onset and the ridge's own peak intensity,
  and reflects a genuine but short-lived poleward warm-air intrusion, not a feature anchored over
  CA throughout.** The 5.31 peak occurs on **March 24** -- day 13 of the 19-day episode -- five
  days after both Z500's and T700's own peak-intensity day (March 19); in the five days before
  onset DT-theta was only modestly elevated (0.7-1.6 sigma), ruling out a precursor signal for
  this diagnostic specifically. For roughly the episode's first two-thirds DT-theta tracks
  Z500/T700 reasonably closely (even running slightly ahead around March 16-17), then spikes
  sharply to 5.31 in a single day while Z500/T700 are already past their own peaks and gently
  declining, and collapses back to that same declining trend the very next day -- a transient
  pulse superimposed on an already-mature, slightly-waning ridge, not a sustained plateau or part
  of the smooth Z500/T700 co-evolution; it settles to unremarkable values within days after the
  episode ends. Spatially, the domain-wide theta-on-DT maximum sits far from California almost
  the entire season (typically 2,000-9,000 km away, usually in the deep subtropics) but swings to
  within 200-635 km of the CA box on exactly March 21 and 24 -- the map sequence shows a narrow,
  filamentary tongue of >370K air reaching poleward directly into the CA box on March 24, visibly
  distinct from the onset, pre-onset, and episode-end maps, where the warmest subtropical air
  stays confined south of ~30-35N. Since the spike arrives well after both onset and peak
  intensity and dissipates within a day, this diagnostic's record value cannot be mechanistically
  responsible for starting or intensifying the ridge -- whatever did that had already acted by
  March 19 -- but it is a striking, independently-confirmed instance of exactly the kind of
  deep-tropical-air intrusion Davis (2026) describes, precisely dated for the first time (day 13,
  not onset) rather than inferred from an event-window maximum. **A clarification, not a
  contradiction, of the published 4.53 historical-max reference:** the unrestricted 1990-2025
  daily DT-theta series (not limited to flagged ridging-event windows) reaches as high as 5.07 on
  at least one non-event day -- a different, broader quantity than the published 4.53 (the max of
  each *event's own* peak), not a correction to it, but a hint that DT-theta spikes independently
  of detected Z500 ridging more often than the event-based framing alone would suggest.
- **`CA_ridging_persistence_compound_conjunction.ipynb`** -- *motivation:* three
  separate notebooks (QRA jet-waveguide structure, this gap-trough-depth result, and
  `CA_ridging_persistence_dt_theta.ipynb`) each found March 2026 to be a genuine
  population-level extreme on a diagnostic with no confirmed individual relationship
  to persistence/intensity -- raising a "compound event" hypothesis (externally
  proposed, then adopted and over-stated in a real-time discussion of this project):
  maybe no single diagnostic explains March because what actually matters is a *rare
  conjunction* of several elevated at once. Tests this directly rather than leaving it
  as a narrative: (1) are the three diagnostics actually independent, not
  double-counting one signal; (2) is simultaneous top-quartile elevation on 2 (full
  n=48/47 record) or all 3 (n=19 subset, gap depth only defined for episodes preceded
  by an in-season gap) rarer historically than independence alone predicts
  (permutation test); (3) does an ordinal "stacking score" (count of diagnostics
  elevated) predict duration/intensity population-wide; (4) do WY2026's four episodes
  show a graded internal pattern. **Status: finished -- the hypothesis does not
  survive testing, and the one population-level signal found points the wrong way.**
  Independence confirmed (all three pairwise |rho|=0.06-0.19, p>0.2 throughout) -- a
  genuine prerequisite that holds. But joint elevation is not rare: observed
  jointly-elevated historical counts (3 of 48 Z500, 3 of 47 T700 for the 2-diagnostic
  version) match what independence alone predicts almost exactly (expected 2.95/3.10,
  permutation p=0.62/0.67); the 3-diagnostic version's "zero historical occurrences"
  is also exactly what independence predicts at that sample size (expected 0.34), not
  evidence of suppressed rarity. The stacking score does **not** predict longer/more
  intense episodes -- for Z500 it's *negatively* correlated with duration
  (rho=-0.32, p=0.027: median duration steps *down* from 8.0 days at score=0 (n=27) to
  6.0 (n=18) to 5.0 at score=2 (n=3)), the opposite of the hypothesis, though the
  top-score bin is thin enough (n=1-3 throughout) to treat this as "no evidence
  stacking helps" rather than confident evidence stacking hurts. **The one genuinely
  striking pattern -- WY2026's four episodes form a clean stacking-score staircase
  (Jan 0/2, Late Jan/Feb 1/3, Late Feb 2/3, March 3/3, the only 3/3 case anywhere in
  or out of the fit record) -- does not generalize**: the first three episodes'
  durations (9, 8, 7 days) run opposite their scores, matching the population's
  wrong-signed result, and only March's final jump (to 3/3) coincides with its
  duration jump (to 19 days); n=4 cannot separate "the conjunction caused the
  persistence" from "an extreme episode mechanically posts extreme values on several
  unrelated diagnostics simultaneously." Net: jet-waveguide structure, gap-trough
  depth, and DT-theta extremity should continue to be treated as three separate,
  individually-unconfirmed facts about March 2026, not components of one validated
  compounding mechanism -- the attempt to upgrade "three coincidences" into "one
  compound explanation" is the one hypothesis in this entire thread that a formal
  test, rather than pattern-matching across notebooks, was needed to catch.
- **`CA_ridging_persistence_qra_gap_trends.ipynb`** -- *motivation:* a different
  reframing of the same three unconfirmed diagnostics -- instead of asking "does this
  diagnostic explain a given episode," ask "is March 2026 the leading edge of a
  shifting 36-year background rate" (jet-waveguide/blocking behavior potentially
  changing under Arctic amplification is an active literature question -- Francis and
  Vavrus; Coumou et al.; Mann et al. -- not previously tested in this project's own
  record). Fits the same Theil-Sen/OLS annual trend (`lib.fit_year_trend`) already used
  for Z500, T700, DT-theta, and SSRD to the jet-waveguide ratio's annual mean and
  top-quartile-day frequency, and to gap-trough depth's annual mean and
  top-quartile-shallow frequency (per variable), 1990-2025, no new fetch. **Status:
  finished -- neither diagnostic shows a significant trend, one is marginally
  wrong-signed, and 2026 looks like a single outlier year rather than the product of a
  drifting baseline.** Jet-waveguide ratio: both the annual-mean trend
  (Theil-Sen +0.012/decade, 90% CI [-0.013, +0.040]) and the top-quartile-day-frequency
  trend (+0.012/decade, CI [-0.010, +0.037]) are flat (OLS p=0.43/0.37). **2026's own
  seasonal-mean ratio (0.676) nonetheless exceeds the entire 1990-2025 annual-mean
  range (0.309-0.659)** -- a record season-mean value sitting on top of a flat trend,
  more consistent with a single anomalous year than an expected consequence of a rising
  baseline. Gap-trough depth: both variables' annual-mean trends are *negative*
  (Z500 -0.152/decade, T700 -0.281/decade -- troughs tilting slightly deeper, not
  shallower) but neither clears significance (OLS p=0.49/0.26, so read as "no trend,"
  not "reverse trend"); frequency-of-shallow-gaps trends are indistinguishable from
  zero for both (p=0.96/0.38). Only 16-18 distinct fit-period years contribute a gap at
  all (same-season gaps require >=2 episodes), half the usual record length for a trend
  test in this project. 2026's own three Z500 gaps are a mixed bag, not a uniformly
  shallow season (-0.573, -2.046, -0.162 -- the one immediately preceding March is the
  shallow one already reported elsewhere; the Late Jan/Feb gap was unusually *deep*).
- **`CA_ridging_persistence_central_pacific_template.ipynb`** -- *motivation:* did
  WY2026's four episodes share a recurring central-Pacific precursor disturbance (a
  "stuck" pattern regenerating similar ridges), or were they four independently
  different-looking triggers that happened to produce similar outcomes? Earlier
  precursor tests only ever used box-mean scalars; this is the first to compare
  precursor *spatial patterns* directly. Uses a standard central-Pacific box
  (160-220E, 20-40N, distinct from Davis's NW-Pacific omega-block box) from data
  already in hand, Z500 episodes only. **Status: finished -- a field-dependent split.**
  Z300 (dynamical disturbance shape): WY2026's four precursor maps are **not** more
  similar to each other than chance -- mean pairwise correlation -0.07, 25th percentile
  of a 2000-draw bootstrap null from the 47-event fit-period record (mean 0.094) --
  if anything slightly *less* similar than a random historical set. IVT (moisture-
  plume shape): WY2026's four precursor maps **are** more similar than typical -- mean
  pairwise correlation 0.24, 91st percentile of the same null (suggestive, one-sided
  empirical p~0.09, not strict significance at n=4). Physical reading offered
  carefully: the upper-level wave shape differed each time, but the moisture pathway
  feeding each new disturbance was unusually consistent -- closer to Davis's "Anti-AR"
  moisture-stream framing than a literal repeating wave template. Speculatively
  connects to `CA_ridging_persistence_gap_trough_depth.ipynb`'s shallow-trough finding
  as two independent signatures of the same idea (the background state staying fixed
  rather than resetting between episodes) -- not tested jointly, a real next step.
  **[Refined 2026-11-26]** The 91st-percentile IVT reading above used a pooled-random-
  event-draw null; benchmarked against real historical multi-episode seasons instead
  (`CA_ridging_persistence_moisture_conveyor_distinctiveness.ipynb`, below), WY2026
  sits at a more modest 81st percentile on this same geometry measure, and at only the
  62nd percentile on a companion inter-episode persistence measure -- see that
  notebook's entry for the full account.
- **`CA_ridging_persistence_trough_moisture_join.ipynb`** -- *motivation:* tests the
  "real next step" flagged above directly: does the moisture pathway feeding the
  episode before a gap resemble the one feeding the episode after it
  (`ivt_pair_corr`, same precursor-map method as the template notebook, computed
  per-gap across the full record instead of once for WY2026), and does *that*
  predict a shallower trough or longer following episode, the way gap depth itself
  does? Z300 (`z300_pair_corr`) is kept as an explicit dynamical control, since the
  template notebook found no dynamical recurrence. Z500 only, no new fetch.
  **Status: finished -- the join does not hold; the two findings are statistically
  independent.** All six tests (2 pathway variables x 2 gap-depth metrics, plus 2
  direct tests against following duration) are null at n=18 fit-period gaps
  (p=0.08-0.90); nothing clears even a nominal 0.05 bar. The direct collinearity
  check is the most informative result: `ivt_pair_corr` vs. `gap_min_sanom` is
  essentially uncorrelated (rho=0.11, p=0.663) -- whether a gap's trough was shallow
  and whether the moisture pathway persisted across it vary independently at the
  population level. WY2026's own three gaps don't tell a clean story either: only
  the gap immediately before March pairs elevated pathway persistence (78th
  percentile) with its shallow trough (94th percentile), but the dynamical control
  is equally elevated for that same gap (78th percentile), undercutting a
  moisture-specific reading; the other two WY2026 gaps show no such alignment, and
  the one gap with a genuinely deep trough (the Feb gap, 33rd percentile) has
  exactly median pathway persistence, not the suppressed value a "conveyor prevents
  troughs" story would predict. This notebook's three consecutive-pair IVT
  correlations exactly reproduce three of the template notebook's six pairwise
  values, confirming the computation matches -- and shows that notebook's 91st-
  percentile season-wide result was not driven uniformly by adjacent-episode
  persistence; it also reflects non-adjacent pairs this notebook didn't test. Net:
  the gap-trough-depth and central-Pacific-template findings should continue to be
  treated as two separate, individually-suggestive leads, not components of one
  mechanism -- this specifically rules out one being explained by the other.
- **`CA_ridging_persistence_moisture_conveyor_distinctiveness.ipynb`** -- *motivation:*
  both notebooks above benchmark WY2026 against a pooled-random-event-draw null (any 4
  fit-period episodes, regardless of season) -- but real multi-episode seasons could
  generically show more within-season precursor-pattern similarity than random
  cross-season draws would suggest, simply because episodes sharing one season share
  that season's own background state. Reframes both the geometry (template notebook)
  and persistence (join notebook) findings at the season level: for every real
  fit-period water year with >=2 Z500 episodes (16 of 36), computes that season's own
  mean pairwise IVT/Z300 precursor-map correlation and mean inter-episode
  pathway-persistence correlation, then ranks WY2026 against these real historical
  season-level distributions instead of a pooled bootstrap. No new fetch. **Status:
  finished -- a weaker, more qualified version of the original finding: distinctive on
  geometry, not on persistence.** WY2026's mean pairwise IVT precursor-map correlation
  (0.238) sits at the **81st percentile** of 16 real multi-episode seasons -- genuinely
  elevated, but well short of the template notebook's originally-reported 91st
  percentile against a pooled-random-draw null (part of that gap reflects that real
  multi-episode seasons already look more self-similar than random draws, not something
  unique to WY2026). But WY2026's season-mean inter-episode pathway-*persistence*
  (0.108) sits at only the **62nd percentile** -- unremarkable, not a standout, a
  materially different read from the geometry result. Episode count alone doesn't
  cleanly explain either result (rho=0.41 for both, but p=0.115, n=16 -- suggestive,
  underpowered). Net: the "persistent background moisture conveyor" reading is real and
  independently replicated (two notebooks, two metrics, same direction) but modestly
  weaker than originally stated -- WY2026's precursor IVT maps looked somewhat alike
  across the season, but the pathway connecting consecutive episodes was not unusually
  well-maintained compared to other seasons that also had repeat episodes.
- **`CA_ridging_persistence_kona_low_subsidence.ipynb`** -- *motivation:* an
  externally-proposed compound hypothesis -- upstream diabatic heating from a central-
  Pacific "Kona low" and its warm conveyor belt amplified March's ridge, which then
  produced persistent subsidence and exceptional mid-tropospheric warming over CA --
  bundles two claims this project had never tested in any form: a literal **closed
  surface low** near Hawaii (distinct from `CA_ridging_persistence_central_pacific_template.ipynb`'s
  Z300/IVT *pattern-shape* tests and `CA_ridging_persistence_drivers_upstream.ipynb`'s
  NW-Pacific Z300 *ridging* precursor, both a different field and/or a different
  region), and **subsidence** itself, which no diagnostic anywhere in this project had
  addressed. Builds two new predictors from fields already present in
  `upstream_pacific_<year>.nc` (no new fetch): `precursor_kona_msl` (MSL box-mean,
  15-25N/195-215E near Hawaii, 5-day pre-onset, same precursor-window convention as
  the NW-Pacific Z300 test) and `episode_tcc_ca` (CA-box total cloud cover during the
  episode, a subsidence proxy -- suppressed cloud under sustained descent). **Status:
  finished -- null at the population level, unremarkable for March specifically on
  both new measures, and a sequence test adds a direct disconfirmation of the
  hypothesis's own proposed causal order.** All 8 pre-registered tests (duration and
  peak intensity x Z500/T700 x 2 predictors) are null (rho=-0.14 to +0.15,
  p=0.30-0.94, n=45-48) -- neither a deeper precursor low nor a cloud-suppressed
  episode predicts how long or how intense a CA ridging/warm episode gets. March's own
  case is unremarkable on the precursor measure (-0.88 sigma, 25.5th percentile --
  real but weaker than the short, non-record Late Feb episode's -1.21 sigma, 14.9th
  percentile, WY2026's deepest) and directly contradicts the subsidence claim on the
  cloud-cover measure: March's episode-mean CA-box TCC anomaly sits at an
  unremarkable 48th percentile (essentially the historical median, not suppressed),
  while the short Late Feb episode is the *cloudiest* in the entire 48-event record
  (98th percentile) despite also being a genuine detected ridging episode -- the
  opposite of what a subsidence-driven mechanism predicts for the record-duration
  case. **The sharpest result is a sequence test applying the hypothesis's own
  stated falsification criterion** ("if the ridge was already exceptionally strong
  before the Kona low developed, the Kona low is unlikely to be the primary
  trigger"): the Kona-low-box MSL anomaly's deepest point in the Feb 15-Mar 29 window
  (-3.92 sigma) falls on **March 14, three days *after* the March episode's own
  onset (March 11)** -- in the 5-day precursor window itself, CA Z500 was already at
  0.99 sigma (effectively at the ridging threshold) by March 8, while the Kona-low
  box sat at only -0.55 sigma, nowhere near its eventual depth. By the hypothesis's
  own test, this is a direct disconfirmation for March 2026 specifically: the ridge
  built first, the central-Pacific low deepened after. Real caveats: this tests
  physically-motivated proxies (closed-low MSL, cloud suppression), not diabatic
  heating/the warm conveyor belt directly, which would need precipitation or
  latent-heat data over the central Pacific not fetched here; the sequence test is
  n=1, the same epistemic status as other single-episode findings in this project,
  not a population-level lead-lag test (`CA_ridging_persistence_ivt_pathway_timing.ipynb`
  already ran that for moisture generally and also found no stable positive lead-lag);
  and this notebook doesn't address the hypothesis's other two claims -- mid-
  tropospheric warming (T700's own established record) and antecedent snowpack
  conditioning, already tested in `CA_ridging_persistence_antecedent_snowpack.ipynb`
  (see its entry above).
- **`CA_ridging_persistence_back_trajectory.ipynb`** -- *motivation:* the notebook above
  states its own blind spot plainly: it tests physically-motivated proxies (closed-low
  MSL, cloud suppression), not a real parcel path, and not diabatic heating directly.
  This notebook closes that gap with a genuine kinematic back-trajectory calculation --
  the "Figs. 9-12" analysis this project's README had flagged since 2026-11-16 as the
  one diagnostic no proxy could substitute for. No trajectory package is available in
  this environment (no lagranto/HYSPLIT/metpy), so a standard RK4 kinematic integrator
  is implemented directly from a new hourly, multi-level fetch (`get_trajectory_fields.py`:
  U/V/omega/T/Q, 11 levels 1000-150 hPa, lat -5 to 65N, lon 140-250E, Feb 20-Apr 2 2026 --
  every other upstream fetch in this project is daily-mean; genuine trajectories need
  the sub-daily resolution). **Status: finished -- the deep-tropical-air claim is
  confirmed cleanly and uniformly; the diabatic-heating/WCB claim is real but present in
  only 2 of 6 seeded trajectories, not a uniform signature.** Six 10-day backward
  trajectories (onset/mid/late through the episode x 700/500 hPa) all reach a genuine
  ITCZ-adjacent minimum latitude (13.5-20.3N) -- a real improvement on every earlier
  proxy (equatorward trough reach topped out at the 60th percentile for March), and their
  origin longitudes (181-220E) sit in or just west of the Kona-low box tested above.
  Potential temperature is not conserved along any path (confirming non-adiabatic motion
  throughout), but only the two 500 hPa seeds from the episode's middle/late stage show
  the textbook warm-conveyor-belt pattern (theta +13.8 K/+4.0 K paired with specific
  humidity collapsing by 4.4-7.0 g/kg); the 700 hPa seeds and both onset-time (Mar 12)
  seeds show the opposite -- theta *decreasing* 2-16 K with humidity slightly
  *increasing* -- ordinary moist advection, not a precipitating ascent. Net: this
  refines rather than overturns the notebook above's rejection of Kona-low subsidence --
  the air genuinely traces back to the deep tropics as Davis claimed, and part of it
  (upper-level, later-episode inflow) does carry a real latent-heating signature, but
  roughly two-thirds of the seeded inflow (including the entire onset-time inflow) shows
  none, so this is not a case for the compound Kona-low/WCB/subsidence mechanism as a
  whole. Caveats stated up front, matching every other n-small result in this project:
  six trajectories, one episode, a case study (matching Davis's own method, also
  case-study-only), not a population-level test; a standard kinematic (RK4) calculation
  from hourly analysis fields, not a full Lagrangian model (no boundary-layer scheme, no
  sub-grid mixing). (One real bug worth flagging for anyone extending this: the first
  fetch/integration pass silently used omega in Pa/s against a pressure state tracked in
  hPa, producing a 100x-too-fast, obviously unphysical ascent on every seed -- caught by
  inspecting one trajectory's raw per-step path, not by any summary statistic, before
  these numbers were produced.)
- **`CA_ridging_persistence_pulse_trajectory_seeds.ipynb`** -- *motivation:*
  `dipole_bilateral_coherence.ipynb`'s moisture-flux-convergence refinement still ended
  on the same caveat as the original IVT coincidence: "not linked to actual latent
  heating... the way the back-trajectory notebook's own seeds were." `back_trajectory.ipynb`
  already has the right tool (genuine kinematic trajectories) but its six seeds
  (March 12/20/27 x 700/500 hPa) don't land on either of this project's two identified
  reinforcement-pulse days. Adds four new, targeted seeds at exactly the two pulse peak
  days (March 16, day 5; March 24, day 13) x both levels, reusing the exact data/
  integrator, no new fetch. **Two OOM kernel deaths on direct reuse of the original
  notebook's all-5-interpolators-at-once approach** forced a real restructuring: integrate
  each trajectory's position path using only u/v/w interpolators (~16.5 GB peak), free
  them, then build t/q interpolators (~11 GB) and attach theta/humidity to the
  already-computed paths as a second pass -- never holding more than 3 of 5 full-resolution
  arrays at once, which this environment's background load could no longer accommodate for
  all 5 simultaneously on direct reuse. **Status: finished -- genuine diabatic ascent
  coincides strongly with the day-12-13 pulse, only weakly with the day-5 pulse, closing
  the gap both the IVT and MFC analyses left open.** The day-13 (500 hPa) seed reaches
  minimum latitude 0.4N -- genuinely equatorial, the lowest of any seed in this project --
  with theta rising +10.6K and humidity collapsing -5.35 g/kg: a textbook WCB signature
  comparable in magnitude to (not weaker than) the original notebook's two confirmed seeds
  (+13.8K/-4.45 g/kg, +4.0K/-6.99 g/kg). The day-5 (500 hPa) seed shows only a weak, marginal
  version (+2.8K/-0.28 g/kg) -- an order of magnitude smaller, consistent with (not
  contradicting) `day5_dipole_intensification.ipynb`'s own finding of no WAF pulse there.
  Both new 700 hPa seeds show ordinary moist advection (no WCB), extending a now-very-
  consistent pattern: across ten 700/500 hPa seeds computed for this episode, the WCB
  signature has appeared only at 500 hPa, and only at three of five 500 hPa seed times.
  Net: sharpens this project's emerging two-mechanism picture -- the day-5 pulse shows no
  WAF convergence, no MFC forcing signal, and only a weak trajectory-based moisture
  signature (internally-generated standing-dipole intensification), while the day-12-13
  pulse shows a real WAF spike, a displaced new trough system, and now a strong genuine
  diabatic-ascent signature from an actual equatorial-origin parcel (moisture/wave-forced
  reinforcement, structurally different from the first). Caveats: two of the four new
  trajectories exited the fetched domain's western longitude boundary before completing
  the full 10-day backward integration (the day-13/500hPa seed's signature is based on a
  nearly-complete 9.3-of-10-day path, not meaningfully weakened); single-trajectory-per-
  seed-time, no seed-location sensitivity ensemble (the same limitation
  `back_trajectory.ipynb` itself could not run in this memory-constrained environment);
  the WCB binary classification (theta up AND humidity down) is a simple rule applied to a
  continuous signal -- the real finding is the order-of-magnitude gap between the day-13
  and day-5 seeds, not just which side of the cutoff each falls on.
  **[Superseded in part, 2026-11-27]** `CA_ridging_persistence_trajectory_ensemble_validation.ipynb`
  tested a 27-seed ensemble per pulse day (not one trajectory) and found the day-13-vs-day-5
  moisture contrast reported above does not hold up: at 500 hPa, the two days' ensemble means
  are statistically indistinguishable (+7.8K vs. +8.0K). The two single center-point
  trajectories compared here happened to land on opposite ends of their own local
  distributions (day-13's above its own mean, day-5's below), manufacturing a contrast the
  full ensemble does not support -- see that notebook's entry below for the corrected picture.
  The WAF-convergence distinction between the two pulses (`day12_13_pulse_mechanism.ipynb`)
  is unaffected by this revision; only the trajectory-based moisture-asymmetry claim is.
- **`CA_ridging_persistence_trajectory_ensemble_validation.ipynb`** -- *motivation:*
  `pulse_trajectory_seeds.ipynb` itself flagged its single-trajectory-per-seed-time result as
  "suggestive, not a population-level or even a robustly-ensembled single-case claim" --
  this tests whether the striking day-13 WCB signature is a robust property of the air
  feeding that pulse, or an unusually dramatic individual trajectory, per an explicit
  fresh-eyes validation request. Computes a genuine ensemble: 9 horizontal arrival points
  spanning the CA ridge box x 3 levels (400/500/600 hPa, the fetched levels bracketing 500)
  x 2 pulse days = 54 trajectories, using a new vectorized (batched) RK4 integrator --
  `RegularGridInterpolator` accepts an array of query points per call, so all seeds for a
  given pulse day are advanced together each substep, rather than the original per-point
  loop, which would otherwise have multiplied wall time roughly 10x for 54 seeds. The batch
  integrator was validated against an analytic constant-wind case (exact match for
  position-independent motion, correct cos(lat) correction for the position-dependent term)
  before being pointed at the real 12.9 GB trajectory file -- not dry-run interactively,
  per this project's own documented OOM history with that file. No new fetch. **Status:
  finished -- the integrator reproduces the original single-trajectory result exactly, but
  the wider ensemble overturns the day-13-vs-day-5 contrast that motivated it.** Center-point
  seeds (the same arrival point as the original) reproduce it almost exactly (day-13/500hPa:
  +10.63K/-5.38 g/kg vs. the original +10.6K/-5.35 g/kg; day-5/500hPa: +2.76K/-0.28 g/kg vs.
  the original +2.8K/-0.28 g/kg) -- confirming the new code before drawing any new conclusion
  from it. **But at 500 hPa, the level originally compared, the two days' 27-seed ensemble
  means are nearly identical: day-13 dtheta=+7.80K/dq=-3.35 g/kg; day-5 dtheta=+8.02K/
  dq=-3.90 g/kg -- day-5 is marginally *higher*, not lower.** Loose-WCB fraction (dtheta>0,
  dq<0) is 67% (day-13) vs. 89% (day-5) at 500 hPa; the stricter criterion (dtheta>2K,
  dq<-1g/kg) gives 56% for both. The original center-point trajectories sat at opposite
  extremes of their own local distributions (day-13's above its mean, day-5's below) --
  real points, but not representative of "the" signature for either day. **What survives
  robustly is a level-dependence, not a day-dependence**: 400-500 hPa show substantial
  WCB-like fractions for both pulse days (33-89% depending on level/criterion/day), while
  600 hPa shows little to none (11-33%) -- consistent with this project's now-ten-trajectory
  pattern that 700 hPa never shows a WCB signature. The single strongest level x day
  combination in the whole ensemble is actually day-5 at 400 hPa (mean dtheta=+20.6K,
  dq=-4.9 g/kg, 89% loose/67% strict) -- stronger than day-13 at any level, a result the
  original 500-hPa-only comparison had no way to see. Net: diabatic ascent at upper levels
  is a real, common (not universal) feature of air feeding *both* reinforcement pulses, not
  a day-13-specific signature -- an n=1-sampling artifact, not a bug, but exactly the kind
  of fragility this project's own stated caveat anticipated. The WAF-convergence distinction
  between the two pulses is a separate, independently-measured diagnostic, unaffected by this
  revision. Caveats: still single-episode (March 2026 only); comparing against the three
  historical analogs would need a new, comparably large (~12.9 GB-per-year) hourly
  multi-level fetch for each, not attempted; the 3x3 horizontal grid and 3 levels are a
  reasonable, not exhaustive, sampling of the source region; theta-up/humidity-down remains
  consistent with but not uniquely diagnostic of diabatic heating (mixing, smoothing,
  interpolation could each contribute) -- a direct heating-rate or moisture-budget
  diagnostic would strengthen the attribution itself, not just its robustness.
- **`CA_ridging_persistence_march_vs_latefeb_trajectory_ensemble.ipynb`** -- *motivation:*
  `trajectory_ensemble_validation.ipynb` just showed a within-March day-5-vs-day-13
  trajectory comparison was an n=1 sampling artifact, leaving this project's actual
  motivating question -- why March's trough recovers from its own day-4-5 low point while
  Late Feb's (at the same relative point in its own 7-day life, per
  `late_feb_trough_coherence.ipynb`) collapses to extinction -- untested by any
  trajectory-based method. Reuses the validated batch RK4 integrator and 3x3-horizontal x
  3-level ensemble design verbatim (27 seeds per case: March's day 5, March 16; Late Feb's
  day 5, February 28 -- the same relative point in its own onset), no new fetch, same
  `trajectory_fields_202602-202604.nc` file. One stated limitation up front: Late Feb's
  day-5 backward integration needs data back to February 18, two days before the fetched
  record begins. **Status: finished -- March's day-5 inflow shows significantly more
  diabatic warming than Late Feb's own day-5 inflow, pooled across levels (p=0.008), though
  only suggestive at the single 500 hPa level this sub-thread has used throughout
  (p=0.077) -- the first trajectory-based evidence bearing directly on "why not Late
  Feb."** Mean dtheta: March +9.75K vs. Late Feb +0.31K pooled across all three levels
  (Mann-Whitney p=0.0081); at 500 hPa alone, +8.02K vs. -0.72K (p=0.0774, only 9 seeds per
  case at this one level, a real power limitation, not a different finding). dq shows the
  same direction (March -2.75 vs. Late Feb -1.71 g/kg pooled) but does not reach
  significance (p=0.4675), diluted by 600 hPa's already-known weak WCB signal for both
  cases. A genuinely informative wrinkle: Late Feb's inflow traces back to *lower* (more
  equatorial) mean latitude than March's at 400 hPa (7.17N vs. 13.08N) yet undergoes *less*
  diabatic transformation -- separating "reached the deep tropics" (both cases do this,
  Late Feb if anything more so) from "underwent genuine precipitating ascent en route"
  (which March's inflow does substantially more). Complements, rather than duplicates,
  `late_feb_trough_coherence.ipynb`'s structural finding: together they suggest a coherent
  physical story (moisture-driven diabatic forcing helping explain why March's structure
  reinforces where Late Feb's does not) without yet proving the causal link between the two
  diagnostics. Caveats: one ensemble comparison (27 vs. 27 seeds), not population-level; the
  pooled p=0.008 result mixes levels known to behave qualitatively differently and should
  not be expected to replicate cleanly at any single level with this few seeds; both cases
  showed similar early termination from spatial (not time) boundary exits (~8.2-8.9 days
  completed on average), so the anticipated Late-Feb-specific time-boundary bias turned out
  smaller than expected but is not zero; kinematic (RK4), no sub-grid mixing, the same
  limitation every trajectory notebook in this project carries.
  **[Weakened, 2026-11-27]** `CA_ridging_persistence_500hpa_dense_ensemble.ipynb` re-tested
  the 500 hPa comparison with proper power (n=25 per case, not 9) and found it does NOT hold
  up: dtheta p=0.3038, dq p=0.7415, both means considerably smaller than the 9-seed estimate
  and heavily overlapping distributions -- see that notebook's entry below. The pooled
  (400/500/600 hPa) p=0.008 result is not directly invalidated (those two levels were not
  re-tested with comparable power here), but should now be read with real skepticism, not
  treated as settled; `late_feb_trough_coherence.ipynb`'s structural finding is the more
  load-bearing piece of "why not Late Feb" evidence pending that re-test.
  **[Resolved, 2026-11-27]** `CA_ridging_persistence_400_600hpa_dense_ensemble.ipynb` completed
  that re-test at both remaining levels and found the pooled result's significance traces almost
  entirely to 400 hPa: there, the contrast replicates strongly at full power (dtheta p=0.0002,
  March mean=18.14K vs. Late Feb mean=2.00K); at 600 hPa dtheta stays null (p=0.3517, consistent
  with 500 hPa) and dq is significant but in the *opposite* direction from the WCB hypothesis
  (March gains moisture, Late Feb loses it). See that notebook's entry below for the full account.
- **`CA_ridging_persistence_500hpa_dense_ensemble.ipynb`** -- *motivation:*
  `march_vs_latefeb_trajectory_ensemble.ipynb`'s 500 hPa result (the one level this sub-thread
  has used throughout every prior comparison) was only suggestive (p=0.077), limited by just 9
  seeds per case at that level -- an explicitly flagged power limitation, not a different
  finding from the pooled result. Reuses the validated batch RK4 integrator verbatim with a
  denser 5x5=25-point horizontal grid at 500 hPa only (vs. the previous 3x3=9), no new fetch,
  trading the multi-level view for power at the one level that matters most for direct
  comparability. **Status: finished -- with proper power, the 500 hPa March-vs-Late-Feb day-5
  contrast does NOT hold up: a real, honest weakening of the previous notebook's headline
  claim, not a confirmation of it at higher resolution.** Mann-Whitney U: dtheta p=0.3038
  (March mean=4.63K, Late Feb mean=1.58K -- both considerably smaller than the 9-seed sample's
  8.02K/-0.72K, consistent with the earlier estimate being pulled by sample noise); dq
  p=0.7415 (March mean=-1.59 g/kg, Late Feb mean=-2.27 g/kg -- now in the *opposite* direction
  from the original sample). WCB fractions are now nearly identical between cases (loose: 0.56
  vs. 0.48; strict: 0.32 vs. 0.36, Late Feb's strict fraction now marginally *higher*). The
  scatter and histogram show heavily overlapping distributions, not two separable populations.
  Net: this does not invalidate the pooled (400/500/600 hPa) p=0.008 finding by itself (those
  two levels were not re-tested with comparable power here, and 400 hPa's original gap was
  considerably larger than 500 hPa's), but it is a documented, demonstrated case of exactly the
  small-sample instability the previous notebook's own caveats anticipated -- the pooled result
  should be treated with real skepticism pending a similar re-test of the other two levels, not
  accepted as settled. After this correction, `late_feb_trough_coherence.ipynb`'s structural
  (trough-coherence) finding is the more load-bearing piece of trajectory-adjacent evidence for
  "why not Late Feb." Caveats: still one pair of cases, not population-level; a denser but still
  non-exhaustive horizontal sampling; same kinematic-trajectory limitations as every other
  notebook in this sub-thread.
- **`CA_ridging_persistence_400_600hpa_dense_ensemble.ipynb`** -- *motivation:*
  `500hpa_dense_ensemble.ipynb` left an explicit, pre-registered gap: the pooled (400/500/600 hPa)
  p=0.008 diabatic-warming result should be "treated with real skepticism until 400 hPa and 600
  hPa are each re-tested with comparable statistical power (n~25)." Applies the identical
  methodology (same validated batch RK4 integrator, same 5x5=25 horizontal grid, same two seed
  times) independently at both remaining levels, no new fetch. **Status: finished -- the result
  is level-specific, resolving rather than merely re-testing the pooled claim: the 400 hPa
  contrast holds up strongly with proper power, while 600 hPa stays null (consistent with 500 hPa)
  and is significant in the opposite direction for one of the two variables.** At 400 hPa:
  Mann-Whitney dtheta p=0.0002 (March mean=18.14K vs. Late Feb mean=2.00K -- if anything larger
  than the original 9-seed estimate, the opposite of what happened at 500 hPa), dq p=0.0099 (March
  -3.91 vs. Late Feb -2.33 g/kg); WCB fractions sharply separated (loose 0.92 vs. 0.40, strict 0.72
  vs. 0.28). At 600 hPa: dtheta p=0.3517 (both means negative, net cooling, consistent with 500
  hPa's null); dq is nominally significant (p=0.0062) but **in the direction opposite the WCB
  hypothesis** -- March's parcels gain moisture (+0.79 g/kg) while Late Feb's lose it (-1.27
  g/kg), backwards from every other level/diagnostic in this sub-thread (WCB fractions also lower
  for March than Late Feb at this level: loose 0.16 vs. 0.36, strict 0.04 vs. 0.24). **This
  explains, rather than merely re-tests, the original pooled result: it was carried almost
  entirely by 400 hPa**, a real and now fully power-validated upper-tropospheric-specific
  diabatic-forcing asymmetry between March's and Late Feb's day-5 inflow -- narrower than the
  original pooled framing implied, but a genuine positive result, not another case-study lead that
  evaporates under proper power. Complements `late_feb_trough_coherence.ipynb`'s structural
  finding rather than competing with it. Caveats: trajectory completion rates differ noticeably by
  level/case (400 hPa: 21/25 March vs. 12/25 Late Feb completed 10 days; 600 hPa: 7/25 March vs.
  18/25 Late Feb), so the compared distributions are not perfectly matched samples of
  full-duration parcels; still one pair of cases, not population-level; same kinematic-trajectory
  limitations as every notebook in this sub-thread.
- **`CA_ridging_persistence_analog_trajectory_ensemble.ipynb`** -- *motivation:*
  `400_600hpa_dense_ensemble.ipynb` fully power-validated March's 400 hPa diabatic-warming
  signature against Late Feb -- but both cases are drawn from the same anomalous WY2026 winter,
  leaving the actual generality question (March-specific, or a general feature of strong Pacific
  ridges?) untested against independent history. **Pre-registered design, agreed before any
  trajectory was run:** select 5 historical analogs by a fixed rule (top-ranked Z500 event per
  decade 1990s-2020s by combined duration x intensity percentile, plus one same-calendar-month
  March case), none of which approach March 2026's own duration/intensity (36-year record max:
  12 days/2.29 sigma vs. March's 19 days/2.72 sigma) -- stated as "best available per stratum,"
  not discovered as a limitation after the fact. New lean fetches
  (`get_analog_trajectory_fields.py`, `get_analog_pv.py`) pull the same 11-level/-5-65N domain
  for each episode's own 10-day backward-trajectory window; the PV fetch also extends to the
  full 1000-150 hPa column (not the existing dataset's 500-50 hPa bracket), fixing a vertical-
  coverage gap found testing PV-along-trajectory directly on March/Late Feb (most WCB-flagged
  seeds spend the majority of their path below 500 hPa). Seed budget follows
  `500hpa_dense_ensemble.ipynb`'s own lesson rather than repeating
  `march_vs_latefeb_trajectory_ensemble.ipynb`'s even 9-per-level split: 400 hPa (where
  `400_600hpa_dense_ensemble.ipynb` found the signal actually concentrates) gets the dense 25-seed
  primary test, 500/600 hPa a lighter 9-seed secondary check. **Status: finished -- March's 400
  hPa diabatic-warming signature is distinctive, not a generic feature of strong Pacific ridges.**
  **[Corrected 2026-12-01, Section 10] A duration-truncation confound was checked directly --
  real for 2 of 5 analogs, but the headline finding survives on the other 3 alone.** Trajectory
  completion rate varies widely (some analogs' seeds exit the fetched domain well before the
  full 10-day window), and `dtheta` is accumulated warming from arrival back to wherever
  integration stops -- early-exiting seeds have mechanically less time to show it. March itself
  carries zero truncation sensitivity (rho=0.001, p=0.995), but 1995-02-18 (rho=0.735, p<0.0001)
  and 2016-02-06 (rho=0.336, p=0.10) do, both also low-completion (5.7, 5.1 days mean).
  Restricting to comparably-exposed trajectories (days_completed>=6) moves both substantially
  toward March and **costs them their significant difference from it** (p=0.067, p=0.189) -- the
  honest read for these two is "inconclusive," not "evidence of absence." 2009-01-10, 2004-03-14,
  and 2020-04-22 are unaffected (already well-exposed, or for 2020 negatively correlated with
  completion) and remain robustly significant on their own. Every one of the 5 analogs differs
  significantly from March (Mann-Whitney, Bonferroni bar
  p<0.01, actual p=0.0000-0.0009) **in the original, unrestricted comparison** (see the
  duration-restricted correction above for which 3 of these 5 results are duration-safe); none
  differ from Late Feb (p=0.08-0.82) -- including the two
  analogs (2016-02-06, 2009-01-10) whose own intensity/duration percentile (0.87-0.90) approaches
  March's. A dose-response regression across all 7 episodes (5 analogs + March + Late Feb) rules
  out the natural alternative explanation: a linear fit through the 6 non-March episodes is flat
  (r=-0.06, p=0.91, nominally the wrong sign) -- ridge strength does not predict 400 hPa diabatic
  warming among any of them. **[Corrected 2026-12-01]** duration-restricted, this flips to
  nominally right-signed (r=+0.36 pooled, linear-fit r=0.016, p=0.98, still not significant) --
  "flat and wrong-signed" was partly a truncation artifact; "noisy, not reliably signed either
  way" is the accurate description. Extrapolating the (restricted) flat relationship to March's own
  percentile predicts +3.3K; March's actual value is +18.14K (unrestricted) / +17.51K
  (restricted), a +14-18K residual either way -- March is a large outlier
  relative to a pattern that itself shows no dose-response at all, not the strong tail of a
  general relationship. Secondary 500/600 hPa checks are consistent, not contradictory: no analog
  shows a positive signal at either level, matching March's own 500 hPa result not holding up at
  full power either (+4.63K, p=0.30) and 600 hPa being null across every case tested to date --
  the "signal concentrates at 400 hPa" pattern appears to be general, even though its *magnitude*
  there is uniquely large for March. dq's dose-response is suggestive in the expected direction
  (rho=-0.667) but not significant at n=7 (p=0.10). Caveats: trajectory completion rates are
  generally lower for the analogs than for March/Late Feb (e.g. 1995 and 2016: 5-6 of 43 seeds
  complete the full 10 days), consistent with the already-validated spatial-boundary-exit
  behavior, not a new failure mode, but a real effective-sample-size reduction; the 1-per-decade-
  plus-bonus selection is a real, pre-registered design choice, not the only possible one, though
  the flat dose-response among the 6 non-March episodes makes a different selection unlikely to
  overturn the finding; same kinematic-trajectory limitations as every notebook in this
  sub-thread; the newly-fetched full-column PV is not yet used (fetched for a future PV-erosion-
  vs-pre-existing-air check across all 7 episodes, not run here).
  **[Corrected 2026-12-01, Sections 11.4-11.6, a third fresh-eyes review] Three further checks,
  none overturning the finding, one revealing a real (if contained) integrator bug.** A
  complementary rate-normalized (dtheta/days_completed) re-test using the full n=25 (not
  Section 10.2's reduced restricted sample) agrees with every prior reading except
  1995-02-18, whose status is genuinely method-dependent (restricted-sample p=0.067 ns vs.
  rate-normalized p=0.0004 sig) and is reported as unresolved rather than forced either way --
  2009/2004/2020 stay robust under raw, restricted, *and* rate-normalized dtheta alike, still
  sufficient alone; 2016 stays ambiguous under every method. The Bonferroni p-values (down to
  0.0000) assume 25 independent seeds, but a 5x5 spatial grid around one synoptic snapshot is
  spatially correlated, not independent -- a limitation of every dense-ensemble notebook in this
  sub-line, now stated explicitly; the magnitude gap itself (March 2-4x any other episode,
  across every correction tried) is almost certainly real, the exact p-values are not. Separately,
  fixing a latent gap in the shared integrator (`in_bounds_batch` never checked the time bound,
  only `clip_states` silently clamped it) turned out to matter: zero effect on March or any of
  the 5 analogs (0 of 150 seeds changed), but a real effect on Late Feb (17 of 25 seeds changed,
  mean dtheta 2.00K -> 1.31K) -- Late Feb's trajectories were silently running 2 days past the
  legitimate fetch window on frozen boundary data, exactly the clipping
  `march_vs_latefeb_trajectory_ensemble.ipynb`'s own text predicted but the code never enforced.
  Doesn't affect this notebook's primary test (March, not Late Feb, is the comparison that
  matters, and March had zero affected seeds) but likely affects Late Feb's published numbers in
  that notebook and in `500hpa_dense_ensemble.ipynb`/`400_600hpa_dense_ensemble.ipynb`, which
  share the identical Feb28-seed/Feb20-fetch-start structure -- flagged for a cross-notebook fix,
  not yet done. Exit-reason tracking also clarified why 1995/2016/2020 have low completion: 70 of
  76 early exits are longitude-box exits (seeds drifting out of the fetched domain, mostly
  westward), not vertical ones -- a domain-width artifact of this diagnostic, not evidence of
  unusually vigorous ascent.
  **[Fixed 2026-12-01, a fresh-eyes software-and-science review] A real reproducibility bug
  caught and fixed, plus a substantive new test.** Section 10.6 as originally written could not
  reproduce its own claimed results -- it referenced a `summary_v2` that no cell actually created,
  and the redefined `in_bounds_batch` had a signature incompatible with the unmodified
  `integrate_ensemble`; a top-to-bottom rerun would have crashed with `NameError`. The previously
  reported numbers were correct (verified externally before being written up) but the notebook
  couldn't generate them itself; fixed by adding the missing integration cell. Separately, a new
  **Section 8.5** tests the hypothesis's most literal claim directly: does deep-tropical
  trajectory origin (`min_lat`, already computed, never reported for the analogs) generalize the
  same way the diabatic-warming question does? **It does not, either:** four of five analogs
  never approach the deep tropics (21-30N mean vs. March's 11.0N/Late Feb's 7.0N); 2004-03-14 is
  the exception, reaching nearly as far south as March (14.4N, p=0.065) while still being one of
  the most robustly *negative* diabatic-warming cases -- a second independent historical episode
  reproducing the origin-vs-transformation dissociation Late Feb first showed. A sensitivity
  sweep of Section 10.2's `THRESH=6` choice (checked 5-8) confirms the pattern wasn't threshold-
  dependent, with one new caveat: 2020-04-22 loses significance only at the most extreme
  restriction (THRESH=8, n=4), from sample size alone, not a sign reversal.
  **[Fixed 2026-12-02, fresh-eyes reproducibility review -- actually re-executed end to end in a
  fresh kernel, not just inspected] Two real bugs found, both missed by every prior pass because
  this notebook's stored outputs all carried `execution_count: None`, which turned out not to be
  benign.** (1) Section 8.5's `min_lat` test referenced `d400` before it was ever assigned (the
  assignment lived in Section 10.1, added later) -- a genuine "Restart & Run All" crashed with
  `NameError`, exactly why every execution count was `None`: the notebook could not be linearly
  re-run as saved. Fixed by moving the assignment earlier; safe since `summary` is finalized
  before Section 8.5 and never mutated afterward. (2) Section 10.6's exit-reason table used
  `.fillna('time_low(pre-fetch-window)')` to label time-bound exits, but those are stored as the
  literal empty string `''`, not `NaN` -- `fillna` was a silent no-op, so the stored table's
  labeled column could not have come from actually running this code (the counts were always
  correct; only the column header was wrong). Fixed with `.replace('', ...)`.
  **Net effect on this entry: none.** Re-running the fixed notebook end to end reproduces every
  primary-test and dose-response number cited above exactly (Section 7, Section 8.5's `min_lat`
  result, Section 9, Sections 11.1-11.4); the only other deltas were version-dependent
  float-formatting noise and one already-flagged-fragile secondary (500 hPa) number for
  2016-02-06, the lowest-completion-rate analog, which this entry never relied on.
- **`CA_ridging_persistence_pv_erosion_generality.ipynb`** -- *motivation:*
  `trajectory_pv_destruction.ipynb` found 22/25 (88%) of March's 400 hPa trajectories show PV
  destruction -- the sharper, more direct test of Davis's actual claimed mechanism (PV
  erosion) than theta/q warming alone -- but at n=1, same limitation
  `analog_trajectory_ensemble.ipynb` closed for diabatic warming. Reuses that notebook's
  identical 400 hPa, 25-seed ensembles, seed times, and **corrected** integrator (its Section
  11.6 time-bound fix) verbatim, plus a new matching full-column PV fetch for March/Late Feb's
  own window (`get_march_latefeb_pv.py`, closing the same vertical-coverage gap
  `get_analog_pv.py` already fixed for the 5 analogs). **A real design correction made during
  the build, caught by the notebook's own validation step before trusting any analog
  comparison:** a naive full origin-to-arrival PV delta does not reproduce the published 22/25
  baseline (only 9/25, 36%, mean *positive* +0.010 PVU) -- it conflates the much larger
  climatological PV increase during ascent through the lower/mid troposphere with the smaller
  diabatic-erosion signal the published result specifically isolated by restricting to the
  final, observable (p<=500 hPa) ascent segment. Switched to replicating that windowed
  definition with the new, more complete data; this reproduces the published baseline exactly
  (22/25, 88%, mean=-0.186 PVU) before any generality claim was tested.
  **Status: finished -- a genuine dissociation from the theta/q result, not a weaker echo of
  it.** On raw windowed `dpv`, no analog differs significantly from March, and two (1995-02-18,
  2020-04-22) show numerically *more* total PV destruction than March's own -0.186 PVU; no
  dose-response outlier either (flat, non-significant fit through the other 6, March's residual
  a modest -0.10 PVU vs. theta/q's dramatic +17.6K). But the episodes split cleanly by how long
  their observable window lasts: March (2.18 days), 1995, and 2020 all erode at a fast,
  comparable rate (-0.12 to -0.15 PVU/day); 2009-01-10, 2016-02-06, and 2004-03-14 erode more
  slowly over a longer window (-0.016 to -0.055 PVU/day) -- and it is specifically this second
  group that differs significantly from March on the rate-normalized metric (p=0.0003, 0.0079,
  0.0017, all clearing a p<0.01 Bonferroni bar), while 1995/2020 do not. Read across all three
  now-tested axes (deep-tropical origin: not March-specific; diabatic warming magnitude: March-
  specific; PV-erosion total: not March-specific; PV-erosion rate: partially March-specific,
  grouping it with only 2 of 5 analogs): reaching the tropics and eroding PV along the way both
  look like routine parts of ridge-building WCB-type outflow: what singles out March is the
  magnitude of warming and the speed of the accompanying erosion, not either process's mere
  presence. Late Feb, not March, is the actual outlier on raw PV erosion -- the weakest of all
  seven episodes (36% destroyed, mean=-0.015 PVU, essentially zero net erosion) -- coherent with
  its own near-absent diabatic-warming signature rather than contradicting it.
  **Caveats:** same spatial-non-independence limitation as every dense-ensemble notebook in this
  sub-line (25 seeds are a correlated spatial grid, not independent trials); `days_in_window`
  itself varies 2.2-8.8 days across episodes, not independently duration-controlled beyond the
  rate-normalization already applied; full-path `dpv` is retained only as a descriptive,
  different-quantity check, not a weaker version of the windowed result; same kinematic-
  trajectory limitations as every notebook in this project's trajectory sub-line.
  **[Added 2026-12-01, Section 9] The literal hypothesis claim -- DT-theta itself, not a 400 hPa
  proxy -- was then tested directly, using the project's own validated `dynamic_tropopause_theta()`
  (reused verbatim from `dt_theta.ipynb`) joined against this notebook's PV-erosion results and
  `analog_trajectory_ensemble.ipynb`'s 400 hPa warming, across all 7 episodes.** 400 hPa warming
  magnitude, not PV erosion (total or rate), is the better predictor of each episode's own
  realized DT-theta: a line fit through the other 6 episodes' warming predicts March's DT-theta
  almost exactly (residual -0.12); the same fit using PV erosion leaves a 25-33x larger residual
  (+3.0 to +3.9). None of the three correlations reach significance at n=7, so this is
  suggestive, not conclusive -- but it reframes the open question from "why does March's PV
  erode faster" to "why does March warm so much more," tying back to the warming result that's
  already this investigation's most hardened finding. One unresolved anomaly, flagged not
  explained: 2016-02-06 has the second-highest DT-theta of all seven episodes (4.49, nearly
  matching March) despite unremarkable warming and erosion at 400 hPa -- a candidate for testing
  other vertical levels in a future notebook. **A real correction caught before publishing, not
  after:** an initial join used Late Feb's pre-integrator-fix warming value (1.997K, from a stale
  CSV) instead of this notebook's own already-corrected value (1.315K) -- caught only by
  actually re-executing the join code rather than trusting a hand-assembled table, the same
  lesson the Section 10.6 integrator fix was about in the first place.
- **`CA_ridging_persistence_eulerian_warming_proxy_validation.ipynb`** -- *motivation:* the
  warming-predicts-DT-theta finding above rests on n=7 episodes, p=0.22-0.82 -- the weakest
  statistical foundation under the one positive, novel finding in this thread, while every null
  result elsewhere in this project got tested against a 48-95-event population. The real
  predictor (trajectory-based 400 hPa `dtheta`) only exists for those 7 cases, since it needs an
  expensive kinematic fetch; scaling it up needs either many more trajectory fetches or a
  validated cheap proxy. Built one: CA-box 400 hPa theta anomaly at an episode's own day-5
  arrival reference, minus a subtropical upstream source-box anomaly some days earlier --
  computable from `upstream_pv_theta_<year>.nc`'s full 1990-2026 record (unlike the trajectory
  fetches, which only cover 7 episodes). **Validated against the n=7 known truth values first,
  not assumed.** A 20-combination sweep (5 source boxes x 4 lags) is mostly positive, several
  cells moderately-to-strongly so (Pearson r up to 0.86), but **0 of 20 clear a Bonferroni bar**
  for that many comparisons, and an arrival-only baseline (no upstream differencing at all)
  scores almost as well (r=0.73) -- suggestive, not rigorous, and a real caveat that whatever
  skill exists may just reflect coincident regional warmth rather than a genuine upstream
  precursor signal. One design (the widest, least-arbitrary source box, a round mid-range 9-day
  lag) was committed to *before* running the population test, not the sweep's own cherry-picked
  maximum. **Status: finished -- the proxy does not corroborate the warming-DT-theta link at
  population scale, and is nominally wrong-signed for the outcome that matters.** Across the
  full 48-event 1990-2025 Z500 record: proxy vs. duration rho=0.176 (p=0.23, ns); vs. peak
  intensity rho=0.052 (p=0.73, ns); vs. realized DT-theta (`peak_dt_theta_sanom`, validated
  against the published 1990-2025 median/max of 1.66/4.53 before trusting anything new)
  rho=-0.125 (p=0.40, ns, wrong-signed). The same pattern this project has hit with every other
  Eulerian proxy tried (`trough_latitude.ipynb`'s equatorward-extent metric chief among them):
  encouraging at small n, gone at real power. **Does not refute `pv_erosion_generality.ipynb`
  Section 9's trajectory-based finding** -- that stands on its own terms -- but shows the cheap
  two-point Eulerian differencing is not an adequate substitute for it (likely conflating
  advection, mixing, and genuine diabatic heating in a way a real parcel-following trajectory
  does not). **The n=7 foundation under the warming-DT-theta link is therefore still exactly as
  thin as flagged** -- closing it rigorously now has only one remaining path, extending the real
  trajectory/PV fetch to more historical events, not a cheaper proxy. **Caveats:** the source
  dataset's own domain floor (15N) cannot reach the true back-trajectory minimum latitudes
  reported elsewhere (7-30N, several below 15N), so the source boxes are a compromise, not a
  literal reconstruction of the trajectories' own path; the proxy's specific functional form
  (two fixed boxes, one lag, raw difference) was not exhaustively justified against alternatives
  (e.g. a full time-integrated advection/diabatic-tendency budget); same n=7 sample-size,
  non-independence, and correlational-not-causal caveats as every validation step in this
  project's trajectory sub-line.
- **`CA_ridging_persistence_400hpa_warming_decomposition.ipynb`** -- *motivation:*
  `400_600hpa_dense_ensemble.ipynb` found a strong 400 hPa diabatic-warming contrast but only
  reported start/end summary deltas per seed. This notebook decomposes the mechanism: the full
  per-step pressure, vertical velocity, potential temperature, and specific-humidity history of
  the same 50 trajectories (25 seeds x 2 cases, 400 hPa only), re-run with full history retained
  instead of only start/end deltas, re-ordered to forward-chronological (origin -> arrival) time.
  No direct precipitation field exists over the trajectory domain
  (`trajectory_fields_202602-202604.nc` carries only u/v/w/t/q), so the project's established
  dtheta>0-and-dq<0 WCB-like proxy stands in for precipitation exposure rather than a new fetch.
  **Status: finished -- March's warming is a broadly distributed, ensemble-wide, consistently-timed
  ascent event; Late Feb's is a scattered, partially-compensating mixed population with no shared
  mechanism. A mechanistic explanation, not merely a re-confirmation, of the population contrast.**
  **100% of March's seeds (25/25) warm** (median=17.10K, IQR=[12.04, 22.58], min=5.64K -- the mean
  is representative of the whole ensemble, not outlier-driven); Late Feb's median is **negative**
  (-1.96K, IQR=[-9.29, 16.42]), only 48% of its seeds warm at all -- a genuinely bimodal
  population where the positive mean (2.00K) is not representative of a typical trajectory.
  Warming concentrates during ascent (w < -0.05 Pa/s) in both cases, with non-ascending phases
  partially clawing warming back (March: ascent contributes +25.7K against a net +18.1K; Late Feb:
  +12.4K against a net +2.0K) -- the same qualitative mechanism operates in both, but March's
  per-seed ascent-attributed fraction is tightly consistent (IQR [1.25, 2.00]) while Late Feb's is
  wide and includes near-zero/negative values (IQR [-0.06, 1.79]); both spend a similar fraction of
  time ascending (31.2% vs. 27.0%), so the asymmetry is in warming-per-ascending-step, not
  ascent frequency. The single largest warming step occurs, for March, at a tightly clustered
  74-75% of the way from origin to arrival (IQR [0.71, 0.82], std=0.14) at a consistent
  mid-tropospheric pressure (mean 556 hPa) -- **100% of March's seeds have this step coincide with
  active ascent** (w < -0.1 Pa/s) -- while Late Feb's analogous event is scattered across the
  entire trajectory (IQR [0.26, 0.92], std=0.36) and coincides with ascent in only 76% of seeds.
  The full-trajectory WCB-proxy fractions exactly reproduce the earlier start/end-based numbers
  (loose 0.92/0.40, strict 0.72/0.28), confirming those were not an endpoint artifact.
  **Interpretation: March's circulation organized a consistent, reliable diabatic-heating pathway
  into the ridge-building air that essentially every sampled parcel experienced; Late Feb's did
  not.** Caveats: "ascent" uses a single instantaneous w threshold, not the only possible
  definition; attribution ratios exceeding 100% reflect real partial compensation, not an error;
  precipitation exposure remains a proxy, not a direct field; still one pair of cases (400 hPa
  only), not population-level; same kinematic-trajectory limitations as every notebook in this
  sub-thread.
- **`CA_ridging_persistence_400hpa_warming_decomposition_generality.ipynb`** -- *motivation:*
  `400hpa_warming_decomposition.ipynb` found March's 400 hPa warming is not just larger than Late
  Feb's but *structurally different* -- broadly distributed (100% of seeds warm), tightly timed
  (std of max-warming-step fraction=0.14), and 100% ascent-coincident, vs. Late Feb's scattered,
  bimodal, partially-compensating population. That was a single case pair. Extends the identical
  per-step decomposition to the same 5 historical analogs used throughout this project's
  generality tests -- no new fetch (`analog_trajectory_fields_<label>.nc` already pulled by
  `analog_trajectory_ensemble.ipynb`), reusing its corrected (`in_bounds_batch` time-bound-fixed)
  integrator. **A real memory-management fix needed first:** holding all five u/v/w/t/q
  interpolators resident across six files in one process hit this login node's hard 30 GiB
  per-user cgroup limit (SIGKILLed with no traceback on the fifth variable); fixed with a
  two-phase build (u/v/w for integration, then free u/v and build t/q, keeping w) that peaks at 3
  variables instead of 5, confirmed safe on a single-file dry run before committing to the full
  six-file loop. **Status: finished -- March's joint consistency-and-magnitude signature is
  unique among all 7 episodes, but no single consistency metric on its own generalizes into a
  predictor.** March alone is extreme on all three consistency axes simultaneously:
  `frac_warm=1.00` (next-highest: 0.60), `pct_ascent_coincident=1.00` (next-highest: 0.84), and
  the tightest timing (`std_frac_through_path=0.144`) -- no analog or Late Feb matches that
  *combination*. But each metric tested individually against `mean_dtheta`, or against ridge
  duration x intensity, across all 7 episodes is non-significant (Spearman rho=-0.43 to +0.67,
  p=0.10-0.59), with clean counter-examples: 2009-01-10 has nearly March-tight timing (std=0.177)
  while net-cooling (-1.09K); 2004-03-14 has the *narrowest* ascent-attribution spread of any
  episode (tighter than March's) while being the single most negative-dtheta case (-4.60K) -- the
  tightest "consistency" signature in the dataset belongs to the episode that cools most
  reliably, not one that warms. **Interpretation: ensemble-wide consistency and warming magnitude
  are related but separable properties**, the same pattern already found for
  deep-tropical-origin-vs-warming (`analog_trajectory_ensemble.ipynb`) and
  PV-erosion-magnitude-vs-rate (`pv_erosion_generality.ipynb`). This sharpens the original
  March-vs-Late-Feb finding into a population-anchored one; it does not upgrade "consistency"
  into a free-standing explanatory variable. **Caveats:** correlational and n=7, not built to
  reach significance on its own; same single-threshold-ascent-definition,
  proxy-not-direct-precipitation, and kinematic-trajectory limitations as every notebook in this
  sub-thread.
- **`CA_ridging_persistence_hypsometric_sufficiency_check.ipynb`** -- *motivation:* every test in
  this sub-thread so far is correlational across cases (does X track warming or ridge strength);
  none tests causal/dynamical plausibility directly. The hypsometric equation ties a pressure
  layer's thickness change directly to its mean virtual-temperature change
  (`dZ = (Rd/g) * Tv_mean * ln(p_bottom/p_top)`) -- holding the 1000 hPa lower boundary fixed
  within one episode, the *change* in 1000-500 hPa (and, as a sensitivity check, 850-500 hPa)
  thickness between a pre-ridge reference date and the date of peak CA-box Z500 is a direct,
  deduced prediction of how much Z500 itself should rise, compared against the actually-observed
  rise from the project's own `z500_t700_ca_<year>.nc` series. No new fetch -- column
  temperature/humidity at all 11 levels already exist in the same `trajectory_fields_*.nc` files
  the trajectory ensembles use. Swept, not hand-picked: 3 pre-ridge baseline offsets (0, -2, -4
  days before onset) x 2 layer choices, 6 combinations per episode, across the same 7 validated
  episodes used throughout this sub-thread. **[Fixed, fresh-eyes review] The Z500-peak search
  window was not clipped to each trajectory file's own actual time coverage** -- two analogs'
  nominal episode windows extend past their fetched record, so `t_peak_date` could land outside
  the data actually available and every downstream profile lookup would silently snap
  (`.sel(..., method='nearest')`) to a stale day rather than the real peak. Fixed by intersecting
  the search window with each trajectory file's own `[time.min(), time.max()]`. **Status:
  finished -- the warming is dynamically sufficient (order-1 thermal/actual ratios) for most
  episodes, which is reassuring physical consistency but not itself a March-specific signature;
  the fix sharpens, not overturns, the one robust outlier (2004-03-14) into a much more
  unambiguous one, and surfaces a new high point (2020-04-22) the uncorrected version missed.**
  At the primary design (offset=0, 1000-500 hPa), `frac_explained` (thermal/actual) now ranges
  0.01-2.30 across all 7 episodes (was 0.50-1.78 pre-fix); March's 1.42 is essentially tied with
  2016-02-06's 1.43, not a standout. The single-day-pair design is genuinely noisy (individual
  combinations for the same episode swing by up to ~2x, e.g. 2009-01-10: 1.58 to 0.34), but
  averaged across all 6 sweep combinations (fig: §3b dot-plot, March/Late Feb/analogs by marker
  and color, outlier directly annotated): 2020-04-22 (1.19) and 2016-02-06 (1.02) are the high
  end, Late Feb (1.01) and March (0.96) sit together in the middle, 2009-01-10 (0.74) and
  1995-02-18 (0.62) are moderate, and 2004-03-14 (0.15) stands alone at the bottom. **2004-03-14
  is the one case low under every single one of the 6 combinations, now by a wide margin** (mean
  0.15, range 0.01-0.24, was mean 0.41/range 0.29-0.50 pre-fix -- no other episode's mean falls
  below 0.6) -- thermal expansion explains almost none of its Z500 rise, meaning a non-thermal
  contribution does nearly all the work for that episode specifically. This is not an isolated
  finding: it independently corroborates `analog_trajectory_ensemble.ipynb`'s and
  `pv_erosion_generality.ipynb`'s own result that 2004-03-14 has the most robustly *negative*
  400 hPa diabatic warming of all 7 episodes (dtheta=-4.60K) -- a kinematic Lagrangian trajectory
  calculation and an Eulerian hypsometric consistency check, two unrelated methods, independently
  agreeing that this one episode's ridge is built almost entirely dynamically, not
  thermodynamically. **What this means for the hypothesis:** answers "is March's warming
  dynamically sufficient to matter" with a clear yes (the thermal term is the right order of
  magnitude, sometimes exceeding the observed rise), confirming ordinary warm-core synoptic
  dynamics operate as expected -- but it does **not** show March is distinctive on this
  diagnostic the way it is on absolute warming magnitude and structural consistency (both
  already established): 2020-04-22 and 2016-02-06 both show comparable-or-higher thermal
  sufficiency. The genuinely March-specific fact, now reconfirmed by a fourth independent
  method, remains the same one found throughout this sub-thread -- the absolute *magnitude* of
  the warming (`dZ500_actual`, 127-216m across the sweep, the largest of the 7 episodes, roughly
  double the next-largest case's 64-179m range), not a qualitatively different dynamical
  balance. **Caveats:** single-day-pair differencing is noisy, as the sweep itself shows;
  virtual temperature is used throughout but the moisture correction is small at these levels;
  the fixed-1000-hPa-lower-boundary assumption is exactly what a low ratio is evidence against
  (as for 2004-03-14), not an independent validation of it; the window-clipping fix means
  several analogs' `t_peak` now falls earlier in their nominal episode than originally intended
  -- the correct fix for data availability, but "the episode's own peak" is in practice "the
  peak within however much of the episode was actually fetched"; the within-episode physical
  check is deductive, but the cross-episode comparison retains the same correlational-epistemic
  status as every other notebook in this project.
- **`CA_ridging_persistence_warming_segment_coherence.ipynb`** -- *motivation:*
  `400hpa_warming_decomposition.ipynb` answered the *temporal* and *vertical* coherence
  questions (warming clusters at a consistent ~74-75% trajectory fraction and ~556 hPa mean
  pressure) but not the *geographic* one -- knowing the warming happens at a consistent timing
  and pressure doesn't establish the 25 parcels pass through the same *place*, which is the
  specific question needed to call this one real synoptic feature rather than 25 scattered
  ascent events. Re-integrates the identical 25-seed (5x5 grid, 400 hPa, March 16) ensemble
  with full per-step history, identifies each seed's own warming segment via an independent
  1-day sliding-window scan (a different method than the prior notebook's single-step
  approach, a mild cross-check), and maps the segments' lon/lat against the Z300/PV anomaly
  field. No new fetch. **Status: finished -- the 25 trajectories warm in a geographically
  coherent corridor, not along scattered, unrelated pathways, and that corridor sits in a
  physically sensible location (the leading edge of a trough).** Warming-segment midpoints
  cluster tightly (lon mean=207.3E std=13.2 deg, lat mean=27.5N std=8.3 deg) against a fetched
  domain an order of magnitude larger (140-250E, 15-65N) -- visually a tight, fan-like bundle
  funneling from the subtropics/tropics toward the CA box, not 25 independent tracks. The
  corridor threads the boundary between a cold/trough anomaly and the warm/ridging anomaly
  approaching the CA box in the Z300 field, and near a tongue of depressed DT-pressure adjacent
  to higher values in the PV field -- the classic baroclinic-zone location for ascent ahead of
  a trough, not an arbitrary region. Temporal clustering reinforces this: 24 of 25 strong
  seeds warm on March 12-14 (one outlier March 6), matching the prior notebook's independently-
  derived ~74-75%-trajectory-fraction clustering -- two different methods agreeing on both when
  and where. Mean vertical velocity during the segment is strongly negative for every seed
  (-0.386 Pa/s), consistent with the prior notebook's 100%-ascent-coincidence finding. Net:
  gives the 400 hPa diabatic-warming result (the one trajectory asymmetry in this sub-thread
  that survives proper power) a fuller physical picture -- not just "March's inflow warms
  more," but "via a shared ascent corridor at a consistent location, pressure, and timing," the
  signature of one real synoptic event, not 25 coincidentally similar numbers. Caveats: the
  sliding-window segment method is one reasonable choice among several; the "most common date"
  map represents the majority but not all segments (one outlier sits well outside the main
  corridor); this characterizes coherence within March's own ensemble, not a comparison against
  Late Feb's (already shown scattered by a different measure in the prior notebook); same
  kinematic-trajectory limitations as every notebook in this sub-thread.
- **`CA_ridging_persistence_warming_trough_overlay.ipynb`** -- *motivation:*
  `400hpa_warming_decomposition.ipynb`'s conclusion assumed the trajectory-based warming
  "complements rather than duplicates" `late_feb_trough_coherence.ipynb`'s trough-object finding,
  without actually checking the spatial relationship. Re-runs the identical 25-seed march_day5
  400 hPa ensemble with exact calendar timestamps, then reuses `trough_coherence_population.ipynb`'s
  validated connected-component trough tracker -- extended to return the object's full spatial mask,
  not just its centroid -- to classify each seed's own warming location as within, upstream (west),
  or downstream (east) of the trough tracked across March's full 19-day episode (seeded cleanly at
  day 0, tracked gap-free every day). No new fetch. **Status: finished -- a clean, complete result:
  0/25 seeds warm within or downstream of the tracked trough; 17/25 (68%) are upstream (west), 8/25
  (32%) flank it (same longitude band, different latitude, outside the mask).** Warming magnitude
  is similar in both groups (mean 1.09 vs. 1.00 K/step), so this isn't driven by a subset behaving
  differently. Many "upstream" seeds sit within 0.03-2 degrees of the trough's own western edge --
  essentially touching its boundary from the west, not far removed. Warming-moment latitudes
  (16.3-46.1N, mostly 17-33N) sit well south of the trough's own ~45N centroid. **Net: the
  trajectory-based warming and the tracked trough genuinely are spatially distinct features, not
  two views of the same event** -- consistent with Davis (2026)'s "Anti-AR" framing (an AR-like
  moisture stream feeding diabatic heating into the ridge *from upstream*, separate from the
  trough's own dynamics), now given a specific spatial signature rather than staying qualitative.
  **Flagged, not resolved: an apparent tension with the concurrently-developed
  `warming_segment_coherence.ipynb`**, which independently finds the same corridor sits "the
  classic baroclinic-zone location for ascent *ahead of* a trough" (i.e., downstream) --
  the opposite directional claim from this notebook's upstream/flanking-only classification, even
  though the two notebooks agree on timing, ascent, and overall geographic coherence. The likely
  explanation is a difference in operational definition (this notebook's single, continuity-tracked,
  population-level trough object vs. a qualitative read of the local Z300/PV pattern that may
  describe a different or more local feature), not a computational error in either -- a direct
  side-by-side reconciliation (overlaying this notebook's tracked boundary onto the companion
  notebook's corridor map) is a well-defined, specific follow-up, not attempted here.
  **[Reconciled]** `CA_ridging_persistence_trough_location_reconciliation.ipynb` confirms this
  guess was right: an unconstrained scan finds a second, separate, lower-latitude (~30N) trough
  object consistently present on the warming dates, much closer to the corridor (mean 5.4 deg)
  than this notebook's continuity-tracked ~45-58N object (0/25 within 15 deg) -- both notebooks'
  classifications are correct, for two different, genuinely coexisting trough features. Caveats: PV
  (500-50 hPa coverage only) is shown for context, not used in the classification itself, since a
  majority of seeds' warming-moment pressure is below 500 hPa; the "flanking" category isn't
  subdivided by latitude side and could in principle sit east of the trough's *local* axis even
  within its overall longitude span (a plausible partial contributor to the tension above); single
  case (March only), not population-level; not yet run for Late Feb as a contrast.
- **`CA_ridging_persistence_trajectory_pv_destruction.ipynb`** -- *motivation:* warming alone
  does not establish that the diabatic process actually modifies PV the way ridge-building WCB
  outflow classically does -- without checking PV directly, "warming happens in a coherent
  corridor" and "the ridge builds" remain two separately-true facts, not a demonstrated link.
  A full Lagrangian diabatic PV *tendency* (Hoskins et al. 1985) needs the spatial gradient of
  the heating rate, which independent single-path trajectories at one level cannot provide
  without a dense 3D cluster -- explicitly not attempted. Instead: samples the gridded PV field
  (`upstream_pv_theta_2026.nc`, already fetched) along the identical 25-seed march_day5 400 hPa
  ensemble, the same way theta/q were already sampled, to check whether PV drops during/after
  each seed's own warming segment, plus before/after spatial maps. No new fetch. **A first
  design (1-day windows just before/after each segment) failed outright** -- only 1 of 25 seeds
  had both windows defined, because parcels sit below 500 hPa (outside the PV field's 500-50 hPa
  coverage) for most of the path, only entering the valid range once ascent is already
  underway -- a real physical limitation, not a bug, recorded as a methodological lesson. Fixed
  by comparing PV at the earliest observable point (mean 2.18 days before arrival) against PV at
  arrival. **Status: finished -- PV decreases along the large majority of trajectories over the
  observable portion of ascent, with the right sign for ridge-building outflow, and the result is
  statistically robust.** 22 of 25 seeds (88%) show PV decreasing (median dPV=-0.194 PVU,
  mean=-0.186 PVU, Wilcoxon p=0.0001). Spatial maps show the corridor's arrival-ward end sitting
  within the region where the Z300/DT-pressure ridge anomaly visibly strengthens between March 10
  (before) and March 16 (after). Important caveat on causation: this is Lagrangian PV *change*
  (advection + diabatic effects combined), not an isolated diabatic tendency -- a parcel can lose
  PV just by moving across ambient gradients, independent of heating; a clear, ascent-timed,
  88%-consistent decrease is good supporting evidence for a real diabatic contribution, not formal
  proof of one. **An unresolved tension flagged honestly:** the concurrently-developed
  `warming_trough_overlay.ipynb`, using a validated population-scale trough tracker rather than a
  qualitative map read, finds 0/25 seeds warm within or downstream of the tracked trough (all
  upstream/flanking) -- directly conflicting with this notebook's and
  `warming_segment_coherence.ipynb`'s own qualitative description of the corridor as sitting
  "ahead of" a trough. This notebook's PV-destruction finding does not depend on resolving that
  tension (the sign/significance holds regardless of the trough-relative label), but the precise
  dynamical story (outflow feeding the trough's downstream flank vs. a separate upstream moisture
  stream closer to Davis's "Anti-AR" framing) remains genuinely open pending reconciliation.
  **[Reconciled below]** `CA_ridging_persistence_trough_location_reconciliation.ipynb` resolves
  this: the warming corridor sits near a second, separate trough object that both this notebook's
  maps and `warming_segment_coherence.ipynb` were seeing, genuinely distinct from the
  continuity-tracked ~45-58N object `warming_trough_overlay.ipynb` classified against -- not a
  contradiction, two real coexisting features. **[Tested below]**
  `CA_ridging_persistence_subtropical_trough_pv_budget.ipynb` then asked whether that subtropical
  trough is actually part of the PV-destruction process or merely nearby -- a genuinely mixed
  answer (no significant distance-dPV relationship; a weak but consistently-signed east-vs-west
  asymmetry in a noisy gridded tendency diagnostic), not a clean yes. Caveats: PV observable only
  for the final ~2.2
  days of each trajectory on average (the field's own coverage, not a free choice); daily PV
  resolution interpolated against 20-min trajectory steps; n=25 single-case seeds, not
  population-level; same kinematic-trajectory limitations as every notebook in this sub-thread.
- **`CA_ridging_persistence_trough_location_reconciliation.ipynb`** -- *motivation:*
  `warming_trough_overlay.ipynb` (using the project's validated, continuity-tracked trough
  object, seeded near the established (45N, 205E) reference point) found 0 of March's 25 warming
  segments sit within or downstream of it; `warming_segment_coherence.ipynb` independently
  described the same corridor, by eye, as sitting "ahead of a trough" -- an open, explicitly
  flagged tension between a quantitative and a qualitative read of the same corridor. Tests the
  likely explanation directly: that the two notebooks describe two different trough objects, not
  one. Runs the connected-component tracker *unconstrained* -- labeling every distinct trough-like
  feature on the relevant dates, not just the one seeded near the reference point -- and finds the
  nearest object to each warming segment, whatever it is. Reuses `trough_coherence_population.ipynb`'s
  exact tracker and `warming_trough_overlay.ipynb`'s exact 25-seed ensemble and warming-point
  extraction, verbatim, no new fetch. **Status: finished -- the tension is resolved as a
  difference in which of two genuinely distinct, coexisting trough objects each notebook was
  describing, not a contradiction or an error in either one.** On every warming date (March
  12-15), the domain consistently contains two to three distinct trough objects: a large,
  far-northern one (57.6-60.2N, 230-234E) sitting 18.3-21.5 degrees from the (45N, 205E)
  reference point -- notably, the reference point itself does not sit inside any detected trough
  object on these dates, visible directly in the map as a weak transition zone -- and a separate,
  consistently-present, lower-latitude object (29.5-33.5N, 187-194E) much closer to the warming.
  Mean distance from a warming point to the nearest trough object of any kind is 5.42 degrees (one
  seed lands literally inside one); zero of 25 seeds' nearest object is within 15 degrees of the
  reference point. `warming_trough_overlay.ipynb`'s classification is accurate for the specific,
  continuity-tracked ~45-58N object central to this project's dipole-intensification/pulse-
  mechanism sub-thread since `day5_dipole_intensification.ipynb` -- the warming genuinely is not
  associated with that object. `warming_segment_coherence.ipynb`'s qualitative read was also
  correct, describing this separate, independently-real, lower-latitude trough instead. Neither
  notebook erred; each implicitly assumed there was only one trough worth discussing. Net: March's
  upper-tropospheric flow hosts at least two independent trough features simultaneously on these
  dates -- the established mid/high-latitude one tied to the reinforcement-pulse story, and a
  separate subtropical one the diabatically-warming, PV-destroying trajectories pass near en
  route to the CA ridge -- two coexisting but distinct upstream ingredients, not one. Caveats: the
  -150m threshold, 4-pixel minimum, and 15-degree "near the reference point" cutoff are the same
  reasonable-but-not-objectively-derived choices every notebook in this sub-thread inherits; uses
  unconstrained *daily* detection (no continuity tracking across days), so cannot say whether the
  southern object is itself persistent/coherent across the episode the way the northern one was
  shown to be -- a well-defined follow-up if this feature matters further; single case (March
  only).
- **`CA_ridging_persistence_warming_trough_reconciliation.ipynb`** -- *motivation:* an
  independent attempt at the same open tension, started before `trough_location_reconciliation.ipynb`'s
  result was available. Tests a different candidate explanation: that the two notebooks
  characterized different *points along the same event* (an instantaneous max-warming-step vs. a
  1-day segment with a start and end), rather than different objects. Re-runs the identical
  25-seed ensemble and applies both notebooks' location-finding methods (the single-max-step
  method and `warming_segment_coherence.ipynb`'s 1-day sliding-window segment method, reused
  verbatim) to the same trajectories, then classifies all three resulting points (max-step
  instant, segment start, segment end) against the continuity-tracked ~45N trough object. No new
  fetch. **Status: finished -- the point-vs-segment hypothesis is real but partial, and is fully
  explained (not contradicted) by `trough_location_reconciliation.ipynb`'s two-objects finding.**
  There is a genuine eastward shift from segment-start (18 upstream, 6 flanking, matching the
  single-instant result almost exactly: 17/8) to segment-end (8 upstream, 16 flanking) -- more
  than half the seeds move from clearly upstream to merely off-axis as the parcel approaches
  arrival -- but the shift stops at "flanking," never reaching downstream or within, at any point
  tested. This is exactly what the two-coexisting-objects finding predicts: the segment-end point
  was never approaching the *tracked* 45N object's downstream side at all, because the warming
  corridor sits next to a geographically separate southern object this notebook's classifier
  never tested against -- ruling out "same object, later point" clears the way for "different
  object" to be correct, rather than competing with it. Caveats: did not subdivide the "flanking"
  category by north/south side (the companion notebook's unconstrained scan supersedes this by
  finding the actual second object directly); single case, not population-level; same
  trough-tracker parameters as the rest of this sub-thread, not independently re-tuned.
- **`CA_ridging_persistence_subtropical_trough_pv_budget.ipynb`** -- *motivation:*
  `trajectory_pv_destruction.ipynb` found 22/25 of March's 400 hPa trajectories show PV
  decreasing (median -0.194 PVU, p=0.0001); `trough_location_reconciliation.ipynb` found those
  same trajectories pass near a genuinely separate subtropical trough object. Neither tested
  whether the PV decrease is actually *associated with* that trough, or whether the heating
  produces a PV tendency of the sign dynamical theory predicts. Same standard as the parent
  notebook: a full Ertel PV tendency (absolute vorticity dotted with the 3D gradient of
  diabatic heating) is not attempted to publication precision. What is attempted instead: a
  genuinely *gridded* (not single-trajectory) Eulerian estimate of material heating rate
  `D(theta)/Dt`, finite-differenced from the already-fetched hourly u/v/w/t fields at 5 levels
  (250/300/400/500/600 hPa) over a small box around the subtropical trough, combined with
  gridded absolute vorticity into `-zeta_abs * d(heating)/dp` -- the standard sign diagnostic
  for diabatic PV destruction, reported as a sign proxy, not a calibrated PVU/s tendency. No
  new fetch. **Status: finished -- a genuinely mixed result, reported honestly rather than
  rounded toward confirmation or refutation.** The point-based test (distance from each
  warming position to the subtropical trough boundary vs. dPV magnitude) found no significant
  relationship (Spearman rho=-0.110, p=0.601, n=25, wrong-signed if anything) -- this specific
  test does not support the trough being part of the process. The gridded heating-rate field
  passes a basic sanity check (mean +2.10 K/day, a plausible magnitude for active ascent) but
  the resulting tendency-sign field is dominated by fine-grained noise at grid-point
  resolution, directly visible in the map as a speckle with no large-scale coherent structure
  -- exactly the risk flagged before this notebook was built (triple-differenced, from ERA5's
  own noisy vertical-motion field, at 0.25-degree/hourly resolution), now demonstrated, not
  just anticipated. Averaged over the trough's own footprint, a real but weak signal does
  emerge: on every one of 4 days tested (March 12-15), the fraction of grid points showing the
  destructive-tendency sign is higher on the east (ridge-facing) side than the west (74.2% vs.
  62.3% Mar 12, down to 57.3% vs. 50.6% Mar 15, monotonically weakening) -- directionally
  consistent with "concentrated on the ridge-facing side," but never strong, and box-wide the
  sign is barely majority-negative overall (53.2%, close to a coin flip). Net: the evidence
  leans weakly toward "part of the process" from the spatial test, is not supported by the
  simpler distance-based test, and the underlying diagnostic is too noisy at the grid-point
  level to make a strong claim either way -- a materially more honest conclusion than
  "confirmed" or "refuted" would be. Caveats: a sign proxy, not a calibrated PV tendency (no
  density/gravity conversion, missing horizontal vorticity-gradient terms); only 3 levels
  support the vertical derivatives (250/600 hPa as outer flanking levels for 300/500, which in
  turn flank 400); ERA5's vertical velocity is itself diagnosed, not directly observed, and
  known to be noisy; the east/west split uses the object's own centroid as a simple, not
  formally optimal, dividing line; does not establish causation even where the sign is right,
  the same epistemic status the parent notebook's trajectory-based PV result carries.
- **`CA_ridging_persistence_march_vs_latefeb_pv_change.ipynb`** -- *motivation:*
  `trajectory_pv_destruction.ipynb` found March's PV response but never compared it against
  Late Feb, and `subtropical_trough_pv_budget.ipynb`'s spatial test was limited by a noisy
  Eulerian gridded diagnostic -- this asks a cleaner, complementary question using the already-
  validated Lagrangian method alone: does the clean PV-along-trajectory signal actually
  distinguish March from Late Feb, the way `400hpa_warming_decomposition.ipynb` found theta
  change does? Reuses `trajectory_pv_destruction.ipynb`'s exact corrected PV-sampling method
  (earliest-observable-point vs. arrival) verbatim on two 25-seed 400 hPa ensembles (March's day
  5, reproducing the published result as a consistency check; Late Feb's own day 5). No new
  fetch. **Status: finished -- the Lagrangian PV response cleanly distinguishes the two
  episodes, with no dependence on the noisy Eulerian diagnostic.** March reproduces the parent
  notebook exactly (median dPV=-0.194 PVU, 88% destructive, Wilcoxon p=0.0001). Late Feb shows
  no net PV change: median dPV=+0.066 PVU (slightly positive), only 44% destructive, Wilcoxon
  p=0.2411 (not distinguishable from zero) -- the histogram shows March's 25 points clustering
  tightly negative while Late Feb's are diffuse and straddle zero, pulled by two large negative
  outliers (-0.80, -1.42 PVU) that aren't representative of the bulk. Direct comparison:
  Mann-Whitney U=121.0, p=0.0002 -- highly significant, not subtle. An unanticipated, physically
  coherent kinematic difference emerged alongside: the mean lead time of each ensemble's
  "earliest observable" point (p<=500 hPa) is 2.18 days before arrival for March vs. 6.44 days
  for Late Feb -- March's parcels spend most of the path in the lower/mid-troposphere and
  undergo a concentrated ascent only near arrival (exactly where the destruction occurs), while
  Late Feb's are already upper-tropospheric for much of the path (several seeds observable for
  nearly the full 10 days), consistent with ordinary advection rather than a genuine deep-ascent
  plume -- independent kinematic support for, not just a restatement of, the PV and theta
  results. Net: this is now the third independent diagnostic -- structural
  (`late_feb_trough_coherence.ipynb`), thermodynamic (`400hpa_warming_decomposition.ipynb`), and
  now PV-dynamical -- that separates March from Late Feb in the same direction, each a different
  method and mostly different fields. Caveats: Lagrangian PV change, not isolated diabatic
  tendency; the two cases integrate over different-length observable windows by construction
  (real trajectory kinematics, not an inconsistent method); n=25 per case, single-pair
  comparison, not population-level; same kinematic-trajectory limitations as every notebook in
  this sub-thread.
- **`CA_ridging_persistence_pv_banded_comparison.ipynb`** -- *motivation:*
  `march_vs_latefeb_pv_change.ipynb` found March's PV response strongly distinguishes it from
  Late Feb, but also found the two ensembles' "earliest observable" points average 2.18 vs. 6.44
  days before arrival -- the two cases' dPV values were integrated over different-length,
  differently-positioned observable windows, a real confound the single-number comparison could
  not rule out. This controls for it directly: bins each trajectory's PV change into matched
  pressure bands (entry/exit PV averaged over up to 6 chronologically-first/last valid samples
  within each band) and compares March against Late Feb band by band. One data-coverage
  constraint stated up front: the PV field covers only 500-50 hPa, so the requested 700-500 hPa
  band is not observable at all -- only 500-400, 400-300, 300-200 hPa are testable, and a band is
  compared only where both cases have >=5 adequately-sampled trajectories (>=6 valid steps
  in-band). No new fetch, reuses the identical 25+25-seed ensembles. **Status: finished -- the
  difference survives properly controlling for the flagged confound, independently, in both
  bands where a fair comparison is possible -- this strengthens, not just reproduces, the prior
  finding.** 500-400 hPa: March n=25 median=-0.095 PVU (72% destructive, within-case p=0.0056) vs.
  Late Feb n=25 median=+0.065 PVU (28% destructive, p=0.1283, not distinguishable from zero);
  between cases, Mann-Whitney p=0.0028. 400-300 hPa: March n=24 median=-0.132 PVU (75%
  destructive, p=0.0004) vs. Late Feb n=22 median=-0.005 PVU (50% destructive, almost exactly at
  chance, p=0.8987); between cases, p=0.0203. 300-200 hPa: correctly excluded, not forced -- only
  1 of March's 25 trajectories has adequate sampling there (vs. 9 of Late Feb's), consistent with
  March's ensemble being seeded and arriving at 400 hPa while several of Late Feb's
  already-upper-tropospheric parcels spend real time above it. Net: the PV-dynamical distinction
  between the two episodes is not an artifact of comparing mismatched vertical layers -- both
  independently-testable bands clear p<0.05 on their own, with Late Feb's own within-band change
  indistinguishable from zero in both. Caveats: n=24-25 per band per case (individual
  trajectories lacking adequate within-band sampling are dropped transparently, reported via
  `n_in_band`); entry/exit PV averaging over up to 6 samples is a smoothing choice, not uniquely
  correct; a parcel re-entering a band is handled via all in-band samples, not an isolated single
  crossing; same Lagrangian-not-isolated-diabatic-tendency limitation as every PV notebook in
  this sub-thread; single-pair comparison, not population-level.
- **`CA_ridging_persistence_dual_trough_lifecycle.ipynb`** -- *motivation:*
  `trough_location_reconciliation.ipynb`'s unconstrained daily scan explicitly flagged a
  well-defined open follow-up: it "cannot say whether the southern object is itself
  persistent/coherent across the episode." Continuity-tracks both troughs across 2026-03-01 to
  2026-03-31 (bidirectional from each one's own seed day, gap-tolerant, same convention as
  `trough_coherence_population.ipynb`), computing position/propagation, area (pixel count and a
  cos(lat)-weighted version), mean/peak Z300 anomaly and mean PV at 300 hPa (same grid as Z300,
  no regridding needed), shape (meridional/zonal extent ratio), inter-trough distance, and
  merge/split flags. No new fetch. **A real bug was caught and fixed before any conclusion was
  drawn: auto-seeding the southern tracker from the window start (March 1) latched onto an
  unrelated transient mid-latitude feature that drifted north and merged into the same object as
  the northern trough by March 8** -- verified directly against the raw daily catalog (confirming
  the genuine ~30N object exists distinctly on March 12-15, matching
  `trough_location_reconciliation.ipynb` almost exactly) before re-seeding the southern tracker
  directly on March 12 instead, with an explicit merge-detection safeguard (validated on synthetic
  data) added to the tracker itself. **Status: finished -- the southern trough does NOT weaken as
  the corridor approaches; it grows and deepens right through the corridor window, peaking on the
  corridor's last day, then dissipates abruptly immediately afterward. The two troughs never
  merge or converge closely at any point -- no evidence of direct spatial coupling, though the
  timing relationship is suggestive of a real physical connection.** Life cycle: genesis
  ~March 7 (n_pixels=2089, four days before episode onset), continuous growth through onset
  (5003 pixels Mar 11) and the corridor itself (4205->3576->4698->**5950 pixels Mar 15, its
  all-time peak, the corridor's last day**), Z300 anomaly deepening in step (-218.5 to -252.5m
  mean); abrupt collapse by March 16-17 with no genuine continuation found for 9 days (a single
  post-gap "reacquisition" on March 26 is tiny, 223 pixels, and judged very likely a coincidental,
  unrelated feature, not a real continuation -- flagged explicitly rather than overclaimed). PRE-
  (Mar 8-11) vs. DURING-corridor (Mar 12-15) comparison shows intensification by every Z300-based
  measure (area, depth, compactness) but a real dissociation in PV: mean PV at 300 hPa *decreases*
  over the same span (2.97->2.30 PVU) even as the Z300 signature strengthens -- a plausible,
  partial Eulerian echo of `trajectory_pv_destruction.ipynb`'s Lagrangian finding (diabatic PV
  destruction within the trough's air, even as its broader geopotential signature keeps growing).
  Inter-trough distance stays 30.0-36.5 degrees essentially the whole time both are tracked,
  narrowing to 21-25 degrees only as the southern trough is already dissipating -- the explicit
  same-label merge check returns false on every single day, and neither trough shows a split.
  **Net: no evidence of spatial coupling (no merger, persistently large separation), but the
  southern trough's own peak and collapse bracket the corridor almost exactly -- consistent with,
  without proving, the two systems belonging to one larger-scale wave pattern.** A secondary,
  unexplored observation: the northern trough's own 5-day gap (Mar 3-7) coincides with a day
  (Mar 3) when the *entire* domain contains only one trough object, hinting at its own precursor
  merging/separating history, not investigated further here. Caveats: the southern trough's
  identity before Mar 7 and after Mar 16 is genuinely unknown, not just unreported; a different
  merge-distance/jump-radius choice could shift the exact boundary, though the growth-then-
  collapse shape is unlikely to be a threshold artifact given how sharply n_pixels changes; same
  -150m Z300 threshold as the rest of this sub-thread, not independently re-derived; single case
  (March only); "dynamically connected via a larger-scale wave pattern" remains answerable only
  correlatively with object-tracking alone, as stated up front.
- **`CA_ridging_persistence_parcel_pv_pressure_histories.ipynb`** -- *motivation:*
  `march_vs_latefeb_pv_change.ipynb` worked entirely from two summary points per seed
  (earliest-observable vs. arrival); it never plotted the full pressure/PV histories themselves,
  so the timing of PV destruction relative to ascent and the 500 hPa coverage boundary could only
  be inferred, not read directly. Plots every seed's complete pressure, vertical-velocity, and PV
  time series for both episodes (individual trajectories, ensemble median, IQR envelope, the
  500 hPa boundary, and each seed's own moment of steepest PV decrease), and locates that moment
  relative to the 500 hPa crossing. A hard observability limit is stated up front and holds
  throughout: PV is undefined below 500 hPa by construction, so **"does destruction begin before
  crossing 500 hPa" cannot be answered from this data at all** -- only what happens at and after
  the crossing is testable. Reuses `march_vs_latefeb_pv_change.ipynb`'s exact integrator, seeds,
  and PV-sampling method verbatim, no new fetch. **Status: finished -- March's destruction is
  concentrated almost immediately at and after the crossing, tightly coincident with active
  ascent; Late Feb's is delayed, less ascent-coincident, and decoupled from its own (much
  earlier) crossing.** March: mean lead-day of crossing=7.26, mean lead-day of steepest
  destruction=8.13 -- a mean gap of just 0.867 days; 60% destruct within half a day of crossing,
  60% coincide with active ascent (omega < -0.1 Pa/s). Late Feb: crosses far earlier on average
  (mean lead-day 1.90, consistent with being upper-tropospheric for most of its path) but its
  steepest destruction comes much later (mean lead-day 5.36) -- a mean gap of 3.463 days, over
  four times March's -- with only 24% destructing within half a day of crossing and only 40%
  ascent-coincident; several Late Feb seeds are observable for the *entire* 721-step window yet
  still don't destruct until days later, nowhere near a crossing because there effectively isn't
  one to be near. The complete histories (not just these summary numbers) show the mechanism:
  March's median pressure trace descends steadily with a tight IQR envelope, crossing 500 hPa
  late in a genuinely consistent, ensemble-wide deep-ascent shape; Late Feb's envelope is far more
  diffuse, with many trajectories already above 500 hPa from early in the window -- the
  structural, kinematic, and now this ascent-timing picture all converge on the same distinction.
  Net: this strengthens the claim that March's destruction is concentrated at the ascent/crossing
  itself, a meaningful mechanistic distinction from Late Feb's apparently more passive/advective
  PV response -- though it does not by itself establish a diabatic (vs. advective) origin, which
  still needs an along-trajectory heating-rate/vorticity diagnostic. Caveats: a single-step,
  single-omega-threshold diagnostic, the same instantaneous-rate noise sensitivity flagged in
  `400hpa_warming_decomposition.ipynb`'s analogous dtheta-step search; **the 25 seeds per case are
  a 5x5 horizontal grid, not independent draws -- no significance test is computed here, but this
  is a standing gap in this sub-thread's existing Mann-Whitney/Wilcoxon results, which have not
  yet been corrected with a cluster/block-resampled CI (`lib.bootstrap_by_cluster`, already used
  elsewhere in this project for an analogous non-independence problem) despite being available**;
  single pair of cases (400 hPa only), not population-level.
- **`CA_ridging_persistence_march_diabatic_PV_trough_collapse.ipynb`** -- *motivation:*
  three separate pieces of evidence existed but had never been combined: the trajectory-based PV
  destruction (`trajectory_pv_destruction.ipynb`/`pv_banded_comparison.ipynb`), the southern
  trough's own object-tracked life cycle finding a genuine Z300-vs-PV dissociation during the
  corridor window (`dual_trough_lifecycle.ipynb`, mean PV 2.97->2.30 PVU even as Z300 deepens),
  and that trough's abrupt collapse immediately after peaking on the corridor's last day (March
  15). Three deliverables, explicitly not re-attempting the noisy gridded Eulerian tendency
  estimate `subtropical_trough_pv_budget.ipynb` already found dominated by grid-scale noise: (1)
  attribution -- does per-seed heating magnitude correlate with per-seed PV destruction; (2)
  temporal/spatial correspondence -- combine the trough's own day-by-day PV with each
  trajectory's own moment of steepest PV destruction; (3) Eulerian-Lagrangian magnitude
  reconciliation -- is the trough's bulk PV change a plausible multiple of the parcel-level dPV
  values. Reuses `march_vs_latefeb_pv_change.ipynb`'s integrator/seeds/PV-sampling and
  `dual_trough_lifecycle.ipynb`'s exact bug-fixed, directly-seeded (March 12) southern-trough
  tracker, verbatim, no new fetch. **Status: finished -- all three deliverables produced real,
  substantive, honestly-calibrated results: attribution suggestive but marginal, timing real but
  more nuanced than a simple monotonic story, magnitude plausible not implausible.** (1)
  Spearman(total_dtheta, dpv)=-0.382, p=0.0598, n=25 -- the predicted direction, a moderate
  effect, but just above conventional significance. (2) The trough's own mean PV(300hPa) is not
  a smooth decline: it falls to a first minimum (1.87 PVU, March 11, *before* the corridor
  begins), partially recovers to a plateau (~2.45-2.46, March 13-14), then falls to its true
  minimum (1.82, March 16). The bulk of trajectory destruction events (18/25 seeds, 72%) cluster
  on March 14-15 -- landing almost exactly where the recovery plateau ends and the final decline
  begins, immediately preceding the trough's own area peak (5950 pixels, March 15, its all-time
  maximum) and subsequent collapse. A genuine precede-and-overlap relationship, not a vague
  alignment, though the trough's own history shows it is not simply "high, then low because of
  the parcels." (3) Trough bulk PV change (pre-corridor mean 2.967 PVU vs. during-corridor mean
  2.299 PVU) = -0.667 PVU, about 3.6x the mean single-parcel dPV (-0.186 PVU) -- a ratio of order
  1-4, not orders of magnitude, meaning the trough-scale shift does not require an implausible
  process relative to the sampled parcels, without proving the 25 parcels are representative of
  the trough's bulk air. Net: specifically characterizes the *ridge-development* phase (the
  corridor, March 12-15), distinct from the already-established *ridge-maintenance* evidence
  (`hazard_reversal_concentration.ipynb`'s day-12-13 population-outlier suppression,
  `day12_13_pulse_mechanism.ipynb`'s WAF-driven second pulse) -- a well-motivated two-stage
  synthesis (a PV-modifying process during development, then an absence of circulation reset
  during maintenance) that currently lives in two separate, independently-substantiated parts of
  this project's evidence, not yet formally combined into one developmental-timeline account.
  Caveats: Deliverable 1 does not clear conventional significance; Deliverable 2 is a visual/
  temporal co-occurrence, not a formal lead-lag test; Deliverable 3 is an order-of-magnitude
  plausibility check, not a representativeness claim; n=25 single-case ensemble; inherits
  `dual_trough_lifecycle.ipynb`'s threshold/continuity parameters; the standing
  `lib.bootstrap_by_cluster` non-independence gap flagged in `parcel_pv_pressure_histories.ipynb`
  applies to this notebook's own significance tests too, not yet addressed.
- **`CA_ridging_persistence_diabatic_pv_tendency.ipynb`** -- *motivation:* every PV result in
  this sub-thread measured PV *change* along trajectories without establishing it is actually
  diabatically forced, as opposed to numerical/interpolation noise. Rather than repeating
  `subtropical_trough_pv_budget.ipynb`'s noisy Eulerian gridded tendency estimate, takes a
  genuinely Lagrangian route: (1) invokes Ertel's theorem directly -- per-step dPV already
  sampled along trajectories *is* an empirical estimate of the non-conservative tendency, since PV
  is exactly conserved under adiabatic, inviscid flow; (2) tests this empirically by correlating
  per-step dtheta (the parcel's own clean heating-rate proxy) against per-step dPV, and checking
  whether destructive steps show the cyclonic vorticity the classical mechanism requires. Adds one
  new derived field -- absolute vorticity from the already-loaded u/v grids via standard
  finite differences (validated against a synthetic known-shear case to within 0.1% before use) --
  sampled along the path like PV/theta already are. **Every pooled statistic uses
  `lib.bootstrap_by_cluster` (seed id as cluster), not a naive p-value**, directly closing the
  non-independence gap flagged in both `parcel_pv_pressure_histories.ipynb` and this session's own
  `march_diabatic_PV_trough_collapse.ipynb`. No new fetch. **Status: finished -- real, if modest,
  evidence for a diabatic origin of March's destruction specifically, and a concrete in-project
  demonstration of exactly the false-positive risk the cluster-resampling fix was built to catch.**
  March: per-step Spearman(dtheta, dpv)=-0.124 (n=3604 steps, 25 seeds), naive p=6.6e-14, **90%
  cluster-bootstrap CI=[-0.180, -0.078] -- excludes zero**, the predicted sign (more heating, more
  destruction) survives proper resampling. Late Feb: naive p=0.042 looked marginally significant
  under the wrong i.i.d. assumption, but its cluster-bootstrap CI is [-0.017, +0.055] -- **straddles
  zero, the apparent signal is a naive-testing artifact**, not real. The pooled estimate
  (rho=-0.033, CI=[-0.065, -0.004]) barely excludes zero and is almost certainly March's real
  signal diluted by Late Feb's null, not an independent third result. The vorticity-sign test is
  null for both episodes (both CIs straddle zero) -- but 96-98% of all sampled steps in both
  episodes already show cyclonic vorticity, so there is almost no sign variation for this specific
  test to discriminate on; a limitation of the diagnostic in this regime, not evidence against the
  mechanism (the classical formula depends on the *vertical gradient* of heating, not vorticity
  sign alone -- explicitly not attempted here via fragile, horizontally-diverging trajectory-pair
  differencing). Net: combined with `parcel_pv_pressure_histories.ipynb`'s ascent-timing result and
  `pv_banded_comparison.ipynb`'s matched-pressure robustness check, three independent angles now
  favor a genuine diabatic mechanism for March specifically, with Late Feb showing no comparable
  signal by any of them. Caveats: single 20-minute finite difference for both dtheta and dPV, the
  same instantaneous-rate sensitivity every per-step diagnostic in this sub-thread carries;
  friction assumed secondary at these pressure levels, not independently verified; cluster
  bootstrap treats each full trajectory as one cluster (conservative, but does not further correct
  for within-trajectory time autocorrelation); single pair of cases (400 hPa only), not
  population-level.
- **`CA_ridging_persistence_eulerian_pv_flux_budget.ipynb`** -- *motivation:* the parcel-level
  diabatic-destruction evidence is now reasonably solid; what remains open is whether it connects
  to the trough/ridge's own bulk evolution -- the bridge between this project's "development" and
  "maintenance" stages. Explicitly not a repeat of `subtropical_trough_pv_budget.ipynb`'s noisy
  gridded Hoskins tendency: computes only the one Eulerian budget term that doesn't need the
  vertical-motion field at all -- horizontal PV flux convergence through a fixed box's boundary
  (24-40N, 172-203E, 300 hPa, sized from `dual_trough_lifecycle.ipynb`'s already-established
  centroid drift, not tuned to this budget) -- compared against the box's own observed d(PV)/dt.
  Uses `upstream_pv_theta_2026.nc` alone (already has u/v/PV on one grid at 300 hPa); no trajectory
  file, no new fetch. **[Corrected 2026-11-27] A fresh-eyes meteorologist/data-scientist review of
  this notebook found two real problems in the first version, both now fixed.** (1) The docstring
  claimed the flux formula was "validated against two analytic cases" but no such validation code
  existed anywhere in the notebook -- an unverifiable claim. (2) A genuine logic bug: `lat` is
  DESCENDING in this dataset (65N->15N), so the original `i_s, i_n = i_lat[0], i_lat[-1]` silently
  swapped the south/north edge-length and outward-sign conventions for every single day of the run.
  Both are fixed: Section 2b now contains two real analytic validation cases (a uniform-field sanity
  check, and a discriminating case with a field that genuinely differs at the north vs. south edge,
  specifically designed to catch the swap bug that was actually present -- both pass against the
  fixed function), and Section 2's south/north rows are now selected by comparing actual latitude
  values rather than array position. **Status: finished -- the horizontal-flux-only approach still
  produces a smooth, non-noise-dominated budget (confirming the vertical-motion term was the right
  thing to avoid), but the notebook's original headline claim -- a clean sign reversal of the
  residual exactly at the corridor's end -- does not survive the fix.** Corrected residual: PRE
  (Mar 8-11) = -0.667 PVU/day, DURING (Mar 12-15) = -0.489 PVU/day, POST (Mar 16-19) =
  **-0.241 PVU/day** -- stays negative throughout, no sign flip (the original, buggy run reported
  -1.478/-0.690/**+0.766**). What survives, more modestly: the residual fades to under half its
  pre-corridor magnitude by the time the corridor ends and the trough collapses -- a weakening, not
  reversing, non-advective sink, still consistent with (not proof of) the diabatic mechanism easing
  off. Scaled to a plausible ~2-day ascent window, the corrected corridor-mean residual (-0.978 PVU)
  is 5.3x the parcel-level mean dPV (-0.186 PVU, previously reported as 7.4x under the buggy flux) --
  still a single-digit multiplier, in the same range as `march_diabatic_PV_trough_collapse.ipynb`'s
  own trough-bulk-vs-parcel ratio (~3.6x), essentially unchanged by the fix. **The central,
  explicitly-stated limitation: this residual is not a diabatic tendency and cannot be made one
  here** -- it absorbs vertical advection and any error along with diabatic heating, and since this
  project's own trajectory evidence establishes genuine ascent from below 500 hPa into this box
  during exactly this period, vertical transport of inherently lower-PV air is almost certainly a
  real, separate contributor -- the residual likely overstates the purely diabatic share if read as
  isolated. Also flags that box-mean PV (this notebook, diluted by non-trough air, actually *rises*
  slightly PRE-to-DURING -- unaffected by the edge-indexing fix, since `box_mean_pv` never used the
  buggy flux function) is a different quantity from the trough-object's own mean PV (`dual_trough_
  lifecycle.ipynb`, which *falls* 2.97->2.30 PVU over the same span) -- not interchangeable. This
  notebook's own revised conclusion explicitly flags that its weaker, corrected finding should
  **not** be cited elsewhere as independent confirmation of a Stage 1/Stage 2 *boundary* -- see
  `two_stage_synthesis.ipynb`'s own correction below. Caveats: fixed box, not the trough's own
  evolving shape; daily tendency resolution; single case (March only), one level (300 hPa) only; the
  discriminating validation case was designed after the fact to catch the specific bug found, a
  regression test rather than a fully independent a-priori validation.
- **`CA_ridging_persistence_two_stage_synthesis.ipynb`** -- *motivation:* `march_diabatic_PV_trough_
  collapse.ipynb` explicitly flagged a well-motivated but not-yet-built synthesis: March's persistence may
  be a **two-stage** process -- a distinctive PV-modifying process during ridge *development*, followed by
  an absence of circulation reset during ridge *maintenance* -- with the two halves of the evidence living
  in separate, independently-substantiated parts of this project (the trajectory/PV-destruction sub-thread
  vs. the hazard-model/reinforcement-pulse sub-thread). This notebook combines them into one explicit
  developmental timeline, cites (not recomputes) the expensive per-seed trajectory and 37-year hazard-model
  results, and adds one genuinely new calculation: extending the bilateral-coherence trough-object tracker
  (`dual_trough_lifecycle.ipynb`'s exact bug-fixed, merge-checked method) to track March's northern trough
  across its **full** 19-day episode (prior uses stopped at day 9-10) and to seed/track Late Feb's own
  northern trough across its full window for the first time with this exact tracker, plus a from-scratch
  CA-box Z300/DT-pressure series spanning each episode's full window. **A real bug was caught and fixed
  before any conclusion was drawn**: a first version computed the Z300 anomaly baseline over a truncated
  window rather than the full Jan-Apr 2026 months the source notebooks use, which shifted threshold
  crossings enough to reverse the central result outright (northern trough appeared to vanish in Stage 2;
  southern trough appeared to regrow into a new, larger peak after its supposed collapse). Direct inspection
  of daily object centroids traced this to the corrupted catalog rather than a tracker-logic flaw; after
  correcting the baseline to match the source notebooks exactly, every day-by-day value **reproduces
  `dual_trough_lifecycle.ipynb`'s and `late_feb_trough_coherence.ipynb`'s own published numbers to the
  decimal place**. **Status: finished -- the two-stage structure holds up with one genuinely new piece of
  full-episode evidence.** **[Corrected 2026-11-27]** This entry originally also credited a third,
  independently-built diagnostic (`eulerian_pv_flux_budget.ipynb`) with confirming the same Stage 1/Stage
  2 boundary via a "clean sign reversal." That notebook had a real south/north edge-indexing bug; corrected,
  its residual does not reverse sign at all, only fades in magnitude across the transition -- a real but much
  weaker corroborating signal, not independent confirmation of a boundary. See that notebook's own entry above
  for the full account. Stage 1 (March days 0-6, Mar 11-17): the southern/subtropical trough grows through
  the warming corridor to its all-time peak (5950 px, Mar 15) in step with the already-established diabatic
  PV destruction (88% of 25 seeds, p=0.0001, cluster-bootstrap-CI-validated) while the pre-existing northern
  trough simultaneously bottoms out (2182-2195 px, its minimum anywhere in the 52-day catalog) and the
  CA-adjacent ridge reaches its first sustained peak (+298m). Stage 2 (March days 6-19, Mar 17-29): the
  **new result** -- the northern trough does not stay weak; it re-strengthens immediately (8011 px Mar 17,
  rising to 8999/8847 px Mar 18-19) and is **continuously trackable on all 13/13 days** of the extended
  Stage 2 window, a full-episode, object-level confirmation of "absence of circulation reset" that
  complements rather than duplicates the hazard-model/Z300-ridge-object/WAF evidence already cited for this
  claim; the day-12-13 WAF pulse lands squarely inside this already-sustained window, not as a second
  development event. The southern trough, once collapsed, never meaningfully returns (its one reappearance,
  223 px Mar 26, reproduces and agrees with the source notebook's own "coincidental, unrelated feature"
  judgment). A second, independently-built diagnostic offers weaker corroboration: the
  `eulerian_pv_flux_budget.ipynb`'s fixed-box horizontal-PV-flux-convergence residual (after its own
  south/north edge-indexing bug was fixed) stays negative but fades to under half its pre-corridor
  magnitude across the same transition -- a real but more modest signal than the notebook's original,
  buggy "clean sign reversal" claim; it no longer reads as independent confirmation of a specific
  boundary day, only of a weakening sink over the same general span.
  Late Feb's own attempted Stage 1 (days 0-4, Feb 23-27) closely parallels March's shape (Z300 climbs to
  +172m, comparable to March's +298m) but its trough collapses to near-zero (6997->109 px) exactly at the
  boundary and **never regenerates** in a one-month tail window, reproducing `late_feb_trough_coherence.
  ipynb`'s cited numbers exactly -- Late Feb simply has no Stage 2. One claim is explicitly **not** made:
  the independently-seeded March and Late Feb northern-trough tracks genuinely diverge on days both happen
  to cover (e.g. Feb 25: 7833 px in the March-anchored walk vs. 3920 px in the Late-Feb-anchored walk), so
  this notebook does not claim they are the literal same tracked object across both episodes, only that each
  has its own independently-coherent trough reaching back to mid-February, consistent with (not a new proof
  of) `dt_pressure_evolution.ipynb`'s box-mean finding of one longer-lived blocked regime. Caveats: the stage
  boundary (day 6 March, day 4 Late Feb) is a reasoned judgment call tied to each case's own first sustained
  ridge-amplitude peak, not an automatically-derived changepoint; the Late Feb northern-trough seed box is
  this notebook's own adaptation of `late_feb_trough_coherence.ipynb`'s hand-picked box; no southern/
  subtropical trough candidate has been established for Late Feb anywhere in this project, so the Stage-1
  PV-destruction mechanism is only directly tested for March; the stage-by-stage summary table's qualitative
  labels are compiled from cited prior results, not independently re-verified here; inherits the -150m
  threshold/12-deg max-jump caveats from the whole trough-tracking sub-thread, and the single near-max-jump
  step diagnosed while debugging the baseline bug is a reminder this tracker's continuity logic is not
  perfectly robust at exactly the threshold it is capped at.
- **`CA_ridging_persistence_trough_handoff_waf_link.ipynb`** -- *motivation:* `two_stage_synthesis.ipynb`
  closed by naming this project's sharpest remaining open question: the southern trough's collapse and
  the northern trough's regeneration pivot at almost exactly the same moment (March 15-17), but that
  notebook explicitly flagged this as temporal coincidence only, not a demonstrated dynamical link. Tests
  one concrete candidate directly: does wave activity released as the southern trough collapses actually
  propagate toward the northern trough's region, using the project's own established WAF diagnostic
  (`compute_waf`, reused verbatim from `day12_13_pulse_mechanism.ipynb`) over the handoff window (March
  14-18), with both trough locations cited from `dual_trough_lifecycle.ipynb`'s own published table (the
  tracker itself not recomputed). No new fetch. **Status: finished -- the specific hypothesis (a direct
  WAF-mediated energy transfer from the collapsing southern trough to the regenerating northern trough)
  is not supported: the southern trough is a genuine wave-activity source as it collapses, but its energy
  disperses predominantly eastward into the downstream ridge, not poleward toward the northern trough.**
  The southern box shows wave-activity divergence (a real source) on all 5 days of the handoff window,
  strongest as the trough peaks and begins collapsing -- this part holds up, and is itself a new finding
  (no previous notebook established the southern trough as a WAF source). But the direction is wrong: the
  geometric bearing from the southern box to the northern box is 28.5 deg (NNE), while the southern box's
  own mean WAF vector bearing runs 80-116 deg (E to ESE) on every single day -- 51-88 degrees off, never
  close to aligned -- confirmed visually in the unit-vector maps, which show arrows near the southern
  trough pointing consistently into the adjacent downstream ridge, not toward the regenerating northern
  trough. The northern box's own convergence signal is correspondingly mixed (positive 3 of 5 days,
  including a swing to the series' most negative value the day after the regeneration), and the March vs.
  Late Feb control shows only a weak contrast (+0.04 vs. -0.67 x1e-5, both near zero) -- not the dramatic
  difference a real discriminating mechanism would be expected to produce. Net: this closes off one
  specific, concrete candidate mechanism with a result specific enough to trust, while leaving the central
  "why does March's northern trough specifically regenerate" question open -- a negative result that
  narrows the search rather than resolving it. Caveats: inherits the WAF basic-state circularity caveat
  from `day5_dipole_intensification.ipynb`/`day12_13_pulse_mechanism.ipynb`, not re-resolved here; the
  single straight-line bearing comparison would miss a genuinely curved wave-train path, though the
  full-domain maps give some visual coverage beyond the single-vector summary; single case, one level (300
  hPa), 5-day window; the Late Feb control box is this notebook's own adaptation with no southern-trough
  equivalent established for Late Feb anywhere in this project, so it is a partial, not fully symmetric,
  comparison.
- **`CA_ridging_persistence_northern_trough_pv_budget.ipynb`** -- *motivation:* `trough_handoff_waf_link.
  ipynb` ruled out the most obvious external-forcing candidate for the northern trough's regeneration
  (wave activity imported from the collapsing southern trough); every diabatic/PV diagnostic this project
  has built targeted the southern trough and the warming corridor, so the northern trough's own local
  environment at the moment it regenerates had never been tested. Applies the now-validated, bug-fixed
  Eulerian PV-flux-convergence budget from `eulerian_pv_flux_budget.ipynb`, reused verbatim, to one fixed
  box (46-58N, 202-216E, identical for both cases by design) spanning both March's regeneration (day 6)
  and Late Feb's collapse (day 5), a genuine between-case comparison this diagnostic has not had before.
  No new fetch. **Status: finished -- a real, visually clear difference between the two cases, in the
  direction the hypothesis predicted: the first local (not imported/external) signal this project has
  found associated with the northern trough's fate.** March shows the two highest residual values in its
  entire 15-day series bracketing its own regeneration (March 16, +3.62 PVU/day; March 17 itself, the
  regeneration day, +1.97) -- a sharp climb from a near-zero/negative baseline, visually the clearest
  feature of its whole series. Late Feb's own AT-day value (Feb 28, +0.73) is unremarkable relative to its
  neighbors, not a peak -- but the cleaner contrast is what follows: the day right after (March 1) swings
  to -1.97, the most negative value in either series, and Late Feb's box stays a net PV *sink* through the
  following week (mean -1.64) while March's stays a net *source* over its own equivalent week (mean
  +0.58). Late Feb's region doesn't just fail to regenerate -- its PV signature is actively eroding in the
  days right after, while March's keeps gaining PV through the week after its own regeneration. Net:
  local non-advective (plausibly diabatic, though this diagnostic cannot isolate that term) PV generation
  is directionally consistent with March's successful regeneration, and its replacement by an active local
  sink is directionally consistent with Late Feb's permanent collapse -- a genuine, differentiated lead,
  though it identifies a *correlate* of the regeneration, not yet its cause. Caveats: single calendar day
  per "AT" phase, 2-3 days per PRE/POST phase -- the same daily-resolution noise sensitivity as every
  other notebook in this Eulerian PV-budget family, and none of this is a formal significance test;
  March's peak precedes its regeneration day by one day rather than landing exactly on it; the residual
  absorbs vertical advection and numerical error along with any diabatic signal, the same standing
  limitation as `eulerian_pv_flux_budget.ipynb`; single case-pair, not population-tested; the identical
  box used for both cases (a deliberate choice to remove box-selection confound) is not perfectly centered
  on either case's own exact daily centroid; what generates the apparent local source in March is not
  identified here.
- **`CA_ridging_persistence_northern_trough_trajectory_diabatic.ipynb`** -- *motivation:*
  `northern_trough_pv_budget.ipynb` found a real local non-advective PV source bracketing March's
  regeneration but, by construction, could not say whether it reflects stratospheric descent or diabatic
  heating. Seeds a 5x5 grid of genuine kinematic back-trajectories (300 hPa, identical box, each case's own
  AT day) and tests both candidates directly: net descent (the intrusion signature) vs. a per-step
  heating-destroys-PV correlation (the already-validated diabatic signature from `diabatic_pv_tendency.
  ipynb`, extended to the northern trough's own region for the first time). **A real memory-management bug
  was caught and fixed before any result was trusted**: a first version loaded u, v, w, t, and a derived
  vorticity field in one pass (the same structure `diabatic_pv_tendency.ipynb` uses) and its kernel was
  OOM-killed -- `del` on a raw array name does not free memory once a `RegularGridInterpolator` built from
  it holds its own reference to the same object, a real general gotcha. Restructured into an explicit
  three-phase pattern (integrate with u/v/w only, free them completely, then sample vorticity, then theta),
  and a second OOM (numpy's ordinary arithmetic operators silently allocate full-size temporaries) required
  a further rewrite using in-place operations throughout and loading u/v one at a time rather than together.
  No new fetch. **Status: finished -- genuine, validated evidence on two different axes that does not
  reduce to one clean story, and is weaker on the net-PV question this notebook was built to resolve than
  the Eulerian budget it followed up on.** A real kinematic difference: the majority of March's
  trajectories trace back to higher-altitude (150-250 hPa) air descending toward arrival, while the
  majority of Late Feb's trace back to lower-altitude (600-900 hPa) air ascending toward arrival -- a
  population-level difference (Mann-Whitney p=0.0083 on net pressure change), though neither case is
  kinematically uniform (a substantial minority of each ensemble behaves like the other case's majority).
  Late Feb's significant net cooling (median -17.6 K, p=0.0015) is consistent with ordinary adiabatic
  ascent; March's more modest net warming (+7.9 K) comes with no significant net pressure change
  (p=0.9158) -- warming unaccompanied by descent is at least consistent with genuine diabatic heating. The
  per-step diabatic relationship itself is real and cluster-bootstrap-validated in *both* cases (March
  rho=-0.276, Late Feb rho=-0.123, both CIs exclude zero) -- present in both, roughly twice as strong in
  March, not a clean present/absent distinction. But the net dPV comparison between cases -- the question
  motivating this whole notebook -- is only marginal (Mann-Whitney p=0.0625), weaker than both the kinematic
  comparison here and `northern_trough_pv_budget.ipynb`'s own Eulerian differentiation. Net: real new
  detail on two axes (kinematic pathway, diabatic sensitivity), neither of which alone or together cleanly
  proves what generates the local PV source -- a genuine advance in physical specificity that trades the
  Eulerian budget's cleaner statistical separation for kinematic and mechanistic nuance. Caveats: only 2 of
  25 seeds per case survive the full 10-day integration window (300 hPa flow near this latitude moves much
  faster than the 400 hPa corridor ensembles used elsewhere in this project), so "earliest observable" lead
  times vary far more across seeds here (28-715 valid steps) than in prior trajectory work; single
  case-pair, one level, one seed day per case, not population-tested; the PV-sampling lat/lon-mask caveat
  was not re-verified by direct re-integration this time.
- **`CA_ridging_persistence_northern_trough_vertical_structure.ipynb`** -- *motivation:* every PV
  diagnostic in this project so far has been single-level -- 300 hPa for the Eulerian budget, whatever
  pressure a parcel happens to occupy for the trajectory work -- even though `upstream_pv_theta_2026.nc`
  already has 11 fetched levels (500-50 hPa) unused in this specific way. Proposed and built as a direct
  alternative to repeating the heating-vs-PV correlation test: does the northern trough's own vertical PV
  structure show a descending high-PV feature right at March's regeneration, and does the descending
  trajectories' own PV character (not just their existence) look stratospheric? Two parts, no new fetch:
  (1) box-mean PV at each of the 11 levels, by day, for both cases (cheap, Eulerian); (2) the same
  memory-safe trajectory integrator as `northern_trough_trajectory_diabatic.ipynb`, this time skipping
  theta/vorticity entirely (not testing heating correlation), with the full pressure-vs-PV trace per seed
  and geographic pressure-longitude cross-sections of the gridded field with trajectory positions
  overlaid. **Status: finished -- the most visually and physically compelling result in this regeneration
  sub-thread so far, converging across three independent angles.** (1) March's box-mean PV at 250 hPa
  jumps from ~4.5 to ~7.0 PVU on days 3-5, with 300 hPa following 1-2 days later (days 6-7) -- elevated PV
  appearing first aloft, then one level down, consistent with a layer actually descending through the
  column; Late Feb's own 250/300 hPa columns stay low through its own AT day with no comparable
  descending-timing pattern. (2) The full pressure-vs-PV trace (not just two endpoint summaries) shows
  March's descending trajectories clustering tightly at 5-7 PVU -- high and comparatively conserved, the
  signature of already-stratospheric air -- while Late Feb's own descending subset occupies a lower, more
  diffuse 1-5 PVU range; this is a difference in the *character* of the descending air, not just how much
  of each ensemble descends (15/25 March vs. 5/25 Late Feb). (3) Geographic cross-sections at the
  trough's own latitude (51.5N) show a real, coherent high-PV intrusion around 215-235E on March 15-16,
  and by March 17 (the regeneration day) the descending trajectory arrival points sit directly at the
  eastern edge of that same elevated-PV region, with a visible band of 4-5 PVU air extending down to meet
  them -- a specific, visually compelling spatial-temporal coincidence, not a vague resemblance. Net:
  sharpens, without fully proving, the prior two notebooks' more ambiguous results -- the local PV source
  and the kinematic descent finding now have a specific, visible, structurally coherent feature behind
  them. Caveats: no formal feature-tracking algorithm was applied to confirm the day 15-16 intrusion and
  the day 17 arrival band are literally the same propagating structure (the natural next upgrade from
  "visually coincident" to "confirmed"); Late Feb's own cross-section was not shown (a scope choice), so
  its apparent lack of a comparable intrusion is inferred from Parts 1-2a, not directly visualized; the
  descending/ascending classification uses a simple |dpressure| > 20 hPa threshold on the same
  heterogeneous-length trajectories flagged in the prior notebook; the gridded PV field is daily, limiting
  how finely the 1-2 day descent timing can actually be resolved; single case, one level, one location,
  not population-tested.
- **`CA_ridging_persistence_northern_trough_sink_day_trajectory.ipynb`** -- *motivation:*
  `northern_trough_trajectory_diabatic.ipynb` tested March's regeneration day (March 17) against Late
  Feb's *collapse* day (February 28), finding only a marginal net-dPV contrast (Mann-Whitney p=0.0625)
  -- weaker than the Eulerian budget's clean separation. But February 28's own Eulerian residual is
  unremarkable; the sink actually *peaks* the day after, March 1 (-1.97 PVU/day, "the single most
  negative value in either series" per `northern_trough_pv_budget.ipynb`). Tests whether seeding at the
  sink's own peak day sharpens the Lagrangian signal, reusing the identical box, level, 5x5 grid, RK4
  integrator, PV/theta sampling, and `lib.bootstrap_by_cluster` significance testing verbatim, with
  both original cases reproduced in the same run (under identical bootstrap/seed ordering) alongside the
  new `latefeb_sink` case for direct, same-run comparability. **Status: finished -- the hypothesis was
  wrong in an interesting way: the sink's peak day does not sharpen a PV loss, it flips to a significant
  PV GAIN.** Both reproductions match the original notebook's published numbers exactly (march_at
  dPV=+0.707 p=0.0318; latefeb_at dPV=-0.069 p=0.8949), confirming consistency. The new `latefeb_sink`
  case (seeded March 1) shows a highly significant net PV gain (median +0.540 PVU, Wilcoxon p=0.0009 --
  the most significant within-case dPV result of the three), reached via net ascent (dpressure=-39.4 hPa,
  p=0.0023) and net cooling (dtheta=-12.11 K, only 24% warmed) -- the opposite kinematic signature from
  `latefeb_at`, and the shift between the two Late Feb seed days is itself significant (Mann-Whitney
  dPV p=0.0130). Strikingly, `march_at` and `latefeb_sink` converge on a statistically indistinguishable
  net PV-gain magnitude (Mann-Whitney p=1.0000) despite opposite kinematic paths (dpressure
  Mann-Whitney p=0.0232 still significant) -- March's gain rides on net descent/warming, consistent with
  `northern_trough_vertical_structure.ipynb`'s descending stratospheric intrusion, while Late Feb's
  sink-day gain rides on net ascent/cooling, inconsistent with adiabatic transport of pre-existing high
  PV and more consistent with genuine diabatic generation. The per-step heating-destroys-PV relationship
  holds in all three cases including the new one (latefeb_sink rho=-0.123, 90% seed-cluster CI=
  [-0.183,-0.060]; pooled across 75 seeds rho=-0.168, CI=[-0.210,-0.121]) -- now validated in a third,
  independently-seeded case. Caveats, stated explicitly in the notebook: this does not resolve what
  generates the northern trough's local PV source/sink -- if anything it sharpens the puzzle, since the
  Eulerian budget's clean source/sink separation does not map onto an equally clean Lagrangian one; the
  Eulerian residual and this 10-day back-trajectory sample likely reflect different populations of air
  (only 0/25 latefeb_sink and 2/25 of each other case's seeds survive the full 10 days), so this evidence
  should be read as a parallel, partially independent diagnostic, not a direct explanation of the
  Eulerian sink.
- **`CA_ridging_persistence_dt_pressure_intrusion_tracking.ipynb`** -- *motivation:*
  `northern_trough_vertical_structure.ipynb`'s own cross-section explicitly named a formal,
  continuity-constrained object tracker (the same kind already used for the Z300 troughs throughout
  this project) as the natural way to upgrade "visually coincident" to "confirmed as one propagating
  feature." Tracks dynamic-tropopause-pressure (DT-pressure) anomaly directly -- the standard diagnostic
  for how far the tropopause has descended -- reusing `dual_trough_lifecycle.ipynb`'s exact
  continuity-tracker code verbatim, applied to a different field. No new fetch. **A real bug was caught
  and fixed before any conclusion was drawn**: a first threshold choice (-50 hPa, by loose analogy to
  the Z300 tracker's own -150 m) merged the localized feature into a single ~12,000-pixel blob spanning
  a huge swath of the basin, whose centroid landed nowhere near the actual feature -- the resulting
  track came back empty, caught immediately rather than silently trusted. Tightened to -90 hPa
  (justified by an explicit threshold sweep shown in the notebook). **Status: finished -- a genuine
  disconfirmation of the prior notebook's spatial-coincidence claim, not a weaker version of it.** The
  formal track does not converge on the trough's own location: its March 17 centroid (45.72N, 241.21E)
  sits **24.18 degrees** from the Z300 trough's own published centroid (51.54N, 207.60E), and the
  tracked centroid moves steadily *east*, away from the trough, across the whole window. A more direct,
  threshold-free check agrees: the DT-pressure anomaly exactly at the trough's own published centroid
  is only modestly negative on March 14-15 (-23.5, -26.0 hPa) then flips to **strongly positive** --
  +67.7 (Mar 16), +75.9 (Mar 17, the regeneration day itself), +174.7 hPa (Mar 18) -- the opposite sign
  from an intrusion, exactly where and when one was expected. A Late Feb control search finds
  comparable, even larger, DT-pressure depression features near its own reference point throughout its
  own window, undermining any simple "March has an intrusion, Late Feb doesn't" reading. Net: the
  visually compelling cross-section does not survive formal tracking -- the trajectory notebooks' own
  kinematic and diabatic findings are unaffected (they describe the parcels' own history, not whether a
  specific Eulerian feature converges on a specific point), but the specific "this feature becomes that
  trough" claim should now be read as not confirmed, and likely wrong as literally stated. A genuine,
  useful correction narrowing what can honestly be claimed, not a wasted notebook. Caveats: the tracked
  centroid's position is still threshold-sensitive (the same caveat every trough tracker in this project
  carries); the continuity tracker's "largest object in range" rule can be fooled by an elongated
  object's centroid sitting far from its own leading edge -- the threshold-free point-check is the more
  trustworthy of the two results and agrees with the tracker regardless; the map panel's cartopy
  projection did not render correctly (a plotting bug, not a data issue -- the printed centroid table
  carries the real evidence); single case, one threshold family, one tracked window.
- **`CA_ridging_persistence_trough_internal_structure.ipynb`** -- *motivation:* with the external-source
  hypothesis disconfirmed, the user's own explicit redirection reframed the question as internal: not
  what approached the trough, but what changed *inside* it. Every prior PV-by-level diagnostic
  (`northern_trough_vertical_structure.ipynb`) sampled a fixed geographic box, never the tracked
  object's own centroid, so the trough's actual internal structure had never really been measured.
  Re-runs `dual_trough_lifecycle.ipynb`'s exact continuity tracker (full Jan-Apr baseline) fresh in
  this notebook to get both cases' own day-by-day centroids in one place, then tests two new
  diagnostics at the trough's own tracked position, weighted toward the 2-4 days *approaching* each
  case's own area/pixel-count minimum (not just the minimum day, where Late Feb's object has already
  collapsed to 109 px): (1) vertical PV profile at the tracked centroid across all 11 levels: (2)
  boundary-mean |Z300 gradient| ("edge sharpness") at the tracked object's own mask boundary, a
  classical measure of resistance to erosion. **A real bug was caught and fixed before any conclusion
  was drawn**: the first version passed a 2-D cos(latitude) array as `np.gradient`'s longitude-spacing
  argument, which raises `ValueError: distances must be either scalars or 1d` -- caught via the raw
  execution log (cell outputs were empty, the now-familiar failure signature), fixed by computing the
  gradient with scalar equatorial spacing on both axes and applying the convergence correction to the
  raw zonal gradient afterward. **Status: finished -- a genuine disconfirmation of the internal-
  structure hypothesis as stated, not a weaker version of it.** In the pre-minimum approach window
  (the trustworthy part, both tracks large and stable), the two vertical PV profiles are not
  meaningfully different -- both sit around 5-8 PVU at 300-250 hPa on closely overlapping curves, no
  sign of March carrying a deeper or more extensive high-PV column. The edge-sharpness result runs
  **opposite** to the hypothesis: March's boundary gradient declines monotonically across its entire
  4-day approach (0.477 to 0.220 m/km, i.e. progressively blurring well before its own minimum), while
  Late Feb's *increases* over the same relative window (0.383 to 0.432 to 0.420 m/km) and only
  collapses (to 0.198) on its own minimum day, coincident with the object shrinking to 109 px -- Late
  Feb's trough holds a sharper edge longer than March's does, not the reverse. The one place a real
  contrast appears is on each case's own minimum day itself, and even there it cuts against the
  hypothesis: Late Feb's minimum-day profile shows broad, multi-level PV erosion relative to its own
  prior four days, while March's is level-selective (300-400 hPa holds or strengthens, only the upper
  column erodes) -- but this comparison is confounded by large (though in-radius) centroid jumps for
  both cases right at their own minima, raising a real possibility that the "minimum day" object is
  not cleanly the same feature as the days before it. Net: this sub-thread has now tested an external-
  source story and two internal-structure stories for the March/Late Feb contrast and found no
  positive, structurally-grounded explanation for either; the Eulerian PV-budget result
  (`northern_trough_pv_budget.ipynb`) remains the strongest standing evidence that *something* real
  distinguishes the two cases, without yet explaining the mechanism behind it.
- **`CA_ridging_persistence_trough_regeneration_population.ipynb`** -- *motivation:* every result in
  the northern-trough sub-thread, including the real differentiating ones, is a comparison of
  exactly two episodes. `trough_coherence_population.ipynb` already tested trough-object
  *coherence/persistence* (days found, mean displacement) at population scale and found it does not
  predict duration. This notebook tests a conceptually different property specific to this
  sub-thread's own finding -- not whether a trough is present, but whether it collapses and
  rebounds, since March's own trough contracts then roughly triples in one day while Late Feb's
  collapses to 109 px and is never reacquired. Reuses `trough_coherence_population.ipynb`'s
  `nearest_component`/`trough_object_for_day` tracker verbatim (same fixed 45N/205E reference,
  20-degree seed radius with 5-day onset fallback, 12-degree max jump, fixed 10-day post-onset
  window -- deliberately not scaled to each episode's own duration, to avoid leaking the predicted
  quantity into the predictor's own measurement window), adding only a new per-day pixel-count
  series and a `rebound_fraction` feature (largest pixel-count in the `L` days after the window's
  own minimum, divided by the window's own max -- normalized by the window max rather than the
  minimum itself, since a tiny minimum like Late Feb's 109 px would make a minimum-denominator
  ratio blow up or be ill-defined), swept over `L` in {1, 2, 3}, applied to the same 48-event
  1990-2026 Z500 catalog. **Status: finished -- validates exactly against both known cases, but
  regeneration does not predict duration at population scale either, joining trough coherence as a
  second northern-trough tracking property that fails to generalize.** Validation reproduces the
  exact per-day series already established in `trough_internal_structure.ipynb` for both cases
  before any new conclusion was drawn. Population-wide (fit-period n=46 of 48, two episodes
  excluded for never finding a trackable trough): `rebound_fraction` vs. duration is essentially
  flat at every lag -- rho=+0.023 (L=1, p=0.882), +0.034 (L=2, p=0.823), +0.084 (L=3, p=0.581),
  all 90% CIs straddling zero, and leave-one-season-out sign stability only emerges at L=3 (0/29
  flips, still negligible in magnitude) after being unstable at L=1 (7/29) and L=2 (4/29). A
  secondary threshold-based boolean version agrees: 24-35% of fit-period episodes qualify as
  "regenerated," and its correlation with duration is weak and wrong-signed at every L, mirroring
  `trough_coherence_population.ipynb`'s own wrong-signed `trough_days_found` result. March's own
  score is a genuine, substantial outlier (87th-93rd percentile), visible in the scatter plot as
  the record's single longest episode sitting near the top of the rebound-fraction axis too -- but
  several short-duration fit-period episodes cluster at equally high rebound fractions, and several
  episodes spanning the full duration range sit at rebound_fraction=0 exactly like Late Feb, so the
  individual contrast does not translate into a population relationship. Net: joins `gap_days`,
  early DT-pressure slope, `recovery_rate`, and trough coherence as this project's fifth
  clean-looking two-case lead that substantially weakens or disappears at population scale --
  March's regeneration was real and genuinely distinguished it from Late Feb on every diagnostic
  applied to these two cases specifically, but it is not, on its own, a property that explains why
  some CA ridging episodes persist far longer than others across the 36-year record. Caveats: the
  fixed reference point and threshold are inherited, not re-derived for this specific test; the
  fixed 10-day window makes regeneration after day 9 invisible to this metric by construction for
  longer episodes; n=46 rules out a strong population relationship but not a weak one with full
  confidence.
- **`CA_ridging_persistence_pv_budget_residual_population.ipynb`** -- *motivation:* two structural
  properties of the northern trough (coherence, regeneration) have now failed to generalize at
  population scale; the one result that still stands is not geometric at all --
  `northern_trough_pv_budget.ipynb`'s Eulerian flux-convergence residual, a real local
  non-advective PV source bracketing March's regeneration that Late Feb's equivalent window lacks.
  This notebook attempts to test that specific lead across the full 48-event record, auto-centering
  a box of the same size as the original hand-placed one (12 degrees lat x 14 degrees lon) on each
  episode's own seed-day centroid from the already-validated tracker, then testing whether a
  residual peak within the 3 days bracketing each episode's own area-minimum day
  (`peak_residual_near_min`) predicts duration. No new fetch (`upstream_pv_theta_<year>.nc`, PV/u/v
  at 11 levels, already fetched for the full 1990-2026 record). **Status: inconclusive, not a
  disconfirmation -- the validation step caught a real design flaw before the population number
  could be trusted, exactly the discipline this is supposed to catch.** Validating against both
  known cases revealed the auto-centered box does not reproduce the hand-placed box's own finding,
  and the reason is directly diagnosable: the box is centered on each episode's own day-0 centroid
  and held static, but March's own trough object is not stationary -- it moves from (56.35N,
  226.24E) on day 0 to (59.57N, 211.82E) by day 5 (7.4 degrees west of the auto-box's own edge) and
  to (51.54N, 207.60E) by day 6, the regeneration day itself, well outside the box altogether. The
  auto-box's residual at these two days is strongly *negative* (-6.89, -1.52 PVU/day), the opposite
  sign from the hand-placed box's own +3.62/+1.97 finding, because by day 5-6 it is measuring a
  different region entirely, not the one the regeneration actually happens in. Both validation
  cases are affected (Late Feb's auto-box center, 42.34N/219.88E, is similarly displaced from the
  hand-placed box's own ~52N/209E center), so the population-wide number computed here (rho=-0.079,
  p=0.600, n=46) is not reported as a real test of the lead -- it measures the wrong region for at
  least the two cases where ground truth is known, and there is no reason the other 46 are exempt.
  Net: this is explicitly NOT added to this project's list of leads that die at population scale --
  that list is reserved for tests that measured the right thing and still found nothing; this one
  did not measure the right thing. A genuine population test of this lead needs a box that
  re-centers daily on the continuity-tracked centroid (not a single static box per episode) -- a
  real follow-up build, not a quick patch, not yet done.
- **`CA_ridging_persistence_pv_budget_moving_box_population.ipynb`** -- *motivation:* builds the
  moving-box follow-up the static-auto-box notebook explicitly left undone: a box that re-centers
  daily on the continuity-tracked centroid rather than staying fixed at the seed day's position.
  Addresses a real control-volume subtlety directly rather than glossing over it -- a box that
  translates day to day needs its own motion subtracted from the edge-normal wind before computing
  flux (the standard moving-control-volume/Galilean correction), or part of the apparent residual
  would just be an artifact of the box moving through a PV gradient, not real flux through the
  edges. Days after the tracker loses the object freeze the box at its last known position (zero
  box velocity during the freeze), the same convention the original fixed-box notebook implicitly
  used. Written after `northern_trough_3d_pv_budget.ipynb` (a concurrent-session notebook) found
  that March's horizontal-only residual mostly collapses once vertical advection is accounted for
  -- so this notebook's conclusion is framed as testing whether net local PV change near the
  trough's own minimum predicts duration, not literally "a non-advective PV source," since the
  latter framing is now known to be mostly wrong for March specifically. **Status: finished --
  validation partially succeeds (a real improvement over the static box), population-wide result is
  null, joining the other northern-trough structural tests.** March's own validation reproduces the
  hand-placed box's result well (day-5 residual +3.710 vs. the original +3.62), confirming the
  Galilean correction works for a genuinely-translating tracked object (box velocity reaches
  -12.07/+2.75 m/s on its fastest-moving days). Late Feb's validation does not match the original
  finding, for a diagnosable reason distinct from the static box's complete miss: the continuity
  tracker follows Late Feb's object as it drifts from 42.3N (day 0) to 31.6-38.8N (days 2-5) --
  well south of the hand-placed box's own 46-58N range -- so the auto-tracked "northern trough" may
  not be the same physical feature the original case study characterized, for this specific
  episode. Population-wide (fit-period n=46): rho=+0.029 (p=0.846), 90% CI=[-0.222, +0.290], LOSO
  range [-0.051, +0.110], 3/29 sign flips -- flat, no relationship. March remains a genuine outlier
  (98th percentile, visibly isolated in the scatter plot as both the longest episode and near the
  highest residual), but the rest of the fit-period cloud shows no trend. This is now the sixth
  northern-trough structural/kinematic property tested at population scale (after coherence,
  regeneration, and the invalid static-box attempt) to show no relationship with duration -- and
  given the concurrent 3D-budget finding that this horizontal-only quantity is mostly not a real
  non-advective source for March anyway, this null is the less surprising, more expected outcome,
  not a new disconfirmation. Caveats: the Late Feb tracker-drift issue limits confidence in that
  specific validation case; box size and the 45N/205E reference are inherited, not re-derived; the
  box-velocity estimate uses simple forward/backward differences, not smoothed, which could add
  noise on days the tracked position jumps between distinct candidate objects.
- **`CA_ridging_persistence_northern_trough_box_inventory_reconciliation.ipynb`** -- *motivation:*
  `northern_trough_sink_day_trajectory.ipynb`'s conclusion flagged, but never directly tested, the
  biggest open gap in this sub-thread: the Eulerian budget's flux-convergence residual
  (`northern_trough_pv_budget.ipynb`) and the back-trajectory ensembles' net-dPV results
  (`northern_trough_trajectory_diabatic.ipynb`, `northern_trough_sink_day_trajectory.ipynb`) "likely
  reflect different populations of air," inferred from how few seeds (0-2/25) survive the full 10-day
  integration -- never checked directly. Builds a fixed-box PV inventory and a gross
  inflow/outflow transport budget (extending the existing net-flux-convergence method -- same box,
  edges, and line-integral convention, just split by the sign of each point's flow direction instead of
  collapsed straight to a net residual), then finds where each of the same three cases' back-
  trajectories physically cross into the box and compares each trajectory's own PV at that crossing to
  the gridded field's flux-weighted inflow-PV concentration. Deliberately kept kinematic -- no
  re-derivation of the heating-rate/vertical-velocity term `subtropical_trough_pv_budget.ipynb` already
  found noise-dominated. **Status: finished -- the new transport-budget logic validates cleanly, but
  the direct reconciliation is negative, for a diagnosable methodological reason rather than evidence
  of a true physical population split.** The gross decomposition matches a hand-computed synthetic case
  exactly and matches the existing net-flux function on real data to 1.8e-7 relative precision (pure
  floating-point roundoff). The inventory reproduces the known structure (March's inflow-PV-
  concentration jumps 1.84->2.41->3.68->4.23 PVU across Mar 15-18, bracketing the known Mar 16-17
  source event). The motivating vertical-blindness concern is falsified: 23-25/25 trajectories per case
  cross into the box within 50 hPa of the 300 hPa budget level, not vertically out of its view. But
  crossings happen almost immediately before arrival (median lead time 0.14-0.17 days, max 0.57 days)
  -- a seeding-grid artifact, since the 5x5 seed grid's own outer ring sits exactly on the box edges --
  so "crossing PV" is mostly a near-instantaneous local point sample next to wherever a seed happens to
  drift, not a sample of genuine upstream-advected inflow air. Given that, none of the three cases'
  Eulerian inflow-PV-concentration point estimates fall inside the trajectory crossing-PV's 90%
  bootstrap CI (march_at: trajectory median +5.196 PVU vs. Eulerian +2.407; latefeb_at: +0.529 vs.
  +0.789; latefeb_sink: +1.331 vs. +0.763) -- direction isn't even consistent across cases, consistent
  with uncontrolled local point sampling rather than a convergent estimate of the same quantity. Net:
  stated plainly rather than forced into agreement -- this specific trajectory design cannot yet
  confirm or refute representativeness against the Eulerian budget; a genuine reconciliation needs
  trajectories seeded directly on the boundary line itself with a meaningfully longer required lead
  time, not a box-spanning interior grid.
- **`CA_ridging_persistence_northern_trough_3d_pv_budget.ipynb`** -- *motivation:*
  `northern_trough_pv_budget.ipynb`'s residual, by construction, only accounts for horizontal
  (N/S/E/W) edge fluxes at a single 300 hPa level -- vertical advection, true diabatic heating, and
  numerical error are all lumped into one number. Three structural hypotheses for what that residual
  reflects had already struck out (wave-activity link: not supported; intrusion cross-section:
  disconfirmed by formal tracking; back-trajectory reconciliation: negative for a diagnosed reason).
  Given `northern_trough_trajectory_diabatic.ipynb` already found March's parcels majority-trace to
  higher-altitude *descending* air, tests the most literal candidate directly: extends the box to a
  genuine 250-400 hPa pressure volume (bracketing the existing 300 hPa box) and adds the vertical PV
  flux (omega*PV) through its top/bottom surfaces -- omega borrowed from
  `trajectory_fields_202602-202604.nc` (not in the PV file), resampled to daily mean. Deliberately not
  a repeat of `subtropical_trough_pv_budget.ipynb`'s noise-dominated failure: that attempt needed a
  *derivative* of an already-noisy diagnosed omega field; `omega*PV` at a boundary is just a
  *product*, structurally identical to the `u*PV`/`v*PV` terms already in use. **Status: finished --
  strongly supported for March, only partially supported for Late Feb; the first of four structural
  hypotheses in this sub-thread to land a real, large effect rather than a clean disconfirmation.**
  Two new code paths (depth integration, vertical flux) were validated against 3 synthetic cases
  first; the first version of the combined test failed by ~0.17% from its own derivation error (a
  spatially-uniform synthetic wind does not satisfy *spherical* mass continuity -- meridians converge
  poleward, so a uniform v leaves a small mass imbalance a flat-plane derivation misses), fixed with
  a v(lat)=v0/cos(lat) wind and reduced to exact agreement -- caught before trusting any real-data
  result. On real data, March's residual collapses almost to zero at exactly the two days originally
  flagged as the headline source signal: March 16 (+3.62 -> +0.81 PVU/day, 77.5% shrinkage), March 17
  (the regeneration day itself, +1.97 -> -0.008, 99.6% shrinkage -- indistinguishable from zero).
  Phase-averaged shrinkage: PRE 95.1%, AT 99.6%, POST 83.0%. Late Feb's residual only shrinks by
  roughly half: Feb 28 (collapse day, +0.73 -> +0.36, 50.3%), March 1 (the sink's actual peak day,
  -1.97 -> -0.96, 51.3%, same sign, still clearly negative) -- phase-averaged shrinkage 47-63%
  throughout, never approaching March's near-total collapse. Net: March's "local PV source" was, to
  good approximation, mislabeled vertical advection of descending high-PV air all along, directly
  confirming the trajectory notebook's descending-air finding from an independent, non-Lagrangian
  side; Late Feb's sink retains a real residual vertical advection alone does not explain -- an open
  target, asymmetric in a meaningful way rather than a loose end. Caveats: omega comes from a
  different file at different native resolution (hourly, resampled) than the PV/wind fields it is
  combined with; only 3 levels (250/300/400 hPa) support the pressure integration, the coarsest the
  existing data allows; single pair of cases, not population-tested.
- **`CA_ridging_persistence_ivt_seasonality.ipynb`** -- *motivation:* a fresh-eyes
  hypothesis proposed that March is a unique "sweet spot" where upstream ARs are still
  strong enough to feed ridge-building heat, unlike early season (strong ARs, weak melt)
  or late season (weak ARs, ridging less effective) -- a two-part claim; the
  melt-triggering-threshold half was already supported by
  `CA_snowmelt_april_vs_janmar_match_test.ipynb`/`CA_t2m_local_heatwave_vs_snowmelt.ipynb`,
  but the AR-ridging half was new and untested. Tests it directly against the full
  1990-2025 upstream-Pacific record (no new fetch) with a box-sensitivity sweep built in
  from the start, given this project's repeated box-placement-knife-edge history. **Status:
  finished -- not supported, and the seasonal-decline premise is actually reversed,
  robustly so.** NW-Pacific box-mean IVT rises monotonically Jan-Apr (70.6 -> 74.5 -> 91.8
  -> 116.0 kg/m/s, Kruskal-Wallis p<0.0001) rather than declining, both unconditionally and
  conditioned on actual ridging events (onset-window IVT vs. onset month: rho=0.61 Z500 /
  0.68 T700, both p<0.0001) -- **the one upstream box-mean result in this entire thread that
  survives a 7-variant box-sensitivity sweep intact**, in sharp contrast to every other
  box-based diagnostic tried elsewhere (likely reflects rising atmospheric moisture-holding
  capacity through the season in this specific source-region box, a different variable from
  AR/storm *frequency* at the CA coast, which this notebook does not test or rely on a
  citation for).
  **A second, independent box-choice check (not part of the 7-variant sweep): the
  full upstream domain mean (15-65N, 140-250E, nearly the whole fetched Pacific-North
  America sector) does *not* show the same rise** -- it's highest in Jan (163.9
  kg/m/s), lowest in Mar (148.3), ticking back up in Apr (155.1), roughly the opposite
  shape from the NW-Pacific box. This isn't a contradiction, and it isn't evidence for
  the sweet-spot hypothesis either -- a domain this large blends sub-regions (most
  importantly the deep subtropics, 15-40N) with their own, different seasonal moisture
  regimes, so it isn't measuring the AR source region this hypothesis is actually
  about. Its real value is as an independent check against over-claiming: if the
  NW-Pacific-box rise were a generic Pacific-wide artifact of box placement, it should
  show up in the full-domain mean too. It doesn't -- which is a second piece of
  evidence (distinct from the 7-variant edge-sensitivity sweep) that the finding is a
  genuine feature of this specific source region, not a box-choice coincidence.
  Onset-window IVT magnitude has no relationship to resulting ridge/warm-episode
  peak intensity at any point in the season -- pooled (rho=-0.00/-0.04, p>0.7), via a linear
  IVT x month interaction (p=0.335/0.423), or in a direct three-bin "sweet spot" shape check
  (no hump, inconsistent sign, nothing significant) -- also box-sensitivity-robust. March
  2026's own onset IVT is moderately elevated but unremarkable within its own season (77th/74th
  percentile of the fit-period/calendar-day-matched distributions) -- less anomalous-for-its-
  calendar-date than WY2026's own January episode (84th percentile), despite that episode
  being the shortest and least intense of the four. Joins the mechanism thread's list of
  non-explanatory results, but one that is box-robust rather than a knife-edge -- stated with
  more confidence than most other nulls in this thread. Explicitly does not test moisture
  *pathway* shape (where `CA_ridging_persistence_central_pacific_template.ipynb` already found
  a real signal) or Davis's brief, concentrated onset-phase IVT plume, which a 5-day box-mean
  magnitude would wash out rather than isolate -- flagged as the remaining open angle if this
  specific hypothesis is revisited.

- **`CA_ridging_persistence_ivt_pathway_timing.ipynb`** -- *motivation:* the magnitude-test
  notebook above flagged what it couldn't test: Davis's documented March 2026 mechanism is a
  brief, concentrated, onset-phase moisture plume feeding diabatic heating into the *forming*
  ridge -- a pathway/timing question, not a magnitude-by-month one --
  `CA_ridging_persistence_central_pacific_template.ipynb` independently found supporting
  evidence at the pathway level (WY2026's precursor IVT *patterns*, not magnitudes, were more
  similar to each other than a historical null). Tests two angles directly, zero new fetch:
  does upstream moisture lead downstream ridge-building by a consistent lag that varies by
  season (event-aligned, event-bootstrapped cross-correlation), and is the onset-window pulse
  concentrated/AR-like (peak-day vs. 5-day-mean ratio, peak single-grid-cell IVT, area-weighted
  fraction of the box above a standard 250 kg/m/s AR-intensity threshold) rather than diffuse,
  and does *that* -- not mean magnitude -- predict intensity. **Status: finished -- no
  March-specific sweet spot on either angle, and the timing signal itself turns out to be a
  box-placement knife-edge.** The pooled lead-lag relationship is weakly *negative* at short
  lags (rho=-0.07 to -0.10, p<0.01, both variables) -- opposite the "moisture concurrently
  builds the ridge" expectation -- with only a marginal hint of a positive relationship at the
  extreme edge of the tested +10-day window, and that hint is not box-robust (p=0.0013-0.28
  across 7 box variants). The month-binned version adds a direct disconfirmation: the Feb-Mar
  bin (containing March) is the *weakest, only non-significant* of three month bins, while Jan
  and Apr both show nominally significant lagged relationships -- the opposite of what a
  mid-season sweet spot predicts. Organization metrics mostly replicate the magnitude
  notebook's "rises through the season" pattern rather than peaking in March
  (`peak_gridcell_ivt` 382->559 kg/m/s, `ar_area_fraction` 0.075->0.185, both Jan->Apr).
  **[Added 2026-11-26] That `ar_area_fraction` rise is confirmed mechanical, not real
  organizational change.** `ar_area_fraction` compares every grid cell against the same fixed
  250 kg/m/s cutoff regardless of calendar day, against a box-mean IVT baseline
  `CA_ridging_persistence_ivt_seasonality.ipynb` already found rises substantially Jan->Apr --
  a fixed threshold mechanically captures more area as that baseline climbs, independent of any
  real change in spatial organization. A baseline-relative version
  (`ar_area_fraction_relative`, each calendar day's own empirical 90th-percentile box-mean IVT
  as a day-specific threshold in place of the fixed 250 cutoff) removes the apparent trend
  almost entirely: rho=0.39 (p=0.0001) for the fixed-threshold version vs. rho=-0.01 (p=0.93)
  for the relative version, across the identical four months (0.297/0.236/0.262/0.300, no
  monotonic pattern at all). The seasonal rise reported above for `ar_area_fraction`
  specifically should be read as a threshold artifact; `peak_gridcell_ivt`'s rise (a magnitude,
  not a fixed-threshold-exceedance metric) is unaffected by this caveat. The
  one metric with a population-level intensity relationship, `concentration_ratio` (pulse-like
  vs. steady), is *negative* (Z500 rho=-0.25 p=0.083, T700 rho=-0.28 p=0.054) -- a more
  concentrated pulse associates with a *weaker* episode, opposite the naive "AR pulse builds a
  stronger ridge" prediction -- direction-stable but significance-fragile across box variants
  (2 of 7 clear p<0.05), the same "edge of detectability" character as the T700/WAF box-mean
  result elsewhere in this project. March 2026 itself is unremarkable on every organization
  metric (concentration_ratio 25th pct, peak_gridcell_ivt 52nd, ar_area_fraction 54th). One
  loose, explicitly non-statistical thread: a single-episode (n=1, too short for a real test)
  version of the lag diagnostic puts March's own best-fit lag at 0 days (simultaneous), vs.
  3-9 days for its three WY2026 siblings -- the one result anywhere in either IVT notebook
  that matches Davis's literal "feeding the ridge as it forms" framing specifically for March,
  but a single data point, not a tested relationship, and flagged as exactly that rather than
  oversold.

**Bottom line on the AR-ridging "sweet spot" hypothesis (both notebooks above).** Rejected, and
with more confidence than most null results in this thread. The hypothesis made a specific,
falsifiable claim -- ARs strong-but-unusable early in the season, weak-and-ineffective late,
March uniquely in between -- and failed on every angle tested: the seasonal-decline premise is
reversed, not merely absent (IVT rises monotonically Jan-Apr, and this is the one upstream
box-mean result in the entire mechanism thread that is genuinely box-robust, not a knife-edge,
unlike the single-episode spatial diagnostics discussed elsewhere in this README); the
sweet-spot shape itself is absent (no hump, inconsistent sign, box-robust null); the
pathway/timing reframing is also null, with the Feb-Mar bin the *weakest* of three month bins
rather than the strongest; and March 2026 itself isn't even the standout case on the one measure
this hypothesis cared about (less anomalous-for-its-calendar-date than January's episode,
despite January being the shortest, weakest episode of the four). What survives, narrowly: a
precursor moisture *pathway* shape (not magnitude) that was unusually consistent across
WY2026's four episodes (`CA_ridging_persistence_central_pacific_template.ipynb`, 91st percentile
vs. a historical null) and a single n=1 observation that March's own moisture-to-ridge lag was
synchronous versus 3-9 days for its WY2026 siblings -- neither is evidence for the sweet-spot
hypothesis as stated, and both are flagged in their source notebooks as exactly what they are (a
pattern-level curiosity and one data point) rather than oversold. If this mechanism thread is
revisited, `CA_ridging_persistence_gap_trough_depth.ipynb`'s shallow-pre-March-trough finding was,
for a long time, the stronger open lead for explaining March's record persistence specifically --
not AR-ridging strength. **[Superseded, 2026-11-25] It has since been overtaken**:
`CA_ridging_persistence_dt_pressure_early_slope.ipynb` found that an early (days 0-6)
DT-pressure trajectory slope -- deepening vs. relaxing in an episode's first week -- predicts
duration; see the dedicated paragraph below for the current, corrected numbers
(**[Fixed 2026-11-26]**: the originally-reported rho=-0.6-for-both-variables, Bonferroni-robust
result was a window-contamination artifact -- Z500 is now null, T700 survives but only at longer
windows and without clearing the original Bonferroni bar). (The QRA wave-amplitude result once
listed alongside the gap-depth lead here no longer qualifies: see the **[Superseded, 2026-11-25]**
note further below -- the genuine full-circle test found that relationship collapses to null at
the headline wavenumber and is sign-unstable across k=4-8.)

**TL;DR of the mechanism thread, as of 2026-11-26.** After ~15 hypotheses tested against this
single case, no single confirmed cause has been found -- read every item below with the
project-level multiple-hypothesis caveat at the top of this README in mind (testing this many
hypotheses against one case means finding one or two nominal "winners" is close to what chance
alone would produce).

- **Ruled out (tested, not supported):** moisture/AR strength (not anomalous -- weaker than
  WY2026's own January episode, and the seasonal-timing "sweet spot" hypothesis is reversed, not
  just absent); upstream jet *speed* (March's was below average, opposite the population
  relationship); wave reinforcement/WAF convergence; trough equatorward reach -> DT-theta warmth;
  land-atmosphere feedback (both inter- and within-episode, runs backwards from the hypothesis);
  stratosphere-troposphere coupling (the cleanest null in the thread); MJO phase and amplitude
  (directly contradicts the "inactive MJO" claim -- March's was active); quasi-resonant
  amplification (jet-waveguide structure has a confirmed *backwards* relationship, and the
  headline wavenumber isn't even a real spectral peak in the data); Kona-low subsidence
  (disconfirmed by sequence -- the ridge built before the Kona low deepened); compound
  conjunction of multiple extremes (formally rejected -- joint elevation isn't actually rare).
- **Genuine extremes about March, with no confirmed explanation:** DT-theta (a 36-year record,
  but a transient day-13 pulse arriving after peak intensity, so not what started the episode);
  DT-pressure/blocking intensity (the single most blocked tropopause-height event in 36 years);
  jet/waveguide structure (the most extreme diagnostic in the thread, but its only confirmed
  relationship runs backwards); soil moisture (driest on record during the episode). Back-
  trajectories confirm the inflow genuinely traced to the deep tropics, with a real but partial
  (2 of 6 seeds) warm-conveyor-belt latent-heating signature.
- **The closest things to a surviving lead:** a shallow pre-March trough (the one mechanism
  where March's own case confirms, not contradicts, a population relationship, though n=19 and
  not Bonferroni-robust; held up when re-benchmarked against real historical seasons rather
  than pooled events (still 94th percentile among other seasons' own shallowest gap), but a
  parsimonious partial-correlation check found trough depth is nearly collinear with gap
  length (rho=-0.84); controlling each for the other resolves asymmetrically, not
  symmetrically -- gap length's relationship collapses to zero controlling for trough depth,
  while trough depth retains a weakened but non-zero-centered relationship controlling for
  gap length, modestly favoring trough depth as the more fundamental quantity, not
  conclusively; a leave-one-season-out check found the relationship broadly present across
  the record, not a few-season artifact, but a weak out-of-sample predictor that still
  underpredicts March's own duration by 2.3x the worst historical miss -- but three genuine
  historical analogs with an equally shallow preceding trough and ordinary duration show
  relaxing, not deepening, early DT-pressure trajectories in 2 of 3 cases, and a day-aligned
  dynamical composite confirms this is a real, spatially-coherent circulation signature
  (Z300/DT-pressure/500hPa-T all separate cleanly by outcome in the days right after the
  preceding ridge ends, with DT-pressure cleanly isolating March's own gap as more blocked
  than the typical long-duration composite itself) -- not just a CA-box scalar coincidence,
  giving the residual a specific, testable interpretation rather than leaving it unexplained;
  and, for Z500 specifically, trough depth and the following episode's own early DT-pressure
  slope turn out to be genuinely independent predictors (not collinear, unlike T700), with
  March sitting at the extreme tail of *both* simultaneously -- a real double extreme,
  validated out-of-sample (a combined model beats either predictor alone on
  leave-one-season-out prediction, not just in-sample fit), though it still leaves March
  just as anomalous relative to the improved model's own error scale, and March's full
  day-by-day circulation trace runs more extreme than any historical comparator throughout
  the post-onset window, not just at the two scalar summary points); a pooled
  day-level hazard model (every day of every historical episode, not one row per
  episode) finds March's own termination is best read as repeated reinforcement
  rather than slow decay or continuous deepening -- its DT-pressure trajectory
  relaxes and then re-deepens twice (to local minima around days 6 and 12-13, the
  second being the episode's single most-blocked day) before finally relaxing
  toward termination near day 18-19, with circulation state measurably suppressing
  the model's predicted termination hazard below an elapsed-time-only baseline
  through days ~4-9, a validated (leave-one-season-out AUC/log-loss improve over
  the baseline) signal echoing the same regeneration-not-decay picture found
  between episodes elsewhere in this thread; object-tracking the Z300 blocking
  anomaly directly (not a box-mean proxy) finds March is distinguished less by
  peak amplitude than by sustained spatial coherence -- it is the only one of five
  tracked cases (itself, Late Feb, and its three closest historical analogs) whose
  anomaly remains a continuously trackable object for nearly the entire episode
  (18 of 19 days) while still visibly evolving in area, amplitude, and shape,
  staying compact and close to California rather than drifting to remote latitudes
  or losing coherence the way every comparison case did -- and a direct cross-check
  confirms the hazard model's two reinforcement pulses (days ~6, ~12-13) are not an
  artifact of the DT-pressure diagnostic alone: the independently-tracked Z300
  object's own amplitude runs as a near-mirror image of DT-pressure through nearly
  the whole episode, with every DT-pressure reinforcement minimum matched by a Z300
  amplitude maximum within 1 day; spatial maps give the open mechanism question its
  first specific, falsifiable physical answer -- the day-5 divergence point is a
  ridge-trough dipole (omega-block-like) intensifying in place, not a merger and not
  wave-activity-flux-driven (no WAF pulse), a behavior none of the three best-matched
  historical analogs sustain, while the second pulse (days 12-13) is structurally
  different, not a continuation of the same dipole: the original upstream ridge is
  overtaken by a displaced trough system and this pulse *does* coincide with a real
  WAF convergence spike, the largest of the whole episode -- the two pulses differ in
  character, amplification of an existing pattern versus a new disturbance arriving,
  though neither finding reopens the population-level null that WAF convergence does
  not predict duration across the full record -- and genuine kinematic trajectories seeded
  at each pulse's peak day confirm the asymmetry directly: the day-12-13 pulse's 500 hPa
  seed shows one of the strongest warm-conveyor-belt (diabatic ascent) signatures in the
  whole project (equatorial origin, 0.4N; theta +10.6K; humidity -5.35 g/kg), while the
  day-5 pulse's own 500 hPa seed shows only a weak, marginal version of the same signature
  -- moisture/wave-forced reinforcement versus internally-generated intensification; applying
  the same bilateral-coherence trough tracker directly to Late Feb (not just the three external
  historical analogs) gives the clearest answer yet to this thread's most-repeated open
  question -- Late Feb's own trough shrinks continuously and vanishes exactly as its own 7-day
  episode ends (the same collapse pattern the 1990 analog showed), while March's trough dips to
  a comparable low around days 4-5 but then recovers with no gap through day 9, the same
  relaxation-then-reinforcement shape found independently in the CA-box and ridge-center
  diagnostics -- both troughs decay similarly at onset, but only March's reverses before
  reaching the same fate as Late Feb's, though *why* it reverses remains unidentified -- a
  validated trajectory ensemble (not the single-trajectory comparison retracted above) initially
  suggested a candidate: March's day-5 inflow carries more diabatic warming than Late Feb's own
  day-5 inflow pooled across levels (+9.75K vs. +0.31K, p=0.008), though only suggestive at the
  single 500 hPa level this sub-thread has used throughout (p=0.077, n=9) -- **and a follow-up
  with proper power at that one level (n=25) found the 500 hPa contrast does not hold up**
  (p=0.30), weakening rather than confirming the claim; the pooled result is not directly
  invalidated but should be read with real skepticism pending a similarly-powered re-test of
  the other two levels. **[Resolved, 2026-11-27]** That re-test, run independently at both
  remaining levels with the same n=25 power, found the pooled result's significance traces almost
  entirely to 400 hPa: there the contrast is real and strong (dtheta p=0.0002, March mean=18.14K
  vs. Late Feb mean=2.00K, if anything larger than the original 9-seed estimate), while 600 hPa
  stays null for warming (p=0.35, consistent with 500 hPa) and is significant for moisture change
  but in the *opposite* direction from the WCB hypothesis (March's parcels gain moisture, Late
  Feb's lose it). **Net: this is a real, validated, upper-tropospheric-specific (400 hPa only)
  diabatic-forcing asymmetry, not a broad multi-level warm-conveyor-belt signature** -- a
  narrower claim than the original pooled framing, but a genuine positive result surviving proper
  power, unlike most other case-study leads in this thread. Both analyses still agree Late Feb's
  inflow traces back to *equally or more* equatorial latitudes than March's -- separating "reached
  the deep tropics" (both cases do) from "underwent genuine precipitating ascent en route" (now
  confirmed March does this more, specifically at 400 hPa) -- so `late_feb_trough_coherence.ipynb`'s
  structural finding and this 400 hPa diabatic-forcing asymmetry now stand as two independent,
  complementary pieces of "why not Late Feb" evidence, rather than one superseding the other --
  and a third, PV-dynamical diagnostic agrees: the clean Lagrangian PV response (not the noisy
  gridded Eulerian tendency estimate, which stayed genuinely inconclusive) cleanly separates the
  two cases, March showing consistent PV destruction (88% of seeds, p=0.0001) and Late Feb none
  (44%, not distinguishable from zero), March vs. Late Feb directly p=0.0002 -- three independent
  methods (structural, thermodynamic, PV-dynamical) now agreeing in the same direction -- and the
  PV difference survives controlling for a real confound the two ensembles' different vertical
  sampling could have produced: binned into matched pressure bands, March still clears p<0.05
  against Late Feb independently at both 500-400 hPa (p=0.0028) and 400-300 hPa (p=0.0203), with
  Late Feb's own within-band change indistinguishable from zero in both. **[Added 2026-11-27] These
  development-phase findings have now been formally combined with the already-established
  maintenance-phase evidence into one explicit two-stage timeline**
  (`CA_ridging_persistence_two_stage_synthesis.ipynb`): March's persistence separates cleanly into a
  Stage 1 (days 0-6) in which a southern/subtropical trough grows through the warming corridor and
  collapses in step with diabatic PV destruction while the pre-existing northern trough simultaneously
  bottoms out, and a Stage 2 (days 6-19) in which that northern trough immediately re-strengthens and
  stays continuously trackable for the *entire* remaining episode (a new, full-episode confirmation of
  "absence of circulation reset," complementing the already-cited hazard-model/Z300-ridge-object/WAF
  evidence). **[Corrected 2026-11-27]** A companion Eulerian PV-flux-budget diagnostic
  (`eulerian_pv_flux_budget.ipynb`) was originally credited with independently confirming this same
  Stage 1/Stage 2 boundary via a clean sign reversal; a fresh-eyes review found and fixed a real
  south/north edge-indexing bug in that notebook, and the corrected residual does not reverse sign at
  all -- it only fades in magnitude across the transition, a real but substantially weaker corroborating
  signal, not independent confirmation of a specific boundary day. Late Feb attempts a closely-parallel Stage 1 (its own trough and ridge amplitude
  come within shouting distance of March's) but its trough collapses at the boundary and never
  regenerates -- Late Feb simply never reaches a Stage 2, which is now this project's most complete,
  multi-method answer to "why not Late Feb," though *why* March's regeneration step specifically succeeds
  remains open, same as every lead in this thread. **[Added 2026-11-27] One concrete candidate for that
  regeneration mechanism has since been tested and ruled out.**
  `CA_ridging_persistence_trough_handoff_waf_link.ipynb` asked whether wave activity released as the
  southern trough collapses (March 15-17) directly propagates toward the northern trough's region --
  it does not: the southern trough is confirmed as a genuine wave-activity source as it collapses (a new
  finding), but its energy disperses eastward into the downstream ridge, 51-88 degrees off the direct
  bearing toward the northern trough on every day tested, confirmed visually in the WAF vector maps. This
  closes off one specific mechanism rather than confirming one, leaving the regeneration itself exactly as
  open as before but with one fewer plausible explanation to consider. **[Added 2026-11-27] A follow-up
  pointed the project's own diabatic-PV toolkit at the northern trough itself for the first time** (every
  prior PV diagnostic targeted the southern trough) and found the first local, rather than imported,
  signal associated with the regeneration:
  `CA_ridging_persistence_northern_trough_pv_budget.ipynb` applies the bug-fixed Eulerian PV-flux budget
  to one identical box for both March and Late Feb. March shows the two highest non-advective PV-source
  values in its whole series bracketing its own regeneration day; Late Feb shows no comparable peak at its
  own equivalent day and instead swings to a sustained PV *sink* in the week after its collapse while
  March's box stays a net source through its own equivalent week -- a real, differentiated result,
  though it identifies a correlate of the regeneration (and of Late Feb's failure), not yet its cause,
  and the same daily-resolution noise caveats as the rest of this Eulerian PV-budget family apply.
  **[Added 2026-11-27] A genuine kinematic trajectory follow-up tried to identify what generates that
  local source and found real evidence on two axes that does not reduce to one clean answer.**
  `CA_ridging_persistence_northern_trough_trajectory_diabatic.ipynb` seeded back-trajectories directly in
  the northern-trough box at each case's own regeneration-or-collapse day: March's parcels majority-trace
  to higher-altitude descending air, Late Feb's to lower-altitude ascending air (a real population-level
  kinematic difference, p=0.0083), and the already-established diabatic heating-destroys-PV relationship
  turns out to hold in *both* cases, not just March (roughly twice as strong in March, not a clean
  present/absent split). The net-PV comparison this notebook was actually built to resolve, though, is only
  marginal (p=0.0625) -- weaker than either the kinematic finding here or the Eulerian budget's own
  differentiation. Net: two more genuine, partial clues about the regeneration, not a resolved mechanism.
  **[Added 2026-11-27] A follow-up built specifically to examine vertical PV structure -- not another
  heating correlation -- converged on the most compelling evidence yet.**
  `CA_ridging_persistence_northern_trough_vertical_structure.ipynb` found, across three independent
  angles, that March's regenerating trough looks like it is fed by a genuine descending stratospheric
  intrusion: box-mean PV at 250 hPa rises first (days 3-5), with 300 hPa following 1-2 days later, a
  level-by-level descending-timing signature Late Feb does not show; March's own descending trajectories
  carry high, comparatively conserved PV (5-7 PVU, the stratospheric-air signature) while Late Feb's
  descending subset is lower and more diffuse (1-5 PVU); and a geographic cross-section shows a real,
  coherent high-PV intrusion near the trough's own longitude on March 15-16 that the descending
  trajectories' own arrival points sit directly at by March 17, the regeneration day itself. No single
  piece proves the mechanism on its own (no formal feature-tracking confirms the intrusion and the
  arrival band are literally one propagating structure), but three different diagnostics now agree in the
  same direction for March specifically, with Late Feb showing a weaker or absent version of each -- this
  is now the project's most specific, structurally coherent account of what feeds the regeneration, even
  though it still falls short of a population-tested, fully proven mechanism.
  **[Corrected 2026-11-27] The formal feature-tracking named above as the natural next step was built,
  and it disconfirms the cross-section's own spatial-coincidence claim.**
  `CA_ridging_persistence_dt_pressure_intrusion_tracking.ipynb` tracked the intrusion directly (the same
  continuity-constrained tracker used for the Z300 troughs, applied to DT-pressure anomaly) and found
  it does *not* converge on the trough's own location -- its March 17 centroid sits 24 degrees from the
  Z300 trough's published centroid, moving steadily away from it, not toward it. A threshold-free check
  agrees: the DT-pressure anomaly exactly at the trough's own centroid is strongly *positive* (elevated,
  the opposite of an intrusion) on the regeneration day itself. The trajectory notebooks' own kinematic
  and diabatic findings stand (they describe the parcels' own history, not this specific spatial claim),
  but "the cross-section's intrusion becomes the regenerating trough" should now be read as not
  confirmed and likely wrong as literally stated -- a genuine correction, in keeping with this project's
  standing practice of building the more rigorous test rather than resting on a visually suggestive one;
  a persistent NW-Pacific
  blocked regime dating to roughly Feb 5-10
  (Late Feb and March are two phases of one longer-lived blocked state -- necessary-looking, not
  sufficient, since Late Feb sat in the same regime but only lasted 7 days); DT-pressure's early
  trajectory diverging from Late Feb specifically around days 3-6 (T700 only -- the clearest
  early discriminator found, but a single paired case study, substantially weakened after a
  window-contamination bug fix); and moisture-pathway *geometry* consistency across all four
  WY2026 episodes even though the dynamical wave shape wasn't (81st percentile of real
  historical multi-episode seasons, weaker than the originally-reported 91st against a
  pooled-event null) -- though the pathway's *persistence* across the specific gaps between
  episodes was unremarkable (62nd percentile), so this is a real but more modest signal than
  first stated, not as clean a "persistent background moisture conveyor" story.
  **[Added 2026-11-27] A direct test of internal trough structure (at the tracked centroid, not a
  fixed box, and weighted toward the days approaching each case's own minimum) also disconfirms,
  and the edge-sharpness result runs opposite to expectation.**
  `CA_ridging_persistence_trough_internal_structure.ipynb` found no meaningful difference between
  March's and Late Feb's vertical PV profile at the trough's own tracked centroid during the
  pre-minimum approach window, and found March's own boundary-gradient "edge sharpness" *declines*
  monotonically across its 4-day approach to minimum (0.477 to 0.220 m/km) while Late Feb's
  *increases* over the same relative window (0.383 to 0.432 m/km), only collapsing abruptly on its
  own minimum day -- the reverse of a "March stays structurally coherent" story. Combined with
  `dt_pressure_intrusion_tracking.ipynb`'s disconfirmation of the external-source hypothesis, this
  sub-thread has now tested an external-source story and two internal-structure stories for the
  March/Late Feb contrast and found no positive, structurally-grounded mechanism for either; the
  Eulerian PV-budget differentiation (`northern_trough_pv_budget.ipynb`) remains the strongest
  standing evidence that something real distinguishes the two cases, without yet explaining why.
  **[Added 2026-11-28] A population-scale test of the regeneration pattern itself -- not mere
  trough presence, which `trough_coherence_population.ipynb` already ruled out -- also fails to
  generalize.** `CA_ridging_persistence_trough_regeneration_population.ipynb` built a
  `rebound_fraction` metric (collapse-then-rebound in trough object area, normalized by the
  tracking window's own peak) on top of the same validated auto-seeded tracker, applied across all
  48 Z500 episodes in the 1990-2026 record. March's own score is a genuine outlier (87th-93rd
  percentile), but population-wide the correlation with episode duration is flat and
  non-significant at every lag tested (rho=+0.02 to +0.08, all p>0.5), and a threshold-based
  "regenerated" boolean is weak and wrong-signed, mirroring trough coherence's own wrong-signed
  result. This is now the fifth clean two-case lead in this project (after `gap_days`, early
  DT-pressure slope, `recovery_rate`, and trough coherence) to substantially weaken or disappear at
  population scale -- the regeneration finding is real for March specifically, but is not a
  property that explains persistence duration across the historical record more broadly.
  **[Added 2026-11-28] An attempt to test the one lead that had NOT yet failed at population
  scale -- the Eulerian PV-budget residual -- came back inconclusive rather than confirming or
  disconfirming, because its own validation step caught a real box-design flaw first.**
  `CA_ridging_persistence_pv_budget_residual_population.ipynb` auto-centered a box on each
  episode's own seed-day centroid to scale the hand-placed-box PV-budget-residual diagnostic to
  all 48 episodes, but validating against the two known cases first showed the auto-box does not
  reproduce the hand-placed box's own finding -- it reverses it (March's auto-box residual is
  strongly negative at the regeneration day, not positive) because March's trough object moves
  10+ degrees of longitude over its own lifecycle and a box fixed at its day-0 position no longer
  contains the object by the time regeneration happens. Unlike every other population test in this
  thread, this one is explicitly not counted as a lead that failed to generalize -- it is a test
  that measured the wrong region, caught before being trusted, not a test that measured the right
  thing and found nothing. The PV-budget-residual lead itself remains untested at population scale,
  pending a version of this box that re-centers daily on the tracked centroid.
  **[Added 2026-11-28] That moving-box version was built next, with a Galilean (box-velocity)
  correction to keep the flux budget valid for a translating control volume -- it validates far
  better than the static box, but still finds no population-level relationship.**
  `CA_ridging_persistence_pv_budget_moving_box_population.ipynb` re-centers the box daily on the
  continuity-tracked centroid (frozen at its last known position once the object is lost) and
  subtracts the box's own translation velocity from the edge-normal wind before computing flux --
  the standard correction needed so a moving box's apparent residual does not just reflect the box
  passing through a PV gradient. March's validation now reproduces the hand-placed box's own result
  well (+3.710 vs. the original +3.62 PVU/day); Late Feb's does not, for a diagnosable reason (the
  tracker follows its object drifting from 42N to 32-39N over the window, likely a different
  feature than the hand-placed box characterized). Population-wide: rho=+0.029 (p=0.846, n=46,
  fit-period), flat, no relationship -- March remains a genuine 98th-percentile outlier with no
  population trend around it. Given the concurrent `northern_trough_3d_pv_budget.ipynb` finding that
  this horizontal-only quantity is mostly not a real non-advective source for March in the first
  place (it collapses once vertical advection is added), this null is the expected, unsurprising
  outcome, not a new disconfirmation of a lead that was never quite what it looked like.
- **Ruled out (quantified, wrong direction):** a visually-flagged North Pacific subpolar cool
  patch (55-62N, 170-220E) is real and is this thread's first genuine March-vs-Late-Feb
  separator in the SST/background-state sub-thread (March -1.39 sanom vs. Late Feb's -0.35) --
  but the one weak population-level relationship it carries (Z500 duration, rho=+0.287, nominal
  only) is positive, so March's own cold value should predict a *shorter* than average episode,
  not its actual 19-day record; correlates moderately with real PDO (rho=0.60) despite sitting in
  a comparatively weak-loading, transitional region of the leading SST EOF itself (39th
  percentile of domain loading, not one of the pattern's strong centers of action) -- a
  peripheral, moderately-coupled feature of the same broad covariability, not a re-discovery of
  EOF1's own strongest signal nor a fully independent one.
- **[Added 2026-11-27] Two more case-study leads joined `gap_days`/`dt_press_early_slope` in not
  surviving generalization to the full population, the same recurring pattern in this thread.**
  `CA_ridging_persistence_dipole_bilateral_coherence.ipynb` found March's day-5 ridge-trough
  dipole intensification (vs. three matched analogs) coincided with a moisture-flux-convergence
  episode uniquely timed to precede/coincide with the ridge's amplification rather than follow
  its collapse -- tested against the full 48-episode record with two scalar constructions
  (early-window MFC slope; pre-vs-post-peak MFC split), both direction-stable under
  leave-one-season-out but neither clearing nominal significance (rho=-0.19/p=0.19 and
  rho=+0.20/p=0.19), and March itself not an outlier on either (71st/39th percentile). Separately,
  `CA_ridging_persistence_trough_coherence_population.ipynb` built an automated (not hand-seeded)
  version of the bilateral trough-object tracker, validated exactly against all four already-
  published case-study results, then tested trough-object persistence against all 48 episodes:
  one construction (days with a trackable object) is **wrong-signed** (rho=-0.12, p=0.40), the
  other (displacement rate) is correctly-signed but equally weak (rho=-0.09, p=0.56) -- most
  episodes, regardless of eventual duration, already have *some* coherent upstream trough most of
  the time (fit-period median 8 of 10 days), so "a trough exists nearby" turns out to be
  commonplace, not the rare discriminating property the narrow 4-analog comparison made it look.
  Neither case-study finding is wrong -- March's dipole and trough genuinely are more persistent
  and better-timed than its matched analogs' -- but neither generalizes into a validated
  population-level predictor of *which* episodes run long, the same gap this thread has now found
  between a clean small-n contrast and a population-scale test on four separate occasions.

**Bottom line on the mechanism thread overall, as of 2026-11-26.** No single explanation for
*why* March 2026's circulation specifically turned into a 19-day record -- as opposed to merely
describing how it differed day by day -- has been fully confirmed, and the one lead that briefly
appeared to clear population-level statistical power across both variables no longer does.
**[Fixed 2026-11-26]** `CA_ridging_persistence_dt_pressure_early_slope.ipynb`'s headline
rho=-0.6-for-both-Z500-and-T700, Bonferroni-robust result was traced to a window-contamination
bug (the fitted window reached past short events' own end into their post-episode relaxation) and
does not survive correction: rho=-0.18 (Z500, p=0.221, no longer significant) and rho=-0.35 (T700,
p=0.017, nominal only). A real, T700-specific relationship remains and even strengthens to
Bonferroni-robust at longer (8-10 day) windows, but it no longer describes *both* variables, and
the predictor's generalization claim is accordingly much weaker than reported as recently as
2026-11-25. March's own early trajectory is still a 36-year record on the narrow (days 3-6)
version of this measure (0th percentile, most-deepening) -- that specific, paired
March-vs-Late-Feb contrast is unaffected by the fix and remains real -- but the population-level
claim that this generalizes robustly to the full record, for both Z500 and T700, does not hold up.
What was true as of 2026-11-25 -- that this predictor "describes *what* was different, robustly" --
should now be read as "describes what was different for T700, at an 8-10 day window, not yet
established for Z500." It does not yet explain *why* the tropopause kept deepening for March and
not for Late Feb, which sat in the identical persistent background regime -- that remains open,
and is now on a narrower evidentiary base than previously stated.
**[Added 2026-11-26] One specific candidate answer -- upstream wave reinforcement -- has since
been tested and refuted for this exact pair.** `CA_ridging_persistence_dt_pressure_mechanism.ipynb`
found March's and Late Feb's upstream propagation speed during the fork window (days 3-9) to be
**identical** (+3.0 m/s, both at the 36th percentile of the historical distribution) -- whatever
let March's tropopause keep deepening while Late Feb's relaxed, it was not a difference in whether
the upstream pattern was being actively re-fed versus simply passing through. A weak,
non-Bonferroni-robust population-wide hint survives as a loose thread, but specifically fails to
distinguish the one pair that motivated the test -- **[Fixed 2026-11-26]** slower propagation
associating with *longer duration* (rho=-0.31/-0.36, nominal, unaffected by the predictor fix
below) is the part of this hint that holds up; the companion claim that it also associates with
more DT-pressure *deepening* specifically (originally rho=0.31-0.36 for that half of the tests too)
weakened to rho=0.18-0.19 and is no longer even nominally significant once
`dt_press_early_slope`'s window-contamination bug was corrected (see that notebook's entry above).
Beyond
this lead, what can be stated with confidence: the episode
is **not** associated with a particularly strong atmospheric river (IVT magnitude null on every
test in `CA_ridging_persistence_ivt_seasonality.ipynb`/`CA_ridging_persistence_ivt_pathway_timing.ipynb`,
box-robust; March's own onset IVT sits at the 74th-77th percentile, unremarkable and less extreme
than WY2026's own weaker January episode), and **not** associated with an anomalously *fast*
upstream jet (domain-mean 300 hPa jet speed at the 31st percentile in
`CA_ridging_persistence_drivers_upstream.ipynb`, the weakest of WY2026's own four episodes --
if anything on the slow side, and opposite the population-level relationship where a *stronger*
jet predicts *longer* persistence).

**This should not be read as "no anomalous upstream jet" without qualification, however: jet
*structure* is the single most extreme diagnostic found anywhere in this thread, now with a
confirmed, if unwelcome, population-level relationship attached.**
`CA_ridging_persistence_quasi_resonance.ipynb` Section 7's genuine full-circle (box-free) test
finds the double-core (waveguide) ratio predicts duration *backwards* -- more double-jet
structure means *shorter* persistence -- and this clears a Bonferroni bar (Z500 rho=-0.39,
p=0.0063; T700 rho=-0.33, p=0.022). March's own double-jet signature is genuinely elevated but,
on this true full-circle basis, an unremarkable 77th percentile, not the regional proxy's earlier
(now superseded) record-setting 100th. So jet structure remains the most extreme single
diagnostic in this thread, but it is not a case FOR quasi-resonant amplification explaining
March's persistence -- it now argues against the mechanism, not for it. See the notebook's own
entry above and Section 7 conclusion for the full comparison.

**A second externally-proposed hypothesis -- that the upstream trough's unusually deep
equatorward reach, not moisture transport, is what made March's ridge so intense and warm --
was also tested at full-record power and also did not find support.**
`CA_ridging_persistence_trough_latitude.ipynb` is a genuinely independent diagnostic (its
equatorward-extent metric is essentially uncorrelated with the already-established "troughy
NW Pacific" predictor cluster, rho=0.07/0.20 post-**[Fixed 2026-11-26]**), but none of 4
pre-registered tests against the
48-event record clears a Bonferroni bar, and the one nominally-closest-to-significant result points the wrong
direction (a trough staying *more* confined to midlatitudes associates with slightly *higher*,
not lower, intensity). **March 2026's own status on this measure is now genuinely unresolved,
not "not a standout"**: a boundary-artifact fix revealed March's own value flips between the
most extreme possible reading and one of the least extreme, depending on an unrelated
trough-finding band choice (see that notebook's entry above for the full account) -- a coin
flip, not a settled description either way. **[Extended 2026-12-01]** The suspicion that this
null was an artifact of the domain's 15N southern edge (23% of events right-censored) has been
tested directly, not just flagged: a lean Z300-only fetch pushed the floor to -5N, the
floor-hit rate dropped to 17%, and all four correlations moved only slightly -- the null holds.
The one thing this extension changes is March's own southern-trough reading, which is no longer
floor-capped and now resolves to 7.8-13.2N, in the same range as this project's independently-
computed deep-tropical back-trajectory minimum (13.5-20.3N) -- real, but still contingent on
which of March's two competing troughs (see the coin-flip above) is the physically correct one.
**[Extended 2026-12-01, Section 12] The coin flip itself has since been resolved
algorithmically across the full record (three tiebreaker rules tested, not one judgment call)
-- it does not rescue the hypothesis either: the population-level null survives under two of
three rules, and the rule that comes closest to significance (`band_nearest`, Z500 peak
intensity, p=0.0100-0.0123) points the wrong direction, the same one found throughout this
thread.** March 2026's own individual status remains a three-way disagreement depending on
which rule is used, but, per Section 12.2, widening the candidate search to the full -5N
domain brings all 5 trough-finding bands into agreement on the deep-tropical reading under the
most literal ("most equatorward") rule -- so the disagreement is about which rule to trust, not
about unresolved data.
**[Extended 2026-12-01, Sections 12.3-12.4] The "p=0.0123" default-band crossing above was
re-checked at population scale, not just spot-checked on March, and does not survive: once the
same candidate-search widening is applied to all 95 events, `band_nearest`'s default-band Z500
result drops to p=0.0444, and `most_equatorward`'s apparent cross-band stability turns out to
have been a search-window artifact too (its sign is no longer stable across bands). Direction is
unchanged (still wrong-way where anything survives); the honest summary is "the null gets
cleaner," not "unaffected as claimed."** **[Extended 2026-12-01, fresh-eyes review, Sections
12.5-13] Two more issues checked directly: a dedup under-merging bug in the Section 12 candidate
finder (fixed, affected only 4/95 events, changed no correlation by more than 0.005), and
whether Z300's unremoved secular trend (unlike the already-detrended outcomes) confounds this
notebook's sign-sensitive result (checked via a year-partial-correlation -- it does not, no
correlation moves by more than 0.04). A separate bootstrap-CI reproducibility issue (a shared
stateful RNG made reported confidence intervals depend on unrelated earlier cells, not just the
data) was also fixed; it never affected any rho, p-value, or significance call.**
This closes out one more candidate explanation for the *intensity/duration* half of the
question, while leaving March's individual case on this specific diagnostic more uncertain than
previously stated. The hypothesis's more specific claim -- that the same equatorward reach explains the
extreme potential temperature found on the dynamic tropopause -- has since been tested directly
at full-record power too (`CA_ridging_persistence_dt_theta.ipynb`, after extending the PV/theta
fetch to 1990-2026) and is **also** not supported: trough reach does not predict DT-theta
extremity (4 tests, all null, p=0.13-0.78) and DT-theta extremity does not predict ridge
duration/intensity either (4 tests, all null, p=0.25-0.96).

**That said, March 2026's own DT-theta value deserves its own headline: it is an outright
36-year record, and in relative terms the single most anomalous diagnostic in this entire
mechanism thread.** `peak_dt_theta_sanom` = 5.31 vs. a 1990-2025 historical max of 4.53 -- a
bigger margin, in standardized-anomaly units, than either of Z500's or T700's own records beat
their predecessors by. March is also the clear standout among its own four WY2026 episodes on
this measure (unlike on equatorward trough reach, where it was only moderately elevated,
60th percentile). This makes DT-theta extremity a **third** diagnostic, alongside jet-waveguide
structure and gap-trough depth, where March's own case is a genuine, measured extreme without
a confirmed population-level relationship explaining *why*. **[Added 2026-11-25] A fourth now
joins this list:** `CA_ridging_persistence_dt_pressure_evolution.ipynb` finds March's own
`peak_dt_press_block` (the CA-box event's most-blocked dynamic-tropopause-pressure value, the
textbook PV-based blocking diagnostic -- a sustained drop in DT pressure -- as opposed to
DT-theta's warmth-on-the-DT reading) sits at the **0th percentile** of the 1990-2025 record, the
single most blocked tropopause-height event in 36 years. Unlike the other three, this one comes
with a real, dated case-study story attached: the notebook traces a persistent NW-Pacific
blocked regime back to roughly Feb 5-10, 2026 -- five weeks before March's onset, encompassing
the Late Feb episode itself as one phase of the same regime rather than a fresh, independent
trigger -- the most specific version yet of the gap-reset family of leads (see the paragraph
below). The compound-conjunction test above was run on the original three diagnostics only and
has not been re-run with this fourth one added. **[Added 2026-11-25] DT-theta's own 5.31 record,
now precisely dated:** `CA_ridging_persistence_dt_theta_decomposition.ipynb` decomposes that
scalar temporally and spatially and finds it occurs on **March 24** -- day 13 of 19, five days
*after* both Z500's and T700's own peak-intensity day (March 19) -- a sharp, single-day pulse
superimposed on an already-mature, slightly-declining ridge, not a precursor and not simply
co-evolving with Z500/T700 (DT-theta was only modestly elevated, 0.7-1.6 sigma, in the five days
before onset). Spatially it corresponds to a genuine but short-lived poleward warm-air intrusion
-- the domain-wide theta-on-DT maximum, normally 2,000-9,000 km from California in the deep
subtropics, swings to within 200-635 km of the CA box on exactly March 21 and 24, visible as a
narrow filamentary tongue of >370K air on the March 24 map that is absent on the onset,
pre-onset, and episode-end maps. Since it arrives after both onset and peak intensity, this
diagnostic's record value cannot itself be what started or intensified the ridge -- it is a
striking, independently-confirmed, precisely-dated instance of deep-tropical-air intrusion, not
evidence that an anomalously warm airmass sat over California for the episode's duration.

**A natural next question -- since no single diagnostic explains March, does a *compound* of
several explain it instead? -- was tested directly, not just narrated, and it does not hold
up either.** `CA_ridging_persistence_compound_conjunction.ipynb` checked whether jet-waveguide
structure, gap-trough depth, and DT-theta extremity (the three diagnostics above where March is
individually extreme) were simultaneously elevated more often, or more consequentially, than
chance alone would produce. The three are confirmed mutually independent (pairwise
|rho|=0.06-0.19, p>0.2 throughout) -- a real prerequisite that holds -- but joint elevation is
**not rare**: observed historical counts of simultaneous top-quartile elevation match what
independence alone predicts almost exactly (e.g. 3 observed vs. 2.95 expected for Z500,
permutation p=0.62), and an ordinal "how many are elevated at once" stacking score is, if
anything, **negatively** associated with episode duration population-wide (Z500 rho=-0.32,
p=0.027 -- the opposite of the compound-event prediction, though the top-score bin is thin,
n=1-3, so this is better read as "no evidence stacking helps" than "stacking hurts"). WY2026's
own four episodes do form a clean stacking-score staircase (Jan 0/2, Late Jan/Feb 1/3, Late Feb
2/3, March 3/3 -- the only 3/3 case anywhere in or out of the fit record), but the first three
episodes' durations run opposite their scores, matching the population's wrong-signed result,
and n=4 cannot separate "the conjunction caused the persistence" from "an extreme episode
mechanically posts extreme values on several unrelated diagnostics at once." **Net: these three
diagnostics should continue to be treated as three separate, individually-unconfirmed facts
about March 2026, not components of one validated compounding mechanism** -- the one hypothesis
in this thread that required a formal test, rather than noticing a pattern across notebooks, to
correctly rule out.

**[Added 2026-11-26] The one claim in this entire thread that a genuine Lagrangian calculation,
not a Eulerian proxy, could test directly -- "deep tropical air" -- is now confirmed, though the
diabatic-heating half of the same claim is only partially supported.**
`CA_ridging_persistence_back_trajectory.ipynb` ran six real kinematic back-trajectories (RK4,
hourly ERA5 U/V/omega/T/Q, a new fetch at a resolution no prior notebook in this project used)
seeded at the CA ridge box across the episode's onset/mid/late stages and two levels. All six
reach a genuinely ITCZ-adjacent minimum latitude (13.5-20.3N), cleanly confirming Davis's literal
claim where every earlier proxy (equatorward trough reach, DT-theta, Kona-low MSL) could only
gesture at it indirectly. The companion diabatic-heating/warm-conveyor-belt claim is real but not
uniform: only the two 500 hPa seeds from the episode's middle/late stage show the textbook
signature (theta rising 4-14 K as specific humidity collapses by 4.4-7.0 g/kg); the 700 hPa seeds
and both onset-time seeds show the opposite (theta falling, humidity flat-to-rising) -- ordinary
moist advection, not a precipitating ascent. Net: the air really does come from the deep tropics,
as claimed, but roughly two-thirds of the inflow tested (including all of it at onset) shows no
latent-heating signature, so this refines rather than rescues the Kona-low/subsidence mechanism
`CA_ridging_persistence_kona_low_subsidence.ipynb` already found unsupported.

**[Added 2026-12-01] The diabatic-heating/WCB half of that claim has since been tested for
generality, not just existence, and holds up.** `CA_ridging_persistence_analog_trajectory_ensemble.ipynb`
pre-registered 5 independent historical analogs (one per decade, 1990s-2020s, plus one
same-calendar-month March case) and ran the same validated 400 hPa dense-ensemble design (the
level `400_600hpa_dense_ensemble.ipynb` found the signal concentrates at) against each. Every
analog differs significantly from March (p=0.0000-0.0009); none differ from Late Feb
(p=0.08-0.82) -- including two analogs nearly as strong as March on raw intensity/duration terms.
A dose-response regression across all 7 episodes (5 analogs + March + Late Feb) found no
relationship between ridge strength and diabatic warming among the 6 non-March cases at all
(r=-0.06, p=0.91) -- March is a +17.6K outlier relative to a flat line, not the strong tail of a
general pattern. **[Corrected 2026-12-01, that notebook's Section 10]** a duration-truncation
confound (trajectory completion varies widely across episodes, and accumulated warming is
mechanically time-limited for early-exiting seeds) is real for 2 of the 5 analogs
(1995-02-18, 2016-02-06 -- both lose significance against March once restricted to
comparably-exposed trajectories) but not for the other 3 (2009-01-10, 2004-03-14, 2020-04-22,
already well-exposed or unaffected), which alone remain sufficient to support the finding; the
dose-response sign flips from nominally wrong to nominally right once duration-restricted
(still not significant), so "flat and wrong-signed" should be read as "noisy, not reliably
signed either way" -- March's outlier status itself is unaffected (residual +14-18K either way).
**[Corrected 2026-12-01, Sections 11.4-11.6]** 1995-02-18's status turns out to be genuinely
method-dependent (a full-sample rate-normalized re-test disagrees with the restricted-sample
result above), reported as unresolved rather than forced; the Bonferroni p-values assume
independent seeds, which a 5x5 spatial grid is not, so the magnitude gap should be trusted more
than the exact p-values; and fixing a latent integrator bug (a missing time-bound check) proved
harmless for March and all 5 analogs but not for Late Feb (17 of 25 seeds affected, mean dtheta
2.00K -> 1.31K) -- flagging the same likely issue in `march_vs_latefeb_trajectory_ensemble.ipynb`,
`500hpa_dense_ensemble.ipynb`, and `400_600hpa_dense_ensemble.ipynb`'s own Late Feb numbers for a
cross-notebook check not yet done. **[Added 2026-12-01]** A direct test of the hypothesis's own
most literal claim -- does deep-tropical trajectory origin itself generalize, separate from the
diabatic-warming question -- finds the same answer: it doesn't either. Four of five analogs
never approach the deep tropics; 2004-03-14 does (nearly matching March's reach) while still
showing no diabatic warming, reproducing in a second independent episode the dissociation
between tropical origin and diabatic transformation that Late Feb first demonstrated.
This is the first finding in this entire thread's trajectory sub-line tested
against independent history rather than the single same-winter March-vs-Late-Feb pair, and it
confirms rather than weakens the earlier result: the pathway is real, confined to 400 hPa (not a
broad multi-level signature, consistent across all 7 episodes tested), and specific to March
2026, not a generic feature of strong Pacific ridges that a same-winter comparison alone could
have overstated or understated either way.

**[Added 2026-12-01] The literal mechanism Davis proposed for *why* DT-theta goes extreme --
PV erosion during ascent -- was then tested for generality too, and complicates rather than
confirms the clean picture above.** `CA_ridging_persistence_pv_erosion_generality.ipynb` reused
the identical validated design (same 25-seed ensembles, same corrected integrator) plus a new
full-column PV fetch for March/Late Feb's own window, validated by reproducing
`trajectory_pv_destruction.ipynb`'s published baseline exactly (22/25, 88%, mean=-0.186 PVU)
before testing anything new. Result: **total PV erosion is not March-specific** -- no analog
differs significantly from March, and two (1995-02-18, 2020-04-22) destroy numerically *more*
PV in total; the dose-response fit is flat with no outlier (residual -0.10 PVU, nothing like
theta/q's +17.6K). Only the *rate* of erosion partially distinguishes March, grouping it with 2
of 5 analogs (fast, short-window erosion) against the other 3 (slow, long-window). Read across
all three now-tested axes together -- deep-tropical origin: not March-specific; diabatic
warming magnitude: March-specific; PV-erosion total: not March-specific; PV-erosion rate:
partially March-specific -- reaching the tropics and eroding PV along the way both look like
routine parts of ridge-building WCB-type outflow generally; what singles out March is the
magnitude of warming and the speed of the accompanying erosion, not either process's mere
presence. This means the hypothesis's proposed causal chain (deep-tropical connection -> PV
erosion -> extreme DT-theta) is not supported as stated -- the erosion *mechanism* itself isn't
unusually large for March among comparably strong historical ridges, only unusually fast, and
*why* speed rather than magnitude would matter for DT-theta specifically is a genuinely open
mechanistic question, not yet answered by any notebook in this thread. Late Feb, not March, is
the actual outlier on raw PV erosion (36% destroyed, essentially zero net) -- coherent with,
not contradicting, its already-established near-absent diabatic-warming signature.
**[Added 2026-12-01]** That open question has a provisional answer now: `pv_erosion_generality.ipynb`'s
own Section 9 joined all three diagnostics (400 hPa warming, PV-erosion total, PV-erosion rate)
against each episode's own *realized* DT-theta (the project's actual validated diagnostic, not a
proxy) across all 7 episodes. Warming, not erosion speed, is the better predictor -- a fit
through the other 6 episodes' warming predicts March's DT-theta almost exactly (residual -0.12);
the same fit using PV erosion leaves a 25-33x larger residual. Suggestive, not significant at
n=7, but it redirects the open mechanistic question from "why does PV erode fast in March" to
"why does March warm so much more" -- the latter already this thread's most hardened result. One
unresolved anomaly: 2016-02-06 has the second-highest DT-theta of all seven episodes despite
unremarkable warming/erosion at 400 hPa, a loose thread for a future notebook testing other
levels.

**[Added 2026-12-02] That n=7 foundation has since been stress-tested with a cheap,
population-scale Eulerian proxy (`eulerian_warming_proxy_validation.ipynb`), validated against
the 7 known trajectory-truth values first, not assumed.** A 20-combination source-box/lag sweep
came out mostly positive (suggestive -- several cells moderately-to-strongly correlated with
the true trajectory `dtheta`) but none individually Bonferroni-robust for that many comparisons,
and an arrival-only baseline with no upstream differencing at all scored nearly as well. One
design, committed to before seeing the population result, was then tested against the full
48-event 1990-2025 record. **It does not corroborate the link**: duration and peak-intensity
correlations are both null, and the one that matters -- realized DT-theta -- is nominally
wrong-signed (rho=-0.125, p=0.40). This does not overturn the trajectory-based result above (that
still stands on its own terms), but it confirms a cheap Eulerian stand-in cannot rescue its weak
statistical foundation -- the same "encouraging at small n, gone at real power" pattern this
project has hit with every other Eulerian proxy it has tried. Genuine population-scale
confirmation of the warming-DT-theta link still requires extending the real trajectory fetch to
more historical events, not a proxy.

**[Added 2026-12-02] One more piece of the proposed mechanism was tested for generality before
closing this thread out: does March's *structurally consistent* warming (broadly distributed,
tightly timed, 100% ascent-coincident -- `400hpa_warming_decomposition.ipynb`'s finding, so far
only a single case pair) generalize the way magnitude itself did?**
`400hpa_warming_decomposition_generality.ipynb` extends the identical per-step decomposition to
the same 5 analogs. **March is the only episode extreme on all three consistency axes at once**
(frac_warm=1.00, ascent-coincidence=1.00, tightest timing) -- no analog or Late Feb matches that
combination. **But no single consistency metric, tested alone, predicts warming magnitude or
ridge strength across the other 6 episodes** (all non-significant, n=7), with clean
counter-examples on both sides (2009-01-10: near-March-tight timing while net-cooling;
2004-03-14: the tightest ascent-attribution of any episode while being the most negative-dtheta
case). Consistency and magnitude are related but separable, the same shape found everywhere else
in this sub-thread -- this sharpens, but does not resolve, the still-open question of why March's
inflow warmed so much.

**[Added 2026-12-02] One more check, deliberately different in kind from everything above: not
another correlation across cases, but a direct test of causal/dynamical plausibility within each
case.** Every test to this point asks whether some variable *correlates* with warming or ridge
strength; none asks whether the observed warming is even large enough, by basic hydrostatic
dynamics, to produce the observed height anomaly at all.
`hypsometric_sufficiency_check.ipynb` answers that directly: holding the 1000 hPa lower boundary
fixed within each episode, the hypsometric equation turns the observed column temperature change
between a pre-ridge baseline and the date of peak Z500 into a deduced prediction of how much Z500
should rise, compared against how much it actually did. **The warming is dynamically sufficient
for essentially every episode (order-1 thermal/actual ratios, swept across 3 baseline dates x 2
layer choices) -- but that sufficiency is not itself March-specific.** March's ratio (1.42 at the
primary design, mean 0.96 across the full sweep) sits in the middle of the 7-episode
distribution, not at an extreme. The one robust, repeated outlier is 2004-03-14, low under every
one of the 6 sweep combinations -- **[Corrected, fresh-eyes review]** a peak-date search-window
clipping fix sharpened this from "low" (mean 0.41) to unambiguously so (mean 0.15, range
0.01-0.24, no other episode's mean below 0.6) and surfaced 2020-04-22 as a new high point
(mean 1.19, was 0.70) -- independently corroborating, via a completely different (Eulerian
hypsometric, not Lagrangian trajectory) method, that notebook's and
`pv_erosion_generality.ipynb`'s own finding that 2004-03-14 has the most robustly negative 400 hPa
diabatic warming of the 7 episodes. Confirms ordinary warm-core dynamics operate as expected for
March (a reassuring physical-consistency result) without revealing a new, qualitatively different
dynamical balance that sets March apart from its analogs.

**With this, every cheap avenue into "does the deep-tropical connection explain March's ridge
intensity/warmth and its extreme DT-theta" has now been tried, and all four converge on the same
answer.** Trajectory-based generality testing (deep-tropical origin, PV-erosion magnitude/rate,
400 hPa warming magnitude and now its consistency), a from-scratch population-scale Eulerian
proxy, the structural decomposition, and now a direct hypsometric dynamical-sufficiency check all
independently land on: **reaching the deep tropics is routine, not discriminating; what is
genuinely March-specific is the magnitude (and structural consistency) of its 400 hPa diabatic
warming -- and neither the mechanistic reason for that warming, nor its statistical link to
DT-theta extremity, nor its dynamical balance relative to history, has survived contact with real
population power or independent corroboration.** The externally-proposed hypothesis as
originally stated (deep-tropical connection -> ridge intensity/warmth -> extreme DT-theta) is
therefore **not supported**: the first link (tropical connection -> intensity/warmth) is
specifically falsified by the population-level `trough_latitude.ipynb` test and the analog
generality tests; the second link (warming -> DT-theta) remains a real but statistically
unconfirmed, n=7 correlation that a dedicated population-scale check failed to corroborate; and
the warming's own dynamical sufficiency, while real, is a generic feature of these ridges, not a
March-specific one. **Closing this thread to further cheap investigation**: four independent
methods -- three correlational, one deductive -- hitting the same wall is a signal about the
underlying epistemic ceiling, not about any one method's design. The only remaining lever that
could change this status is the expensive one flagged repeatedly now (extending the real
trajectory/PV fetch to enough additional historical events for genuine population power on the
warming-DT-theta link specifically) -- not a fifth proxy or structural re-test. The one specific,
still-open, and comparatively cheap loose thread left in this area is 2016-02-06's own anomaly
(near-March DT-theta despite unremarkable 400 hPa warming/erosion), flagged repeatedly above but
not yet tested at other vertical levels.

**Practical implication for how this project's findings should be stated externally:** "no
anomalously strong AR, no anomalously fast upstream jet, no population-level support for the
trough-equatorward-reach-to-DT-theta hypothesis, no evidence that March's extreme diagnostics
compounded each other's effect, no support for either an inter-episode (Sierra-snowpack-
priming) or within-episode (direct ERA5 surface-flux) land-atmosphere feedback, no support
for a stratosphere-troposphere coupling / polar-vortex-state explanation, and no support for
an MJO-phase or inactive-MJO explanation (March's own pre-onset MJO was active, not inactive,
directly contradicting rather than merely failing to confirm that specific claim)" are all
accurate and well-supported; "the ridge's inflow shows no sign of deep-tropical air" would now be
actively wrong -- a direct back-trajectory calculation confirms it, even though the
latent-heating/WCB half of that same claim only holds for part of the inflow, not all of it; "no highly anomalous upstream jet" and "no extreme dynamic-tropopause
signature," both unqualified, are not -- jet *structure*, DT-*theta*, and now DT-*pressure*
(tropopause-height-based blocking) are the most anomalous single diagnostics in the entire
mechanism thread, each a record in its own right
(though jet structure's own population-level relationship is now a confirmed, Bonferroni-robust
*backwards* one as of the 2026-11-25 full-circle re-test, not an open lead -- see that notebook's
entry above), neither shown to interact with the other or with gap-trough depth. The strongest
open lead for explaining March specifically remains
`CA_ridging_persistence_gap_trough_depth.ipynb`'s record-shallow preceding trough (the one
mechanism where March's own case confirms, not contradicts, a population relationship, though
n=19 and doesn't survive Bonferroni). **[Revised 2026-11-26] `CA_ridging_persistence_season_hovmoller.ipynb`
no longer counts as independent kinematic corroboration of this lead.** It originally found all
three of WY2026's gaps propagating slower than the historical norm (12th-24th percentile), with
slower gap phase speed population-wide associated with longer following episodes (rho=-0.47,
p=0.057, n=17) -- but a circular-shift permutation null (Section 5c, reusing
`CA_2026_dynamic_tropopause_diagnosis.ipynb`'s own method) found **0 of the 17 fit-period gaps
individually clear their own null**, meaning this specific population correlation cannot be
confidently distinguished from the phase-speed-scan method's own overfitting on short,
autocorrelated windows. Downgraded from a corroborating lead to a methodological artifact
candidate -- see that notebook's own entry for the full breakdown. **`CA_ridging_persistence_dt_pressure_evolution.ipynb`
sharpens this further with a dated mechanism**: the NW-Pacific upper-tropopause state shifted to
a persistently blocked regime around Feb 5-10, 2026 and never relaxed back through March's
onset -- directly overlapping the Late Feb episode, not a fresh precursor unique to March -- the
most specific case-study picture yet of what "insufficient gap reset" actually looked like, even
though (same caveat as the others) the population-level version of this diagnostic is also only
marginal (p=0.028 for one of 16 tests, not Bonferroni-robust) and the Late Feb episode embedded in
that very same persistent regime still only lasted 7 days, so a persistent background regime is
evidently necessary-sounding but not sufficient to explain March's specific 19-day duration on its
own. **[Added 2026-11-25] `CA_ridging_persistence_late_feb_vs_march.ipynb` takes the direct
next step the "necessary, not sufficient" framing above implies -- a day-by-day paired
comparison of March against Late Feb specifically, rather than against the population or the
full WY2026 set -- and finds the clearest candidate yet for an early, outcome-associated
discriminator.** Both episodes' DT-pressure track together through day 3, then bifurcate: Late
Feb's relaxes sharply (159 to 225 hPa, days 4-6) right as it approaches its own 7-day
termination, while March's keeps deepening over the same days (211 to 147 hPa) -- a genuine
fork, not just a persistent offset (trough-ridge amplitude and Z500/T700 intensity both differ
between the two episodes early on too, but in a fixed, non-diverging way, or even briefly
favoring Late Feb). A historical cross-check sharpens rather than resolves the puzzle further:
8 fit-period episodes with a comparably favorable SST/PDO-proxy background all terminated
within 5-9 days, none anywhere close to 19 -- a favorable background appears to cap typical
duration around a week historically, and the DT-pressure divergence is the one thing found so
far that separates March's early trajectory from both Late Feb and its closest historical
analogs. Explicitly a single paired case study, not yet tested at population power. DT-theta's
record extremity is a real, striking fact about
March but, like March's own record-dry soil moisture during the episode, still lacks any
confirmed population-level relationship to duration -- each still an independent, unconfirmed
lead, not a settled cause, and not (per the
test above) parts of one combined story. The upstream trough's equatorward reach, as
operationalized in this project, can now be set aside entirely as a driver of either CA-box
intensity/duration or DT-theta extremity.

**One more reframing was tested and also did not hold up: is March 2026 the leading edge of a
rising background rate in jet-waveguide structure or gap-trough depth, rather than an isolated
event?** `CA_ridging_persistence_qra_gap_trends.ipynb` fit the same Theil-Sen/OLS annual-trend
machinery already used for Z500/T700/DT-theta/SSRD to both diagnostics' 1990-2025 history.
Neither shows a significant trend -- jet-waveguide ratio is flat (annual-mean Theil-Sen
+0.012/decade, 90% CI [-0.013, +0.040]; top-quartile-day-frequency trend equally flat), and
gap-trough depth is also flat, with both variables' annual-mean trends even tilting (not
significantly) in the *wrong* direction (troughs trending marginally deeper, not shallower, over
time). **2026's jet-waveguide ratio season-mean does exceed the entire 36-year annual-mean
range** (0.676 vs. a 1990-2025 range of 0.309-0.659) -- a real, standalone fact -- but sitting on
top of a flat multi-decadal trend, this reads as a single anomalous year rather than confirmation
of a drifting baseline. March 2026's own antecedent gap being exceptionally shallow (already
reported above) also does not generalize to "2026 was a uniformly shallow-trough season" -- one
of its other two gaps was unusually deep. **Net: no evidence supports reframing March 2026 as
part of a detectable multi-decadal shift in either diagnostic** -- it should continue to be
read as a single extreme event, statistically, not as an early signal of a changing baseline
rate.

## Method A vs. Method C: cross-cutting comparison

Both the atmospheric and snow sides define a headline "Method A" (explicit threshold +
consecutive-day persistence rule) and a "Method C" (smooth first -- a 5-day rolling
mean, or the snow side's already-derived decline metric -- then threshold *that*
series against its own distribution with `min_duration=1`, folding persistence into
the smoothing instead of asserting it separately). Method C's inclusion rule is
structurally looser by construction (a single day where the smoothed series crosses
threshold counts, vs. Method A's requirement that 5 *raw* days each individually
clear it), so "Method C finds more events everywhere" is expected, not itself a
finding -- the real question is whether the extra events are physically meaningful or
just noise, and whether sigma-based ranking still means the same thing once you've
smoothed.

**Atmospheric (Z500/T700): Method C behaves well.** Every Method A event (48/48 Z500,
47/47 T700) has an overlapping Method C episode -- a strict superset, not a different
phenomenon. Method C finds ~2.9x more events (139/137 vs. 48/47) and ~2x more
event-days (17% vs. 8% of the Jan-Apr record). The 5-day-mean distribution is 19-20%
narrower than daily (bootstrap CI excludes zero), consistent with ordinary synoptic
autocorrelation -- nothing pathological. Because Z500/T700 are continuous,
free-running fields with comparable variance all season, **ranking by peak sigma
remains physically meaningful** (subject only to the ordinary winner's-curse caveat of
picking a top-10 from noisy data).

**Snow (Sierra SWE rapid decline): Method C is much messier.** Against a matched
control built on the same raw substrate (Method A', 1-day SWE diff with Method A's
persistence rule), Method C finds ~5x more events (129 vs. 25) -- a bigger inflation
than the atmospheric side's 2.9x -- and only 18% of its episodes have any Method A'
counterpart at all. Containment of the real headline Method A is nearly but not
perfectly complete (57/58, one exception). Critically, **ranking by peak sigma is not
just noisier here, it's actively misleading**: the Sierra network-decline fraction is
a bounded, zero-inflated quantity whose climatological variance is ~8x smaller in
January than April, so a sigma-based "largest events" list ranks modest January blips
above genuinely larger April melt episodes -- the opposite of the atmospheric side's
behavior, and a direct, generalizable consequence of seasonal heteroscedasticity that
a naive port of the Z500/T700 approach would have silently inherited. Use raw
`peak_frac` or an empirical percentile to rank snow-side events, never `peak_sanom`.

**Cross-domain: does Method C's looser heat-wave definition predict snowmelt
better?** Genuinely mixed, not a clean win for Method C. Raw match rate against Sierra
rapid-decline events jumps from 61%/59% (Method A) to 93%/93% (Method C), and a
permutation test confirms this isn't pure base-rate inflation from a denser event
calendar (Method C's excess over its own, higher chance baseline is larger, not
smaller, than Method A's: +62 vs. +47 points). But the properly-controlled
block-level test only marginally favors Method C (p=9.8e-13 vs. 4.1e-12 -- both
overwhelming, practically indistinguishable), and the raw day-level enrichment ratio
actually favors Method A (3.1x vs. 2.7x), since Method C's larger, more inclusive
calendar dilutes that particular contrast. Four different statistics (match rate,
permutation excess, block p-value, enrichment ratio) rank the two methods three
different ways depending on which one is asked -- that is an honest
recall-vs-precision tradeoff to report in full, not an artifact to resolve into one
number.

**Conclusion and recommendation.** Method A remains the primary, headline definition
on both sides: simpler, more interpretable, and -- critically on the snow side --
free of a ranking method that is actively wrong. Method C is a validated robustness
check, not a replacement, and its reliability is asymmetric: trustworthy for both
counting and ranking on the atmospheric side, trustworthy only for counting (never
ranking) on the snow side. The generalizable lesson is about homoscedasticity, not
Method A vs. C specifically -- a standardize-then-smooth-then-rank approach is safe on
a continuous, roughly-constant-variance physical field and dangerous on a bounded,
seasonally heteroscedastic derived quantity; checking whether a new variable's
variance is stable across the season, before porting this kind of method to it, would
catch this class of problem before it requires a dedicated stress-test section to
discover. For the applied question "does a looser atmospheric heat-wave definition
better explain snowmelt," the honest answer is mixed: a win on recall that survives a
permutation-test sanity check, but a wash or a loss on the two statistics that control
for Method C's larger event calendar -- anchor downstream claims on Method A's
cleaner, matched comparison and treat Method C's numbers as corroborating, not
decisive, exactly as `CA_methodA_vs_methodC_match_permutation_test.ipynb` already
frames it.

## Supporting notebooks

- **`plot_ca_box_map.ipynb`** -- map of the California ERA5 analysis box.
- **`snotel_box_stations_distribution.ipynb`** -- spatial/temporal coverage of the
  combined SNOTEL + MSNT + CDEC network, matching exactly what
  `CA_snowmelt_events_detrend_5day.ipynb` analyzes (404 stations, 150 daily-reporting).

## Related literature

Not part of the repo (kept in `~/ERA5/`, referenced for context):

- **`March_2026_Western-US-Heat Wave.pdf`** (Chris Davis, UMass Amherst/NCAR/Paros
  Center, June 2026) -- "The Anti-AR of March 2026," a dynamic-tropopause/PV analysis
  of the same record event this project's 2026 out-of-sample test independently
  flagged. Source of the upstream-mechanism framing in `CA_2026_dynamic_tropopause_diagnosis.ipynb`
  above: a quasi-persistent Western US block reinforced by impinging eddies, an
  upstream NW Pacific omega block that built an anomalously strong subtropical jet,
  an inactive MJO, and an AR-like moisture stream feeding diabatic heating into the
  ridge from upstream (title's "Anti-AR" paradox: an AR helped build the dry ridge).
- **Guo and He (2026)**, *Environ. Res. Lett.* 21 194013, "Heatwaves drive rapid
  snowmelt and disrupt streamflow in the western United States"
  (`Guo_2026_Environ._Res._Lett._21_194013.pdf`) -- a published, WUS-wide (823 SNOTEL
  stations, 2001-2024) companion study using a local station-temperature-percentile
  heatwave definition rather than this project's synoptic Z500/T700 index. Key
  parallel finding: even though ~98% of local heatwave periods show accelerated
  snowmelt, only 55% of heatwave-impacted watersheds show a detectable streamflow
  response -- the same "near-universal at the proximate step, only moderate one step
  downstream" pattern this project keeps finding. Their spring cold-content mechanism
  is cited in `CA_snowmelt_april_vs_janmar_match_test.ipynb`'s conclusion as a
  candidate explanation for the April match-rate drop.

## Shared library

**`ca_blocking_lib.py`** -- climatology/standardization, detrending (OLS + Theil-Sen),
gap-tolerant event detection, event-overlap pairing, and bootstrap CI helpers used by
every notebook above, so a fix only has to be made once. Has its own lightweight
self-test suite: `python ca_blocking_lib.py`.

## Data pipeline

Fetch scripts write to `DATA_DIR` (`/glade/campaign/mmm/c3we/mingge/ERA5/CA_blocking`,
not in this repo -- see `.gitignore`). Each script has a detailed header comment;
summary:

| Script | Source | Output |
|---|---|---|
| `get_z500_t700_ca.py` | ERA5 pressure levels | `z500_t700_ca_<year>.nc` (Z500, T700) |
| `get_precip_sf_ca.py` | ERA5 surface forecast | `precip_sf_ca_<year>.nc` (TP, SF) |
| `get_snotel_box.py` | NRCS AWDB (SNOTEL) | SWE, Tahoe/Carson/Walker corridor north |
| `get_msnt_box.py` | NRCS AWDB (MSNT) | SWE, southern Sierra (Yosemite-Kern) |
| `get_cdec_box.py` + `qc_cdec_swe.py` | CDEC raw telemetry | SWE, same southern terrain, heuristically QC'd |
| `check_msnt_cdec_overlap.py` | -- | crosswalk: MSNT station -> matching CDEC station |
| `build_combined_sierra_swe.py` | SNTL+MSNT+CDEC | `combined_sierra_stations.csv`, `combined_sierra_swe_wy1990-2026.csv` -- the snow notebooks' actual input |
| `get_station_precip_box.py` | NRCS AWDB + CDEC | station-measured precipitation, for the dry/wet cross-check |
| `get_upstream_pacific.py` | ERA5 pressure levels + surface + vertically-integrated | `upstream_pacific_<year>.nc` (Z300, U300, V300, MSLP, SST, cloud cover, IVT components) over a wide Pacific-North America domain, for the mechanism composite notebook |
| `get_upstream_pv_theta.py` | ERA5 pressure levels | `upstream_pv_theta_<year>.nc` (PV, T, U, V on an 11-level 500-50 hPa bracket), for locating the dynamic tropopause |
| `get_t2m_sierra.py` | ERA5 surface | `t2m_sierra_<year>.nc` (Sierra-box 2m temperature, 1990-2026, **[Extended 2026-12] Jan-May**, grown from Jan-Apr), for the Guo-and-He-style local-heatwave comparison (`CA_t2m_local_heatwave_vs_snowmelt.ipynb`, which still filters to its own Jan-Apr window -- the extension is additive, not disruptive) and the solar-dynamics sweet-spot test below, which now uses the full Jan-May window |
| `get_ssrd_sierra.py` | ERA5 accumulated surface-forecast | `ssrd_sierra_<year>.nc` (Sierra-box daily-total surface solar radiation downwards, 1990-2026, **[Extended 2026-12] Jan-May**, grown from Jan-Apr), for the solar-radiation x dynamics sweet-spot test (`CA_snowmelt_solar_dynamics_sweetspot.ipynb`) |
| `get_mjo_enso_pdo_indices.py` | NOAA PSL (public, no ERA5/station data) | `oni_index.csv`, `pdo_index.csv`, `omi_index.csv` -- ENSO/PDO/MJO background-state indices, for `CA_ridging_persistence_background_state.ipynb` |
| `get_upstream_wavenumber_test.py` | ERA5 pressure levels | `upstream_wavenumber_test_2026.nc` -- single-year size/cost check (Z300/U300/V300, full 0-360E circle) ahead of the full-record fetch below; confirmed the ~15 GB estimate to within 5% (416.8 MB for one year) |
| `get_upstream_wavenumber.py` | ERA5 pressure levels | `upstream_wavenumber_<year>.nc` (Z300, U300, V300 over a full longitude circle, 15-65N), for `CA_ridging_persistence_quasi_resonance.ipynb` Section 7's genuine zonal wavenumber decomposition -- replaces the 140-250E regional-sector proxy used in that notebook's Sections 2-5b |
| `get_land_atm_ca.py` | ERA5 accumulated surface-forecast (SSHF, SLHF) + surface analysis (SWVL1) | `land_atm_ca_<year>.nc` (CA-box daily sensible/latent heat flux and top-layer soil moisture, 1990-2026), for `CA_ridging_persistence_land_atm_flux.ipynb`'s within-episode land-atmosphere feedback test |
| `get_strat_polar.py` | ERA5 pressure levels (10, 50 hPa) | `strat_polar_<year>.nc` (daily U_60N and 60-90N polar-cap Z, Dec(year-1)-Apr(year), 1990-2026), for `CA_ridging_persistence_strat_polar.ipynb`'s stratosphere-troposphere coupling test |

`job_array_get_z500_t700_ca.pbs` / `job_array_get_precip_sf_ca.pbs` run the two ERA5
fetch scripts as PBS job arrays (one task per water year) on Casper.
`job_array_get_upstream_wavenumber.pbs` runs `get_upstream_wavenumber.py` the same way for the
full 1990-2025 record (36 years, ~15 GB total, confirmed on a real run); 2026 was fetched once
separately, predating the array.

**[Fixed 2026-11-27]** A fresh-eyes software-engineering review found all 7 `job_array_get_*.pbs`
scripts relied entirely on Casper's per-core memory default with no explicit `mem=` request --
inconsistent with this project's own documented OOM lesson (`job_execute_notebook.pbs`/
`job_execute_back_trajectory.pbs`'s header comments), which explicitly request memory for exactly
that reason. All 7 now request an explicit, conservative (not empirically re-profiled) memory
amount scaled to their own `ncpus`. The same review found `job_array_get_precip_sf_ca.pbs` and
`job_array_get_z500_t700_ca.pbs` (the two oldest array scripts) activated the shared conda
environment by bare name (`conda activate claude_test`) instead of the full path every other job
script uses -- a real risk of silently resolving a different environment depending on conda's own
search config; both now match the full-path convention. The two notebook-execution job scripts
also now set `TMPDIR` for consistency with every fetch-array script (previously only the fetch
scripts did). None of the array scripts check exit codes across array indices after completion --
`check_array_logs.sh <job_name_prefix> <first_year> <last_year>` (new) greps each expected
per-year log for missing files or common failure signatures (traceback, killed/OOM, an empty-fetch
warning) and reports both separately, a lightweight substitute for manually scanning 36-37 logs by
hand.

## Running the notebooks

Execute with the `my_npl2026a` kernel, e.g.:

```bash
jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.kernel_name=my_npl2026a \
  --ExecutePreprocessor.timeout=1800 \
  <notebook>.ipynb
```

Fetch scripts run in the `claude_test` conda environment (see the `.pbs` files).
`scipy` was added to `claude_test` on 2026-11-04 (`pip install scipy`, matching how
every other package in this env was installed -- its `conda-meta/history` only
records the initial `conda create -n claude_test python=3.12`) so that
`ca_blocking_lib.py`'s built-in self-test suite (`python ca_blocking_lib.py`, which
needs `scipy.stats.linregress`/`theilslopes`) actually runs in the env this file says
to use, instead of silently failing with `ModuleNotFoundError` whenever someone
followed this doc as written.
