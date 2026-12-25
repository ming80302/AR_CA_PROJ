# Reply — "report the *peak* 24-h diabatic heating, not the net path-integral"

**Thread:** Hypothesis 2 (March 2026 trough–ridge / deep-tropical inflow)
**Test:** `scripts/peak_24h_thetae_n48.py` — 48 historical ridge episodes + the 2026 pair,
same 400-hPa / 25-seed / RK4 integrator as the phase-decomposition work; θ_e primary;
dry-kinematic noise-floor null. Net θ_e reproduces the cached split to <10⁻³ K.
Data: `research_review/peak24h_thetae_n48_episode.csv`.

---

We implemented the suggestion literally and it is a good test. **Your premise is correct —
and that is exactly why the peak metric cannot do the work you hoped.**

**1. Every ridge heats somewhere (premise confirmed).** 47 of 48 episodes show a positive
peak-24h θ_e pulse (median 90 % of seeds positive). The net-negative values that prompted
the comment are real — 46 of 48 episodes are net-negative — because the typical persistent
CA ridge (≥5-day, ≥1σ Z500 anomaly; 1990–2025 catalog, starts spanning Jan–Apr) at 400 hPa
is fed mostly by quasi-horizontal / subsiding upper-tropospheric air (mean ascending
fraction 0.30; only ~34 % of parcels warm-conveyor-belt-like), not boundary-layer moist ascent.

**2. Because heating is universal, net→peak inflates *every* episode and March's rank
*falls*:**

| statistic | March | rank / 49 | strongest historical |
|---|---|---|---|
| **net θ_e** (whole path) | **+7.28 K** | **1** | 2015-02-11 +5.23 |
| peak-24h θ_e (full path, your literal metric) | +7.34 K | 2 | 2015-02-11 **+9.73** |
| peak-24h θ_e (length-matched, final 5 d) | +5.26 K | 7 | 1990-03-19 +15.0 |

![Peak vs net θ_e, 48 historical + 2026](../peak_vs_net_thetae_reviewer.png)

*Panel A* — on the net axis March stands alone to the right (only 2/48 are net-positive);
on the peak axis the whole population lifts above zero and 2015-02-11 overtakes March.
*Panel B* — the length-matched "leaders" that beat March (1990-03-19 +15.0, 2003-01-02 +12.1)
each retain only **n = 3 seeds and are net-cooling paths**: one isolated 24-h spike buried in
a net-negative trajectory — precisely the artifact the net statistic guards against.

**3. The concern cuts both ways.** Net *under*-counts a heating-then-cooling path; peak
*over*-counts a cooling path with a single noisy spike. March is rank-1 on **net** because its
warming is *coherent* — a run of same-signed windows, not one pulse — which is the physically
meaningful property. The peak reframing therefore **relocates** March's distinctiveness
(coherent, collectively-timed warming) rather than amplifying it, independently reinforcing
the outlier-permutation result.

**4. Your proposed mechanism for the negatives does not apply here.** These are *backward*
trajectories seeded at the ridge, so they end at arrival: the net integral is effectively a
*before-entry* quantity and the "radiative cooling *after* reaching the ridge" is not in the
sample. The net-negatives are a **pre-arrival** property (approach-phase subsidence/radiative
cooling), not post-arrival contamination — so swapping to peak is not needed to remove an
in-ridge cooling bias, because there is none to remove. (Testing the in-ridge cooling clause
itself would need *forward* trajectories past day-5 — flagged as the next step.)

**5. Honest caveat.** On dry-kinematic paths a θ_e "pulse" can be cross-gradient interpolation
error. March's per-seed peak clears the noise floor in only **68 %** of seeds (Late Feb 84 %,
2015-02-11 64 %), so the same single-trajectory-method limitation carries through unchanged.

**Optional follow-up.** The most faithful literal reading of "don't let cooling drag it down"
is already the peak-24h metric above. A cooling-blind *cumulative* variant (sum of positive
θ_e legs only) would, by construction, inflate every wiggly path even more and is expected to
discriminate *worse*; we can add it as a one-line confirmatory check if useful, but it does not
change the conclusion.

**Bottom line.** The suggestion is physically reasonable and was tested rigorously. It
**confirms** your premise (all ridges heat) but **demotes** March on the peak metric — which is
itself the finding: March 2026 is exceptional in **coherent net moist-entropy gain**, not in
peak-pulse magnitude. The one robust competitor the peak metric surfaces, 2015-02-11, is the
already-known runner-up from the permutation and ascent-θ_e checks — consistent, not new.
