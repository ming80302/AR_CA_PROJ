# H2 reply — origin latitude / initial moist static energy

**Reviewer comment.** *"I understand the issue with sea surface temperature. I do think the origin
latitude may make a difference just because the initial moist static energy is higher at lower
latitudes on average, even if the parcel does not originate in the boundary layer."*

**Short answer.** The premise is correct and we credit it. But origin moist static energy (MSE)
sets only a loose ceiling that leaks en route, so it does not set ridge warmth — and the decisive
test uses a directly-saved origin quantity (no reconstruction) plus a literal
MSE = cₚT + gz + L_vq computation for the 2026 decider (closing the "you tested θₑ, not MSE" gap).

---

## 1. Premise granted — low-latitude inflow does carry higher MSE, even aloft

Origins sit at a median **~734 hPa** (span 217–983 hPa), i.e. mostly **free troposphere**, so the
reviewer's "even if not a boundary-layer origin" caveat is exactly the regime we sample — and the
premise holds there:

- ρ(origin latitude, origin θₑ) = **−0.45** (p=0.001, n=48); −0.35 on the greatest-ascent subset.

θₑ is the moist-entropy analog of MSE and, unlike SST, is defined for free-tropospheric origins.
**(Fig 1a.)**

## 2. The consequence does not follow — and the key test needs no reconstruction

- **Reconstruction-free null.** Directly-saved origin latitude vs an *independent* Eulerian
  ridge-strength metric (`peak_sanom`, a standardized gridded Z/T anomaly sharing no term with the
  parcels): ρ = **+0.06 (p=0.70)**. Origin θₑ → peak_sanom +0.14 (n.s.); → duration −0.16 (n.s.).
  A directly-measured origin quantity does not predict ridge strength, so the null is not a
  θₑ-reconstruction artifact.
- **Why the premise doesn't propagate — the ceiling leaks.** ρ(origin θₑ, Δθₑ en route) =
  **−0.70**: high-θₑ origins *lose* moist entropy en route (radiative cooling, mixing, rainout);
  low-θₑ origins gain it. A **24 K** origin spread collapses to a **12 K** ridge spread. **(Fig 1b.)**

![Fig 1 — n=48 population. (a) Premise holds: lower origin latitude carries higher origin θₑ (ρ=−0.45). (b) Ceiling leaks: high-θₑ origins lose moist entropy en route (ρ=−0.70); March gains, Late Feb loses.](../origin_thetae_clean_test_n48.png)

***Fig 1.*** *n=48 population. (a) Premise holds — lower origin latitude carries higher origin θₑ (ρ=−0.45). (b) Ceiling leaks — origin θₑ is strongly compensated en route (ρ=−0.70); March gains moist entropy, Late Feb loses it.*

## 3. The decider — now in *literal* MSE, not a proxy

March 2026 (record ridge) vs the Late Feb 2026 non-event, per back-trajectory, with gz from exact
hydrostatic integration along each parcel's own pressure path (anchored to the common 400-hPa
arrival). **(Fig 2.)**

| | origin MSE | ridge warmth cₚT₄₀₀ | ΔMSE en route | origin latent (of MSE) |
|---|---|---|---|---|
| **March** (warm ridge) | **249.7** | **253.1** | **+5.6** (gains) | 6.9 (2.8 %) |
| **Late Feb** (free-trop, drier) | **257.2** | 250.6 | −4.8 (loses) | 1.2 (0.5 %) |

kJ/kg; medians over 25 seeds each; Mann–Whitney p ≤ 0.004 for all three contrasts.

![Fig 2 — 2026 literal-MSE decider. (a) The higher-MSE origin (Late Feb) builds the cooler ridge. (b) MSE is not conserved: March gains, Late Feb (free-trop, high-MSE) loses.](../mse_origin_2026_decider.png)

***Fig 2.*** *2026 literal-MSE decider (per seed; stars = medians). (a) The reviewer's chain breaks — the higher-MSE origin (Late Feb) builds the cooler ridge. (b) The ceiling leaks — MSE is not conserved: March gains energy en route, the free-tropospheric high-MSE Late Feb origin loses it.*

- The **higher-MSE origin (Late Feb) built the cooler ridge.** The gz term *widens* Late Feb's
  origin-MSE lead — it starts near ridge level (443 hPa), warm and high — yet that dry static
  energy never converts to ridge temperature (no descent); it radiatively cools.
- March reached record warmth from an **unexceptional origin** by **gaining** energy on moist
  ascent. So the discriminator is the **sign of the energy change on ascent**, not the origin
  reservoir — consistent with every other strand of H2.

This closes the one honest caveat from the earlier round: we no longer rely on θₑ as an MSE proxy
for the decider; the literal cₚT + gz + L_vq calculation gives the same verdict, more sharply
(the gz term, if anything, strengthens it). A full 48-episode literal-MSE re-integration would be
confirmatory only — MSE shares θₑ's non-conservation under radiation/rainout and cannot restore a
conservation the atmosphere does not have.

---

**Bottom line.** Premise granted (and better-posed than the SST version); but origin MSE is a
leaky ceiling, not a setter of ridge warmth. March 2026's record ridge came from a median-energy
origin via ascent, not from an energy-rich low-latitude source.

**Figures / code.**
- Fig 1 — `research_review/origin_thetae_clean_test_n48.png` (n=48: 1a premise −0.45; 1b ceiling leak −0.70). Script `scripts/origin_thetae_clean_test.py`.
- Fig 2 — `research_review/mse_origin_2026_decider.png` (2026 literal-MSE decider). Script `scripts/mse_origin_2026_decider.py`; per-seed data `research_review/mse_origin_2026_decider_perseed.csv`.
