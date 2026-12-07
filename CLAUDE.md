# CLAUDE.md — West Coast Late-Season Heat Waves, Atmospheric Circulation, and Snowpack Loss

## 1. Project Overview

This project investigates the atmospheric circulation patterns associated with late-cool-season heat waves over the western United States and their relationship to rapid mountain snowpack loss.

The research has connected objectives:

1. Understand how atmospheric circulation systems, including cyclones and atmospheric rivers (ARs) developing in the central Pacific, influence weather and temperature over the West Coast of the United States.
2. Understand how late-winter and spring heat waves affect mountain snowpack, particularly episodes of unusually rapid snow-water-equivalent (SWE) loss and the potential for subsequent snowpack recovery.
3. Find relationship of ridging/blocking and high temperatures of CA and rapid snow decrease or the cause of rapid snow decrease .

The primary datasets are:

- **ERA5:** Atmospheric circulation, temperature, geopotential height, radiation, moisture, precipitation, and other meteorological variables.
- **SNOTEL:** Observed mountain snowpack conditions, particularly SWE and snow depth.

The project should connect large-scale atmospheric circulation to regional heat-wave conditions and then to observed snowpack responses.

The analysis should distinguish between:
- Atmospheric circulation anomalies.
- Actual near-surface warmth and surface energy conditions.
- Observed snowpack depletion.
- The physical mechanisms connecting these quantities.

Do not assume that a particular atmospheric mechanism is responsible for snowmelt simply because it is associated with a strong circulation anomaly.

## 2. Primary Research Questions

### 2.1 Late-season West Coast heat waves

- How frequently do late-cool-season heat waves occur over the West Coast and western United States?
- How do their frequency, duration, intensity, and spatial extent vary from February through April?
- What are their characteristic Z500 and T700 anomaly patterns?
- Are persistent heat waves associated with particular ridge, trough, jet-stream, or cyclone configurations?
- What roles do central Pacific cyclones and ARs play in the development and evolution of these events?

### 2.2 Rapid snowpack loss

- When and where does unusually rapid SWE loss occur at SNOTEL stations?
- How often does rapid snowpack loss coincide with ERA5-defined heat waves?
- Are heat-wave-associated SWE losses larger or more spatially coherent than losses during other periods?
- Does the relationship vary with elevation, geographic region, month, or antecedent snowpack conditions?
- Is snowpack loss occurring later in the season less likely to recover through subsequent snowfall?

### 2.3 Atmospheric mechanisms

- What circulation configurations produce persistent late-season warmth over the western United States?
- How do central Pacific cyclones, ARs, subtropical troughs, and ridges interact?
- Are unusually strong subtropical trough–ridge configurations associated with exceptional downstream ridging and warmth?
- Can trajectories help identify connections between the deep tropics and downstream anticyclones?
- Does a tropical connection influence the strength and thermal characteristics of the ridge independently of moisture transport?

## 3. Working Hypotheses

These are hypotheses to test, not assumptions to impose on the analysis. Preserve contradictory, mixed, and null results.

### Hypothesis 1: A seasonal sweet spot for persistent heat waves and snowmelt

A prolonged March Z500/T700 anomaly may provide a combination of strong dynamical forcing and sufficient duration to warm the snowpack, while increasing incoming solar radiation provides additional energy for melting.

This suggests a possible seasonal sweet spot:

- **February:** Strong atmospheric forcing may occur, but incoming solar radiation is relatively limited.
- **March:** Persistent atmospheric warmth and increasing solar radiation may combine to produce particularly favorable conditions for rapid snowpack melting.
- **April:** Less extreme dynamical forcing may be needed to produce melting because solar radiation and seasonal background temperatures are greater.

This hypothesis does not require anomalous upstream IVT or AR activity. Do not make IVT a necessary condition for identifying or explaining these heat waves.

Investigate:

1. The magnitude and duration of Z500 and T700 anomalies.
2. Near-surface temperature and the duration of above-freezing conditions.
3. Downward shortwave and longwave radiation, cloud cover, and other available surface energy variables.
4. Antecedent SWE and snowpack conditions.
5. The timing and rate of observed SWE depletion.
6. Differences among February, March, and April events.

Important scientific distinction:

Z500 and T700 anomalies characterize the large-scale atmospheric environment. They are not direct measurements of energy available for snowmelt. Evaluate surface temperature and surface energy conditions separately.

Do not assume that March must have the greatest snowmelt simply because it may have the strongest combination of dynamical and radiative conditions. Test the hypothesis against observations.

### Hypothesis 2: An exceptional subtropical trough–ridge configuration in March 2026

The March 2026 event may have been anomalous because of a large-amplitude trough–ridge configuration associated with the subtropical jet.

An important starting point is:

`CA_2026_upstream_mechanism_composite.ipynb`

**[Corrected 2026-12-07, per two independent fresh-eyes reviews]** `CA_2026_upstream_mechanism_composite.ipynb` only composites raw upstream fields (Z300, jet, SST, IVT) for WY2026's four ridging episodes — it does not compute trough latitude or run any trajectory analysis, and its own closing notes say that question needs tools (backward trajectories, PV cross-sections) it does not attempt. The two claims below are tested elsewhere in the project, not in this notebook, and the results are more mixed than "the analysis indicates" implies:

- **Trough latitude:** tested in `CA_ridging_persistence_trough_latitude.ipynb` and its PV-based follow-up. The result is a genuine, unresolved ambiguity — two comparably-deep features at the same longitude (52.5°N under the default method, 21.75°N under an alternate tiebreak) — not a confirmed "south of 20°N" reading.
- **Deep-tropical trajectory origin:** tested in `CA_ridging_persistence_analog_trajectory_ensemble.ipynb`, `..._population_trajectory_ensemble.ipynb`, and `..._back_trajectory.ipynb`. Confirmed true (March's trajectories trace to ~11°N) but **not discriminating**: Late Feb 2026 reaches even deeper (~7.3°N) without producing a ridge or any comparable warming.

The proposed interpretation is that the deep-tropical connection may be related to the unusually strong downstream ridging and its exceptional warmth. This connection does not necessarily imply that moisture transport is the primary reason for the heat wave.

The unusually extreme potential temperature on the dynamic tropopause may also be related to this circulation configuration. This is a physical interpretation to investigate, not an established causal explanation.

Investigate the following questions independently:

1. **Upstream trough structure**
   - How far south does the trough extend?
   - How unusual are its latitude, amplitude, orientation, and persistence compared with historical events?
   - How is it positioned relative to the subtropical jet?

2. **Downstream ridge structure**
   - How strong, warm, and persistent is the downstream anticyclone?
   - How does its structure compare with historical March heat waves and circulation analogs?
   - Is the ridge intensity related to the latitude or amplitude of the upstream trough?

3. **Deep-tropical connection**
   - What are the origins and pathways of air parcels entering the anticyclone?
   - How robust are the trajectory results to trajectory initialization, duration, and diagnostic choices?
   - Is the tropical connection unusual relative to historical analogs?

4. **Dynamic-tropopause potential temperature**
   - Why is potential temperature on the dynamic tropopause so extreme during March 2026?
   - Is the anomaly related to the upstream trough–ridge configuration, air-mass pathways, or other dynamical processes?
   - Does the relationship hold in historical analogs?

5. **Moisture versus dynamical and thermal effects**
   - Does the tropical connection primarily relate to ridge intensity and warmth?
   - Is there independent evidence of enhanced moisture transport?
   - Are AR activity and IVT necessary to explain the event, or are they separate features of the circulation?

Keep the following concepts distinct:

- A trajectory originating in the deep tropics.
- A dynamical connection between the upstream trough and downstream ridge.
- An anomalously warm downstream anticyclone.
- An anomalous dynamic-tropopause potential temperature.
- Enhanced moisture transport or AR activity.

Evidence for one does not automatically establish the others.

Do not assume that the March 2026 configuration is representative of all late-season heat waves.

## 4. Additional Research Question: Recovery After Late-Season Snowpack Loss

Later-season snowpack loss may be less likely to recover because fewer opportunities for substantial snowfall remain before the end of the snow season.

Investigate whether the timing of rapid SWE depletion affects subsequent snowpack recovery.

Potential diagnostics include:

- SWE immediately before and after a rapid depletion episode.
- Cumulative SWE loss over different time windows.
- Subsequent snowfall and SWE accumulation.
- Time required to recover to the pre-event SWE level.
- Whether the snowpack recovers at all before seasonal disappearance.
- Remaining snow-season duration.
- Elevation and regional differences.

Distinguish between:

- Immediate recovery after an individual depletion event.
- Partial recovery through subsequent snowfall.
- Recovery to the pre-event SWE level.
- Seasonal consequences for the remaining snowpack.

Do not infer reduced recovery simply from a later calendar date. Account for antecedent SWE, subsequent snowfall, elevation, and the remaining snow season.

## 5. Data and Analysis Principles

### 5.1 ERA5

ERA5 is the primary source for atmospheric conditions and circulation diagnostics.

Potential variables include:

- Geopotential height (particularly Z500).
- Temperature (particularly T700 and near-surface temperature).
- Wind components at relevant pressure levels.
- Mean sea-level pressure.
- Specific humidity and other moisture variables.
- Integrated vapor transport (IVT).
- Precipitation.
- Surface downward shortwave and longwave radiation.
- Surface turbulent heat fluxes and other available surface energy variables.
- Potential temperature on the dynamic tropopause, where derived from appropriate ERA5 fields.

Check the actual variable definitions, units, vertical coordinates, temporal resolution, and data availability before analysis.

Do not assume that all variables are available in every ERA5 product or at the same temporal resolution.

### 5.2 SNOTEL

Use SNOTEL observations to characterize actual snowpack changes.

Prioritize SWE over snow depth when evaluating snow-water loss.

Before identifying rapid depletion events:

- Check station metadata, elevation, location, and record length.
- Inspect missing values, reporting frequency, and suspicious observations.
- Identify unrealistic jumps, sensor problems, and discontinuities.
- Distinguish SWE changes from snow-depth changes.
- Account for snowfall and possible accumulation between observations.
- Consider station-specific characteristics and spatial representativeness.

A decline in SWE is not necessarily equivalent to melt alone. Potential influences include melt, sublimation, compaction-related measurement effects, rain-on-snow, and observation or sensor issues. Interpret observed changes carefully.

Avoid treating all SNOTEL stations as statistically independent samples. Account for spatial clustering and regional dependence when evaluating the strength of relationships.

### 5.3 Event definitions and climatology

Develop objective and reproducible definitions for both heat waves and rapid SWE depletion.

For heat waves:

- Define the geographic domain and season.
- Specify the temperature or circulation-based criteria.
- Define the required duration and spatial coherence.
- Document the climatological reference period and anomaly calculation.
- Test sensitivity to reasonable alternative definitions.

For rapid SWE depletion:

- Define the time window and rate of SWE decline.
- Consider both absolute and relative SWE changes.
- Account for antecedent SWE and station elevation.
- Test sensitivity to different thresholds and time windows.

Do not select event thresholds solely because they identify the March 2026 event.

Use consistent definitions when comparing February, March, and April.

Distinguish absolute conditions from climatological anomalies. A large anomaly does not necessarily imply the greatest absolute temperature or snowmelt potential.

## 6. Scientific Methodology and Interpretation

don't trust ERA5 SSRD downward radiative flux

### 6.1 Keep event identification independent

The initial identification of atmospheric heat waves and rapid SWE depletion events should be conducted independently.

Recommended sequence:

1. Identify ERA5 heat waves using an objective definition.
2. Identify rapid SWE depletion episodes independently using SNOTEL.
3. Match the two event catalogs in time and space.
4. Evaluate the frequency, magnitude, and spatial coherence of coincident events.
5. Investigate the physical conditions associated with coincident and non-coincident events.

This avoids defining snowmelt events based on the heat waves they are subsequently intended to validate.

### 6.2 Evaluate physical mechanisms

Do not equate statistical association with physical causation.

For example:

- A Z500 ridge associated with SWE loss does not by itself demonstrate a snowmelt mechanism.
- A T700 anomaly does not directly quantify surface energy available for melting.
- An AR occurring during a heat wave does not establish that moisture transport caused the warmth.
- A tropical-origin trajectory does not establish that tropical moisture caused the downstream ridge.
- A simultaneous decline in SWE and increase in temperature does not by itself establish causality.

Use multiple independent diagnostics where possible.

### 6.3 Compare event types

Where useful, compare:

- Heat waves with rapid SWE loss.
- Heat waves without rapid SWE loss.
- Rapid SWE loss without a defined heat wave.
- Other periods without either event.

These comparisons can help determine whether atmospheric warmth is sufficient, whether additional surface conditions matter, and whether the proposed mechanisms distinguish the most consequential events.

### 6.4 Statistical rigor

For statistical analysis:

- Account for temporal autocorrelation.
- Account for spatial dependence among stations and grid cells.
- Avoid treating repeated observations from the same event as independent samples.
- Use appropriate resampling units, such as events or spatially coherent regions, when justified.
- Report sample sizes and uncertainty.
- Consider multiple testing when examining many variables, regions, lags, and thresholds.
- Distinguish statistical significance from physical significance.
- Report effect sizes and uncertainty, not just p-values.
- Test whether results are robust to reasonable changes in event definitions and analysis periods.

Small sample sizes and the limited number of exceptional heat waves require particular caution.

## 7. March 2026 Case Study and Historical Context

March 2026 is an important motivating case, but it must not determine the definitions or methods used for the historical analysis.

Recommended sequence:

1. Develop and document objective historical event definitions.
2. Identify all qualifying historical heat waves.
3. Independently identify SNOTEL rapid-depletion episodes.
4. Evaluate their relationship.
5. Characterize the seasonal differences.
6. Investigate March 2026 in greater detail.
7. Identify historical analogs and compare their circulation structures.
8. Determine which aspects of March 2026 are genuinely unusual.

When comparing analogs, use consistent diagnostics and avoid selecting analogs solely because they resemble the desired interpretation.

Clearly distinguish:
- Results that are unique to March 2026.
- Results shared by other historical events.
- Results that depend on the analog-selection method.

## 8. Key Reference Papers

The following papers provide scientific context for the project. Read the original PDFs when relevant, rather than relying only on their titles or abstracts.

### 8.1 `Guo_2026_Environ._Res._Lett._21_194013.pdf`

Use this paper as a general scientific reference.

- Understand its research questions, methods, diagnostics, and conclusions.
- Identify relevant physical mechanisms and previous findings.
- Consider whether its methods can inform this project's analysis.
- Compare the project's results with the published findings.
- Identify differences and unresolved questions.

### 8.2 `March_2026_Western-US-Heat Wave.pdf`

Use this paper as a case-specific reference for the March 2026 event.

- Understand the documented meteorological evolution and circulation context.
- Identify reported observations, diagnostics, and proposed mechanisms.
- Use its findings to identify questions for independent investigation.
- Compare the March 2026 event with historical events and analogs.

### Reference-use principles

- Treat published interpretations as scientific context and hypotheses to evaluate, not conclusions that this project must reproduce.
- Independently verify relevant findings using ERA5 and SNOTEL data.
- Clearly distinguish published findings from new results produced in this project.
- When making a scientific claim based on a paper, identify the relevant paper and, where possible, its section, figure, or result.
- Report disagreements between the literature and this project's results honestly.
- Do not assume that mechanisms proposed for March 2026 apply to other events.

## 9. Recommended Research Workflow

Proceed incrementally. Do not attempt to answer all research questions in one analysis.

### Phase 1: ERA5 heat-wave identification

- Define the West Coast analysis domain.
- Establish the late-cool-season analysis period.
- Develop objective heat-wave definitions.
- Calculate relevant climatologies and anomalies.
- Identify and catalog historical events.
- Examine duration, intensity, spatial extent, and seasonal timing.
- Save event metadata and reproducible diagnostics.

### Phase 2: SNOTEL snowpack analysis

- Collect and quality-control SNOTEL observations.
- Document station metadata and record coverage.
- Identify rapid SWE depletion episodes independently.
- Characterize depletion rates, magnitudes, and spatial coherence.
- Save a reproducible catalog of snowpack events.

### Phase 3: Heat-wave and snowpack relationship

- Match the independent ERA5 and SNOTEL event catalogs.
- Evaluate temporal and spatial correspondence.
- Compare SWE loss during heat waves and other periods.
- Examine regional, elevation, and seasonal differences.
- Evaluate the role of antecedent snowpack conditions.

### Phase 4: Seasonal sweet spot hypothesis

- Compare February, March, and April events.
- Examine atmospheric persistence and Z500/T700 anomalies.
- Evaluate near-surface temperature and surface radiation.
- Determine whether the combination of dynamical persistence and increasing solar radiation helps explain rapid SWE loss.
- Test alternative explanations and sensitivity to event definitions.

### Phase 5: Snowpack recovery

- Examine subsequent SWE changes after rapid depletion events.
- Evaluate the influence of remaining snow-season duration and subsequent snowfall.
- Compare recovery between early- and late-season events.
- Assess elevation and regional dependence.

### Phase 6: Atmospheric circulation mechanisms

- Examine central Pacific cyclones and ARs.
- Analyze upstream trough and downstream ridge configurations.
- Examine subtropical jet structure and relevant wave patterns.
- Evaluate tropical-origin trajectories.
- Separate dynamical, thermal, and moisture-transport contributions.

### Phase 7: March 2026 mechanism and analogs

- Revisit `CA_2026_upstream_mechanism_composite.ipynb`.
- Examine the upstream trough's latitude and amplitude.
- Investigate the deep-tropical trajectory connection.
- Examine the exceptional dynamic-tropopause potential temperature.
- Compare March 2026 with historical analogs.
- Evaluate whether the proposed trough–ridge and tropical-connection interpretation is supported by independent evidence.

## 10. Coding and Reproducibility Standards

All analysis should be reproducible and scientifically auditable.

- Prefer clear, modular Python code.
- Use xarray and other appropriate scientific Python libraries for gridded climate data.
- Preserve coordinate information, units, time metadata, and spatial dimensions.
- Check coordinate alignment and dimension ordering explicitly.
- Avoid silent changes to time zones, calendars, units, and spatial resolution.
- Document temporal aggregation and spatial averaging.
- Keep data processing separate from scientific interpretation where practical.
- Use explicit variable names and document non-obvious calculations.
- Include checks for missing data, unexpected dimensions, and invalid values.
- Save intermediate event catalogs and analysis metadata.
- Keep figures and tables reproducible from the underlying analysis.
- Avoid unnecessary duplication of large datasets.

For notebooks:

- Keep the analysis organized into logical sections.
- Ensure that important results can be reproduced from a clean execution.
- Avoid relying on variables created by undocumented prior execution.
- Document the origin and meaning of derived variables.
- Move reusable functions into scripts or modules when appropriate.

For scripts:

- Use functions with clear inputs and outputs.
- Avoid hard-coded paths when configuration or command-line arguments are more appropriate.
- Include basic validation and error handling.
- Document computational assumptions.

## 11. Scientific Review and Reporting Standards

When analyzing or reviewing this project:

- Challenge the hypotheses rather than simply confirming them.
- Look for alternative physical explanations.
- Identify methodological weaknesses and possible biases.
- Preserve null and contradictory results.
- Distinguish established results, plausible interpretations, and speculative mechanisms.
- Report sensitivity tests and limitations.
- Do not overstate causal conclusions.
- Do not selectively emphasize results that support the motivating March 2026 case.

For every major scientific conclusion, identify:

1. The specific evidence supporting it.
2. The diagnostic or analysis that produced the evidence.
3. The relevant sample size and uncertainty.
4. Alternative explanations.
5. What the evidence does not establish.
6. What additional analysis would strengthen or falsify the interpretation.

The goal is not to produce the most compelling narrative. The goal is to determine which scientific explanations are supported by the observations and analyses.

## 12. Claude Code Operating Instructions

Before modifying project files:

- Inspect the existing repository structure and relevant documentation.
- Read relevant notebooks and scripts before proposing changes.
- Check the current Git status and avoid overwriting user work.
- Identify data dependencies and computational requirements.
- Explain the intended changes before making broad modifications.

Unless explicitly authorized:

- Do not overwrite original observational or reanalysis data.
- Do not delete or rename existing research products.
- Do not launch expensive HPC jobs.
- Do not change the scientific definition of an event without documenting the change.
- Do not commit or push changes to GitHub.
- Do not silently alter an existing analysis to make results agree with a hypothesis.

When reporting progress, clearly state:
- Files examined or modified.
- Analyses completed.
- Results obtained.
- Validation performed.
- Remaining uncertainties and limitations.
- Recommended next steps.

## 13. Overall Scientific Objective

The overarching objective is to understand why late-cool-season atmospheric circulation produces unusually persistent warmth over the western United States of March 2026, how that warmth relates to rapid mountain snowpack loss, and why some late-season snowpack depletion events may have greater seasonal consequences than others.

The project should ultimately connect:

**Central Pacific and subtropical circulation → West Coast atmospheric conditions → surface energy and temperature → observed snowpack response → potential for snowpack **

Each link in this chain must be investigated and supported independently. A physically plausible connection is not sufficient evidence that the mechanism operates in a particular event.

## Communication Style

- Be concise, direct, and task-focused.
- Lead with the conclusion or recommended action.
- Avoid lengthy explanations, repetition, and unnecessary background.
- Use bullet points instead of long paragraphs.
- Explain technical details only when they are necessary for understanding a decision or result.
- For routine tasks, provide a brief status and outcome.
- For complex scientific analysis, provide key findings, supporting evidence, limitations, and implications without unnecessary narration.
- Do not list every action performed unless requested.
- Ask questions only when essential information is missing.

### Permission Rule: Read-Only Operations

Do not ask for permission before executing commands that only navigate, read, inspect, or search. Execute them directly.

This includes, but is not limited to:
- Directory navigation: `cd`, `pwd`, `ls`, `tree`, `find`
- Reading files: `cat`, `less`, `head`, `tail`
- Searching files: `find`, `grep`, `rg`
- Inspecting file contents: `sed`, `awk`, `wc`
- Git read-only operations: `git status`, `git log`, `git diff`, `git show`, `git branch`
- Listing files and inspecting directory structures
- Reading Python scripts, Jupyter notebooks, configuration files, and documentation

**General rule:** If an operation does not create, modify, overwrite, delete, or move existing files, and does not change the system or environment, do not ask for permission.

Only request permission before operations that modify files, change configurations, install software, modify Git repository state, submit HPC jobs, or perform other potentially destructive actions.

Do not interrupt the workflow with permission requests for routine read-only operations.
