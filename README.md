# A Grizzly Future

Can the brown bears of Brooks River, Alaska, survive a shorter salmon season? This repo models bears and sockeye salmon as a predator–prey system in Mathematica, building from the simplest meaningful model up to one with seasons and climate change, then runs it forward to 2050 and 2100.

Coursework for Modelling and Simulation (DESE71019), MEng Design Engineering, Imperial College London, December 2026. By Curtis Light and Nell Hampel.

## Approach

Three models, each adding one new idea, all analysed in the same stages: equations and scaling, fixed points, stability, time evolution, phase space, bifurcation.

- **Model 1: Baseline.** Logistic salmon, bears that grow by eating them. A transcritical bifurcation at s∞ = 1 decides whether bears can exist at all. It can only settle down, never cycle, which motivates Model 2.
- **Model 2: Bears get full.** Bears can only eat so many salmon a day (satiation, a Rosenzweig–MacArthur model). This one change creates a Hopf bifurcation at k = (m + 1)/(m − 1) and the paradox of enrichment: more salmon can make populations cycle.
- **Model 3: Shrinking seasons.** Bears only feed while the salmon run is in the river, for w days a year. Climate change compresses run timing and shrinks w. With yearly forcing there are no ordinary fixed points, so stability comes from a yearly Poincaré (stroboscopic) map and its multipliers.
- **Brooks River in 2050.** Model 3 calibrated to Brooks River, with the feeding window ramped from today's 100 days to a 2050 scenario value, then held to 2100.
- **Sensitivity and ensembles.** Random starting populations, one-parameter nudges, and 100 "plausible worlds" with every parameter varied by ±10%.

## The models

Scaled following the lecture notes, with salmon x, bears y and scaled time τ:

```
Model 1:  ds/dτ = s(1 − s/s∞) − s b
          db/dτ = Γ b (s − 1)

Model 2:  dx/dτ = x(1 − x/k) − x y/(1 + x)
          dy/dτ = Γ y (m x/(1 + x) − 1)

Model 3:  dx/dτ = x(1 − x/k) − on(τ) c x y/(1 + x)
          dy/dτ = Γ y (on(τ) c m x/(1 + x) − 1)
```

In Model 3, `on(τ)` is 1 during the salmon run and 0 otherwise, and c = 1/w₀ scales the feeding so that averaging over a year at today's window gives back Model 2 exactly.

| Symbol | Meaning | Brooks value |
|---|---|---|
| Γ | Bear response speed (lifespan relative to breeding) | 0.2 |
| m | How well well-fed bears breed | 3 |
| k | River size (salmon carrying capacity, scaled) | 0.75 |
| w₀ | Today's feeding window | 100 days |
| w* | Tipping point, w₀(1 + k)/(m k) | ≈ 78 days |

Values come from ADF&G escapement and bear reports, Deacy et al. (2023), McElroy et al. (2024) and the National Park Service.

## Results

All plots are in the notebook.

- **Model 1** has three outcomes (no bears, steady coexistence, spiralling into coexistence), with a spiral if Γ > 1/(4s∞(s∞ − 1)).
- **Model 2** at k = 0.4 bears die out, at 1.5 they settle in damped spirals, at 4 they lock into a limit cycle. The Hopf point does not depend on Γ.
- **Model 3** at 100 days (Brooks today) bears settle at a steady yearly level. At 85 days they still survive but recover very slowly (critical slowing). At 60 days the bears die out and salmon return to the river's capacity.
- **2050.** If the late runs are lost (80 days), Brooks drops from about 80 bears to about 73 in 2050 and 56 in 2100. A 30% compressed season (70 days) is below the tipping point, so the collapse is already committed by 2050 even though the 2050 count still looks reassuring.

- **Ensembles.** In 100 plausible worlds with each parameter varied by up to ±10%, bears survive the 80-day scenario in the long run in 67% of worlds, and the 70-day scenario in only 5%.

## Project structure
For readability and ease of computation, we have broken the full study into smaller notebooks, one per model plus the 2050 scenarios and sensitivity analysis, in the `Notebooks/` folder. Each one runs on its own. `A_Grizzly_Future.nb` is the master notebook containing the full study in one file.

```
A_Grizzly_Future.nb                   Full notebook: every model in one file
Notebooks/
├── A_Grizzly_Future_Model1.nb        Model 1: Baseline
├── A_Grizzly_Future_Model2.nb        Model 2: Bears get full
├── A_Grizzly_Future_Model3.nb        Model 3: Shrinking seasons
├── A_Grizzly_Future_Brooks2050.nb    Brooks River in 2050: future scenarios
└── A_Grizzly_Future_Sensitivity.nb   Sensitivity and ensembles
README.md
```

Each split notebook starts with a Setup section (section 1) that copies, unchanged, the shared definitions it needs from the full notebook (colours, plot helpers and model functions), and its sections are numbered from 1.

Sections of the full notebook:

| Sections | Contents |
|---|---|
| 1–8 | Setup: governing system, scaling, nullclines, fixed points, colours and plot helpers |
| 9–13 | Model 1: Baseline |
| 14–20 | Model 2: Bears get full |
| 21–27 | Model 3: Shrinking seasons |
| 28–29 | Brooks River in 2050: future scenarios |
| 30–33 | Sensitivity and ensembles |

Every model has an "Interactive Phase Space and Time Evolution" section (12, 19 and 26), and the 2050 and sensitivity parts end with their own interactive section (29 and 33).

## Running it

1. Open `A_Grizzly_Future.nb` in Wolfram Mathematica. To view without Mathematica, use the free [Wolfram Player](https://www.wolfram.com/player/).
2. **Evaluation → Evaluate Notebook** to run everything from the top.

The Model 3 bifurcation sweep and the ensembles run many long simulations, so they take a little while.

## Design notes

- **Explore interactively, then snapshot.** We used interactive plots (Manipulate) to investigate how each model behaves as the parameters change, then picked out the key cases as fixed figures for the notebook.
- **Yearly snapshots, not continuous lines.** Model 3's continuous solution blurs into thick bands from the within-year feeding cycle. Plotting one point per year (the Poincaré map) shows the long-term trend clearly.
- **Multipliers instead of eigenvalues.** Without fixed points, a yearly state is stable when the yearly map's multipliers are below 1 (not eigenvalues below 0). The bear multiplier crosses 1 exactly at the 78-day tipping point.
- **Step size capped at T/20.** The feeding switch turns on and off each year, so the solver step is limited to stop it stepping over a season.
- **Satiation, not scarcity.** Climate change here does not mean fewer salmon. It means the same salmon arriving in a shorter window, and bears can only eat about 15 salmon a day, so they cannot catch up.

## Assumptions and limitations

- **No source projects the 2050 season length**, so the 2050 runs are scenarios tied to Deacy et al. (2023), not forecasts.
- **Food lost maps directly onto days lost.** A 20% loss of salmon eaten is treated as a 20% shorter window.
- **±10% ranges are assumed**, not measured uncertainties.
- **Model 2's satiation curve is simplified.** Fitting it to Deacy et al.'s data puts Brooks at k ≈ 4 (the cycling region), but that implies bears eat about 88% of the run, against an observed 27–40%.
- **One river, two species.** No berries, no other food, no human management.

## Built with

Wolfram Mathematica - lecture notebooks from [fourier-space/Modelling-and-Simulation](https://github.com/fourier-space/Modelling-and-Simulation)
