# RDE Thermal Model (MATLAB)

A transient thermal model of a gaseous methane- or hydrogen-oxygen **rotating detonation engine (RDE)**. It predicts the wall heat flux along the chamber and over every wave cycle, the wall temperatures over a burn, and when each part reaches its temperature limit.

A detonation wave sweeps an RDE chamber thousands of times a second, so the wall heating changes along the chamber and over each wave cycle. A single steady-flow correlation such as Bartz gives one number for a load that is far from even. This model resolves the heat flux q(z, t) instead.

The starting point was the transient heat-transfer approach in T. Gurshin's MS thesis (Purdue University, 2019). The thesis code itself is not included here. Everything in `rde_model/` was written for this project.

> **The default inputs are an illustrative example engine, not any real design.** Every number in `rdeInputs.m` is a round example value. Replace them with your own engine's values.

## Check against hot-fire data

A third engine, NASA's, came out almost 3 times too high: see [More hot-fire checks](#more-hot-fire-checks).

`run_validation` compares the predicted chamber heat flux with two published water-cooled methane/oxygen RDEs. Nothing is tuned to either one.

![Predicted vs measured heat flux for both engines](docs/validation_parity.png)

| Data | Mean error without the corrections | Mean error now |
|---|---|---|
| UAH 76.8 mm, 6 flow rates x 7 stations, thesis values | -46% | +1% |
| Same UAH tests, conference-paper values | -32% | +27% |
| Purdue 1.6 in, 7 tests, calorimeter average | -65% | -46% |

The first version of the model read low on both engines. Three corrections were added, none with a fitted constant:

- **Lost mass flow** (`conserve_axial_mass_flow`): between waves the pressure fell so far that sonic flow could carry only part of the propellant flow out of the chamber.
- **Laminar boundary layer** (`channel_turbulence`): the layer behind each wave was treated as laminar for most of the cycle, although the annulus itself is a turbulent duct.
- **Gas that never cooled** (`include_wall_heat_loss`): the heat the walls take now leaves the gas, 12-15% of the fuel's heat in the UAH tests. This lowers heat flux, chamber pressure and thrust.

What is still wrong:

- The small UAH average partly hides opposite errors: -21% at the lowest flow and +22% at the highest. The mean absolute error is 14%.
- The two published versions of the UAH data differ by about 20%. The corrections bring the model closer to the thesis values but overshoot the conference-paper values.
- Heat flux grows too fast with flow rate at UAH: mass flux to the power 0.75, against 0.37 measured. At Purdue the growth is right (0.63 against 0.61 measured), but the level is too low.
- The turbulent-duct formula was checked as the cause of the UAH trend, and it is not. It sets the heat transfer for about 80-85% of each wave cycle there, but switching it for other textbook versions barely changes the trend:

| Duct formula | UAH mean error | UAH mean absolute error | UAH growth power | Purdue mean error |
|---|---|---|---|---|
| Current: 0.023 Re^-0.2, reference-temperature properties | +1% | 14% | 0.75 | -46% |
| Same, bulk-gas properties | -16% | 17% | 0.72 | -53% |
| Gnielinski, reference-temperature properties | -7% | 13% | 0.72 | -49% |
| Gnielinski, bulk-gas properties | -21% | 21% | 0.70 | -55% |
| No duct formula | -30% | 30% | 0.67 | -63% |

  The choice does move the level by up to about 20%, so the near-zero UAH average should not be read as accuracy. The current version was kept, because picking the best-looking row would be tuning.
- The Purdue engine is still under-predicted by almost half. The reason is not known.

### Chamber pressure and the sonic-exit check

The chamber pressure comes from choked flow at the annulus exit, so each run checks that the exit really can choke against the ambient pressure. If it cannot, the ambient pressure sets the chamber pressure instead. Six uncooled Purdue tests, untuned:

| Test | Exit margin (1 or more = sonic) | Model [psia] | Measured [psia] |
|---|---|---|---|
| 19 | 0.82 | 21 | 20 |
| 20 | 0.80 | 21 | 19 |
| 21 | 0.78 | 21 | 19 |
| 48 | 1.57 | 40 | 43 |
| 49 | 2.20 | 56 | 61 |
| 50 | 3.15 | 80 | 95 |

The mean absolute error is 10%. In the three tests that are not sonic, the pressure is close to ambient, so they mostly test the check itself.

For UAH, the model is 24% above the published pressures, or 11% below them if those are gauge values. Gauge is more likely (open-air tests, gauge transducers, and about 40 kPa shown before ignition), but the thesis does not say.

> **Correction:** an earlier version of this page read the UAH pressures as absolute and concluded that only 29-55% of the propellant would have to burn to match them. That conclusion was wrong and has been removed.

![Heat flux along the UAH chamber at six flow rates](docs/validation_uah.png)

Sources: M. Maybee, thesis, NTRS 20250002850, and Maybee et al., NTRS 20240015056 (UAH, values read from the figures); J. Smallwood, PhD dissertation, Purdue University, 2024, Tables 4.1, 5.1 and 5.2.

## Are the equations solved correctly?

`run_verification` checks the arithmetic of the wall-temperature solver. This is separate from whether the predicted heat flux is right, which is the hot-fire comparison above.

| Check (example engine, 1 s burn) | Result |
|---|---|
| Four problems with exact answers | within 0.3% of the temperature rise |
| Energy balance: heat in = heat stored + heat lost | closes to 0.015% |
| Halving the time step | chamber walls change by 0.1 K |
| Doubling the radial cells | chamber walls change by 0.4 K |
| Doubling the axial stations | chamber walls change by 0.3 K |

**Not converged: the last point of the spike tip.** Its temperature is 1282, 1445 and 1527 K with 20, 40 and 80 stations, because the tip narrows almost to a point. It is also above the melting point of copper, which the model does not simulate. Read it as "the tip overheats", not as a temperature. Halfway along, the spike changes by about 1 K. Truncating the spike (`spike_truncation_fraction`) removes the needle-thin tip and most of the problem.

![Verification: exact solution and convergence](docs/14_verification.png)

## Wall temperatures

![Temperature maps of both walls during and after the burn](docs/12_temperature_maps.png)

![Inner and outer wall compared](docs/13_inner_vs_outer.png)

With the same gas-side heat transfer coefficient and the same copper, the inner wall ends the burn about 120 K hotter than the outer wall. Heat entering the outer wall spreads into a growing ring of metal, while heat entering the center body is squeezed into a shrinking one. The equal coefficient is an assumption: in a real RDE the two walls may be heated differently.

## Cooled walls over time

With water or fuel cooling, each run also follows the liner from ignition to shutdown (`rdeCooledWall`), then repeats it with the coolant cut off mid-burn.

![Cooled liners: warm-up, heat flow and loss of coolant](docs/15_cooling_over_time.png)

For the example water-cooled engine, the outer liner settles in about 0.11 s at 637 K. If the water stops with the flame still on, it reaches its 1000 K limit in about 63 ms. That is the time an automatic shutdown would have.

- **Checked against:** the separate steady solver (within 0.1 K once settled), an exact solution (within 0.3%), and an energy balance. Halving the time step moves the 63 ms by 0.05 ms.
- **Kept at steady values:** the coolant's heat transfer coefficient, pressure, boiling point and burnout limit.
- **Left out:** heat stored in the channel ribs and outer shell. In the loss case the passage empties at once. Both make the real wall slower to overheat than predicted.

## Which material, and what cooling?

`run_design_study` changes the wall material, then the water flow, inlet pressure and liner thickness one at a time (`rdeDesignStudy`). Each material is judged against its own temperature limit.

![Four wall materials, uncooled and water-cooled](docs/16_materials.png)

| Material | Limit [K] | Uncooled outer wall reaches it in | Water-cooled peak [K] | Thermal stress / yield | Time to limit if the water stops |
|---|---|---|---|---|---|
| Copper C110 | 800 | 0.63 s | 621 | 2.24 | 30 ms |
| GRCop-84 | 1000 | 1.16 s | 637 | 0.75 | 63 ms |
| Stainless 316 | 1000 | 0.07 s | 1333 | 17.5 | already over |
| Inconel 718 | 1000 | 0.06 s | 1395 | 1.81 | already over |

- **GRCop-84 is the only one of the four that passes both checks when cooled.** Pure copper runs slightly cooler but yields. Steel and Inconel conduct too poorly to pass heat to the water.
- **Liner thickness is a trade.** Going from 0.5 to 2 mm raises the peak from 599 to 710 K and pushes the stress past yield (0.37 to 1.53), but triples the time to react to a water failure (34 to 107 ms).
- **Water flow matters most for burnout.** At 40% of the design flow the margin falls from 2.4 to 1.1. The peak temperature hides this: once the water boils along the wall, it stays near 686 K whatever the flow.
- **Inlet pressure has little effect** between 3.5 and 10 MPa (under 20 K).

![Water flow, inlet pressure and liner thickness](docs/17_cooling_conditions.png)

The gas-side heating is the model's prediction, which runs low against hot-fire data, so trust the ranking more than the exact times. Melting is not modeled.

## More hot-fire checks

`run_wall_validation` adds two more published tests.

**Temperatures inside a real wall.** D. Lim's Purdue dissertation (2019) buried thermocouples at four depths in the copper wall of a kerosene/oxygen RDE. Feeding the published heat flux for test 78 into this conduction solver gives:

| Depth | Measured peak [K] | Model peak [K] | Mean absolute error |
|---|---|---|---|
| 1.6 mm | 473 | 469 | 2 K |
| 3.2 mm | 444 | 451 | 5 K |
| 4.8 mm | 420 | 435 | 12 K |
| 8.0 mm | 386 | 409 | 20 K |

![Measured and predicted copper temperatures](docs/18_wall_temperatures_measured.png)

This checks the conduction only. That heat flux was fitted to the same thermocouples, and it is an input here. The deeper ones read cooler than one-dimensional conduction allows, which the dissertation also reports and puts down mainly to heat spreading sideways, along with imperfect sensor contact.

**A third methane/oxygen engine.** NASA's water-cooled MARLEN engine: 31 inner-wall heat loads at 170-745 psia. The model has the right growth with chamber pressure (power 0.74, measured 0.70), but the measured level is only 0.35 of the prediction, so the model reads almost 3 times too high. Changing the gap (0.112-0.285 in) or the wave count (1-5) barely moves that.

![NASA heat flux, and three engines compared](docs/19_nasa_heat_flux.png)

So the model is about right for UAH, reads half of the Purdue level and almost 3 times the NASA level. The right-hand plot shows that no curve through mass flux alone fits all three engines. NASA notes that its trends changed with the injector and that this injector performed poorly. The model has no injector mixing in it, which is one possible reason; it has not been tested here.

NASA's gap is not published for this engine: 0.2 in is the smallest gap in its report, and the diameter comes from the reported 5.93 in mean circumference. Its mass flux in the plot is estimated from chamber pressure.

Sources: D. Lim, PhD dissertation, Purdue University, 2019 (CC BY 4.0, curves read from Figs. 4.21-4.22); D. Petty et al., NTRS 20240015494 (Fig. 12 and Table 1); NASA ECI final report, NTRS 20240013951.

## How sure are the temperatures?

`run_monte_carlo` varies 11 uncertain inputs at once (14 for the water-cooled engine), 200 runs per case. The heat-transfer level is tried two ways: known to within 30%, and only as well as the three engines above show (0.35 to 1.85 times the prediction).

| Example engine, end of a 1 s burn | 5% | Median | 95% | Runs over the limit |
|---|---|---|---|---|
| Uncooled outer wall, level within 30% | 733 K | 893 K | 1046 K | 76% |
| Uncooled outer wall, level from hot-fire data | 553 K | 790 K | 1192 K | 47% |
| Water-cooled liner, level from hot-fire data | 445 K | 582 K | 756 K | 0% |

![Spread of the predicted temperatures](docs/20_uncertainty.png)

- The heat-transfer level decides almost everything (rank correlation 0.99 with the outer-wall temperature). Wave count, wave speed and the rest matter little next to it, so one calibration test would narrow the range far more than better values for the other inputs.
- The uncooled copper wall is a coin flip against its 800 K limit. The water-cooled GRCop-84 liner stayed under its 1000 K limit in all 200 runs, although the burnout margin fell below 1.5 in 5% of them.
- The range from three engines is a guess at the real spread, not a statistical one. The spike is left out, because the heat-transfer level scales the chamber walls only.

## What it models

**Engine sizing and the wave cycle** (`rdeSizing`, `rdeEngineState`, `rdeDetonation`)
- Annulus geometry and the mean chamber pressure from choked annulus flow, with a check that the exit is sonic.
- The Chapman-Jouguet (CJ) detonation state and the von Neumann spike, from equilibrium tables (Cantera).
- Wave speed and frequency.
- The pressure cycle behind each wave and the fill pressure.
- Fill height, with Bykovskii design-rule checks.
- Heat lost to the walls and incomplete burning, both taken out of the gas energy (`rdeCooledGas`).

**Injector** (`rdeInjector`, `rdeInjectorFace`)
- Discrete gaseous orifices: isentropic entry, then Fanno friction flow (Colebrook).
- Choked or unchoked flow, with the discharge coefficient Cd applied.
- How long each wave blocks the injector.
- Transient heating of the injector face.

**Gas-side heat flux over one wave cycle** (`rdeWaveHeatFlux`)
- The boundary layer restarts behind every wave (Mirels-type), with laminar-to-turbulent transition.
- An equilibrium (enthalpy-driven) boundary layer, so heat released when dissociated species recombine at the cooler wall is included.
- Turbulent duct flow as the lower limit between waves, and axial flow that carries the full propellant flow.
- Gray-gas radiation.
- A fill-layer mixing zone.

**Nozzle** (`rdeNozzle`)
- An Angelino aerospike (optionally truncated) or a conical plug nozzle.
- Heat transfer from a compressible flat-plate boundary layer or from Bartz.

**Wall thermal response**
- `heatsink`: uncooled walls, 1-D or 2-D transient conduction with k(T) and cp(T) (`rdeHeatSink`, `rdeHeatSink2D`).
- `water`: a water-cooled jacket (`rdeWaterJacket`).
  - Passage types: annular gap, milled channels or drilled holes.
  - Single-pass or hairpin flow paths.
  - A cooled center body and spike.
  - Spike transpiration or film cooling.
  - Boiling (`rdeBoiling`): subcooled boiling, vapor build-up, and the burnout margin (critical heat flux / heat flux, Hall & Mudawar 2000). Below a margin of 1 a vapor film insulates the wall: the wall temperature is solved again with film boiling and the design is marked as failed.
- `regen`: steady-state regenerative cooling with the fuel or water, coupled to the injection temperature (`rdeRegen`).
  - Methane coking: flags every station where the coolant-side wall is hotter than `methane_coking_temp_limit_K` (700 K by default).
  - Coolant choking: stops the run if the coolant passes Mach 0.9 in the channels or feed tube.
  - Outlet pressure: flags coolant that leaves below the fuel-manifold pressure.
  - Boiling: water gets the same burnout checks as the jacket. Methane or hydrogen that could boil is flagged but not modeled.

**Structure** (`rdeThermalStress`)
- Lamé hoop stress, plus thermal stress (von Mises).
- A low-cycle fatigue estimate against temperature-dependent yield.

**Test support**
- Predicted thermocouple readings.
- A two-thermocouple inverse estimate of surface temperature and heat flux (`rdeTwoTC`).
- Calibration of the heat-transfer multiplier to measured thermocouple data (`rdeCalibrate`, `run_calibration`).
- A sensitivity study on the main modeling inputs: each input low and high one at a time, then worst and best cases (`rdeUncertainty`, `run_uncertainty`).

## How to run

Open MATLAB in `rde_model/` and run:

```matlab
main_RDE                                   % default example engine, prints a summary and saves plots to results/
```

Or call it with overrides:

```matlab
addpath(pwd, fullfile(pwd, '..', 'support'));
results = runRDE(rdeInputs('outer_diameter_mm', 90, 'number_of_waves', 2));
results = runRDE(rdeInputs('preset', 'example-regen'));   % fuel-cooled outer wall
results = runRDE(rdeInputs('preset', 'example-water-film'));   % water-cooled walls + spike, water film on the spike
results = runRDE(rdeInputs('preset', 'example-regen-film'));   % methane-cooled walls + spike, methane film on the spike
results = runRDE(rdeInputs('preset', 'RL10-class'));      % large regeneratively cooled engine
```

Every input, with its units and notes, is in `rdeInputs.m`.

Other scripts:
- `run_calibration`: fits the heat-transfer multiplier to thermocouple data. Until you supply your own, it checks itself on synthetic data.
- `run_uncertainty`: runs the sensitivity study.
- `run_design_study`: wall materials and cooling conditions (about 3 minutes).
- `run_verification`: exact answers, energy balance and convergence (about 1-2 minutes).
- `run_wall_validation`: buried thermocouples and NASA heat loads (about 1 minute).
- `run_monte_carlo`: spread of the results with every input uncertain (about an hour, or 20 minutes with one MATLAB per case).
- `run_validation`: compares the model with the published hot-fire data (about 2 minutes).

To run the automated checks from the repository folder: `runtests('tests')`.

The model was tested with MATLAB R2026a. A default run takes about 1–2 minutes.

## Property tables (`support/`)

`CEA.m` and `refpropm.m` are lightweight stand-ins for NASA CEA and NIST REFPROP. They read the `.mat` tables in `support/`, which `gen_tables.py` generates with Cantera (NASA-9 thermochemistry, GRI-Mech 3.0 transport) and CoolProp. To regenerate them:

```
python -m pip install cantera CoolProp scipy numpy
python gen_tables.py
```

## Limitations

- **Spike tip:** the temperature of the very last point depends on the grid (see above).
- **Inner and outer walls:** both get the same gas-side heat transfer coefficient.
- **Wave cycle:** the pressure decay behind each wave and the injector recovery are reduced-order models. Tune `pressure_decay_time_fraction` to measured chamber pressure.
- **Heat-transfer level:** errors of up to about 50% against hot-fire data are possible (see above). Calibrate `gas_heat_transfer_coeff_multiplier` against thermocouple data before trusting absolute temperatures.
- **Regen and water cooling:** coolant pressure and heat transfer coefficients come from the steady solution, also during warm-up.
- **Cooling presets:** `example-water-film` and `example-regen` are sized to pass their coolant checks at the predicted heat flux. With 1.5 times that heat flux, the water design keeps its burnout margin above 1.5 but its liner slightly passes yield, and the methane design cokes. `example-regen` sends 5.4 times the fuel flow through the channels and dumps the excess, because the fuel flow alone cannot absorb the heat. It cools the outer wall only. `example-regen-film` and `RL10-class` still fail.
- **Injector face:** it is uncooled and passes 1000 K after roughly 0.3-0.5 s, even with cooled walls.
- **Burnout margin:** the critical heat flux formula scatters by about 28% and was fitted to uniformly heated tubes, not channels heated from one side.
- **Material data:** properties in `wallMaterial.m` are approximate handbook curves.
