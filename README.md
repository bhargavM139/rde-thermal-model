# RDE Thermal Model (MATLAB)

A transient thermal model of a gaseous methane- or hydrogen-oxygen **rotating detonation engine (RDE)**. It predicts the wall heat flux along the chamber and over every wave cycle, the wall temperatures over a burn, and when each part reaches its temperature limit.

A detonation wave sweeps an RDE chamber thousands of times a second, so the wall heating changes along the chamber and over each wave cycle. A single steady-flow correlation such as Bartz gives one number for a load that is far from even. This model resolves the heat flux q(z, t) instead.

The starting point was the transient heat-transfer approach in T. Gurshin's MS thesis (Purdue University, 2019). The thesis code itself is not included here. Everything in `rde_model/` was written for this project.

> **The default inputs are an illustrative example engine, not any real design.** Every number in `rdeInputs.m` is a round example value. Replace them with your own engine's values.

## Check against hot-fire data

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
- Heat flux grows too fast with flow rate: mass flux to the power 0.75, against 0.37 measured at UAH.
- The Purdue engine is still under-predicted by almost half. The reason is not known.

### Does incomplete burning explain it?

The measured UAH chamber pressures are 13-29% below the model. One explanation is propellant that never burns. `burned_fraction = 'from_pressure'` tests this by finding the burned fraction that gives the measured pressure:

| Mass flux [kg/m²s] | Burned fraction needed | Heat flux with it [MW/m²] | Measured [MW/m²] |
|---|---|---|---|
| 104 | 0.29 | 0.5 | 8.4 |
| 201 | 0.43 | 2.6 | 10.2 |
| 314 | 0.55 | 5.9 | 12.5 |

The heat flux falls far below the measurement, so incomplete burning cannot account for most of the pressure gap. This assumes choked flow at the annulus exit and uniformly mixed gas. The default stays at complete burning.

![Heat flux along the UAH chamber at six flow rates](docs/validation_uah.png)

Sources: M. Maybee, thesis, NTRS 20250002850, and Maybee et al., NTRS 20240015056 (UAH, values read from the figures); J. Smallwood, PhD dissertation, Purdue University, 2024, Table 5.2.

## What it models

**Engine sizing and the wave cycle** (`rdeSizing`, `rdeEngineState`, `rdeDetonation`)
- Annulus geometry and the mean chamber pressure from choked annulus flow.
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
- `regen`: steady-state regenerative cooling with the fuel or water, coupled to the injection temperature (`rdeRegen`).
  - Methane coking: flags every station where the coolant-side wall is hotter than `methane_coking_temp_limit_K` (700 K by default).
  - Coolant choking: stops the run if the coolant passes Mach 0.9 in the channels or feed tube.
  - Outlet pressure: flags coolant that leaves below the fuel-manifold pressure.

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

- **Wave cycle:** the pressure decay behind each wave and the injector recovery are reduced-order models. Tune `pressure_decay_time_fraction` to measured chamber pressure.
- **Heat-transfer level:** errors of up to about 50% against hot-fire data are possible (see above). Calibrate `gas_heat_transfer_coeff_multiplier` against thermocouple data before trusting absolute temperatures.
- **Regen and water cooling:** these modes are steady state. Only the heat-sink mode is transient.
- **Regen presets:** as sized, they exceed the wall temperature limit and the methane coking limit. The solver stops at about 1100 K wall temperature, so the real overshoot may be larger.
- **Material data:** properties in `wallMaterial.m` are approximate handbook curves.
