# RDE Thermal Model (MATLAB)

A transient thermal model of a gaseous methane- or hydrogen-oxygen **rotating detonation engine (RDE)**. It predicts the wall heat flux along the chamber and over every wave cycle, the wall temperatures over a burn, and when each part reaches its temperature limit.

A detonation wave sweeps an RDE chamber thousands of times a second, so the wall heating changes along the chamber and over each wave cycle. A single steady-flow correlation such as Bartz gives one number for a load that is far from even. This model resolves the heat flux q(z, t) instead.

The starting point was the transient heat-transfer approach in T. Gurshin's MS thesis (Purdue University, 2019). The thesis code itself is not included here. Everything in `rde_model/` was written for this project.

> **The default inputs are an illustrative example engine, not any real design.** Every number in `rdeInputs.m` is a round example value. Replace them with your own engine's values.

## Check against hot-fire data

`run_validation` compares the predicted chamber heat flux with two published water-cooled methane/oxygen RDEs. Nothing is tuned to either one.

![Predicted vs measured heat flux for both engines](docs/validation_parity.png)

| Data | Mean error before the two corrections | Mean error now |
|---|---|---|
| UAH 76.8 mm, 6 flow rates x 7 stations, thesis values | -46% | +11% |
| Same UAH tests, conference-paper values | -32% | +39% |
| Purdue 1.6 in, 7 tests, calorimeter average | -65% | -42% |

The first version of the model read low on both engines. Two causes were found and corrected, neither with a fitted constant:

- **Lost mass flow** (`conserve_axial_mass_flow`): between waves the pressure fell so far that sonic flow could carry only part of the propellant flow out of the chamber.
- **Laminar boundary layer** (`channel_turbulence`): the layer behind each wave was treated as laminar for most of the cycle, although the annulus itself is a turbulent duct.

What is still wrong:

- The two published versions of the UAH data differ by about 20%. The corrections bring the model closer to the thesis values but overshoot the conference-paper values.
- Heat flux grows too fast with flow rate: mass flux to the power 0.74, against 0.37 measured at UAH.
- The Purdue engine is still under-predicted by about 40%. The reason is not known.

![Heat flux along the UAH chamber at six flow rates](docs/validation_uah.png)

Sources: M. Maybee, thesis, NTRS 20250002850, and Maybee et al., NTRS 20240015056 (UAH, values read from the figures); J. Smallwood, PhD dissertation, Purdue University, 2024, Table 5.2.

## What it models

**Engine sizing and the wave cycle** (`rdeSizing`, `rdeDetonation`)
- Annulus geometry and the mean chamber pressure from choked annulus flow.
- The Chapman-Jouguet (CJ) detonation state and the von Neumann spike, from equilibrium tables (Cantera).
- Wave speed and frequency.
- The pressure cycle behind each wave and the fill pressure.
- Fill height, with Bykovskii design-rule checks.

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
- `run_validation`: compares the model with the published hot-fire data (about 1 minute).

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
- **Heat-transfer level:** errors of about 40% against hot-fire data are possible (see above). Calibrate `gas_heat_transfer_coeff_multiplier` against thermocouple data before trusting absolute temperatures.
- **Regen and water cooling:** these modes are steady state. Only the heat-sink mode is transient.
- **Material data:** properties in `wallMaterial.m` are approximate handbook curves.
