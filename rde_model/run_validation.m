%% run_validation  Compare the chamber heat flux with published hot-fire data (~2 min)
%
% Data: UAH 76.8 mm GCH4/GOX RDRE with a water-cooled calorimeter wall, straight center
% body, phi = 1.1, six mass fluxes, stations 2-8 (validation\uah_rdre_straight.csv).
%   Thesis:           M. Maybee, NTRS 20250002850, Fig. 6.5 (values, 95% error bars), Fig. 6.9 (pressure)
%   Conference paper: Maybee et al., NTRS 20240015056, Fig. 8a (earlier values for the same tests)
% Values were read from the vector graphics of the figures, not from tabulated data.
%
% The model is NOT tuned to this data: rdeInputs('preset','UAH-RDRE') only sets the test
% engine's geometry and propellants. Two things the sources leave open are shown as a band:
%   waves      observed +2/-2 (low flux) and +3/-3 (mid flux) counter-rotating; none reported
%              at the two highest fluxes (3 assumed). The model has co-rotating waves only:
%              line = waves per direction, band = 1 wave ... waves in both directions.
%   wall temperature  not measured: line = 600 K, band = 450 ... 800 K.
%
% Second engine: Purdue water-cooled GCH4/GOX RDRE, 1.6 in OD x 0.14 in gap (validation\purdue_rdre.csv).
%   J. Smallwood, PhD dissertation, Purdue University, 2024, Table 5.2, tests 52-58: outer-body
%   averages from calorimetry. The starred tests (suspect oxygen flow) are left out. Chamber length
%   taken as 1 in; wave speed is the preset 0.85 of CJ, one wave.
%
% Each engine is also run with channel_turbulence, conserve_axial_mass_flow and
% include_wall_heat_loss off, to show what those corrections do. None contains a constant fitted to this data.
%
% Last, chamber pressures. The model assumes everything burns and the exit is sonic.
%   Purdue: capillary-tube (CTAP) pressures of the uncooled version, labeled psia (Tables 4.1 and 5.1,
%           validation\purdue_pressure.csv).
%   UAH:    the thesis does not say whether Fig. 6.9 is gauge or absolute. Its transducers are gauge, the
%           tests were in open air, and the trace reads ~40 kPa BEFORE ignition, which cannot be
%           absolute. So it is most likely gauge; both readings are printed.

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath'));
addpath(this_folder, fullfile(this_folder, '..', 'support'));
if ~exist(fullfile(this_folder, 'results'), 'dir'), mkdir(fullfile(this_folder, 'results')); end

data = readtable(fullfile(this_folder, 'validation', 'uah_rdre_straight.csv'));
mass_fluxes = unique(data.mass_flux_kgm2s);
waves_per_direction = [2 2 3 3 3 3];
annulus_area = pi/4*(0.0768^2 - 0.0635^2);
positions = linspace(0, 0.0768, 60)';               % [m] from the injector

fig = figure('Name', 'Validation', 'Color', 'w', 'Position', [60 60 1250 720]);
layout = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
data.model_MWm2 = nan(height(data), 1); data.model_low_MWm2 = data.model_MWm2; data.model_high_MWm2 = data.model_MWm2; data.model_before_MWm2 = data.model_MWm2;
[model_pressure_kPa, port_pressure_kPa, exit_margin, wall_loss_percent] = deal(zeros(numel(mass_fluxes), 1));
for test = 1:numel(mass_fluxes)
    rows = data.mass_flux_kgm2s == mass_fluxes(test);
    x = data.x_over_L(rows); measured = data.heat_flux_MWm2(rows);
    waves = waves_per_direction(test); all_curves = [];
    for wave_count = 1:2*waves
        inputs = rdeInputs('preset', 'UAH-RDRE', 'total_mass_flow_kgs', mass_fluxes(test)*annulus_area, 'number_of_waves', wave_count);
        engine = rdeEngineState(inputs, inputs.fuel_injection_temp_K);
        if wave_count == waves
            nominal_engine = engine; nominal_inputs = inputs;
            before = setSwitches(inputs, false); engine_before = rdeEngineState(before, inputs.fuel_injection_temp_K);
        end
        for wall_temp = [450 600 800]
            wave = rdeWaveHeatFlux(inputs, engine, positions, wall_temp);
            all_curves(:, end+1) = wave.avg_heat_flux/1e6; %#ok<SAGROW>
            if wave_count == waves && wall_temp == 600
                nominal = all_curves(:, end);
                wave = rdeWaveHeatFlux(before, engine_before, positions, wall_temp);
                nominal_before = wave.avg_heat_flux(:)/1e6;
            end
        end
    end
    model_pressure_kPa(test) = nominal_engine.chamber_pressure/1e3; wall_loss_percent(test) = 100*nominal_engine.gas_energy.wall_loss_fraction;
    low = min(all_curves, [], 2); high = max(all_curves, [], 2); x_model = positions/0.0768;
    data.model_MWm2(rows) = interp1(x_model, nominal, x); data.model_before_MWm2(rows) = interp1(x_model, nominal_before, x);
    data.model_low_MWm2(rows) = interp1(x_model, low, x); data.model_high_MWm2(rows) = interp1(x_model, high, x);

    wave = rdeWaveHeatFlux(nominal_inputs, nominal_engine, 0.10*0.0768, 600); port_pressure_kPa(test) = wave.avg_pressure/1e3;      % static pressure at the UAH port
    exit_margin(test) = nominal_engine.exit_check.choking_margin;

    nexttile; hold on; grid on; box on
    fill([x_model; flipud(x_model)], [low; flipud(high)], [0.12 0.47 0.71], 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'DisplayName', 'model, wave count and wall temperature unknown')
    plot(x_model, nominal_before, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.3, 'DisplayName', 'model without the corrections')
    plot(x_model, nominal, '-', 'Color', [0.12 0.47 0.71], 'LineWidth', 2, 'DisplayName', 'model, untuned')
    errorbar(x, measured, data.err_low_MWm2(rows), data.err_high_MWm2(rows), 'o', 'Color', [0.1 0.1 0.1], 'MarkerFaceColor', [0.85 0.33 0.1], 'LineWidth', 1, 'DisplayName', 'measured, thesis (95% error bars)')
    plot(x, data.conference_heat_flux_MWm2(rows), 'd', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'DisplayName', 'same tests, conference paper')
    xlim([0 1]); ylim([0 25]); title(sprintf('%.0f kg/m^2s', mass_fluxes(test)))
end
xlabel(layout, 'distance from injector, x/L'); ylabel(layout, 'cycle-averaged wall heat flux [MW/m^2]')
title(layout, 'RDE heat-flux model vs. published UAH hot-fire data (no tuning)')
key = legend('NumColumns', 2); key.Layout.Tile = 'south';
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile(this_folder, 'results', '10_validation.png'), 'Resolution', 150);

% ---------------- second engine (Purdue)
purdue = readtable(fullfile(this_folder, 'validation', 'purdue_rdre.csv'));
purdue.model_MWm2 = nan(height(purdue), 1); purdue.model_before_MWm2 = purdue.model_MWm2;
for test = 1:height(purdue)
    inputs = rdeInputs('outer_diameter_mm', 1.6*25.4, 'annulus_gap_mm', 0.14*25.4, 'chamber_length_mm', 25.4, 'number_of_waves', 1, ...
        'ox_fuel_ratio', purdue.ox_fuel_ratio(test), 'total_mass_flow_kgs', purdue.mass_flow_lbms(test)*0.45359237);
    engine = rdeEngineState(inputs, inputs.fuel_injection_temp_K);
    before = setSwitches(inputs, false); engine_before = rdeEngineState(before, inputs.fuel_injection_temp_K);
    wall_temp = (purdue.hot_wall_temp_F(test) - 32)/1.8 + 273.15; heights = linspace(0, engine.chamber_length, 40)';
    wave = rdeWaveHeatFlux(inputs, engine, heights, wall_temp);                     purdue.model_MWm2(test) = mean(wave.avg_heat_flux)/1e6;
    wave = rdeWaveHeatFlux(before, engine_before, heights, wall_temp); purdue.model_before_MWm2(test) = mean(wave.avg_heat_flux)/1e6;
end

fig = figure('Name', 'Predicted vs measured', 'Color', 'w', 'Position', [60 60 720 640]); hold on; grid on; box on
top = 42; fill([0 top top 0], [0 0.7*top 1.3*top 0], [0.5 0.5 0.5], 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'DisplayName', '\pm30%')
plot([0 top], [0 top], 'k-', 'DisplayName', 'perfect agreement')
plot(data.heat_flux_MWm2, data.model_before_MWm2, 'o', 'Color', [0.12 0.47 0.71], 'DisplayName', 'UAH, without the corrections')
plot(data.heat_flux_MWm2, data.model_MWm2, 'o', 'Color', [0.12 0.47 0.71], 'MarkerFaceColor', [0.12 0.47 0.71], 'DisplayName', 'UAH, current model')
plot(purdue.heat_flux_MWm2, purdue.model_before_MWm2, 's', 'Color', [0.85 0.33 0.1], 'MarkerSize', 8, 'DisplayName', 'Purdue, without the corrections')
plot(purdue.heat_flux_MWm2, purdue.model_MWm2, 's', 'Color', [0.85 0.33 0.1], 'MarkerFaceColor', [0.85 0.33 0.1], 'MarkerSize', 8, 'DisplayName', 'Purdue, current model')
axis equal; xlim([0 top]); ylim([0 top]); legend('Location', 'northwest')
xlabel('measured heat flux [MW/m^2]'); ylabel('predicted heat flux [MW/m^2]'); title('Two hot-fired engines, no tuning')
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile(this_folder, 'results', '11_validation_parity.png'), 'Resolution', 150);

% ---------------- numbers
error_of = @(rows, reference) 100*(data.model_MWm2(rows)./reference(rows) - 1);
fprintf('\nModel vs. measured heat flux, stations 2-8 (model with 600 K wall, not tuned)\n');
fprintf('%9s %11s %11s %10s %13s %15s %12s %12s\n', 'kg/m2s', 'meas mean', 'model mean', 'error', 'station 2', 'stations 3-8', 'p meas kPa', 'p model kPa');
for test = 1:numel(mass_fluxes)
    rows = data.mass_flux_kgm2s == mass_fluxes(test);
    fprintf('%9.0f %11.1f %11.1f %9.0f%% %12.0f%% %14.0f%% %12.0f %12.0f\n', mass_fluxes(test), mean(data.heat_flux_MWm2(rows)), mean(data.model_MWm2(rows)), ...
        100*(mean(data.model_MWm2(rows))/mean(data.heat_flux_MWm2(rows)) - 1), error_of(rows & data.station == 2, data.heat_flux_MWm2), ...
        mean(error_of(rows & data.station > 2, data.heat_flux_MWm2)), mean(data.chamber_pressure_kPa(rows)), model_pressure_kPa(test));
end
everything = true(height(data), 1);
inside = data.model_MWm2 >= data.heat_flux_MWm2 - data.err_low_MWm2 & data.model_MWm2 <= data.heat_flux_MWm2 + data.err_high_MWm2;
band_overlap = data.model_high_MWm2 >= data.heat_flux_MWm2 - data.err_low_MWm2 & data.model_low_MWm2 <= data.heat_flux_MWm2 + data.err_high_MWm2;
fprintf('\nAll %d points: mean error %.0f%%, mean |error| %.0f%%, %d inside the error bars (%d if the model band is counted)\n', ...
    height(data), mean(error_of(everything, data.heat_flux_MWm2)), mean(abs(error_of(everything, data.heat_flux_MWm2))), nnz(inside), nnz(band_overlap));
fprintf('Against the conference-paper values: mean error %.0f%%, mean |error| %.0f%%\n', ...
    mean(error_of(everything, data.conference_heat_flux_MWm2)), mean(abs(error_of(everything, data.conference_heat_flux_MWm2))));
fit_measured = polyfit(log(data.mass_flux_kgm2s), log(data.heat_flux_MWm2), 1); fit_model = polyfit(log(data.mass_flux_kgm2s), log(data.model_MWm2), 1);
fprintf('Heat flux grows with mass flux to the power %.2f (measured) and %.2f (model)\n', fit_measured(1), fit_model(1));
writetable(data, fullfile(this_folder, 'results', 'validation.csv'));
fprintf('\nMean error                 without the corrections   current model\n');
fprintf('  UAH, thesis values      %14.0f%% %19.0f%%\n', mean(100*(data.model_before_MWm2./data.heat_flux_MWm2 - 1)), mean(100*(data.model_MWm2./data.heat_flux_MWm2 - 1)));
fprintf('  UAH, conference values  %14.0f%% %19.0f%%\n', mean(100*(data.model_before_MWm2./data.conference_heat_flux_MWm2 - 1)), mean(100*(data.model_MWm2./data.conference_heat_flux_MWm2 - 1)));
fprintf('  Purdue, tests 52-58     %14.0f%% %19.0f%%\n', mean(100*(purdue.model_before_MWm2./purdue.heat_flux_MWm2 - 1)), mean(100*(purdue.model_MWm2./purdue.heat_flux_MWm2 - 1)));
writetable(purdue, fullfile(this_folder, 'results', 'validation_purdue.csv'));

% ---------------- chamber pressure and the sonic-exit check
published_kPa = arrayfun(@(flux) mean(data.chamber_pressure_kPa(data.mass_flux_kgm2s == flux)), mass_fluxes); if_gauge_kPa = published_kPa + 101.325;
fprintf('\nUAH chamber pressure [kPa]\n%9s %12s %12s %12s %14s %14s\n', 'kg/m2s', 'exit margin', 'model total', 'model port', 'published', 'if gauge, abs');
fprintf('%9.0f %12.2f %12.0f %12.0f %14.0f %14.0f\n', [mass_fluxes, exit_margin, model_pressure_kPa, port_pressure_kPa, published_kPa, if_gauge_kPa]');
fprintf('  exit margin: 1 or more = sonic against 101 kPa. Mean error of the model total: %+.0f%% as published, %+.0f%% if gauge\n', ...
    100*mean(model_pressure_kPa./published_kPa - 1), 100*mean(model_pressure_kPa./if_gauge_kPa - 1));
writetable(table(mass_fluxes, exit_margin, model_pressure_kPa, port_pressure_kPa, published_kPa, if_gauge_kPa, wall_loss_percent), fullfile(this_folder, 'results', 'validation_pressure_uah.csv'));

pressures = readtable(fullfile(this_folder, 'validation', 'purdue_pressure.csv'));
[pressures.exit_margin, pressures.model_total_psia, pressures.model_port_psia] = deal(nan(height(pressures), 1));
for test = 1:height(pressures)
    inputs = rdeInputs('outer_diameter_mm', 1.6*25.4, 'annulus_gap_mm', 0.14*25.4, 'chamber_length_mm', 25.4, 'number_of_waves', 1, ...
        'ox_fuel_ratio', pressures.ox_fuel_ratio(test), 'total_mass_flow_kgs', pressures.mass_flow_lbms(test)*0.45359237);
    engine = rdeEngineState(inputs, inputs.fuel_injection_temp_K);
    wave = rdeWaveHeatFlux(inputs, engine, pressures.ctap_position_in(test)*0.0254, 600);
    pressures.exit_margin(test) = engine.exit_check.choking_margin; pressures.model_total_psia(test) = engine.chamber_pressure/6894.757; pressures.model_port_psia(test) = wave.avg_pressure/6894.757;
end
fprintf('\nPurdue chamber pressure [psia]\n%9s %12s %12s %12s %14s\n', 'test', 'exit margin', 'model total', 'model port', 'measured');
fprintf('%9.0f %12.2f %12.0f %12.0f %14.0f\n', [pressures.test, pressures.exit_margin, pressures.model_total_psia, pressures.model_port_psia, pressures.ctap_psia]');
fprintf('  Mean error of the model total: %+.0f%%, mean |error| %.0f%%\n', 100*mean(pressures.model_total_psia./pressures.ctap_psia - 1), 100*mean(abs(pressures.model_total_psia./pressures.ctap_psia - 1)));
writetable(pressures, fullfile(this_folder, 'results', 'validation_pressure_purdue.csv'));

function inputs = setSwitches(inputs, state)
inputs.channel_turbulence = state; inputs.conserve_axial_mass_flow = state; inputs.include_wall_heat_loss = state;
end
