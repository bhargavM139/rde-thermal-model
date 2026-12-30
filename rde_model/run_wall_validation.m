%% run_wall_validation  Two more published tests, besides run_validation  (about 1 minute)
%
%   1  Wall temperatures over time. D. Lim (PhD, Purdue, 2019) buried thermocouples at four depths in
%      the copper wall of a kerosene/oxygen RDE. The heat flux he worked out for test 78 is fed to
%      the conduction solver and the temperatures compared with his thermocouples. This checks the
%      conduction, not the predicted heat flux: that flux was itself fitted to the same thermocouples,
%      and no kerosene model is involved.
%   2  Heat flux of NASA's water-cooled methane/oxygen MARLEN engine (Petty et al., NTRS 20240015494):
%      31 inner-body heat loads at 170-745 psia, compared at equal chamber pressure.
%
% Results: results\18_wall_temperatures_measured.png, 19_nasa_heat_flux.png, wall_validation.mat

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath')); addpath(this_folder, fullfile(this_folder, '..', 'support'));
output_folder = fullfile(this_folder, 'results'); if ~exist(output_folder, 'dir'), mkdir(output_folder); end
data_folder = fullfile(this_folder, 'validation'); warning_state = warning('off', 'all');
palette = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 130 90 200]/255; inch = 0.0254; BTU_per_in2 = 1055.06/inch^2/1e6;      % BTU/(s in^2) -> MW/m^2

%% 1  buried thermocouples
table78 = readmatrix(fullfile(data_folder, 'purdue_lim_test78.csv')); time = table78(:, 1); measured = table78(:, 2:5); flux = table78(:, 6);
lead = 0.4;                                      % ignition was 0.4 s before the first plotted point; the flux there is not published
lead_flux = 0.6;                                 % MW/m2, the constant value that gives about the measured temperatures at the first point
depths_mm = [0.063 0.126 0.189 0.314]*25.4; radius = 0.0986/2; thickness = 0.0332;                 % thesis: 98.6 mm bore, 211 nodes 0.157 mm apart
inputs = rdeInputs('time_step_s', 2e-3, 'simulation_time_s', lead + 3.5, 'burn_time_s', lead + 3.5, 'initial_temp_K', 288.7, 'thermocouple_depths_mm', depths_mm);
one = ones(3, 1);
body = struct('name', 'outer', 'side', 'outer', 'material', 'C110', 'axial_position', [0; 0.025; 0.05], 'axial_cell_length', 0.025*one, 'surface_length', 0.025*one, ...
    'heated_radius', radius*one, 'far_radius', (radius + thickness)*one, 'segment', one, 'trial_wall_temps', [300 1000], ...
    'avg_heat_transfer_coeff', ones(3, 2), 'adiabatic_wall_temp', 1e6*ones(3, 2), 'far_side_convection', true, 'base', []);       % h = 1, T = 1e6 K: a set 1 MW/m2
body.segment_names = {'chamber outer wall'}; body.segment_kinds = {'shell'};
body.heating_history = [0, lead_flux; lead - 1e-3, lead_flux; lead + time, flux];
wall = rdeHeatSink2D(inputs, body); predicted = interp1(wall.time - lead, squeeze(wall.thermocouple_temps(2, :, :)), time);
transient.time = time; transient.measured = measured; transient.predicted = predicted; transient.depths_mm = depths_mm; transient.mean_abs_error_K = mean(abs(predicted - measured));
fprintf('Buried thermocouples, Purdue test 78 (heat flux given)\n%10s %14s %14s %18s\n', 'depth mm', 'peak measured', 'peak model', 'mean abs error K');
fprintf('%10.1f %14.0f %14.0f %18.1f\n', [depths_mm; max(measured); max(predicted); transient.mean_abs_error_K]);
fig = figure('Name', 'Measured wall temperatures', 'Color', 'w', 'Position', [60 60 820 520], 'Visible', 'off'); hold on; grid on
for k = 1:4
    plot(time, predicted(:, k), '-', 'Color', palette(k, :), 'LineWidth', 2, 'DisplayName', sprintf('model, %.1f mm deep', depths_mm(k)))
    plot(time(1:3:end), measured(1:3:end, k), 'o', 'Color', palette(k, :), 'MarkerSize', 5, 'DisplayName', 'measured')
end
xlabel('time [s], from the first published point (0.4 s after ignition)'); ylabel('copper temperature [K]'); legend('Location', 'southeast', 'NumColumns', 2, 'Box', 'off')
title({'Thermocouples inside an RDE wall vs. the conduction solver', 'Purdue test 78 (Lim, 2019); the published heat flux is the input'}); finish(fig, output_folder, '18_wall_temperatures_measured');

%% 2  NASA heat loads
nasa = readtable(fullfile(data_folder, 'nasa_marlen_inner_body.csv'));
nasa.flux_high_MWm2 = nasa.heat_load_BTUs./nasa.chamber_area_in2*BTU_per_in2;     % all heat on the chamber length: reads high, some of it entered the nozzle plug
nasa.flux_low_MWm2 = nasa.heat_load_BTUs./nasa.total_area_in2*BTU_per_in2;        % spread over chamber + plug: reads low
gap = 0.2; mean_diameter = 5.93/pi;              % inch: report 20240013951 gives the mean circumference and a smallest gap of 0.2 in; checked at 0.112 and 0.285 in, no real change
flows = [0.4 0.9 1.6 2.4]; lengths = unique(nasa.chamber_length_in)'; model = struct([]);
for length_index = 1:numel(lengths)
    for flow_index = 1:numel(flows)
        feed_psi = 1500*flows(flow_index);       % feed pressure well above chamber pressure
        inputs = rdeInputs('outer_diameter_mm', (mean_diameter + gap)*25.4, 'annulus_gap_mm', gap*25.4, 'chamber_length_mm', lengths(length_index)*25.4, 'number_of_waves', 5, ...
            'ox_fuel_ratio', 3.5, 'total_mass_flow_kgs', flows(flow_index), 'injector.reference_ox_manifold_psi', feed_psi, 'injector.reference_fuel_manifold_psi', feed_psi);
        engine = rdeEngineState(inputs, inputs.fuel_injection_temp_K); wave = rdeWaveHeatFlux(inputs, engine, linspace(0, engine.chamber_length, 40)', 600);
        model(length_index).pressure_psia(flow_index) = wave.avg_pressure(1)/6894.76; model(length_index).flux_MWm2(flow_index) = mean(wave.avg_heat_flux)/1e6;
    end
    rows = nasa.chamber_length_in == lengths(length_index);
    nasa.model_MWm2(rows) = exp(interp1(log(model(length_index).pressure_psia), log(model(length_index).flux_MWm2), log(nasa.chamber_pressure_psia(rows)), 'linear', 'extrap'));
end
ratio_high = nasa.flux_high_MWm2./nasa.model_MWm2; ratio_low = nasa.flux_low_MWm2./nasa.model_MWm2;
power_measured = polyfit(log(nasa.chamber_pressure_psia), log(nasa.flux_high_MWm2), 1); power_model = polyfit(log(nasa.chamber_pressure_psia), log(nasa.model_MWm2), 1);
fprintf('\nNASA MARLEN, %d tests: measured / model heat flux = %.2f (chamber area) or %.2f (chamber + plug area)\n', height(nasa), exp(mean(log(ratio_high))), exp(mean(log(ratio_low))));
fprintf('growth with chamber pressure: measured p^%.2f, model p^%.2f\n', power_measured(1), power_model(1));
fig = figure('Name', 'NASA heat flux', 'Color', 'w', 'Position', [60 60 1150 480], 'Visible', 'off'); tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on; grid on
for k = 1:numel(lengths)
    rows = nasa.chamber_length_in == lengths(k); [~, order] = sort(model(k).pressure_psia);
    plot(model(k).pressure_psia(order), model(k).flux_MWm2(order), '-', 'Color', palette(k, :), 'LineWidth', 1.6, 'HandleVisibility', 'off')
    plot(nasa.chamber_pressure_psia(rows), nasa.flux_high_MWm2(rows), 'o', 'Color', palette(k, :), 'MarkerFaceColor', palette(k, :), 'DisplayName', sprintf('%.1f in chamber', lengths(k)))
end
set(gca, 'XScale', 'log', 'YScale', 'log'); xlim([150 800]); ylim([8 150]); xticks([150 200 300 400 600 800]); yticks([10 20 50 100]); legend('Location', 'northwest', 'Box', 'off')
xlabel('chamber pressure [psia]'); ylabel('mean inner-wall heat flux [MW/m^2]'); title({'NASA MARLEN engine', 'points measured, lines model'})
nexttile; hold on; grid on
uah = readtable(fullfile(data_folder, 'uah_rdre_straight.csv')); [fluxes, ~, group] = unique(uah.mass_flux_kgm2s); uah_mean = accumarray(group, uah.heat_flux_MWm2, [], @mean);
purdue = readtable(fullfile(data_folder, 'purdue_rdre.csv')); purdue_area = pi/4*(1.6^2 - (1.6 - 0.28)^2)*inch^2;
nasa_flow = interp1(log(model(lengths == 2).pressure_psia), log(flows), log(nasa.chamber_pressure_psia), 'linear', 'extrap'); nasa_area = pi*mean_diameter*gap*inch^2;
plot(fluxes, uah_mean, 'o', 'Color', palette(1, :), 'MarkerFaceColor', palette(1, :), 'DisplayName', 'UAH, 76.8 mm')
plot(purdue.mass_flow_lbms*0.45359237/purdue_area, purdue.heat_flux_MWm2, 's', 'Color', palette(2, :), 'MarkerFaceColor', palette(2, :), 'DisplayName', 'Purdue, 1.6 in')
plot(exp(nasa_flow)/nasa_area, nasa.flux_high_MWm2, 'd', 'Color', palette(3, :), 'MarkerFaceColor', palette(3, :), 'DisplayName', 'NASA, 2 in (flow estimated from pressure)')
set(gca, 'XScale', 'log', 'YScale', 'log'); xlim([80 4000]); ylim([4 60]); xticks([100 300 1000 3000]); yticks([5 10 20 50]); legend('Location', 'southeast', 'Box', 'off')
xlabel('propellant mass flux [kg/m^2s]'); ylabel('measured mean wall heat flux [MW/m^2]'); title({'Three methane/oxygen engines', 'the measurements themselves disagree'}); finish(fig, output_folder, '19_nasa_heat_flux');
warning(warning_state); save(fullfile(output_folder, 'wall_validation.mat'), 'transient', 'nasa', 'model');

function finish(fig, output_folder, name)
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile(output_folder, [name '.png']), 'Resolution', 130);
end
