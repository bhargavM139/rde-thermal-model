%% run_verification  Are the wall-temperature equations solved correctly?  (takes about 1-2 minutes)
%
%   1  the conduction solvers against problems with exact answers (rdeExactChecks)
%   2  energy balance of the engine walls: gas heat in = heat stored + heat lost outside
%   3  time-step, radial-grid and axial-grid convergence of the engine wall temperatures
%
% This checks the arithmetic, not the physics: how well the predicted heat flux agrees
% with real engines is a separate question (run_validation).
% Results print to the Command Window and go to results\verification.mat and
% results\14_verification.png.

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath'));
addpath(this_folder, fullfile(this_folder, '..', 'support'));
inputs = rdeInputs('make_plots', false, 'save_results', false, 'verbose', false);     % your design

%% 1 exact answers
exact_checks = rdeExactChecks(inputs.time_step_s, inputs.number_of_radial_cells);
fprintf('Conduction solver against exact answers (default time step and grid)\n');
for check = exact_checks
    fprintf('  %-40s largest error %.2f K (%.2f%% of the temperature rise)\n', check.name, check.max_error_K, check.max_error_percent);
end

%% 2 energy balance of the full test (burn, then heat soak)
nominal = runRDE(inputs);
fprintf('\nEnergy balance over the whole test\n  %-36s %10s %10s %10s %10s %14s\n', 'body', 'in [kJ]', 'stored', 'lost', 'residual', 'worst residual');
for energy = nominal.energy_balance
    fprintf('  %-36s %10.2f %10.2f %10.3f %10.3f %13.3f%%\n', energy.name, energy.gas_heat_in(end)/1e3, energy.stored(end)/1e3, ...
        (energy.outside_loss(end) + energy.joint_loss(end))/1e3, energy.residual(end)/1e3, 100*energy.residual_fraction);
end

%% 3 convergence at burn end (same gas-side heating; only the conduction is repeated)
burn_inputs = inputs; burn_inputs.simulation_time_s = inputs.burn_time_s;
time_steps = inputs.time_step_s*[4 2 1 0.5];
cell_counts = round(inputs.number_of_radial_cells*[0.25 0.5 1 2]);
station_counts = round(inputs.number_of_chamber_stations*[0.5 1 2]);
[by_time_step, by_cells] = deal(cell(1, numel(time_steps))); by_stations = cell(1, numel(station_counts));
for index = 1:numel(time_steps)
    trial = burn_inputs; trial.time_step_s = time_steps(index);
    by_time_step{index} = wallResults(rdeHeatSink2D(trial, nominal.heatsink_bodies));
end
for index = 1:numel(cell_counts)
    trial = burn_inputs; trial.number_of_radial_cells = cell_counts(index); trial.time_step_s = 2*inputs.time_step_s;
    trial.first_radial_cell_um = inputs.first_radial_cell_um*inputs.number_of_radial_cells/cell_counts(index);     % refine every cell, not just the far ones
    by_cells{index} = wallResults(rdeHeatSink2D(trial, nominal.heatsink_bodies));
end
for index = 1:numel(station_counts)                       % the heating is recomputed at every station, so this is the whole model
    trial = burn_inputs; trial.number_of_chamber_stations = station_counts(index); trial.time_step_s = 2*inputs.time_step_s;
    trial.number_of_nozzle_stations = round(inputs.number_of_nozzle_stations*station_counts(index)/inputs.number_of_chamber_stations);
    result = runRDE(trial); by_stations{index} = wallResults(result.heatsink);
end
[~, wall_names] = wallResults(nominal.heatsink);
time_step_table = report('Time step [ms]', 1e3*time_steps, by_time_step, wall_names);
cell_table = report('Radial cells', cell_counts, by_cells, wall_names);
station_table = report('Stations along the chamber', station_counts, by_stations, wall_names);

%% figure
ink = [25 25 25]/255; muted = [102 102 102]/255; palette = [37 125 224; 244 114 48; 0 184 148; 242 166 0]/255; markers = 'osd^';
fig = figure('Name', 'Verification', 'Color', 'w', 'Position', [80 80 1100 800], 'Visible', 'off');
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on; grid on
check = exact_checks(1); plot(1e3*check.radius, check.exact, '-', 'Color', palette(1, :), 'LineWidth', 2, 'DisplayName', 'exact')
plot(1e3*check.radius(1:2:end), check.model(1:2:end), 'o', 'Color', palette(2, :), 'LineWidth', 1.2, 'DisplayName', 'model')
xlabel('radius [mm]'); ylabel('temperature after 1 s [K]'); legend('Location', 'northwest', 'Box', 'off')
title({'Solid cylinder: model vs exact answer', sprintf('largest error %.2f K', check.max_error_K)})
panels = {1e3*time_steps, time_step_table, 'time step [ms]', 'Time step'; cell_counts, cell_table, 'radial cells', 'Radial grid'; ...
    station_counts, station_table, 'stations along the chamber', 'Axial grid'};
for panel = 1:3
    nexttile; hold on; grid on
    for wall = 1:numel(wall_names)
        loglog(panels{panel, 1}(1:end-1), max(abs(panels{panel, 2}(1:end-1, wall) - panels{panel, 2}(end, wall)), 1e-3), ['-' markers(1 + mod(wall - 1, 4))], ...
            'Color', palette(1 + mod(wall - 1, 4), :), 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', palette(1 + mod(wall - 1, 4), :), 'DisplayName', wall_names{wall})
    end
    set(gca, 'XScale', 'log', 'YScale', 'log', 'XTick', sort(panels{panel, 1}(1:end-1))); axis padded; xlabel(panels{panel, 3}); ylabel('change from the finest run [K]'); legend('Location', 'best', 'Box', 'off')
    title({[panels{panel, 4} ' convergence'], 'surface temperature at burn end'})
end
set(findall(fig, 'Type', 'axes'), 'XColor', muted, 'YColor', muted, 'GridColor', [0.75 0.75 0.75]); set(findall(fig, 'Type', 'text'), 'Color', ink);
try, theme(fig, 'light'); catch, end
output_folder = fullfile(this_folder, 'results'); if ~exist(output_folder, 'dir'), mkdir(output_folder); end
exportgraphics(fig, fullfile(output_folder, '14_verification.png'), 'Resolution', 130);
energy_balance = nominal.energy_balance;
save(fullfile(output_folder, 'verification.mat'), 'exact_checks', 'energy_balance', 'time_steps', 'time_step_table', 'cell_counts', 'cell_table', 'station_counts', 'station_table', 'wall_names');

function [temps, names] = wallResults(heatsink)
% hottest point of each piece, plus the spike halfway along (its tip is far harder to resolve)
temps = arrayfun(@(piece) max(piece.surface_temp(:, piece.burn_end_index)), heatsink);
names = {heatsink.name}; names(strcmp({heatsink.kind}, 'spike')) = {'spike, hottest point'};
spike = heatsink(strcmp({heatsink.kind}, 'spike'));
if ~isempty(spike)
    halfway = heatsink(1).axial_position(end) + 0.5*(spike(1).axial_position(end) - heatsink(1).axial_position(end));
    temps(end+1) = interp1(spike(1).axial_position, spike(1).surface_temp(:, spike(1).burn_end_index), halfway); names{end+1} = 'spike, halfway along';
end
end

function peaks = report(label, settings, results, wall_names)
peaks = vertcat(results{:});
fprintf('\n%s: surface temperature at burn end [K]\n  %10s', label, ''); fprintf(' %22s', wall_names{:}); fprintf('\n');
for row = 1:numel(settings), fprintf('  %10.4g', settings(row)); fprintf(' %22.2f', peaks(row, :)); fprintf('\n'); end
end
