%% run_calibration  Match the model to your thermocouple data (takes ~5 minutes)
%
% AFTER A HOT FIRE:
%   1) Save the thermocouple data as a CSV: time [s], TC1, TC2 (header row OK)
%   2) Fill in the four lines under "YOUR TEST" below and set use_fake_data = false
%   3) Run this script. It prints the best gas_heat_transfer_coeff_multiplier; put that number into
%      rdeInputs.m (inputs.gas_heat_transfer_coeff_multiplier) and every later prediction is calibrated.
%
% UNTIL THEN it makes fake data from the model with gas_heat_transfer_coeff_multiplier = 1.25 plus
% thermocouple noise, and checks that the calibration finds 1.25 again.

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath'));
cd(this_folder)
addpath(this_folder, fullfile(this_folder, '..', 'support'));
if ~exist('results', 'dir'), mkdir('results'); end

use_fake_data = true;

% ---------------- YOUR TEST
thermocouple_file   = 'my_test.csv';   % CSV: time [s], TC1, TC2
thermocouple_depths = [3 6];           % depth of each TC below the gas-side surface [mm]
thermocouple_position      = 10.0;            % TC axial position from the injector face [mm]
burn_time = 1.0;             % how long the engine fired [s]
thermocouple_units  = 'F';             % 'K', 'C' or 'F'
t_ignite  = 0;               % time in the file when the engine lit [s]

inputs = rdeInputs();            % your engine (edit rdeInputs.m)

if use_fake_data
    fprintf('Making fake thermocouple data with gas_heat_transfer_coeff_multiplier = 1.25 ...\n');
    fake_inputs = rdeInputs('gas_heat_transfer_coeff_multiplier', 1.25, 'thermocouple_depths_mm', thermocouple_depths, 'thermocouple_position_mm', thermocouple_position, ...
        'burn_time_s', burn_time, 'simulation_time_s', 1.5, 'make_plots', false, 'save_results', false, 'verbose', false);
    results = runRDE(fake_inputs);
    outer_wall = results.heatsink(1); tc_station = results.thermocouple_station;
    time = (0:0.005:1.5)';
    temps = zeros(numel(time), numel(thermocouple_depths));
    rng(1);
    for thermocouple = 1:numel(thermocouple_depths)
        temps(:, thermocouple) = interp1(outer_wall.time, squeeze(outer_wall.thermocouple_temps_test(tc_station, :, thermocouple)), time) + 2*randn(size(time));   % +/-2 K TC noise
    end
    writematrix([time, temps*1.8 - 459.67], fullfile('results', 'fake_tc_data.csv'));      % saved in F, like a DAQ file
    thermocouple_file = fullfile('results', 'fake_tc_data.csv'); thermocouple_units = 'F';
end

data = rdeLoadTC(thermocouple_file, thermocouple_depths, thermocouple_position, burn_time, thermocouple_units, t_ignite);
calibration = rdeCalibrate(inputs, data);                         % fits inputs.gas_heat_transfer_coeff_multiplier
save(fullfile('results', 'calibration.mat'), 'calibration');

% ---------------- plots
fig = figure('Name', 'Calibration', 'Color', 'w', 'Position', [100 100 1100 420]);
subplot(1, 2, 1); hold on; grid on
colors = lines(size(calibration.measured_temps, 2));
for thermocouple = 1:size(calibration.measured_temps, 2)
    plot(calibration.time, calibration.measured_temps(:, thermocouple), '.', 'Color', colors(thermocouple,:), 'MarkerSize', 5, 'DisplayName', sprintf('measured, %.1f mm deep', calibration.thermocouple_depths_mm(thermocouple)))
    plot(calibration.time, calibration.model_temps(:, thermocouple), '-', 'Color', colors(thermocouple,:), 'LineWidth', 1.6, 'DisplayName', sprintf('model, %.1f mm deep', calibration.thermocouple_depths_mm(thermocouple)))
end
xline(burn_time, 'k:', 'flame off', 'HandleVisibility', 'off')
xlabel('time since ignition [s]'); ylabel('T [K]'); legend('Location', 'southeast')
title(sprintf('Calibrated: hg\\_multiplier = %.2f (RMS %.1f K)', calibration.value, calibration.rms_error_K))
if isfield(calibration, 'two_thermocouple_estimate')
    subplot(1, 2, 2); hold on; grid on
    yyaxis left;  plot(calibration.two_thermocouple_estimate.time, calibration.two_thermocouple_estimate.surface_temperature, 'LineWidth', 1.5); ylabel('surface temperature T_0 [K]')
    yyaxis right; plot(calibration.two_thermocouple_estimate.time, calibration.two_thermocouple_estimate.surface_heat_flux/1e6, 'LineWidth', 1.5); ylabel('heat flux q_0 [MW/m^2]')
    xline(burn_time, 'k:', 'flame off')
    xlabel('time since ignition [s]'); title('From the two thermocouples (rdeTwoTC)')
end
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile('results', '9_calibration.png'), 'Resolution', 130);
fprintf('\nPut this in rdeInputs.m:   inputs.gas_heat_transfer_coeff_multiplier = %.2f;\n', calibration.value);
