function calibration = rdeCalibrate(inputs, data, fit_spec)
% RDECALIBRATE  Tune the heat-transfer model to measured thermocouple data.
%
%   C = rdeCalibrate(in, data)                      fits gas_heat_transfer_coeff_multiplier
%   C = rdeCalibrate(in, data, {'gas_heat_transfer_coeff_multiplier', 0.3, 3})
%
% data (see rdeLoadTC.m):
%   t [s] (0 = ignition), T [K] (one column per thermocouple),
%   thermocouple_depths_mm (depth of each TC below the gas-side surface),
%   thermocouple_position_mm (TC axial position from the injector), burn_time_s (burn duration)
%
% The model is run with the test's burn time, TC position and depths, and the
% input in fitwhat is adjusted (golden-section search, fminbnd) until the RMS
% difference between predicted and measured TC temperatures is smallest.
% Each model evaluation uses fast numerics (~20-40 s).
%
% Output C: best value, rms_error_K, the model histories at the best value, and the
% two-thermocouple surface temperature / heat flux from the data (if >= 2 TCs).

if nargin < 3, fit_spec = {'gas_heat_transfer_coeff_multiplier', 0.3, 3.0}; end
inputs.burn_time_s = data.burn_time_s;
inputs.thermocouple_depths_mm = data.thermocouple_depths_mm(:)';
inputs.thermocouple_position_mm = data.thermocouple_position_mm;
inputs.simulation_time_s = max(data.time(end), data.burn_time_s) + 0.05;
fast_settings = {'make_plots', false, 'save_results', false, 'verbose', false, 'number_of_cycle_points', 400, 'time_step_s', 4e-3};
for setting = 1:2:numel(fast_settings), inputs.(fast_settings{setting}) = fast_settings{setting+1}; end
parameter_name = fit_spec{1};
model_runs = 0;
fprintf('Calibrating %s against %d thermocouple(s), %d samples...\n', parameter_name, size(data.temperature, 2), numel(data.time));
objective = @(value) rmsErr(value);
[best_value, best_rms] = fminbnd(objective, fit_spec{2}, fit_spec{3}, optimset('TolX', 0.01));
[~, model_temps] = rmsErr(best_value);
calibration.parameter = parameter_name; calibration.value = best_value; calibration.rms_error_K = best_rms; calibration.evaluations = model_runs;
calibration.time = data.time; calibration.measured_temps = data.temperature; calibration.model_temps = model_temps; calibration.thermocouple_depths_mm = data.thermocouple_depths_mm;
fprintf('Best %s = %.3f  (RMS error %.1f K after %d model runs)\n', parameter_name, best_value, best_rms, model_runs);
if size(data.temperature, 2) >= 2
    calibration.two_thermocouple_estimate = rdeTwoTC(data.time, data.temperature(:, 1), data.temperature(:, 2), data.thermocouple_depths_mm(1), data.thermocouple_depths_mm(2), ...
        inputs.wall_material_chamber, max(0.02, 10*median(diff(data.time))));
end

    function [rms_error, model_temps] = rmsErr(value)
        model_runs = model_runs + 1;
        trial_inputs = inputs; trial_inputs.(parameter_name) = value;
        results = runRDE(trial_inputs);
        heatsink = results.heatsink; outer_wall = heatsink(strcmp({heatsink.name}, 'chamber outer wall'));
        tc_station = results.thermocouple_station;
        model_temps = zeros(size(data.temperature));
        for thermocouple = 1:size(data.temperature, 2)
            model_temps(:, thermocouple) = interp1(outer_wall.time, squeeze(outer_wall.thermocouple_temps_test(tc_station, :, thermocouple)), data.time, 'linear', 'extrap');
        end
        valid = isfinite(data.temperature);
        rms_error = sqrt(mean((model_temps(valid) - data.temperature(valid)).^2));
        fprintf('  %s = %.3f -> RMS %.1f K\n', parameter_name, value, rms_error);
    end
end
