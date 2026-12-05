function study = rdeUncertainty(inputs, uncertain_inputs)
% RDEUNCERTAINTY  How much the results depend on the inputs we had to guess.
%
%   U = rdeUncertainty(in)            default list of uncertain inputs
%   U = rdeUncertainty(in, spec)      spec = {name, low, high; ...}
%
% Runs the model at the nominal inputs, then with each uncertain input at its
% low and at its high value (one at a time), then with every input pushed to
% whichever end made the outer wall hotter (worst case) and cooler (best
% case). Uses faster numerics than a normal run (no plots, coarser time step).
%
% Output U: table T (one row per run), sens (low/high effect of each input
% on each result), range (min/max of each result over all runs).

if nargin < 2
    uncertain_inputs = {
        'wave_speed_fraction',   0.75, 0.95   % measured RDEs 0.8-0.9 of CJ
        'pressure_decay_time_fraction',   0.06, 0.15   % shape of the pressure decay behind the wave
        'boundary_layer_transition_Re',  3e5,  3e6    % where the boundary layer behind the wave turns turbulent
        'gas_heat_transfer_coeff_multiplier',     0.7,  1.3    % heat-transfer model uncertainty (+/-30%)
        'number_of_waves',           1,    2      % one or two waves
        'fill_mixing_layer_fraction',  0.05, 0.4    % mixing layer at the top of the fresh-propellant layer
        'gas_emissivity',    0.03, 0.12   % gas radiation
        };
end
fast_settings = {'make_plots', false, 'save_results', false, 'verbose', false, ...
    'number_of_cycle_points', 400, 'time_step_s', 4e-3, 'number_of_radial_cells', 25, 'simulation_time_s', max(inputs.burn_time_s + 0.8, 1.5)};
base_inputs = inputs;
for setting = 1:2:numel(fast_settings), base_inputs.(fast_settings{setting}) = fast_settings{setting+1}; end

result_names = {'outer wall T at burn end [K]', 'center body T at burn end [K]', ...
    'outer wall reaches limit [s]', 'chamber avg heat flux [MW/m2]', ...
    'TC 1 peak [K]', 'outer wall peak stress [MPa]', 'firings to cracking', 'thrust [lbf]'};
run_labels = {}; all_values = [];
fprintf('Uncertainty study: %d model runs (about 20-30 s each)\n', 3 + 2*size(uncertain_inputs, 1));
[run_labels{end+1}, all_values(end+1, :)] = one(base_inputs, {}, 'nominal');
input_count = size(uncertain_inputs, 1);
low_high = zeros(input_count, 2, numel(result_names));
for input_index = 1:input_count
    for end_index = 1:2
        [run_labels{end+1}, values] = one(base_inputs, {uncertain_inputs{input_index, 1}, uncertain_inputs{input_index, 1 + end_index}}, sprintf('%s = %g', uncertain_inputs{input_index, 1}, uncertain_inputs{input_index, 1 + end_index})); %#ok<AGROW>
        all_values(end+1, :) = values; %#ok<AGROW>
        low_high(input_index, end_index, :) = values;
    end
end
% worst / best combinations (by outer wall temperature)
hot_side = {}; cool_side = {};
for input_index = 1:input_count
    [~, hot_end] = max(low_high(input_index, :, 1)); cool_end = 3 - hot_end;
    hot_side = [hot_side, {uncertain_inputs{input_index, 1}, uncertain_inputs{input_index, 1 + hot_end}}]; %#ok<AGROW>
    cool_side  = [cool_side,  {uncertain_inputs{input_index, 1}, uncertain_inputs{input_index, 1 + cool_end}}]; %#ok<AGROW>
end
[run_labels{end+1}, all_values(end+1, :)] = one(base_inputs, hot_side, 'all hot-side values');
[run_labels{end+1}, all_values(end+1, :)] = one(base_inputs, cool_side,  'all cool-side values');

study.results_table = array2table(all_values, 'VariableNames', matlab.lang.makeValidName(result_names), 'RowNames', run_labels);
study.result_names = result_names; study.uncertain_inputs = uncertain_inputs; study.low_high_results = low_high; study.nominal = all_values(1, :);
study.range = [min(all_values, [], 1); max(all_values, [], 1)];

fprintf('\n%-34s %12s %12s %12s\n', 'result', 'lowest', 'nominal', 'highest');
for setting = 1:numel(result_names)
    fprintf('%-34s %12s %12s %12s\n', result_names{setting}, fmt(study.range(1, setting)), fmt(all_values(1, setting)), fmt(study.range(2, setting)));
end
fprintf('\nWhich guessed input matters most for the outer wall temperature (K change low -> high):\n');
[~, order] = sort(abs(low_high(:, 2, 1) - low_high(:, 1, 1)), 'descend');
for input_index = order'
    fprintf('  %-18s %g -> %g : %+.0f K\n', uncertain_inputs{input_index, 1}, uncertain_inputs{input_index, 2}, uncertain_inputs{input_index, 3}, low_high(input_index, 2, 1) - low_high(input_index, 1, 1));
end
end

function [label, values] = one(base_inputs, overrides, label)
inputs = base_inputs;
for setting = 1:2:numel(overrides), inputs.(overrides{setting}) = overrides{setting+1}; end
fprintf('  run: %s ... ', label);
results = runRDE(inputs);
heatsink = results.heatsink; burn_end_index = results.burn_end_index;
outer_wall = heatsink(strcmp({heatsink.name}, 'chamber outer wall')); center_body = heatsink(strcmp({heatsink.name}, 'chamber inner body'));
tc_station = results.thermocouple_station;
tc1_peak = max(squeeze(outer_wall.thermocouple_temps_test(tc_station, :, 1)));
stress = results.stress(1);
values = [max(outer_wall.surface_temp(:, burn_end_index)), max(center_body.surface_temp(:, burn_end_index)), min(outer_wall.time_to_limit), mean(results.wave.avg_heat_flux)/1e6, tc1_peak, ...
    stress.max_von_mises_stress/1e6, stress.cycles_to_crack, results.performance.thrust_lbf];
fprintf('outer wall %.0f K\n', values(1));
end

function text = fmt(value)
if isinf(value), text = 'not reached'; elseif abs(value) >= 100, text = sprintf('%.0f', value); else, text = sprintf('%.2f', value); end
end
