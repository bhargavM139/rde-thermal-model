%% run_monte_carlo  How sure are the wall temperatures?  (600 runs, about an hour; 20 min with one MATLAB per case)
%
%   A  uncooled engine, inputs uncertain, heat-transfer level known to +/-30%
%   B  same, but the heat-transfer level is only known as well as the hot-fire comparisons show:
%      measured/predicted heat flux was 0.35 (NASA), about 1.0 (UAH) and 1.85 (Purdue), so anywhere between
%      the lowest and the highest (run_validation and run_wall_validation)
%   C  water-cooled engine with the range of B
%
% The heat-transfer level scales the chamber walls only, so the spike's spread is not covered.
% Set `cases` and `run_count` before running to do less, e.g. cases = 'A'; run_count = 50; run_monte_carlo

if ~exist('cases', 'var'), cases = 'ABC'; end
if ~exist('run_count', 'var'), run_count = 200; end
uncooled_preset = 'example'; water_preset = 'example-water-film';
this_folder = fileparts(mfilename('fullpath')); addpath(this_folder, fullfile(this_folder, '..', 'support'));
output_folder = fullfile(this_folder, 'results'); if ~exist(output_folder, 'dir'), mkdir(output_folder); end
warning_state = warning('off', 'all');                                   % hundreds of repeats of the same notes

common = {
    'wave_speed_fraction',          'uniform',    0.75, 0.95     % measured RDEs: 0.8-0.9 of CJ
    'pressure_decay_time_fraction', 'uniform',    0.06, 0.15     % shape of the pressure decay behind a wave
    'boundary_layer_transition_Re', 'loguniform', 3e5,  3e6      % shock-tube range
    'number_of_waves',              'integer',    1,    3
    'fill_mixing_layer_fraction',   'uniform',    0.05, 0.4
    'gas_emissivity',               'uniform',    0.03, 0.12
    'burned_fraction',              'uniform',    0.85, 1.0      % share of the heat released
    'total_mass_flow_kgs',          'percent',    -3,   3        % test-stand flow measurement
    'ox_fuel_ratio',                'percent',    -5,   5
    'initial_temp_K',               'uniform',    283,  303};
narrow = {'gas_heat_transfer_coeff_multiplier', 'uniform', 0.7, 1.3};
wide = {'gas_heat_transfer_coeff_multiplier', 'loguniform', 0.35, 1.85};
water_only = {'jacket.outer_mass_flow_kgs', 'percent', -5, 5; 'jacket.inlet_temp_K', 'uniform', 283, 300; 'jacket.wall_thickness_mm', 'percent', -10, 10};
fast = {'make_plots', false, 'save_results', false, 'verbose', false, 'number_of_cycle_points', 400};     % coarser steps, as in rdeUncertainty
for name = cases
    if name == 'C'
        inputs = rdeInputs('preset', water_preset, fast{:}); spec = [narrow; common; water_only]; spec(1, :) = wide; evaluate = @cooledRow;
    else
        inputs = rdeInputs('preset', uncooled_preset, fast{:}, 'time_step_s', 4e-3, 'number_of_radial_cells', 25);
        inputs.simulation_time_s = inputs.burn_time_s; spec = [narrow; common]; evaluate = @uncooledRow;
        if name == 'B', spec(1, :) = wide; end
    end
    fprintf('Case %s: %d runs...\n', name, run_count); start = tic;
    study = rdeMonteCarlo(inputs, spec, run_count, evaluate, double(name)); study.nominal = evaluate(runRDE(inputs)); study.inputs = inputs;
    study.elapsed_s = toc(start); fprintf('  done in %.0f min, %d runs failed\n', study.elapsed_s/60, numel(study.failures));
    save(fullfile(output_folder, ['monte_carlo_' name '.mat']), 'study');
end
warning(warning_state);
if all(arrayfun(@(name) exist(fullfile(output_folder, ['monte_carlo_' name '.mat']), 'file') == 2, 'ABC')), plotMonteCarlo(output_folder); end

function row = uncooledRow(results)      % outer wall, inner wall, spike at burn end [K]; mean heat flux [MW/m2]; limit [K]
names = {results.heatsink.name}; pick = @(name) results.heatsink(strcmp(names, name)); last = results.burn_end_index;
outer = pick('chamber outer wall'); inner = pick('chamber inner body'); spike = pick('nozzle spike'); spike_temp = NaN;
if ~isempty(spike), spike_temp = max(spike.surface_temp(:, last)); if ~isempty(spike.base_temp), spike_temp = max(spike_temp, spike.base_temp(last)); end, end
row = [max(outer.surface_temp(:, last)), max(inner.surface_temp(:, last)), spike_temp, mean(results.wave.avg_heat_flux)/1e6, outer.temp_limit];
end

function row = cooledRow(results)        % hottest liner [K]; smallest burnout margin; mean heat flux [MW/m2]; limit [K]
walls = results.cooled_wall; circuits = results.jacket.circuit_results;
row = [max(arrayfun(@(wall) max(wall.gas_side_wall_temp(:)), walls)), min(arrayfun(@(circuit) min(circuit.burnout_margin), circuits)), mean(results.wave.avg_heat_flux)/1e6, walls(1).temp_limit];
end
