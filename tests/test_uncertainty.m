function tests = test_uncertainty
% Checks on the Monte Carlo study and the measured-wall comparison (~1 min). Run from the repository folder:
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
test.TestData.root = root;
end

function testSamplesCoverEachRangeEvenly(test)
inputs = rdeInputs('make_plots', false, 'save_results', false, 'verbose', false, 'number_of_cycle_points', 200, 'time_step_s', 1e-2, 'number_of_radial_cells', 15, 'simulation_time_s', 1);
spec = {'gas_heat_transfer_coeff_multiplier', 'loguniform', 0.35, 1.85; 'number_of_waves', 'integer', 1, 3; 'total_mass_flow_kgs', 'percent', -3, 3};
hottest = @(results) max(results.heatsink(1).surface_temp(:, results.burn_end_index));
study = rdeMonteCarlo(inputs, spec, 6, hottest, 7);
verifyEmpty(test, study.failures);
slices = sort(floor(6*log(study.samples(:, 1)/0.35)/log(1.85/0.35)));
verifyEqual(test, slices, (0:5)');                                       % one sample in each sixth of the range
verifyEqual(test, sort(study.samples(:, 2)), [1 1 2 2 3 3]');
verifyLessThanOrEqual(test, abs(study.samples(:, 3)/0.5 - 1), 0.03);
verifyGreaterThan(test, study.rank_correlation(1), 0.9);                  % more heat transfer, hotter wall
verifyGreaterThan(test, diff(study.percentiles), 0);
end

function testHeatingHistoryScalesTheFlux(test)
% a constant 1 MW/m2 for 1 s through a history must put 1 MJ/m2 in the wall
inputs = rdeInputs('simulation_time_s', 1, 'burn_time_s', 1);
one = ones(3, 1); radius = 0.05;
body = struct('name', 'outer', 'side', 'outer', 'material', 'C110', 'axial_position', [0; 0.025; 0.05], 'axial_cell_length', 0.025*one, 'surface_length', 0.025*one, ...
    'heated_radius', radius*one, 'far_radius', 0.08*one, 'segment', one, 'trial_wall_temps', [300 1000], ...
    'avg_heat_transfer_coeff', ones(3, 2), 'adiabatic_wall_temp', 1e6*ones(3, 2), 'far_side_convection', false, 'base', []);
body.segment_names = {'chamber outer wall'}; body.segment_kinds = {'shell'};
[~, plain] = rdeHeatSink2D(inputs, body);
body.heating_history = [0 0; 1 2];                                       % ramp with the same average
[~, ramp] = rdeHeatSink2D(inputs, body);
area = 2*pi*radius*0.075;
verifyEqual(test, plain.gas_heat_in(end)/area/1e6, 1, 'RelTol', 2e-3); verifyEqual(test, ramp.gas_heat_in(end), plain.gas_heat_in(end), 'RelTol', 5e-3);
verifyLessThan(test, [plain.residual_fraction, ramp.residual_fraction], 1e-3);
end
