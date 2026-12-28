function tests = test_conduction
% Checks on the 2-D wall conduction solver (~10 s). Run from the repository folder:
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
end

function testMatchesExactAnswers(test)
checks = rdeExactChecks();
verifyNumElements(test, checks, 4);
verifyLessThan(test, [checks.max_error_percent], 0.5);
end

function testErrorShrinksWithTheGrid(test)
% second order in space: halving the cells should cut the error about 4x
coarse = rdeExactChecks(2.5e-4, 10); fine = rdeExactChecks(2.5e-4, 20);
coarse = coarse(1:3); fine = fine(1:3);              % the cooled liner has its own grid input
verifyGreaterThan(test, [coarse.max_error_K]./[fine.max_error_K], 2);
end

function testEnergyBalanceCloses(test)
% real copper properties, every loss path switched on, flame off halfway
for side = {'outer', 'inner'}
    [~, energy] = rdeHeatSink2D(quickInputs(), body(side{1}));
    verifyGreaterThan(test, energy.outside_loss(end), 0); verifyGreaterThan(test, energy.joint_loss(end), 0);
    verifyLessThan(test, energy.residual_fraction, 1e-3);
end
end

function testNoHeatEntersAfterShutdown(test)
inputs = quickInputs();
[~, energy] = rdeHeatSink2D(inputs, body('outer'));
after = energy.time > inputs.burn_time_s + inputs.time_step_s/2;
verifyEqual(test, energy.gas_heat_in(after), energy.gas_heat_in(find(after, 1) - 1)*ones(1, nnz(after)), 'RelTol', 1e-12);
end

function inputs = quickInputs()
inputs = rdeInputs('burn_time_s', 0.3, 'simulation_time_s', 0.6, 'joint_heat_transfer_coeff_Wm2K', 5000, 'outside_heat_transfer_coeff_Wm2K', 500);
end

function part = body(side)
count = 12; widths = 0.06/count*ones(count, 1); far_radius = 0.055; if strcmp(side, 'inner'), far_radius = 0.01; end
positions = cumsum(widths) - widths/2;
part = struct('axial_position', positions, 'axial_cell_length', widths, 'surface_length', widths, 'heated_radius', 0.04*ones(count, 1), ...
    'far_radius', far_radius*ones(count, 1), 'segment', ones(count, 1), 'avg_heat_transfer_coeff', repmat(5000*(1 + positions/0.06), 1, 2), ...
    'adiabatic_wall_temp', 3000*ones(count, 2), 'trial_wall_temps', [300 1300], 'side', side, 'material', 'C110', 'far_side_convection', true, 'base', []);
part.segment_names = {'test wall'}; part.segment_kinds = {'shell'};
end
