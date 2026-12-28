function tests = test_cooled_wall
% Checks on the cooled liners over time (~1 min). Run from the repository folder:
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
warning_state = warning('off', 'refpropm:range'); test.addTeardown(@() warning(warning_state));
test.TestData.water = quietRun('preset', 'example-water-film');
test.TestData.methane = quietRun('preset', 'example-regen');
end

function testSettlesToTheSteadySolver(test)
for wall = [test.TestData.water.cooled_wall, test.TestData.methane.cooled_wall]
    verifyLessThan(test, wall.steady_difference_K, 0.5, wall.name);
    verifyLessThan(test, wall.settling_time_s, 0.5*test.TestData.water.inputs.burn_time_s, wall.name);
end
end

function testEnergyIsConserved(test)
for wall = [test.TestData.water.cooled_wall, test.TestData.methane.cooled_wall]
    verifyLessThan(test, [wall.energy_residual_fraction, wall.loss.energy_residual_fraction], 1e-3, wall.name);
end
end

function testLosingTheCoolantOverheatsTheWall(test)
wall = test.TestData.water.cooled_wall(1);
verifyEqual(test, wall.time_to_limit_s, Inf);                             % fine with coolant
verifyGreaterThan(test, wall.loss.time_to_limit_after_loss_s, 0); verifyLessThan(test, wall.loss.time_to_limit_after_loss_s, 0.5);
end

function testBurnoutIsCaughtInTime(test)
% a trickle of water at low pressure: the wall starts wetted, then a vapor film forms
warning_state = warning('off', 'all'); restore = onCleanup(@() warning(warning_state));
result = quietRun('cooling', 'water', 'jacket.outer_mass_flow_kgs', 0.6, 'jacket.inlet_pressure_MPa', 1.0);
wall = result.cooled_wall(1);
verifyGreaterThan(test, wall.burnout_time_s, 1e-3); verifyLessThan(test, wall.burnout_time_s, 1);
verifyGreaterThan(test, max(wall.gas_side_wall_temp(:)), wall.temp_limit);
end

function result = quietRun(varargin)
result = runRDE(rdeInputs(varargin{:}, 'make_plots', false, 'save_results', false, 'verbose', false));
end
