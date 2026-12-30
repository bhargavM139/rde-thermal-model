function tests = test_design_study
% Checks on the material and cooling study (~1-2 min). Run from the repository folder:
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
warning_state = warning('off', 'refpropm:range'); test.addTeardown(@() warning(warning_state));
warning('off', 'MATLAB:griddedInterpolant:MeshgridEval2DWarnId');
quiet = {'make_plots', false, 'save_results', false, 'verbose', false};
test.TestData.uncooled = runRDE(rdeInputs(quiet{:}));
test.TestData.water = runRDE(rdeInputs('preset', 'example-water-film', quiet{:}));
test.TestData.study = rdeDesignStudy(test.TestData.uncooled, test.TestData.water, {'C110', 'GRCop-84', 'SS316'});
end

function testStudyReproducesTheOriginalRuns(test)
study = test.TestData.study; water = test.TestData.water; outer = test.TestData.uncooled.heatsink(1);
peak = max(arrayfun(@(wall) max(wall.gas_side_wall_temp(:)), water.cooled_wall));
verifyEqual(test, study.flow.peak_K(4), peak, 'AbsTol', 0.5);            % 4th flow = the design
verifyEqual(test, study.liner{'GRCop-84', 'peak_K'}, study.flow.peak_K(4), 'AbsTol', 1e-6);
% same material as the uncooled run: same temperature at burn end
verifyEqual(test, study.uncooled{'C110', 'outer_burn_end_K'}, max(outer.surface_temp(:, outer.burn_end_index)), 'AbsTol', 1);
end

function testPoorConductorsOverheatFirst(test)
limits = test.TestData.study.uncooled;
verifyLessThan(test, limits{'SS316', 'outer_time_to_limit_s'}, 0.3*limits{'C110', 'outer_time_to_limit_s'});
verifyGreaterThan(test, test.TestData.study.liner{'SS316', 'share_of_limit'}, 1);
end

function testThickerLinerIsHotterButBuysTime(test)
thickness = test.TestData.study.thickness;
verifyGreaterThan(test, diff(thickness.peak_K), 0); verifyGreaterThan(test, diff(thickness.stress_over_yield), 0);
verifyGreaterThan(test, diff(thickness.loss_time_to_limit_s), 0);
end

function testMoreWaterRaisesTheBurnoutMargin(test)
flow = test.TestData.study.flow;
verifyGreaterThan(test, diff(flow.burnout_margin), 0); verifyGreaterThan(test, diff(flow.pressure_drop_MPa), 0);
verifyLessThanOrEqual(test, diff(flow.peak_K), 0.5);
end
