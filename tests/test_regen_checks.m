function tests = test_regen_checks
% Checks on the regenerative-cooling warnings: methane coking, coolant choking, outlet pressure (~1 min).
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
test.TestData.base = regenResult();
end

function regen = regenResult(varargin)
results = runRDE(rdeInputs('preset', 'example-regen', 'conduction_model', '1D', 'coupling_iterations', 1, 'coolant_mass_flow_kgs', 'fuel', ...
    'verbose', false, 'make_plots', false, 'save_results', false, varargin{:}));
regen = results.regen;
end

function testCokingFlagsStationsOverTheLimit(test)
regen = test.TestData.base; circuit = regen.circuit_results(1);
verifyFalse(test, regen.failed); verifyTrue(test, regen.coking_checked);
verifyEqual(test, circuit.coking, circuit.coolant_side_wall_temp > 700);
verifyEqual(test, regen.coking_ok, max(circuit.coolant_side_wall_temp) <= 700);
end

function testCokingLimitInputIsUsed(test)
% the same engine passes once the limit is above its hottest coolant-side wall, and fails just below it
hottest = test.TestData.base.max_coolant_side_wall_temp;
above = regenResult('methane_coking_temp_limit_K', hottest + 10); below = regenResult('methane_coking_temp_limit_K', hottest - 10);
verifyTrue(test, above.coking_ok); verifyFalse(test, below.coking_ok);
verifyEqual(test, below.coking_margin_K, -10, 'AbsTol', 0.5);
end

function testWaterDoesNotCoke(test)
regen = regenResult('coolant', 'H2O', 'coolant_mass_flow_kgs', 1.5, 'coolant_inlet_temp_K', 290, 'fuel_injection_temp_K', 290);
verifyFalse(test, regen.coking_checked); verifyTrue(test, regen.coking_ok);
end

function testTinyChannelsChoke(test)
verifyFalse(test, test.TestData.base.circuit_results(1).choked);
warning_state = warning('off', 'rdeRegen:fail'); restore = onCleanup(@() warning(warning_state));
regen = regenResult('outer.channel_height_mm', 0.15);
verifyTrue(test, regen.failed); verifyTrue(test, regen.circuit_results(1).choked);
end

function testOutletPressureShortfall(test)
regen = regenResult('regen_outlet_pressure_margin_MPa', 50);
verifyTrue(test, test.TestData.base.outlet_pressure_ok); verifyFalse(test, regen.outlet_pressure_ok);
end
