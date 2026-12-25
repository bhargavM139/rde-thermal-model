function tests = test_boiling_and_exit
% Checks on water boiling, burnout and the sonic-exit test (~1 min).
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
end

function results = quietRun(varargin)
results = runRDE(rdeInputs(varargin{:}, 'conduction_model', '1D', 'verbose', false, 'make_plots', false, 'save_results', false));
end

function testBurnoutFormula(test)
% Hall & Mudawar (2000) by hand at 50 bar: G = 10000 kg/m2s, D = 2 mm, water 200 kJ/kg below saturated liquid
liquid = 1154.5e3; vapor = 2794.2e3; density = 777.4; vapor_density = 25.35; sigma = 0.0227;        % steam tables, 50 bar
latent = vapor - liquid; weber = 1e4^2*2e-3/(density*sigma); ratio = density/vapor_density;
expected = 1e4*latent*0.0722*weber^-0.312*ratio^-0.644*(1 + 0.900*ratio^0.724*200e3/latent);
water = rdeBoiling(5000, liquid - 200e3, 1e4, 2e-3);
verifyEqual(test, water.burnout_heat_flux, expected, 'RelTol', 0.02);
verifyEqual(test, water.boiling_temp, 537.1, 'AbsTol', 0.5);
verifyTrue(test, water.in_range);
end

function testVaporFilmOverheatsTheWall(test)
% too little water: a vapor film must show up as a hot wall and a failed check, not as a cool wall
starved = {'preset', 'example-regen', 'coolant', 'H2O', 'coolant_inlet_temp_K', 290, 'fuel_injection_temp_K', 290, 'coolant_inlet_pressure_MPa', 1.5, 'coolant_mass_flow_kgs', 0.4, 'outer.channel_height_mm', 2};
regen = quietRun(starved{:}).regen; circuit = regen.circuit_results(1);
verifyTrue(test, any(circuit.film_boiling)); verifyFalse(test, regen.boiling_ok);
verifyGreaterThan(test, max(circuit.gas_side_wall_temp), 1000);
verifyLessThan(test, circuit.min_burnout_margin, 1);
jacket = quietRun('preset', 'example-water-film', 'jacket.outer_mass_flow_kgs', 0.25).jacket;
verifyTrue(test, jacket.summary(1).film_boiling); verifyTrue(test, jacket.summary(1).failed);
end

function testWaterPresetPassesWithExtraHeat(test)
for multiplier = [1 1.5]
    summary = quietRun('preset', 'example-water-film', 'gas_heat_transfer_coeff_multiplier', multiplier).jacket.summary;
    verifyFalse(test, any([summary.failed])); verifyFalse(test, any([summary.onset_of_void]));
    verifyGreaterThanOrEqual(test, min([summary.min_burnout_margin]), 1.5);
end
end

function testMethanePresetPasses(test)
regen = quietRun('preset', 'example-regen').regen;
verifyFalse(test, regen.failed); verifyTrue(test, regen.coking_ok); verifyTrue(test, regen.outlet_pressure_ok); verifyTrue(test, regen.boiling_ok);
verifyLessThan(test, max(regen.circuit_results(1).gas_side_wall_temp), 1000);
end

function testLiquidMethaneBelowCriticalPressureIsFlagged(test)
regen = quietRun('preset', 'example-regen', 'coolant_inlet_temp_K', 120, 'coolant_inlet_pressure_MPa', 4, 'outer.channel_height_mm', 1.5).regen;
verifyTrue(test, regen.circuit_results(1).can_boil); verifyFalse(test, regen.boiling_ok);
end

function testExitCheck(test)
size_at = @(ambient, varargin) rdeSizing(rdeInputs('ambient_pressure_kPa', ambient, varargin{:}), 290);
vacuum = size_at(0); low = size_at(101.325);
verifyTrue(test, vacuum.exit_check.choked); verifyEqual(test, vacuum.chamber_pressure, low.chamber_pressure);      % sonic: ambient does not matter
limit = low.exit_check.sonic_pressure/1e3;
just = size_at(limit*1.001); back = size_at(limit*1.5);
verifyFalse(test, just.exit_check.choked); verifyEqual(test, just.chamber_pressure, low.chamber_pressure, 'RelTol', 1e-3);   % continuous at the limit
verifyFalse(test, back.exit_check.choked); verifyGreaterThan(test, back.chamber_pressure, 1.05*low.chamber_pressure); verifyLessThan(test, back.exit_check.annulus_exit_mach, 1);
verifyTrue(test, size_at(limit*1.2, 'nozzle_type', 'cone').exit_check.choked);           % a diverging nozzle keeps the throat sonic longer
end

function testPurdueChamberPressure(test)
% uncooled Purdue engine, 6 tests, half of them not choked: mean |error| within 15%
root = fileparts(fileparts(mfilename('fullpath')));
data = readtable(fullfile(root, 'rde_model', 'validation', 'purdue_pressure.csv')); model = zeros(height(data), 1);
for index = 1:height(data)
    engine = rdeEngineState(rdeInputs('outer_diameter_mm', 40.64, 'annulus_gap_mm', 3.556, 'chamber_length_mm', 25.4, 'number_of_waves', 1, ...
        'ox_fuel_ratio', data.ox_fuel_ratio(index), 'total_mass_flow_kgs', data.mass_flow_lbms(index)*0.45359237), 290);
    model(index) = engine.chamber_pressure/6894.757;
end
verifyLessThan(test, mean(abs(model./data.ctap_psia - 1)), 0.15);
end
