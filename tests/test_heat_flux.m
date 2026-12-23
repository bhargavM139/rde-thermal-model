function tests = test_heat_flux
% Checks on the chamber heat-flux model (~20 s). Run from the repository folder:
%   runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(test)
root = fileparts(fileparts(mfilename('fullpath')));
test.applyFixture(matlab.unittest.fixtures.PathFixture({fullfile(root, 'rde_model'), fullfile(root, 'support')}));
test.TestData.inputs = rdeInputs('preset', 'UAH-RDRE');
test.TestData.engine = rdeSizing(test.TestData.inputs, test.TestData.inputs.fuel_injection_temp_K);
test.TestData.heights = linspace(0, test.TestData.engine.chamber_length, 25)';
end

function wave = heatFlux(test, turbulence, mass)
inputs = test.TestData.inputs;
inputs.channel_turbulence = turbulence; inputs.conserve_axial_mass_flow = mass;
wave = rdeWaveHeatFlux(inputs, test.TestData.engine, test.TestData.heights, 600);
end

function testBurnedGasCarriesThePropellantFlow(test)
% well above the fill height the burned gas must carry the whole mass flux
above = test.TestData.heights > 2*test.TestData.engine.fill_height;
corrected = heatFlux(test, true, true); original = heatFlux(test, true, false);
verifyEqual(test, corrected.axial_mass_flux_fraction(above), ones(nnz(above), 1), 'AbsTol', 0.02);
verifyLessThan(test, original.axial_mass_flux_fraction(above), 0.8);
end

function testDuctTurbulenceIsAFloor(test)
% The coefficient never drops. The heat flux itself only has to rise in the burned gas: at the
% injector the cold fresh propellant touches the wall, and stronger convection cools it more.
with = heatFlux(test, true, true); without = heatFlux(test, false, true);
verifyGreaterThanOrEqual(test, with.heat_transfer_coeff, without.heat_transfer_coeff);
burned = test.TestData.heights > test.TestData.engine.fill_height;
verifyGreaterThan(test, with.avg_heat_flux(burned), without.avg_heat_flux(burned));
end

function testHotterWallTakesLessHeat(test)
cool = rdeWaveHeatFlux(test.TestData.inputs, test.TestData.engine, test.TestData.heights, 400);
hot  = rdeWaveHeatFlux(test.TestData.inputs, test.TestData.engine, test.TestData.heights, 900);
verifyLessThan(test, hot.avg_heat_flux, cool.avg_heat_flux);
end

function testLowPressureTableIsNotClamped(test)
root = fileparts(fileparts(mfilename('fullpath')));
cea = load(fullfile(root, 'support', 'CEA_CH4_O2.mat'), 'Pc_psi', 'ch_t');
verifyLessThanOrEqual(test, min(cea.Pc_psi), 10);
verifyTrue(test, all(isfinite(cea.ch_t(:))));
end

function testAgreementWithUahHotFire(test)
% 243 kg/m2s case: mean over the measured stations stays within 25% of the thesis values
root = fileparts(fileparts(mfilename('fullpath')));
data = readtable(fullfile(root, 'rde_model', 'validation', 'uah_rdre_straight.csv'));
data = data(abs(data.mass_flux_kgm2s - 242.9) < 1, :);
wave = heatFlux(test, true, true);
model = interp1(test.TestData.heights/test.TestData.engine.chamber_length, wave.avg_heat_flux/1e6, data.x_over_L);
verifyNotEmpty(test, data);
verifyEqual(test, mean(model), mean(data.heat_flux_MWm2), 'RelTol', 0.25);
end
