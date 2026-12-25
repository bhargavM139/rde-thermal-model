function engine = rdeEngineState(inputs, fuel_temp)
% RDEENGINESTATE  Engine sizing with the heat the gas really has: rdeSizing, then the wall
% heat loss and the burned fraction, repeated until they agree.
%
%   engine = rdeEngineState(inputs, fuel_temp)      same output as rdeSizing, plus engine.gas_energy
%
%  * Wall heat loss (inputs.include_wall_heat_loss): the heat the outer and inner walls take
%    between the injector and height z has left the gas at z:
%        drop(z) = integral of q(z')*2*pi*(Ro + Ri) dz' / mass_flow
%    q comes from rdeWaveHeatFlux at inputs.heat_loss_wall_temp_K. Both walls are assumed to see
%    the same q. No fitted constant.
%  * Burned fraction (inputs.burned_fraction): share of the propellant's heat that is released.
%    The missing share lowers the gas enthalpy everywhere:  drop = (1 - burned_fraction)*heat_of_combustion.
%    The gas is treated as one uniform mixture (unburned pockets are not resolved) and the CJ
%    wave itself is unchanged; wave speed is set by wave_speed_fraction.
%    'from_pressure' solves for the fraction that gives inputs.measured_chamber_pressure_kPa (ABSOLUTE, not
%    gauge) after the wall loss, for a sonic exit. It then also absorbs every other pressure loss (and gauge error), so read it as
%    an APPARENT burned fraction, usually well below the real one.
%
% engine.gas_energy: wall_loss_positions [m], wall_loss_per_mass [J/kg], wall_loss_fraction (of the heat
%   of combustion), burned_fraction, unburned_drop [J/kg], heat_of_combustion [J/kg], and
%   pressure_matched (false if the measured pressure is above what complete burning gives)

from_pressure = ischar(inputs.burned_fraction) || isstring(inputs.burned_fraction);
if from_pressure
    if ~strcmpi(inputs.burned_fraction, 'from_pressure') || isempty(inputs.measured_chamber_pressure_kPa)
        error('rdeEngineState: burned_fraction must be a number, or ''from_pressure'' with measured_chamber_pressure_kPa set.');
    end
    burned_fraction = 1;
else
    burned_fraction = inputs.burned_fraction;
    if ~(burned_fraction > 0 && burned_fraction <= 1), error('rdeEngineState: burned_fraction must be above 0 and at most 1.'); end
end

engine = rdeSizing(inputs, fuel_temp);
heat_of_combustion = engine.detonation.fresh_enthalpy - rdeGasEnthalpy(engine.propellant, engine.ox_fuel_ratio, engine.fill_pressure, engine.fill_temp);
positions = linspace(0, engine.chamber_length, 25)'; loss = zeros(size(positions)); matched = true;
perimeter = 2*pi*(engine.annulus_outer_radius + engine.annulus_inner_radius);
if inputs.include_wall_heat_loss || burned_fraction < 1 || from_pressure
    for iteration = 1:60
        previous = [loss/heat_of_combustion; burned_fraction];
        if from_pressure, [burned_fraction, matched] = fractionFromPressure(inputs, engine, loss(end), heat_of_combustion); end
        engine = rdeSizing(inputs, fuel_temp, gasEnergy());
        if inputs.include_wall_heat_loss
            wave = rdeWaveHeatFlux(inputs, engine, positions, inputs.heat_loss_wall_temp_K);
            step = 1; if iteration > 8, step = 0.5; end                       % damped if it does not settle quickly
            loss = (1 - step)*loss + step*cumtrapz(positions, max(wave.avg_heat_flux, 0))*perimeter/engine.mass_flow;
        end
        if max(abs([loss/heat_of_combustion; burned_fraction] - previous)) < 3e-4, break; end
    end
    if iteration == 60, warning('rdeEngineState:noConvergence', 'Wall heat loss did not settle; results are approximate.'); end
end
engine.gas_energy = gasEnergy();

    function energy = gasEnergy()
        energy = struct('wall_loss_positions', positions, 'wall_loss_per_mass', loss, 'wall_loss_fraction', loss(end)/heat_of_combustion, ...
            'burned_fraction', burned_fraction, 'unburned_drop', (1 - burned_fraction)*heat_of_combustion, ...
            'heat_of_combustion', heat_of_combustion, 'pressure_matched', matched);
    end
end

function [fraction, matched] = fractionFromPressure(inputs, engine, wall_loss, heat_of_combustion)
% burned fraction whose choked-annulus pressure equals the measured one
target = inputs.measured_chamber_pressure_kPa*1e3;
cea = CEA('eq', target, 'Pa', engine.ox_fuel_ratio, [], engine.fuel, engine.fuel_temp, 1, 'O2', 290, 1, [], 1.0, 'x', 1, 0);
temps = cea('t'); cstar = cea('cstar');
pressure_at = @(fraction) engine.mass_flow/engine.annulus_area*inputs.characteristic_velocity_efficiency*cstar(1)* ...
    rdeCooledGas(engine.propellant, engine.ox_fuel_ratio, target, temps(1), wall_loss + (1 - fraction)*heat_of_combustion).characteristic_velocity;
matched = true;
if pressure_at(1) <= target, fraction = 1; matched = pressure_at(1) > 0.999*target; return; end
if pressure_at(0.05) >= target, error('rdeEngineState: measured_chamber_pressure_kPa is too low for any burned fraction above 5%%.'); end
fraction = fzero(@(fraction) pressure_at(fraction) - target, [0.05 1]);
end
