function injector = rdeInjector(inputs, engine)
% RDEINJECTOR  Gaseous injector: manifold pressures, stiffness, and how long
% each wave blocks the injector (sets the refill timing of the fresh mixture).
%
%   I = rdeInjector(in, g)
%
% Orifice flow: isentropic
% acceleration from the manifold stagnation pressure P01 into the orifice,
% Fanno (friction) flow along the orifice length with the Colebrook friction
% factor, choked at the orifice exit, times the discharge coefficient Cd.
% When the chamber pressure is above the choking pressure the orifice runs
% unchoked (compressible orifice equation, scaled by the same friction factor),
% and when it is above the manifold pressure the orifice is blocked (no flow).
%
% Two results:
%  * steady design point (chamber at the mean pressure p0):
%      manifold pressure and stiffness = (P01 - p0)/p0
%  * RDE cycle: the chamber pressure at the injector face swings from the wave
%    peak down to the fill pressure every period. The manifold pressure is
%    found so the CYCLE-AVERAGED flow equals the propellant flow, and the
%    injector is blocked until the chamber pressure falls below the manifold
%    pressure -> injector recovery time injector_recovery_time (later of the two propellants).
%
% Number of orifices: inputs.injector.number_of_ox_orifices / number_of_fuel_orifices, or 'auto' = the count that gives
% the target manifold pressures inputs.injector.reference_ox_manifold_psi /
% reference_fuel_manifold_psi at the steady design point.

injector_inputs = inputs.injector;
ox_gas = struct('specific_heat_ratio', 1.395, 'gas_constant', 8314.46/31.999, 'viscosity', 2.0e-5);
switch engine.fuel
    case 'CH4', fuel_gas = struct('specific_heat_ratio', 1.305, 'gas_constant', 8314.46/16.043, 'viscosity', 1.1e-5);
    case 'H2',  fuel_gas = struct('specific_heat_ratio', 1.405, 'gas_constant', 8314.46/2.016,  'viscosity', 0.88e-5);
end
ox_gas.stagnation_temperature = inputs.ox_injection_temp_K; fuel_gas.stagnation_temperature = engine.fuel_temp;
ox_hole = struct('diameter', injector_inputs.ox_orifice_diameter_mm/1e3, 'length', injector_inputs.ox_orifice_length_mm/1e3, 'discharge_coefficient', injector_inputs.discharge_coefficient, 'gas', ox_gas);
fuel_hole = struct('diameter', injector_inputs.fuel_orifice_diameter_mm/1e3, 'length', injector_inputs.fuel_orifice_length_mm/1e3, 'discharge_coefficient', injector_inputs.discharge_coefficient, 'gas', fuel_gas);
pa_per_psi = 6894.757293168;

% ---- orifice counts
injector.number_of_ox_orifices   = count(injector_inputs.number_of_ox_orifices,   ox_hole, injector_inputs.reference_ox_manifold_psi*pa_per_psi,   engine.chamber_pressure, engine.ox_mass_flow);
injector.number_of_fuel_orifices = count(injector_inputs.number_of_fuel_orifices, fuel_hole, injector_inputs.reference_fuel_manifold_psi*pa_per_psi, engine.chamber_pressure, engine.fuel_mass_flow);

% ---- steady design point
injector.ox_manifold_pressure_steady   = solveP01(@(manifold_pressure) injector.number_of_ox_orifices*holeFlow(ox_hole, manifold_pressure, engine.chamber_pressure),   engine.ox_mass_flow, engine.chamber_pressure);
injector.fuel_manifold_pressure_steady = solveP01(@(manifold_pressure) injector.number_of_fuel_orifices*holeFlow(fuel_hole, manifold_pressure, engine.chamber_pressure), engine.fuel_mass_flow, engine.chamber_pressure);
injector.ox_injector_stiffness_steady   = injector.ox_manifold_pressure_steady/engine.chamber_pressure - 1;
injector.fuel_injector_stiffness_steady = injector.fuel_manifold_pressure_steady/engine.chamber_pressure - 1;

% ---- RDE cycle at the injector face
time_since_wave = engine.wave_period*linspace(0, 1, 2000);
chamber_pressure = engine.fill_pressure + (engine.peak_pressure - engine.fill_pressure)*exp(-time_since_wave/engine.pressure_decay_time);
cycle_avg_flow = @(hole, hole_count, manifold_pressure) hole_count*trapz(time_since_wave, holeFlow(hole, manifold_pressure, chamber_pressure))/engine.wave_period;
injector.ox_manifold_pressure   = solveP01(@(manifold_pressure) cycle_avg_flow(ox_hole, injector.number_of_ox_orifices, manifold_pressure),   engine.ox_mass_flow, engine.fill_pressure);
injector.fuel_manifold_pressure = solveP01(@(manifold_pressure) cycle_avg_flow(fuel_hole, injector.number_of_fuel_orifices, manifold_pressure), engine.fuel_mass_flow, engine.fill_pressure);
injector.ox_injector_stiffness   = injector.ox_manifold_pressure/engine.chamber_pressure - 1;
injector.fuel_injector_stiffness = injector.fuel_manifold_pressure/engine.chamber_pressure - 1;
block_time = @(manifold_pressure) engine.pressure_decay_time*log(max((engine.peak_pressure - engine.fill_pressure)/max(manifold_pressure - engine.fill_pressure, 1e-9), 1));
injector.ox_block_time = min(block_time(injector.ox_manifold_pressure), engine.wave_period);
injector.fuel_block_time = min(block_time(injector.fuel_manifold_pressure), engine.wave_period);
injector.injector_recovery_time = max(injector.ox_block_time, injector.fuel_block_time);
injector.recovery_fraction = injector.injector_recovery_time/engine.wave_period;
injector.time_since_wave = time_since_wave; injector.chamber_pressure_history = chamber_pressure;
injector.ox_flow_history   = injector.number_of_ox_orifices*holeFlow(ox_hole, injector.ox_manifold_pressure, chamber_pressure);
injector.fuel_flow_history = injector.number_of_fuel_orifices*holeFlow(fuel_hole, injector.fuel_manifold_pressure, chamber_pressure);
[~, choke_pressure] = holeFlow(ox_hole, injector.ox_manifold_pressure, 0);
injector.ox_choked_fraction = mean(chamber_pressure <= choke_pressure);
[~, choke_pressure] = holeFlow(fuel_hole, injector.fuel_manifold_pressure, 0);
injector.fuel_choked_fraction = mean(chamber_pressure <= choke_pressure);
injector.ox_jet_speed   = sqrt(ox_gas.specific_heat_ratio*ox_gas.gas_constant*ox_gas.stagnation_temperature*2/(ox_gas.specific_heat_ratio + 1));    % sonic exit speed
injector.fuel_jet_speed = sqrt(fuel_gas.specific_heat_ratio*fuel_gas.gas_constant*fuel_gas.stagnation_temperature*2/(fuel_gas.specific_heat_ratio + 1));
injector.ox_orifice = ox_hole; injector.fuel_orifice = fuel_hole;
end

function hole_count = count(requested, hole, reference_pressure, back_pressure, mass_flow)
if ischar(requested) || isstring(requested)
    hole_count = max(1, round(mass_flow/holeFlow(hole, reference_pressure, back_pressure)));
else
    hole_count = requested;
end
end

function manifold_pressure = solveP01(flow_of, mass_flow, min_pressure)
residual = @(log_pressure) flow_of(exp(log_pressure)) - mass_flow;
log_low = log(min_pressure*1.0001); log_high = log(min_pressure*2);
while residual(log_high) < 0, log_high = log_high + log(2); end
manifold_pressure = exp(fzero(residual, [log_low log_high]));
end

function [mass_flow, choke_pressure] = holeFlow(hole, manifold_pressure, back_pressure)
% mass flow through one orifice [kg/s] for one or many back pressures; choke_pressure = exit pressure when choked
mass_flow = zeros(size(back_pressure)); choke_pressure = NaN;
if all(back_pressure >= manifold_pressure), return; end
heat_ratio = hole.gas.specific_heat_ratio; gas_constant = hole.gas.gas_constant; gas_temp = hole.gas.stagnation_temperature;
hole_area = pi*hole.diameter^2/4;
fanno = @(mach) (1 - mach.^2)./(heat_ratio*mach.^2) + (heat_ratio + 1)/(2*heat_ratio)*log((heat_ratio + 1)*mach.^2./(2 + (heat_ratio - 1)*mach.^2));
mass_flux_fn = @(mach) mach.*(1 + (heat_ratio - 1)/2*mach.^2).^(-(heat_ratio + 1)/(2*(heat_ratio - 1)));
% friction-choked inlet Mach (iterate the Colebrook friction factor)
friction = 0.02;
for iteration = 1:20
    inlet_mach = fzero(@(mach) fanno(mach) - friction*hole.length/hole.diameter, [1e-4, 1 - 1e-9]);
    choked_flow = hole_area*manifold_pressure*sqrt(heat_ratio/(gas_constant*gas_temp))*mass_flux_fn(inlet_mach);
    reynolds = choked_flow*hole.diameter/(hole_area*hole.gas.viscosity);
    friction_new = fzero(@(friction_guess) 1/sqrt(friction_guess) + 2*log10(2.51/(reynolds*sqrt(friction_guess))), [1e-4 1]);
    if abs(friction_new - friction) < 1e-6, break; end
    friction = friction_new;
end
inlet_pressure = manifold_pressure*(1 + (heat_ratio - 1)/2*inlet_mach^2)^(-heat_ratio/(heat_ratio - 1));
choke_pressure = inlet_pressure*inlet_mach*sqrt((1 + (heat_ratio - 1)/2*inlet_mach^2)/((heat_ratio + 1)/2));
choked_flow = hole.discharge_coefficient*choked_flow;
is_choked = back_pressure <= choke_pressure;
is_unchoked = ~is_choked & back_pressure < manifold_pressure;       % at or above the manifold pressure: blocked, no flow
mass_flow(is_choked) = choked_flow;
if any(is_unchoked)
    % unchoked: compressible orifice equation scaled to match the choked friction flow
    isentropic_flux = @(pressure_ratio) sqrt(2*heat_ratio/((heat_ratio - 1)*gas_constant*gas_temp)*max(pressure_ratio.^(2/heat_ratio) - pressure_ratio.^((heat_ratio + 1)/heat_ratio), 0));
    mass_flow(is_unchoked) = min(choked_flow*isentropic_flux(back_pressure(is_unchoked)/manifold_pressure)/isentropic_flux(choke_pressure/manifold_pressure), choked_flow);
end
end
