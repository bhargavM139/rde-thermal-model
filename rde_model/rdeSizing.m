function engine = rdeSizing(inputs, fuel_temp, gas_energy)
% RDESIZING  RDE geometry, operating pressures and wave dynamics.
%
%   g = rdeSizing(in, fuel_temp)       fuel_temp = fuel injection temperature [K]
%   g = rdeSizing(in, fuel_temp, gas_energy)   gas that lost heat to the walls or burned incompletely
%                                    (called by rdeEngineState, which works out gas_energy)
%
% Steps (all RDE-native, no RL10 geometry):
%  1) Annulus from D_outer and gap:  annulus_area = pi*(Ro^2 - Ri^2)
%  2) Mean chamber pressure p0 from choked annulus flow (the annulus is the
%     throat):  p0 = mdot*c*(p0)/annulus_area
%     Then the check that it really is choked (exitCheck): if the exit cannot reach Mach 1 against
%     inputs.ambient_pressure_kPa, the exit runs at ambient pressure and p0 is higher
%  3) Fill pressure fill_pressure from the wave cycle: behind each wave the pressure
%     decays exponentially from the CJ peak to fill_pressure; its time-average equals p0
%        p0/fill_pressure = 1 + (Pi_pk - 1)*(pressure_decay_time/T)*(1 - exp(-T/pressure_decay_time)),  Pi_pk = p_pk/fill_pressure
%  4) Wave speed D = frac*D_CJ(fill_pressure, fill_temp), period T = pi*mean_diameter/(n*D)
%  5) Fill height from mass conservation:  h = mdot/(n*fill_density*gap*D)
%  6) Bykovskii (2006) design limits from the cell size lambda:
%        h* = (12+/-5)*lambda, gap_min = 0.2*h*, min_diameter = 28*lambda,
%        min_chamber_length = 2*h*, wave spacing >= (7+/-2)*h

if nargin < 3, gas_energy = struct('wall_loss_per_mass', 0, 'unburned_drop', 0); end
total_enthalpy_drop = gas_energy.wall_loss_per_mass(end) + gas_energy.unburned_drop;     % at the annulus exit [J/kg]
engine.gas_energy = gas_energy;
engine.propellant = inputs.propellant;
switch upper(strrep(inputs.propellant, ' ', ''))
    case {'CH4/GOX', 'CH4/O2', 'GCH4/GOX'}, engine.fuel = 'CH4';
    case {'H2/GOX', 'H2/O2', 'GH2/GOX'},    engine.fuel = 'H2';
    otherwise, error('rdeSizing: propellant %s not supported (CH4/GOX or H2/GOX).', inputs.propellant);
end
engine.ox_fuel_ratio = inputs.ox_fuel_ratio;
engine.mass_flow = inputs.total_mass_flow_kgs;
engine.fuel_mass_flow = engine.mass_flow/(1 + engine.ox_fuel_ratio);
engine.ox_mass_flow = engine.mass_flow - engine.fuel_mass_flow;
engine.fuel_temp = fuel_temp;
engine.ox_temp = inputs.ox_injection_temp_K;

% ---------------------------------------------------------------- annulus
engine.annulus_outer_radius = inputs.outer_diameter_mm/2e3;
engine.annulus_gap  = inputs.annulus_gap_mm/1e3;
engine.annulus_inner_radius = engine.annulus_outer_radius - engine.annulus_gap;
if engine.annulus_inner_radius <= 0, error('rdeSizing: channel width must be smaller than the outer radius.'); end
engine.mean_diameter = engine.annulus_outer_radius + engine.annulus_inner_radius;
engine.annulus_area = pi*(engine.annulus_outer_radius^2 - engine.annulus_inner_radius^2);
engine.hydraulic_diameter  = 2*engine.annulus_gap;

% ---------------------------------------------------------------- fresh mixture
[engine.fill_temp, engine.fresh_heat_capacity, engine.fresh_viscosity] = freshMixture(engine.fuel, engine.ox_fuel_ratio, engine.fuel_temp, engine.ox_temp);

% ---------------------------------------------------------------- mean chamber pressure (choked annulus)
chamber_pressure = 1e6;
for iteration = 1:30
    cea = CEA('eq', chamber_pressure, 'Pa', engine.ox_fuel_ratio, [], engine.fuel, engine.fuel_temp, 1, 'O2', 290, 1, [], 1.0, 'x', 1, 0);
    characteristic_velocity = cea('cstar'); characteristic_velocity = characteristic_velocity(1);
    if total_enthalpy_drop > 0
        flame_temps = cea('t');
        cooled = rdeCooledGas(engine.propellant, engine.ox_fuel_ratio, chamber_pressure, flame_temps(1), total_enthalpy_drop);
        characteristic_velocity = characteristic_velocity*cooled.characteristic_velocity;
    end
    new_chamber_pressure = engine.mass_flow*inputs.characteristic_velocity_efficiency*characteristic_velocity/engine.annulus_area;
    if abs(new_chamber_pressure - chamber_pressure) < 1e-6*chamber_pressure, chamber_pressure = new_chamber_pressure; break; end
    chamber_pressure = new_chamber_pressure;
end
gammas = cea('gammas');
[chamber_pressure, engine.exit_check] = exitCheck(inputs, engine, chamber_pressure, inputs.characteristic_velocity_efficiency*characteristic_velocity, gammas(2));
engine.chamber_pressure = chamber_pressure; engine.characteristic_velocity = characteristic_velocity;
if total_enthalpy_drop > 0                                 % gas entering the nozzle: cooler, slower, denser
    scales = struct('t', cooled.temperature/flame_temps(1), 'mw', cooled.molecular_weight, 'cpfr', cooled.frozen_heat_capacity, 'visc', cooled.viscosity, ...
        'gammas', cooled.specific_heat_ratio, 'rho', cooled.density, 'son', cooled.sound_speed, 'cstar', cooled.characteristic_velocity);
    for name = fieldnames(scales)', cea(name{1}) = cea(name{1})*scales.(name{1}); end
end
engine.chamber_cea_properties = cea;                       % chamber (station 1) and annulus exit (station 2, M = 1)

% ---------------------------------------------------------------- wave cycle / fill pressure
decay_fraction = inputs.pressure_decay_time_fraction;
cycle_average_factor = decay_fraction*(1 - exp(-1/decay_fraction));
fill_pressure = chamber_pressure/4;
for iteration = 1:40
    detonation = rdeDetonation(engine.propellant, engine.ox_fuel_ratio, fill_pressure, engine.fill_temp);
    wave_speed = inputs.wave_speed_fraction*detonation.detonation_speed;
    if inputs.include_von_Neumann_spike, peak_pressure = detonation.von_Neumann_pressure; else, peak_pressure = detonation.pressure; end
    peak_pressure = peak_pressure*inputs.wave_speed_fraction^2;          % peak ~ rho1*D^2
    peak_ratio = peak_pressure/fill_pressure;
    new_fill_pressure = chamber_pressure/(1 + (peak_ratio - 1)*cycle_average_factor);
    if abs(new_fill_pressure - fill_pressure) < 1e-7*fill_pressure, fill_pressure = new_fill_pressure; break; end
    fill_pressure = new_fill_pressure;
end
detonation = rdeDetonation(engine.propellant, engine.ox_fuel_ratio, fill_pressure, engine.fill_temp);
engine.detonation = detonation;
engine.fill_pressure = fill_pressure;
engine.wave_speed = inputs.wave_speed_fraction*detonation.detonation_speed;
engine.peak_pressure = peak_pressure;
engine.peak_pressure_ratio = peak_pressure/fill_pressure;
engine.fill_density = detonation.fresh_density;
engine.number_of_waves = inputs.number_of_waves;
engine.wave_spacing = pi*engine.mean_diameter/engine.number_of_waves;                           % wave spacing along the mean circumference [m]
engine.wave_period = engine.wave_spacing/engine.wave_speed;                          % time between waves at a wall point [s]
engine.wave_frequency = 1/engine.wave_period;                              % wave passing frequency [Hz]
engine.pressure_decay_time = decay_fraction*engine.wave_period;
engine.injector = rdeInjector(inputs, engine);                      % manifold pressures, blocking time
if ischar(inputs.injector_recovery_fraction) || isstring(inputs.injector_recovery_fraction)
    engine.injector_recovery_time = engine.injector.injector_recovery_time;                   % 'auto': injector blocked until p_chamber < p_manifold
else
    engine.injector_recovery_time = inputs.injector_recovery_fraction*engine.wave_period;
end
engine.fill_height = engine.mass_flow/(engine.number_of_waves*engine.fill_density*engine.annulus_gap*engine.wave_speed);
engine.fill_speed = engine.fill_height/(engine.wave_period - engine.injector_recovery_time);        % fresh-mixture axial refill speed

% ---------------------------------------------------------------- chamber length
if ischar(inputs.chamber_length_mm) || isstring(inputs.chamber_length_mm)
    engine.chamber_length = max(inputs.min_chamber_length_mm/1e3, inputs.chamber_length_over_fill_height*engine.fill_height);
else
    engine.chamber_length = inputs.chamber_length_mm/1e3;
end

% ---------------------------------------------------------------- Bykovskii design limits
engine.cell_size = inputs.cell_size_mm/1e3*(inputs.cell_size_reference_pressure_bar*1e5/fill_pressure);
engine.critical_fill_height = inputs.critical_fill_height_in_cells*engine.cell_size;
engine.min_annulus_gap  = 0.2*engine.critical_fill_height;
engine.min_diameter  = 28*engine.cell_size;
engine.min_chamber_length  = 2*engine.critical_fill_height;
engine.design_rule_checks = struct( ...
    'fill_height_ok',  engine.fill_height >= engine.critical_fill_height, ...
    'gap_ok',          engine.annulus_gap >= engine.min_annulus_gap, ...
    'diameter_ok',     2*engine.annulus_outer_radius >= engine.min_diameter, ...
    'length_ok',       engine.chamber_length >= engine.min_chamber_length, ...
    'spacing_ok',      engine.wave_spacing >= 7*engine.fill_height);
end

function [chamber_pressure, check] = exitCheck(inputs, engine, choked_pressure, cstar, gamma)
% Is the annulus exit sonic? Time-averaged, 1-D, isentropic from p0.
%   aerospike: the annulus exit faces the ambient air, so it chokes when p0*(p/p0 at M = 1) >= p_ambient
%   cone: the diverging nozzle recovers pressure, so the limit is the subsonic exit Mach of its area ratio
% check.choked, .sonic_pressure (static pressure at a sonic annulus exit) [Pa], .choking_margin (p0 / lowest p0
% that chokes; Inf in vacuum), .annulus_exit_mach
pressure_ratio = @(mach) (1 + (gamma - 1)/2*mach.^2).^(-gamma/(gamma - 1));
area_ratio = @(mach) (1./mach).*((2/(gamma + 1))*(1 + (gamma - 1)/2*mach.^2)).^((gamma + 1)/(2*(gamma - 1)));
exit_area_ratio = 1; if strcmpi(inputs.nozzle_type, 'cone'), exit_area_ratio = inputs.exit_area_ratio; end
subsonic_mach = 1; if exit_area_ratio > 1 + 1e-9, subsonic_mach = fzero(@(mach) area_ratio(mach) - exit_area_ratio, [1e-4, 1 - 1e-9]); end
ambient = inputs.ambient_pressure_kPa*1e3;
check.sonic_pressure = choked_pressure*pressure_ratio(1);
check.choking_margin = choked_pressure*pressure_ratio(subsonic_mach)/ambient;
check.choked = check.choking_margin >= 1; check.annulus_exit_mach = 1; chamber_pressure = choked_pressure;
if check.choked, return; end
% not choked: the exit sits at ambient pressure and passes the flow at M < 1.  mdot = p0*A/(cstar*area_ratio(M))
exit_mach = fzero(@(mach) ambient/pressure_ratio(mach)*engine.annulus_area*exit_area_ratio/(cstar*area_ratio(mach)) - engine.mass_flow, [1e-4, 1]);
chamber_pressure = ambient/pressure_ratio(exit_mach);
annulus_area_ratio = engine.annulus_area*chamber_pressure/(cstar*engine.mass_flow);
check.annulus_exit_mach = 1; if annulus_area_ratio > 1 + 1e-9, check.annulus_exit_mach = fzero(@(mach) area_ratio(mach) - annulus_area_ratio, [1e-4, 1 - 1e-9]); end
end

function [mixture_temp, mixture_cp, mixture_viscosity] = freshMixture(fuel, ox_fuel_ratio, fuel_temp, ox_temp)
% adiabatic mixing of the gaseous fuel and oxygen streams (ideal gases)
fuel_fraction = 1/(1 + ox_fuel_ratio); ox_fraction = 1 - fuel_fraction;
ox_cp = @(mixture_temp) 842 + 0.257*mixture_temp;                           % J/(kg K), 250-800 K fit
switch fuel
    case 'CH4', fuel_cp = @(mixture_temp) 1370 + 2.87*mixture_temp;  fuel_viscosity = 1.10e-5;
    case 'H2',  fuel_cp = @(mixture_temp) 14300 + 0*mixture_temp;    fuel_viscosity = 0.89e-5;
end
fuel_enthalpy = @(mixture_temp) integral(fuel_cp, 298.15, mixture_temp);
ox_enthalpy = @(mixture_temp) integral(ox_cp, 298.15, mixture_temp);
mixture_enthalpy = fuel_fraction*fuel_enthalpy(fuel_temp) + ox_fraction*ox_enthalpy(ox_temp);
mixture_temp = fzero(@(mixture_temp) fuel_fraction*fuel_enthalpy(mixture_temp) + ox_fraction*ox_enthalpy(mixture_temp) - mixture_enthalpy, 0.5*(fuel_temp + ox_temp));
mixture_cp = fuel_fraction*fuel_cp(mixture_temp) + ox_fraction*ox_cp(mixture_temp);
mixture_viscosity = (fuel_fraction*fuel_viscosity + ox_fraction*2.07e-5)*(mixture_temp/300)^0.7;
end
