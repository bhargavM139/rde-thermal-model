function instruments = rdeInstruments(inputs, engine, nozzle)
% RDEINSTRUMENTS  What typical RDE test-stand instruments should read.
%
%   P = rdeInstruments(in, g, Noz)
%
% CTAP / EAP: time-averaged static pressure at a capillary (CTAP) port just
%   upstream of the throat, and the "equivalent available pressure" (total
%   pressure) found from it with isentropic relations. The annulus exit is the
%   throat; the port has area ratio A/A* = inputs.ctap_area_ratio.
%       M from A/A* (subsonic),  p = EAP*(1+(g-1)/2*M^2)^(-g/(g-1))
%   Here EAP = the model's chamber pressure p0 (choked annulus).
%
% Pressure gain:  (EAP - P_plenum)/P_plenum, for each manifold
%   (plenum) pressure from the injector model.
%
% Thrust on the load cell: gross thrust = annulus-exit (throat)
%   thrust + pressure force on the spike + force on the truncated base
%       throat_thrust = A8*(p8*(1+g) - p_amb),   p8 = p0*(2/(g+1))^(g/(g-1))   (sonic exit)
%       spike_thrust  = F(spike_end_mach) - throat_thrust,  F(M) = mdot*u + (p - p_amb)*A   (1-D momentum to the
%                  Mach number where the (truncated) spike ends)
%       base_thrust   = (p_base - p_amb)*base_area,  p_base = inputs.base_pressure_ratio*p_amb
%   Reducing load-cell data inverts the same relation:
%       p8 = ((F_g - F_bluff)/A8 + p_amb)/(1 + g)

pa_per_psi = 6894.757293168;
cea = engine.chamber_cea_properties; gammas = cea('gammas'); specific_heat_ratio = gammas(2);
ambient_pressure = inputs.ambient_pressure_kPa*1e3;
equivalent_pressure = engine.chamber_pressure;
ctap_area_ratio = max(inputs.ctap_area_ratio, 1);
area_ratio_of_mach = @(mach) (1./mach).*((2/(specific_heat_ratio+1))*(1 + (specific_heat_ratio-1)/2*mach.^2)).^((specific_heat_ratio+1)/(2*(specific_heat_ratio-1)));
if ctap_area_ratio > 1 + 1e-9, ctap_mach = fzero(@(mach) area_ratio_of_mach(mach) - ctap_area_ratio, [1e-3, 1 - 1e-9]); else, ctap_mach = 1; end
instruments.ctap_mach = ctap_mach;
instruments.ctap_static_pressure = equivalent_pressure*(1 + (specific_heat_ratio - 1)/2*ctap_mach^2)^(-specific_heat_ratio/(specific_heat_ratio - 1));
instruments.equivalent_available_pressure = equivalent_pressure;
if isfield(engine, 'injector')
    instruments.pressure_gain_vs_ox   = (equivalent_pressure - engine.injector.ox_manifold_pressure)/engine.injector.ox_manifold_pressure;
    instruments.pressure_gain_vs_fuel = (equivalent_pressure - engine.injector.fuel_manifold_pressure)/engine.injector.fuel_manifold_pressure;
    avg_manifold_pressure = (engine.ox_mass_flow*engine.injector.ox_manifold_pressure + engine.fuel_mass_flow*engine.injector.fuel_manifold_pressure)/engine.mass_flow;
    instruments.pressure_gain_vs_average = (equivalent_pressure - avg_manifold_pressure)/avg_manifold_pressure;
end
% ---- thrust breakdown
throat_area = engine.annulus_area;
throat_pressure = equivalent_pressure*(2/(specific_heat_ratio + 1))^(specific_heat_ratio/(specific_heat_ratio - 1));
instruments.throat_pressure = throat_pressure;
% 1-D momentum: thrust of the flow expanded to Mach M (area eps(M)*A*),
%   F(M) = mdot*u(M) + (p(M) - p_amb)*eps(M)*A*,  with R*T0 = (c* * Gamma)^2
gamma_function = sqrt(specific_heat_ratio)*(2/(specific_heat_ratio + 1))^((specific_heat_ratio + 1)/(2*(specific_heat_ratio - 1)));
gas_constant_times_temp = (engine.characteristic_velocity*inputs.characteristic_velocity_efficiency*gamma_function)^2;
thrust_at_mach = @(mach) engine.mass_flow*mach.*sqrt(specific_heat_ratio*gas_constant_times_temp./(1 + (specific_heat_ratio - 1)/2*mach.^2)) + ...
    (equivalent_pressure*(1 + (specific_heat_ratio - 1)/2*mach.^2).^(-specific_heat_ratio/(specific_heat_ratio - 1)) - ambient_pressure).*area_ratio_of_mach(mach)*throat_area;
instruments.throat_thrust = thrust_at_mach(1);                                   % = A8*(p8*(1+g) - p_amb)
instruments.spike_thrust = 0; instruments.base_thrust = 0; instruments.base_area = 0;
switch lower(inputs.nozzle_type)
    case 'aerospike'
        spike = nozzle.walls(1);
        instruments.spike_end_mach = spike.mach_number(end);                                % surface Mach where the spike ends
        instruments.spike_thrust = thrust_at_mach(instruments.spike_end_mach) - instruments.throat_thrust;             % pressure force carried by the spike
        instruments.base_area = pi*spike.radius(end)^2;                          % truncated base (0 for a full spike)
        instruments.base_thrust = (inputs.base_pressure_ratio - 1)*ambient_pressure*instruments.base_area;
    case 'cone'
        instruments.spike_end_mach = nozzle.walls(1).mach_number(end);
        instruments.spike_thrust = thrust_at_mach(instruments.spike_end_mach) - instruments.throat_thrust;             % nozzle walls
end
instruments.gross_thrust = inputs.nozzle_efficiency*(instruments.throat_thrust + instruments.spike_thrust + instruments.base_thrust);
instruments.gross_thrust_lbf = instruments.gross_thrust/4.4482216;
instruments.gross_specific_impulse_s = instruments.gross_thrust/(engine.mass_flow*9.80665);
instruments.wave_passing_frequency = engine.wave_frequency;
instruments.wave_speed = engine.wave_speed;
instruments.pa_per_psi = pa_per_psi;
end
