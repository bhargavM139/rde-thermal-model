function wave = rdeWaveHeatFlux(inputs, engine, positions, wall_temp)
% RDEWAVEHEATFLUX  Gas-side heat flux in the detonation annulus as a function
% of axial position z AND of time within the wave cycle (replaces the thesis'
% single chamber heat-flux coefficient Chf).
%
%   W = rdeWaveHeatFlux(in, g, z [m from injector], T_w [K, scalar or per station])
%
% Wave-cycle model at a fixed point on the wall (tau = time since the last wave):
%  * Detonation zone (z <= fill height h): the wave passes at tau = 0 and the
%    gas jumps to the CJ state (peak p_pk = p_CJ*(D/D_CJ)^2, optionally the von
%    Neumann spike). The products then expand along their equilibrium
%    isentrope (Cantera table) with p(tau) = fill_pressure + (p_pk - fill_pressure)*exp(-tau/pressure_decay_time).
%    Once tau > injector_recovery_time the fresh mixture refills from the injector; the fill
%    front rises linearly and reaches h at the next wave. Points below the fill
%    front see cold fresh mixture (this shields the wall near the injector).
%    The front is not sharp: a mixing layer of thickness dmix = fill_mixing_layer_fraction*h
%    blends fresh and burned gas, fresh fraction at the wall
%        phi = 0.5*erfc((z - h_f)/dmix) * min(1, h_f/dmix)
%    and the gas properties at the wall are blended with phi.
%  * Above the fill height the pressure pulse (oblique shock + expanding
%    products) decays as exp(-(z-h)/(c*h)).
%  * Gas speed relative to the wall = sqrt(u_theta^2 + u_z^2): azimuthal
%    particle speed behind the wave (decays with the pressure pulse) plus the
%    mean axial through-flow mdot/(rho*annulus_area), capped at the sound speed.
%  * Heat already lost to the walls below height z, and heat not released because some propellant
%    did not burn, are taken out of the burned gas (engine.gas_energy, from rdeEngineState).
%  * Heat-transfer coefficient: the boundary layer restarts at every wave passage
%    (Mirels 1956, boundary layer behind a moving shock). Just behind the wave it
%    is laminar, the impulsively-started-wall limit of Mirels' solution:
%        h_lam = sqrt(k* rho* cp/(pi*max(tau, tau_rz))),  tau_rz = cell size / wave speed
%    (before the reaction zone has passed, the gas is not yet in its burned state)
%    and once Re_x = rho* V x/mu* passes boundary_layer_transition_Re (x = x0 + D*tau, the
%    distance behind the wave) it becomes turbulent:
%        St = 0.0296 Re_x^-0.2 Pr^-2/3,   h_turb = St*rho*V*cp
%    blended over Re_tr .. 2 Re_tr. Eckert reference-temperature properties
%    T* = 0.5(T_w+T) + 0.22(T_aw-T), recovery factor Pr^(1/3), and an optional
%    calibration multiplier.
%  * Driving potential (boundary_layer_chemistry = 'equilibrium', default): enthalpy, not
%    temperature,   q = (h/cp)*(H_aw - H_w),  H_aw = H(T,p) + r V^2/2,
%    H_w = H(T_w,p) from rdeGasEnthalpy. The hot gas is partly dissociated; the
%    fragments recombine in the cool boundary layer and release their heat at the
%    wall, which cp*(T_aw - T_w) misses. 'frozen' uses q = h*(T_aw - T_w).
%
% Output W (per station i, per phase point j):
%   tau(1xN), p, T, V, rho, h, Taw, q  (nz x N)   fresh (logical nz x N)
%   hbar, effective_adiabatic_wall_temp, qbar, qpeak (nz x 1): cycle averages, qbar = hbar*(effective_adiabatic_wall_temp - T_w)
%   Qn (nz x nh): amplitudes of the first nh harmonics of q [W/m^2]

station_count = numel(positions);
if isscalar(wall_temp), wall_temp = wall_temp*ones(station_count, 1); end
wall_temp = wall_temp(:);
wave_period = engine.wave_period;
cycle_points = inputs.number_of_cycle_points;
time_since_wave = wave_period*[0, logspace(-5, 0, cycle_points - 1)];
detonation = engine.detonation;
isentrope = detonation.isentrope;
log_pressure_ratios = log(isentrope.pressure_ratio);
isentrope_at = @(isentrope, field_name, isentrope_pressure_ratio) interp1(log_pressure_ratios, isentrope.(field_name), log(min(max(isentrope_pressure_ratio, isentrope.pressure_ratio(end)), 1)), 'linear');

fill_pressure = engine.fill_pressure; fill_height = engine.fill_height;
wave_speed_fraction = inputs.wave_speed_fraction;
universal_gas_constant = 8314.46;

% fill front height vs tau (0 before injector recovery, reaches h at tau = Tc)
fill_front_height = fill_height*max(0, (time_since_wave - engine.injector_recovery_time)/(wave_period - engine.injector_recovery_time));

wave.time_since_wave = time_since_wave;
[wave.pressure, wave.temperature, wave.gas_speed, wave.density, wave.heat_transfer_coeff, wave.adiabatic_wall_temp, wave.heat_flux] = deal(zeros(station_count, cycle_points));
wave.fresh_gas_at_wall = false(station_count, cycle_points); wave.is_laminar = false(station_count, cycle_points);
equilibrium_chemistry = strcmpi(inputs.boundary_layer_chemistry, 'equilibrium');
% the gas only reaches the burned state after the detonation's reaction zone (about one
% cell size) has passed; the laminar 1/sqrt(tau) law is not applied before that
reaction_zone_time = engine.cell_size/engine.wave_speed;
% heat missing from the burned gas at each station [J/kg]: wall loss upstream + unburned propellant
enthalpy_drop = engine.gas_energy.unburned_drop*ones(station_count, 1);
if isfield(engine.gas_energy, 'wall_loss_positions')
    enthalpy_drop = enthalpy_drop + interp1(engine.gas_energy.wall_loss_positions, engine.gas_energy.wall_loss_per_mass, min(positions(:), engine.chamber_length));
end
for station = 1:station_count
    height = positions(station);
    isentrope = cooledIsentrope(engine, detonation.isentrope, enthalpy_drop(station));
    % lowest pressure at which the burned gas can carry the propellant flow out of the annulus:
    % density*sound speed = mass flux (sonic). Below it the axial speed cap would lose mass flow.
    if inputs.conserve_axial_mass_flow
        sonic_pressure = detonation.pressure*exp(interp1(log(isentrope.density.*isentrope.sound_speed), log_pressure_ratios, log(engine.mass_flow/engine.annulus_area), 'linear', 'extrap'));
    else
        sonic_pressure = 0;
    end
    % local peak of the pressure pulse
    if height <= fill_height
        local_peak_pressure = engine.peak_pressure;
    else
        local_peak_pressure = fill_pressure + (engine.peak_pressure - fill_pressure)*exp(-(height - fill_height)/(inputs.pulse_decay_length_over_fill_height*fill_height));
    end
    % pressure between waves: the fill pressure in the fresh layer, at least the sonic pressure above it
    above_fill = 0.5*erfc((fill_height - height)/(max(inputs.fill_mixing_layer_fraction, 1e-3)*fill_height));
    base_pressure = fill_pressure + above_fill*max(sonic_pressure - fill_pressure, 0);
    local_peak_pressure = max(local_peak_pressure, base_pressure);
    pressure = base_pressure + (local_peak_pressure - base_pressure)*exp(-time_since_wave/engine.pressure_decay_time);
    isentrope_pressure_ratio = pressure/detonation.pressure;                                   % position on the product isentrope
    gas_temp  = isentrope_at(isentrope, 'temperature', isentrope_pressure_ratio);  density = isentrope_at(isentrope, 'density', isentrope_pressure_ratio);  sound_speed = isentrope_at(isentrope, 'sound_speed', isentrope_pressure_ratio);
    heat_capacity = isentrope_at(isentrope, 'frozen_heat_capacity', isentrope_pressure_ratio); viscosity = isentrope_at(isentrope, 'viscosity', isentrope_pressure_ratio); prandtl = isentrope_at(isentrope, 'prandtl_number', isentrope_pressure_ratio); molecular_weight = isentrope_at(isentrope, 'molecular_weight', isentrope_pressure_ratio);
    swirl_speed = detonation.gas_speed_behind_wave*wave_speed_fraction*(pressure - base_pressure)/(engine.peak_pressure - fill_pressure);
    axial_speed  = min(engine.mass_flow./(density*engine.annulus_area), sound_speed);
    gas_speed   = sqrt(swirl_speed.^2 + axial_speed.^2);
    wave.axial_mass_flux(station,:) = density.*axial_speed;
    recovery_factor   = prandtl.^(1/3);
    adiabatic_wall_temp = gas_temp + recovery_factor.*gas_speed.^2./(2*heat_capacity);
    % enthalpy driving potential of the burned gas: recovery enthalpy minus the enthalpy
    % the gas has at the wall temperature (chemical recombination heat included)
    if equilibrium_chemistry
        burned_enthalpy_difference = rdeGasEnthalpy(engine.propellant, engine.ox_fuel_ratio, pressure, gas_temp) + recovery_factor.*gas_speed.^2/2 - rdeGasEnthalpy(engine.propellant, engine.ox_fuel_ratio, pressure, wall_temp(station));
    end

    % fresh mixture below the fill front, with a mixing layer of thickness
    % dmix between it and the burned gas (fraction phi of fresh gas at the wall)
    if inputs.fill_mixing_layer_fraction > 0
        mixing_thickness = inputs.fill_mixing_layer_fraction*fill_height;
        fresh_fraction = 0.5*erfc((height - fill_front_height)/mixing_thickness).*min(1, fill_front_height/mixing_thickness);
    else
        fresh_fraction = double(height < fill_front_height);
    end
    if any(fresh_fraction > 0)
        blend = @(fresh_value, burned_value) fresh_fraction.*fresh_value + (1 - fresh_fraction).*burned_value;
        gas_temp = blend(engine.fill_temp, gas_temp); pressure = blend(fill_pressure, pressure); density = blend(engine.fill_density, density);
        gas_speed = blend(engine.fill_speed, gas_speed); heat_capacity = blend(engine.fresh_heat_capacity, heat_capacity); viscosity = blend(engine.fresh_viscosity, viscosity); prandtl = blend(0.72, prandtl);
        adiabatic_wall_temp = blend(engine.fill_temp, adiabatic_wall_temp); molecular_weight = blend(universal_gas_constant*engine.fill_density*engine.fill_temp/fill_pressure, molecular_weight);
    end
    mostly_fresh = fresh_fraction > 0.5;

    % boundary layer behind the moving wave (Mirels): it starts at the wave, laminar at
    % first (impulsively started wall: h = sqrt(k rho cp/(pi tau))), then turbulent
    % (flat-plate law with the running length x = D*tau behind the wave) once
    % Re_x passes boundary_layer_transition_Re; reference-temperature properties throughout
    reference_temp  = 0.5*(wall_temp(station) + gas_temp) + 0.22*(adiabatic_wall_temp - gas_temp);
    reference_density  = density.*gas_temp./reference_temp;
    reference_viscosity = viscosity.*(reference_temp./gas_temp).^0.7;
    reference_conductivity  = reference_viscosity.*heat_capacity./prandtl;
    run_length   = inputs.boundary_layer_start_length_mm/1e3 + engine.wave_speed*time_since_wave;
    reynolds  = max(reference_density.*gas_speed.*run_length./reference_viscosity, 1);
    turbulent_heat_transfer_coeff = 0.0296*reynolds.^(-0.2).*prandtl.^(-2/3).*reference_density.*gas_speed.*heat_capacity;
    laminar_heat_transfer_coeff  = sqrt(reference_conductivity.*reference_density.*heat_capacity./(pi*max(time_since_wave, reaction_zone_time)));    % no faster than just behind the reaction zone
    turbulent_weight  = min(max(log(reynolds/inputs.boundary_layer_transition_Re)/log(2), 0), 1);   % transition over Re_tr .. 2 Re_tr
    gas_heat_transfer_coeff  = inputs.gas_heat_transfer_coeff_multiplier*((1 - turbulent_weight).*laminar_heat_transfer_coeff + turbulent_weight.*turbulent_heat_transfer_coeff);
    if inputs.channel_turbulence
        % the annulus itself is a turbulent duct (Re on the hydraulic diameter ~2e4-1e5), so between
        % waves the wall never sees less than ordinary turbulent duct flow: St = 0.023 Re^-0.2 Pr^-0.6,
        % with the local thermal-entry factor 1 + (1/3)(Dh/z)^(2/3) already used for the coolant passages
        % Properties are at the reference temperature. The usual form of this formula uses the bulk gas temperature,
        % which gives ~13-17% less heat flux. Neither choice, nor Gnielinski's formula, changes how fast heat
        % flux grows with flow rate by more than 0.05 in the exponent (see the README).
        duct_reynolds = max(reference_density.*gas_speed*engine.hydraulic_diameter./reference_viscosity, 1);
        entry_factor = 1 + (1/3)*(engine.hydraulic_diameter/max(height, engine.hydraulic_diameter))^(2/3);
        duct_heat_transfer_coeff = entry_factor*0.023*duct_reynolds.^(-0.2).*prandtl.^(-0.6).*reference_density.*gas_speed.*heat_capacity;
        duct_heat_transfer_coeff(duct_reynolds < 4000) = 0;                  % laminar/transitional duct: no floor
        gas_heat_transfer_coeff = max(gas_heat_transfer_coeff, inputs.gas_heat_transfer_coeff_multiplier*duct_heat_transfer_coeff);
    end
    if equilibrium_chemistry
        % q = (h/cp)*(H_aw - H_w): burned gas with recombination, fresh gas sensible only
        enthalpy_difference = (1 - fresh_fraction).*burned_enthalpy_difference + fresh_fraction.*engine.fresh_heat_capacity.*(engine.fill_temp - wall_temp(station));
        heat_flux = gas_heat_transfer_coeff./heat_capacity.*enthalpy_difference;
    else
        heat_flux = gas_heat_transfer_coeff.*(adiabatic_wall_temp - wall_temp(station));
    end

    wave.pressure(station,:) = pressure; wave.temperature(station,:) = gas_temp; wave.gas_speed(station,:) = gas_speed; wave.density(station,:) = density;
    wave.heat_transfer_coeff(station,:) = gas_heat_transfer_coeff; wave.adiabatic_wall_temp(station,:) = adiabatic_wall_temp; wave.heat_flux(station,:) = heat_flux; wave.fresh_gas_at_wall(station,:) = mostly_fresh; wave.is_laminar(station,:) = turbulent_weight < 0.5;
end

% cycle averages and harmonics. The wall solvers take hbar(T_w) and Taw_eff(T_w);
% effective_adiabatic_wall_temp is the h-weighted recovery temperature and hbar is set so that
% hbar*(effective_adiabatic_wall_temp - T_w) equals the true cycle-averaged heat flux.
wave.effective_adiabatic_wall_temp = trapz(time_since_wave, wave.heat_transfer_coeff.*wave.adiabatic_wall_temp, 2)./trapz(time_since_wave, wave.heat_transfer_coeff, 2);
wave.avg_heat_flux    = trapz(time_since_wave, wave.heat_flux, 2)/wave_period;
wave.avg_heat_transfer_coeff    = wave.avg_heat_flux./max(wave.effective_adiabatic_wall_temp - wall_temp, 1);
wave.frozen_heat_flux = trapz(time_since_wave, wave.heat_transfer_coeff.*(wave.adiabatic_wall_temp - wall_temp), 2)/wave_period;           % what cp*(Taw - Tw) would give
% gas radiation (H2O/CO2), gray gas with emissivity gas_emissivity across the gap:
%   q_rad = eps*sigma*(<T^4> - T_w^4), folded into hbar so the wall solvers see it
wave.radiation_heat_flux = zeros(station_count, 1); wave.convective_avg_heat_transfer_coeff = wave.avg_heat_transfer_coeff;
if inputs.gas_emissivity > 0
    mean_T4 = trapz(time_since_wave, wave.temperature.^4, 2)/wave_period;
    wave.radiation_heat_flux = inputs.gas_emissivity*5.670374e-8*(mean_T4 - wall_temp.^4);
    wave.avg_heat_transfer_coeff = wave.avg_heat_transfer_coeff + wave.radiation_heat_flux./max(wave.effective_adiabatic_wall_temp - wall_temp, 1);
    wave.avg_heat_flux = wave.avg_heat_transfer_coeff.*(wave.effective_adiabatic_wall_temp - wall_temp);
end
wave.peak_heat_flux   = max(wave.heat_flux, [], 2);
wave.avg_pressure    = trapz(time_since_wave, wave.pressure, 2)/wave_period;
harmonic_count = 20; angular_frequency = 2*pi/wave_period;
wave.heat_flux_harmonics = zeros(station_count, harmonic_count);
for harmonic = 1:harmonic_count
    wave.heat_flux_harmonics(:, harmonic) = abs(2/wave_period*trapz(time_since_wave, wave.heat_flux.*exp(-1i*harmonic*angular_frequency*time_since_wave), 2));
end
wave.angular_frequency = angular_frequency;
wave.axial_position = positions(:);
% share of the propellant mass flux the burned gas carries at each height (1 = mass conserved; the fresh layer is still filling below the fill height)
wave.axial_mass_flux_fraction = trapz(time_since_wave, wave.axial_mass_flux, 2)/wave_period/(engine.mass_flow/engine.annulus_area);
end

function isentrope = cooledIsentrope(engine, isentrope, enthalpy_drop)
% product isentrope after the gas has lost enthalpy_drop, each point at its own pressure
if enthalpy_drop <= 0, return; end
cooled = rdeCooledGas(engine.propellant, engine.ox_fuel_ratio, isentrope.pressure, isentrope.temperature, enthalpy_drop);
isentrope.temperature = cooled.temperature;
for name = {'density', 'sound_speed', 'frozen_heat_capacity', 'viscosity', 'molecular_weight'}
    isentrope.(name{1}) = isentrope.(name{1}).*cooled.(name{1});
end
end
