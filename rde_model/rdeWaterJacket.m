function jacket_result = rdeWaterJacket(inputs, circuits)
% RDEWATERJACKET  Steady water-cooled jacket with boiling and burnout checks.
%
%   J = rdeWaterJacket(in, circuits)
%
% circuits(k): name, side ('outer' jacket outside the hot wall, 'inner' inside
%   the center body), D (hot-surface diameter, coolant inlet first) [m],
%   ds (surface length per station) [m], x, trial_wall_temps, hbar, Taw, mdot [kg/s]
%
% Jacket shapes (inputs.jacket.type):
%   'annular_gap' : sleeve leaving a gap of gap_mm all the way round
%   'channels'    : number_of_channels milled channels, channel_height_mm deep, rib_width_mm lands
%   'drilled'     : number_of_holes drilled passages of hole_diameter_mm, wall_thickness_mm below the hot surface
% Copper between gas and water: inputs.jacket.wall_thickness_mm, conduction with k(T).
%
% Per station:
%   gas side      q_g = hbar(T_wg)*(Taw_eff(T_wg) - T_wg)
%   wall          q_g*t = theta(T_wg) - theta(T_wc)            (k(T), Kirchhoff)
%   water side    q_c = q_g * (hot area / wetted heated area)
%                 single phase: Gnielinski, T_wc = T_b + q_c/h_eff, with the
%                   rough-wall friction factor (capped at 4x smooth), a laminar /
%                   transition blend below Re 4000, the thermal entry length
%                   Nu_x = Nu_fd*(1 + (1/3)(D/x)^(2/3)), and the Petukhov heated-
%                   liquid correction (mu_b/mu_w)^0.11
%                 subcooled boiling once T_wc > T_sat: Thom (1966)
%                   T_wc = T_sat + 22.65*(q_c/1e6)^0.5*exp(-P/8.7 MPa)   (lower of the two)
%   burnout       CHF from Hall & Mudawar (2000) subcooled correlation (local form)
%                   q_CHF = G*h_fg*0.0722*We^-0.312*(rho_f/rho_g)^-0.644*(1 - 0.900*(rho_f/rho_g)^0.724*x)
%                   We = G^2*D/(rho_f*sigma), x = (h_b - h_f)/h_fg (negative = subcooled)
%                 margin = q_CHF/q_c  (keep well above 1; 1.5-2 is common practice)
%                 below 1 a vapor film covers the wall (film boiling): the water takes up far less
%                 heat, so the wall is solved again with the film coefficient (rdeBoiling) and
%                 normally overheats. The circuit is then marked failed.
%   energy / momentum as in rdeRegen (real water properties, Haaland friction)
%   entrance      inputs.jacket.inlet_pressure_MPa is the inlet-manifold pressure; entering the
%                 passage costs (1 + K)*rho*v^2/2 (sharp edge K = 0.5, rounded 0.05)
%   cavitation    hydrodynamic: cavitation number sigma = (P - Pv(T_bulk))/(rho v^2/2)
%                   entrance vena contracta (Cc = 0.62 sharp, 1 rounded):
%                   entrance_cavitation_number = (P_in - Pv)/(rho (v/Cc)^2/2), cavitates below ~1
%                   along the passage: sigma < ~1 cavitates at any step, burr or weld bead
%                 subcooled-boiling bubble collapse: where the water-side wall boils
%                   but the water is still below boiling, the bubbles collapse at the
%                   wall (driving pressure P - Pv(T_bulk)) -> pitting / erosion over run
%                   time, pressure noise
%                 onset of significant void (Saha & Zuber 1974): bubbles stop collapsing
%                   and vapor builds up -> flow instability risk
%                   Pe > 70000: dT_sub,OSV = 153.8 q/(G cp);  else 0.0022 q Dh/k
%
% Output jacket_result.circuit_results(k): x, T (bulk), P, Tsat, Twg, Twc, q, qc, qCHF, CHFmargin,
%   boiling (logical), v, Re, hc, Pst (passage pressure), Pv, sigma, dTsub,
%   dTosv, osv, entrance_cavitation_number, vena_contracta_pressure_kPa; jacket_result.summary per circuit, jacket_result.settling_time (time for
%   the wall to reach steady temperature after ignition, ~ 2*t^2/alpha)

jacket_inputs = inputs.jacket;
wall_props = wallMaterial(jacket_inputs.material);
for circuit_index = 1:numel(circuits)
    circuit = circuits(circuit_index);
    % per-circuit overrides (center body + spike: own liner and gap, feed tube, film bleed, hairpin)
    circuit_jacket = jacket_inputs; wall_thickness = jacket_inputs.wall_thickness_mm/1e3; is_hairpin = false; feed_tube = [];
    station_count = numel(circuit.diameter); bleed_flows = zeros(station_count, 1); film = [];
    if isfield(circuit, 'wall_thickness_mm') && ~isempty(circuit.wall_thickness_mm), wall_thickness = circuit.wall_thickness_mm/1e3; circuit_jacket.wall_thickness_mm = circuit.wall_thickness_mm; end
    if isfield(circuit, 'type') && ~isempty(circuit.type), circuit_jacket.type = circuit.type; end
    if isfield(circuit, 'gap_mm') && ~isempty(circuit.gap_mm), circuit_jacket.gap_mm = circuit.gap_mm; end
    circuit_jacket.flow_area_mm2 = []; if isfield(circuit, 'flow_area_mm2'), circuit_jacket.flow_area_mm2 = circuit.flow_area_mm2; end
    if isfield(circuit, 'hairpin') && ~isempty(circuit.hairpin), is_hairpin = circuit.hairpin; end
    if isfield(circuit, 'feed_tube'), feed_tube = circuit.feed_tube; end
    if isfield(circuit, 'bleed_mass_flow') && ~isempty(circuit.bleed_mass_flow), bleed_flows = circuit.bleed_mass_flow(:); film = circuit.film; end
    circuit_result = struct('axial_position', circuit.axial_position(:), 'temperature', zeros(station_count+1,1), 'pressure_kPa', zeros(station_count+1,1), 'bulk_enthalpy', zeros(station_count+1,1));
    [circuit_result.boiling_temp, circuit_result.gas_side_wall_temp, circuit_result.coolant_side_wall_temp, circuit_result.heat_flux, circuit_result.coolant_heat_flux, circuit_result.burnout_heat_flux, circuit_result.burnout_margin, circuit_result.velocity, circuit_result.reynolds_number, circuit_result.coolant_heat_transfer_coeff] = deal(nan(station_count,1));
    [circuit_result.passage_pressure_kPa, circuit_result.vapor_pressure_kPa, circuit_result.cavitation_number, circuit_result.subcooling, circuit_result.onset_of_void_subcooling, circuit_result.heat_flux_without_film, circuit_result.station_mass_flow] = deal(nan(station_count,1));
    circuit_result.coolant_side = transientFields(station_count);
    circuit_result.film_boiling = false(station_count,1); circuit_result.boiling = false(station_count,1); circuit_result.onset_of_void = false(station_count,1); circuit_result.film = bleed_flows > 0;
    [entrance_loss, contraction] = edgeLoss(jacket_inputs);
    bulk_temp = jacket_inputs.inlet_temp_K; pressure = jacket_inputs.inlet_pressure_MPa*1e3; mass_flow = circuit.mass_flow;
    bulk_enthalpy = refpropm('H','T',bulk_temp,'P',pressure,'water.fld');
    circuit_result.failed = false; heat_in = 0; circuit_result.feed_tube_pressure_drop_kPa = 0; circuit_result.return_pressure_drop_kPa = 0; circuit_result.feed_tube_velocity = NaN; circuit_result.feed_tube_reach = NaN;
    if ~isempty(feed_tube)
        % central feed tube: friction + exit loss on the way up; how far up the spike it fits
        [density, viscosity] = refpropm('DV','T',bulk_temp,'P',pressure,'water.fld');
        circuit_result.feed_tube_velocity = mass_flow/(density*pi*feed_tube.inner_diameter^2/4); tube_reynolds = density*circuit_result.feed_tube_velocity*feed_tube.inner_diameter/viscosity;
        tube_friction = (-1.8*log10((jacket_inputs.roughness_um*1e-6/feed_tube.inner_diameter/3.7)^1.11 + 6.9/tube_reynolds))^-2;
        circuit_result.feed_tube_pressure_drop_kPa = (tube_friction*feed_tube.length/feed_tube.inner_diameter + 1)*density*circuit_result.feed_tube_velocity^2/2/1e3;
        pressure = pressure - circuit_result.feed_tube_pressure_drop_kPa;
        passage_gaps = zeros(station_count, 1);
        for tube_station = 1:station_count, [~, station_hydraulic_diameter] = geom(circuit_jacket, circuit.side, circuit.diameter(tube_station), wall_thickness); passage_gaps(tube_station) = station_hydraulic_diameter/2; end
        [sorted_positions, sort_order] = sort(circuit.axial_position); free_radius = circuit.diameter(sort_order)/2 - wall_thickness - passage_gaps(sort_order);
        first_blocked = find(free_radius < feed_tube.inner_diameter/2 + feed_tube.wall_thickness, 1);
        if isempty(first_blocked), circuit_result.feed_tube_reach = sorted_positions(end); else, circuit_result.feed_tube_reach = sorted_positions(max(first_blocked - 1, 1)); end
    end
    circuit_result.temperature(1) = bulk_temp; circuit_result.pressure_kPa(1) = pressure; circuit_result.bulk_enthalpy(1) = bulk_enthalpy;
    run_length = cumsum(circuit.surface_length(:)) - circuit.surface_length(:)/2;           % distance from the passage inlet (thermal entry)
    for station = 1:station_count
        [flow_area, hydraulic_diameter, wetted_area_ratio, coolant_side_diameter] = geom(circuit_jacket, circuit.side, circuit.diameter(station), wall_thickness);
        [density, viscosity, water_conductivity, heat_capacity] = refpropm('DVLC','T',bulk_temp,'P',pressure,'water.fld');
        velocity = mass_flow/(density*flow_area); mass_flux = density*velocity; reynolds = mass_flux*hydraulic_diameter/viscosity; prandtl = viscosity*heat_capacity/water_conductivity;
        dynamic_pressure = 0.5*density*velocity^2/1e3;                                    % dynamic pressure [kPa]
        if station == 1                                                  % manifold -> passage entrance
            circuit_result.vena_contracta_pressure_kPa = pressure - dynamic_pressure/contraction^2;                                % vena contracta
            circuit_result.entrance_cavitation_number = (pressure - psatT(bulk_temp))/(dynamic_pressure/contraction^2);
            pressure = pressure - (1 + entrance_loss)*dynamic_pressure;
            if pressure <= sat_P_floor(), circuit_result.failed = true; break; end
        end
        vapor_pressure = psatT(bulk_temp);
        % water-side coefficient: Gnielinski with the rough-wall friction factor (capped at
        % 4x smooth), laminar/transition blend, thermal entry length, then (below) the
        % Petukhov wall-viscosity correction for a heated liquid
        friction_factor = (-1.8*log10((jacket_inputs.roughness_um*1e-6/hydraulic_diameter/3.7)^1.11 + 6.9/reynolds))^-2;      % Haaland (rough)
        nusselt = nuWater(reynolds, prandtl, friction_factor, hydraulic_diameter, run_length(station));
        coolant_heat_transfer_coeff_uncorrected = nusselt*water_conductivity/hydraulic_diameter;
        water = rdeBoiling(pressure, bulk_enthalpy, mass_flux, hydraulic_diameter); boiling_temp = water.boiling_temp;
        effective_heat_transfer_coeff = coolant_heat_transfer_coeff_uncorrected*fin(circuit_jacket, coolant_heat_transfer_coeff_uncorrected, wall_props, bulk_temp, circuit.diameter(station), wall_thickness);
        heat_transfer_coeff_lookup  = griddedInterpolant(circuit.trial_wall_temps, circuit.avg_heat_transfer_coeff(station,:), 'linear', 'nearest');
        adiabatic_temp_lookup = griddedInterpolant(circuit.trial_wall_temps, circuit.adiabatic_wall_temp(station,:),  'linear', 'nearest');
        station_area = pi*circuit.diameter(station)*circuit.surface_length(station);
        if bleed_flows(station) > 0                              % transpiration / film through the liner
            gas_heat_flux_of = @(gas_side_wall_temp) filmQ(gas_side_wall_temp, heat_transfer_coeff_lookup, adiabatic_temp_lookup, bleed_flows(station)/station_area, film.gas_heat_capacity, bulk_enthalpy, pressure, 'water.fld');
        else
            gas_heat_flux_of = @(gas_side_wall_temp) heat_transfer_coeff_lookup(gas_side_wall_temp)*(adiabatic_temp_lookup(gas_side_wall_temp) - gas_side_wall_temp);
        end
        coolant_side_temp_by_conduction = @(gas_side_wall_temp) wall_props.temp_from_kirchhoff(wall_props.kirchhoff(gas_side_wall_temp) - gas_heat_flux_of(gas_side_wall_temp)*wall_thickness);
        upper_wall_temp = min(adiabatic_temp_lookup(600), wall_props.temp_range(2)) - 1;
        for pass_index = 1:2                               % pass 2: with the wall-viscosity correction
            coolant_side_temp_by_cooling = @(gas_side_wall_temp) coolWall(gas_heat_flux_of(gas_side_wall_temp)*wetted_area_ratio, bulk_temp, effective_heat_transfer_coeff, water);
            balance_residual = @(gas_side_wall_temp) coolant_side_temp_by_conduction(gas_side_wall_temp) - coolant_side_temp_by_cooling(gas_side_wall_temp);
            if balance_residual(upper_wall_temp) < 0, gas_side_wall_temp = upper_wall_temp; circuit_result.failed = true; else, gas_side_wall_temp = fzero(balance_residual, [bulk_temp + 0.05, upper_wall_temp]); end
            heat_flux = gas_heat_flux_of(gas_side_wall_temp); coolant_heat_flux = heat_flux*wetted_area_ratio; [coolant_side_wall_temp, is_boiling] = coolWall(coolant_heat_flux, bulk_temp, effective_heat_transfer_coeff, water);
            if pass_index == 1
                wall_viscosity = refpropm('V','T',max(min(coolant_side_wall_temp, boiling_temp - 1), bulk_temp),'P',pressure,'water.fld');
                coolant_heat_transfer_coeff = coolant_heat_transfer_coeff_uncorrected*(viscosity/wall_viscosity)^0.11;              % liquid being heated: thinner near the wall
                effective_heat_transfer_coeff = coolant_heat_transfer_coeff*fin(circuit_jacket, coolant_heat_transfer_coeff, wall_props, bulk_temp, circuit.diameter(station), wall_thickness);
            end
        end
        % for rdeCooledWall: coolant side per unit of hot area, gas side against wall temperature
        circuit_result.coolant_side.conductance(station) = effective_heat_transfer_coeff/wetted_area_ratio;
        if isfinite(boiling_temp)
            circuit_result.coolant_side.nucleate_factor(station) = 1e6/(water.nucleate_wall_temp(1e6) - boiling_temp)^2/wetted_area_ratio;
            circuit_result.coolant_side.burnout_flux(station) = water.burnout_heat_flux/wetted_area_ratio;
            circuit_result.coolant_side.film_conductance(station) = water.film_coefficient*fin(circuit_jacket, water.film_coefficient, wall_props, boiling_temp, circuit.diameter(station), wall_thickness)/wetted_area_ratio;
        end
        circuit_result.coolant_side.gas_flux(station, :) = arrayfun(gas_heat_flux_of, circuit_result.coolant_side.table_temps);
        % burnout (Hall & Mudawar 2000, local subcooled form); the margin uses the heat flux with a wetted wall
        burnout_heat_flux = water.burnout_heat_flux; burnout_margin = burnout_heat_flux/coolant_heat_flux;
        if burnout_margin < 1 && coolant_side_wall_temp > boiling_temp      % vapor film: solve the wall again with film boiling
            circuit_result.film_boiling(station) = true; circuit_result.failed = true; is_boiling = false;
            effective_heat_transfer_coeff = water.film_coefficient*fin(circuit_jacket, water.film_coefficient, wall_props, boiling_temp, circuit.diameter(station), wall_thickness);
            balance_residual = @(gas_side_wall_temp) coolant_side_temp_by_conduction(gas_side_wall_temp) - (boiling_temp + gas_heat_flux_of(gas_side_wall_temp)*wetted_area_ratio/effective_heat_transfer_coeff);
            if balance_residual(upper_wall_temp) < 0, gas_side_wall_temp = upper_wall_temp; else, gas_side_wall_temp = fzero(balance_residual, [gas_side_wall_temp, upper_wall_temp]); end
            heat_flux = gas_heat_flux_of(gas_side_wall_temp); coolant_heat_flux = heat_flux*wetted_area_ratio; coolant_side_wall_temp = coolant_side_temp_by_conduction(gas_side_wall_temp);
        end
        circuit_result.boiling_temp(station) = boiling_temp; circuit_result.gas_side_wall_temp(station) = gas_side_wall_temp; circuit_result.coolant_side_wall_temp(station) = coolant_side_wall_temp; circuit_result.heat_flux(station) = heat_flux; circuit_result.coolant_heat_flux(station) = coolant_heat_flux; circuit_result.burnout_heat_flux(station) = burnout_heat_flux;
        circuit_result.burnout_margin(station) = burnout_margin; circuit_result.boiling(station) = is_boiling; circuit_result.velocity(station) = velocity; circuit_result.reynolds_number(station) = reynolds; circuit_result.coolant_heat_transfer_coeff(station) = effective_heat_transfer_coeff;
        % cavitation and bubble collapse
        circuit_result.passage_pressure_kPa(station) = pressure; circuit_result.vapor_pressure_kPa(station) = vapor_pressure; circuit_result.cavitation_number(station) = (pressure - vapor_pressure)/dynamic_pressure; circuit_result.subcooling(station) = boiling_temp - bulk_temp;
        if mass_flux*hydraulic_diameter*heat_capacity/water_conductivity > 7e4, circuit_result.onset_of_void_subcooling(station) = 153.8*coolant_heat_flux/(mass_flux*heat_capacity); else, circuit_result.onset_of_void_subcooling(station) = 0.0022*coolant_heat_flux*hydraulic_diameter/water_conductivity; end   % Saha-Zuber
        circuit_result.onset_of_void(station) = is_boiling && circuit_result.subcooling(station) <= circuit_result.onset_of_void_subcooling(station);
        circuit_result.heat_flux_without_film(station) = heat_transfer_coeff_lookup(gas_side_wall_temp)*(adiabatic_temp_lookup(gas_side_wall_temp) - gas_side_wall_temp); circuit_result.station_mass_flow(station) = mass_flow;       % q0: what the gas would put in without film
        % energy and pressure drop, then the film bleed leaves the circuit
        heat_in = heat_in + heat_flux*station_area;
        bulk_enthalpy = bulk_enthalpy + heat_flux*station_area/mass_flow;
        pressure = pressure - friction_factor*(circuit.surface_length(station)/hydraulic_diameter)*density*velocity^2/2/1e3;
        mass_flow = mass_flow - bleed_flows(station);
        if mass_flow <= 0, error('rdeWaterJacket: the film flow (%.3f kg/s) is more than the %s water flow.', sum(bleed_flows), circuit.name); end
        if pressure <= sat_P_floor(), circuit_result.failed = true; break; end
        bulk_temp = fzero(@(trial_temp) refpropm('H','T',trial_temp,'P',pressure,'water.fld') - bulk_enthalpy, [274, 1150]);
        circuit_result.temperature(station+1) = bulk_temp; circuit_result.pressure_kPa(station+1) = pressure; circuit_result.bulk_enthalpy(station+1) = bulk_enthalpy;
    end
    if is_hairpin && ~circuit_result.failed
        % return leg of the U-channel: same passage, no heat exchange, plus the 180-degree turn
        [flow_area, hydraulic_diameter] = geom(circuit_jacket, circuit.side, circuit.diameter(end), wall_thickness);
        [density, viscosity] = refpropm('DV','T',bulk_temp,'P',pressure,'water.fld');
        velocity = mass_flow/(density*flow_area); reynolds = density*velocity*hydraulic_diameter/viscosity;
        friction_factor = (-1.8*log10((jacket_inputs.roughness_um*1e-6/hydraulic_diameter/3.7)^1.11 + 6.9/reynolds))^-2;
        circuit_result.return_pressure_drop_kPa = (friction_factor*sum(circuit.surface_length)/hydraulic_diameter + jacket_inputs.return_loss_coefficient)*density*velocity^2/2/1e3;
        pressure = pressure - circuit_result.return_pressure_drop_kPa;
        if pressure <= sat_P_floor(), circuit_result.failed = true; end
    end
    circuit_result.outlet_pressure_kPa = pressure; circuit_result.hairpin = is_hairpin; circuit_result.feed_tube = feed_tube; circuit_result.film_info = film; circuit_result.wall_thickness = wall_thickness; circuit_result.gap_mm = circuit_jacket.gap_mm; circuit_result.type = circuit_jacket.type;
    circuit_result.name = circuit.name; circuit_result.mass_flow = circuit.mass_flow; circuit_result.outlet_mass_flow = mass_flow; circuit_result.coolant_side_diameter = coolant_side_diameter;
    jacket_result.circuit_results(circuit_index) = circuit_result; %#ok<AGROW>
    [min_margin, min_index] = min(circuit_result.burnout_margin);
    summary = struct('name', circuit.name, 'max_gas_side_wall_temp', max(circuit_result.gas_side_wall_temp), 'max_coolant_side_wall_temp', max(circuit_result.coolant_side_wall_temp), ...
        'min_burnout_margin', min_margin, 'min_burnout_margin_position', circuit_result.axial_position(min_index), 'film_boiling', any(circuit_result.film_boiling), 'boils', any(circuit_result.boiling), ...
        'boiling_start_position', circuit_result.axial_position(find(circuit_result.boiling, 1)), 'outlet_temp', circuit_result.temperature(find(circuit_result.temperature > 0, 1, 'last')), ...
        'pressure_drop_kPa', jacket_inputs.inlet_pressure_MPa*1e3 - pressure, 'heat_rate', heat_in, 'max_velocity', max(circuit_result.velocity), ...
        'water_reaches_boiling', any(circuit_result.temperature(2:end) >= circuit_result.boiling_temp - 0.5), 'failed', circuit_result.failed);
    summary.feed_tube_pressure_drop_kPa = circuit_result.feed_tube_pressure_drop_kPa; summary.return_pressure_drop_kPa = circuit_result.return_pressure_drop_kPa; summary.feed_tube_velocity = circuit_result.feed_tube_velocity; summary.feed_tube_reach = circuit_result.feed_tube_reach;
    summary.film_mass_flow = sum(bleed_flows);
    summary.max_gas_side_wall_temp_film = max([circuit_result.gas_side_wall_temp(circuit_result.film); NaN]); summary.max_gas_side_wall_temp_no_film = max([circuit_result.gas_side_wall_temp(~circuit_result.film); NaN]);
    [min_sigma, sort_order] = min(circuit_result.cavitation_number); boiling_stations = circuit_result.boiling;
    summary.entrance_cavitation_number = circuit_result.entrance_cavitation_number; summary.entrance_cavitates = circuit_result.entrance_cavitation_number < 1;
    summary.min_cavitation_number = min_sigma; summary.min_cavitation_position = circuit_result.axial_position(sort_order);
    summary.boiling_end_position = circuit_result.axial_position(find(boiling_stations, 1, 'last'));
    summary.max_boiling_subcooling = max([circuit_result.subcooling(boiling_stations); NaN]);                  % subcooling where bubbles collapse [K]
    summary.bubble_collapse_pressure_MPa = max([circuit_result.passage_pressure_kPa(boiling_stations) - circuit_result.vapor_pressure_kPa(boiling_stations); NaN])/1e3;       % collapse driving pressure [MPa]
    summary.onset_of_void = any(circuit_result.onset_of_void); summary.onset_of_void_position = circuit_result.axial_position(find(circuit_result.onset_of_void, 1));
    summary.min_onset_of_void_margin = min([circuit_result.subcooling(boiling_stations)./circuit_result.onset_of_void_subcooling(boiling_stations); NaN]);     % > 1: bubbles still collapse
    jacket_result.summary(circuit_index) = summary; %#ok<AGROW>
end
diffusivity = wall_props.conductivity(400)/(wall_props.density*wall_props.heat_capacity(400));
jacket_result.settling_time = 2*max([jacket_result.circuit_results.wall_thickness])^2/diffusivity;
jacket_result.material = wall_props.name;
end

function fields = transientFields(station_count)
fields = struct('table_temps', 125:25:1400, 'conductance', nan(station_count, 1), 'nucleate_factor', zeros(station_count, 1), ...
    'burnout_flux', inf(station_count, 1), 'film_conductance', nan(station_count, 1)); fields.gas_flux = nan(station_count, numel(fields.table_temps));
end

function nusselt = nuWater(reynolds, prandtl, friction_factor, hydraulic_diameter, run_length)
% Gnielinski (1976) with the passage's friction factor; rough walls help heat transfer
% only up to about 4x the smooth friction factor. Laminar below Re 2300, linear blend
% up to Re 4000 (Gnielinski 1995). Local thermal-entry enhancement from Gnielinski's
% mean-Nusselt length factor 1 + (D/L)^(2/3):  Nu_x = Nu_fd*(1 + (1/3)(D/x)^(2/3)).
smooth_friction = (0.790*log(max(reynolds, 4000)) - 1.64)^-2;                 % smooth (Petukhov)
limited_friction = min(max(friction_factor, smooth_friction), 4*smooth_friction);
gnielinski = @(re_value) (limited_friction/8)*(re_value - 1000)*prandtl/(1 + 12.7*sqrt(limited_friction/8)*(prandtl^(2/3) - 1));
if reynolds >= 4000, nusselt = gnielinski(reynolds);
elseif reynolds <= 2300, nusselt = 4.36;
else, blend = (reynolds - 2300)/1700; nusselt = (1 - blend)*4.36 + blend*gnielinski(4000);
end
nusselt = nusselt*(1 + (1/3)*(hydraulic_diameter/max(run_length, hydraulic_diameter))^(2/3));
end

function net_heat_flux = filmQ(wall_temp, heat_transfer_coeff_lookup, adiabatic_temp_lookup, mass_flux, film_gas_cp, bulk_enthalpy, pressure, fluid_file)
% net heat flux into the liner with transpiration: blowing thins the boundary layer's
% heat transfer (Kays & Crawford: St/St0 = ln(1+B)/B, B = m''*gas_heat_capacity/h0), and the bled
% coolant warms from the bulk enthalpy to the wall temperature (boiling included) on its
% way through the liner
bare_heat_transfer_coeff = heat_transfer_coeff_lookup(wall_temp);
blowing = mass_flux*film_gas_cp/bare_heat_transfer_coeff;
if blowing > 1e-9, blowing_factor = log1p(blowing)/blowing; else, blowing_factor = 1; end
wall_enthalpy = refpropm('H','T',min(wall_temp, 1150),'P',pressure,fluid_file);
net_heat_flux = bare_heat_transfer_coeff*blowing_factor*(adiabatic_temp_lookup(wall_temp) - wall_temp) - mass_flux*(wall_enthalpy - bulk_enthalpy);
end

function min_pressure_kPa = sat_P_floor()
min_pressure_kPa = 25;          % kPa: below this the water circuit has lost its pressure
end

function [loss_coefficient, contraction] = edgeLoss(jacket_inputs)
% entrance loss coefficient and vena-contracta area ratio of the passage inlet
if ~isfield(jacket_inputs, 'inlet_edge'), jacket_inputs.inlet_edge = 'sharp'; end
switch lower(jacket_inputs.inlet_edge)
    case 'sharp',   loss_coefficient = 0.5;  contraction = 0.62;
    case 'rounded', loss_coefficient = 0.05; contraction = 1.0;
    otherwise, error('rdeWaterJacket: jacket.inlet_edge must be sharp or rounded.');
end
end

function vapor_pressure = psatT(temp)
% water vapor pressure [kPa] (Wagner & Pruss 1993, IAPWS), 273-647 K
critical_temp = 647.096; reduced_gap = 1 - min(temp, critical_temp)/critical_temp;
coeffs = [-7.85951783 1.84408259 -11.7866497 22.6807411 -15.9618719 1.80122502];
vapor_pressure = 22064*exp(critical_temp/min(temp, critical_temp)*(coeffs(1)*reduced_gap + coeffs(2)*reduced_gap^1.5 + coeffs(3)*reduced_gap^3 + coeffs(4)*reduced_gap^3.5 + coeffs(5)*reduced_gap^4 + coeffs(6)*reduced_gap^7.5));
end

function [wall_temp, is_boiling] = coolWall(coolant_heat_flux, bulk_temp, effective_heat_transfer_coeff, water)
single_phase_wall_temp = bulk_temp + coolant_heat_flux/effective_heat_transfer_coeff;                                    % single phase
is_boiling = false; wall_temp = single_phase_wall_temp;
if single_phase_wall_temp > water.boiling_temp
    boiling_wall_temp = water.nucleate_wall_temp(coolant_heat_flux);
    if boiling_wall_temp < single_phase_wall_temp, wall_temp = boiling_wall_temp; is_boiling = true; end
end
end

function [flow_area, hydraulic_diameter, wetted_area_ratio, coolant_side_diameter] = geom(jacket_inputs, side, hot_diameter, wall_thickness)
if strcmp(side, 'outer'), coolant_side_diameter = hot_diameter + 2*wall_thickness; else, coolant_side_diameter = max(hot_diameter - 2*wall_thickness, 2e-3); end
switch lower(jacket_inputs.type)
    case 'annular_gap'
        gap = jacket_inputs.gap_mm/1e3;
        if isfield(jacket_inputs, 'flow_area_mm2') && ~isempty(jacket_inputs.flow_area_mm2) && ~strcmp(side, 'outer')
            % shaped insert: constant flow area, so the gap narrows where the diameter is large
            set_area = jacket_inputs.flow_area_mm2*1e-6; discriminant = coolant_side_diameter^2 - 4*set_area/pi;
            if discriminant > 0, flow_area = set_area; hydraulic_diameter = coolant_side_diameter - sqrt(discriminant);           % Dh = 2 x gap
            else, flow_area = pi/4*coolant_side_diameter^2; hydraulic_diameter = coolant_side_diameter;                          % narrower than the insert: open cavity
            end
        elseif strcmp(side, 'outer'), flow_area = pi/4*((coolant_side_diameter + 2*gap)^2 - coolant_side_diameter^2); hydraulic_diameter = 2*gap;
        else, flow_area = pi/4*(coolant_side_diameter^2 - max(coolant_side_diameter - 2*gap, 0)^2); hydraulic_diameter = 2*gap;
        end
        wetted_area_ratio = hot_diameter/coolant_side_diameter;
    case 'channels'
        channel_height = jacket_inputs.channel_height_mm/1e3; count = jacket_inputs.number_of_channels;
        channel_width = max(pi*coolant_side_diameter/count - jacket_inputs.rib_width_mm/1e3, 0.3e-3);
        flow_area = count*channel_width*channel_height; hydraulic_diameter = 2*channel_width*channel_height/(channel_width + channel_height); wetted_area_ratio = (pi*hot_diameter)/(count*channel_width);   % refined by fin()
    case 'drilled'
        hole_diameter = jacket_inputs.hole_diameter_mm/1e3; count = jacket_inputs.number_of_holes;
        coolant_side_diameter = coolant_side_diameter + sign(coolant_side_diameter - hot_diameter)*hole_diameter;                       % hole centers
        flow_area = count*pi*hole_diameter^2/4; hydraulic_diameter = hole_diameter; wetted_area_ratio = (pi*hot_diameter)/(count*pi*hole_diameter/2);   % heat enters the hot half of each hole
    otherwise
        error('rdeWaterJacket: jacket.type must be annular_gap, channels or drilled.');
end
end

function enhancement = fin(jacket_inputs, coolant_heat_transfer_coeff, wall_props, coolant_temp, hot_diameter, wall_thickness)
% channel ribs act as fins (heat enters the channel floor and both side walls)
enhancement = 1;
if strcmpi(jacket_inputs.type, 'channels')
    channel_height = jacket_inputs.channel_height_mm/1e3; rib_width = jacket_inputs.rib_width_mm/1e3; count = jacket_inputs.number_of_channels;
    coolant_side_diameter = hot_diameter + 2*wall_thickness; channel_width = max(pi*coolant_side_diameter/count - rib_width, 0.3e-3);
    fin_parameter = sqrt(2*coolant_heat_transfer_coeff/(wall_props.conductivity(coolant_temp)*rib_width)); fin_efficiency = tanh(fin_parameter*channel_height)/(fin_parameter*channel_height);
    enhancement = (channel_width + 2*fin_efficiency*channel_height)/channel_width;
end
end
