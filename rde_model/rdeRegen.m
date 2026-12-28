function regen = rdeRegen(inputs, engine, circuits)
% RDEREGEN  Steady regenerative cooling of the RDE walls.
%
%   R = rdeRegen(in, g, circuits)
%
% circuits(1) = outer wall, circuits(2) = inner wall/plug, each with fields
%   name, D (hot-wall diameter along the coolant path, coolant inlet first) [m],
%   ds (surface length of each station) [m], x (axial position, for plots),
%   side ('outer' channels outside the hot wall, 'inner' inside), material,
%   trial_wall_temps, hbar (nst x nTw), Taw (nst x nTw), and the channel struct
%   (number_of_channels, channel_height_mm, rib_width_mm).
%
% Per station (coolant marching from the nozzle end toward the injector):
%   gas side    q = hbar(T_wg)*(Taw_eff(T_wg) - T_wg)   (wave-cycle averaged in the chamber)
%   wall        q*t = theta(T_wg) - theta(T_wc)          (k = k(T), Kirchhoff transform)
%   coolant     q = hc_eff*(T_wc - T_b);  hc from Hess-Kunz form (H2) or
%               Sieder-Tate (CH4, water), rib fin efficiency included
%               water boils once T_wc > T_sat (Thom), and above the critical heat flux a vapor film
%               covers the wall and the cooling collapses (rdeBoiling). Heat flux there is per
%               channel-floor area, as in rdeWaterJacket (conservative: ignores the ribs' share)
%   energy      dH = q*pi*D*ds / mdot  -> T_b from the real-fluid enthalpy
%   momentum    dP = f*(ds/Dh)*rho*v^2/2, Haaland friction factor

switch lower(inputs.coolant)
    case 'fuel'
        fluid = engine.fuel; coolant_flow = engine.fuel_mass_flow;
        if ~(ischar(inputs.coolant_mass_flow_kgs) || isstring(inputs.coolant_mass_flow_kgs)), coolant_flow = inputs.coolant_mass_flow_kgs; end
    case 'h2o'
        fluid = 'H2O'; coolant_flow = inputs.coolant_mass_flow_kgs;
        if ischar(coolant_flow), error('rdeRegen: give coolant_mass_flow_kgs for a water circuit.'); end
    otherwise
        error('rdeRegen: coolant must be ''fuel'' or ''H2O''.');
end
switch fluid
    case 'H2',  fluid_file = 'hydrogen.fld';
    case 'CH4', fluid_file = 'methane.fld';
    case 'H2O', fluid_file = 'water.fld';
end
inlet_pressure = inputs.coolant_inlet_pressure_MPa*1e3;             % kPa
inlet_temp = inputs.coolant_inlet_temp_K;
% film / transpiration coolant bled through the spike: with coolant_mass_flow_kgs = 'fuel' it is
% supplied on top of the fuel flow, so the injected fuel stays at the design value
regen.film_mass_flow = 0;
for circuit_index = 1:numel(circuits)
    if isfield(circuits(circuit_index), 'bleed_mass_flow') && ~isempty(circuits(circuit_index).bleed_mass_flow), regen.film_mass_flow = regen.film_mass_flow + sum(circuits(circuit_index).bleed_mass_flow); end
end
if strcmpi(inputs.coolant, 'fuel') && (ischar(inputs.coolant_mass_flow_kgs) || isstring(inputs.coolant_mass_flow_kgs))
    coolant_flow = coolant_flow + regen.film_mass_flow;
end

march_circuit = @(circuit, mass_flow) marchCircuit(inputs, circuit, mass_flow, fluid_file, fluid, inlet_temp, inlet_pressure);
if isscalar(circuits)
    % outer wall only (inputs.regen_walls = 'outer'): all the coolant goes through it
    regen.inner_flow_fraction = 0;
    regen.circuit_results = marchCircuit(inputs, circuits(1), coolant_flow, fluid_file, fluid, inlet_temp, inlet_pressure, true);
    regen.mass_flow = coolant_flow; regen.fluid = fluid; regen.failed = regen.circuit_results.failed;
    if regen.failed
        warning('rdeRegen:fail', ['Coolant overheated or lost all pressure in the outer circuit: the ' ...
            'cooling design cannot carry this heat load. Increase coolant flow/pressure or channel size.']);
        regen.outlet_temp = NaN; regen.outlet_pressure_kPa = NaN; regen.total_heat_rate = NaN;
    else
        regen.outlet_temp = regen.circuit_results.temperature(end); regen.outlet_pressure_kPa = regen.circuit_results.outlet_pressure_kPa;
        regen.total_heat_rate = regen.circuit_results.heat_rate;
    end
    regen.injected_mass_flow = regen.circuit_results.outlet_mass_flow;
    regen = applyRegenChecks(regen, inputs, engine);
    return
end
if strcmpi(inputs.inner_flow_fraction, 'auto')
    % split that minimizes the hottest gas-side wall temperature of both circuits
    trial_fractions = linspace(0.05, 0.95, 19);
    peak_wall_temps = arrayfun(@maxWall, trial_fractions);
    [~, best_index] = min(peak_wall_temps);
    low = trial_fractions(max(best_index - 1, 1)); high = trial_fractions(min(best_index + 1, numel(trial_fractions)));
    inner_fraction = fminbnd(@maxWall, low, high, optimset('TolX', 2e-3));
elseif strcmpi(inputs.inner_flow_fraction, 'equalT')
    % scan the split, then refine where the two outlet temperatures cross
    trial_fractions = linspace(0.05, 0.95, 19);
    temp_differences = arrayfun(@diffOut, trial_fractions);
    circuit_index = find(isfinite(temp_differences(1:end-1)) & isfinite(temp_differences(2:end)) & sign(temp_differences(1:end-1)) ~= sign(temp_differences(2:end)), 1);
    if ~isempty(circuit_index)
        inner_fraction = fzero(@diffOut, trial_fractions([circuit_index circuit_index+1]), optimset('TolX', 1e-4));
    else
        peak_coolant_temps = arrayfun(@maxOut, trial_fractions);
        [~, best_index] = min(peak_coolant_temps);
        inner_fraction = trial_fractions(best_index);
        warning('rdeRegen:split', ['No flow split gives equal outlet temperatures; using inner ' ...
            'fraction %.2f (lowest peak coolant temperature). Check the channel sizes.'], inner_fraction);
    end
else
    inner_fraction = inputs.inner_flow_fraction;
end
regen.inner_flow_fraction = inner_fraction;
regen.circuit_results(1) = marchCircuit(inputs, circuits(1), (1 - inner_fraction)*coolant_flow, fluid_file, fluid, inlet_temp, inlet_pressure, true);
regen.circuit_results(2) = marchCircuit(inputs, circuits(2), inner_fraction*coolant_flow, fluid_file, fluid, inlet_temp, inlet_pressure, true);
regen.mass_flow = coolant_flow; regen.fluid = fluid;
regen.failed = regen.circuit_results(1).failed || regen.circuit_results(2).failed;
if regen.failed
    warning('rdeRegen:fail', ['Coolant overheated, choked or lost all pressure in the %s circuit: the ' ...
        'cooling design cannot carry this heat load. Change coolant flow/pressure or channel size.'], ...
        strjoin({regen.circuit_results([regen.circuit_results.failed]).name}, ' and '));
    regen.outlet_temp = NaN; regen.outlet_pressure_kPa = NaN; regen.total_heat_rate = NaN;
    regen = applyRegenChecks(regen, inputs, engine);
    return
end
% mixed outlet (film coolant has already left the center circuit)
outer_flow = regen.circuit_results(1).outlet_mass_flow; inner_flow = regen.circuit_results(2).outlet_mass_flow;
mixed_enthalpy = (outer_flow*regen.circuit_results(1).bulk_enthalpy(end) + inner_flow*regen.circuit_results(2).bulk_enthalpy(end))/(outer_flow + inner_flow);
outlet_pressure = min(regen.circuit_results(1).outlet_pressure_kPa, regen.circuit_results(2).outlet_pressure_kPa);
regen.outlet_temp = fzero(@(temp) refpropm('H','T',temp,'P',outlet_pressure,fluid_file) - mixed_enthalpy, [inlet_temp, 1199]);
regen.outlet_pressure_kPa = outlet_pressure;
regen.total_heat_rate = regen.circuit_results(1).heat_rate + regen.circuit_results(2).heat_rate;
regen.injected_mass_flow = outer_flow + inner_flow;
regen = applyRegenChecks(regen, inputs, engine);

    function temp_difference = diffOut(fraction)
        outer_result = march_circuit(circuits(1), (1 - fraction)*coolant_flow);
        inner_result = march_circuit(circuits(2), fraction*coolant_flow);
        if outer_result.failed || inner_result.failed, temp_difference = NaN; else, temp_difference = outer_result.temperature(end) - inner_result.temperature(end); end
    end
    function peak_temp = maxWall(fraction)
        outer_result = march_circuit(circuits(1), (1 - fraction)*coolant_flow);
        inner_result = march_circuit(circuits(2), fraction*coolant_flow);
        peak_temp = max([outer_result.gas_side_wall_temp; inner_result.gas_side_wall_temp]);
        if outer_result.failed || inner_result.failed, peak_temp = 1e4; end
    end
    function peak_temp = maxOut(fraction)
        outer_result = march_circuit(circuits(1), (1 - fraction)*coolant_flow);
        inner_result = march_circuit(circuits(2), fraction*coolant_flow);
        peak_temp = max([outer_result.temperature; inner_result.temperature]);
        if outer_result.failed || inner_result.failed, peak_temp = inf; end
    end
end

function circuit_result = marchCircuit(inputs, circuit, mass_flow, fluid_file, fluid, inlet_temp, inlet_pressure, tabulate)
if nargin < 8, tabulate = false; end               % true: also store what rdeCooledWall needs (slower)
wall_props = wallMaterial(circuit.material);
station_count = numel(circuit.diameter);
wall_thickness = inputs.wall_thickness_mm/1e3;
channel = circuit.channel_design;
bleed_flows = zeros(station_count, 1); film = []; is_hairpin = false; feed_tube = [];
if isfield(circuit, 'bleed_mass_flow') && ~isempty(circuit.bleed_mass_flow), bleed_flows = circuit.bleed_mass_flow(:); film = circuit.film; end
if isfield(circuit, 'hairpin') && ~isempty(circuit.hairpin), is_hairpin = circuit.hairpin; end
if isfield(circuit, 'feed_tube'), feed_tube = circuit.feed_tube; end
circuit_result.temperature = zeros(station_count+1, 1); circuit_result.pressure_kPa = circuit_result.temperature; circuit_result.bulk_enthalpy = circuit_result.temperature;
[circuit_result.gas_side_wall_temp, circuit_result.coolant_side_wall_temp, circuit_result.heat_flux, circuit_result.coolant_heat_transfer_coeff, circuit_result.velocity, circuit_result.reynolds_number, circuit_result.channel_width, circuit_result.hydraulic_diameter] = deal(zeros(station_count, 1));
[circuit_result.heat_flux_without_film, circuit_result.station_mass_flow] = deal(nan(station_count, 1)); circuit_result.film = bleed_flows > 0;
circuit_result.name = circuit.name; circuit_result.axial_position = circuit.axial_position; circuit_result.mass_flow = mass_flow; circuit_result.material = wall_props.name;
circuit_result.failed = false; circuit_result.overheat = false(station_count, 1);
circuit_result.heat_rate = 0; circuit_result.feed_tube_pressure_drop_kPa = 0; circuit_result.return_pressure_drop_kPa = 0; circuit_result.feed_tube_velocity = NaN; circuit_result.feed_tube_reach = NaN;
circuit_result.outlet_pressure_kPa = NaN; circuit_result.outlet_mass_flow = mass_flow - sum(bleed_flows); circuit_result.hairpin = is_hairpin; circuit_result.film_info = film;
[circuit_result.burnout_margin, circuit_result.boiling_temp, circuit_result.onset_of_void_margin, circuit_result.mass_flux] = deal(nan(station_count, 1)); [circuit_result.boiling, circuit_result.film_boiling, circuit_result.burnout_in_range] = deal(false(station_count, 1));
circuit_result.coolant_side = struct('table_temps', 125:25:1400, 'conductance', nan(station_count, 1), 'nucleate_factor', zeros(station_count, 1), ...
    'burnout_flux', inf(station_count, 1), 'film_conductance', nan(station_count, 1), 'gas_flux', nan(station_count, 52));       % for rdeCooledWall
circuit_result.mach_number = nan(station_count, 1); circuit_result.choked = false; circuit_result.feed_tube_mach = NaN;
bulk_temp = inlet_temp; pressure = inlet_pressure;
run_length = cumsum(circuit.surface_length(:)) - circuit.surface_length(:)/2;           % distance from the channel inlet (thermal entry)
mach_limit = 0.9;                                   % above this the incompressible channel relations break down
bulk_enthalpy = refpropm('H','T',bulk_temp,'P',pressure,fluid_file);
circuit_result.temperature(1) = bulk_temp; circuit_result.pressure_kPa(1) = pressure; circuit_result.bulk_enthalpy(1) = bulk_enthalpy;
if sum(bleed_flows) >= 0.98*mass_flow                       % not enough coolant in this circuit for the film
    circuit_result.failed = true; circuit_result.gas_side_wall_temp(:) = NaN; circuit_result.coolant_side_wall_temp(:) = NaN; circuit_result.heat_flux(:) = NaN; return
end
max_table_temp = 1150;                              % stay inside the property table
warning_state = warning('off', 'refpropm:range');
restore_warnings = onCleanup(@() warning(warning_state));
if ~isempty(feed_tube)
    % central feed tube up the center body: friction + exit loss; how far up the spike it fits
    [density, viscosity] = refpropm('DV','T',bulk_temp,'P',pressure,fluid_file);
    circuit_result.feed_tube_velocity = mass_flow/(density*pi*feed_tube.inner_diameter^2/4); tube_reynolds = density*circuit_result.feed_tube_velocity*feed_tube.inner_diameter/viscosity;
    tube_friction = (-1.8*log10((inputs.roughness_um*1e-6/feed_tube.inner_diameter/3.7)^1.11 + 6.9/tube_reynolds))^-2;
    circuit_result.feed_tube_pressure_drop_kPa = (tube_friction*feed_tube.length/feed_tube.inner_diameter + 1)*density*circuit_result.feed_tube_velocity^2/2/1e3;
    pressure = pressure - circuit_result.feed_tube_pressure_drop_kPa;
    circuit_result.feed_tube_mach = circuit_result.feed_tube_velocity/refpropm('A','T',bulk_temp,'P',pressure + circuit_result.feed_tube_pressure_drop_kPa,fluid_file);
    if circuit_result.feed_tube_mach > mach_limit
        circuit_result.failed = true; circuit_result.choked = true; circuit_result.gas_side_wall_temp(:) = NaN; circuit_result.coolant_side_wall_temp(:) = NaN; circuit_result.heat_flux(:) = NaN; return
    end
    [sorted_positions, sort_order] = sort(circuit.axial_position); free_radius = circuit.diameter(sort_order)/2 - wall_thickness - channel.channel_height_mm/1e3;
    first_blocked = find(free_radius < feed_tube.inner_diameter/2 + 1e-3, 1);             % 1 mm tube wall
    if isempty(first_blocked), circuit_result.feed_tube_reach = sorted_positions(end); else, circuit_result.feed_tube_reach = sorted_positions(max(first_blocked - 1, 1)); end
    if pressure <= 20, circuit_result.failed = true; circuit_result.gas_side_wall_temp(:) = NaN; circuit_result.coolant_side_wall_temp(:) = NaN; circuit_result.heat_flux(:) = NaN; return, end
    circuit_result.pressure_kPa(1) = pressure;
end
film_mass_flux = 0; film_gas_cp = 0;                             % film mass flux at the current station
for station = 1:station_count
    if strcmp(circuit.side, 'outer'), channel_base_diameter = circuit.diameter(station) + 2*wall_thickness; else, channel_base_diameter = max(circuit.diameter(station) - 2*wall_thickness, 1e-3); end
    % channels merge where the wall circumference gets too small (plug, spike)
    channel_count = min(channel.number_of_channels, max(1, floor(pi*channel_base_diameter/(channel.rib_width_mm/1e3 + inputs.min_channel_width_mm/1e3))));
    channel_pitch = pi*channel_base_diameter/channel_count;
    channel_width = channel_pitch - channel.rib_width_mm/1e3;
    channel_height = channel.channel_height_mm/1e3;
    flow_area = channel_count*channel_width*channel_height;
    hydraulic_diameter = 2*channel_width*channel_height/(channel_width + channel_height);
    [density, viscosity, fluid_conductivity, heat_capacity, sound_speed] = refpropm('DVLCA','T',bulk_temp,'P',pressure,fluid_file);
    velocity = mass_flow/(density*flow_area);
    reynolds = density*velocity*hydraulic_diameter/viscosity; prandtl = viscosity*heat_capacity/fluid_conductivity;
    circuit_result.mach_number(station) = velocity/sound_speed;
    if circuit_result.mach_number(station) > mach_limit                        % channel too small for this flow: it would choke
        circuit_result.failed = true; circuit_result.choked = true;
        circuit_result.temperature(station+1:end) = NaN; circuit_result.pressure_kPa(station+1:end) = NaN; circuit_result.bulk_enthalpy(station+1:end) = NaN;
        circuit_result.gas_side_wall_temp(station:end) = NaN; circuit_result.coolant_side_wall_temp(station:end) = NaN; circuit_result.heat_flux(station:end) = NaN;
        break
    end
    heat_transfer_coeff_lookup  = griddedInterpolant(circuit.trial_wall_temps, circuit.avg_heat_transfer_coeff(station,:), 'linear', 'nearest');
    adiabatic_temp_lookup = griddedInterpolant(circuit.trial_wall_temps, circuit.adiabatic_wall_temp(station,:),  'linear', 'nearest');
    station_area = pi*circuit.diameter(station)*circuit.surface_length(station);
    film_mass_flux = bleed_flows(station)/station_area; if film_mass_flux > 0, film_gas_cp = film.gas_heat_capacity; end
    entry_factor = 1 + (1/3)*(hydraulic_diameter/max(run_length(station), hydraulic_diameter))^(2/3);   % thermal entry length (Gnielinski length factor)
    circuit_result.mass_flux(station) = density*velocity;
    liquid_wall_temp = @(wall_temp) wall_temp;
    if strcmp(fluid, 'H2O')
        water = rdeBoiling(pressure, bulk_enthalpy, density*velocity, hydraulic_diameter); circuit_result.boiling_temp(station) = water.boiling_temp;
        if water.boiling_temp > bulk_temp, liquid_wall_temp = @(wall_temp) min(wall_temp, water.boiling_temp - 1); end    % viscosity of liquid, not vapor, at a boiling wall
    end
    coolant_heat_transfer_coeff_of = @(coolant_side_wall_temp) entry_factor*coolantH(fluid, reynolds, prandtl, fluid_conductivity, hydraulic_diameter, bulk_temp, liquid_wall_temp(coolant_side_wall_temp), viscosity, pressure, fluid_file);
    fin_heat_transfer_coeff = @(coolant_heat_transfer_coeff) finEff(coolant_heat_transfer_coeff, wall_props.conductivity(bulk_temp), channel.rib_width_mm/1e3, channel_height, channel_width, channel_pitch);
    coolant_heat_flux_of = @(cold_temp) fin_heat_transfer_coeff(coolant_heat_transfer_coeff_of(cold_temp))*(cold_temp - bulk_temp);       % per hot-wall area
    floor_share = channel_pitch/channel_width*circuit.diameter(station)/channel_base_diameter;                 % hot-wall area per channel-floor area
    if strcmp(fluid, 'H2O') && isfinite(water.boiling_temp)      % nucleate boiling takes over where it needs the cooler wall
        single_phase_flux_of = coolant_heat_flux_of;
        nucleate_flux_of = @(cold_temp) 1e6*(max(cold_temp - water.boiling_temp, 0)/(water.nucleate_wall_temp(1e6) - water.boiling_temp))^2/floor_share;
        coolant_heat_flux_of = @(cold_temp) max(single_phase_flux_of(cold_temp), nucleate_flux_of(cold_temp));
    end
    balance_residual = @(gas_side_wall_temp) gasQ(gas_side_wall_temp) - coolant_heat_flux_of(wallCold(gas_side_wall_temp));
    adiabatic_temp_600K = adiabatic_temp_lookup(600);
    upper_wall_temp = min(adiabatic_temp_600K, wall_props.temp_range(2)) - 1;
    if balance_residual(upper_wall_temp) > 0
        gas_side_wall_temp = upper_wall_temp;                  % wall would exceed the material data range (melting)
        circuit_result.overheat(station) = true;
    else
        gas_side_wall_temp = fzero(balance_residual, [bulk_temp + 0.05, upper_wall_temp]);
    end
    if strcmp(fluid, 'H2O')
        floor_heat_flux = gasQ(gas_side_wall_temp)*floor_share; cold_temp = wallCold(gas_side_wall_temp);
        circuit_result.burnout_margin(station) = water.burnout_heat_flux/floor_heat_flux; circuit_result.burnout_in_range(station) = water.in_range;
        if cold_temp > water.boiling_temp && circuit_result.burnout_margin(station) < 1
            % burnout: a vapor film insulates the channel, so solve the wall again with the film coefficient
            circuit_result.film_boiling(station) = true;
            balance_residual = @(wall_temp) gasQ(wall_temp) - fin_heat_transfer_coeff(water.film_coefficient)*(wallCold(wall_temp) - water.boiling_temp);
            if balance_residual(upper_wall_temp) > 0, gas_side_wall_temp = upper_wall_temp; circuit_result.overheat(station) = true;
            else, gas_side_wall_temp = fzero(balance_residual, [gas_side_wall_temp, upper_wall_temp]); end
        elseif isfinite(water.boiling_temp) && cold_temp > water.boiling_temp
            circuit_result.boiling(station) = nucleate_flux_of(cold_temp) >= single_phase_flux_of(cold_temp);
            % Saha & Zuber (1974): below this subcooling vapor builds up instead of collapsing (flow instability)
            if density*velocity*hydraulic_diameter*heat_capacity/fluid_conductivity > 7e4, void_subcooling = 153.8*floor_heat_flux/(density*velocity*heat_capacity);
            else, void_subcooling = 0.0022*floor_heat_flux*hydraulic_diameter/fluid_conductivity; end
            circuit_result.onset_of_void_margin(station) = (water.boiling_temp - bulk_temp)/void_subcooling;
        end
    end
    station_heat_flux = gasQ(gas_side_wall_temp); coolant_side_wall_temp = wallCold(gas_side_wall_temp);
    % for rdeCooledWall: coolant side per unit of hot area, gas side against wall temperature
    circuit_result.coolant_side.conductance(station) = fin_heat_transfer_coeff(coolant_heat_transfer_coeff_of(coolant_side_wall_temp));
    if strcmp(fluid, 'H2O') && isfinite(water.boiling_temp)
        circuit_result.coolant_side.nucleate_factor(station) = 1e6/(water.nucleate_wall_temp(1e6) - water.boiling_temp)^2/floor_share;
        circuit_result.coolant_side.burnout_flux(station) = water.burnout_heat_flux/floor_share;
        circuit_result.coolant_side.film_conductance(station) = fin_heat_transfer_coeff(water.film_coefficient);
    end
    if tabulate, circuit_result.coolant_side.gas_flux(station, :) = arrayfun(@gasQ, circuit_result.coolant_side.table_temps); end
    circuit_result.heat_flux_without_film(station) = heat_transfer_coeff_lookup(gas_side_wall_temp)*(adiabatic_temp_lookup(gas_side_wall_temp) - gas_side_wall_temp); circuit_result.station_mass_flow(station) = mass_flow;
    station_heat = station_heat_flux*station_area;
    bulk_enthalpy = bulk_enthalpy + station_heat/mass_flow; circuit_result.heat_rate = circuit_result.heat_rate + station_heat;
    friction_factor = (-1.8*log10((inputs.roughness_um*1e-6/hydraulic_diameter/3.7)^1.11 + 6.9/reynolds))^-2;
    pressure = pressure - friction_factor*(circuit.surface_length(station)/hydraulic_diameter)*density*velocity^2/2/1e3;
    mass_flow = mass_flow - bleed_flows(station);                          % film coolant leaves through the liner
    max_enthalpy = refpropm('H','T',max_table_temp,'P',max(pressure, 20),fluid_file);
    if pressure <= 20 || bulk_enthalpy >= max_enthalpy
        circuit_result.failed = true;
        circuit_result.temperature(station+1:end) = NaN; circuit_result.pressure_kPa(station+1:end) = NaN; circuit_result.bulk_enthalpy(station+1:end) = NaN;
        circuit_result.gas_side_wall_temp(station:end) = NaN; circuit_result.coolant_side_wall_temp(station:end) = NaN; circuit_result.heat_flux(station:end) = NaN;
        break
    end
    enthalpy_residual = @(trial_temp) refpropm('H','T',trial_temp,'P',pressure,fluid_file) - bulk_enthalpy;
    low_temp = max(bulk_temp - 5, 15);
    if enthalpy_residual(low_temp) > 0, low_temp = 15; end                  % large pressure drop: coolant may cool on expansion
    if enthalpy_residual(low_temp) > 0 || enthalpy_residual(max_table_temp) < 0          % no temperature fits: circuit has broken down
        circuit_result.failed = true;
        circuit_result.temperature(station+1:end) = NaN; circuit_result.pressure_kPa(station+1:end) = NaN; circuit_result.bulk_enthalpy(station+1:end) = NaN;
        circuit_result.gas_side_wall_temp(station:end) = NaN; circuit_result.coolant_side_wall_temp(station:end) = NaN; circuit_result.heat_flux(station:end) = NaN;
        break
    end
    new_temp = fzero(enthalpy_residual, [low_temp, max_table_temp]);
    % acceleration pressure drop: the heated gas expands and must speed up
    new_density = refpropm('D','T',new_temp,'P',pressure,fluid_file);
    acceleration_drop = (mass_flow/flow_area)^2*(1/new_density - 1/density)/1e3;
    if acceleration_drop > 0 && pressure - acceleration_drop > 20
        pressure = pressure - acceleration_drop;
        enthalpy_residual = @(trial_temp) refpropm('H','T',trial_temp,'P',pressure,fluid_file) - bulk_enthalpy;
        if enthalpy_residual(low_temp) < 0 && enthalpy_residual(max_table_temp) > 0, new_temp = fzero(enthalpy_residual, [low_temp, max_table_temp]); end
    end
    bulk_temp = new_temp;
    circuit_result.temperature(station+1) = bulk_temp; circuit_result.pressure_kPa(station+1) = pressure; circuit_result.bulk_enthalpy(station+1) = bulk_enthalpy;
    circuit_result.gas_side_wall_temp(station) = gas_side_wall_temp; circuit_result.coolant_side_wall_temp(station) = coolant_side_wall_temp; circuit_result.heat_flux(station) = station_heat_flux; circuit_result.coolant_heat_transfer_coeff(station) = coolant_heat_transfer_coeff_of(coolant_side_wall_temp); circuit_result.velocity(station) = velocity; circuit_result.reynolds_number(station) = reynolds;
    circuit_result.channel_width(station) = channel_width; circuit_result.hydraulic_diameter(station) = hydraulic_diameter;
end
if is_hairpin && ~circuit_result.failed
    % return leg of the U-channel: same channels, no heat exchange, plus the 180-degree turn
    [density, viscosity] = refpropm('DV','T',bulk_temp,'P',pressure,fluid_file);
    velocity = mass_flow/(density*flow_area); reynolds = density*velocity*hydraulic_diameter/viscosity;
    friction_factor = (-1.8*log10((inputs.roughness_um*1e-6/hydraulic_diameter/3.7)^1.11 + 6.9/reynolds))^-2;
    circuit_result.return_pressure_drop_kPa = (friction_factor*sum(circuit.surface_length)/hydraulic_diameter + inputs.regen_return_loss_coefficient)*density*velocity^2/2/1e3;
    pressure = pressure - circuit_result.return_pressure_drop_kPa;
    if pressure <= 20, circuit_result.failed = true; end
end
circuit_result.outlet_pressure_kPa = pressure; circuit_result.outlet_mass_flow = mass_flow;

    function heat_flux = gasQ(wall_temp)
        bare_heat_transfer_coeff = heat_transfer_coeff_lookup(wall_temp);
        if film_mass_flux > 0
            % transpiration: blowing reduces h (Kays & Crawford ln(1+B)/B) and the bled
            % coolant warms from the bulk to the wall temperature on its way through
            blowing = film_mass_flux*film_gas_cp/bare_heat_transfer_coeff;
            wall_enthalpy = refpropm('H','T',min(wall_temp, max_table_temp),'P',pressure,fluid_file);
            heat_flux = bare_heat_transfer_coeff*log1p(blowing)/blowing*(adiabatic_temp_lookup(wall_temp) - wall_temp) - film_mass_flux*(wall_enthalpy - bulk_enthalpy);
        else
            heat_flux = bare_heat_transfer_coeff*(adiabatic_temp_lookup(wall_temp) - wall_temp);
        end
    end
    function cold_temp = wallCold(wall_temp)
        cold_temp = wall_props.temp_from_kirchhoff(wall_props.kirchhoff(wall_temp) - gasQ(wall_temp)*wall_thickness);
    end
end

function coolant_heat_transfer_coeff = coolantH(fluid, reynolds, prandtl, conductivity, hydraulic_diameter, bulk_temp, wall_temp, bulk_viscosity, pressure, fluid_file)
switch fluid
    case 'H2'    % Hess & Kunz / Huzel-Huang form for supercritical hydrogen
        nusselt = 0.023*reynolds^0.8*prandtl^0.4*(bulk_temp/max(wall_temp, bulk_temp))^0.55;
    otherwise    % Sieder-Tate
        wall_viscosity = refpropm('V','T',max(wall_temp, bulk_temp),'P',pressure,fluid_file);
        nusselt = 0.027*reynolds^0.8*prandtl^(1/3)*(bulk_viscosity/wall_viscosity)^0.14;
end
coolant_heat_transfer_coeff = nusselt*conductivity/hydraulic_diameter;
end

function effective_heat_transfer_coeff = finEff(coolant_heat_transfer_coeff, wall_conductivity, rib_width, channel_height, channel_width, channel_pitch)
% heat enters over the channel pitch; ribs act as fins of height hch
fin_parameter = sqrt(2*coolant_heat_transfer_coeff/(wall_conductivity*rib_width));
fin_efficiency = tanh(fin_parameter*channel_height)/(fin_parameter*channel_height);
effective_heat_transfer_coeff = coolant_heat_transfer_coeff*(channel_width + 2*fin_efficiency*channel_height)/channel_pitch;
end

function regen = applyRegenChecks(regen, inputs, engine)
% Post-march checks:
%   1) Outlet pressure >= required fuel-manifold (or ambient) pressure + margin
%   2) Methane coking: coolant-side wall temperature <= methane_coking_temp_limit_K
%   3) Water: burnout margin (critical heat flux / heat flux) >= burnout_margin_limit and no vapor build-up
%   4) Methane/hydrogen: the model has no two-phase heat transfer for them, so flag coolant that is
%      below BOTH its critical pressure and temperature (it can boil), and warn where cold coolant above the
%      critical pressure meets a wall hotter than its pseudo-boiling temperature (a dense core
%      under a light, gas-like layer can cut heat transfer much like a vapor film)
if isfield(inputs, 'regen_outlet_pressure_margin_MPa'), margin_kPa = inputs.regen_outlet_pressure_margin_MPa*1e3; else, margin_kPa = 0; end
if isfield(inputs, 'methane_coking_temp_limit_K'), coking_limit_K = inputs.methane_coking_temp_limit_K; else, coking_limit_K = 700; end

if strcmpi(inputs.coolant, 'fuel') && isfield(engine, 'injector') && isfield(engine.injector, 'fuel_manifold_pressure')
    required_pressure_kPa = engine.injector.fuel_manifold_pressure/1e3 + margin_kPa;
    pressure_target = 'fuel manifold';
elseif strcmpi(inputs.coolant, 'fuel')
    required_pressure_kPa = engine.chamber_pressure/1e3 + margin_kPa;
    pressure_target = 'chamber';
else
    required_pressure_kPa = inputs.ambient_pressure_kPa + margin_kPa;
    pressure_target = 'ambient';
end

check_coking = strcmpi(regen.fluid, 'CH4');

for k = 1:numel(regen.circuit_results)
    circuit = regen.circuit_results(k);
    if circuit.failed || ~isfinite(circuit.outlet_pressure_kPa)
        regen.circuit_results(k).outlet_pressure_margin_kPa = NaN;
        regen.circuit_results(k).outlet_pressure_ok = false;
    else
        regen.circuit_results(k).outlet_pressure_margin_kPa = circuit.outlet_pressure_kPa - required_pressure_kPa;
        regen.circuit_results(k).outlet_pressure_ok = regen.circuit_results(k).outlet_pressure_margin_kPa >= 0;
    end

    station_count = numel(circuit.coolant_side_wall_temp);
    if any(isfinite(circuit.coolant_side_wall_temp))
        [max_twc, max_idx] = max(circuit.coolant_side_wall_temp);
        regen.circuit_results(k).max_coolant_side_wall_temp = max_twc;
        regen.circuit_results(k).max_coking_position = circuit.axial_position(max_idx);
    else
        regen.circuit_results(k).max_coolant_side_wall_temp = NaN;
        regen.circuit_results(k).max_coking_position = NaN;
    end

    if check_coking && ~circuit.failed && isfinite(regen.circuit_results(k).max_coolant_side_wall_temp)
        regen.circuit_results(k).coking_limit_K = coking_limit_K;
        regen.circuit_results(k).coking = circuit.coolant_side_wall_temp > coking_limit_K;
        regen.circuit_results(k).coking_margin_K = coking_limit_K - regen.circuit_results(k).max_coolant_side_wall_temp;
        regen.circuit_results(k).coking_ok = ~any(regen.circuit_results(k).coking);
    elseif check_coking
        regen.circuit_results(k).coking_limit_K = coking_limit_K;
        regen.circuit_results(k).coking = false(station_count, 1);
        regen.circuit_results(k).coking_margin_K = NaN;
        regen.circuit_results(k).coking_ok = false;
    else
        regen.circuit_results(k).coking_limit_K = NaN;
        regen.circuit_results(k).coking = false(station_count, 1);
        regen.circuit_results(k).coking_margin_K = NaN;
        regen.circuit_results(k).coking_ok = true;
    end
end

switch regen.fluid
    case 'CH4', critical_temp = 190.56; critical_pressure = 4599;       % [K], [kPa]
    case 'H2',  critical_temp = 33.15;  critical_pressure = 1296;
    otherwise,  critical_temp = NaN;    critical_pressure = NaN;
end
for k = 1:numel(regen.circuit_results)
    circuit = regen.circuit_results(k); count = numel(circuit.gas_side_wall_temp);
    pressures = circuit.pressure_kPa(1:count); bulk_temps = circuit.temperature(1:count);
    regen.circuit_results(k).min_burnout_margin = min(circuit.burnout_margin);
    regen.circuit_results(k).burnout_ok = ~strcmp(regen.fluid, 'H2O') || (~circuit.failed && min(circuit.burnout_margin) >= inputs.burnout_margin_limit);
    regen.circuit_results(k).onset_of_void = any(circuit.onset_of_void_margin <= 1);
    regen.circuit_results(k).can_boil = any(pressures < critical_pressure & bulk_temps < critical_temp & pressures > 0);
    regen.circuit_results(k).pseudo_boiling = false(count, 1);
    if isfinite(critical_temp)
        for station = find(pressures(:)' >= critical_pressure & bulk_temps(:)' < 2*critical_temp & isfinite(circuit.coolant_side_wall_temp(:)'))
            trial_temps = linspace(critical_temp, 2*critical_temp, 80);                       % pseudo-boiling temperature = heat-capacity peak
            [~, peak_index] = max(refpropm('C', 'T', trial_temps, 'P', pressures(station), [lower(fluidName(regen.fluid)) '.fld']));
            regen.circuit_results(k).pseudo_boiling(station) = bulk_temps(station) < trial_temps(peak_index) && circuit.coolant_side_wall_temp(station) > trial_temps(peak_index);
        end
    end
end
regen.critical_pressure_kPa = critical_pressure;
regen.boiling_ok = all([regen.circuit_results.burnout_ok]) && ~any([regen.circuit_results.onset_of_void]) && ~any([regen.circuit_results.can_boil]);

regen.required_outlet_pressure_kPa = required_pressure_kPa;
regen.outlet_pressure_target = pressure_target;
if regen.failed || ~isfinite(regen.outlet_pressure_kPa)
    regen.outlet_pressure_margin_kPa = NaN;
    regen.outlet_pressure_ok = false;
else
    regen.outlet_pressure_margin_kPa = regen.outlet_pressure_kPa - required_pressure_kPa;
    regen.outlet_pressure_ok = regen.outlet_pressure_margin_kPa >= 0;
end

regen.coking_checked = check_coking;
if check_coking
    regen.coking_limit_K = coking_limit_K;
    if regen.failed
        regen.max_coolant_side_wall_temp = NaN;
        regen.coking_margin_K = NaN;
        regen.coking_ok = false;
    else
        regen.max_coolant_side_wall_temp = max([regen.circuit_results.max_coolant_side_wall_temp]);
        regen.coking_margin_K = coking_limit_K - regen.max_coolant_side_wall_temp;
        regen.coking_ok = all([regen.circuit_results.coking_ok]);
    end
else
    regen.coking_limit_K = NaN;
    if regen.failed
        regen.max_coolant_side_wall_temp = NaN;
    else
        regen.max_coolant_side_wall_temp = max([regen.circuit_results.max_coolant_side_wall_temp]);
    end
    regen.coking_margin_K = NaN;
    regen.coking_ok = true;
end
end

function name = fluidName(fluid)
if strcmp(fluid, 'H2'), name = 'hydrogen'; else, name = 'methane'; end
end
