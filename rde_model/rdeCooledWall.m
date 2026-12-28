function cooled = rdeCooledWall(inputs, circuits, circuit_results, wall_thickness, wall_props, temp_limit, coking_limit)
% RDECOOLEDWALL  Temperature of a cooled liner over time: ignition, burn, shutdown, loss of coolant.
%
%   C = rdeCooledWall(in, circuits, steady, thickness [m], wall_props, temp_limit [K], coking_limit [K])
%
% circuits(k) and steady(k) are what rdeWaterJacket / rdeRegen take and return. Coolant is already
% flowing at ignition and keeps flowing after shutdown.
%
% Per station, one-dimensional conduction through the liner with k(T) and cp(T), implicit in time
% with small steps after every event:
%   gas side      the same wall-temperature-dependent heat flux as the steady solver (film cooling included)
%   coolant side  single phase, or nucleate boiling where that carries more heat; past the critical heat
%                 flux a vapor film covers the wall for the rest of the run
%   coolant       heats up along the passage with the heat it picks up at that moment
%                 (passage transit, ~10 ms, is treated as instant)
% So a long burn settles to the steady solver's answer; steady_difference_K says how closely.
%
% Kept at their steady values: coolant heat transfer coefficient, pressure, boiling point and critical
% heat flux. Left out: heat stored in the ribs and the jacket's outer shell, conduction along the liner.
%
% Two runs are made:
%   the test      flame on for burn_time_s, coolant on throughout
%   loss case     coolant stops at coolant_loss_time_s with the flame still on; the passage is taken as
%                 empty at once, so the time left before the wall limit is on the short side
%
% C(k): name, axial_position, time, gas_side_wall_temp and coolant_side_wall_temp (station x time),
%   heat_in, heat_out (W versus time, whole circuit), outlet_temp, min_burnout_margin, energy_residual_fraction,
%   settling_time_s (hottest station within 5% of its steady rise), steady_difference_K, time_to_limit_s,
%   (NaN if the steady solver hit the end of its material data, where it stops climbing)
%   burnout_time_s, coking_time_s, and loss (the same fields for the loss case, plus time_to_limit_after_loss_s)

if nargin < 7, coking_limit = NaN; end
for index = 1:numel(circuits)
    if numel(wall_thickness) > 1, thickness = wall_thickness(index); else, thickness = wall_thickness; end
    if numel(wall_props) > 1, material = wall_props(index); else, material = wall_props; end
    if numel(temp_limit) > 1, limit = temp_limit(index); else, limit = temp_limit; end
    steady = circuit_results(index);
    if any(~isfinite(steady.gas_side_wall_temp))
        warning('rdeCooledWall:steadyFailed', 'The steady %s circuit broke down part way, so it has no transient.', steady.name); continue
    end
    setup = prepare(inputs, circuits(index), steady, thickness, material);
    result = march(setup, inputs.simulation_time_s, inputs.burn_time_s, Inf);
    result = summarize(result, setup, limit, coking_limit);
    burn_end = find(result.time >= inputs.burn_time_s - 1e-9, 1);
    result.steady_gas_side_wall_temp = steady.gas_side_wall_temp;
    result.steady_difference_K = max(abs(result.gas_side_wall_temp(:, burn_end) - steady.gas_side_wall_temp));
    if max(steady.gas_side_wall_temp) >= material.temp_range(2) - 1.5, result.steady_difference_K = NaN; end     % steady solver stopped at the end of its material data
    [steady_peak, hottest] = max(steady.gas_side_wall_temp); result.hottest_station = hottest;
    result.settling_time_s = result.time(find(result.gas_side_wall_temp(hottest, :) >= setup.start_temp + 0.95*(steady_peak - setup.start_temp), 1));
    if isempty(result.settling_time_s), result.settling_time_s = Inf; end

    loss_time = inputs.coolant_loss_time_s; if ischar(loss_time) || isstring(loss_time), loss_time = 0.5*inputs.burn_time_s; end
    loss = summarize(march(setup, loss_time + 1, Inf, loss_time), setup, limit, coking_limit);
    loss.loss_time_s = loss_time; loss.time_to_limit_after_loss_s = max(loss.time_to_limit_s - loss_time, 0);
    result.loss = loss;
    if ~exist('cooled', 'var'), cooled = result; else, cooled(end+1) = result; end %#ok<AGROW>
end
if ~exist('cooled', 'var'), cooled = []; end
end

function setup = prepare(inputs, circuit, steady, thickness, wall_props)
setup.name = steady.name; setup.axial_position = circuit.axial_position(:); setup.wall_props = wall_props; setup.cell_count = inputs.number_of_liner_cells;
setup.cell_size = thickness/setup.cell_count; setup.max_time_step = inputs.time_step_s;
setup.area = pi*circuit.diameter(:).*circuit.surface_length(:);
setup.start_temp = steady.temperature(1);
% gas side: heat flux tabulated against wall temperature
setup.table_temps = [steady.coolant_side.table_temps]; setup.gas_flux = steady.coolant_side.gas_flux;
trial_temps = circuit.trial_wall_temps(:)'; clamped = min(max(setup.table_temps, trial_temps(1)), trial_temps(end));
setup.bare_gas_flux = interp1(trial_temps, circuit.avg_heat_transfer_coeff', clamped)'.*(interp1(trial_temps, circuit.adiabatic_wall_temp', clamped)' - setup.table_temps);
% coolant side, all per unit of HOT wall area
setup.conductance = steady.coolant_side.conductance; setup.nucleate_factor = steady.coolant_side.nucleate_factor;
setup.burnout_flux = steady.coolant_side.burnout_flux; setup.film_conductance = steady.coolant_side.film_conductance;
setup.boiling_temp = steady.boiling_temp; setup.boiling_temp(~isfinite(setup.boiling_temp)) = Inf;
% coolant temperature from the enthalpy it has picked up
setup.mass_flow = steady.station_mass_flow; setup.inlet_enthalpy = steady.bulk_enthalpy(1);
[enthalpies, kept] = unique(steady.bulk_enthalpy); setup.bulk_temp_at = griddedInterpolant(enthalpies, steady.temperature(kept), 'linear', 'linear');
end

function result = march(setup, end_time, flame_off_time, coolant_loss_time)
time = timeSteps(end_time, [flame_off_time, coolant_loss_time], setup.max_time_step);
station_count = numel(setup.area); cell_count = setup.cell_count; wall_props = setup.wall_props; dx = setup.cell_size;
temps = setup.start_temp*ones(station_count, cell_count);                    % column 1 touches the gas, the last the coolant
hot_temp = temps(:, 1); cold_temp = temps(:, end); vapor_film = false(station_count, 1); bulk_temp = setup.start_temp*ones(station_count, 1);
[result.gas_side_wall_temp, result.coolant_side_wall_temp] = deal(setup.start_temp*ones(station_count, numel(time)));
[result.heat_in, result.heat_out] = deal(zeros(1, numel(time))); result.outlet_temp = setup.start_temp*ones(1, numel(time)); result.min_burnout_margin = inf(1, numel(time));
coolant_flux = zeros(station_count, 1); burnout_time = Inf;
for step = 2:numel(time)
    time_step = time(step) - time(step-1); old_temps = temps;
    flame_on = time(step) <= flame_off_time + 1e-12; coolant_on = time(step) <= coolant_loss_time + 1e-12;
    for pass = 1:30
        previous = temps;
        conductivity = wall_props.conductivity(temps); storage = wall_props.density*wall_props.heat_capacity(0.5*(temps + old_temps))*dx/time_step;
        between = 2*conductivity(:, 1:end-1).*conductivity(:, 2:end)./(conductivity(:, 1:end-1) + conductivity(:, 2:end))/dx;
        hot_resistance = dx/2./conductivity(:, 1); cold_resistance = dx/2./conductivity(:, end);
        % fluxes linearized about the present surface temperatures, seen through half a cell of metal
        if flame_on, table = setup.gas_flux; if ~coolant_on, table = setup.bare_gas_flux; end
            [flux, slope] = lookup(setup.table_temps, table, hot_temp); slope = min(slope, 0);
        else, [flux, slope] = deal(zeros(station_count, 1)); end
        gas_constant = (flux - slope.*hot_temp)./(1 - slope.*hot_resistance); gas_slope = slope./(1 - slope.*hot_resistance);       % q = constant + slope*T(1)
        if coolant_on, [flux, slope] = coolantFlux(setup, cold_temp, bulk_temp, vapor_film); else, [flux, slope] = deal(zeros(station_count, 1)); end
        cool_constant = (flux - slope.*cold_temp)./(1 + slope.*cold_resistance); cool_slope = slope./(1 + slope.*cold_resistance);
        diagonal = storage; diagonal(:, 1:end-1) = diagonal(:, 1:end-1) + between; diagonal(:, 2:end) = diagonal(:, 2:end) + between;
        right_side = storage.*old_temps;
        diagonal(:, 1) = diagonal(:, 1) - gas_slope; right_side(:, 1) = right_side(:, 1) + gas_constant;
        diagonal(:, end) = diagonal(:, end) + cool_slope; right_side(:, end) = right_side(:, end) - cool_constant;
        temps = tridiagonal(-between, diagonal, right_side);
        gas_flux = gas_constant + gas_slope.*temps(:, 1); coolant_flux = cool_constant + cool_slope.*temps(:, end);
        hot_temp = temps(:, 1) + gas_flux.*hot_resistance; cold_temp = temps(:, end) - coolant_flux.*cold_resistance;
        picked_up = [0; cumsum(coolant_flux(1:end-1).*setup.area(1:end-1)./setup.mass_flow(1:end-1))];
        if coolant_on, bulk_temp = setup.bulk_temp_at(setup.inlet_enthalpy + picked_up); end
        if max(abs(temps - previous), [], 'all') < 1e-4, break; end
    end
    margin = setup.burnout_flux./max(coolant_flux, 1); wetted = ~vapor_film & cold_temp > setup.boiling_temp;
    if coolant_on
        result.min_burnout_margin(step) = min(margin(~vapor_film)); newly_dry = wetted & margin < 1;
        if any(newly_dry) && isinf(burnout_time), burnout_time = time(step); end
        vapor_film = vapor_film | newly_dry;
        result.outlet_temp(step) = setup.bulk_temp_at(setup.inlet_enthalpy + picked_up(end) + coolant_flux(end)*setup.area(end)/setup.mass_flow(end));
    else, result.outlet_temp(step) = NaN;
    end
    result.gas_side_wall_temp(:, step) = hot_temp; result.coolant_side_wall_temp(:, step) = cold_temp;
    result.heat_in(step) = sum(gas_flux.*setup.area); result.heat_out(step) = sum(coolant_flux.*setup.area);
    if ~flame_on && time(step-1) <= flame_off_time + 1e-12, result.shutdown_index = step - 1; end
end
result.time = time; result.burnout_time_s = burnout_time; result.vapor_film = vapor_film;
% energy balance: heat in - heat out against the enthalpy now in the metal
enthalpy_temps = 1:0.25:6000; enthalpy = cumtrapz(enthalpy_temps, wall_props.heat_capacity(enthalpy_temps));
stored = sum(wall_props.density*dx*setup.area.*(interp1(enthalpy_temps, enthalpy, temps) - interp1(enthalpy_temps, enthalpy, setup.start_temp)), 'all');
steps = [0 diff(time)]; result.total_heat_in = sum(result.heat_in.*steps); result.total_heat_out = sum(result.heat_out.*steps);
result.energy_residual_fraction = abs(result.total_heat_in - result.total_heat_out - stored)/result.total_heat_in;
end

function result = summarize(result, setup, temp_limit, coking_limit)
result.name = setup.name; result.axial_position = setup.axial_position; result.temp_limit = temp_limit;
result.time_to_limit_s = firstTime(result.time, max(result.gas_side_wall_temp, [], 1), temp_limit);
result.coking_time_s = firstTime(result.time, max(result.coolant_side_wall_temp, [], 1), coking_limit);
end

function crossing = firstTime(time, peak_temp, limit)
% when the hottest spot first reaches the limit, interpolated between steps (Inf = never)
index = find(peak_temp >= limit, 1);
if isempty(index), crossing = Inf; elseif index == 1, crossing = 0;
else, crossing = interp1(peak_temp([index-1 index]), time([index-1 index]), limit); end
end

function [flux, slope] = coolantFlux(setup, wall_temp, bulk_temp, vapor_film)
% heat flux into the coolant per hot area, and its slope with wall temperature
flux = setup.conductance.*(wall_temp - bulk_temp); slope = setup.conductance;
superheat = max(wall_temp - setup.boiling_temp, 0); nucleate_flux = setup.nucleate_factor.*superheat.^2;
boiling = superheat > 0 & nucleate_flux > flux;
flux(boiling) = nucleate_flux(boiling); slope(boiling) = 2*setup.nucleate_factor(boiling).*superheat(boiling);
flux(vapor_film) = setup.film_conductance(vapor_film).*(wall_temp(vapor_film) - setup.boiling_temp(vapor_film)); slope(vapor_film) = setup.film_conductance(vapor_film);
end

function [values, slopes] = lookup(points, table, at)
spacing = points(2) - points(1); lower = min(max(floor((at - points(1))/spacing) + 1, 1), numel(points) - 1); rows = (1:numel(at))';
low_values = table(sub2ind(size(table), rows, lower)); slopes = (table(sub2ind(size(table), rows, lower + 1)) - low_values)/spacing;
values = low_values + slopes.*(at - points(lower)');
end

function time = timeSteps(end_time, events, max_step)
% steps start at 10 microseconds after ignition and after every event, then grow by 10%
edges = unique([0, events(isfinite(events) & events > 0 & events < end_time), end_time]); time = 0;
for interval = 1:numel(edges) - 1
    steps = min(1e-5*1.1.^(0:ceil(log(max_step/1e-5)/log(1.1))), max_step); elapsed = cumsum(steps); span = edges(interval+1) - edges(interval);
    if elapsed(end) < span, extra = ceil((span - elapsed(end))/max_step); elapsed = [elapsed, elapsed(end) + (1:extra)*(span - elapsed(end))/extra]; %#ok<AGROW>
    else, elapsed = [elapsed(elapsed < span*(1 - 1e-9)), span]; end
    time = [time, edges(interval) + elapsed]; %#ok<AGROW>
    time(end) = edges(interval+1);
end
end

function solution = tridiagonal(off_diagonal, diagonal, right_side)
% symmetric tridiagonal systems, one per row, solved together (Thomas algorithm)
count = size(diagonal, 2); ratio = zeros(size(off_diagonal)); solution = right_side;
ratio(:, 1) = off_diagonal(:, 1)./diagonal(:, 1); solution(:, 1) = right_side(:, 1)./diagonal(:, 1);
for column = 2:count
    pivot = diagonal(:, column) - off_diagonal(:, column-1).*ratio(:, column-1);
    if column < count, ratio(:, column) = off_diagonal(:, column)./pivot; end
    solution(:, column) = (right_side(:, column) - off_diagonal(:, column-1).*solution(:, column-1))./pivot;
end
for column = count-1:-1:1, solution(:, column) = solution(:, column) - ratio(:, column).*solution(:, column+1); end
end
