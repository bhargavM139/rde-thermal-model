function heatsink = rdeHeatSink(inputs, bodies)
% RDEHEATSINK  Transient conduction in uncooled (heat-sink) walls.
%
%   H = rdeHeatSink(in, bodies)
%
% For every axial station of every body, 1-D radial transient conduction with
% temperature-dependent k(T) and cp(T) (wallMaterial.m), implicit finite
% volumes with cells clustered toward the heated surface.
%   gas side : q = hbar(T_s)*(Taw_eff(T_s) - T_s), the wave-cycle-averaged
%              heat flux (the ~10 kHz wave loading only penetrates
%              ~0.05 mm; it is handled separately as a surface temperature swing)
%   far side : natural convection h_outside to 293 K (shell) or adiabatic
%              bore (solid body)
%
% Two histories are marched together:
%   * continuous burn (flame on for the whole simulation_time_s) -> time to the
%     allowable temperature ("failure time")
%   * actual test: flame off at burn_time_s, then the heat keeps soaking into
%     the wall (gas side adiabatic) -> what the thermocouples will record,
%     including their peak AFTER shutdown
%
% bodies(k) fields:
%   name, kind ('shell' heated at r_a; 'solid' heated at r_b; 'fin'), material,
%   r_a (nst x 1) inner radius, r_b (nst x 1) outer radius,
%   trial_wall_temps, hbar (nst x nTw), Taw (nst x nTw), x (nst x 1, for plots)
%
% Output H(k): t
%   continuous burn : Ts, Tback, q, Ttc (nst x nt x ndepth), time_to_limit (nst x 1)
%   actual test     : surface_temp_test, back_temp_test, thermocouple_temps_test, heat_flux_test
%   burn_end_temp_profiles / rc : radial profiles at burn end;  temp_profiles, profile_times : profiles
%                     (nst cell of n x ntp) at a few times, for thermal stress

time = 0:inputs.time_step_s:inputs.simulation_time_s;
time_count = numel(time);
burn_end_index = find(time >= inputs.burn_time_s - inputs.time_step_s/2, 1);
depth_count = numel(inputs.thermocouple_depths_mm);
snapshot_indices = unique(round(linspace(1, time_count, 60)));
snapshot_indices = unique([snapshot_indices, burn_end_index]);
for body_index = 1:numel(bodies)
    body = bodies(body_index);
    wall_props = wallMaterial(body.material);
    station_count = numel(body.inner_radius);
    temp_limit = allowT(inputs, wall_props);
    [surface_temps, back_temps, heat_fluxes, surface_temps_test, back_temps_test, heat_fluxes_test] = deal(zeros(station_count, time_count));
    [thermocouple_temps, thermocouple_temps_test] = deal(zeros(station_count, time_count, depth_count));
    time_to_limit = inf(station_count, 1);
    burn_end_profiles = cell(station_count, 1); burn_end_centers = cell(station_count, 1); profiles = cell(station_count, 1);
    if strcmp(body.kind, 'fin')
        [surface_temps, heat_fluxes, time_to_limit, surface_temps_test, heat_fluxes_test] = finBody(inputs, body, wall_props, time, temp_limit, burn_end_index);
        back_temps = surface_temps; back_temps_test = surface_temps_test;
        thermocouple_temps = repmat(surface_temps, 1, 1, depth_count); thermocouple_temps_test = repmat(surface_temps_test, 1, 1, depth_count);
    else
        for station = 1:station_count
            [cell_faces, cell_centers, heated_at_inner_radius] = grid1(body.kind, body.inner_radius(station), body.outer_radius(station), inputs.number_of_radial_cells);
            grid.cell_volume = pi*(cell_faces(2:end).^2 - cell_faces(1:end-1).^2); grid.cell_face_radii = cell_faces; grid.cell_center_radii = cell_centers; grid.kind = body.kind;
            cell_count = numel(cell_centers);
            if heated_at_inner_radius, grid.heated_cell_index = 1; grid.heated_surface_radius = cell_faces(1); else, grid.heated_cell_index = cell_count; grid.heated_surface_radius = cell_faces(end); end
            cell_depths = abs(cell_centers - grid.heated_surface_radius);
            grid.heat_transfer_coeff_lookup  = griddedInterpolant(body.trial_wall_temps, body.avg_heat_transfer_coeff(station, :), 'linear', 'nearest');
            grid.adiabatic_wall_temp_lookup = griddedInterpolant(body.trial_wall_temps, body.adiabatic_wall_temp(station, :),  'linear', 'nearest');
            burn_temps = inputs.initial_temp_K*ones(cell_count, 1); test_temps = burn_temps;
            profile_snapshots = zeros(cell_count, numel(snapshot_indices)); snapshot = 0;
            for time_index = 1:time_count
                if time_index > 1
                    time_step = time(time_index) - time(time_index-1);
                    burn_temps = radialStep(burn_temps, time_step, wall_props, grid, true, inputs);
                    if time_index > burn_end_index, test_temps = radialStep(test_temps, time_step, wall_props, grid, false, inputs); else, test_temps = burn_temps; end
                end
                [surface_temps(station,time_index), back_temps(station,time_index), heat_fluxes(station,time_index), thermocouple_temps(station,time_index,:)] = probe(burn_temps, grid, heated_at_inner_radius, cell_depths, inputs, true);
                [surface_temps_test(station,time_index), back_temps_test(station,time_index), heat_fluxes_test(station,time_index), thermocouple_temps_test(station,time_index,:)] = probe(test_temps, grid, heated_at_inner_radius, cell_depths, inputs, time_index <= burn_end_index);
                if burn_temps(grid.heated_cell_index) >= temp_limit && isinf(time_to_limit(station)), time_to_limit(station) = time(time_index); end
                if time_index == burn_end_index, burn_end_profiles{station} = burn_temps; burn_end_centers{station} = cell_centers; end
                if any(snapshot_indices == time_index), snapshot = snapshot + 1; profile_snapshots(:, snapshot) = test_temps; end
            end
            profiles{station} = profile_snapshots;
        end
    end
    heatsink(body_index).name = body.name; heatsink(body_index).kind = body.kind; heatsink(body_index).material = wall_props.name;  %#ok<AGROW>
    heatsink(body_index).axial_position = body.axial_position; heatsink(body_index).time = time; heatsink(body_index).burn_end_index = burn_end_index; heatsink(body_index).temp_limit = temp_limit;
    heatsink(body_index).surface_temp = surface_temps; heatsink(body_index).back_temp = back_temps; heatsink(body_index).heat_flux = heat_fluxes; heatsink(body_index).thermocouple_temps = thermocouple_temps; heatsink(body_index).time_to_limit = time_to_limit;
    heatsink(body_index).surface_temp_test = surface_temps_test; heatsink(body_index).back_temp_test = back_temps_test; heatsink(body_index).heat_flux_test = heat_fluxes_test; heatsink(body_index).thermocouple_temps_test = thermocouple_temps_test;
    heatsink(body_index).burn_end_temp_profiles = burn_end_profiles; heatsink(body_index).cell_center_radii = burn_end_centers;
    heatsink(body_index).temp_profiles = profiles; heatsink(body_index).profile_times = time(snapshot_indices);
    heatsink(body_index).inner_radius = body.inner_radius; heatsink(body_index).outer_radius = body.outer_radius;
end
end

function temps = radialStep(old_temps, time_step, wall_props, grid, flame_on, inputs)
temps = old_temps;
cell_count = numel(temps);
for picard_pass = 1:2
    conductivity = wall_props.conductivity(temps);
    face_conductivity = 2*conductivity(1:end-1).*conductivity(2:end)./(conductivity(1:end-1) + conductivity(2:end));
    conductance = 2*pi*face_conductivity./log(grid.cell_center_radii(2:end)./grid.cell_center_radii(1:end-1));     % W/(m K) per unit length
    heat_capacity_term = wall_props.density*wall_props.heat_capacity(temps).*grid.cell_volume(:)/time_step;
    diagonal = heat_capacity_term; right_side = heat_capacity_term.*old_temps;
    diagonal(1:end-1) = diagonal(1:end-1) + conductance; diagonal(2:end) = diagonal(2:end) + conductance;
    if flame_on
        surface_temp = temps(grid.heated_cell_index);
        gas_heat_transfer_coeff = grid.heat_transfer_coeff_lookup(surface_temp); adiabatic_wall_temp = grid.adiabatic_wall_temp_lookup(surface_temp);
        heated_perimeter = 2*pi*grid.heated_surface_radius;
        diagonal(grid.heated_cell_index) = diagonal(grid.heated_cell_index) + gas_heat_transfer_coeff*heated_perimeter; right_side(grid.heated_cell_index) = right_side(grid.heated_cell_index) + gas_heat_transfer_coeff*heated_perimeter*adiabatic_wall_temp;
    end
    if strcmp(grid.kind, 'shell')
        outer_perimeter = 2*pi*grid.cell_face_radii(end);
        diagonal(end) = diagonal(end) + inputs.outside_heat_transfer_coeff_Wm2K*outer_perimeter;
        right_side(end) = right_side(end) + inputs.outside_heat_transfer_coeff_Wm2K*outer_perimeter*293;
    end
    system_matrix = spdiags([[-conductance; 0], diagonal, [0; -conductance]], [-1 0 1], cell_count, cell_count);
    temps = system_matrix\right_side;
end
end

function [surface_temp, back_temp, heat_flux, thermocouple_temps] = probe(temps, grid, heated_at_inner_radius, cell_depths, inputs, flame_on)
surface_temp = temps(grid.heated_cell_index);
if heated_at_inner_radius, back_temp = temps(end); else, back_temp = temps(1); end
if flame_on, heat_flux = grid.heat_transfer_coeff_lookup(surface_temp)*(grid.adiabatic_wall_temp_lookup(surface_temp) - surface_temp); else, heat_flux = 0; end
thermocouple_temps = interp1(cell_depths, temps, inputs.thermocouple_depths_mm(:)/1e3, 'linear', 'extrap');
end

function [surface_temps, heat_fluxes, time_to_limit, surface_temps_test, heat_fluxes_test] = finBody(inputs, body, wall_props, time, temp_limit, burn_end_index)
% Spike / plug as an axial fin: radially lumped (copper Biot number is small),
% conduction along x with the local cross-section, heated over its perimeter.
% Base (x = first station) is adiabatic, as is the tip.
positions = body.axial_position(:); outer_radii = body.outer_radius(:); inner_radii = body.inner_radius(:);
node_count = numel(positions);
face_positions = [positions(1); 0.5*(positions(1:end-1) + positions(2:end)); positions(end)];
fin.axial_cell_length = diff(face_positions);
fin.node_spacing  = hypot(diff(positions), diff(outer_radii));
fin.node_surface_length = [fin.node_spacing(1); 0.5*(fin.node_spacing(1:end-1) + fin.node_spacing(2:end)); fin.node_spacing(end)];
fin.cross_section_area  = pi*max(outer_radii.^2 - inner_radii.^2, (0.2e-3)^2);
fin.interface_area = 2*fin.cross_section_area(1:end-1).*fin.cross_section_area(2:end)./(fin.cross_section_area(1:end-1) + fin.cross_section_area(2:end));
fin.perimeter = 2*pi*outer_radii;
fin.cell_volume = fin.cross_section_area.*fin.axial_cell_length;
time_count = numel(time);
[surface_temps, heat_fluxes, surface_temps_test, heat_fluxes_test] = deal(zeros(node_count, time_count)); time_to_limit = inf(node_count, 1);
heat_transfer_coeff_lookups = cell(node_count, 1); adiabatic_temp_lookups = heat_transfer_coeff_lookups;
for station = 1:node_count
    heat_transfer_coeff_lookups{station}  = griddedInterpolant(body.trial_wall_temps, body.avg_heat_transfer_coeff(station, :), 'linear', 'nearest');
    adiabatic_temp_lookups{station} = griddedInterpolant(body.trial_wall_temps, body.adiabatic_wall_temp(station, :),  'linear', 'nearest');
end
fin.heat_transfer_coeff_at = @(burn_temps) arrayfun(@(station) heat_transfer_coeff_lookups{station}(burn_temps(station)), (1:node_count)');
fin.adiabatic_wall_temp_at = @(burn_temps) arrayfun(@(station) adiabatic_temp_lookups{station}(burn_temps(station)), (1:node_count)');
burn_temps = inputs.initial_temp_K*ones(node_count, 1); test_temps = burn_temps;
for time_index = 1:time_count
    if time_index > 1
        time_step = time(time_index) - time(time_index-1);
        burn_temps = finStep(burn_temps, time_step, wall_props, fin, true);
        if time_index > burn_end_index, test_temps = finStep(test_temps, time_step, wall_props, fin, false); else, test_temps = burn_temps; end
    end
    surface_temps(:, time_index) = burn_temps; heat_fluxes(:, time_index) = fin.heat_transfer_coeff_at(burn_temps).*(fin.adiabatic_wall_temp_at(burn_temps) - burn_temps);
    surface_temps_test(:, time_index) = test_temps; if time_index <= burn_end_index, heat_fluxes_test(:, time_index) = heat_fluxes(:, time_index); end
    just_reached = burn_temps >= temp_limit & isinf(time_to_limit);
    time_to_limit(just_reached) = time(time_index);
end
end

function temps = finStep(old_temps, time_step, wall_props, fin, flame_on)
temps = old_temps; node_count = numel(temps);
for picard_pass = 1:2
    conductivity = wall_props.conductivity(temps);
    face_conductivity = 2*conductivity(1:end-1).*conductivity(2:end)./(conductivity(1:end-1) + conductivity(2:end));
    conductance = face_conductivity.*fin.interface_area./fin.node_spacing;
    heat_capacity_term = wall_props.density*wall_props.heat_capacity(temps).*fin.cell_volume/time_step;
    diagonal = heat_capacity_term; right_side = heat_capacity_term.*old_temps;
    if flame_on
        gas_heating = fin.heat_transfer_coeff_at(temps).*fin.perimeter.*fin.node_surface_length;
        diagonal = diagonal + gas_heating; right_side = right_side + gas_heating.*fin.adiabatic_wall_temp_at(temps);
    end
    diagonal(1:end-1) = diagonal(1:end-1) + conductance; diagonal(2:end) = diagonal(2:end) + conductance;
    system_matrix = spdiags([[-conductance; 0], diagonal, [0; -conductance]], [-1 0 1], node_count, node_count);
    temps = system_matrix\right_side;
end
end

function temp_limit = allowT(inputs, wall_props)
if ischar(inputs.wall_temp_limit_K) || isstring(inputs.wall_temp_limit_K), temp_limit = wall_props.temp_limit;
else, temp_limit = inputs.wall_temp_limit_K; end
end

function [cell_faces, cell_centers, heated_at_inner_radius] = grid1(kind, inner_radius, outer_radius, cell_count)
% cell faces clustered geometrically toward the heated surface
wall_thickness = outer_radius - inner_radius;
first_cell = min(20e-6, wall_thickness/(2*cell_count));
residual = @(growth_ratio) first_cell*(growth_ratio^cell_count - 1)/(growth_ratio - 1) - wall_thickness;
if abs(residual(1 + 1e-9)) < 1e-12, growth_ratio = 1; else, growth_ratio = fzero(residual, [1 + 1e-9, 2]); end
cell_widths = first_cell*growth_ratio.^(0:cell_count-1);
cell_widths = cell_widths*wall_thickness/sum(cell_widths);
switch kind
    case 'shell', cell_faces = inner_radius + [0 cumsum(cell_widths)]; heated_at_inner_radius = true;
    case 'solid', cell_faces = outer_radius - [0 cumsum(cell_widths)]; cell_faces = fliplr(cell_faces); heated_at_inner_radius = false;
end
cell_faces(1) = max(cell_faces(1), 1e-6);
cell_faces = cell_faces(:); cell_centers = 0.5*(cell_faces(1:end-1) + cell_faces(2:end));
end
