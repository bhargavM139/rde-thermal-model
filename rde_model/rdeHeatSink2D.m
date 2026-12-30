function [heatsink, energy] = rdeHeatSink2D(inputs, bodies)
% RDEHEATSINK2D  Transient 2-D axisymmetric (r, x) conduction in the heat-sink
% hardware, with k(T) and cp(T). Heat spreads both through the wall and along
% it, and the spike is one piece with the center body.
%
%   [H, E] = rdeHeatSink2D(in, bodies)
%
% bodies(k): one continuous solid, described column by column along x
%   name, material, side ('outer': heated at its inner radius, e.g. the outer
%   chamber wall; 'inner': heated at its outer radius, e.g. center body+spike)
%   x (nx) axial column centers, dx (nx) axial column lengths, ds (nx) heated
%   surface length (slant) of each column, heated_radius (nx) heated radius,
%   far_radius (nx) the other radius (outside surface, or bore / axis),
%   seg (nx) segment number, segname {nseg} (names of the output pieces),
%   trial_wall_temps, hbar (nx x nTw), Taw (nx x nTw), far_side_convection (true: natural
%   convection on the far side)
%   heating_history (optional): [time_s, factor] rows that scale the gas heating over time, e.g. an ignition
%   ramp or a measured heat-flux history (run_wall_validation); factor 0 outside the listed times
%
% Mapped grid: every column has inputs.number_of_radial_cells cells between far_radius and heated_radius,
% clustered toward the heated surface. Radial and axial conduction are both
% implicit; k(T) updated by two Picard iterations per step. Axial ends are
% adiabatic. As in rdeHeatSink, a continuous-burn history (failure time) and
% the actual test history (flame off at burn_time_s, then soak) are marched.
%
% Output: one H entry per segment, with the same fields as rdeHeatSink
% (Ts, Tback, q, Ttc, time_to_limit, *_test, temp_profiles, rc, r_a, r_b, ...).
%
% E: energy balance of each body over the actual test, all in J versus time:
%   gas_heat_in, outside_loss (natural convection), joint_loss (injector plate),
%   stored (from the wall temperatures and cp(T), independent of the fluxes) and
%   residual = gas_heat_in - outside_loss - joint_loss - stored (0 if perfect)

time = 0:inputs.time_step_s:inputs.simulation_time_s; time_count = numel(time);
burn_end_index = find(time >= inputs.burn_time_s - inputs.time_step_s/2, 1);
depth_count = numel(inputs.thermocouple_depths_mm);
snapshot_indices = unique([round(linspace(1, time_count, 60)), burn_end_index]);
radial_cells = inputs.number_of_radial_cells;
heatsink = []; energy = [];
for body_index = 1:numel(bodies)
    body = bodies(body_index);
    if isfield(body, 'wall_props') && ~isempty(body.wall_props), wall_props = body.wall_props;   % e.g. constant properties for run_verification
    else, wall_props = wallMaterial(body.material); end
    temp_limit = allowT(inputs, wall_props);
    column_count = numel(body.axial_position);
    % ---------------- mapped grid
    cell_face_radii = zeros(radial_cells + 1, column_count);
    for column = 1:column_count
        cell_face_radii(:, column) = faces(body.heated_radius(column), body.far_radius(column), radial_cells, inputs.first_radial_cell_um*1e-6);       % ascending radius
    end
    cell_center_radii = 0.5*(cell_face_radii(1:end-1, :) + cell_face_radii(2:end, :));
    ring_area = pi*abs(cell_face_radii(2:end, :).^2 - cell_face_radii(1:end-1, :).^2);    % nr x nx
    cell_volume = ring_area.*body.axial_cell_length(:)';
    if strcmp(body.side, 'outer'), hot_row = 1; far_row = radial_cells; else, hot_row = radial_cells; far_row = 1; end
    cell_index = reshape(1:radial_cells*column_count, radial_cells, column_count);
    cell_count = radial_cells*column_count;
    % neighbor lists (radial and axial)
    radial_inner = cell_index(1:end-1, :); radial_outer = cell_index(2:end, :);
    log_radius_ratio = log(cell_center_radii(2:end, :)./cell_center_radii(1:end-1, :));
    radial_geometry = 2*pi*body.axial_cell_length(:)'./abs(log_radius_ratio);                       % x k -> W/K
    axial_left = cell_index(:, 1:end-1); axial_right = cell_index(:, 2:end);
    axial_face_area = 0.5*(ring_area(:, 1:end-1) + ring_area(:, 2:end));
    axial_geometry = axial_face_area./diff(body.axial_position(:))';
    heated_area = 2*pi*body.heated_radius(:).*body.surface_length(:);                          % heated area per column
    far_area = 2*pi*body.far_radius(:).*body.axial_cell_length(:);
    hot_cells = cell_index(hot_row, :)'; far_cells = cell_index(far_row, :)';
    % vectorized lookup of hbar(T_s) and Taw(T_s) for every column at once
    trial_temps = body.trial_wall_temps(:)'; trial_count = numel(trial_temps);
    column_rows = (1:column_count)';
    trial_weight = @(surface_temps) interp1(trial_temps, 1:trial_count, min(max(surface_temps, trial_temps(1)), trial_temps(end)));
    column_lookup = @(table_values, surface_temps) colLookup(table_values, trial_weight(surface_temps), column_rows, trial_count);
    heat_transfer_coeff_at = @(surface_temps) column_lookup(body.avg_heat_transfer_coeff, surface_temps);
    adiabatic_temp_at = @(surface_temps) column_lookup(body.adiabatic_wall_temp, surface_temps);
    % flat base of a truncated spike: heated end face of the last column
    has_base = isfield(body, 'base') && ~isempty(body.base);
    if has_base
        end_cells = cell_index(:, column_count); end_face_area = ring_area(:, column_count);
        base_weight = @(surface_temps) interp1(trial_temps, 1:trial_count, min(max(surface_temps, trial_temps(1)), trial_temps(end)));
        base_heat_transfer_coeff = @(surface_temps) interp1(1:trial_count, body.base.gas_heat_transfer_coeff, base_weight(surface_temps));
        base_adiabatic_temp = @(surface_temps) interp1(1:trial_count, body.base.adiabatic_wall_temp, base_weight(surface_temps));
    end
    [base_temps, base_temps_test] = deal(nan(1, time_count)); base_time_to_limit = inf;
    % fixed sparse pattern
    off_rows = [radial_inner(:); radial_outer(:); axial_left(:); axial_right(:)];
    off_cols = [radial_outer(:); radial_inner(:); axial_right(:); axial_left(:)];
    all_rows = [off_rows; (1:cell_count)']; all_cols = [off_cols; (1:cell_count)'];
    advance = @(old_temps, time_step, flame) step2d(old_temps, time_step, flame);
    heating_factor = ones(1, time_count);
    if isfield(body, 'heating_history') && ~isempty(body.heating_history), heating_factor = interp1(body.heating_history(:, 1), body.heating_history(:, 2), time, 'linear', 0); end

    burn_temps = inputs.initial_temp_K*ones(cell_count, 1); test_temps = burn_temps;
    [surface_temps, back_temps, heat_fluxes, surface_temps_test, back_temps_test, heat_fluxes_test] = deal(zeros(column_count, time_count));
    [thermocouple_temps, thermocouple_temps_test] = deal(zeros(column_count, time_count, depth_count));
    time_to_limit = inf(column_count, 1);
    % specific enthalpy int cp dT for the stored-heat check (fine table, flat cp beyond its ends as in wallMaterial)
    enthalpy_temps = 1:0.25:6000; enthalpy_table = cumtrapz(enthalpy_temps, wall_props.heat_capacity(enthalpy_temps));
    stored_heat = @(temps) sum(wall_props.density*cell_volume(:).*interp1(enthalpy_temps, enthalpy_table, temps));
    initial_stored_heat = stored_heat(burn_temps); step_heat = zeros(3, time_count); stored = zeros(1, time_count);   % rows: gas in, outside loss, joint loss
    profile_snapshots = zeros(radial_cells, column_count, numel(snapshot_indices)); snapshot = 0;
    cell_depths = abs(cell_center_radii - body.heated_radius(:)');
    % thermocouple interpolation weights (fixed): T_tc = T(lo)*(1-w) + T(lo+1)*w
    tc_depths = inputs.thermocouple_depths_mm(:)'/1e3;
    [tc_lower_cell, tc_weight, tc_upper_cell] = deal(zeros(column_count, depth_count));
    for column = 1:column_count
        [sorted_depths, depth_order] = sort(cell_depths(:, column));
        for depth_index = 1:depth_count
            depth_cell = find(sorted_depths <= tc_depths(depth_index), 1, 'last'); if isempty(depth_cell), depth_cell = 1; end
            depth_cell = min(depth_cell, radial_cells - 1);
            tc_lower_cell(column, depth_index) = cell_index(depth_order(depth_cell), column); tc_weight_value = (tc_depths(depth_index) - sorted_depths(depth_cell))/(sorted_depths(depth_cell+1) - sorted_depths(depth_cell));
            tc_weight(column, depth_index) = tc_weight_value; tc_upper_cell(column, depth_index) = cell_index(depth_order(depth_cell+1), column);
        end
    end
    for time_index = 1:time_count
        if time_index > 1
            time_step = time(time_index) - time(time_index-1);
            [burn_temps, heat] = advance(burn_temps, time_step, heating_factor(time_index));
            if time_index > burn_end_index, [test_temps, heat] = advance(test_temps, time_step, 0); else, test_temps = burn_temps; end
            step_heat(:, time_index) = heat; stored(time_index) = stored_heat(test_temps) - initial_stored_heat;
        end
        burn_temp_grid = reshape(burn_temps, radial_cells, column_count); test_temp_grid = reshape(test_temps, radial_cells, column_count);
        surface_temps(:, time_index) = burn_temp_grid(hot_row, :)'; back_temps(:, time_index) = burn_temp_grid(far_row, :)';
        surface_temps_test(:, time_index) = test_temp_grid(hot_row, :)'; back_temps_test(:, time_index) = test_temp_grid(far_row, :)';
        heat_fluxes(:, time_index) = heating_factor(time_index)*heat_transfer_coeff_at(surface_temps(:, time_index)).*(adiabatic_temp_at(surface_temps(:, time_index)) - surface_temps(:, time_index));
        if time_index <= burn_end_index, heat_fluxes_test(:, time_index) = heat_fluxes(:, time_index); end
        thermocouple_temps(:, time_index, :)  = reshape(burn_temps(tc_lower_cell).*(1 - tc_weight) + burn_temps(tc_upper_cell).*tc_weight, column_count, 1, depth_count);
        thermocouple_temps_test(:, time_index, :) = reshape(test_temps(tc_lower_cell).*(1 - tc_weight) + test_temps(tc_upper_cell).*tc_weight, column_count, 1, depth_count);
        just_reached = surface_temps(:, time_index) >= temp_limit & isinf(time_to_limit); time_to_limit(just_reached) = time(time_index);
        if has_base
            base_temps(time_index) = max(burn_temp_grid(:, column_count)); base_temps_test(time_index) = max(test_temp_grid(:, column_count));
            if base_temps(time_index) >= temp_limit && isinf(base_time_to_limit), base_time_to_limit = time(time_index); end
        end
        if any(snapshot_indices == time_index), snapshot = snapshot + 1; profile_snapshots(:, :, snapshot) = test_temp_grid; end
    end
    body_energy.name = strjoin(body.segment_names, ' + '); body_energy.time = time; total_heat = cumsum(step_heat, 2);
    body_energy.gas_heat_in = total_heat(1, :); body_energy.outside_loss = total_heat(2, :); body_energy.joint_loss = total_heat(3, :);
    body_energy.stored = stored; body_energy.residual = total_heat(1, :) - total_heat(2, :) - total_heat(3, :) - stored;
    body_energy.residual_fraction = max(abs(body_energy.residual))/max(abs(total_heat(1, end)), eps);
    energy = [energy, body_energy]; %#ok<AGROW>
    % ---------------- split into output pieces
    for segment = 1:numel(body.segment_names)
        piece_columns = find(body.segment == segment);
        if isempty(piece_columns), continue; end
        piece.name = body.segment_names{segment}; piece.kind = body.segment_kinds{segment}; piece.material = wall_props.name;
        piece.axial_position = body.axial_position(piece_columns); piece.time = time; piece.burn_end_index = burn_end_index; piece.temp_limit = temp_limit;
        piece.surface_temp = surface_temps(piece_columns, :); piece.back_temp = back_temps(piece_columns, :); piece.heat_flux = heat_fluxes(piece_columns, :); piece.thermocouple_temps = thermocouple_temps(piece_columns, :, :); piece.time_to_limit = time_to_limit(piece_columns);
        piece.surface_temp_test = surface_temps_test(piece_columns, :); piece.back_temp_test = back_temps_test(piece_columns, :); piece.heat_flux_test = heat_fluxes_test(piece_columns, :); piece.thermocouple_temps_test = thermocouple_temps_test(piece_columns, :, :);
        piece.cell_center_radii = arrayfun(@(column) cell_center_radii(:, column), piece_columns(:), 'UniformOutput', false);
        piece.temp_profiles = arrayfun(@(column) squeeze(profile_snapshots(:, column, :)), piece_columns(:), 'UniformOutput', false);
        piece.burn_end_temp_profiles = arrayfun(@(column) reshape(profile_snapshots(:, column, snapshot_indices == burn_end_index), [], 1), piece_columns(:), 'UniformOutput', false);
        piece.profile_times = time(snapshot_indices);
        piece.inner_radius = min(body.heated_radius(piece_columns), body.far_radius(piece_columns)); piece.outer_radius = max(body.heated_radius(piece_columns), body.far_radius(piece_columns));
        piece.base_temp = []; piece.base_temp_test = []; piece.base_time_to_limit = []; piece.base_radius = [];
        if has_base && any(piece_columns == column_count)                % the piece that ends at the truncated base
            piece.base_temp = base_temps; piece.base_temp_test = base_temps_test; piece.base_time_to_limit = base_time_to_limit; piece.base_radius = body.base.radius;
        end
        heatsink = [heatsink, piece]; %#ok<AGROW>
    end
end

    function [new_temps, heat] = step2d(old_temps, time_step, flame)            % flame: share of the full gas heating (0 = off)
        new_temps = old_temps; [gas_heating, base_heating, joint_heating] = deal(0);
        for picard_pass = 1:2
            conductivity = wall_props.conductivity(new_temps);
            radial_conductivity = hm(conductivity(radial_inner), conductivity(radial_outer)); axial_conductivity = hm(conductivity(axial_left), conductivity(axial_right));
            radial_conductance = radial_conductivity.*radial_geometry; axial_conductance = axial_conductivity.*axial_geometry;
            heat_capacity_term = wall_props.density*wall_props.heat_capacity(new_temps).*cell_volume(:)/time_step;
            conductances = [radial_conductance(:); radial_conductance(:); axial_conductance(:); axial_conductance(:)];
            diagonal = heat_capacity_term + accumarray(off_rows, conductances, [cell_count 1]);
            right_side = heat_capacity_term.*old_temps;
            if flame > 0
                surface_temps_now = new_temps(hot_cells);
                gas_heating = flame*heat_transfer_coeff_at(surface_temps_now).*heated_area;
                diagonal(hot_cells) = diagonal(hot_cells) + gas_heating; right_side(hot_cells) = right_side(hot_cells) + gas_heating.*adiabatic_temp_at(surface_temps_now);
                if has_base
                    end_temps = new_temps(end_cells); base_heating = flame*base_heat_transfer_coeff(end_temps).*end_face_area;
                    diagonal(end_cells) = diagonal(end_cells) + base_heating; right_side(end_cells) = right_side(end_cells) + base_heating.*base_adiabatic_temp(end_temps);
                end
            end
            if body.far_side_convection
                diagonal(far_cells) = diagonal(far_cells) + inputs.outside_heat_transfer_coeff_Wm2K*far_area; right_side(far_cells) = right_side(far_cells) + inputs.outside_heat_transfer_coeff_Wm2K*far_area*293;
            end
            if inputs.joint_heat_transfer_coeff_Wm2K > 0                    % contact with the injector plate (injector-end face)
                joint_cells = cell_index(:, 1); joint_heating = inputs.joint_heat_transfer_coeff_Wm2K*ring_area(:, 1);
                diagonal(joint_cells) = diagonal(joint_cells) + joint_heating; right_side(joint_cells) = right_side(joint_cells) + joint_heating*inputs.initial_temp_K;
            end
            system_matrix = sparse(all_rows, all_cols, [-conductances; diagonal], cell_count, cell_count);
            new_temps = system_matrix\right_side;
        end
        heat = zeros(3, 1);                                            % [J] crossing each boundary in this step, with the fluxes just solved
        if flame > 0
            heat(1) = sum(gas_heating.*(adiabatic_temp_at(surface_temps_now) - new_temps(hot_cells)));
            if has_base, heat(1) = heat(1) + sum(base_heating.*(base_adiabatic_temp(end_temps) - new_temps(end_cells))); end
        end
        if body.far_side_convection, heat(2) = sum(inputs.outside_heat_transfer_coeff_Wm2K*far_area.*(new_temps(far_cells) - 293)); end
        if inputs.joint_heat_transfer_coeff_Wm2K > 0, heat(3) = sum(joint_heating.*(new_temps(joint_cells) - inputs.initial_temp_K)); end
        heat = heat*time_step;
    end
end

function values = colLookup(table, weights, rows, trial_count)
lower = min(floor(weights), trial_count - 1); fraction = weights - lower;
values = table(sub2ind(size(table), rows, lower)).*(1 - fraction) + table(sub2ind(size(table), rows, lower + 1)).*fraction;
end

function mean_conductivity = hm(k1, k2)
mean_conductivity = 2*k1.*k2./(k1 + k2);
end

function face_radii = faces(hot_radius, far_radius, cell_count, first_cell)
% n cells between rfar and rhot, clustered toward rhot; returned ascending
thickness = abs(hot_radius - far_radius);
first_cell = min(first_cell, thickness/(2*cell_count));
residual = @(growth) first_cell*(growth^cell_count - 1)/(growth - 1) - thickness;
if abs(residual(1 + 1e-9)) < 1e-12, growth = 1; else, growth = fzero(residual, [1 + 1e-9, 2]); end
widths = first_cell*growth.^(0:cell_count-1); widths = widths*thickness/sum(widths);
face_radii = hot_radius + sign(far_radius - hot_radius)*[0 cumsum(widths)];
face_radii = sort(face_radii(:));
face_radii(1) = max(face_radii(1), 1e-7);
end

function temp_limit = allowT(inputs, wall_props)
if ischar(inputs.wall_temp_limit_K) || isstring(inputs.wall_temp_limit_K), temp_limit = wall_props.temp_limit;
else, temp_limit = inputs.wall_temp_limit_K; end
end
