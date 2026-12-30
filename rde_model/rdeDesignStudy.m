function study = rdeDesignStudy(uncooled, water, materials)
% RDEDESIGNSTUDY  What the wall material and the cooling conditions change.
%
%   S = rdeDesignStudy(uncooled, water)               copper, GRCop-84, stainless 316 and Inconel 718
%   S = rdeDesignStudy(uncooled, water, materials)    a cell list of material names
%
% uncooled, water: runRDE results of the same engine with cooling = 'heatsink' (2-D conduction)
% and cooling = 'water'. The gas heating depends on the wall temperature, not on what the wall is made
% of, so it is reused and only the wall and the coolant are solved again.
%
% S.uncooled   table, one row per material: time each wall reaches that material's own limit with the
%              flame left on, and its hottest temperature at burn end (melting is not modeled, so
%              anything above melting_K only means "melted")
% S.histories  hottest outer-wall surface temperature versus time for each material (S.time)
% S.liner      table, one row per material used for the water-cooled liner
% S.flow, S.pressure, S.thickness   tables: water flow, inlet pressure and liner thickness changed one
%              at a time from the design in `water`
%
% Cooled rows give the worst station of all circuits: peak wall temperature, its share of the
% material limit, burnout margin (below 1 = burnout), thermal stress over yield, pressure drop and
% the time to the limit if the water stops. A row of NaN means the circuit broke down (lost its pressure).
% Every material is judged against wallMaterial's limit, not inputs.wall_temp_limit_K.

if nargin < 3, materials = {'C110', 'GRCop-84', 'SS316', 'Inconel718'}; end

%% uncooled walls
inputs = uncooled.inputs; inputs.wall_temp_limit_K = 'material'; burn_time = inputs.burn_time_s;
inputs.simulation_time_s = 2*burn_time; inputs.burn_time_s = inputs.simulation_time_s;       % flame left on, to see when each limit is reached
rows = zeros(numel(materials), 8); pieces = {'chamber outer wall', 'chamber inner body', 'nozzle spike'};
for index = 1:numel(materials)
    bodies = uncooled.heatsink_bodies; [bodies.material] = deal(materials{index});
    heatsink = rdeHeatSink2D(inputs, bodies); material = wallMaterial(materials{index}); limit = material.temp_limit; rows(index, [1 8]) = [limit, material.melting_temp];
    for piece_index = 1:3
        piece = heatsink(strcmp({heatsink.name}, pieces{piece_index}));
        if isempty(piece), rows(index, [1 4] + piece_index) = NaN; continue; end      % cone nozzle: no spike
        hottest = max([piece.surface_temp; piece.base_temp], [], 1);
        rows(index, 1 + piece_index) = firstTime(piece.time, hottest, limit); rows(index, 4 + piece_index) = interp1(piece.time, hottest, burn_time);
        if piece_index == 1, study.histories(index, :) = hottest; end
    end
end
study.time = heatsink(1).time; study.materials = materials;
study.uncooled = array2table(rows, 'RowNames', materials, 'VariableNames', {'limit_K', 'outer_time_to_limit_s', 'inner_time_to_limit_s', 'spike_time_to_limit_s', ...
    'outer_burn_end_K', 'inner_burn_end_K', 'spike_burn_end_K', 'melting_K'});

%% water-cooled liner: material, then one condition at a time
base = water.inputs; base.simulation_time_s = base.burn_time_s; circuits = water.cooling_circuits;
rows = cellfun(@(material) cooled(setMaterial(base, material), circuits), materials, 'UniformOutput', false);
study.liner = coolingTable(vertcat(rows{:}), materials);
flows = [0.4 0.6 0.8 1 1.2]; pressures = [0.7 0.85 1 1.5 2]; thicknesses = [0.5 0.75 1 1.5 2];          % x the design value
design = cooled(base, circuits); total_flow = sum([circuits.mass_flow]); thinnest = min([circuits.wall_thickness_mm]);
study.flow = sweep(flows, @(factor) cooled(base, scaled(circuits, 'mass_flow', factor)), design, 'total_flow_kgs', total_flow);
study.pressure = sweep(pressures, @(factor) cooled(setfield(base, 'jacket', 'inlet_pressure_MPa', factor*base.jacket.inlet_pressure_MPa), circuits), design, 'inlet_pressure_MPa', base.jacket.inlet_pressure_MPa); %#ok<SFLD>
study.thickness = sweep(thicknesses, @(factor) cooled(base, scaled(circuits, 'wall_thickness_mm', factor)), design, 'thinnest_liner_mm', thinnest);
study.liner_material = base.jacket.material;
end

function result = sweep(factors, solve, design, name, design_value)
rows = repmat(design, numel(factors), 1);
for index = find(factors ~= 1), rows(index, :) = solve(factors(index)); end
result = [table(factors'*design_value, 'VariableNames', {name}), coolingTable(rows, {})];
end

function circuits = scaled(circuits, field, factor)
for k = 1:numel(circuits), circuits(k).(field) = factor*circuits(k).(field); end
end

function inputs = setMaterial(inputs, material)
inputs.jacket.material = material;
end

function row = cooled(inputs, circuits)
% [peak K, peak/limit, burnout margin, stress/yield, pressure drop MPa, time to limit after loss s]
row = nan(1, 6); wall_props = wallMaterial(inputs.jacket.material); limit = wall_props.temp_limit;
warning_state = warning('off', 'rdeCooledWall:steadyFailed'); restore = onCleanup(@() warning(warning_state));
jacket = rdeWaterJacket(inputs, circuits); results = jacket.circuit_results;
walls = rdeCooledWall(inputs, circuits, results, [results.wall_thickness], wall_props, limit);
if numel(walls) < numel(circuits), return; end
stress_ratio = 0;
for k = 1:numel(results)                                      % liner held flat, linear gradient (as in runRDE)
    hot = results(k).gas_side_wall_temp; cold = results(k).coolant_side_wall_temp; middle = 0.5*(hot + cold);
    stress = wall_props.youngs_modulus(middle).*wall_props.thermal_expansion(middle).*(hot - cold)/(2*(1 - wall_props.poissons_ratio));
    stress_ratio = max(stress_ratio, max(stress./wall_props.yield_strength(hot)));
end
peak = max(arrayfun(@(wall) max(wall.gas_side_wall_temp(:)), walls));
row = [peak, peak/limit, min(arrayfun(@(result) min(result.burnout_margin), results)), stress_ratio, max([jacket.summary.pressure_drop_kPa])/1e3, ...
    min(arrayfun(@(wall) wall.loss.time_to_limit_after_loss_s, walls))];
end

function result = coolingTable(rows, names)
result = array2table(rows, 'VariableNames', {'peak_K', 'share_of_limit', 'burnout_margin', 'stress_over_yield', 'pressure_drop_MPa', 'loss_time_to_limit_s'});
if ~isempty(names), result.Properties.RowNames = names; end
end

function crossing = firstTime(time, temps, limit)
index = find(temps >= limit, 1);
if isempty(index), crossing = Inf; elseif index == 1, crossing = 0;
else, crossing = interp1(temps([index-1 index]), time([index-1 index]), limit); end
end
