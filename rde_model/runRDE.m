function results = runRDE(inputs)
% RUNRDE  RDE-native performance, heat-transfer and wall-temperature model.
%
%   res = runRDE(rdeInputs())            % example-engine defaults
%   res = runRDE(rdeInputs('number_of_waves', 2, 'chamber_length_mm', 60))
%
% Steps
%   1  rdeSizing        annulus, choked-annulus chamber pressure, fill pressure,
%                       CJ detonation, wave speed/frequency, fill height, Bykovskii limits
%   2  rdeWaveHeatFlux  heat flux q(z, tau) in the chamber over one wave cycle
%   3  rdeNozzle        aerospike (Angelino) or cone nozzle, Bartz heat transfer
%   4  thermal          'heatsink': transient conduction with k(T), cp(T) (rdeHeatSink)
%                       'regen'   : steady regenerative cooling (rdeRegen), iterated
%                                   with the fuel injection temperature
%   5  performance, hoop stress vs temperature, wave-induced wall temperature swing
%   6  printout, plots (results\*.png), results\RDE_results.mat

this_folder = fileparts(mfilename('fullpath'));
addpath(this_folder, fullfile(this_folder, '..', 'support'));
if inputs.save_results || inputs.make_plots
    output_folder = fullfile(this_folder, 'results');
    if ~exist(output_folder, 'dir'), mkdir(output_folder); end
end
trial_wall_temps = [300 450 600 800 1000 1300];
is_regen = strcmpi(inputs.cooling, 'regen');
fuel_coupled = is_regen && strcmpi(inputs.coolant, 'fuel') && (ischar(inputs.fuel_injection_temp_K) || isstring(inputs.fuel_injection_temp_K));
if ischar(inputs.fuel_injection_temp_K) || isstring(inputs.fuel_injection_temp_K), fuel_temp = 400; else, fuel_temp = inputs.fuel_injection_temp_K; end
if ~is_regen && (ischar(inputs.fuel_injection_temp_K) || isstring(inputs.fuel_injection_temp_K))
    error('runRDE: fuel_injection_temp_K = ''coolant'' needs cooling = ''regen''. Give a temperature instead.');
end
fuel_temp_range = [250 900];                       % fuel-temperature range of the CEA tables
if strcmp(fuelOf(inputs), 'H2'), fuel_temp_range = [100 900]; end

if inputs.verbose, fprintf('Running the RDE model (takes 1-2 minutes)...\n  1/4 sizing the engine and computing the detonation wave\n'); end
iteration_count = 1; if fuel_coupled, iteration_count = inputs.coupling_iterations; end
for iteration = 1:iteration_count
    engine = rdeEngineState(inputs, fuel_temp);
    chamber_positions = linspace(0, engine.chamber_length, inputs.number_of_chamber_stations)';
    [chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps] = deal(zeros(numel(chamber_positions), numel(trial_wall_temps)));
    for index = 1:numel(trial_wall_temps)
        wave_at_trial = rdeWaveHeatFlux(inputs, engine, chamber_positions, trial_wall_temps(index));
        chamber_avg_heat_transfer_coeff(:, index) = wave_at_trial.avg_heat_transfer_coeff; chamber_adiabatic_temps(:, index) = wave_at_trial.effective_adiabatic_wall_temp;
    end
    if inputs.verbose && iteration == 1, fprintf('  2/4 heat flux in the chamber and nozzle\n'); end
    nozzle = rdeNozzle(inputs, engine, trial_wall_temps);
    if is_regen
        circuits = buildCircuits(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        regen = rdeRegen(inputs, engine, circuits);
        if regen.failed, break; end
        if fuel_coupled
            new_fuel_temp = min(max(regen.outlet_temp, fuel_temp_range(1)), fuel_temp_range(2));
            if inputs.verbose, fprintf('  coupling iteration %d: fuel injection T = %.1f K\n', iteration, new_fuel_temp); end
            if abs(new_fuel_temp - fuel_temp) < 1, fuel_temp = new_fuel_temp; break; end
            fuel_temp = new_fuel_temp;
        end
    end
end
results.inputs = inputs; results.engine = engine; results.axial_position = chamber_positions; results.trial_wall_temps = trial_wall_temps;
results.chamber_avg_heat_transfer_coeff = chamber_avg_heat_transfer_coeff; results.chamber_adiabatic_wall_temp = chamber_adiabatic_temps; results.nozzle = nozzle;

%% thermal
if inputs.verbose, fprintf('  3/4 wall temperatures (the slow step)\n'); end
if strcmpi(inputs.cooling, 'water')
    % water-cooled jacket on the chosen walls; everything else stays heat-sink
    [circuits, bodies] = buildJacket(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
    jacket_result = rdeWaterJacket(inputs, circuits);
    results.jacket = jacket_result; results.cooling_circuits = circuits;       % circuits: so rdeDesignStudy can change the cooling alone
    if ~isempty(bodies), results.uncooled_heatsink = rdeHeatSink2D(inputs, bodies); end
    outer_circuit = jacket_result.circuit_results(1); valid = isfinite(outer_circuit.gas_side_wall_temp);
    [unique_positions, unique_index] = unique(outer_circuit.axial_position(valid)); valid_wall_temps = outer_circuit.gas_side_wall_temp(valid);
    chamber_wall_temps = interp1(unique_positions, valid_wall_temps(unique_index), chamber_positions, 'linear', 'extrap');
    jacket_props = wallMaterial(inputs.jacket.material);
    jacket_limit = inputs.wall_temp_limit_K; if ischar(jacket_limit) || isstring(jacket_limit), jacket_limit = jacket_props.temp_limit; end
    results.cooled_wall = rdeCooledWall(inputs, circuits, jacket_result.circuit_results, [jacket_result.circuit_results.wall_thickness], jacket_props, jacket_limit);
    for index = 1:numel(jacket_result.circuit_results)
        liner_temp_drop = jacket_result.circuit_results(index).gas_side_wall_temp - jacket_result.circuit_results(index).coolant_side_wall_temp;
        mean_liner_temp = 0.5*(jacket_result.circuit_results(index).gas_side_wall_temp + jacket_result.circuit_results(index).coolant_side_wall_temp);
        liner_stress = jacket_props.youngs_modulus(mean_liner_temp).*jacket_props.thermal_expansion(mean_liner_temp).*liner_temp_drop/(2*(1 - jacket_props.poissons_ratio));   % liner held flat, linear gradient
        [results.jacket.summary(index).max_thermal_stress, max_index] = max(liner_stress);
        results.jacket.summary(index).yield_strength = jacket_props.yield_strength(jacket_result.circuit_results(index).gas_side_wall_temp(max_index));
    end
elseif is_regen
    results.regen = regen;
    if ~regen.failed
        liner_limits = arrayfun(@(index) regenTlimit(inputs, index), 1:numel(circuits)); coking_limit = NaN; if strcmp(regen.fluid, 'CH4'), coking_limit = inputs.methane_coking_temp_limit_K; end
        results.cooled_wall = rdeCooledWall(inputs, circuits, regen.circuit_results, inputs.wall_thickness_mm/1e3, arrayfun(@(circuit) wallMaterial(circuit.material), circuits), liner_limits, coking_limit);
    end
    if ~any(strcmpi(inputs.regen_walls, {'both', 'outer+center'}))   % uncooled parts stay heat-sink
        heatsink_bodies = buildBodies2D(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        uncooled_body = heatsink_bodies(2);                                  % 'outer': center body + spike
        if strcmpi(inputs.regen_walls, 'outer+inner'), uncooled_body = spikeOnly(uncooled_body); end
        if ~isempty(uncooled_body), results.uncooled_heatsink = rdeHeatSink2D(inputs, uncooled_body); end
    end
    valid = isfinite(regen.circuit_results(1).gas_side_wall_temp);
    if nnz(valid) >= 2
        [unique_positions, unique_index] = unique(regen.circuit_results(1).axial_position(valid));
        valid_wall_temps = regen.circuit_results(1).gas_side_wall_temp(valid);
        chamber_wall_temps = interp1(unique_positions, valid_wall_temps(unique_index), chamber_positions, 'linear', 'extrap');
    else
        chamber_wall_temps = 800*ones(size(chamber_positions));
    end
else
    if strcmpi(inputs.conduction_model, '1D')
        bodies = buildBodies(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        heatsink = rdeHeatSink(inputs, bodies);
    else
        bodies = buildBodies2D(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        [heatsink, results.energy_balance] = rdeHeatSink2D(inputs, bodies);
        results.heatsink_bodies = bodies;          % so run_verification can repeat the conduction alone
    end
    results.heatsink = heatsink;
    burn_end_index = heatsink(1).burn_end_index;
    results.burn_end_index = burn_end_index;
    if ischar(inputs.thermocouple_position_mm) || isstring(inputs.thermocouple_position_mm)
        [~, results.thermocouple_station] = max(heatsink(1).surface_temp(:, burn_end_index));      % 'hottest'
    else
        [~, results.thermocouple_station] = min(abs(heatsink(1).axial_position - inputs.thermocouple_position_mm/1e3));
    end
    chamber_wall_temps = heatsink(1).surface_temp(:, burn_end_index);
end
results.injector_face = rdeInjectorFace(inputs, engine, chamber_avg_heat_transfer_coeff(1, :), chamber_adiabatic_temps(1, :), trial_wall_temps);   % injector plate face
% detailed wave cycle at the actual wall temperatures (outer wall)
wave = rdeWaveHeatFlux(inputs, engine, chamber_positions, chamber_wall_temps);
results.wave = wave;

%% steady-rocket (Bartz) reference and effective heat-flux coefficient Chf(z)
cea = engine.chamber_cea_properties; temperatures = cea('t'); gammas = cea('gammas'); viscosities = cea('visc'); cp_values = cea('cpfr'); prandtl_values = cea('prandtl');
specific_heat_ratio = gammas(2); mach1_term = 1 + (specific_heat_ratio - 1)/2;
liner_stress = 1./((0.5*(chamber_wall_temps/temperatures(1))*mach1_term + 0.5).^0.68*mach1_term^0.12);
bartz_heat_transfer_coeff = 0.026/engine.hydraulic_diameter^0.2*(viscosities(1)^0.2*cp_values(1)/prandtl_values(1)^0.6)*(engine.chamber_pressure/engine.characteristic_velocity)^0.8*(1/inputs.throat_curvature_ratio)^0.1*liner_stress;
bartz_adiabatic_temp = temperatures(1)*(1 + prandtl_values(1)^(1/3)*(specific_heat_ratio - 1)/2)/mach1_term;
results.bartz_throat_heat_flux = bartz_heat_transfer_coeff.*(bartz_adiabatic_temp - chamber_wall_temps);
results.effective_heat_flux_coefficient = wave.avg_heat_flux./results.bartz_throat_heat_flux;

%% wave-induced surface temperature swing on the chamber wall
wall_props = wallMaterial(inputs.wall_material_chamber);
wall_k = wall_props.conductivity(chamber_wall_temps); wall_cp = wall_props.heat_capacity(chamber_wall_temps);
harmonic_count = size(wave.heat_flux_harmonics, 2);
results.surface_temp_swing = sum(wave.heat_flux_harmonics./sqrt(wall_k.*wall_props.density.*wall_cp.*(1:harmonic_count)*wave.angular_frequency), 2);   % amplitude sum (upper bound)
results.penetration_depth = sqrt(2*(wall_k./(wall_props.density*wall_cp))/wave.angular_frequency);

%% performance
results.performance = performance(inputs, engine, nozzle);
results.instruments = rdeInstruments(inputs, engine, nozzle);          % CTAP/EAP, pressure gain, load cell

%% structure: Lame hoop stress at the chamber bore, yield at the bore temperature
bore_radius = engine.annulus_outer_radius; outer_wall_radius = engine.annulus_outer_radius + inputs.outer_wall_thickness_mm/1e3;
switch lower(inputs.design_pressure)
    case 'cj',   design_pressure = inputs.safety_factor*engine.peak_pressure;
    otherwise,   design_pressure = inputs.safety_factor*engine.chamber_pressure;
end
outside_pressure = 101325;
results.hoop_stress = (design_pressure*(bore_radius^2 + outer_wall_radius^2) - 2*outside_pressure*outer_wall_radius^2)/(outer_wall_radius^2 - bore_radius^2);
results.design_pressure_Pa = design_pressure;
results.max_bore_temp = max(chamber_wall_temps);
results.yield_strength = wall_props.yield_strength(results.max_bore_temp);
results.hoop_margin = results.yield_strength/results.hoop_stress - 1;
if isfield(results, 'heatsink')
    results.stress = rdeThermalStress(inputs, results.heatsink, design_pressure);    % thermal + pressure, fatigue
end

%% print / plot / save
if inputs.verbose, fprintf('  4/4 performance, stress, plots\n'); printSummary(results); end
if inputs.make_plots, rdePlots(results, output_folder); end
if inputs.save_results
    save(fullfile(output_folder, 'RDE_results.mat'), 'results');
    if inputs.verbose, fprintf('\nSaved results\\RDE_results.mat and figures in %s\n', output_folder); end
end
end

% =====================================================================
function fuel = fuelOf(inputs)
if startsWith(upper(inputs.propellant), 'CH4') || startsWith(upper(inputs.propellant), 'GCH4'), fuel = 'CH4'; else, fuel = 'H2'; end
end

function bodies = buildBodies(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps)
bore_radius = inputs.center_bolt_hole_diameter_mm/2e3;
bodies(1) = mkBody('chamber outer wall', 'shell', inputs.wall_material_chamber, ...
    engine.annulus_outer_radius*ones(size(chamber_positions)), (engine.annulus_outer_radius + inputs.outer_wall_thickness_mm/1e3)*ones(size(chamber_positions)), chamber_positions, trial_wall_temps, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps);
bodies(2) = mkBody('chamber inner body', 'solid', inputs.wall_material_inner, ...
    bore_radius*ones(size(chamber_positions)), engine.annulus_inner_radius*ones(size(chamber_positions)), chamber_positions, trial_wall_temps, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps);
for index = 1:numel(nozzle.walls)
    wall = nozzle.walls(index);
    nozzle_adiabatic_temps = repmat(wall.adiabatic_wall_temp, 1, numel(trial_wall_temps));
    if strcmp(wall.kind, 'shell')
        inner_radii = wall.radius; outer_radii = wall.radius + inputs.outer_wall_thickness_mm/1e3;
        kind = 'shell';
    else
        outer_radii = wall.radius; inner_radii = min(bore_radius, 0.5*wall.radius);
        kind = 'fin';                        % spike/plug: axial conduction toward the base
    end
    bodies(end+1) = mkBody(['nozzle ' wall.name], kind, inputs.wall_material_nozzle, ...
        inner_radii, outer_radii, engine.chamber_length + wall.axial_position, trial_wall_temps, wall.gas_heat_transfer_coeff, nozzle_adiabatic_temps); %#ok<AGROW>
end
end

function bodies = buildBodies2D(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps)
% two continuous solids: (1) outer wall [+ outer nozzle wall],
% (2) center body + spike/plug. Columns along x; the nozzle's first station
% (x = 0) coincides with the chamber end and is dropped.
trial_count = numel(trial_wall_temps);
bore_radius = max(inputs.center_bolt_hole_diameter_mm/2e3, 1e-7);
outer_wall_thickness = inputs.outer_wall_thickness_mm/1e3;
chamber_cell_widths = colWidths(chamber_positions);
outer = struct('axial_position', chamber_positions(:), 'axial_cell_length', chamber_cell_widths, 'surface_length', chamber_cell_widths, 'heated_radius', engine.annulus_outer_radius*ones(size(chamber_positions(:))), ...
    'far_radius', (engine.annulus_outer_radius + outer_wall_thickness)*ones(size(chamber_positions(:))), 'segment', ones(size(chamber_positions(:))), 'avg_heat_transfer_coeff', chamber_avg_heat_transfer_coeff, 'adiabatic_wall_temp', chamber_adiabatic_temps);
center = struct('axial_position', chamber_positions(:), 'axial_cell_length', chamber_cell_widths, 'surface_length', chamber_cell_widths, 'heated_radius', engine.annulus_inner_radius*ones(size(chamber_positions(:))), ...
    'far_radius', bore_radius*ones(size(chamber_positions(:))), 'segment', ones(size(chamber_positions(:))), 'avg_heat_transfer_coeff', chamber_avg_heat_transfer_coeff, 'adiabatic_wall_temp', chamber_adiabatic_temps);
outer_names = {'chamber outer wall'}; center_names = {'chamber inner body'};
outer_kinds = {'shell'}; center_kinds = {'solid'};
for index = 1:numel(nozzle.walls)
    wall = nozzle.walls(index);
    kept = wall.axial_position > 1e-9;
    wall_positions = engine.chamber_length + wall.axial_position(kept); wall_radii = wall.radius(kept);
    surface_widths = gradient(wall.surface_distance); surface_widths = surface_widths(kept);
    wall_heat_transfer_coeff = wall.gas_heat_transfer_coeff(kept, :); wall_adiabatic_temps = repmat(wall.adiabatic_wall_temp(kept), 1, trial_count);
    if strcmp(wall.kind, 'shell')
        outer.axial_position = [outer.axial_position; wall_positions]; outer.heated_radius = [outer.heated_radius; wall_radii]; outer.far_radius = [outer.far_radius; wall_radii + outer_wall_thickness];
        outer.surface_length = [outer.surface_length; surface_widths]; outer.segment = [outer.segment; 2*ones(size(wall_positions))]; outer.avg_heat_transfer_coeff = [outer.avg_heat_transfer_coeff; wall_heat_transfer_coeff]; outer.adiabatic_wall_temp = [outer.adiabatic_wall_temp; wall_adiabatic_temps];
        outer_names{2} = ['nozzle ' wall.name]; outer_kinds{2} = 'shell';
    else
        center.axial_position = [center.axial_position; wall_positions]; center.heated_radius = [center.heated_radius; wall_radii]; center.far_radius = [center.far_radius; min(bore_radius, 0.3*wall_radii)];
        center.surface_length = [center.surface_length; surface_widths]; center.segment = [center.segment; 2*ones(size(wall_positions))]; center.avg_heat_transfer_coeff = [center.avg_heat_transfer_coeff; wall_heat_transfer_coeff]; center.adiabatic_wall_temp = [center.adiabatic_wall_temp; wall_adiabatic_temps];
        center_names{2} = ['nozzle ' wall.name]; center_kinds{2} = 'spike';
    end
end
outer.axial_cell_length = colWidths(outer.axial_position); center.axial_cell_length = colWidths(center.axial_position);
outer.base = []; center.base = [];
if isfield(nozzle, 'base'), center.base = nozzle.base; end         % flat end of a truncated spike
outer.surface_length(outer.segment == 1) = outer.axial_cell_length(outer.segment == 1); center.surface_length(center.segment == 1) = center.axial_cell_length(center.segment == 1);
bodies(1) = mk2(outer, 'outer', inputs.wall_material_chamber, outer_names, outer_kinds, trial_wall_temps, true);
bodies(2) = mk2(center, 'inner', inputs.wall_material_inner, center_names, center_kinds, trial_wall_temps, false);
if ~strcmp(inputs.wall_material_nozzle, inputs.wall_material_inner) && numel(center_names) > 1
    warning('runRDE:nozzleMaterial', ['2-D conduction treats the spike as one piece with the center ' ...
        'body, so it uses wall_material_inner (%s).'], inputs.wall_material_inner);
end
end

function [circuits, uncooled_body] = buildJacket(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps)
% water-jacket circuits for inputs.jacket.walls, and the heat-sink bodies left over
jacket_inputs = inputs.jacket;
bodies = buildBodies2D(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
cell_widths = colWidths(chamber_positions);
make_circuit = @(name, side, diameter, surface_lengths, positions, heat_transfer_coeff, adiabatic_temps, mass_flow) struct('name', name, 'side', side, 'diameter', diameter(:), 'surface_length', surface_lengths(:), ...
    'axial_position', positions(:), 'trial_wall_temps', trial_wall_temps, 'avg_heat_transfer_coeff', heat_transfer_coeff, 'adiabatic_wall_temp', adiabatic_temps, 'mass_flow', mass_flow);
% outer wall (+ outer nozzle wall for a cone nozzle)
outer_body = bodies(1);
circuits = make_circuit('outer', 'outer', 2*outer_body.heated_radius, outer_body.surface_length, outer_body.axial_position, outer_body.avg_heat_transfer_coeff, outer_body.adiabatic_wall_temp, jacket_inputs.outer_mass_flow_kgs);
switch lower(jacket_inputs.walls)
    case 'outer'
        uncooled_body = bodies(2);                                          % center body + spike: heat-sink
    case 'outer+inner'
        circuits(2) = make_circuit('inner', 'inner', 2*engine.annulus_inner_radius*ones(size(chamber_positions)), cell_widths, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, jacket_inputs.inner_mass_flow_kgs);
        uncooled_body = spikeOnly(bodies(2));                               % spike alone stays heat-sink
    case 'outer+center'
        % hollow center body + spike, fed by a central tube: water runs from the spike end down
        center_path = centerPath(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        center_circuit = make_circuit('center body + spike', 'inner', center_path.diameter, center_path.surface_length, center_path.axial_position, center_path.avg_heat_transfer_coeff, center_path.adiabatic_wall_temp, jacket_inputs.inner_mass_flow_kgs);
        circuits(2) = center_circuit;
        uncooled_body = [];                                            % nothing left uncooled
    otherwise
        error('runRDE: jacket.walls must be ''outer'', ''outer+inner'' or ''outer+center''.');
end
% per-circuit extras (defaults: plain single pass, jacket-wide liner and passage)
[circuits.hairpin] = deal(false); [circuits.bleed_mass_flow] = deal([]); [circuits.wall_thickness_mm] = deal(jacket_inputs.wall_thickness_mm);
[circuits.type] = deal(jacket_inputs.type); [circuits.gap_mm] = deal(jacket_inputs.gap_mm); [circuits.feed_tube] = deal([]); [circuits.film] = deal([]);
[circuits.flow_area_mm2] = deal([]);
circuits(1).hairpin = strcmpi(jacket_inputs.outer_path, 'hairpin');
if strcmpi(jacket_inputs.walls, 'outer+center')
    circuits(2).wall_thickness_mm = jacket_inputs.center_wall_thickness_mm; circuits(2).type = 'annular_gap'; circuits(2).gap_mm = jacket_inputs.center_gap_mm;
    circuits(2).flow_area_mm2 = jacket_inputs.center_flow_area_mm2;
    circuits(2).feed_tube = struct('inner_diameter', jacket_inputs.feed_tube_inner_diameter_mm/1e3, 'wall_thickness', jacket_inputs.feed_tube_wall_thickness_mm/1e3, 'length', max(center_path.axial_position));
    [circuits(2).bleed_mass_flow, circuits(2).film] = filmBleed(inputs, engine, center_path);
end
if strcmpi(jacket_inputs.inlet, 'nozzle_exit')
    for index = 1:numel(circuits)
        path_fields = {'diameter', 'surface_length', 'axial_position', 'avg_heat_transfer_coeff', 'adiabatic_wall_temp'};
        for field_index = 1:numel(path_fields), circuits(index).(path_fields{field_index}) = flipud(circuits(index).(path_fields{field_index})); end
    end
end
end

function body = mk2(columns, side, material, names, kinds, trial_wall_temps, far_convection)
body = columns; body.side = side; body.material = material; body.segment_names = names; body.segment_kinds = kinds;
body.trial_wall_temps = trial_wall_temps; body.far_side_convection = far_convection;
end

function widths = colWidths(positions)
positions = positions(:);
faces = [positions(1); 0.5*(positions(1:end-1) + positions(2:end)); positions(end)];
widths = diff(faces);
widths(widths <= 0) = min(widths(widths > 0));
end

function body = mkBody(name, kind, material, inner_radii, outer_radii, positions, trial_wall_temps, avg_heat_transfer_coeff, adiabatic_temps)
body.name = name; body.kind = kind; body.material = material; body.inner_radius = inner_radii(:); body.outer_radius = outer_radii(:);
body.axial_position = positions(:); body.trial_wall_temps = trial_wall_temps; body.avg_heat_transfer_coeff = avg_heat_transfer_coeff; body.adiabatic_wall_temp = adiabatic_temps;
end

function circuit_list = buildCircuits(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps)
% coolant path along each wall (direction set by inputs.coolant_inlet)
cell_widths = colWidths(chamber_positions);                 % cell widths (half cells at the ends, so the chamber/nozzle joint isn't counted twice)
nozzle_outer = []; nozzle_inner = [];
for index = 1:numel(nozzle.walls)
    wall = nozzle.walls(index);
    surface_lengths = colWidths(wall.surface_distance);
    segment.diameter = 2*wall.radius; segment.surface_length = surface_lengths; segment.axial_position = engine.chamber_length + wall.axial_position;
    segment.avg_heat_transfer_coeff = wall.gas_heat_transfer_coeff; segment.adiabatic_wall_temp = repmat(wall.adiabatic_wall_temp, 1, numel(trial_wall_temps));
    if strcmp(wall.kind, 'shell'), nozzle_outer = segment; else, nozzle_inner = segment; end
end
chamber_outer.diameter = 2*engine.annulus_outer_radius*ones(size(chamber_positions)); chamber_outer.surface_length = cell_widths; chamber_outer.axial_position = chamber_positions; chamber_outer.avg_heat_transfer_coeff = chamber_avg_heat_transfer_coeff; chamber_outer.adiabatic_wall_temp = chamber_adiabatic_temps;
chamber_inner.diameter = 2*engine.annulus_inner_radius*ones(size(chamber_positions)); chamber_inner.surface_length = cell_widths; chamber_inner.axial_position = chamber_positions; chamber_inner.avg_heat_transfer_coeff = chamber_avg_heat_transfer_coeff; chamber_inner.adiabatic_wall_temp = chamber_adiabatic_temps;
circuit_list(1) = joinPath('outer', 'outer', inputs.wall_material_chamber, nozzle_outer, chamber_outer, inputs.outer, trial_wall_temps, inputs.coolant_inlet);
[circuit_list(1).hairpin, circuit_list(1).bleed_mass_flow, circuit_list(1).film, circuit_list(1).feed_tube] = deal(strcmpi(inputs.regen_outer_path, 'hairpin'), [], [], []);
center_circuit = [];
switch lower(inputs.regen_walls)
    case 'both',        center_circuit = joinPath('inner', 'inner', inputs.wall_material_inner, nozzle_inner, chamber_inner, inputs.inner, trial_wall_temps, inputs.coolant_inlet);
    case 'outer+inner', center_circuit = joinPath('inner', 'inner', inputs.wall_material_inner, [], chamber_inner, inputs.inner, trial_wall_temps, inputs.coolant_inlet);  % spike stays heat-sink
    case 'outer+center'
        center_path = centerPath(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps);
        center_circuit = struct('name', 'center body + spike', 'side', 'inner', 'material', inputs.wall_material_inner, ...
            'diameter', center_path.diameter, 'surface_length', center_path.surface_length, 'axial_position', center_path.axial_position, 'avg_heat_transfer_coeff', center_path.avg_heat_transfer_coeff, 'adiabatic_wall_temp', center_path.adiabatic_wall_temp, 'trial_wall_temps', trial_wall_temps, 'channel_design', inputs.inner);
        [center_circuit.bleed_mass_flow, center_circuit.film] = filmBleed(inputs, engine, center_path);
        center_circuit.feed_tube = struct('inner_diameter', inputs.feed_tube_inner_diameter_mm/1e3, 'length', max(center_path.axial_position));
    case 'outer'
    otherwise, error('runRDE: regen_walls must be ''both'', ''outer+inner'', ''outer+center'' or ''outer''.');
end
if ~isempty(center_circuit)
    if ~isfield(center_circuit, 'bleed_mass_flow'), [center_circuit.bleed_mass_flow, center_circuit.film, center_circuit.feed_tube] = deal([], [], []); end
    center_circuit.hairpin = false;
    circuit_list(2) = orderfields(center_circuit, circuit_list(1));
end
end

function path = centerPath(inputs, engine, chamber_positions, chamber_avg_heat_transfer_coeff, chamber_adiabatic_temps, nozzle, trial_wall_temps)
% coolant path inside the center body + spike, starting at the spike end (where the
% central feed tube delivers the coolant) and running down to the injector face
trial_count = numel(trial_wall_temps);
spike_wall = nozzle.walls(strcmp({nozzle.walls.kind}, 'solid'));
if isempty(spike_wall), error('runRDE: ''outer+center'' cooling needs the aerospike nozzle.'); end
kept = spike_wall.axial_position > 1e-9;                                   % x = 0 is the chamber end, already in z
surface_lengths = colWidths(spike_wall.surface_distance); surface_lengths = surface_lengths(kept);
spike_positions = engine.chamber_length + spike_wall.axial_position(kept); spike_diameters = 2*spike_wall.radius(kept);
spike_heat_transfer_coeff = spike_wall.gas_heat_transfer_coeff(kept, :); spike_adiabatic_temps = repmat(spike_wall.adiabatic_wall_temp(kept), 1, trial_count);
cell_widths = colWidths(chamber_positions);
path.axial_position   = [flipud(spike_positions); flipud(chamber_positions(:))];
path.diameter   = [flipud(spike_diameters); 2*engine.annulus_inner_radius*ones(numel(chamber_positions), 1)];
path.surface_length  = [flipud(surface_lengths); flipud(cell_widths)];
path.avg_heat_transfer_coeff = [flipud(spike_heat_transfer_coeff); flipud(chamber_avg_heat_transfer_coeff)];
path.adiabatic_wall_temp  = [flipud(spike_adiabatic_temps); flipud(chamber_adiabatic_temps)];
path.on_spike = [true(nnz(kept), 1); false(numel(chamber_positions), 1)];
path.spike_surface_distance = [flipud(spike_wall.surface_distance(kept)); zeros(numel(chamber_positions), 1)];    % distance along the spike surface from its root
path.is_base = false(numel(path.axial_position), 1);
if isfield(nozzle, 'base')
    % flat base of the truncated spike: first thing the coolant from the feed tube reaches
    base_radius = nozzle.base.radius;
    path.axial_position = [max(spike_positions); path.axial_position]; path.diameter = [2*base_radius; path.diameter]; path.surface_length = [base_radius/2; path.surface_length];     % pi*D*ds = base disk area
    path.avg_heat_transfer_coeff = [nozzle.base.gas_heat_transfer_coeff; path.avg_heat_transfer_coeff]; path.adiabatic_wall_temp = [nozzle.base.adiabatic_wall_temp; path.adiabatic_wall_temp];
    path.on_spike = [false; path.on_spike]; path.spike_surface_distance = [-1; path.spike_surface_distance]; path.is_base = [true; path.is_base];
end
end

function [bleed_flows, film] = filmBleed(inputs, engine, path)
% film / transpiration coolant bled through the spike liner, spread in proportion to area
bleed_flows = zeros(numel(path.axial_position), 1); film = [];
if ~isfield(inputs, 'film') || ~inputs.film.enable, return, end
spike_end_distance = max(path.spike_surface_distance);
film_stations = path.on_spike & path.spike_surface_distance >= inputs.film.start_fraction*spike_end_distance;
station_areas = pi*path.diameter.*path.surface_length;
bleed_flows(film_stations) = inputs.film.mass_flow_kgs*station_areas(film_stations)/sum(station_areas(film_stations));
cp_values = engine.chamber_cea_properties('cpfr');
film = struct('on', film_stations, 'mass_flux', bleed_flows./station_areas, 'gas_heat_capacity', cp_values(2), 'mass_flow', inputs.film.mass_flow_kgs, 'area', sum(station_areas(film_stations)));
end

function body = spikeOnly(body)
% keep only the spike part of the joined center body + spike heat-sink body
spike_columns = find(body.segment == 2);
if isempty(spike_columns), body = []; return, end
field_names = fieldnames(body); station_count = numel(body.axial_position);
for index = 1:numel(field_names)
    value = body.(field_names{index});
    if isnumeric(value) && size(value, 1) == station_count && ~strcmp(field_names{index}, 'trial_wall_temps'), body.(field_names{index}) = value(spike_columns, :); end
end
body.segment = ones(numel(spike_columns), 1); body.segment_names = body.segment_names(2); body.segment_kinds = body.segment_kinds(2);
end

function circuit = joinPath(name, side, material, nozzle_part, chamber_part, channel, trial_wall_temps, inlet)
% order the stations so the coolant inlet comes first
if isempty(nozzle_part)
    path_parts = {chamber_part};
else
    path_parts = {nozzle_part, chamber_part};
end
diameters = []; surface_lengths = []; positions = []; heat_transfer_coeff_rows = []; adiabatic_rows = [];
for part_index = numel(path_parts):-1:1
    part = path_parts{part_index};
    diameters = [diameters; part.diameter(:)]; surface_lengths = [surface_lengths; part.surface_length(:)]; positions = [positions; part.axial_position(:)]; heat_transfer_coeff_rows = [heat_transfer_coeff_rows; part.avg_heat_transfer_coeff]; adiabatic_rows = [adiabatic_rows; part.adiabatic_wall_temp]; %#ok<AGROW>
end
if strcmpi(inlet, 'injector'), [positions, order] = sort(positions, 'ascend'); else, [positions, order] = sort(positions, 'descend'); end
circuit.name = name; circuit.side = side; circuit.material = material; circuit.diameter = diameters(order); circuit.surface_length = abs(surface_lengths(order)); circuit.axial_position = positions;
circuit.avg_heat_transfer_coeff = heat_transfer_coeff_rows(order, :); circuit.adiabatic_wall_temp = adiabatic_rows(order, :); circuit.trial_wall_temps = trial_wall_temps; circuit.channel_design = channel;
end

function perf = performance(inputs, engine, nozzle)
ambient_pressure = inputs.ambient_pressure_kPa*1e3;
area_ratios = logspace(0, log10(150), 300);
cea = CEA('eq', engine.chamber_pressure, 'Pa', engine.ox_fuel_ratio, [], engine.fuel, engine.fuel_temp, 1, 'O2', 290, 1, [], area_ratios, 'x', 1, 0);
pressures = squeeze(cea('p')); mach = squeeze(cea('mach')); sound_speeds = squeeze(cea('son'));
pressures = pressures(2:end); exit_speeds = mach(2:end).*sound_speeds(2:end);
ideal_cstar = cea('cstar'); exit_speeds = exit_speeds*(engine.characteristic_velocity/ideal_cstar(1));     % slower exhaust if the gas lost heat (exactly 1 otherwise)
area_ratios = area_ratios(:);
perf.characteristic_velocity = engine.characteristic_velocity; perf.chamber_pressure = engine.chamber_pressure;
geometric_area_ratio = nozzle.geometric_exit_area_ratio;
geometric_exit_speed = interp1(area_ratios, exit_speeds, geometric_area_ratio); geometric_exit_pressure = interp1(area_ratios, pressures, geometric_area_ratio);
geometric_thrust = engine.mass_flow*geometric_exit_speed + (geometric_exit_pressure - ambient_pressure)*geometric_area_ratio*engine.annulus_area;
if ambient_pressure > 0 && ambient_pressure < pressures(1)
    ideal_area_ratio = interp1(log(pressures), area_ratios, log(ambient_pressure));
    ideal_exit_speed = interp1(area_ratios, exit_speeds, ideal_area_ratio);
    ideal_thrust = engine.mass_flow*ideal_exit_speed;
else
    ideal_area_ratio = NaN; ideal_thrust = NaN;
end
switch lower(inputs.nozzle_type)
    case 'aerospike'
        % ideal aerospike adapts to ambient until it runs out of expansion (full_spike_area_ratio)
        if ~isnan(ideal_area_ratio) && ideal_area_ratio <= geometric_area_ratio, thrust = ideal_thrust; else, thrust = geometric_thrust; end
    otherwise
        thrust = geometric_thrust;
end
thrust = thrust*inputs.nozzle_efficiency;
perf.geometric_exit_area_ratio = geometric_area_ratio; perf.ideal_exit_area_ratio = ideal_area_ratio;
perf.thrust_N = thrust; perf.thrust_lbf = thrust/4.4482216;
perf.specific_impulse_s = thrust/(engine.mass_flow*9.80665);
perf.ideal_specific_impulse_s = ideal_thrust/(engine.mass_flow*9.80665);
perf.geometric_exit_pressure = geometric_exit_pressure;
end

function printSummary(results)
engine = results.engine; inputs = results.inputs; perf = results.performance;
fprintf('\n================ RDE model: %s (%s, preset %s) ================\n', inputs.propellant, inputs.cooling, inputs.preset);
fprintf('Propellants: mdot = %.4f kg/s (%.3f lbm/s), O/F = %.2f, fuel %.1f K, ox %.1f K\n', ...
    engine.mass_flow, engine.mass_flow/0.45359237, engine.ox_fuel_ratio, engine.fuel_temp, engine.ox_temp);
fprintf('Annulus: OD %.2f mm, gap %.2f mm, ID %.2f mm, area %.3f in^2, length %.1f mm\n', ...
    2e3*engine.annulus_outer_radius, 1e3*engine.annulus_gap, 2e3*engine.annulus_inner_radius, engine.annulus_area/0.0254^2, 1e3*engine.chamber_length);
fprintf('Pressures: chamber (choked-annulus) %.2f bar (%.1f psia), fill %.2f bar, peak %.1f bar, CJ %.1f bar\n', ...
    engine.chamber_pressure/1e5, engine.chamber_pressure/6894.757, engine.fill_pressure/1e5, engine.peak_pressure/1e5, engine.detonation.pressure/1e5);
check = engine.exit_check;
if check.choked, fprintf('Exit check: sonic (chamber pressure is %.1fx what it takes to choke against %.0f kPa ambient)\n', check.choking_margin, inputs.ambient_pressure_kPa);
else, fprintf('Exit check: ** NOT SONIC **, annulus exit Mach %.2f: chamber pressure is set by the ambient pressure. Nozzle heating and thrust below still assume a sonic exit: do not use them\n', check.annulus_exit_mach); end
fprintf('Detonation: D_CJ %.0f m/s, wave %.0f m/s, T_CJ %.0f K, M_CJ %.2f, %d wave(s), %.0f Hz\n', ...
    engine.detonation.detonation_speed, engine.wave_speed, engine.detonation.temperature, engine.detonation.detonation_speed/engine.detonation.fresh_sound_speed, engine.number_of_waves, engine.wave_frequency);
fprintf('Fill height %.1f mm | cell size %.2f mm | critical fill height %.1f mm\n', 1e3*engine.fill_height, 1e3*engine.cell_size, 1e3*engine.critical_fill_height);
checks = engine.design_rule_checks;
fprintf('Bykovskii checks: fill height %s, gap %s (min %.2f mm), OD %s (min %.1f mm), length %s (min %.1f mm), wave spacing %s\n', ...
    ok(checks.fill_height_ok), ok(checks.gap_ok), 1e3*engine.min_annulus_gap, ok(checks.diameter_ok), 1e3*engine.min_diameter, ok(checks.length_ok), 1e3*engine.min_chamber_length, ok(checks.spacing_ok));
if isfield(engine, 'injector')
    injector = engine.injector; pa_per_psi = 6894.757;
    fprintf('Injector: %d O2 holes x %.2f mm, %d %s holes x %.2f mm, Cd %.2f\n', injector.number_of_ox_orifices, 1e3*injector.ox_orifice.diameter, ...
        injector.number_of_fuel_orifices, engine.fuel, 1e3*injector.fuel_orifice.diameter, inputs.injector.discharge_coefficient);
    fprintf('  steady (chamber at %.0f psia): manifold O2 %.0f psia, %s %.0f psia (stiffness %.0f%% / %.0f%%)\n', ...
        engine.chamber_pressure/pa_per_psi, injector.ox_manifold_pressure_steady/pa_per_psi, engine.fuel, injector.fuel_manifold_pressure_steady/pa_per_psi, 100*injector.ox_injector_stiffness_steady, 100*injector.fuel_injector_stiffness_steady);
    fprintf('  RDE cycle (chamber swings %.0f-%.0f psia): manifold O2 %.0f psia, %s %.0f psia\n', ...
        engine.fill_pressure/pa_per_psi, engine.peak_pressure/pa_per_psi, injector.ox_manifold_pressure/pa_per_psi, engine.fuel, injector.fuel_manifold_pressure/pa_per_psi);
    fprintf('  each wave blocks the injector for %.1f us (%.0f%% of the cycle): O2 %.1f us, %s %.1f us\n', ...
        1e6*injector.injector_recovery_time, 100*injector.recovery_fraction, 1e6*injector.ox_block_time, engine.fuel, 1e6*injector.fuel_block_time);
end
if isfield(engine.gas_energy, 'wall_loss_fraction')
    fprintf('Gas energy: walls take %.1f%% of the heat of combustion inside the chamber; burned fraction %.2f\n', ...
        100*engine.gas_energy.wall_loss_fraction, engine.gas_energy.burned_fraction);
    if ~engine.gas_energy.pressure_matched, fprintf('  measured pressure is above what complete burning gives: burned fraction held at 1\n'); end
end
if isfield(results, 'cooled_wall')
    for wall = results.cooled_wall
        fprintf('Cooling over time, %s: hottest spot peaks at %.0f K (limit %.0f K), settles in %.0f ms; coolant carries away %.0f%% of the heat taken in\n', ...
            wall.name, max(wall.gas_side_wall_temp(:)), wall.temp_limit, 1e3*wall.settling_time_s, 100*wall.total_heat_out/wall.total_heat_in);
        if isfinite(wall.burnout_time_s), fprintf('  ** BURNOUT: a vapor film covers part of the wall %.0f ms after ignition **\n', 1e3*wall.burnout_time_s); end
        if isfinite(wall.coking_time_s), fprintf('  ** methane side passes the coking limit %.0f ms after ignition **\n', 1e3*wall.coking_time_s); end
        if wall.loss.time_to_limit_after_loss_s > 0 && isfinite(wall.loss.time_to_limit_after_loss_s), fprintf('  if the coolant stops with the flame on: %.0f ms until the wall limit\n', 1e3*wall.loss.time_to_limit_after_loss_s); end
    end
end
wave = results.wave;
fprintf('Chamber heat flux (outer wall): cycle-average %.2f MW/m^2 (min %.2f, max %.2f), instantaneous peak %.0f MW/m^2\n', ...
    mean(wave.avg_heat_flux)/1e6, min(wave.avg_heat_flux)/1e6, max(wave.avg_heat_flux)/1e6, max(wave.peak_heat_flux)/1e6);
if isfield(wave, 'frozen_heat_flux')
    fprintf(['  of which: gas radiation %.2f MW/m^2; recombination of dissociated gas at the wall ' ...
        '+%.0f%% over a temperature-only (frozen) estimate; laminar boundary layer for the first %.0f%% of each cycle\n'], ...
        mean(wave.radiation_heat_flux)/1e6, 100*(mean(wave.avg_heat_flux - wave.radiation_heat_flux)/mean(wave.frozen_heat_flux) - 1), ...
        100*mean(trapz(wave.time_since_wave, double(wave.is_laminar), 2)/wave.time_since_wave(end)));
end
fprintf('Effective heat-flux coefficient Chf(z) = q_RDE/q_Bartz,throat: %.2f - %.2f (thesis used one constant)\n', ...
    min(results.effective_heat_flux_coefficient), max(results.effective_heat_flux_coefficient));
fprintf('Wave-induced surface temperature swing: up to %.1f K, penetration depth %.3f mm\n', ...
    max(results.surface_temp_swing), 1e3*max(results.penetration_depth));
fprintf('Performance: c* %.0f m/s, thrust %.1f N (%.1f lbf), Isp %.1f s  (p_amb %.1f kPa, nozzle eff %.2f)\n', ...
    perf.characteristic_velocity, perf.thrust_N, perf.thrust_lbf, perf.specific_impulse_s, inputs.ambient_pressure_kPa, inputs.nozzle_efficiency);
if isfield(results, 'instruments')
    perf = results.instruments; pa_per_psi = perf.pa_per_psi;
    fprintf('Instrument predictions:\n');
    fprintf('  wave passing frequency %.0f Hz, wave speed %.0f m/s\n', perf.wave_passing_frequency, perf.wave_speed);
    fprintf('  CTAP port (A/A* = %.2f, M = %.2f): time-averaged static %.1f psia -> EAP %.1f psia\n', ...
        inputs.ctap_area_ratio, perf.ctap_mach, perf.ctap_static_pressure/pa_per_psi, perf.equivalent_available_pressure/pa_per_psi);
    if isfield(perf, 'pressure_gain_vs_ox')
        fprintf('  pressure gain (EAP vs plenum): %+.0f%% vs O2 manifold, %+.0f%% vs %s manifold, %+.0f%% vs flow-weighted\n', ...
            100*perf.pressure_gain_vs_ox, 100*perf.pressure_gain_vs_fuel, engine.fuel, 100*perf.pressure_gain_vs_average);
    end
    fprintf('  load cell (gross thrust): %.0f N = %.1f lbf  [annulus exit %.0f N + spike %.0f N + base %.0f N], Isp %.0f s\n', ...
        perf.gross_thrust, perf.gross_thrust_lbf, perf.throat_thrust, perf.spike_thrust, perf.base_thrust, perf.gross_specific_impulse_s);
end
if isfield(results, 'injector_face')
    face = results.injector_face;
    fprintf('Injector face (%s, %.1f mm thick): %.0f K at burn end (limit %.0f K reached at %s), heat %.1f kW, peak %.1f MW/m^2\n', ...
        face.material, inputs.injector_plate_thickness_mm, face.face_temp(face.burn_end_index), face.temp_limit, tstr(face.time_to_limit), face.heat_rate/1e3, face.burn_end_heat_flux/1e6);
    if face.yields, yield_text = 'YIELDS every firing'; else, yield_text = 'below yield'; end
    fprintf('  hot-face thermal stress %.0f MPa (yield %.0f MPa at %.0f K: %s)\n', face.max_thermal_stress/1e6, face.yield_strength/1e6, face.temp_at_max_stress, yield_text);
end
if isfield(results, 'heatsink')
    heatsink = results.heatsink; burn_end_index = results.burn_end_index;
    fprintf('Heat-sink walls, %.2f s burn (limit %.0f K; "limit reached" assumes the flame stays on):\n', ...
        inputs.burn_time_s, heatsink(1).temp_limit);
    for body_index = 1:numel(heatsink)
        [max_temp, max_index] = max(heatsink(body_index).surface_temp(:, burn_end_index));
        fprintf('  %-22s max surface %.0f K at x = %.1f mm, limit reached at %s, mean q %.2f MW/m^2\n', ...
            heatsink(body_index).name, max_temp, 1e3*heatsink(body_index).axial_position(max_index), tstr(min(heatsink(body_index).time_to_limit)), mean(heatsink(body_index).heat_flux(:, burn_end_index))/1e6);
        printBase(heatsink(body_index), '  ');
    end
    tc_station = results.thermocouple_station;
    fprintf('Predicted thermocouples (outer wall, x = %.1f mm from injector), flame off at %.2f s:\n', ...
        1e3*heatsink(1).axial_position(tc_station), inputs.burn_time_s);
    for depth_index = 1:numel(inputs.thermocouple_depths_mm)
        tc_history = squeeze(heatsink(1).thermocouple_temps_test(tc_station, :, depth_index));
        [peak_temp, peak_index] = max(tc_history);
        fprintf('  %.1f mm deep: %.0f K at shutdown, peaks at %.0f K (%.0f F) at t = %.2f s (%.2f s after shutdown)\n', ...
            inputs.thermocouple_depths_mm(depth_index), tc_history(burn_end_index), peak_temp, peak_temp*1.8 - 459.67, heatsink(1).time(peak_index), heatsink(1).time(peak_index) - inputs.burn_time_s);
    end
    fprintf('  wall outside surface peaks at %.0f K\n', max(heatsink(1).back_temp_test(tc_station, :)));
elseif isfield(results, 'jacket')
    jacket_result = results.jacket; jacket_inputs = inputs.jacket;
    fprintf('Water jacket (%s, %.1f mm %s liner, water in at %.0f K / %.2f MPa, enters at the %s end):\n', ...
        strrep(jacket_inputs.type, '_', ' '), jacket_inputs.wall_thickness_mm, jacket_result.material, jacket_inputs.inlet_temp_K, jacket_inputs.inlet_pressure_MPa, strrep(jacket_inputs.inlet, '_', ' '));
    for index = 1:numel(jacket_result.summary)
        summary = jacket_result.summary(index); circuit = jacket_result.circuit_results(index);
        if summary.film_boiling, flag_text = '  ** COOLING FAILS: VAPOR FILM (burnout) **';
        elseif summary.failed, flag_text = '  ** COOLING FAILS (wall overheats or water loses pressure) **'; else, flag_text = ''; end
        fprintf('  %s wall, %.2f kg/s: max gas-side wall %.0f K, water out %.1f K, dP %.3f MPa, max speed %.1f m/s, heat %.0f kW%s\n', ...
            summary.name, circuit.mass_flow, summary.max_gas_side_wall_temp, summary.outlet_temp, summary.pressure_drop_kPa/1e3, summary.max_velocity, summary.heat_rate/1e3, flag_text);
        printPath(circuit, 'water', results);
        if summary.film_boiling
            boiling_text = sprintf('** VAPOR FILM over %d of %d stations: heat flux passes the critical heat flux, the film insulates the wall and it overheats; raise flow or pressure **', nnz(circuit.film_boiling), numel(circuit.film_boiling));
        elseif summary.boils
            boiling_text = sprintf('water-side wall %.0f K > boiling point %.0f K: subcooled BOILING from x = %.1f mm', ...
                summary.max_coolant_side_wall_temp, min(circuit.boiling_temp), 1e3*summary.boiling_start_position);
        elseif summary.max_coolant_side_wall_temp > min(circuit.boiling_temp)
            boiling_text = sprintf(['water-side wall %.0f K is above the %.0f K boiling point, but forced convection ' ...
                'still carries the heat (bubbles may start to form)'], summary.max_coolant_side_wall_temp, min(circuit.boiling_temp));
        else
            boiling_text = sprintf('water-side wall %.0f K stays below the %.0f K boiling point', summary.max_coolant_side_wall_temp, min(circuit.boiling_temp));
        end
        fprintf('    %s\n', boiling_text);
        fprintf('    burnout (CHF) margin: minimum %.2f at x = %.1f mm %s\n', summary.min_burnout_margin, 1e3*summary.min_burnout_margin_position, ...
            ifelse2(summary.min_burnout_margin < 1, '** BURNOUT **', ifelse2(summary.min_burnout_margin < inputs.burnout_margin_limit, sprintf('(LOW: below the %.1f limit)', inputs.burnout_margin_limit), '(OK)')));
        fprintf('    liner thermal stress %.0f MPa vs yield %.0f MPa\n', summary.max_thermal_stress/1e6, summary.yield_strength/1e6);
        fprintf('    cavitation number: passage entrance %.2f (%s edge), lowest in passage %.2f at x = %.1f mm  %s\n', ...
            summary.entrance_cavitation_number, jacket_inputs.inlet_edge, summary.min_cavitation_number, 1e3*summary.min_cavitation_position, ...
            ifelse2(summary.entrance_cavitates, '** ENTRANCE CAVITATES: raise P_in, round the entrance or slow the water **', ...
            ifelse2(summary.entrance_cavitation_number < 1.5 || summary.min_cavitation_number < 1, '(near cavitation: keep passages free of steps and burrs)', '(OK: > ~1.5)')));
        if summary.boils
            fprintf('    boiling-bubble collapse from x = %.1f to %.1f mm: bubbles meet water up to %.0f K below boiling, crushed by %.2f MPa\n', ...
                1e3*summary.boiling_start_position, 1e3*summary.boiling_end_position, summary.max_boiling_subcooling, summary.bubble_collapse_pressure_MPa);
            fprintf('      -> cavitation-type pitting of the water-side copper builds up with total run time; expect pressure noise\n');
            if summary.onset_of_void
                fprintf('    ** vapor builds up from x = %.1f mm (onset of significant void): flow-instability risk; raise flow or pressure **\n', 1e3*summary.onset_of_void_position);
            else
                fprintf('    onset of significant void not reached (subcooling %.1fx what it needs): bubbles collapse, no vapor build-up\n', summary.min_onset_of_void_margin);
            end
        end
        if summary.water_reaches_boiling, fprintf('    ** the water itself reaches boiling: raise flow or pressure **\n'); end
    end
    fprintf('  wall reaches steady temperature ~%.2f s after ignition\n', jacket_result.settling_time);
    if isfield(results, 'uncooled_heatsink') && ~isempty(results.uncooled_heatsink)
        for body_index = 1:numel(results.uncooled_heatsink)
            body = results.uncooled_heatsink(body_index); burn_end_index = body.burn_end_index;
            fprintf('  uncooled %s: %.0f K at burn end, limit reached at %s\n', body.name, max(body.surface_temp(:, burn_end_index)), tstr(min(body.time_to_limit)));
            printBase(body, '  uncooled ');
        end
    end
else
    regen = results.regen;
    fprintf('Regen (%s coolant, %.3f kg/s, inner fraction %.2f): outlet %.1f K, %.2f MPa, heat %.2f MW\n', ...
        regen.fluid, regen.mass_flow, regen.inner_flow_fraction, regen.outlet_temp, regen.outlet_pressure_kPa/1e3, regen.total_heat_rate/1e6);
    if ~regen.failed && isfield(regen, 'required_outlet_pressure_kPa') && isfinite(regen.required_outlet_pressure_kPa)
        if regen.outlet_pressure_ok
            fprintf('  outlet pressure check: %.2f MPa >= %.2f MPa required (%s)  (OK, margin +%.2f MPa)\n', ...
                regen.outlet_pressure_kPa/1e3, regen.required_outlet_pressure_kPa/1e3, regen.outlet_pressure_target, regen.outlet_pressure_margin_kPa/1e3);
        else
            fprintf('  outlet pressure check: %.2f MPa < %.2f MPa required (%s)  ** OUTLET PRESSURE TOO LOW (short by %.2f MPa): raise inlet P or enlarge channels **\n', ...
                regen.outlet_pressure_kPa/1e3, regen.required_outlet_pressure_kPa/1e3, regen.outlet_pressure_target, -regen.outlet_pressure_margin_kPa/1e3);
        end
    end
    if strcmpi(inputs.coolant, 'fuel') && regen.mass_flow > results.engine.fuel_mass_flow*1.001
        fprintf('  coolant flow is %.1fx what the engine burns: %.3f kg/s must be dumped overboard (dump cooling)\n', ...
            regen.mass_flow/results.engine.fuel_mass_flow, regen.mass_flow - results.engine.fuel_mass_flow);
    end
    for index = 1:numel(regen.circuit_results)
        circuit = regen.circuit_results(index);
        wall_limit = regenTlimit(inputs, index);
        if isfield(circuit, 'choked') && circuit.choked
            flag_text = '  ** COOLANT CHOKES (Mach > 0.9): channels or feed tube too small for this flow **';
        elseif (isfield(circuit, 'overheat') && any(circuit.overheat)) || max(circuit.gas_side_wall_temp) > wall_limit, flag_text = '  ** OVER THE WALL LIMIT **';
        else, flag_text = sprintf('  (OK, coolant Mach up to %.2f)', max(circuit.mach_number));
        end
        fprintf('  %s wall (%s), %.3f kg/s: max T_wg %.0f K (limit %.0f K), max q %.1f MW/m^2, dP %.2f MPa, coolant speed up to %.0f m/s%s\n', ...
            circuit.name, circuit.material, circuit.mass_flow, max(circuit.gas_side_wall_temp), wall_limit, max(circuit.heat_flux)/1e6, (inputs.coolant_inlet_pressure_MPa*1e3 - circuit.outlet_pressure_kPa)/1e3, max(circuit.velocity), flag_text);
        printPath(circuit, lower(regen.fluid), results);
        if numel(regen.circuit_results) > 1 && ~circuit.failed && isfield(circuit, 'outlet_pressure_ok') && ~circuit.outlet_pressure_ok
            fprintf('    ** outlet pressure %.2f MPa < %.2f MPa required (%s) **\n', ...
                circuit.outlet_pressure_kPa/1e3, regen.required_outlet_pressure_kPa/1e3, regen.outlet_pressure_target);
        end
        if strcmp(regen.fluid, 'H2O') && ~circuit.failed
            if any(circuit.film_boiling)
                fprintf('    ** VAPOR FILM over %d of %d stations: heat flux passes the critical heat flux, the film insulates the wall and it overheats; raise flow or pressure **\n', nnz(circuit.film_boiling), numel(circuit.film_boiling));
            elseif any(circuit.boiling), fprintf('    subcooled boiling at %d of %d stations (bubbles collapse in the cooler water)\n', nnz(circuit.boiling), numel(circuit.boiling));
            end
            fprintf('    burnout (CHF) margin: minimum %.2f, limit %.1f  %s\n', circuit.min_burnout_margin, inputs.burnout_margin_limit, ifelse2(circuit.burnout_ok, '(OK)', '** TOO LOW **'));
            if ~all(circuit.burnout_in_range), fprintf('    the CHF formula is outside its data range at some stations: treat the margin as a guess\n'); end
            if circuit.onset_of_void, fprintf('    ** vapor builds up (onset of significant void): flow-instability risk; raise flow or pressure **\n'); end
        elseif circuit.can_boil
            fprintf('    ** %s CAN BOIL here (below %.2f MPa and its critical temperature): not modeled, so do not trust these wall temperatures; raise the pressure **\n', regen.fluid, regen.critical_pressure_kPa/1e3);
        elseif any(circuit.pseudo_boiling)
            fprintf('    warning: pseudo-boiling at %d of %d stations (cold %s at %.1fx its critical pressure under a hot wall): cooling may be weaker than modeled\n', ...
                nnz(circuit.pseudo_boiling), numel(circuit.pseudo_boiling), regen.fluid, inputs.coolant_inlet_pressure_MPa*1e3/regen.critical_pressure_kPa);
        end
        if isfield(regen, 'coking_checked') && regen.coking_checked && ~circuit.failed && isfinite(circuit.max_coolant_side_wall_temp)
            if circuit.coking_ok
                fprintf('    methane coking check: max coolant-side wall T_wc %.0f K <= %.0f K limit  (OK, margin %.0f K)\n', ...
                    circuit.max_coolant_side_wall_temp, circuit.coking_limit_K, circuit.coking_margin_K);
            else
                fprintf('    methane coking check: max coolant-side wall T_wc %.0f K at x = %.1f mm > %.0f K limit  ** METHANE COKING RISK (over by %.0f K) **\n', ...
                    circuit.max_coolant_side_wall_temp, 1e3*circuit.max_coking_position, circuit.coking_limit_K, -circuit.coking_margin_K);
            end
        end
    end
    if regen.film_mass_flow > 0
        isp_total_flow = results.instruments.gross_thrust/((results.engine.mass_flow + regen.film_mass_flow)*9.80665);
        fprintf('  film %s (%.3f kg/s, %.1f%% of the propellant) leaves unburned: Isp on total flow %.0f s (vs %.0f s)\n', ...
            regen.fluid, regen.film_mass_flow, 100*regen.film_mass_flow/results.engine.mass_flow, isp_total_flow, results.instruments.gross_specific_impulse_s);
    end
    if isfield(results, 'uncooled_heatsink')
        for body_index = 1:numel(results.uncooled_heatsink)
            body = results.uncooled_heatsink(body_index); burn_end_index = body.burn_end_index;
            fprintf('  uncooled %s: %.0f K at burn end, limit reached at %s\n', body.name, max(body.surface_temp(:, burn_end_index)), tstr(min(body.time_to_limit)));
            printBase(body, '  uncooled ');
        end
    end
end
fprintf('Hoop stress at bore (Lame, %.2fx %s pressure = %.1f psia): %.2f MPa; yield at %.0f K = %.1f MPa; margin %.2f\n', ...
    inputs.safety_factor, inputs.design_pressure, results.design_pressure_Pa/6894.757, results.hoop_stress/1e6, results.max_bore_temp, results.yield_strength/1e6, results.hoop_margin);
if isfield(results, 'stress')
    fprintf('Thermal + pressure stress (von Mises) during the test, and fatigue life:\n');
    for index = 1:numel(results.stress)
        stress = results.stress(index);
        if stress.yields, yield_text = 'YIELDS every firing'; else, yield_text = sprintf('margin %.2f', stress.yield_margin); end
        fprintf(['  %-22s peak %.0f MPa at x = %.1f mm, t = %.2f s, %.0f K (yield there %.0f MPa: %s)\n' ...
                 '  %-22s pressure alone %.1f MPa | strain range x%.2f = %.3f%% -> about %s firings to cracking%s\n'], ...
            stress.name, stress.max_von_mises_stress/1e6, 1e3*stress.critical_position, stress.critical_time, stress.critical_temp, stress.yield_strength/1e6, yield_text, '', stress.pressure_only_von_mises_stress/1e6, ...
            inputs.safety_factor, 100*stress.strain_range, cyc(stress.cycles_to_crack), ifc(stress.in_creep_range));
    end
end
end

function printBase(body, prefix)
% flat base of a truncated spike (heat-sink solution)
if isfield(body, 'base_temp') && ~isempty(body.base_temp)
    fprintf('%sspike base (flat truncated end, %.1f mm radius): %.0f K at burn end, limit reached at %s\n', ...
        prefix, 1e3*body.base_radius, body.base_temp(body.burn_end_index), tstr(body.base_time_to_limit));
end
end

function printPath(circuit, fluid, results)
% extra lines for U-channels, the central feed tube, the spike base and spike film cooling
if nargin > 2 && isfield(results.nozzle, 'base') && contains(circuit.name, 'spike') && isfinite(circuit.gas_side_wall_temp(1))
    fprintf('    spike base (flat truncated end, %.1f mm radius): %.0f K\n', 1e3*results.nozzle.base.radius, circuit.gas_side_wall_temp(1));
end
if isfield(circuit, 'hairpin') && circuit.hairpin
    fprintf('    U-channel (hairpin): up the hot leg, back down the return leg to the injector end; return leg + turn dP %.3f MPa\n', circuit.return_pressure_drop_kPa/1e3);
end
if isfield(circuit, 'feed_tube_velocity') && isfinite(circuit.feed_tube_velocity)
    spike_end = max(circuit.axial_position);
    if circuit.feed_tube_reach >= spike_end - 1e-6, reach_text = 'reaches the spike end';
    else, reach_text = sprintf('fits only up to x = %.1f mm (spike end %.1f mm): above that the %s must turn in the open spike cavity', 1e3*circuit.feed_tube_reach, 1e3*spike_end, fluid);
    end
    fprintf('    central feed tube: %.1f m/s, dP %.3f MPa; it %s\n', circuit.feed_tube_velocity, circuit.feed_tube_pressure_drop_kPa/1e3, reach_text);
end
if isfield(circuit, 'film_info') && ~isempty(circuit.film_info)
    film = circuit.film_info; film_stations = circuit.film;
    fprintf('    spike film/transpiration: %.3f kg/s of %s through %.1f cm^2 of spike liner (%.2f kg/m^2 s)\n', ...
        film.mass_flow, fluid, 1e4*film.area, film.mass_flow/film.area);
    fprintf('      spike wall max %.0f K; heat into the spike liner %.1f MW/m^2 max (it would be %.1f without the film)\n', ...
        max(circuit.gas_side_wall_temp(film_stations)), max(circuit.heat_flux(film_stations))/1e6, max(circuit.heat_flux_without_film(film_stations))/1e6);
end
end

function text = ok(flag)
if flag, text = 'OK'; else, text = 'LOW'; end
end

function value = ifelse2(condition, if_true, if_false)
if condition, value = if_true; else, value = if_false; end
end

function text = ifc(in_creep)
if in_creep, text = ' (creep range, 10% rule applied)'; else, text = ''; end
end

function text = cyc(cycles)
if isinf(cycles), text = 'more than 10 million'; elseif cycles < 10, text = sprintf('%.1f', cycles); else, text = sprintf('%.0f', cycles); end
end

function text = tstr(time)
if isinf(time), text = 'not reached'; else, text = sprintf('%.2f s', time); end
end
