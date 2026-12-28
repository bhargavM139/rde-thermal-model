function rdePlots(results, output_folder)
% RDEPLOTS  Figures for runRDE results (also saved as PNG in outdir).
engine = results.engine; inputs = results.inputs; wave = results.wave; mm_per_m = 1e3;
colors = lines(6);

%% 1 geometry
fig = figure('Name', 'RDE geometry', 'Color', 'w', 'Position', [60 60 900 420]);
hold on; axis equal; grid on
outer_wall_mm = inputs.outer_wall_thickness_mm;
fill(mm_per_m*[0 engine.chamber_length engine.chamber_length 0], mm_per_m*[engine.annulus_outer_radius engine.annulus_outer_radius engine.annulus_outer_radius + outer_wall_mm/1e3 engine.annulus_outer_radius + outer_wall_mm/1e3], [0.85 0.55 0.35], 'EdgeColor', 'k')
fill(mm_per_m*[0 engine.chamber_length engine.chamber_length 0], mm_per_m*[inputs.center_bolt_hole_diameter_mm/2e3 inputs.center_bolt_hole_diameter_mm/2e3 engine.annulus_inner_radius engine.annulus_inner_radius], [0.85 0.55 0.35], 'EdgeColor', 'k')
for index = 1:numel(results.nozzle.walls)
    wall = results.nozzle.walls(index);
    plot(mm_per_m*(engine.chamber_length + wall.axial_position), mm_per_m*wall.radius, 'k-', 'LineWidth', 2)
end
if strcmpi(inputs.nozzle_type, 'aerospike')
    full_contour = results.nozzle.full_spike_contour;
    plot(mm_per_m*(engine.chamber_length + full_contour(:,1)), mm_per_m*full_contour(:,2), 'k:')
end
plot(mm_per_m*[engine.fill_height engine.fill_height], mm_per_m*[engine.annulus_inner_radius engine.annulus_outer_radius], 'r--', 'LineWidth', 1.5)
text(mm_per_m*engine.fill_height, mm_per_m*engine.annulus_outer_radius, sprintf('  fill height %.1f mm', mm_per_m*engine.fill_height), 'Color', 'r', 'VerticalAlignment', 'bottom')
% labels
nozzle_end_mm = mm_per_m*(engine.chamber_length + max(arrayfun(@(nozzle_wall) max(nozzle_wall.axial_position), results.nozzle.walls)));
plot([0 nozzle_end_mm], [0 0], 'k-.', 'LineWidth', 0.8)
text(nozzle_end_mm, 0, 'engine centerline ', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8)
text(mm_per_m*engine.chamber_length/2, mm_per_m*(engine.annulus_outer_radius + outer_wall_mm/2e3), sprintf('outer wall (%s)', inputs.wall_material_chamber), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold')
text(mm_per_m*engine.chamber_length/2, mm_per_m*(engine.annulus_inner_radius + inputs.center_bolt_hole_diameter_mm/2e3)/2, sprintf('center body (%s)', inputs.wall_material_inner), ...
    'HorizontalAlignment', 'center', 'FontWeight', 'bold')
text(mm_per_m*engine.chamber_length/2, mm_per_m*(engine.annulus_inner_radius + engine.annulus_outer_radius)/2, 'annulus: detonation channel  \rightarrow flow', ...
    'HorizontalAlignment', 'center', 'FontSize', 8)
if inputs.center_bolt_hole_diameter_mm > 0
    text(mm_per_m*engine.chamber_length/2, mm_per_m*inputs.center_bolt_hole_diameter_mm/4e3, 'center bolt hole', 'HorizontalAlignment', 'center', 'FontSize', 8)
end
text(0, mm_per_m*(engine.annulus_inner_radius + engine.annulus_outer_radius)/2, 'injector \rightarrow', 'HorizontalAlignment', 'right', 'FontSize', 8)
first_wall = results.nozzle.walls(1);
text(mm_per_m*(engine.chamber_length + first_wall.axial_position(round(end/3))), mm_per_m*first_wall.radius(round(end/3)), '  nozzle (aerospike surface)', 'FontSize', 8, ...
    'VerticalAlignment', 'bottom')
xlim([-12 max(nozzle_end_mm, mm_per_m*engine.chamber_length) + 5])
xlabel('axial position from injector [mm]'); ylabel('radius [mm]  (top half of the engine)')
title(sprintf('%s: %s annulus %.1f mm OD x %.1f mm gap, %s nozzle', inputs.preset, inputs.propellant, mm_per_m*2*engine.annulus_outer_radius, mm_per_m*engine.annulus_gap, inputs.nozzle_type))
savefig(fig, output_folder, '1_geometry');

%% 2 wave cycle at three heights
fig = figure('Name', 'Wave cycle', 'Color', 'w', 'Position', [80 80 1100 700]);
heights = [0.3 1.0 3.0]*engine.fill_height;
heights(heights > engine.chamber_length) = engine.chamber_length;
phase = wave.time_since_wave/engine.wave_period;
y_labels = {'gas pressure [bar]', 'gas temperature [K]', 'heat transfer coefficient h_g [kW/m^2K]', 'heat flux into wall q [MW/m^2]'};
titles = {'Pressure', 'Gas temperature', 'Heat transfer coefficient', 'Heat flux into the wall'};
% log axis: where fresh cold gas covers the wall the heat flux is ~0 or negative, so leave a gap
% there instead of a fake floor
heat_flux_MW = wave.heat_flux/1e6; heat_flux_MW(heat_flux_MW < 0.1) = NaN;
curves = {wave.pressure/1e5, wave.temperature, wave.heat_transfer_coeff/1e3, heat_flux_MW};
height_labels = {'low, inside the fresh-propellant layer', 'at the top of the fill layer', 'high, above the detonation'};
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for panel = 1:4
    nexttile(layout); hold on; grid on
    for index = 1:numel(heights)
        [~, station] = min(abs(wave.axial_position - heights(index)));
        plot(phase, curves{panel}(station, :), 'Color', colors(index,:), 'LineWidth', 1.3, ...
            'DisplayName', sprintf('%.1f mm from injector (%s)', mm_per_m*wave.axial_position(station), height_labels{index}))
    end
    xlabel('time since the wave passed (fraction of one wave period)'); ylabel(y_labels{panel}); title(titles{panel})
    if panel == 4 || panel == 3, set(gca, 'YScale', 'log'); end
    if panel == 4
        text(0.98, 0.96, {'line ends: fresh cold propellant', 'covers the wall (almost no heat)'}, 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 8, 'Color', [0.35 0.35 0.35])
    end
    if panel == 1
        shared_legend = legend('Orientation', 'horizontal', 'FontSize', 8);
        shared_legend.Layout.Tile = 'south';
    end
end
title(layout, {'What one point on the outer wall feels during one wave lap', ...
    sprintf('(the wave passes at 0 and again at 1; %.0f laps per second)', engine.wave_frequency)}, 'FontWeight', 'bold')
savefig(fig, output_folder, '2_wave_cycle');

%% 3 heat-flux map q(z, phase) and cycle average
fig = figure('Name', 'Heat flux map', 'Color', 'w', 'Position', [100 100 1100 450]);
subplot(1, 2, 1)
[phase_grid, height_grid] = meshgrid(phase, mm_per_m*wave.axial_position);
pcolor(phase_grid, height_grid, log10(max(wave.heat_flux, 1e4)/1e6)); shading interp; colorbar
hold on; plot(phase, mm_per_m*engine.fill_height*max(0, (wave.time_since_wave - engine.injector_recovery_time)/(engine.wave_period - engine.injector_recovery_time)), 'w--', 'LineWidth', 1.5)
xlabel('time since wave passed / wave period'); ylabel('z from injector [mm]')
title({'Heat flux at every height and moment (color = log_{10} q in MW/m^2)', 'white dashed line: top of the fresh-propellant layer'})
subplot(1, 2, 2); hold on; grid on
yyaxis left
plot(mm_per_m*wave.axial_position, wave.avg_heat_flux/1e6, 'LineWidth', 1.8); ylabel('cycle-average q [MW/m^2]')
yyaxis right
plot(mm_per_m*wave.axial_position, results.effective_heat_flux_coefficient, 'LineWidth', 1.5); ylabel('C_{hf}(z) = q_{RDE} / q_{Bartz,throat}')
xline(mm_per_m*engine.fill_height, 'r--', 'fill height');
xlabel('z from injector [mm]'); title('Chamber heat flux vs position (was a single C_{hf})')
savefig(fig, output_folder, '3_heat_flux_map');

%% 4 thermal
if isfield(results, 'heatsink')
    heatsink = results.heatsink;
    fig = figure('Name', 'Heat-sink wall temperatures', 'Color', 'w', 'Position', [120 120 1150 700]);
    subplot(2, 2, 1); hold on; grid on
    for body_index = 1:numel(heatsink)
        [~, plot_station] = max(heatsink(body_index).surface_temp(:, results.burn_end_index));
        line_handle = plot(heatsink(body_index).time, heatsink(body_index).surface_temp_test(plot_station, :), 'LineWidth', 1.5, 'DisplayName', [heatsink(body_index).name ' (hottest spot)']);
        plot(heatsink(body_index).time, heatsink(body_index).surface_temp(plot_station, :), '--', 'Color', line_handle.Color, 'LineWidth', 1, 'HandleVisibility', 'off');
    end
    if isfield(results, 'injector_face')
        plot(results.injector_face.time, results.injector_face.face_temp_test, 'k-', 'LineWidth', 1.3, 'DisplayName', ['injector face (' results.injector_face.material ')']);
        plot(results.injector_face.time, results.injector_face.face_temp, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    yline(heatsink(1).temp_limit, 'k--', 'limit', 'HandleVisibility', 'off'); xline(inputs.burn_time_s, 'k:', 'flame off', 'HandleVisibility', 'off');
    xlabel('time [s]'); ylabel('gas-side surface T [K]'); legend('Location', 'northwest')
    title({'Surface temperature', 'solid: flame off at burn end   dashed: if the flame stayed on'})
    subplot(2, 2, 2); hold on; grid on
    plot_station = results.thermocouple_station;
    line_handle = plot(heatsink(1).time, heatsink(1).surface_temp_test(plot_station, :), 'k', 'LineWidth', 1.5, 'DisplayName', 'gas-side surface');
    plot(heatsink(1).time, heatsink(1).surface_temp(plot_station, :), 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    for depth_index = 1:numel(inputs.thermocouple_depths_mm)
        tc_temps = squeeze(heatsink(1).thermocouple_temps_test(plot_station, :, depth_index));
        line_handle = plot(heatsink(1).time, tc_temps, 'LineWidth', 1.3, 'DisplayName', sprintf('TC %.1f mm deep', inputs.thermocouple_depths_mm(depth_index)));
        plot(heatsink(1).time, squeeze(heatsink(1).thermocouple_temps(plot_station, :, depth_index)), '--', 'Color', line_handle.Color, 'LineWidth', 0.8, 'HandleVisibility', 'off');
        [peak_temp, peak_index] = max(tc_temps);
        plot(heatsink(1).time(peak_index), peak_temp, 'o', 'Color', line_handle.Color, 'MarkerFaceColor', line_handle.Color, 'HandleVisibility', 'off');
        text(heatsink(1).time(peak_index), peak_temp, sprintf('  peak %.0f K @ %.2f s', peak_temp, heatsink(1).time(peak_index)), 'FontSize', 7, 'VerticalAlignment', 'bottom');
    end
    xline(inputs.burn_time_s, 'k:', 'flame off', 'HandleVisibility', 'off'); xlabel('time [s]'); ylabel('T [K]'); legend('Location', 'northeast')
    title({sprintf('Predicted thermocouples, outer wall at x = %.1f mm', mm_per_m*heatsink(1).axial_position(plot_station)), ...
        'solid: actual test   dashed: if the flame stayed on'})
    subplot(2, 2, 3); hold on; grid on
    for body_index = 1:numel(heatsink)
        plot(mm_per_m*heatsink(body_index).axial_position, heatsink(body_index).surface_temp(:, results.burn_end_index), 'LineWidth', 1.5, 'DisplayName', heatsink(body_index).name)
    end
    yline(heatsink(1).temp_limit, 'k--', 'HandleVisibility', 'off'); xlabel('x from injector [mm]'); ylabel('surface T at burn end [K]')
    xline(mm_per_m*engine.chamber_length, 'k:', {'chamber | nozzle'}, 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'middle');
    legend('Location', 'best'); title(sprintf('Wall temperature after %.2f s', inputs.burn_time_s))
    subplot(2, 2, 4); hold on; grid on
    for body_index = 1:numel(heatsink)
        plot(mm_per_m*heatsink(body_index).axial_position, heatsink(body_index).heat_flux(:, results.burn_end_index)/1e6, 'LineWidth', 1.5, 'DisplayName', heatsink(body_index).name)
    end
    xline(mm_per_m*engine.chamber_length, 'k:', {'chamber | nozzle'}, 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'middle');
    xlabel('x from injector [mm]'); ylabel('cycle-average q [MW/m^2]'); legend('Location', 'best')
    title('Heat flux into the walls at burn end')
    savefig(fig, output_folder, '4_heatsink');
    if isfield(results, 'energy_balance'), temperatureMaps(results, output_folder); innerOuter(results, output_folder); end   % 2-D conduction
elseif isfield(results, 'jacket')
    jacket = results.jacket;
    fig = figure('Name', 'Water jacket', 'Color', 'w', 'Position', [120 60 1150 950]);
    circuit_count = numel(jacket.circuit_results);
    for index = 1:circuit_count
        circuit = jacket.circuit_results(index); station_count = numel(circuit.axial_position);
        subplot(3, circuit_count, index); hold on; grid on
        plot(mm_per_m*circuit.axial_position, circuit.gas_side_wall_temp, 'LineWidth', 1.6, 'DisplayName', 'gas-side copper')
        plot(mm_per_m*circuit.axial_position, circuit.coolant_side_wall_temp, 'LineWidth', 1.6, 'DisplayName', 'water-side copper')
        plot(mm_per_m*circuit.axial_position, circuit.temperature(2:station_count+1), 'LineWidth', 1.6, 'DisplayName', 'water')
        plot(mm_per_m*circuit.axial_position, circuit.boiling_temp, 'k--', 'LineWidth', 1.2, 'DisplayName', 'water boiling point')
        if any(circuit.boiling), plot(mm_per_m*circuit.axial_position(circuit.boiling), circuit.coolant_side_wall_temp(circuit.boiling), 'r.', 'MarkerSize', 10, 'DisplayName', 'subcooled boiling'); end
        markSpike(circuit, engine, mm_per_m)
        xlabel('x from injector [mm]'); ylabel('T [K]'); legend('Location', 'best')
        title(sprintf('%s wall jacket (%.2f kg/s water)', circuit.name, circuit.mass_flow))
        subplot(3, circuit_count, circuit_count + index); hold on; grid on
        plot(mm_per_m*circuit.axial_position, circuit.coolant_heat_flux/1e6, 'LineWidth', 1.6, 'DisplayName', 'heat flux into the water')
        plot(mm_per_m*circuit.axial_position, circuit.burnout_heat_flux/1e6, 'r', 'LineWidth', 1.6, 'DisplayName', 'burnout limit (CHF)')
        set(gca, 'YScale', 'log'); xlabel('x from injector [mm]'); ylabel('MW/m^2'); legend('Location', 'best')
        title(sprintf('Burnout margin: minimum %.2f', min(circuit.burnout_margin)))
        subplot(3, circuit_count, 2*circuit_count + index); hold on; grid on
        yyaxis left
        plot(mm_per_m*circuit.axial_position, circuit.passage_pressure_kPa/1e3, '-', 'LineWidth', 1.6, 'DisplayName', 'water pressure in the passage')
        plot(mm_per_m*circuit.axial_position, circuit.vapor_pressure_kPa/1e3, '--', 'LineWidth', 1.4, 'DisplayName', 'vapor pressure of the water')
        ylabel('MPa')
        yyaxis right
        plot(mm_per_m*circuit.axial_position, circuit.cavitation_number, 'LineWidth', 1.4, 'DisplayName', 'cavitation number \sigma')
        if any(circuit.boiling), plot(mm_per_m*circuit.axial_position(circuit.boiling), circuit.cavitation_number(circuit.boiling), 'r.', 'MarkerSize', 10, 'DisplayName', 'bubbles collapsing at the wall'); end
        yline(1, 'r:', '\sigma = 1', 'HandleVisibility', 'off')
        ylabel('\sigma = (P - P_v)/(\rho v^2/2)'); xlabel('x from injector [mm]'); legend('Location', 'best')
        title(sprintf('Cavitation: entrance \\sigma = %.2f, lowest in passage %.2f', circuit.entrance_cavitation_number, min(circuit.cavitation_number)))
    end
    savefig(fig, output_folder, '4_water_jacket');
else
    regen = results.regen;
    fig = figure('Name', 'Regenerative cooling', 'Color', 'w', 'Position', [120 120 1150 700]);
    circuit_count = numel(regen.circuit_results);
    for index = 1:circuit_count
        circuit = regen.circuit_results(index);
        subplot(2, circuit_count, index); hold on; grid on
        plot(mm_per_m*circuit.axial_position, circuit.gas_side_wall_temp, 'LineWidth', 1.5, 'DisplayName', 'gas-side wall')
        plot(mm_per_m*circuit.axial_position, circuit.coolant_side_wall_temp, 'LineWidth', 1.5, 'DisplayName', 'coolant-side wall')
        plot(mm_per_m*circuit.axial_position, circuit.temperature(2:end), 'LineWidth', 1.5, 'DisplayName', 'coolant')
        temp_limit = regenTlimit(inputs, index);
        yline(temp_limit, 'k--', sprintf('%s limit %.0f K', circuit.material, temp_limit), 'HandleVisibility', 'off');
        if isfield(regen, 'coking_checked') && regen.coking_checked && isfinite(regen.coking_limit_K)
            yline(regen.coking_limit_K, 'r:', sprintf('CH4 coking limit %.0f K', regen.coking_limit_K), 'LineWidth', 1.2, 'HandleVisibility', 'off');
            if isfield(circuit, 'coking') && any(circuit.coking)
                plot(mm_per_m*circuit.axial_position(circuit.coking), circuit.coolant_side_wall_temp(circuit.coking), 'r.', 'MarkerSize', 10, 'DisplayName', 'CH4 coking risk');
            end
        end
        markSpike(circuit, engine, mm_per_m)
        y_limits = ylim; ylim([y_limits(1), max(y_limits(2), 1.1*temp_limit)]);
        xlabel('x from injector [mm]'); ylabel('T [K]'); legend('Location', 'best')
        title(sprintf('%s circuit (%.3f kg/s %s)', circuit.name, circuit.mass_flow, regen.fluid))
        subplot(2, circuit_count, circuit_count + index); hold on; grid on
        yyaxis left; plot(mm_per_m*circuit.axial_position, circuit.heat_flux/1e6, 'LineWidth', 1.5); ylabel('q [MW/m^2]')
        yyaxis right; plot(mm_per_m*circuit.axial_position, circuit.pressure_kPa(2:end)/1e3, 'LineWidth', 1.5); ylabel('coolant P [MPa]')
        if isfield(regen, 'required_outlet_pressure_kPa') && isfinite(regen.required_outlet_pressure_kPa)
            req_MPa = regen.required_outlet_pressure_kPa/1e3;
            yline(req_MPa, 'r--', sprintf('min P_{out} (%s) %.2f MPa', regen.outlet_pressure_target, req_MPa), 'LineWidth', 1.2);
            p_limits = ylim; ylim([min(p_limits(1), 0.9*req_MPa), max(p_limits(2), 1.1*req_MPa)]);
        end
        xlabel('x from injector [mm]')
    end
    savefig(fig, output_folder, '4_regen');
end

%% 6 thermal stress
if isfield(results, 'stress')
    fig = figure('Name', 'Wall stress', 'Color', 'w', 'Position', [130 130 1150 420]);
    subplot(1, 2, 1); hold on; grid on
    for index = 1:numel(results.stress)
        stress = results.stress(index);
        line_handle = plot(stress.profile_times, stress.von_mises_stress(stress.critical_station_index, :)/1e6, 'LineWidth', 1.6, 'DisplayName', [stress.name ' (worst spot)']);
        stress_body = results.heatsink(strcmp({results.heatsink.name}, stress.name));
        wall_props = wallMaterial(stress.material_key);
        surface_temps = interp1(stress_body.time, stress_body.surface_temp_test(stress.critical_station_index, :), stress.profile_times);
        plot(stress.profile_times, wall_props.yield_strength(surface_temps)/1e6, '--', 'Color', line_handle.Color, 'LineWidth', 1, ...
            'DisplayName', 'yield strength at the surface temperature');
    end
    xline(inputs.burn_time_s, 'k:', 'flame off', 'HandleVisibility', 'off')
    set(gca, 'YScale', 'log'); xlabel('time [s]'); ylabel('stress [MPa]'); legend('Location', 'southeast')
    title({'Peak von Mises stress (thermal + pressure) during the test', 'above the dashed line = the copper yields'})
    subplot(1, 2, 2); hold on; grid on
    stress = results.stress(1);
    depth_mm = 1e3*(stress.critical_radii - stress.critical_radii(1));
    plot(depth_mm, stress.hoop_stress_profile/1e6, 'LineWidth', 1.4, 'DisplayName', 'hoop \sigma_\theta')
    plot(depth_mm, stress.axial_stress_profile/1e6, 'LineWidth', 1.4, 'DisplayName', 'axial \sigma_z')
    plot(depth_mm, stress.radial_stress_profile/1e6, 'LineWidth', 1.4, 'DisplayName', 'radial \sigma_r')
    plot(depth_mm, stress.von_mises_stress_profile/1e6, 'k', 'LineWidth', 1.8, 'DisplayName', 'von Mises')
    xlabel('distance from the gas-side surface [mm]'); ylabel('stress [MPa]  (negative = compression)')
    legend('Location', 'best')
    title(sprintf('%s through its thickness at t = %.2f s, x = %.1f mm', stress.name, stress.critical_time, mm_per_m*stress.critical_position))
    savefig(fig, output_folder, '6_wall_stress');
end

%% 7 injector over one wave cycle
if isfield(engine, 'injector')
    injector = engine.injector; pa_per_psi = 6894.757;
    fig = figure('Name', 'Injector', 'Color', 'w', 'Position', [150 150 1000 420]);
    subplot(1, 2, 1); hold on; grid on
    injector_phase = injector.time_since_wave/engine.wave_period;
    plot(injector_phase, injector.chamber_pressure_history/pa_per_psi, 'k', 'LineWidth', 1.6, 'DisplayName', 'chamber pressure at injector face')
    yline(injector.ox_manifold_pressure/pa_per_psi, 'b--', 'O2 manifold', 'LineWidth', 1.2, 'DisplayName', 'O2 manifold');
    yline(injector.fuel_manifold_pressure/pa_per_psi, 'r--', [engine.fuel ' manifold'], 'LineWidth', 1.2, 'DisplayName', [engine.fuel ' manifold']);
    set(gca, 'YScale', 'log'); xlabel('time since the wave passed (fraction of wave period)'); ylabel('pressure [psia]')
    title('Wave pressure vs manifold pressures'); legend('Location', 'northeast')
    subplot(1, 2, 2); hold on; grid on
    plot(injector_phase, injector.ox_flow_history, 'b', 'LineWidth', 1.5, 'DisplayName', 'O2 flow')
    plot(injector_phase, injector.fuel_flow_history, 'r', 'LineWidth', 1.5, 'DisplayName', [engine.fuel ' flow'])
    yline(engine.ox_mass_flow, 'b:', 'HandleVisibility', 'off'); yline(engine.fuel_mass_flow, 'r:', 'HandleVisibility', 'off');
    xline(injector.recovery_fraction, 'k--', 'injector reopens', 'HandleVisibility', 'off');
    xlabel('time since the wave passed (fraction of wave period)'); ylabel('flow through the injector [kg/s]')
    title({'Injector flow during one wave cycle', 'dotted: average flow the engine needs'}); legend('Location', 'southeast')
    savefig(fig, output_folder, '7_injector');
end

if isfield(results, 'cooled_wall') && ~isempty(results.cooled_wall), coolingOverTime(results, output_folder); end

%% 5 wall material
fig = figure('Name', 'Wall conductivity', 'Color', 'w', 'Position', [140 140 520 380]);
wall_props = wallMaterial(inputs.wall_material_chamber);
temps = linspace(wall_props.temp_range(1), wall_props.temp_range(2), 300);
plot(temps, wall_props.conductivity(temps), 'LineWidth', 1.8); grid on
xlabel('T [K]'); ylabel('k [W/(m K)]'); title(['k(T) of ' wall_props.name ' (replaces a single k)'])
savefig(fig, output_folder, '5_wall_k_of_T');
end

function temperatureMaps(results, output_folder)
% temperature through both walls (top half of the engine) early in the burn, at burn end and after the soak
heatsink = results.heatsink; engine = results.engine; inputs = results.inputs; mm_per_m = 1e3;
times = heatsink(1).profile_times;
[~, early] = min(abs(times - 0.2*inputs.burn_time_s)); [~, burn_end] = min(abs(times - heatsink(1).time(heatsink(1).burn_end_index)));
shown = unique([early burn_end numel(times)]);
is_outer = strcmp({heatsink.kind}, 'shell');
fig = figure('Name', 'Wall temperature maps', 'Color', 'w', 'Position', [100 60 900 330*numel(shown)]);
layout = tiledlayout(fig, numel(shown), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
hottest = max(arrayfun(@(piece) max(piece.surface_temp_test(:)), heatsink));
levels = 100*floor((min(inputs.initial_temp_K, 293) - 1)/100):100:100*ceil(hottest/100);     % start below the coldest metal
light_to_dark = interp1([0 0.5 1], [253 236 224; 244 114 48; 92 30 4]/255, linspace(0, 1, 256));
for panel = shown
    axes_handle = nexttile; hold on
    for group = {find(is_outer), find(~is_outer)}
        [positions, radii, temps] = deal([]);
        for piece = heatsink(group{1})
            for station = 1:numel(piece.axial_position)          % carry the outermost cells out to the real surfaces
                profile = piece.temp_profiles{station}(:, panel);
                radii(:, end+1) = [piece.inner_radius(station); piece.cell_center_radii{station}(:); piece.outer_radius(station)]; %#ok<AGROW>
                temps(:, end+1) = profile([1 1:end end]); %#ok<AGROW>
                positions(:, end+1) = piece.axial_position(station)*ones(size(radii, 1), 1); %#ok<AGROW>
            end
        end
        if isempty(temps), continue; end
        contourf(mm_per_m*positions, mm_per_m*radii, temps, levels, 'LineColor', [1 1 1], 'LineWidth', 0.5);
        contour(mm_per_m*positions, mm_per_m*radii, temps, heatsink(group{1}(1)).temp_limit*[1 1], 'LineColor', 'k', 'LineWidth', 2);
        plot(mm_per_m*[positions(1, :) fliplr(positions(end, :)) positions(1, 1)], mm_per_m*[radii(1, :) fliplr(radii(end, :)) radii(1, 1)], 'Color', [0.4 0.4 0.4])
    end
    gap_label = 'hot gas'; if times(panel) > inputs.burn_time_s + 1e-9, gap_label = 'annulus'; end
    axis equal tight; clim([inputs.initial_temp_K, levels(end)]); colormap(axes_handle, light_to_dark); ylabel('radius [mm]')
    text(mm_per_m*engine.chamber_length/2, mm_per_m*(engine.annulus_inner_radius + engine.annulus_gap/2), gap_label, 'HorizontalAlignment', 'center', 'FontSize', 8)
    state = 'flame on'; if times(panel) > inputs.burn_time_s + 1e-9, state = 'flame off, heat soaking in'; elseif panel == burn_end, state = 'burn end'; end
    title(sprintf('t = %.2f s (%s)', times(panel), state))
end
xlabel('x from injector [mm]')
bar_handle = colorbar; bar_handle.Layout.Tile = 'east'; bar_handle.Label.String = 'wall temperature [K]';
title(layout, sprintf('Temperature inside the walls (outer wall above, center body and spike below; black line = %.0f K limit)', heatsink(1).temp_limit), 'FontSize', 11)
savefig(fig, output_folder, '12_temperature_maps');
end

function innerOuter(results, output_folder)
% outer chamber wall against the center body beside it
heatsink = results.heatsink; inputs = results.inputs; mm_per_m = 1e3; burn_end = results.burn_end_index;
walls = [find(strcmp({heatsink.name}, 'chamber outer wall')), find(strcmp({heatsink.name}, 'chamber inner body'))];
names = {'outer wall', 'inner wall (center body)'}; wall_colors = [37 125 224; 244 114 48]/255;
fig = figure('Name', 'Inner vs outer wall', 'Color', 'w', 'Position', [120 80 1050 760]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for tile = 1:4, tiles(tile) = nexttile(tile); hold on; grid on; end %#ok<AGROW>
for index = 1:2
    piece = heatsink(walls(index)); style = {'Color', wall_colors(index, :), 'LineWidth', 2, 'DisplayName', names{index}};
    [~, hottest] = max(piece.surface_temp(:, burn_end));
    if index == 1, station = hottest; end                       % compare both walls at the same place
    heated_radius = piece.inner_radius(station); if index == 2, heated_radius = piece.outer_radius(station); end
    [depths, order] = sort(abs(piece.cell_center_radii{station} - heated_radius)); profile = piece.burn_end_temp_profiles{station};
    absorbed = cumtrapz(piece.time, 2*pi*heated_radius*trapz(piece.axial_position, piece.heat_flux_test, 1));
    plot(tiles(1), piece.time, piece.surface_temp_test(station, :), style{:})
    plot(tiles(2), mm_per_m*piece.axial_position, piece.surface_temp(:, burn_end), style{:})
    plot(tiles(3), mm_per_m*depths, profile(order), style{:})
    plot(tiles(4), piece.time, absorbed/1e3, style{:})
end
station_mm = mm_per_m*heatsink(walls(1)).axial_position(station);
xlabel(tiles(1), 'time [s]'); ylabel(tiles(1), 'surface temperature [K]'); title(tiles(1), sprintf('Surface temperature at x = %.0f mm', station_mm))
xline(tiles(1), inputs.burn_time_s, 'k:', 'flame off', 'HandleVisibility', 'off');
xlabel(tiles(2), 'x from injector [mm]'); ylabel(tiles(2), 'surface temperature [K]'); title(tiles(2), 'Along the chamber at burn end')
xlabel(tiles(3), 'depth below the heated surface [mm]'); ylabel(tiles(3), 'temperature [K]'); title(tiles(3), sprintf('Through the wall at burn end, x = %.0f mm', station_mm))
xlabel(tiles(4), 'time [s]'); ylabel(tiles(4), 'heat absorbed [kJ]'); title(tiles(4), 'Heat absorbed by the chamber section')
for tile = 1:4, legend(tiles(tile), 'Location', 'best', 'Box', 'off'); end
title(layout, {'Inner vs outer chamber wall', 'both get the same gas-side heat transfer coefficient, so differences come from shape, thickness and material'}, 'FontSize', 11)
savefig(fig, output_folder, '13_inner_vs_outer');
end

function coolingOverTime(results, output_folder)
% cooled liners from ignition to shutdown, and what happens if the coolant stops with the flame on
cooled = results.cooled_wall; inputs = results.inputs; mm_per_m = 1e3; ms_per_s = 1e3; wall_colors = [37 125 224; 244 114 48]/255;
fig = figure('Name', 'Cooling over time', 'Color', 'w', 'Position', [120 80 1100 780]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for tile = 1:4, tiles(tile) = nexttile(tile); hold on; grid on; end %#ok<AGROW>
shown_after_loss = 0;
for index = 1:numel(cooled)
    wall = cooled(index); color = wall_colors(index, :); hottest = wall.hottest_station;
    plot(tiles(1), wall.time, wall.gas_side_wall_temp(hottest, :), 'Color', color, 'LineWidth', 2, 'DisplayName', [wall.name ', gas side'])
    plot(tiles(1), wall.time, wall.coolant_side_wall_temp(hottest, :), ':', 'Color', color, 'LineWidth', 2, 'DisplayName', [wall.name ', coolant side'])
    plot(tiles(2), wall.time(2:end), wall.heat_in(2:end)/1e3, 'Color', color, 'LineWidth', 2, 'DisplayName', [wall.name ', from the gas'])
    plot(tiles(2), wall.time(2:end), wall.heat_out(2:end)/1e3, ':', 'Color', color, 'LineWidth', 2, 'DisplayName', [wall.name ', into the coolant'])
    peak = max(wall.loss.gas_side_wall_temp, [], 1); since_loss = ms_per_s*(wall.loss.time - wall.loss.loss_time_s);
    plot(tiles(4), since_loss, peak, 'Color', color, 'LineWidth', 2, 'DisplayName', wall.name)
    if isfinite(wall.loss.time_to_limit_after_loss_s)
        plot(tiles(4), ms_per_s*wall.loss.time_to_limit_after_loss_s, wall.temp_limit, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 8, 'HandleVisibility', 'off')
        shown_after_loss = max(shown_after_loss, ms_per_s*wall.loss.time_to_limit_after_loss_s);
    end
end
xline(tiles(1), inputs.burn_time_s, 'k:', 'flame off', 'HandleVisibility', 'off'); xlim(tiles(1), [0, 1.3*inputs.burn_time_s])
xlabel(tiles(1), 'time [s]'); ylabel(tiles(1), 'wall temperature [K]'); title(tiles(1), 'Hottest spot of each liner')
xlim(tiles(2), [0, 1.3*inputs.burn_time_s]); xlabel(tiles(2), 'time [s]'); ylabel(tiles(2), 'heat flow [kW]'); title(tiles(2), 'Heat in from the gas and out to the coolant')
wall = cooled(1); [positions, order] = sort(wall.axial_position); moments = [0.05 0.2 0.5 1]*3*min(wall.settling_time_s, inputs.burn_time_s/3); shades = [182 213 248; 106 171 241; 37 125 224; 15 74 150]/255;
for moment = 1:numel(moments)
    [~, step] = min(abs(wall.time - moments(moment)));
    plot(tiles(3), mm_per_m*positions, wall.gas_side_wall_temp(order, step), 'Color', shades(moment, :), 'LineWidth', 2, 'DisplayName', sprintf('%.0f ms', ms_per_s*wall.time(step)))
end
plot(tiles(3), mm_per_m*positions, wall.steady_gas_side_wall_temp(order), 'k--', 'LineWidth', 1.2, 'DisplayName', 'steady-state solver')
xlabel(tiles(3), 'x from injector [mm]'); ylabel(tiles(3), 'gas-side wall temperature [K]'); title(tiles(3), sprintf('%s liner warming up after ignition', wall.name))
yline(tiles(4), cooled(1).temp_limit, 'k--', sprintf('%.0f K limit', cooled(1).temp_limit), 'HandleVisibility', 'off');
if shown_after_loss == 0, shown_after_loss = 200; end
xlim(tiles(4), [-0.3 2]*shown_after_loss); ylim(tiles(4), [300, 1.5*cooled(1).temp_limit])
xlabel(tiles(4), 'time since the coolant stopped [ms]'); ylabel(tiles(4), 'hottest wall temperature [K]'); title(tiles(4), 'If the coolant stops and the flame stays on')
for tile = 1:4, legend(tiles(tile), 'Location', 'best', 'Box', 'off'); end
title(layout, 'Cooled walls over time', 'FontSize', 11)
savefig(fig, output_folder, '15_cooling_over_time');
end

function markSpike(circuit, engine, mm_per_m)
% mark the chamber/spike joint and the film-cooled stations on a cooling-circuit plot
if max(circuit.axial_position) > engine.chamber_length + 1e-6
    xline(mm_per_m*engine.chamber_length, 'k:', 'chamber | spike', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
end
if isfield(circuit, 'film') && any(circuit.film)
    plot(mm_per_m*circuit.axial_position(circuit.film), circuit.gas_side_wall_temp(circuit.film), 'o', 'Color', [0.1 0.6 0.3], 'MarkerSize', 4, ...
        'DisplayName', 'film / transpiration cooled');
end
end

function savefig(fig, output_folder, name)
try, theme(fig, 'light'); catch, end
try
    exportgraphics(fig, fullfile(output_folder, [name '.png']), 'Resolution', 130);
catch
end
end
