%% run_design_study  Which wall material, and what cooling?  (takes about 3 minutes)
%
%   1  uncooled walls: how long each material lasts
%   2  water-cooled liner: the same materials, then water flow, inlet pressure and liner thickness
%      changed one at a time
%   3  the outer wall uncooled, water-cooled and methane-cooled
%
% Tables print in the Command Window; everything goes to results\design_study.mat,
% results\16_materials.png and results\17_cooling_conditions.png.
% The gas-side heating is the model's prediction, so trust the ranking more than the exact times.

clearvars; close all; clc
water_preset = 'example-water-film'; methane_preset = 'example-regen';        % the cooled designs to compare
this_folder = fileparts(mfilename('fullpath'));
addpath(this_folder, fullfile(this_folder, '..', 'support'));
warning_state = warning('off', 'refpropm:range'); warning('off', 'MATLAB:griddedInterpolant:MeshgridEval2DWarnId');
quiet = {'make_plots', false, 'save_results', false, 'verbose', false};
fprintf('Running the uncooled, water-cooled and methane-cooled engines, then the study (about 3 minutes)...\n')
uncooled = runRDE(rdeInputs(quiet{:})); water = runRDE(rdeInputs('preset', water_preset, quiet{:})); methane = runRDE(rdeInputs('preset', methane_preset, quiet{:}));
study = rdeDesignStudy(uncooled, water); warning(warning_state);

%% tables
fprintf('\nUNCOOLED: time to each material''s own limit with the flame on [s], and temperature at the end of the %.2g s burn [K]\n', uncooled.inputs.burn_time_s);
fprintf('  %-12s %8s %12s %12s %12s   %14s %14s\n', '', 'limit K', 'outer wall', 'inner wall', 'spike', 'outer at end', 'inner at end');
for index = 1:height(study.uncooled)
    row = study.uncooled{index, :};
    fprintf('  %-12s %8.0f %12s %12s %12s   %14s %14s\n', study.materials{index}, row(1), seconds_text(row(2), study.time(end)), seconds_text(row(3), study.time(end)), seconds_text(row(4), study.time(end)), ...
        melt_text(row(5), row(8)), melt_text(row(6), row(8)));
end
header = {'peak K', '% of limit', 'burnout x', 'stress/yield', 'drop MPa', 'loss ms'};
printCooling('WATER-COOLED LINER, by material', study.materials, study.liner, header);
printCooling('WATER FLOW [kg/s]', study.flow{:, 1}, study.flow(:, 2:end), header);
printCooling('INLET PRESSURE [MPa]', study.pressure{:, 1}, study.pressure(:, 2:end), header);
printCooling('LINER THICKNESS [mm]', study.thickness{:, 1}, study.thickness(:, 2:end), header);
fprintf(['\n  burnout x: critical heat flux over heat flux (below 1 = burnout, 1.5-2 is common practice)\n' ...
    '  loss ms: time to the material limit if the water stops with the flame on.   -: the water ran out of pressure\n']);

%% figures
output_folder = fullfile(this_folder, 'results'); if ~exist(output_folder, 'dir'), mkdir(output_folder); end
palette = [37 125 224; 244 114 48; 0 184 148; 242 166 0]/255; markers = 'osd^';
fig = figure('Name', 'Materials', 'Color', 'w', 'Position', [60 60 1350 440], 'Visible', 'off');
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on; grid on
for index = 1:numel(study.materials)
    shown = study.histories(index, :) <= study.uncooled.melting_K(index);
    plot(study.time(shown), study.histories(index, shown), 'Color', palette(index, :), 'LineWidth', 2, 'DisplayName', study.materials{index})
    limit_time = study.uncooled.outer_time_to_limit_s(index);
    if isfinite(limit_time), plot(limit_time, study.uncooled.limit_K(index), markers(index), 'Color', palette(index, :), 'MarkerFaceColor', palette(index, :), 'MarkerSize', 9, 'HandleVisibility', 'off'); end
end
xlabel('time with the flame on [s]'); ylabel('hottest outer-wall temperature [K]'); legend('Location', 'southeast', 'Box', 'off')
title({'Uncooled outer wall', 'marker = material limit; lines stop at melting'})
nexttile; hold on; grid on
positions = 1:numel(study.materials);
plot(positions - 0.08, study.liner.share_of_limit, 'o', 'Color', palette(1, :), 'MarkerFaceColor', palette(1, :), 'MarkerSize', 10, 'DisplayName', 'temperature / limit')
plot(positions + 0.08, study.liner.stress_over_yield, 's', 'Color', palette(2, :), 'MarkerFaceColor', palette(2, :), 'MarkerSize', 10, 'DisplayName', 'thermal stress / yield')
yline(1, 'k--', 'too much above this line', 'HandleVisibility', 'off', 'LabelHorizontalAlignment', 'left'); set(gca, 'YScale', 'log', 'XTick', positions, 'XTickLabel', study.materials); xlim([0.5 numel(study.materials) + 0.5]); axis padded
yticks([0.5 1 2 5 10 20]); ylabel('share of what the material allows'); legend('Location', 'northwest', 'Box', 'off'); title({'Water-cooled liner', 'same design, different material'})
nexttile; hold on; grid on
outer = uncooled.heatsink(1); [~, hottest] = max(outer.surface_temp(:, outer.burn_end_index)); burn = outer.time <= uncooled.inputs.burn_time_s;
plot(outer.time(burn), outer.surface_temp(hottest, burn), 'Color', palette(1, :), 'LineWidth', 2, 'DisplayName', sprintf('uncooled (%s)', outer.material))
names = {'water', 'methane'}; designs = {water, methane};
for index = 1:2
    wall = designs{index}.cooled_wall(1); burn = wall.time <= designs{index}.inputs.burn_time_s;
    plot(wall.time(burn), wall.gas_side_wall_temp(wall.hottest_station, burn), 'Color', palette(index + 1, :), 'LineWidth', 2, 'DisplayName', [names{index} '-cooled'])
end
xlabel('time [s]'); ylabel('hottest outer-wall temperature [K]'); legend('Location', 'northwest', 'Box', 'off'); title({'Outer wall during the burn', 'thin cooled liners settle; a thick wall keeps heating'})
finish(fig, output_folder, '16_materials');

fig = figure('Name', 'Cooling conditions', 'Color', 'w', 'Position', [60 60 1200 900], 'Visible', 'off');
layout = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
sweeps = {study.flow, study.pressure, study.thickness}; labels = {'total water flow [kg/s]', 'inlet pressure [MPa]', 'thinnest liner [mm]'};
values = {'peak_K', 'stress_over_yield', 'loss_time_to_limit_s'}; value_labels = {'peak wall temperature [K]', 'thermal stress / yield', 'time to limit if the water stops [ms]'};
values{2} = 'burnout_margin'; value_labels{2} = 'burnout margin';
design_values = [sum([water.cooling_circuits.mass_flow]), water.inputs.jacket.inlet_pressure_MPa, min([water.cooling_circuits.wall_thickness_mm])];
for row = 1:3
    for column = 1:3
        axes_list(column) = nexttile; hold on; grid on %#ok<SAGROW>
        y = sweeps{column}.(values{row}); if row == 3, y = 1e3*y; end
        x = sweeps{column}{:, 1}; plot(x, y, '-o', 'Color', palette(1, :), 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', palette(1, :))
        at_design = abs(x - design_values(column)) < 1e-9; plot(x(at_design), y(at_design), 'o', 'Color', palette(2, :), 'MarkerFaceColor', palette(2, :), 'MarkerSize', 11)
        if row == 2, yline(1.5, 'k--', '1.5 = usual minimum'); end
        if column == 1, ylabel(value_labels{row}); end
        if row == 3, xlabel(labels{column}); end
        axis padded
    end
    linkaxes(axes_list, 'y')
end
title(layout, sprintf('Water-cooled %s liner, one condition changed at a time (orange = the design)', study.liner_material))
finish(fig, output_folder, '17_cooling_conditions');
save(fullfile(output_folder, 'design_study.mat'), 'study');

function printCooling(heading, names, rows, header)
fprintf('\n%s\n  %-12s', heading, ''); fprintf(' %12s', header{:}); fprintf('\n');
for index = 1:height(rows)
    if iscell(names), name = names{index}; else, name = sprintf('%.3g', names(index)); end
    row = rows{index, :}.*[1 100 1 1 1 1e3]; formats = {'%.0f', '%.0f', '%.2f', '%.2f', '%.2f', '%.0f'};
    text = cellfun(@(format, value) sprintf(format, value), formats, num2cell(row), 'UniformOutput', false); text(isnan(row)) = {'-'};
    fprintf('  %-12s', name); fprintf(' %12s', text{:}); fprintf('\n');
end
end

function text = seconds_text(value, longest)
if isinf(value), text = sprintf('> %.2g', longest); elseif isnan(value), text = '-'; else, text = sprintf('%.3f', value); end
end

function text = melt_text(value, melting)
if value >= melting, text = 'melted'; else, text = sprintf('%.0f', value); end
end

function finish(fig, output_folder, name)
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile(output_folder, [name '.png']), 'Resolution', 130);
end
