function plotMonteCarlo(output_folder)
% PLOTMONTECARLO  Table and figure of the three run_monte_carlo cases (results\20_uncertainty.png).
for name = 'ABC', loaded = load(fullfile(output_folder, ['monte_carlo_' name '.mat'])); cases.(name) = loaded.study; end
limit = cases.A.outputs(find(~isnan(cases.A.outputs(:, 5)), 1), 5); liner_limit = cases.C.outputs(find(~isnan(cases.C.outputs(:, 4)), 1), 4);
labels = {'heat level +/-30%', 'heat level from hot-fire data'};
fprintf('\n%-52s %8s %8s %8s %8s %12s\n', 'temperature at burn end [K]', '5%', 'median', '95%', 'nominal', 'over limit');
parts = {'outer wall', 'inner wall'};       % no spike: the heat-transfer level only scales the chamber walls
for part = 1:2
    for k = 1:2, printRow([parts{part} ', ' labels{k}], cases.(char('A' + k - 1)), part, limit); end
end
printRow('water-cooled liner, heat level from hot-fire data', cases.C, 1, liner_limit);
margin = cases.C.outputs(:, 2); fprintf('  burnout margin 5/50/95%%: %.2f / %.2f / %.2f, below 1.5 in %.0f%% of runs\n', cases.C.percentiles(:, 2), 100*mean(margin(~isnan(margin)) < 1.5));

palette = [37 125 224; 244 114 48; 0 184 148]/255;
fig = figure('Name', 'Monte Carlo', 'Color', 'w', 'Position', [60 60 1350 460], 'Visible', 'off'); layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>
nexttile; hold on; grid on
for k = 1:2, sharePlot(cases.(char('A' + k - 1)).outputs(:, 1), palette(k, :), ['uncooled, ' labels{k}]); end
sharePlot(cases.C.outputs(:, 1), palette(3, :), 'water-cooled, same wide range');
xline(limit, '--', sprintf('uncooled limit %.0f K', limit), 'Color', palette(1, :), 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
if abs(liner_limit - limit) > 1, xline(liner_limit, '--', sprintf('liner limit %.0f K', liner_limit), 'Color', palette(3, :), 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom'); end
xlabel('hottest outer wall / liner temperature [K]'); ylabel('share of runs below this temperature [%]'); ylim([0 100]); title('How hot, and how sure?'); legend('Location', 'southoutside', 'Box', 'off')

nexttile; hold on; grid on
strength = abs(cases.A.rank_correlation(:, 1)); [~, order] = sort(strength); names = strrep(cases.A.uncertain_inputs(order, 1), '_', ' '); names = strrep(names, 'gas heat transfer coeff multiplier', 'heat-transfer level');
barh([strength(order), abs(cases.B.rank_correlation(order, 1))], 'grouped', 'EdgeColor', 'none'); colororder(gca, palette(1:2, :));
set(gca, 'YTick', 1:numel(order), 'YTickLabel', names); xlabel('rank correlation with outer-wall temperature'); title('What drives the spread (uncooled)'); legend(labels, 'Location', 'southeast', 'Box', 'off'); xlim([0 1])

nexttile; hold on; grid on
scatter(cases.B.outputs(:, 4), cases.B.outputs(:, 1), 26, palette(2, :), 'filled', 'MarkerFaceAlpha', 0.6, 'DisplayName', 'uncooled');
scatter(cases.C.outputs(:, 3), cases.C.outputs(:, 1), 26, palette(3, :), 'filled', 'MarkerFaceAlpha', 0.6, 'DisplayName', 'water-cooled');
xlabel('mean chamber heat flux [MW/m^2]'); ylabel('hottest outer wall / liner temperature [K]'); title('Each dot is one run'); legend('Location', 'northwest', 'Box', 'off')
try, theme(fig, 'light'); catch, end
exportgraphics(fig, fullfile(output_folder, '20_uncertainty.png'), 'Resolution', 130);
end

function printRow(name, study, column, limit)
values = study.outputs(~isnan(study.outputs(:, column)), column);
fprintf('%-52s %8.0f %8.0f %8.0f %8.0f %11.0f%%\n', name, study.percentiles(:, column), study.nominal(column), 100*mean(values > limit));
end

function sharePlot(values, color, name)
values = sort(values(~isnan(values))); plot(values, 100*((1:numel(values)) - 0.5)/numel(values), 'Color', color, 'LineWidth', 2.2, 'DisplayName', name)
end
