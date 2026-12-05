%% run_uncertainty  How sure are the results?  (takes about 5 minutes)
%
% Reruns the RDE model with each guessed input at a low and a high value and
% prints the range of every key result. Change the ranges in rdeUncertainty.m
% (the "spec" list), or pass your own:
%     spec = {'gas_heat_transfer_coeff_multiplier', 0.8, 1.2; 'number_of_waves', 1, 3};
%     U = rdeUncertainty(rdeInputs(), spec);

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath'));
cd(this_folder)
addpath(this_folder, fullfile(this_folder, '..', 'support'));

inputs = rdeInputs();              % your design (edit rdeInputs.m or add overrides here)
study = rdeUncertainty(inputs);

% tornado chart for the outer wall temperature
fig = figure('Name', 'Uncertainty', 'Color', 'w', 'Position', [100 100 800 420]);
deltas = squeeze(study.low_high_results(:, :, 1)) - study.nominal(1);
[~, order] = sort(max(abs(deltas), [], 2));
barh(1:size(deltas, 1), deltas(order, :), 'stacked'); grid on
set(gca, 'YTick', 1:size(deltas, 1), 'YTickLabel', strrep(study.uncertain_inputs(order, 1), '_', '\_'))
xlabel(sprintf('change in outer wall temperature at burn end [K]  (nominal %.0f K)', study.nominal(1)))
legend('input at its low value', 'input at its high value', 'Location', 'southeast')
title('Which guessed inputs matter most')
try, theme(fig, 'light'); catch, end
if ~exist('results', 'dir'), mkdir('results'); end
exportgraphics(fig, fullfile('results', '8_uncertainty.png'), 'Resolution', 130);
save(fullfile('results', 'uncertainty.mat'), 'study');
