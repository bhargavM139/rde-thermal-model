%% main_RDE  Run the RDE-native model.
% 
% To run heatsink mode: results = runRDE(rdeInputs());
% To run water regen cooling method (not perfect): inputs = rdeInputs('cooling','regen', 'coolant','H2O', 'coolant_mass_flow_kgs',2.0,'coolant_inlet_temp_K',290, 'coolant_inlet_pressure_MPa',1.5, 'inner_flow_fraction',0.45,'wall_thickness_mm',2, 'outer.number_of_channels',60, 'outer.channel_height_mm',2, 'outer.rib_width_mm',1.5);
% results = runRDE(inputs);
% To run the water jacket cooling method: results = runRDE(rdeInputs('cooling', 'water'));
%
% All design values live in rdeInputs.m (defaults = an illustrative example engine, not a real design).
% Change them there, or override them here, e.g.
%     inputs = rdeInputs('number_of_waves', 2, 'chamber_length_mm', 60);
%     inputs = rdeInputs('preset', 'RL10-class');            % big regen-cooled engine
%     inputs = rdeInputs('spike_truncation_fraction', 0.40, 'nozzle_efficiency', 0.93);
%
% Results print to the Command Window, figures are saved in results\, and
% everything is in the struct "results" (also results\RDE_results.mat).

clearvars; close all; clc
this_folder = fileparts(mfilename('fullpath'));
cd(this_folder)
addpath(this_folder, fullfile(this_folder, '..', 'support'));

inputs = rdeInputs();          % <-- put your overrides inside the parentheses
results = runRDE(inputs);
