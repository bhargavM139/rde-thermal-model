function face = rdeInjectorFace(inputs, engine, heat_transfer_coeff_at_injector, adiabatic_temps_at_injector, trial_wall_temps)
% RDEINJECTORFACE  Transient heating of the injector plate face.
%
%   F = rdeInjectorFace(in, g, hbar0, Taw0, trial_wall_temps)
%
% The plate face exposed to the annulus sees the gas at the injector end of
% the chamber: the cycle-averaged hbar(T_w) and Taw_eff(T_w) of the first
% chamber station (z = 0; this already includes the fresh-mixture shielding).
% 1-D transient conduction through the plate thickness with k(T), cp(T);
% back face cooled by the manifold gas (h = injector_back_heat_transfer_coeff_Wm2K at the
% propellant temperature). Continuous-burn and actual-test (flame off at
% burn_time_s) histories, like the walls.
%
% Thermal stress at the hot face of a plate held flat by its bolts:
%     sigma = E*alpha*(face_temp - T_mean)/(1 - nu)    (compression)
%
% Output F: t, face_temp, back_temp (continuous burn), face_temp_test, back_temp_test,
%   time_to_limit, Q (heat into the exposed face at burn end) [W], max_thermal_stress, sy,
%   yields, material, temp_limit

wall_props = wallMaterial(inputs.injector_plate_material);
temp_limit = wall_props.temp_limit;                       % the plate has its own material limit
thickness = inputs.injector_plate_thickness_mm/1e3;
cell_count = inputs.number_of_radial_cells;
first_cell = min(20e-6, thickness/(2*cell_count));
residual = @(growth) first_cell*(growth^cell_count - 1)/(growth - 1) - thickness;
growth = fzero(residual, [1 + 1e-9, 2]);
cell_widths = first_cell*growth.^(0:cell_count-1); cell_widths = cell_widths(:)*thickness/sum(cell_widths);
cell_centers = cumsum(cell_widths) - cell_widths/2;
heat_transfer_coeff_lookup  = griddedInterpolant(trial_wall_temps, heat_transfer_coeff_at_injector, 'linear', 'nearest');
adiabatic_temp_lookup = griddedInterpolant(trial_wall_temps, adiabatic_temps_at_injector,  'linear', 'nearest');
back_heat_transfer_coeff = inputs.injector_back_heat_transfer_coeff_Wm2K; propellant_temp = 0.5*(inputs.ox_injection_temp_K + engine.fuel_temp);
time = 0:inputs.time_step_s:inputs.simulation_time_s; time_count = numel(time);
burn_end_index = find(time >= inputs.burn_time_s - inputs.time_step_s/2, 1);
burn_temps = inputs.initial_temp_K*ones(cell_count, 1); test_temps = burn_temps;
[face_temps, back_temps, face_temps_test, back_temps_test] = deal(zeros(1, time_count));
time_to_limit = inf; stress_history = zeros(1, time_count);
for time_index = 1:time_count
    if time_index > 1
        time_step = time(time_index) - time(time_index-1);
        burn_temps = slab(burn_temps, time_step, true);
        if time_index > burn_end_index, test_temps = slab(test_temps, time_step, false); else, test_temps = burn_temps; end
    end
    face_temps(time_index) = burn_temps(1); back_temps(time_index) = burn_temps(end); face_temps_test(time_index) = test_temps(1); back_temps_test(time_index) = test_temps(end);
    if burn_temps(1) >= temp_limit && isinf(time_to_limit), time_to_limit = time(time_index); end
    mean_temp = sum(test_temps.*cell_widths)/thickness;
    stress_history(time_index) = wall_props.youngs_modulus(mean_temp)*wall_props.thermal_expansion(test_temps(1))*(test_temps(1) - mean_temp)/(1 - wall_props.poissons_ratio);
end
[face.max_thermal_stress, max_index] = max(abs(stress_history));
face.temp_at_max_stress = face_temps_test(max_index);
face.yield_strength = wall_props.yield_strength(face.temp_at_max_stress); face.yields = face.max_thermal_stress > face.yield_strength;
face.time = time; face.face_temp = face_temps; face.back_temp = back_temps; face.face_temp_test = face_temps_test; face.back_temp_test = back_temps_test;
face.time_to_limit = time_to_limit; face.temp_limit = temp_limit; face.material = wall_props.name; face.burn_end_index = burn_end_index;
face.area = pi*(engine.annulus_outer_radius^2 - engine.annulus_inner_radius^2);
face.burn_end_heat_flux = heat_transfer_coeff_lookup(face_temps(burn_end_index))*(adiabatic_temp_lookup(face_temps(burn_end_index)) - face_temps(burn_end_index));
face.heat_rate = face.burn_end_heat_flux*face.area;

    function new_temps = slab(old_temps, time_step, flame_on)
        new_temps = old_temps;
        for picard_pass = 1:2
            conductivity = wall_props.conductivity(new_temps);
            face_conductivity = 2*conductivity(1:end-1).*conductivity(2:end)./(conductivity(1:end-1) + conductivity(2:end));
            conductance = face_conductivity./(0.5*(cell_widths(1:end-1) + cell_widths(2:end)));
            heat_capacity_term = wall_props.density*wall_props.heat_capacity(new_temps).*cell_widths/time_step;
            diagonal = heat_capacity_term; right_side = heat_capacity_term.*old_temps;
            diagonal(1:end-1) = diagonal(1:end-1) + conductance; diagonal(2:end) = diagonal(2:end) + conductance;
            if flame_on
                gas_heat_transfer_coeff = heat_transfer_coeff_lookup(new_temps(1)); diagonal(1) = diagonal(1) + gas_heat_transfer_coeff; right_side(1) = right_side(1) + gas_heat_transfer_coeff*adiabatic_temp_lookup(new_temps(1));
            end
            diagonal(end) = diagonal(end) + back_heat_transfer_coeff; right_side(end) = right_side(end) + back_heat_transfer_coeff*propellant_temp;
            system_matrix = spdiags([[-conductance; 0], diagonal, [0; -conductance]], [-1 0 1], cell_count, cell_count);
            new_temps = system_matrix\right_side;
        end
    end
end
