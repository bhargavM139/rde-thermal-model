function stress = rdeThermalStress(inputs, heatsink, gas_pressure)
% RDETHERMALSTRESS  Thermal + pressure stress and low-cycle fatigue in the walls.
%
%   S = rdeThermalStress(in, H, p_gas)      p_gas = design gas pressure [Pa]
%
% For every shell/solid heat-sink body (outer chamber wall, center body), at
% every axial station and at ~60 times through the test (flame on, then soak):
%
%   Thermal stress, long hollow cylinder with a radial temperature profile
%   (Timoshenko & Goodier, generalized plane strain, free ends), using the
%   local thermal strain eps(r) = alpha(T)*(T - T_initial):
%     radial_stress_profile = E/(1-nu)/r^2 * [ (r^2-a^2)/(b^2-a^2)*I(b) - I(r) ]
%     hoop_stress_profile = E/(1-nu)/r^2 * [ (r^2+a^2)/(b^2-a^2)*I(b) + I(r) - eps*r^2 ]
%     axial_stress_profile = E/(1-nu)     * [ 2*I(b)/(b^2-a^2) - eps ],   I(r) = int_a^r eps r dr
%   plus Lame pressure stress (gas pressure on the heated side), combined
%   into von Mises stress.
%
%   Low-cycle fatigue: each firing takes the hot surface from stress-free to
%   the peak and back, so the strain range is  d_eps = sig_vm/E  (elastic
%   estimate, conservative once the copper yields), multiplied by the safety
%   factor. Cycles to crack initiation from Manson's universal slopes:
%     d_eps = 3.5*(S_u/E)*N^-0.12 + D^0.6*N^-0.6,   D = ln(1/(1-RA))
%   Above 0.4 x melting temperature (creep range) the life is divided by 10
%   (Manson's 10% rule for creep-fatigue).
%
% Output S(k): name, x [m], profile_times, svm (nst x ntp) max over the wall
%   thickness, max_von_mises_stress, critical_position, critical_time, critical_temp, sy (yield at critical_temp), yields
%   (true if the surface yields), yield_margin, strain_range, cycles_to_crack
%   (with the safety factor), radial_stress_profile/t/z/critical_radii (radial distribution at the
%   worst moment), pressure_only_von_mises_stress

stress_index = 0;
for body_index = 1:numel(heatsink)
    if ~any(strcmp(heatsink(body_index).kind, {'shell', 'solid'})), continue; end
    material_key = materialOf(inputs, heatsink(body_index).name);
    wall_props = wallMaterial(material_key);
    stress_index = stress_index + 1;
    station_count = numel(heatsink(body_index).axial_position); profile_count = numel(heatsink(body_index).profile_times);
    von_mises = zeros(station_count, profile_count);
    worst = struct('stress', -inf);
    for station = 1:station_count
        cell_centers = heatsink(body_index).cell_center_radii{station};
        inner_radius = heatsink(body_index).inner_radius(station); outer_radius = heatsink(body_index).outer_radius(station);
        if strcmp(heatsink(body_index).kind, 'shell'), inner_pressure = gas_pressure; outer_pressure = 101325; else, inner_pressure = 101325; outer_pressure = gas_pressure; end
        for time_index = 1:profile_count
            temp_profile = heatsink(body_index).temp_profiles{station}(:, time_index);
            [radial_stress, hoop_stress, axial_stress, von_mises_profile, radii] = cylStress(cell_centers, temp_profile, inner_radius, outer_radius, wall_props, inputs.initial_temp_K, inner_pressure, outer_pressure);
            [von_mises(station, time_index), max_index] = max(von_mises_profile);
            if von_mises(station, time_index) > worst.stress
                worst = struct('stress', von_mises(station, time_index), 'station_index', station, 'time_index', time_index, 'temperature', interp1(cell_centers, temp_profile, radii(max_index), 'linear', 'extrap'), ...
                    'radial_stress_profile', radial_stress, 'hoop_stress_profile', hoop_stress, 'axial_stress_profile', axial_stress, 'radius', radii, 'von_mises_profile', von_mises_profile);
            end
        end
    end
    % pressure-only stress at the worst station (for comparison with a simple Lame check)
    [~, ~, ~, pressure_only_profile] = cylStress(heatsink(body_index).cell_center_radii{worst.station_index}, inputs.initial_temp_K*ones(size(heatsink(body_index).cell_center_radii{worst.station_index})), ...
        heatsink(body_index).inner_radius(worst.station_index), heatsink(body_index).outer_radius(worst.station_index), wall_props, inputs.initial_temp_K, ...
        ifelse(strcmp(heatsink(body_index).kind, 'shell'), gas_pressure, 101325), ifelse(strcmp(heatsink(body_index).kind, 'shell'), 101325, gas_pressure));
    critical_temp = worst.temperature;
    yield_strength = wall_props.yield_strength(critical_temp); youngs_modulus = wall_props.youngs_modulus(critical_temp);
    strain_range = inputs.safety_factor*worst.stress/youngs_modulus;
    ductility = log(1/(1 - wall_props.reduction_of_area));
    residual = @(log_cycles) 3.5*wall_props.ultimate_strength(critical_temp)/youngs_modulus*exp(log_cycles)^-0.12 + ductility^0.6*exp(log_cycles)^-0.6 - strain_range;
    if residual(log(1e7)) < 0
        cycles = fzero(residual, [log(0.5), log(1e7)]); cycles = exp(cycles);
    else
        cycles = inf;
    end
    in_creep_range = critical_temp > 0.4*wall_props.melting_temp;               % creep range: Manson's 10% rule
    if in_creep_range, cycles = cycles/10; end
    stress(stress_index).name = heatsink(body_index).name; stress(stress_index).axial_position = heatsink(body_index).axial_position; stress(stress_index).profile_times = heatsink(body_index).profile_times; %#ok<AGROW>
    stress(stress_index).von_mises_stress = von_mises; stress(stress_index).max_von_mises_stress = worst.stress;
    stress(stress_index).critical_position = heatsink(body_index).axial_position(worst.station_index); stress(stress_index).critical_time = heatsink(body_index).profile_times(worst.time_index); stress(stress_index).critical_temp = critical_temp;
    stress(stress_index).yield_strength = yield_strength; stress(stress_index).yields = worst.stress > yield_strength; stress(stress_index).yield_margin = yield_strength/worst.stress - 1;
    stress(stress_index).strain_range = strain_range; stress(stress_index).cycles_to_crack = cycles; stress(stress_index).material = wall_props.name;
    stress(stress_index).critical_radii = worst.radius; stress(stress_index).radial_stress_profile = worst.radial_stress_profile; stress(stress_index).hoop_stress_profile = worst.hoop_stress_profile; stress(stress_index).axial_stress_profile = worst.axial_stress_profile; stress(stress_index).von_mises_stress_profile = worst.von_mises_profile;
    stress(stress_index).pressure_only_von_mises_stress = max(pressure_only_profile);
    stress(stress_index).kind = heatsink(body_index).kind; stress(stress_index).critical_station_index = worst.station_index; stress(stress_index).material_key = material_key; stress(stress_index).in_creep_range = in_creep_range;
end
end

function [radial_stress, hoop_stress, axial_stress, von_mises, radii] = cylStress(cell_centers, temps, inner_radius, outer_radius, wall_props, initial_temp, inner_pressure, outer_pressure)
inner_radius = max(inner_radius, 1e-7);
radii = [inner_radius; cell_centers(:); outer_radius];
radius_temps = interp1(cell_centers, temps, radii, 'linear', 'extrap');
thermal_strain = wall_props.thermal_expansion(radius_temps).*(radius_temps - initial_temp);
mean_temp = trapz(radii, radius_temps.*radii)/trapz(radii, radii);
youngs_modulus = wall_props.youngs_modulus(mean_temp); poissons_ratio = wall_props.poissons_ratio;
strain_integral = cumtrapz(radii, thermal_strain.*radii); strain_integral_total = strain_integral(end);
modulus_factor = youngs_modulus/(1 - poissons_ratio);
radial_stress = modulus_factor./radii.^2.*((radii.^2 - inner_radius^2)/(outer_radius^2 - inner_radius^2)*strain_integral_total - strain_integral);
hoop_stress = modulus_factor./radii.^2.*((radii.^2 + inner_radius^2)/(outer_radius^2 - inner_radius^2)*strain_integral_total + strain_integral - thermal_strain.*radii.^2);
axial_stress = modulus_factor*(2*strain_integral_total/(outer_radius^2 - inner_radius^2) - thermal_strain);
% Lame pressure stresses
lame_a = (inner_pressure*inner_radius^2 - outer_pressure*outer_radius^2)/(outer_radius^2 - inner_radius^2);
lame_b = (inner_pressure - outer_pressure)*inner_radius^2*outer_radius^2/(outer_radius^2 - inner_radius^2);
radial_stress = radial_stress + lame_a - lame_b./radii.^2;
hoop_stress = hoop_stress + lame_a + lame_b./radii.^2;
von_mises = sqrt(0.5*((radial_stress - hoop_stress).^2 + (hoop_stress - axial_stress).^2 + (axial_stress - radial_stress).^2));
end

function material = materialOf(inputs, name)
if contains(name, 'outer'), material = inputs.wall_material_chamber;
elseif contains(name, 'inner'), material = inputs.wall_material_inner;
else, material = inputs.wall_material_nozzle;
end
end

function value = ifelse(condition, if_true, if_false)
if condition, value = if_true; else, value = if_false; end
end
