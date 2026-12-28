function checks = rdeExactChecks(time_step_s, radial_cells)
% RDEEXACTCHECKS  2-D conduction solver against four problems with exact answers.
%
%   C = rdeExactChecks                  the model's default time step and grid
%   C = rdeExactChecks(dt, cells)
%
% Constant copper-like properties, constant heat transfer coefficients and engine-sized
% parts, solved by the same rdeHeatSink2D (1-3) and rdeCooledWall (4) the engine runs use:
%   1  solid cylinder heated on its outside (like the center body): Bessel series
%   2  hollow cylinder heated on its bore (like the outer wall): Bessel series
%   3  steady heat flow along and through a cylinder whose gas temperature varies as a
%      cosine along x: checks the axial conduction
%   4  cooled liner warming up (rdeCooledWall): gas on one face, coolant on the other,
%      Fourier series
% C(k): name, radius [m], position [m], model and exact temperatures [K], max_error_K and
% max_error_percent (of the largest temperature rise in the exact answer).

defaults = rdeInputs();
if nargin < 1, time_step_s = defaults.time_step_s; end
if nargin < 2, radial_cells = defaults.number_of_radial_cells; end
conductivity = 380; density = 8940; heat_capacity = 400; diffusivity = conductivity/(density*heat_capacity);
heat_transfer_coeff = 5000; gas_temp = 3000; start_temp = 293; burn_time = 1;
inner_radius = 0.035; bore_radius = 0.040; outside_radius = 0.055;
material = struct('name', 'constant', 'density', density, 'temp_limit', 1e4, 'temp_range', [1 1e4], ...
    'conductivity', @(temps) conductivity*ones(size(temps)), 'heat_capacity', @(temps) heat_capacity*ones(size(temps)));
inputs = defaults;
inputs.first_radial_cell_um = defaults.first_radial_cell_um*defaults.number_of_radial_cells/radial_cells;
inputs.time_step_s = time_step_s; inputs.number_of_radial_cells = radial_cells;
inputs.burn_time_s = burn_time; inputs.simulation_time_s = burn_time; inputs.initial_temp_K = start_temp;
inputs.joint_heat_transfer_coeff_Wm2K = 0;

%% 1 solid cylinder, convection at r = R: zeta*J1(zeta) = Bi*J0(zeta)
piece = rdeHeatSink2D(inputs, cylinder('inner', inner_radius, 1e-7, 3, 0.03, heat_transfer_coeff, gas_temp, material));
biot = heat_transfer_coeff*inner_radius/conductivity;
roots_found = findRoots(@(zeta) zeta.*besselj(1, zeta) - biot*besselj(0, zeta), 1e-6, 200);
radius = piece.cell_center_radii{2}; ratio = zeros(size(radius));
for zeta = roots_found
    weight = 2*besselj(1, zeta)/(zeta*(besselj(0, zeta)^2 + besselj(1, zeta)^2));
    ratio = ratio + weight*exp(-zeta^2*diffusivity*burn_time/inner_radius^2)*besselj(0, zeta*radius/inner_radius);
end
checks(1) = compare('solid cylinder, transient', radius, [], piece.burn_end_temp_profiles{2}, gas_temp + (start_temp - gas_temp)*ratio, start_temp);

%% 2 hollow cylinder, convection at r = a, insulated at r = b
piece = rdeHeatSink2D(inputs, cylinder('outer', bore_radius, outside_radius, 3, 0.03, heat_transfer_coeff, gas_temp, material));
shape = @(beta, r) besselj(0, beta.*r).*bessely(1, beta*outside_radius) - bessely(0, beta.*r).*besselj(1, beta*outside_radius);
slope = @(beta, r) -beta.*(besselj(1, beta.*r).*bessely(1, beta*outside_radius) - bessely(1, beta.*r).*besselj(1, beta*outside_radius));
betas = findRoots(@(beta) conductivity*slope(beta, bore_radius) - heat_transfer_coeff*shape(beta, bore_radius), 1, 4000);
radius = piece.cell_center_radii{2}; ratio = zeros(size(radius));
for beta = betas
    weight = integral(@(r) r.*shape(beta, r), bore_radius, outside_radius)/integral(@(r) r.*shape(beta, r).^2, bore_radius, outside_radius);
    ratio = ratio + weight*exp(-diffusivity*beta^2*burn_time)*shape(beta, radius);
end
checks(2) = compare('hollow cylinder, transient', radius, [], piece.burn_end_temp_profiles{2}, gas_temp + (start_temp - gas_temp)*ratio, start_temp);

%% 3 steady, gas temperature = mean + amplitude*cos(pi*x/L), insulated ends
cylinder_length = 0.08; station_count = 40; mean_temp = 900; amplitude = 600;
inputs.initial_temp_K = mean_temp; inputs.time_step_s = 1; inputs.burn_time_s = 100; inputs.simulation_time_s = 100;
body = cylinder('inner', inner_radius, 1e-7, station_count, cylinder_length, heat_transfer_coeff, mean_temp, material);
body.adiabatic_wall_temp = repmat(mean_temp + amplitude*cos(pi*body.axial_position/cylinder_length), 1, 2);
piece = rdeHeatSink2D(inputs, body);
wave_number = pi/cylinder_length; radius = piece.cell_center_radii{1};
radial_part = heat_transfer_coeff*besseli(0, wave_number*radius)/ ...
    (heat_transfer_coeff*besseli(0, wave_number*inner_radius) + conductivity*wave_number*besseli(1, wave_number*inner_radius));
exact = mean_temp + amplitude*radial_part*cos(wave_number*body.axial_position');
checks(3) = compare('cylinder with axial heat flow, steady', radius, body.axial_position, [piece.burn_end_temp_profiles{:}], exact, mean_temp);

%% 4 flat liner, convection on both faces, both face temperatures at every step after 2 ms
thickness = 1.5e-3; coolant_coeff = 40000; coolant_temp = 300;
inputs = defaults; inputs.time_step_s = time_step_s; inputs.burn_time_s = 0.3; inputs.simulation_time_s = 0.3; inputs.coolant_loss_time_s = 0.2;
circuit = struct('axial_position', [0; 1], 'diameter', [0.08; 0.08], 'surface_length', [0.01; 0.01], 'trial_wall_temps', [200 5000], ...
    'avg_heat_transfer_coeff', heat_transfer_coeff*ones(2), 'adiabatic_wall_temp', gas_temp*ones(2));
table_temps = 125:25:1400;
coolant_side = struct('table_temps', table_temps, 'conductance', coolant_coeff*[1; 1], 'nucleate_factor', [0; 0], 'burnout_flux', [Inf; Inf], ...
    'film_conductance', [NaN; NaN], 'gas_flux', repmat(heat_transfer_coeff*(gas_temp - table_temps), 2, 1));
steady_flux = (gas_temp - coolant_temp)/(1/heat_transfer_coeff + thickness/conductivity + 1/coolant_coeff);
steady = struct('name', 'test liner', 'gas_side_wall_temp', (gas_temp - steady_flux/heat_transfer_coeff)*[1; 1], 'temperature', coolant_temp + [0; 1; 2], ...
    'bulk_enthalpy', [0; 1; 2], 'station_mass_flow', 1e12*[1; 1], 'boiling_temp', [Inf; Inf], 'coolant_side', coolant_side);      % so much coolant that it never warms
liner = rdeCooledWall(inputs, circuit, steady, thickness, material, 1e4);
eigenfunction = @(beta, x) cos(beta.*x) + heat_transfer_coeff./(conductivity*beta).*sin(beta.*x);
end_slope = @(beta) -beta.*sin(beta*thickness) + heat_transfer_coeff/conductivity*cos(beta*thickness);
betas = findRoots(@(beta) conductivity*end_slope(beta) + coolant_coeff*eigenfunction(beta, thickness), 1, 6e4);
steady_profile = @(x) gas_temp - steady_flux*(1/heat_transfer_coeff + x/conductivity);
kept = liner.time >= 2e-3; times = liner.time(kept); exact = steady_profile([0; thickness])*ones(1, numel(times));
for beta = betas
    weight = integral(@(x) (coolant_temp - steady_profile(x)).*eigenfunction(beta, x), 0, thickness)/integral(@(x) eigenfunction(beta, x).^2, 0, thickness);
    exact = exact + weight*eigenfunction(beta, [0; thickness])*exp(-diffusivity*beta^2*times);
end
checks(4) = compare('cooled liner, transient', [0; thickness], times, [liner.gas_side_wall_temp(1, kept); liner.coolant_side_wall_temp(1, kept)], exact, coolant_temp);
end

function body = cylinder(side, heated_radius, far_radius, station_count, body_length, heat_transfer_coeff, gas_temp, material)
widths = body_length/station_count*ones(station_count, 1);
body = struct('axial_position', cumsum(widths) - widths/2, 'axial_cell_length', widths, 'surface_length', widths, ...
    'heated_radius', heated_radius*ones(station_count, 1), 'far_radius', far_radius*ones(station_count, 1), 'segment', ones(station_count, 1), ...
    'avg_heat_transfer_coeff', heat_transfer_coeff*ones(station_count, 2), 'adiabatic_wall_temp', gas_temp*ones(station_count, 2), ...
    'trial_wall_temps', [200 5000], 'side', side, 'material', 'constant', 'wall_props', material, ...
    'far_side_convection', false, 'base', []);
body.segment_names = {'test cylinder'}; body.segment_kinds = {'solid'};
end

function found = findRoots(equation, first, last)
grid_points = linspace(first, last, 20000); values = equation(grid_points);
crossings = find(values(1:end-1).*values(2:end) < 0);
found = arrayfun(@(index) fzero(equation, grid_points([index index + 1])), crossings);
end

function check = compare(name, radius, position, model, exact, start_temp)
error_K = max(abs(model(:) - exact(:)));
check = struct('name', name, 'radius', radius, 'position', position, 'model', model, 'exact', exact, ...
    'max_error_K', error_K, 'max_error_percent', 100*error_K/max(abs(exact(:) - start_temp)));
end
