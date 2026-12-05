function nozzle = rdeNozzle(inputs, engine, trial_wall_temps)
% RDENOZZLE  Nozzle geometry, mean-flow state and gas-side heat transfer.
%
%   N = rdeNozzle(in, g, trial_wall_temps)
%
% The annulus exit is the throat (A* = annulus_area). Downstream the time-averaged
% flow is treated as a steady isentropic expansion from p0 (the unsteadiness
% dies out quickly past the chamber), with gamma from the equilibrium state at
% the throat (CEA stand-in).
%
% nozzle_type = 'aerospike': external spike, Angelino's approximate method
%   lip at the outer annulus radius Ro:
%     full_spike_area_ratio = pi*Ro^2/A*,  (r/Ro)^2 = 1 - eps(M)*M*sin(nu_e - nu + mu)/full_spike_area_ratio,
%     x = (Ro - r)/tan(nu_e - nu + mu)
%   optional truncation removes a fraction of the ideal spike length.
% nozzle_type = 'cone': conical outer wall + conical plug truncated at
%   plug_min_diameter_mm, up to exit_area_ratio.
%
% Heat transfer
%   cone (internal nozzle): Bartz (1957) with the annulus hydraulic diameter as
%     D_t, sigma correction evaluated for each wall temperature in trial_wall_temps.
%   aerospike, spike_heat_model = 'flatplate' (default): the spike is an
%     external surface in an expanding flow, not the inside of a bell nozzle, so
%     a compressible turbulent boundary layer along the surface is used:
%       St* = 0.0296 Re_x*^-0.2 Pr^-2/3,  h = St* rho* V cp,  x = x_origin + s
%     with Eckert reference-temperature properties
%       T* = 0.5(T_w + T) + 0.22(T_aw - T),  rho* = p/(R T*),  mu* = mu0 (T*/T0)^0.7
%     s = distance along the spike surface; x_origin = virtual origin of the
%     boundary layer arriving from the chamber (spike_boundary_layer_origin_mm; 'auto' =
%     chamber length minus fill height: the layer grows above the detonation zone).
%   aerospike, spike_heat_model = 'bartz': the previous Bartz treatment.
%
% Truncated spike base (spike_truncation_fraction > 0): the flat end sits in a
%   recirculating base flow. Its heat transfer is taken as base_heat_factor x the
%   attached coefficient at the truncation point, at that point's recovery
%   temperature. (AFRL water-cooled 6-inch RDE, Theuerkauf 2013: the center-body
%   dome under the plume took >= 6.4 MW/m^2, more than the channel wall.)
%
% Output nozzle.walls(k): name, x [m from annulus exit], r [m], s (surface length),
%   M, p, T, eps, Taw, hg (numel(x) x numel(trial_wall_temps)), body_radius (radius of the
%   solid/shell body that conducts the heat), kind ('solid' or 'shell')
%   nozzle.base (truncated aerospike only): r, area, hg (1 x nTw), Taw

cea = engine.chamber_cea_properties;
temperatures = cea('t'); gammas = cea('gammas'); viscosities = cea('visc'); cp_values = cea('cpfr'); prandtl_values = cea('prandtl'); mw_values = cea('mw');
chamber_temp = temperatures(1); viscosity = viscosities(1); heat_capacity = cp_values(1); prandtl = prandtl_values(1); gas_constant = 8314.46/mw_values(2);
specific_heat_ratio = gammas(2);                                    % equilibrium gamma at the throat
chamber_pressure = engine.chamber_pressure; characteristic_velocity = engine.characteristic_velocity;
throat_diameter = engine.hydraulic_diameter; throat_curvature = inputs.throat_curvature_ratio*throat_diameter;
gamma_term = (specific_heat_ratio + 1)/(specific_heat_ratio - 1);
area_ratio_of_mach = @(mach_numbers) (1./mach_numbers).*((2/(specific_heat_ratio+1))*(1 + (specific_heat_ratio-1)/2*mach_numbers.^2)).^((specific_heat_ratio+1)/(2*(specific_heat_ratio-1)));
prandtl_meyer  = @(mach_numbers) sqrt(gamma_term)*atan(sqrt((mach_numbers.^2 - 1)/gamma_term)) - atan(sqrt(mach_numbers.^2 - 1));
supersonic_mach = @(area_ratios) fzero(@(mach_numbers) area_ratio_of_mach(mach_numbers) - area_ratios, [1 + 1e-9, 50]);
heat_model = 'bartz';
if strcmpi(inputs.nozzle_type, 'aerospike'), heat_model = lower(inputs.spike_heat_model); end
if ischar(inputs.spike_boundary_layer_origin_mm) || isstring(inputs.spike_boundary_layer_origin_mm)
    boundary_layer_origin = max(engine.chamber_length - engine.fill_height, 1e-3);
else
    boundary_layer_origin = inputs.spike_boundary_layer_origin_mm/1e3;
end

nozzle.type = inputs.nozzle_type;
nozzle.specific_heat_ratio = specific_heat_ratio; nozzle.stagnation_temperature = chamber_temp; nozzle.heat_model = heat_model; nozzle.boundary_layer_origin = boundary_layer_origin;
switch lower(inputs.nozzle_type)
    case 'aerospike'
        lip_radius = engine.annulus_outer_radius;
        full_area_ratio = pi*lip_radius^2/engine.annulus_area;
        exit_mach = supersonic_mach(full_area_ratio);
        exit_prandtl_meyer = prandtl_meyer(exit_mach);
        mach_numbers = linspace(1, exit_mach, inputs.number_of_nozzle_stations*4);
        flow_angle = exit_prandtl_meyer - prandtl_meyer(mach_numbers) + asin(1./mach_numbers);
        radii = lip_radius*sqrt(max(0, 1 - area_ratio_of_mach(mach_numbers).*mach_numbers.*sin(flow_angle)/full_area_ratio));
        positions = (lip_radius - radii)./tan(flow_angle);
        positions = positions - positions(1);
        nozzle.angelino_throat_radius = radii(1);
        % Angelino's throat is inclined, so its first radius sits above the center
        % body; scale the contour so the spike starts exactly at the center-body
        % radius Ri (tip still on the axis) and joins it without a step
        radii = radii*(engine.annulus_inner_radius/radii(1));
        full_length = positions(end);
        kept = positions <= (1 - inputs.spike_truncation_fraction)*full_length + 1e-12;
        kept_points = unique(round(linspace(1, find(kept, 1, 'last'), inputs.number_of_nozzle_stations)));
        nozzle.full_spike_area_ratio = full_area_ratio; nozzle.full_spike_exit_mach = exit_mach; nozzle.full_spike_length = full_length;
        nozzle.full_spike_contour = [positions(:) radii(:)];
        spike_radii = max(radii(kept_points), 0.02*engine.annulus_inner_radius);        % machined tip radius (a zero-thickness tip breaks the conduction grid)
        spike_wall = mkWall('spike', positions(kept_points), spike_radii, mach_numbers(kept_points), 'solid', spike_radii);
        nozzle.walls = spike_wall;
        nozzle.geometric_exit_area_ratio = full_area_ratio;
        if inputs.spike_truncation_fraction > 0
            % flat base of the truncated spike, in recirculating flow
            nozzle.base = struct('radius', spike_wall.radius(end), 'area', pi*spike_wall.radius(end)^2, ...
                'gas_heat_transfer_coeff', inputs.base_heat_factor*spike_wall.gas_heat_transfer_coeff(end, :), 'adiabatic_wall_temp', spike_wall.adiabatic_wall_temp(end)*ones(1, numel(trial_wall_temps)), ...
                'factor', inputs.base_heat_factor);
        end
    case 'cone'
        plug_angle = deg2rad(inputs.plug_half_angle_deg); outer_angle = deg2rad(inputs.outer_half_angle_deg);
        min_plug_radius = inputs.plug_min_diameter_mm/2e3;
        % march until the area ratio reaches exit_area_ratio
        exit_position = fzero(@(positions) areaAt(positions)/engine.annulus_area - inputs.exit_area_ratio, [1e-6, 50*engine.annulus_outer_radius]);
        positions = linspace(0, exit_position, inputs.number_of_nozzle_stations);
        outer_radii = engine.annulus_outer_radius + positions*tan(outer_angle);
        plug_radii = max(engine.annulus_inner_radius - positions*tan(plug_angle), min_plug_radius);
        area_ratios = arrayfun(@(position) areaAt(position), positions)/engine.annulus_area;
        mach_numbers = arrayfun(supersonic_mach, max(area_ratios, 1 + 1e-9));
        outer_wall = mkWall('outer', positions, outer_radii, mach_numbers, 'shell', outer_radii);
        on_plug = plug_radii > min_plug_radius + 1e-9 | positions == 0;
        plug_wall = mkWall('plug', positions(on_plug), plug_radii(on_plug), mach_numbers(on_plug), 'solid', plug_radii(on_plug));
        nozzle.walls = [outer_wall, plug_wall];
        nozzle.geometric_exit_area_ratio = inputs.exit_area_ratio;
    otherwise
        error('rdeNozzle: nozzle_type must be ''aerospike'' or ''cone''.');
end

    function area = areaAt(position)
        outer_r = engine.annulus_outer_radius + position*tan(deg2rad(inputs.outer_half_angle_deg));
        plug_r = max(engine.annulus_inner_radius - position*tan(deg2rad(inputs.plug_half_angle_deg)), inputs.plug_min_diameter_mm/2e3);
        area = pi*(outer_r^2 - plug_r^2);
    end

    function wall = mkWall(name, positions, radii, mach_numbers, kind, body_radii)
        wall.name = name; wall.axial_position = positions(:); wall.radius = radii(:); wall.mach_number = mach_numbers(:); wall.kind = kind; wall.body_radius = body_radii(:);
        wall.surface_distance = [0; cumsum(hypot(diff(wall.axial_position), diff(wall.radius)))];
        temp_ratio_term = 1 + (specific_heat_ratio - 1)/2*wall.mach_number.^2;
        wall.temperature = chamber_temp./temp_ratio_term;
        wall.pressure = chamber_pressure*temp_ratio_term.^(-specific_heat_ratio/(specific_heat_ratio - 1));
        wall.area_ratio = area_ratio_of_mach(wall.mach_number);
        wall.adiabatic_wall_temp = chamber_temp*(1 + prandtl^(1/3)*(specific_heat_ratio - 1)/2*wall.mach_number.^2)./temp_ratio_term;
        wall.gas_heat_transfer_coeff = zeros(numel(wall.axial_position), numel(trial_wall_temps));
        gas_speed = wall.mach_number.*sqrt(specific_heat_ratio*gas_constant*wall.temperature);
        run_lengths = boundary_layer_origin + wall.surface_distance;
        for trial = 1:numel(trial_wall_temps)
            switch heat_model
                case 'bartz'
                    bartz_correction = 1./((0.5*(trial_wall_temps(trial)/chamber_temp)*temp_ratio_term + 0.5).^0.68 .* temp_ratio_term.^0.12);
                    wall.gas_heat_transfer_coeff(:, trial) = 0.026/throat_diameter^0.2*(viscosity^0.2*heat_capacity/prandtl^0.6)*(chamber_pressure/characteristic_velocity)^0.8*(throat_diameter/throat_curvature)^0.1 ...
                        *(1./wall.area_ratio).^0.9.*bartz_correction;
                case 'flatplate'
                    reference_temp = 0.5*(trial_wall_temps(trial) + wall.temperature) + 0.22*(wall.adiabatic_wall_temp - wall.temperature);
                    reference_density = wall.pressure./(gas_constant*reference_temp);
                    reference_viscosity = viscosity*(reference_temp/chamber_temp).^0.7;
                    reynolds = max(reference_density.*gas_speed.*run_lengths./reference_viscosity, 1);
                    plate_heat_transfer_coeff = 0.0296*reynolds.^(-0.2)*prandtl^(-2/3).*reference_density.*gas_speed*heat_capacity;
                    if strcmpi(inputs.boundary_layer_chemistry, 'equilibrium')
                        % enthalpy driving potential (recombination heat), expressed as an
                        % equivalent coefficient on (T_aw - T_w) for the wall solvers
                        enthalpy_difference = rdeGasEnthalpy(engine.propellant, engine.ox_fuel_ratio, wall.pressure, wall.temperature) + prandtl^(1/3)*gas_speed.^2/2 ...
                            - rdeGasEnthalpy(engine.propellant, engine.ox_fuel_ratio, wall.pressure, trial_wall_temps(trial));
                        plate_heat_transfer_coeff = plate_heat_transfer_coeff/heat_capacity.*enthalpy_difference./max(wall.adiabatic_wall_temp - trial_wall_temps(trial), 1);
                    end
                    wall.gas_heat_transfer_coeff(:, trial) = plate_heat_transfer_coeff;
                otherwise
                    error('rdeNozzle: spike_heat_model must be ''flatplate'' or ''bartz''.');
            end
            % gas radiation; optically thin, so emissivity scales with the local pressure
            if inputs.gas_emissivity > 0
                radiation_flux = inputs.gas_emissivity*(wall.pressure/chamber_pressure)*5.670374e-8.*(wall.temperature.^4 - trial_wall_temps(trial)^4);
                wall.gas_heat_transfer_coeff(:, trial) = wall.gas_heat_transfer_coeff(:, trial) + radiation_flux./max(wall.adiabatic_wall_temp - trial_wall_temps(trial), 1);
            end
        end
    end
end
