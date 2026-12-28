function inputs = rdeInputs(varargin)
% RDEINPUTS  Every design input of the RDE-native model, in one place.
%
% Ways to set your own values:
%   Can change values in command window by:
%        inputs  = rdeInputs('outer_diameter_mm', 60, 'annulus_gap_mm', 8, 'number_of_waves', 2);
%        inputs  = rdeInputs('outer.number_of_channels', 150);        % nested fields use a dot
%        results = runRDE(inputs);
%   Start from a preset and override on top of it:
%        inputs  = rdeInputs('preset', 'RL10-class', 'ox_fuel_ratio', 3.2);
%
% Presets
%   'example'        (default) an ILLUSTRATIVE small lab-scale engine, not a real design:
%                    GCH4/GOX, 0.5 kg/s, 80 mm OD x 5 mm annulus, uncooled C110
%                    copper (heat-sink) chamber, 1 s burn, aerospike nozzle.
%                    Every number below is a round example value; replace them
%                    with your own engine's values.
%   'example-regen'  the same engine with its methane cooling the outer wall
%                    before injection (GRCop-84 liner).
%   'example-water-film'  water-cooled hairpin outer wall + water-cooled center body
%                    and truncated spike, with water film cooling on the spike.
%   'example-regen-film'  methane-cooled hairpin outer wall + center body and
%                    truncated spike, with a methane film on the spike.
%   'RL10-class'     RL10 propellant flow (37.391 lbm/s) with GCH4/GOX, a
%                    regeneratively cooled copper chamber and a conical nozzle.
%   'UAH-RDRE'       published water-cooled test engine used by run_validation.
%
% Units are in the field names.
% 'auto' means the model computes the value (explained next to it).
% PLACEHOLDER marks values that should come from your own data or design.

preset = 'example';
index = find(strcmpi(varargin(1:2:end), 'preset'), 1);
if ~isempty(index)
    preset = varargin{2*index};
    varargin(2*index-1:2*index) = [];
end

%% ================================================================ example (default)
%% Propellants
inputs.preset = preset;
inputs.propellant = 'CH4/GOX';   % 'CH4/GOX' or 'H2/GOX' (both gaseous)
inputs.total_mass_flow_kgs = 0.5;         % total propellant flow [kg/s]
inputs.ox_fuel_ratio = 3.5;         % O/F by mass (stoichiometric CH4/O2 = 4.0)
inputs.ox_injection_temp_K = 290;         % [K]
inputs.fuel_injection_temp_K = 290;         % [K], or 'coolant' = injected at the regen-jacket outlet temperature

%% Chamber (annulus) geometry
inputs.outer_diameter_mm = 80;          % annulus outer diameter = chamber bore
inputs.annulus_gap_mm  = 5;           % annulus gap
inputs.chamber_length_mm = 75;          % chamber length [mm]; or 'auto' =
inputs.chamber_length_over_fill_height = 2.5;         %    max(min_chamber_length_mm, chamber_length_over_fill_height * fill height)
inputs.min_chamber_length_mm = 50;
inputs.outer_wall_thickness_mm = 15;          % copper outer wall thickness
inputs.center_bolt_hole_diameter_mm = 0;           % hole through the center body for a tie bolt (0 = solid center body)

%% Detonation waves
inputs.number_of_waves = 1;           % number of co-rotating waves
inputs.wave_speed_fraction = 0.85;        % wave speed / CJ speed (measured RDEs ~0.8-0.9)
inputs.pressure_decay_time_fraction = 0.10;        % pressure e-folding time behind a wave / wave period
                                    %  (PLACEHOLDER: tune so the cycle-averaged pressure matches
                                    %  measured chamber pressure)
inputs.injector_recovery_fraction = 'auto'; % fraction of the period before fresh mixture refills, or 'auto' =
                                    %   computed from the injector model (time the wave blocks the orifices)
inputs.pulse_decay_length_over_fill_height = 1.0;    % above the fill height the pressure pulse decays over this many fill heights
inputs.fill_mixing_layer_fraction = 0.2;         % thickness of the mixing layer between the fresh-propellant layer and the
                                    %  burned gas, as a fraction of the fill height (0 = sharp edge) (PLACEHOLDER)
inputs.include_von_Neumann_spike = false;       % use the von Neumann spike as the peak pressure (conservative)
inputs.cell_size_mm = 3.0;         % detonation cell size at the reference pressure (PLACEHOLDER: take it
                                    %   from a cell-size database for your mixture)
inputs.cell_size_reference_pressure_bar = 1.0;         %   reference pressure for that cell size; the model scales
                                    %   lambda ~ 1/p to the computed fill pressure
inputs.critical_fill_height_in_cells = 12;          % critical fill height h* = (12 +/- 5)*lambda (Bykovskii 2006)

%% Injector (discrete gaseous orifices)
inputs.injector.ox_orifice_diameter_mm = 1.5;          % O2 orifice diameter
inputs.injector.ox_orifice_length_mm = 8;            % O2 orifice length
inputs.injector.fuel_orifice_diameter_mm = 1.2;          % fuel orifice diameter
inputs.injector.fuel_orifice_length_mm = 8;            % fuel orifice length
inputs.injector.discharge_coefficient = 0.65;         % discharge coefficient
inputs.injector.number_of_ox_orifices = 'auto';       % number of O2 orifices, or 'auto' = count that gives the
inputs.injector.number_of_fuel_orifices = 'auto';       %   reference manifold pressures below at the steady design point
inputs.injector.reference_ox_manifold_psi = 300;       % target manifold pressures (only used for the 'auto' counts)
inputs.injector.reference_fuel_manifold_psi = 250;
inputs.injector_plate_material = 'SS316';     % options in wallMaterial.m
inputs.injector_plate_thickness_mm = 8;           % PLACEHOLDER: set = O2 orifice length (the plate is at least this thick)
inputs.injector_back_heat_transfer_coeff_Wm2K = 1000;        % PLACEHOLDER: cooling of the plate's back by the manifold gas [W/m2K]

%% Gas-side heat transfer
inputs.gas_heat_transfer_coeff_multiplier = 1.0;         % calibration factor on the detonation heat-transfer coefficient
                                    %   (tune to your thermocouple data with run_calibration)
inputs.boundary_layer_start_length_mm = 0;           % extra boundary-layer running length right behind the wave [mm]
                                    %  (0 = the layer starts at the wave, as in Mirels' theory)
inputs.boundary_layer_transition_Re = 1e6;         % Reynolds number (distance behind the wave) where the boundary layer
                                    %  turns turbulent; shock-tube data span ~3e5-3e6 (PLACEHOLDER)
inputs.boundary_layer_chemistry = 'equilibrium'; % 'equilibrium': heat flux driven by enthalpy, so dissociated gas
                                    %  recombining at the cool wall adds heat; 'frozen': cp*(T_aw - T_w)
inputs.include_wall_heat_loss = true;        % true: heat taken by both walls is removed from the gas as it flows down the
                                    %  chamber; false: the gas never cools (model before 2026-12-24)
inputs.heat_loss_wall_temp_K = 600;          % wall temperature used for that heat loss [K] (result changes little with it)
inputs.burned_fraction = 1.0;        % share of the propellant's heat released, 0-1; lowers gas temperature AND pressure.
                                    %  'from_pressure': worked out from measured_chamber_pressure_kPa. That lumps in
                                    %  every other pressure loss, so it reads low (see rdeEngineState)
inputs.measured_chamber_pressure_kPa = [];   % measured mean chamber pressure, ABSOLUTE, for burned_fraction = 'from_pressure'
inputs.gas_emissivity = 0.07;        % gray-gas emissivity of the burned gas across the annulus at the chamber
                                    %  pressure (H2O + CO2, path ~1.8 x gap; Hottel-chart estimate, PLACEHOLDER)
inputs.channel_turbulence = true;            % true: heat transfer between waves is at least turbulent duct flow in the
                                    %  annulus; false: only the boundary layer behind each wave (model before 2026-12-23)
inputs.conserve_axial_mass_flow = true;      % true: pressure above the fill height stays high enough to carry the propellant
                                    %  flow out; false: falls to the fill pressure (model before 2026-12-23)

%% Nozzle
inputs.nozzle_type = 'aerospike'; % 'aerospike' (external spike, Angelino contour)
                                    % or 'cone' (conical plug + conical outer wall)
inputs.spike_truncation_fraction = 0;           % fraction of the ideal spike length removed
inputs.nozzle_efficiency = 1.0;         % thrust efficiency factor (truncated spikes lose a few percent)
inputs.ambient_pressure_kPa = 101.325;     % ambient pressure [kPa] (sea-level test stand)
%   'cone' nozzle only:
inputs.plug_half_angle_deg = 15;
inputs.plug_min_diameter_mm = 20;
inputs.outer_half_angle_deg = 15;
inputs.exit_area_ratio = 4;
inputs.throat_curvature_ratio = 1.0;      % throat radius of curvature / hydraulic diameter (Bartz term)
inputs.spike_heat_model  = 'flatplate'; % spike heat transfer: 'flatplate' (compressible turbulent boundary
                                    %  layer along the spike surface) or 'bartz' (internal-nozzle formula)
inputs.spike_boundary_layer_origin_mm = 'auto';     % boundary-layer virtual origin upstream of the spike root [mm];
                                    %  'auto' = chamber length - fill height (PLACEHOLDER)
inputs.base_heat_factor = 1.0;         % truncated spike base: heat transfer coefficient / attached value at
                                    %  the truncation point (PLACEHOLDER; AFRL's cooled center-body dome
                                    %  saw more heat flux than the channel wall)

%% Performance / instruments
inputs.characteristic_velocity_efficiency = 1.0;         % c* efficiency (real RDEs often 0.85-0.95); lowers the chamber pressure/EAP only (gas temperature: burned_fraction)
inputs.ctap_area_ratio = 1.0;        % area at the CTAP (time-averaged pressure) port / throat area (1 = at the throat)
inputs.base_pressure_ratio = 1.0;        % truncated-spike base pressure / ambient (PLACEHOLDER; <1 = base drag)

%% Walls
inputs.wall_material_chamber = 'C110';  % options in wallMaterial.m
inputs.wall_material_inner = 'C110';  % center body
inputs.wall_material_nozzle = 'C110';  % spike / nozzle
inputs.wall_temp_limit_K = 'material';  % gas-side wall limit [K], or 'material' (limit listed in wallMaterial.m)

%% Thermal mode
inputs.cooling = 'heatsink';  % 'heatsink' : uncooled copper, transient conduction over the burn
                                    % 'water'    : water-cooled jacket (see Water jacket below)
                                    % 'regen'    : steady-state regenerative cooling with the fuel
inputs.burn_time_s = 1.0;         % burn duration [s]
inputs.conduction_model = '2D';        % '2D' (heat spreads through AND along the walls; spike joined to the
                                    %  center body) or '1D' (independent radial slices, faster)
inputs.coolant_loss_time_s = 'mid-burn';    % cooled walls: when the coolant stops in the loss-of-coolant case [s], or 'mid-burn'
inputs.simulation_time_s = 3.0;         % how long to march the heat-sink model (to find failure time) [s]
inputs.initial_temp_K = 293;         % hardware temperature before the burn [K]
inputs.outside_heat_transfer_coeff_Wm2K = 10;          % natural convection on the outside of the chamber
inputs.joint_heat_transfer_coeff_Wm2K = 0;           % contact conductance where the walls bolt to the injector plate [W/m2K];
                                    %  0 = no heat escapes there (conservative). Bolted metal joints are
                                    %  typically ~2000-20000 (PLACEHOLDER; depends on preload and finish)
inputs.thermocouple_position_mm = 'hottest';   % thermocouple axial position from the injector [mm], or
                                    %   'hottest' (the station with the highest heat flux)
inputs.thermocouple_depths_mm = [3 6];       % thermocouple depths from the gas-side surface [mm]
                                    %   (two staggered TCs allow the two-TC surface estimate, rdeTwoTC)

%% Structure
inputs.safety_factor = 1.5;
inputs.design_pressure = 'mean';      % 'mean' (hoop stress at safety_factor x mean chamber pressure) or 'CJ'

%% Water jacket (only used when cooling = 'water') -- example values
inputs.jacket.walls = 'outer';       % 'outer' (outer wall only; center body + spike stay heat-sink)
                                             % 'outer+inner' (center body too; spike stays heat-sink)
                                             % 'outer+center' (outer wall + hollow center body INCLUDING the
                                             %   spike, fed by a central tube: water up the tube, then down
                                             %   along the inside of the spike and center-body liner)
inputs.jacket.outer_path = 'single';      % 'single' (one pass along the outer wall) or 'hairpin'
                                             %   (U-channel: up the hot leg, back down a return leg, so inlet
                                             %   and outlet are both at the injector end)
inputs.jacket.return_loss_coefficient = 1.5;           % hairpin: loss coefficient of the 180-degree turn
inputs.jacket.center_wall_thickness_mm  = 1.5;           % 'outer+center': liner thickness of the center body/spike
inputs.jacket.center_gap_mm = 1.0;           %   water gap behind that liner (constant gap), or
inputs.jacket.center_flow_area_mm2 = [];         %   a constant flow area [mm^2] (shaped insert: the gap narrows
                                             %   where the diameter is large; [] = use center_gap_mm)
inputs.jacket.feed_tube_inner_diameter_mm = 10;            %   central feed tube inner diameter (PLACEHOLDER)
inputs.jacket.feed_tube_wall_thickness_mm = 1.0;           %   and wall thickness
inputs.jacket.type = 'annular_gap'; % 'annular_gap' (sleeve), 'channels' (milled), 'drilled' (holes)
inputs.jacket.material = 'C110';        % liner material between gas and water
inputs.jacket.wall_thickness_mm = 2.0;           % copper thickness between the gas and the water
inputs.jacket.gap_mm = 1.0;           % annular_gap: water gap height
inputs.jacket.number_of_channels = 60;            % channels: number, depth, land width
inputs.jacket.channel_height_mm = 2.0;
inputs.jacket.rib_width_mm = 1.5;
inputs.jacket.number_of_holes = 40;            % drilled: number and diameter of holes
inputs.jacket.hole_diameter_mm = 2.0;
inputs.jacket.outer_mass_flow_kgs = 2.0;           % water flow through the outer-wall jacket [kg/s]
inputs.jacket.inner_mass_flow_kgs = 1.0;           % water flow through the center-body jacket [kg/s]
inputs.jacket.inlet_temp_K = 290;           % water inlet temperature
inputs.jacket.inlet_pressure_MPa = 1.5;           % water inlet pressure (sets the boiling point)
inputs.jacket.inlet = 'injector';    % where the water enters: 'injector' or 'nozzle_exit'
inputs.jacket.roughness_um = 1.6;
inputs.jacket.inlet_edge = 'sharp';       % passage entrance: 'sharp' (drilled/milled) or 'rounded' (radiused)
                                             % inlet_pressure_MPa is the pressure in the inlet manifold, before this entrance

%% Regenerative cooling (only used when cooling = 'regen')
inputs.coolant = 'fuel';      % 'fuel' (the CH4/H2 cools the walls, then is injected) or 'H2O'
inputs.coolant_inlet_temp_K = 120;         % [K]
inputs.coolant_inlet_pressure_MPa = 10;          % [MPa]
inputs.coolant_mass_flow_kgs = 'fuel';      % [kg/s] or 'fuel'
inputs.coolant_inlet = 'injector';  % 'injector' (coldest coolant meets the detonation zone, the RDE's
                                    %  hottest region) or 'nozzle_exit' (conventional counterflow)
inputs.regen_walls = 'both';      % 'both'         outer wall + center body + spike (one pass each)
                                    % 'outer+inner'  outer wall + center body (spike stays heat-sink)
                                    % 'outer'        outer wall only (center body + spike stay heat-sink)
                                    % 'outer+center' outer wall + hollow center body and spike fed by a
                                    %                central tube (coolant runs from the spike end down)
inputs.regen_outer_path = 'single';    % 'single' or 'hairpin' (U-channel, as in jacket.outer_path)
inputs.regen_return_loss_coefficient = 1.5;         % hairpin turn loss coefficient
inputs.feed_tube_inner_diameter_mm = 6;           % 'outer+center': central feed tube inner diameter (PLACEHOLDER)
                                    % coolant_mass_flow_kgs above the fuel flow = dump cooling (extra vented)
inputs.regen_wall_temp_limit_K = 'same';   % wall limit for the regen liner: 'same' (wall_temp_limit_K),
                                    %  'material' (e.g. 1000 K for GRCop-84) or a number [K]
inputs.regen_outlet_pressure_margin_MPa = 0; % extra margin above required fuel-manifold (or ambient) pressure [MPa]
inputs.methane_coking_temp_limit_K = 700;  % coolant-side wall limit for CH4 coking [K] (~700 K conservative on copper, up to ~900 K for high-purity CH4)
inputs.burnout_margin_limit = 1.5;         % water coolant: smallest acceptable critical heat flux / heat flux. Below 1 a vapor film
                                    %  forms and the wall burns out; the formula scatters by ~28%, so 1.5-2 is common
inputs.inner_flow_fraction = 'auto';      % coolant fraction through the inner wall, 'auto' (split giving the
                                    %  lowest peak wall temperature) or 'equalT' (equal outlet temperatures)
inputs.wall_thickness_mm = 1.0;         % hot-wall thickness between gas and coolant channel [mm]
inputs.roughness_um = 1.6;
inputs.outer.number_of_channels = 120;
inputs.outer.channel_height_mm = 3.0;
inputs.outer.rib_width_mm = 1.5;
inputs.inner.number_of_channels = 90;
inputs.inner.channel_height_mm = 3.0;
inputs.inner.rib_width_mm = 1.5;
inputs.min_channel_width_mm = 0.5;
inputs.coupling_iterations = 3;

%% Spike film / transpiration cooling (water: 'outer+center' jacket; regen: 'outer+center')
% Coolant is bled from the center-body circuit through small holes in the spike liner and forms
% a protective layer over the spike. Modeled as transpiration (distributed blowing):
%   gas-side h reduced by  ln(1+B)/B,  B = m''*gas_heat_capacity/h0   (Kays & Crawford)
%   and the bled coolant absorbs  m''*[h_coolant(T_wall) - h_coolant(T_bulk)]  as it passes the wall
inputs.film.enable       = false;
inputs.film.mass_flow_kgs     = 0.01;        % total film/transpiration flow over the spike [kg/s] (PLACEHOLDER)
inputs.film.start_fraction   = 0.0;         % holes start this fraction of the way along the spike (0 = at its root)

%% Numerics / output
inputs.number_of_chamber_stations = 40;
inputs.number_of_nozzle_stations = 40;
inputs.number_of_cycle_points = 800;         % points across one wave period
inputs.number_of_radial_cells = 40;          % radial cells in the heat-sink walls
inputs.first_radial_cell_um = 20;           % thickness of the cell at the heated surface [um] (2D conduction)
inputs.time_step_s = 2e-3;        % heat-sink time step [s] (cooled liners: the largest step)
inputs.number_of_liner_cells = 20;           % cells through a cooled liner (rdeCooledWall)
inputs.make_plots = true;
inputs.save_results = true;       % writes results\RDE_results.mat
inputs.verbose = true;

%% ================================================================ other presets
switch upper(strrep(preset, ' ', ''))
    case 'EXAMPLE'
    case 'RL10-CLASS'
        inputs.total_mass_flow_kgs = 16.96;       % RL10 flow, 37.391 lbm/s
        inputs.ox_fuel_ratio = 3.4;
        inputs.ox_injection_temp_K = 290;
        inputs.fuel_injection_temp_K = 'coolant';
        inputs.outer_diameter_mm = 340;         % sized so the regen jacket can carry the heat load
        inputs.annulus_gap_mm  = 20;          %   (~16 bar chamber); smaller/hotter annuli overheat
        inputs.chamber_length_mm = 'auto';
        inputs.min_chamber_length_mm = 75;
        inputs.number_of_waves = 4;
        inputs.pressure_decay_time_fraction = 0.15;
        inputs.nozzle_type = 'cone';
        inputs.plug_min_diameter_mm  = 160;         % blunt truncated plug (room for cooling channels)
        inputs.exit_area_ratio = 61;          % RL10 expansion ratio
        inputs.ambient_pressure_kPa = 0;           % vacuum
        inputs.cooling = 'regen';
        inputs.wall_material_chamber = 'GRCop-84';   % regen liners run hotter than C110 allows
        inputs.wall_material_inner = 'GRCop-84';
        inputs.wall_material_nozzle = 'GRCop-84';
        inputs.wall_temp_limit_K = 'material';
        inputs.outer_wall_thickness_mm = 5;           % liner + closeout (structural jacket not modeled)
        inputs.center_bolt_hole_diameter_mm = 0;
        inputs.coolant_inlet_pressure_MPa = 12;
        inputs.wall_thickness_mm = 0.7;
        inputs.outer.number_of_channels = 400;
        inputs.outer.channel_height_mm = 0.8;
        inputs.outer.rib_width_mm = 0.8;
        inputs.inner.number_of_channels = 360;
        inputs.inner.channel_height_mm = 0.8;
        inputs.inner.rib_width_mm = 0.8;
    case 'EXAMPLE-REGEN'
        % The example engine with gaseous methane cooling the outer wall before injection.
        % The fuel flow alone (0.11 kg/s) CANNOT do it: the wall needs ~3 MJ per kg of fuel, and methane
        % from 290 K takes up only ~1.2 MJ/kg by its 700 K coking limit. So 0.60 kg/s goes through the
        % channels and the excess is dumped overboard (dump cooling). Passes the wall, coking,
        % choking and outlet-pressure checks at the predicted heat flux, but NOT with 1.5x of it.
        inputs.cooling = 'regen';
        inputs.regen_walls = 'outer';
        inputs.coolant = 'fuel';
        inputs.coolant_mass_flow_kgs = 0.60;
        inputs.coolant_inlet_temp_K = 290;         % gaseous CH4 at room temperature
        inputs.coolant_inlet_pressure_MPa = 10;          % regulated supply pressure
        inputs.coolant_inlet = 'injector';  % coldest methane meets the hottest spot (fill height)
        inputs.fuel_injection_temp_K = 'coolant';   % heated methane is what gets injected
        inputs.wall_material_chamber = 'GRCop-84';   % outer liner
        inputs.regen_wall_temp_limit_K = 'material';   % GRCop-84: 1000 K
        inputs.wall_thickness_mm = 0.7;         % liner between gas and channels
        inputs.outer.number_of_channels = 300;   % as many narrow channels as fit (min_channel_width_mm)
        inputs.outer.channel_height_mm = 0.7;      % shallow = fast methane
        inputs.outer.rib_width_mm = 0.4;
        inputs.inner.number_of_channels = 400;
        inputs.inner.channel_height_mm = 2.0;
        inputs.inner.rib_width_mm = 0.6;
    case 'EXAMPLE-WATER-FILM'
        % Water in hairpin (U) channels in the outer wall, a hollow water-cooled
        % center body and truncated spike fed by a central tube, and water
        % transpiration/film cooling through the spike liner. All sizes are PLACEHOLDERS.
        inputs.cooling = 'water';
        inputs.spike_truncation_fraction = 0.30;            % flat-topped (truncated) spike
        inputs.nozzle_efficiency = 0.95;            % PLACEHOLDER: truncated spikes lose a few percent
        inputs.jacket.walls = 'outer+center';
        inputs.jacket.outer_path = 'hairpin';
        inputs.jacket.type = 'channels';
        % Sized so every water-cooled wall passes: burnout margin above the 1.5 limit, also with 1.5x
        % the predicted heat flux (gas_heat_transfer_coeff_multiplier = 1.5), no vapor build-up.
        inputs.jacket.material = 'GRCop-84';        % C110 is too soft for this heat flux (thermal stress)
        inputs.jacket.wall_thickness_mm = 1.0;
        inputs.jacket.inlet_pressure_MPa = 5;       % raises the boiling point to ~537 K and the critical heat flux
        inputs.jacket.inlet_edge = 'rounded';
        inputs.jacket.number_of_channels = 60;
        inputs.jacket.channel_height_mm = 0.6;      % shallow = fast water = more burnout margin
        inputs.jacket.rib_width_mm = 0.8;
        inputs.jacket.outer_mass_flow_kgs = 1.5;
        inputs.jacket.inner_mass_flow_kgs = 0.9;
        inputs.jacket.center_wall_thickness_mm = 1.0;
        inputs.jacket.center_flow_area_mm2 = 40;
        inputs.jacket.feed_tube_inner_diameter_mm = 12;
        inputs.film.enable = true;
        inputs.film.mass_flow_kgs = 0.005;           % film adds margin on top of the internal water cooling
    case 'EXAMPLE-REGEN-FILM'
        % The engine's methane cools hairpin channels in the outer wall and a hollow
        % center body + truncated spike (central feed tube), and some methane bleeds
        % through the spike liner as a film; the film methane leaves unburned. On this
        % example engine the fuel flow alone (~0.11 kg/s) overheats in the center-body
        % circuit, so extra methane is run through the channels and dumped overboard;
        % the liners still run slightly over the GRCop-84 limit (a starting point to size
        % the channels from, not a finished design). All sizes are PLACEHOLDERS.
        inputs.cooling = 'regen';
        inputs.spike_truncation_fraction = 0.30;
        inputs.nozzle_efficiency = 0.95;
        inputs.regen_walls = 'outer+center';
        inputs.regen_outer_path = 'hairpin';
        inputs.coolant = 'fuel';
        inputs.coolant_mass_flow_kgs = 0.25;            % [kg/s] more than the fuel flow: the excess is dumped
        inputs.coolant_inlet_temp_K = 290;
        inputs.coolant_inlet_pressure_MPa = 6;
        inputs.coolant_inlet = 'injector';
        inputs.fuel_injection_temp_K = 'coolant';
        inputs.wall_material_chamber = 'GRCop-84';
        inputs.wall_material_inner = 'GRCop-84';
        inputs.wall_material_nozzle = 'GRCop-84';
        inputs.regen_wall_temp_limit_K = 'material';
        inputs.wall_thickness_mm = 0.7;
        inputs.outer.number_of_channels = 400;
        inputs.outer.channel_height_mm = 2.0;
        inputs.outer.rib_width_mm = 0.6;
        inputs.inner.number_of_channels = 300;
        inputs.inner.channel_height_mm = 1.0;
        inputs.inner.rib_width_mm = 0.6;
        inputs.inner_flow_fraction = 'auto';
        inputs.film.enable = true;
        inputs.film.mass_flow_kgs = 0.01;
    case 'UAH-RDRE'
        % University of Alabama in Huntsville water-cooled calorimeter RDRE, straight center body
        % (M. Maybee thesis, NTRS 20250002850; SciTech paper, NTRS 20240015056). Used by
        % run_validation.m to compare the chamber heat flux with measurements. Not tuned: every
        % heat-transfer input keeps its default.
        inputs.outer_diameter_mm = 76.8;
        inputs.annulus_gap_mm = 6.65;               % 63.5 mm straight center body
        inputs.chamber_length_mm = 76.8;            % diameter/length = 1
        inputs.ox_fuel_ratio = 3.989/1.1;           % phi = 1.1
        inputs.total_mass_flow_kgs = 242.9*pi/4*(0.0768^2 - 0.0635^2);  % 242.9 kg/m2s case; tests span 103-314
        inputs.number_of_waves = 3;                 % +3/-3 counter-rotating at this flow (the model only has co-rotating waves)
        inputs.wall_material_chamber = 'GRCop-84';  % hardware is GRCop-42 (not in wallMaterial.m)
        inputs.outer_wall_thickness_mm = 12.7;      % heat-sink version of the outer body
    otherwise
        error('rdeInputs: unknown preset "%s" (example, example-regen, example-water-film, example-regen-film, RL10-class or UAH-RDRE).', preset);
end

%% ================================================================ overrides
if mod(numel(varargin), 2) ~= 0
    error('rdeInputs: overrides must be name/value pairs.');
end
for index = 1:2:numel(varargin)
    input_name = varargin{index};
    name_parts = strsplit(input_name, '.');
    if ~isfield(inputs, name_parts{1}) || (numel(name_parts) > 1 && ~isfield(inputs.(name_parts{1}), name_parts{2}))
        error('rdeInputs: unknown input "%s". Check the spelling against rdeInputs.m.', input_name);
    end
    inputs = setfield(inputs, name_parts{:}, varargin{index+1}); %#ok<SFLD>
end
end
