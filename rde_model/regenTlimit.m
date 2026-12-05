function temp_limit = regenTlimit(inputs, circuit_index)
% REGENTLIMIT  Gas-side wall limit [K] for regen circuit k (1 = outer, 2 = inner).
%   inputs.regen_wall_temp_limit_K: 'same' (= wall_temp_limit_K), 'material' (the liner
%   material's own limit, e.g. 1000 K for GRCop-84) or a number.
setting = inputs.regen_wall_temp_limit_K;
if ischar(setting) || isstring(setting)
    if strcmpi(setting, 'same'), setting = inputs.wall_temp_limit_K; end
end
if ischar(setting) || isstring(setting)                      % 'material'
    if circuit_index == 1, material = inputs.wall_material_chamber; else, material = inputs.wall_material_inner; end
    temp_limit = wallMaterial(material).temp_limit;
else
    temp_limit = setting;
end
end
