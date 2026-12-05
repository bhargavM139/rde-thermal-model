function varargout = refpropm(prop_req, spec1, value1, spec2, value2, substance)
% REFPROPM  Stand-in for NIST REFPROP's MATLAB interface (single fluids).
%
%   [a,b,...] = refpropm(prop_req, 'T', T, 'P', P, 'hydrogen.fld')
%
% Fluids: 'hydrogen' (normal H2), 'methane', 'water'  (substance name may
%         include .fld, e.g. 'methane.fld')
% Inputs: T [K] and P [kPa] (either order), scalars or equal-size arrays
% prop_req: one character per requested output (REFPROP letters):
%   'T' temperature [K]          'P' pressure [kPa]
%   'D' density [kg/m^3]         'H' enthalpy [J/kg]      'S' entropy [J/(kg K)]
%   'C' cp [J/(kg K)]            'O' cv [J/(kg K)]        'K' cp/cv [-]
%   'V' viscosity [Pa s]         'L' thermal conductivity [W/(m K)]
%   '^' Prandtl number [-]       'A' speed of sound [m/s]
%
% Values come from <fluid>_props_table.mat generated with CoolProp by
% support/gen_tables.py (CoolProp uses the same reference equations of state
% as REFPROP). Interpolation is linear in T and log(P); P range 10 kPa-30 MPa.
% To use the real REFPROP, take this file off the path and install NIST's refpropm.m.

persistent TAB
if isempty(TAB), TAB = containers.Map(); end

s = lower(substance);
if contains(s, 'hydrogen') || contains(s, 'parahyd'), fl = 'H2';
elseif contains(s, 'methane'),                         fl = 'CH4';
elseif contains(s, 'water'),                           fl = 'H2O';
else, error('refpropm stand-in: fluid %s not tabulated (hydrogen, methane, water).', substance);
end
if ~isKey(TAB, fl)
    S = load(fullfile(fileparts(mfilename('fullpath')), [fl '_props_table.mat']));
    Tg = S.T_K(:); lPg = log(S.P_kPa(:));
    names = {'D','C','O','V','L','H','S','A'};
    F = struct();
    for n = 1:numel(names)
        Z = fillmissing(S.(['prop_' names{n}]), 'nearest', 1);
        F.(names{n}) = griddedInterpolant({Tg, lPg}, Z, 'linear', 'nearest');
    end
    F.Tlim = [Tg(1) Tg(end)]; F.Plim = exp([lPg(1) lPg(end)]);
    TAB(fl) = F;
end
F = TAB(fl);

if upper(spec1) == 'T' && upper(spec2) == 'P'
    T = value1; P = value2;
elseif upper(spec1) == 'P' && upper(spec2) == 'T'
    T = value2; P = value1;
else
    error('refpropm stand-in: inputs must be the pair ''T'',''P''.');
end
if isscalar(T) && ~isscalar(P), T = T*ones(size(P)); end
if isscalar(P) && ~isscalar(T), P = P*ones(size(T)); end
if any(T(:) < F.Tlim(1) | T(:) > F.Tlim(2)) || any(P(:) < F.Plim(1) | P(:) > F.Plim(2))
    warning('refpropm:range', ['refpropm stand-in (%s): T = %.4g-%.4g K or P = %.4g-%.4g kPa outside table ' ...
        '(%.1f-%.0f K, %.0f-%.0f kPa); clamping.'], fl, min(T(:)), max(T(:)), min(P(:)), max(P(:)), ...
        F.Tlim(1), F.Tlim(2), F.Plim(1), F.Plim(2));
end
Tq = min(max(T, F.Tlim(1)), F.Tlim(2));
lPq = log(min(max(P, F.Plim(1)), F.Plim(2)));

varargout = cell(1, max(1, numel(prop_req)));
for n = 1:numel(prop_req)
    c = prop_req(n);
    switch c
        case 'T', v = T;
        case 'P', v = P;
        case {'D','C','O','V','L','H','S','A'}, v = F.(c)(Tq, lPq);
        case 'K', v = F.C(Tq, lPq)./F.O(Tq, lPq);
        case '^', v = F.V(Tq, lPq).*F.C(Tq, lPq)./F.L(Tq, lPq);
        otherwise, error('refpropm stand-in: property ''%s'' not available.', c);
    end
    varargout{n} = v;
end
end
