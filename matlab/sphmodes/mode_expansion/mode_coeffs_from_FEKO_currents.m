function [res, C] = mode_coeffs_from_FEKO_currents(outfile, lmax, varargin)
%MODE_COEFFS_FROM_FEKO_CURRENTS  Spherical-mode coefficients b^(TM), b^(TE) from
%   the surface currents a FEKO currents request printed into a .out file.
%
%   [res, C] = mode_coeffs_from_FEKO_currents(outfile, lmax)
%   [res, C] = mode_coeffs_from_FEKO_currents(outfile, lmax, 'Quadrature', nq)
%
%   Reads the mesh and current tables (ReadFEKOout_currents) and, for every
%   solution (each electric-current table, with the magnetic-current table of
%   the same solution if FEKO printed one), evaluates the reciprocity integral
%   of the "Spherical-Waveguide Modes" document over the triangles
%   (compute_mode_coeffs_currents).
%
%   'Quadrature', nq : how the current is integrated over each triangle.
%       7 (default) or 3: the MoM current as the continuous RWG expansion,
%          J(r) = Jc - (j omega sigma/2)(r - rc) on each triangle (Jc and the
%          surface charge sigma as printed by FEKO; see rwg_current_quadrature),
%          sampled with a 7-point (degree 5) or 3-point (degree 2) rule.
%       1: the printed centroid value times the triangle area (J constant per
%          triangle). Used automatically, with a warning, if FEKO printed no
%          charge table for a solution.
%
%   lmax : highest mode order, chosen by the user (required). Every TM and TE
%          coefficient with l = 1..lmax, m = -l..l is computed for every solution
%          (same lmax at every frequency). compute_mode_coeffs_currents warns if
%          lmax < kR, R = radius of the smallest origin-centred sphere enclosing the mesh.
%
%   res(k) : .freq, .configuration, .excitation, .source, .theta_inc, .phi_inc,
%            .request, .line (of the electric table),
%            .k_prop, .E0  plane wave: propagation unit vector and complex field
%                   vector (V/m) after FEKO's source rotation (NaN otherwise),
%            .bTM, .bTE (L x M, NaN where |m| > l), .lval, .mval, .lmax, .kR,
%            .quadrature  points per triangle actually used,
%            .Prad  radiated (or, for a plane-wave excitation, scattered) power
%                   1/2 SUM |b|^2 in W, for FEKO's peak-value phasors
%   C      : the struct returned by ReadFEKOout_currents
%
%   The expansion centre is FEKO's coordinate origin.
%
%   Infinite ground plane (C.ground): the image currents are added, so b is the
%   expansion of the antenna and its image over the whole sphere; the field is
%   physical only above the ground (as MATLAB_EFIE treats a ground plane). PEC:
%   image of Je is -Rz Je, of Jm is +Rz Jm; PMC the opposite (Rz = diag(1,1,-1)
%   about the plane z = z_g). For z_g = 0 the image is applied through the modes'
%   parity (compute_mode_coeffs_currents' sym option), else the image currents are
%   generated. res(k).Prad is then the antenna-plus-image power (twice the power
%   radiated into the half space). 'GroundImages', false leaves the image out.
%
%   Accuracy: FEKO prints the currents to about 5-6 significant digits, so
%   coefficients below roughly 1e-6 of the largest one (e.g. modes that
%   vanish by symmetry) are set by print precision and mesh asymmetry and
%   should not be interpreted, whichever quadrature is used. The RWG
%   quadrature changes the resolvable coefficients only at second order
%   (about 1e-5 relative on a fine mesh).

assert(nargin >= 2 && ~isempty(lmax), 'Give lmax, the highest mode order l: mode_coeffs_from_FEKO_currents(outfile, lmax).');
ip = inputParser;
ip.addParameter('Quadrature', 7, @(x) isscalar(x) && ismember(x, [1 3 7]));
ip.addParameter('GroundImages', true, @(x) islogical(x) && isscalar(x));
ip.parse(varargin{:});
nq = ip.Results.Quadrature;
C = ReadFEKOout_currents(outfile);
gnd = []; if ip.Results.GroundImages, gnd = C.ground; end
sym = [];
if ~isempty(gnd)
    sgE = -1; if gnd.type == "PMC", sgE = 1; end           % electric image sign
    Rz = diag([1 1 -1]);
    if abs(gnd.z) < 1e-12, sym = struct('R', cat(3, eye(3), Rz), 'sigma', [1 sgE]); end
end
T = C.tables;
iE = find([T.kind] == "electric");
iM = find([T.kind] == "magnetic");
res = repmat(struct('freq', NaN, 'configuration', "", 'excitation', "", 'source', "", ...
    'theta_inc', NaN, 'phi_inc', NaN, 'request', "", 'line', NaN, 'k_prop', nan(1,3), 'E0', nan(1,3), ...
    'bTM', [], 'bTE', [], 'lval', [], 'mval', [], 'lmax', NaN, 'kR', NaN, 'quadrature', NaN, 'Prad', NaN), numel(iE), 1);
warned = false;
for n = 1:numel(iE)
    e = T(iE(n));
    nextE = inf; if n < numel(iE), nextE = T(iE(n+1)).line; end
    m = [];
    j = iM([T(iM).line] > e.line & [T(iM).line] < nextE);
    if ~isempty(j)
        m = T(j(1));
        assert(isequal(m.index, e.index), 'Magnetic and electric current tables cover different triangles.');
    end
    nqk = nq;
    if nqk > 1 && (isempty(e.sigma) || (~isempty(m) && isempty(m.sigma)))
        nqk = 1;
        if ~warned
            warning('mode_coeffs_from_FEKO_currents:nocharge', ...
                'No surface-charge table printed with the currents: using the centroid value x area.');
            warned = true;
        end
    end
    if nqk == 1
        pos = e.pos; w = e.area; Je = e.J; Jm = []; if ~isempty(m), Jm = m.J; end
    else
        [pos, w, Je] = rwg_current_quadrature(e.vertices, e.J, e.sigma, e.freq, nqk);
        Jm = []; if ~isempty(m), [~, ~, Jm] = rwg_current_quadrature(m.vertices, m.J, m.sigma, m.freq, nqk); end
    end
    if ~isempty(gnd) && isempty(sym)                       % plane off the origin: explicit image
        zg = gnd.z;  pi_ = pos*Rz;  pi_(:,3) = pi_(:,3) + 2*zg;
        Jei = sgE*Je*Rz;  Jmi = []; if ~isempty(Jm), Jmi = -sgE*Jm*Rz; end
        pos = [pos; pi_]; w = [w; w]; Je = [Je; Jei]; if ~isempty(Jm), Jm = [Jm; Jmi]; end
    end
    [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, e.freq, lmax, sym);
    res(n) = struct('freq', e.freq, 'configuration', e.configuration, 'excitation', e.excitation, ...
        'source', e.source, 'theta_inc', e.theta_inc, 'phi_inc', e.phi_inc, 'request', e.request, ...
        'line', e.line, 'k_prop', e.k_prop_rot, 'E0', e.E0_rot, 'bTM', bTM, 'bTE', bTE, 'lval', info.lval, 'mval', info.mval, ...
        'lmax', info.lmax, 'kR', info.kR, 'quadrature', nqk, 'Prad', info.Prad);
end
end
