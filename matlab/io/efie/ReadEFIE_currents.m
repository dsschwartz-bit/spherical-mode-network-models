function C = ReadEFIE_currents(ant, f, opts)
%READEFIE_CURRENTS  Currents of the MATLAB_EFIE frequency-domain MoM, as current moments.
%
%   C = ReadEFIE_currents(ant, f)
%   C = ReadEFIE_currents(ant, f, 'EFIERoot', folder, 'FeedPort', p, 'Images', mode)
%
%   Solves the frequency-domain MoM of a MATLAB_EFIE design (antenna_design:
%   wires, RWG sheets, junctions, loads, symmetry and ground planes) on its
%   own mesh with fd_currents, one solution per port (1 V at that port, the
%   other ports shorted, as antenna_spherical_modes), and returns its currents
%   as point current moments
%       wire : 8-point Gauss rule along each segment, moment w_q I(r_q) d_hat
%              (I linear along the segment, as far_field_phasor)
%       sheet: the RWG currents' moments J dA at the sheet quadrature points
%              (sheet_setup's rad_P, M_rad; sheet_moments)
%   in SI units, ready for compute_mode_coeffs_currents with unit weights:
%       [bTM, bTE] = compute_mode_coeffs_currents(C.pos, ones(N,1), C.moment(:,:,p,i), [], C.freq(i), lmax, C.sym)
%
%   ant : MATLAB_EFIE design struct (antenna_design)
%   f   : (1 x nf) frequencies in 1/ant.time_unit (e.g. GHz for TimeUnit "ns"), > 0
%   'EFIERoot' : MATLAB_EFIE folder; its simulink/setup_antenna_tools.m is run
%                (default: the toolkit must already be on the path)
%   'FeedPort' : port named "Feed" (default 1); the others are "load1", ...
%   'Images'   : "symmetry" (default): the moments of the solved part of the mesh
%                only, with its symmetry/ground planes in C.sym, for
%                compute_mode_coeffs_currents' symmetry option (1/G of the points,
%                forbidden modes exactly zero); "explicit": the images' moments are
%                generated and C.sym is empty. Both give the whole structure's modes.
%   'Currents' : the MoM solution already at hand, n_unk x P x nf (A per port volt, the
%                design's unknowns, as fd_currents(...)/eta0 and C.J return it): no new solve.
%                MATLAB_EFIE's antenna_spherical_modes saves it (sm.currents.J).
%
%   Output struct C:
%     .freq    (1 x nf) frequencies in Hz
%     .k       (1 x nf) wavenumbers in rad/m
%     .port_names (1 x P)
%     .pos     (N x 3) moment positions in m (origin = the design's origin)
%     .moment  (N x 3 x P x nf) current moments in A m, per volt at each port
%     .J       (n_unk x P x nf) the MoM solution on the design's unknowns (A per port volt),
%              for 'Currents' in a later call
%     .kind    (N x 1) "wire" or "sheet"
%     .a       radius (m) of the origin-centred sphere through the farthest point
%     .n_images number of copies of the solved structure (symmetry images)
%     .port_points (n x 3) every point of every port in m (wire ports: the port
%              node; sheet edge ports: both ends of the port edge), for the
%              light-speed mode-port delay (light_speed_mode_delay)
%     .Y       (P x P x nf) port admittance matrix (S, the whole structure's terminals:
%              a port with its mirror copies counted once, as antenna_spherical_modes)
%     .power_div  the toolkit's power divisor: 2 over a ground plane (the
%              physical half radiates half of the antenna-plus-image power), else 1
%     .sym     struct('R', 3x3xG reflections, 'sigma', 1xG current signs) with
%              Images "symmetry" and a symmetric design, else []
%
%   A physical (infinite) ground plane enters as image currents, as MATLAB_EFIE
%   treats it: the coefficients are the expansion of the antenna and its image
%   over the whole sphere, and the field is physical only above the ground
%   (antenna_spherical_modes' convention). The physical radiated power is
%   1/2 SUM |b|^2 / power_div.
%
%   See also mode_coeffs_from_EFIE_currents, compute_mode_coeffs_currents.

arguments
    ant (1,1) struct
    f (1,:) double {mustBePositive}
    opts.EFIERoot (1,1) string = ""
    opts.FeedPort (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.Images (1,1) string {mustBeMember(opts.Images, ["symmetry", "explicit"])} = "symmetry"
    opts.Currents double = []
end
if strlength(opts.EFIERoot) > 0
    evalc('run(fullfile(opts.EFIERoot, "simulink", "setup_antenna_tools.m"))');
end
assert(exist('antenna_modes', 'file') == 2 && exist('fd_currents', 'file') == 2, ...
    'ReadEFIE_currents:path', ['The MATLAB_EFIE toolkit is not on the path: give ''EFIERoot'' ' ...
    '(the MATLAB_EFIE folder) or run its simulink/setup_antenna_tools.m.']);

eta0 = 376.73;  c0 = 299792458;                 % MATLAB_EFIE's eta0
Lu = ant.length_unit;                            % m per length unit
k_lu = 2*pi*f/ant.time_unit*Lu/c0;               % rad per length unit
nf = numel(f);

% the design's system and ports (antenna_spherical_modes' setup)
[cm, pv, info] = antenna_modes(ant, k_lu(end), Track=false);
w = cm.wire;  sym = w.sym;  B = full(pv.B);  P = size(B, 2);  pf = pv.port_factor(:);
if opts.FeedPort > P, error('ReadEFIE_currents:feed', 'FeedPort = %d, but the design has %d port(s).', opts.FeedPort, P); end
if isempty(opts.Currents)
    Jn = fd_currents(info, k_lu, B./pf.')/eta0;  % n_unk x P x nf: currents (A) per port volt
else
    Jn = opts.Currents;
    assert(size(Jn, 2) == P && size(Jn, 3) == nf, 'ReadEFIE_currents:currents', ...
        'Currents must be n_unk x %d x %d (ports x frequencies), as fd_currents returns them.', P, nf);
end
kappa = sym.n_images/sym.power_div;               % terminals with their copies
Y = zeros(P, P, nf);
for i = 1:nf
    Yi = (kappa./pf).*(B.'*Jn(:, :, i));  Y(:, :, i) = (Yi + Yi.')/2;    % reciprocity
end

% wire and its images as 8-point Gauss moments along each segment (modal_far_field)
nodes = sym.nodes;  n_node = size(nodes, 1);  G = sym.n_images;
use_sym = opts.Images == "symmetry" && G > 1;
if use_sym
    assert(norm(sym.R(:,:,1) - eye(3)) == 0 && sym.sigma(1) == 1, ...
        'ReadEFIE_currents: expected image 1 to be the solved part itself.');
    Gm = 1;                                       % moments of the solved part only
else
    Gm = G;
end
all_nodes = zeros(0, 3);  all_from = [];  all_to = [];
for g = 1:Gm
    off = size(all_nodes, 1);
    all_nodes = [all_nodes; nodes*sym.R(:,:,g)];                                      %#ok<AGROW>
    all_from = [all_from; w.seg_from(:) + off];  all_to = [all_to; w.seg_to(:) + off];  %#ok<AGROW>
end
[xg, wg] = gauss_legendre(8);  xi = (xg(:) + 1)/2;  w_xi = wg(:)/2;  nq = numel(xi);
ns = numel(all_from);
seg_vec = all_nodes(all_to, :) - all_nodes(all_from, :);
q_seg = repelem((1:ns)', nq);  q_xi = repmat(xi, ns, 1);
r_w = all_nodes(all_from(q_seg), :) + q_xi.*seg_vec(q_seg, :);
Lq = sparse([1:ns*nq, 1:ns*nq], [all_from(q_seg); all_to(q_seg)], [1 - q_xi; q_xi], ns*nq, Gm*n_node);
d_w = repmat(w_xi, ns, 1).*seg_vec(q_seg, :);      % w_q times the segment vector

% sheets and their images: moments J dA at the quadrature points
SB = [];  if isfield(info, 'SB'), SB = info.SB; end
sheet_P = zeros(0, 3);  sheet_J = @(X) zeros(0, size(X, 2));
if ~isempty(SB)
    if use_sym
        sheet_P = SB.rad_P;  sheet_J = @(X) SB.M_rad*X;     % x, y, z blocks of the solved sheets
    else
        [sheet_P, sheet_J] = sheet_moments(SB, sym);
    end
end
n_sq = size(sheet_P, 1);  n_wq = size(r_w, 1);

mom = zeros(n_wq + n_sq, 3, P, nf);
live = w.node_unk > 0;
for i = 1:nf
    X = Jn(:, :, i);
    I_node = zeros(n_node, P);  I_node(live, :) = X(w.node_unk(live), :);
    I_q = Lq*(repmat(I_node, Gm, 1).*kron(reshape(sym.sigma(1:Gm), [], 1), ones(n_node, 1)));
    Js = sheet_J(X);
    for c = 1:3
        mom(:, c, :, i) = reshape([d_w(:, c).*I_q; Js((c-1)*n_sq + (1:n_sq), :)], [], 1, P);
    end
end

names = strings(1, P);  names(opts.FeedPort) = "Feed";
names(setdiff(1:P, opts.FeedPort)) = "load" + (1:P-1);
pos = [r_w; sheet_P]*Lu;
pp = zeros(0, 3);
if isfield(ant, 'port_nodes') && ~isempty(ant.port_nodes), pp = ant.nodes(ant.port_nodes, :); end
if isfield(ant, 'sheet_ports') && ~isempty(ant.sheet_ports)
    sp = ant.sheet_ports; if ~iscell(sp), sp = {sp}; end
    for q = 1:numel(sp), pp = [pp; sp{q}]; end %#ok<AGROW>
end
pp = pp*Lu;
C = struct('freq', f/ant.time_unit, 'k', k_lu/Lu, 'port_names', names, 'pos', pos, 'J', Jn, ...
    'moment', mom*Lu, 'kind', [repmat("wire", n_wq, 1); repmat("sheet", n_sq, 1)], ...
    'a', max([0; vecnorm(pos, 2, 2)]), 'n_images', G, 'power_div', sym.power_div, 'Y', Y, 'port_points', pp, 'sym', []);
if use_sym, C.sym = struct('R', sym.R, 'sigma', reshape(sym.sigma, 1, [])); end
end
