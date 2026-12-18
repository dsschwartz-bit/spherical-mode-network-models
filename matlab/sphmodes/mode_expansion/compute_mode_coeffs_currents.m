function [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, freq, lmax, sym)
%COMPUTE_MODE_COEFFS_CURRENTS  Outgoing spherical-mode coefficients from source
%   currents, by the reciprocity integral of "Spherical-Waveguide Modes"
%   (modal_expansion_in_terms_of_currents):
%
%     b_lm^(TM) = (-1)^(l+1) INT [ sqrt(eta0) Je . Lambda_lm^(0) + (1/sqrt(eta0)) Jm . Gamma_lm^(0) ]
%     b_lm^(TE) = (-1)^(l+1) INT [ (1/sqrt(eta0)) Jm . Lambda_lm^(0) - sqrt(eta0) Je . Gamma_lm^(0) ]
%
%   with the standing-wave functions Lambda^(0), Gamma^(0) (Spherical_Mode_Field_Longitudinal /
%   Spherical_Mode_Field_Transverse with prop_dir "0", divided by r). The radiated field
%   outside the sources is then
%     E = sqrt(eta0) SUM [ b^(TM) Lambda^(+) + b^(TE) Gamma^(+) ],
%     H = (1/sqrt(eta0)) SUM [ b^(TE) Lambda^(+) - b^(TM) Gamma^(+) ],
%   i.e. b is the same psiTM/psiTE coefficient the field-based methods give.
%
%   [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, freq, lmax)
%   [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, freq, lmax, sym)
%
%   The integral is evaluated as a quadrature sum over sample points:
%     pos  : (N x 3) Cartesian sample positions in m (origin = expansion centre)
%     w    : (N x 1) quadrature weights. For surface currents (A/m, V/m) these are
%            the patch areas in m^2 (the volume integral becomes a surface
%            integral); for line currents (A) segment lengths in m; for volume
%            currents (A/m^2) cell volumes in m^3.
%     Je   : (N x 3) complex electric current density, Cartesian components;
%            (N x 3 x Q) for Q sources at once (e.g. one per port): the mode functions
%            are evaluated once for all of them
%     Jm   : (N x 3 [x Q]) complex magnetic current density, or [] for none
%     freq : frequency in Hz (scalar)
%     lmax : highest mode order, chosen by the user (required). Every TM and TE
%            coefficient with l = 1..lmax, m = -l..l is computed. A warning is
%            given if lmax < kR (R = max |pos|): modes above lmax then still
%            carry part of the radiated power.
%
%     sym  : (optional) symmetry planes: the currents given are those of the solved
%            part only, and the whole structure is the solved part and its images.
%            struct with .R (3 x 3 x G, the reflections, image g at R_g r; R_1 = I)
%            and .sigma (1 x G, sign of the electric current of image g, which is
%            sigma_g R_g Je(R_g r); the magnetic current's sign is sigma_g det(R_g),
%            a pseudo-vector). Each mode is even or odd under each reflection, so
%              b = SUM_g sigma_g p_g(l,m) * (integral over the solved part),
%            p_g = +-1 the mode function's parity: the integral runs over 1/G of the
%            points and the modes the symmetry forbids are exactly zero.
%            An infinite ground plane is one such image.
%            Resulting selection rules (electric wall = PEC plane, image -R Je;
%            magnetic wall = PMC plane, image +R Je; m > 0 cosine, m < 0 sine type):
%              xy plane (z -> -z): electric wall keeps TM with l+m odd, TE with l+m even
%                                  (for m = 0: TM odd l, TE even l); magnetic wall the reverse
%              xz plane (y -> -y): electric wall keeps TM with m < 0, TE with m >= 0; magnetic the reverse
%              yz plane (x -> -x): electric wall keeps TM with m > 0 odd or m < 0 even (m ~= 0),
%                                  TE the others; magnetic wall the reverse
%            The parity is computed, not tabulated, so any combination of planes works.
%
%   bTM, bTE : (L x M [x Q]) with lval = (1:lmax).', mval = -lmax:lmax, NaN where |m| > l
%              (the same layout as psiTM/psiTE elsewhere in this toolbox).
%   info     : .lval, .mval, .k, .R (max |pos|), .kR, .lmax,
%              .Prad = 1/2 SUM(|bTM|^2 + |bTE|^2)  (radiated power, W, for peak-value phasors; 1 x Q)
%
%   One-point (centroid) quadrature on each patch is exact for the RWG current
%   on a flat triangle times a constant; its error grows with (k h)^2 and with l,
%   where h is the patch size.
%
%   The mode functions are built for every (l, m) at once: the normalised Legendre
%   functions (and P/sin(theta), so the poles need no special case) by one recursion
%   over l and m, the Riccati-Bessel functions once per l, and the integrals as
%   matrix products over blocks of points. Modes a symmetry forbids are not evaluated.

c0 = 299792458; mu0 = 4*pi*1e-7; eps0 = 1/(mu0*c0^2); eta0 = sqrt(mu0/eps0);
w = w(:);
N = size(pos, 1);
assert(size(pos,2) == 3 && numel(w) == N && size(Je,1) == N && size(Je,2) == 3, ...
    'pos, w and Je must be N x 3, N x 1, N x 3 (x Q)');
Q = size(Je, 3);
hasJm = ~isempty(Jm);
if hasJm, assert(size(Jm,1) == N && size(Jm,2) == 3 && size(Jm,3) == Q, 'Jm must be the size of Je, or []'); end

k = 2*pi*freq/c0;
x = pos(:,1); y = pos(:,2); z = pos(:,3);
r = sqrt(x.^2 + y.^2 + z.^2);
R = max(r);
assert(nargin >= 6 && isscalar(lmax) && lmax >= 1 && lmax == round(lmax), ...
    'lmax (the highest mode order l) must be given as a positive integer.');
if lmax < k*R
    warning('compute_mode_coeffs_currents:lmax', ...
        'lmax = %d is below kR = %.2f at %.4g Hz: modes with l > lmax still radiate.', lmax, k*R, freq);
end
r = max(r, 1e-9*max(R, eps));                 % a point exactly at the origin: Lambda^(0)/r stays finite
th = acos(max(-1, min(1, z./r)));
ph = mod(atan2(y, x), 2*pi);

if nargin < 7 || isempty(sym)
    G = 1; Rg = eye(3); sig = 1;
else
    Rg = sym.R; sig = sym.sigma(:).'; G = size(Rg, 3);
    assert(numel(sig) == G, 'sym.sigma must have one sign per image (sym.R(:,:,g)).');
    for g = 1:G
        assert(norm(Rg(:,:,g)*Rg(:,:,g) - eye(3)) < 1e-12 && norm(Rg(:,:,g) - Rg(:,:,g).') < 1e-12, ...
            'sym.R(:,:,%d) must be a reflection (or a product of reflections in perpendicular planes).', g);
    end
end
sigm = sig .* arrayfun(@(g) round(det(Rg(:,:,g))), 1:G);    % magnetic current: pseudo-vector

% every mode l = 1..lmax, m = -l..l (l-major); images: weight of the solved part's integral
[ml, mm] = local_modes(lmax);  nm = numel(ml);
if G == 1
    cLe = ones(1, nm); cGe = cLe; cLm = cLe; cGm = cLe;
else
    [pL, pG] = local_parity(lmax, Rg);                      % G x nm
    cLe = sig*pL; cGe = sig*pG; cLm = sigm*pL; cGm = sigm*pG;
end
needL = cLe ~= 0 | (hasJm & cLm ~= 0);  needG = cGe ~= 0 | (hasJm & cGm ~= 0);
use = needL | needG;  nu = nnz(use);

% spherical components of the currents times w/r: N x Q each
wr = w./r;
[eJr, eJt, eJp] = local_sph(Je, th, ph, wr);
if hasJm, [mJr, mJt, mJp] = local_sph(Jm, th, ph, wr); end

% INT J . Lambda^(0) and INT J . Gamma^(0), the electric and magnetic currents together
Jr = eJr; Jt = eJt; Jp = eJp;
if hasJm, Jr = [Jr, mJr]; Jt = [Jt, mJt]; Jp = [Jp, mJp]; end
SL = zeros(size(Jr, 2), nu); SG = SL;
blk = max(1, floor(2e6/(lmax + 1)^2));                     % points per block: bounds the memory
for i0 = 1:blk:N
    ii = i0:min(N, i0 + blk - 1);
    [dL, dG] = local_project(lmax, th(ii), ph(ii), k*r(ii), use, Jr(ii,:), Jt(ii,:), Jp(ii,:));
    SL = SL + dL;  SG = SG + dG;
end
eL = SL(1:Q, :); eG = SG(1:Q, :); mL = zeros(Q, nu); mG = mL;
if hasJm, mL = SL(Q+1:end, :); mG = SG(Q+1:end, :); end
sgn = (-1).^(ml(use) + 1);
tm = sgn .* ( sqrt(eta0)*cLe(use).*eL + cGm(use).*mG/sqrt(eta0) );    % Q x nu
te = sgn .* ( cLm(use).*mL/sqrt(eta0) - sqrt(eta0)*cGe(use).*eG );

lval = (1:lmax).'; mval = -lmax:lmax; L = numel(lval); M = numel(mval);
idx = sub2ind([L M], ml, mm + lmax + 1);
bTM = nan(L*M, Q); bTE = bTM;
bTM(idx, :) = 0; bTE(idx, :) = 0;                            % forbidden by the symmetry: exactly 0
bTM(idx(use), :) = tm.'; bTE(idx(use), :) = te.';
bTM = reshape(bTM, L, M, Q); bTE = reshape(bTE, L, M, Q);
info = struct('lval', lval, 'mval', mval, 'k', k, 'R', R, 'kR', k*R, 'lmax', lmax, 'n_images', G, ...
    'Prad', 0.5*reshape(sum(abs(bTM).^2 + abs(bTE).^2, [1 2], 'omitnan'), 1, Q));
end

function [ml, mm] = local_modes(lmax)
% (l, m) of every mode, l-major, m = -l..l
ml = repelem(1:lmax, 2*(1:lmax) + 1);
mm = cell2mat(arrayfun(@(l) -l:l, 1:lmax, 'UniformOutput', false));
end

function [SL, SG] = local_project(lmax, th, ph, kr, use, Jr, Jt, Jp)
% SUM over the points of J . (r*Lambda^(0)_lm) and J . (r*Gamma^(0)_lm), J = (Jr, Jt, Jp) (n x S, already
% times w/r), for the modes use: S x nnz(use). The radial factors depend on l only and the angular
% functions are real, so each l is three real-matrix products and no field array is formed.
th = th(:); ph = ph(:); kr = kr(:); n = numel(th);
[P, Ps, jh, djh] = local_basis(lmax, th, kr);
nu = nnz(use); SL = zeros(size(Jr, 2), nu); SG = SL;
col = 0; first = 0;
for l = 1:lmax
    m = -l:l; sel = use(first + (1:2*l+1)); first = first + 2*l + 1;
    if ~any(sel), continue, end
    m = m(sel); q = col + (1:numel(m)); col = q(end);
    [Y, gth, gph] = local_angular(l, m, P, Ps, ph, n);
    jl1 = 1j^(l+1); Rl = jh(:, l+1)/jl1; dRl = djh(:, l+1)/jl1;
    a = l*(l+1)./(1j*kr).*Rl; c = dRl/1j;                   % r*Lambda = (a Y, c grad_th Y, c grad_ph Y)
    SL(:, q) = (Jr.*a).'*Y + (Jt.*c).'*gth + (Jp.*c).'*gph;
    SG(:, q) = (Jp.*Rl).'*gth - (Jt.*Rl).'*gph;            % r*Gamma = (-R grad_ph Y, R grad_th Y)
end
end

function [Y, gth, gph] = local_angular(l, m, P, Ps, ph, n)
% Ybar_lm, and the angular gradient of Y_lm over sqrt(l(l+1)) (gradYlm), for the orders m: n x numel(m), real
am = abs(m);
Pl = reshape(P(:, l+1, am+1), n, []); Psl = reshape(Ps(:, l+1, am+1), n, []);
dPl = zeros(n, numel(m));                                    % dPbar/dtheta
for i = 1:numel(m)
    if am(i) == 0
        dPl(:, i) = -sqrt(l*(l+1))*P(:, l+1, 2);
    else
        a = am(i);
        dPl(:, i) = (sqrt((l+a)*(l-a+1))*P(:, l+1, a) - sqrt((l-a)*(l+a+1))*P(:, l+1, a+2))/2;
    end
end
ca = cos(am.*ph); sa = sin(am.*ph);
Phi = (ca.*(m > 0) + sa.*(m < 0))/sqrt(pi) + (m == 0)/sqrt(2*pi);
dPhi = (-am.*sa.*(m > 0) + am.*ca.*(m < 0))/sqrt(pi);       % dPhi/dphi
nl = sqrt(l*(l+1));
Y = Pl.*Phi/nl; gth = dPl.*Phi/nl; gph = Psl.*dPhi/nl;
end

function [Fr, Ft, Fp, Gt, Gp] = local_fields(lmax, th, ph, kr, use)
% r*Lambda^(0)_lm (r, theta, phi components) and r*Gamma^(0)_lm (theta, phi) at the points,
% for the modes use (logical over local_modes' order): n x nnz(use) each. The same functions as
% Spherical_Mode_Field_Longitudinal / _Transverse with prop_dir "0".
th = th(:); ph = ph(:); kr = kr(:); n = numel(th);
[P, Ps, jh, djh] = local_basis(lmax, th, kr);
nu = nnz(use); Fr = zeros(n, nu); Ft = Fr; Fp = Fr; Gt = Fr; Gp = Fr;
col = 0; first = 0;
for l = 1:lmax
    m = -l:l; sel = use(first + (1:2*l+1)); first = first + 2*l + 1;
    if ~any(sel), continue, end
    m = m(sel); q = col + (1:numel(m)); col = q(end);
    [Y, gth, gph] = local_angular(l, m, P, Ps, ph, n);
    jl1 = 1j^(l+1); Rl = jh(:, l+1)/jl1; dRl = djh(:, l+1)/jl1;
    Fr(:, q) = (l*(l+1)./(1j*kr).*Rl).*Y;
    Ft(:, q) = (dRl/1j).*gth;
    Fp(:, q) = (dRl/1j).*gph;
    Gt(:, q) = -Rl.*gph;
    Gp(:, q) = Rl.*gth;
end
end

function [P, Ps, jh, djh] = local_basis(lmax, th, kr)
% normalised Legendre functions and Riccati-Bessel functions at the points (th, kr columns)
n = numel(th);
xc = cos(th); s = sin(th);
% normalised Legendre Pbar_l^m(cos theta) and Pbar_l^m/sin(theta) (m >= 1), as NormalizedLegendre:
% (point, l+1, m+1), m up to lmax+1 (zero) for the theta derivative
P = zeros(n, lmax+1, lmax+2); Ps = P;
cm = sqrt(1/2); spow = ones(n, 1);
for m = 0:lmax
    if m == 0
        cur = cm*ones(n, 1); curs = zeros(n, 1);
    else
        cm = cm*sqrt((2*m+1)/(2*m));
        if m >= 2, spow = spow.*s; end
        curs = cm*spow; cur = curs.*s;                       % Pbar_m^m = cm s^m
    end
    P(:, m+1, m+1) = cur; Ps(:, m+1, m+1) = curs;
    prev = zeros(n, 1); prevs = prev;
    for l = m+1:lmax
        a = sqrt((4*l^2 - 1)/(l^2 - m^2)); b = sqrt(((l-1)^2 - m^2)/(4*(l-1)^2 - 1));
        nxt = a*(xc.*cur - b*prev); nxts = a*(xc.*curs - b*prevs);
        prev = cur; cur = nxt; prevs = curs; curs = nxts;
        P(:, l+1, m+1) = cur; Ps(:, l+1, m+1) = curs;
    end
end
% Riccati-Bessel jhat_l(kr) and its derivative, l = 0..lmax (sphericalRicatti_j, _j_prime)
jh = zeros(n, lmax+1); djh = jh;
for l = 0:lmax
    jh(:, l+1) = 1.253314137315500*sqrt(kr).*besselj(l + 0.5, kr);
end
for l = 1:lmax
    djh(:, l+1) = jh(:, l) - l*jh(:, l+1)./kr;
end
end

function [pL, pG] = local_parity(lmax, Rg)
% Parity of r*Lambda^(0)_lm and r*Gamma^(0)_lm under each reflection: F(R r) = p R F(r),
% read off at three generic points (the functions are exactly even or odd). G x nm.
persistent cache
key = sprintf('%d|%s', lmax, sprintf('%d,', round(Rg(:))));
if isempty(cache), cache = containers.Map(); end
if isKey(cache, key), v = cache(key); pL = v{1}; pG = v{2}; return, end
G = size(Rg, 3); nm = lmax*(lmax + 2); pL = zeros(G, nm); pG = pL;
P0 = [0.37 0.51 0.29; -0.61 0.23 0.47; 0.18 -0.44 -0.73];            % rows: points (|r| < 1)
for g = 1:G
    [a, b] = local_cart(lmax, P0); [c, d] = local_cart(lmax, P0*Rg(:,:,g).');
    Ra = local_rot(a, Rg(:,:,g)); Rb = local_rot(b, Rg(:,:,g));
    sL = real(sum(conj(Ra).*c, [1 3]))./sum(abs(a).^2, [1 3]);
    sG = real(sum(conj(Rb).*d, [1 3]))./sum(abs(b).^2, [1 3]);
    assert(all(abs(abs(sL) - 1) < 1e-8) && all(abs(abs(sG) - 1) < 1e-8), ...
        'compute_mode_coeffs_currents: the symmetry is not a reflection symmetry of the modes.');
    pL(g, :) = round(sL); pG(g, :) = round(sG);
end
cache(key) = {pL, pG};
end

function [Fc, Gc] = local_cart(lmax, P)
% r*Lambda^(0) and r*Gamma^(0) of every mode at points P (rows): points x modes x Cartesian component
r = vecnorm(P, 2, 2); th = acos(P(:,3)./r); ph = mod(atan2(P(:,2), P(:,1)), 2*pi);
[Fr, Ft, Fp, Gt, Gp] = local_fields(lmax, th, ph, 1.3*r, true(1, lmax*(lmax + 2)));
st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
toc = @(vr, vt, vp) cat(3, vr.*st.*cp + vt.*ct.*cp - vp.*sp, vr.*st.*sp + vt.*ct.*sp + vp.*cp, vr.*ct - vt.*st);
Fc = toc(Fr, Ft, Fp); Gc = toc(0*Gt, Gt, Gp);
end

function V = local_rot(V, Rm)
% R applied to the vectors V(:, :, 1:3)
V = reshape(reshape(V, [], 3)*Rm.', size(V));
end

function [Jr, Jt, Jp] = local_sph(J, th, ph, wr)
% spherical components of J (N x 3 x Q) times wr: N x Q each
N = size(J, 1); Q = size(J, 3);
Jx = reshape(J(:,1,:), N, Q); Jy = reshape(J(:,2,:), N, Q); Jz = reshape(J(:,3,:), N, Q);
st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
Jr = wr.*( Jx.*st.*cp + Jy.*st.*sp + Jz.*ct);
Jt = wr.*( Jx.*ct.*cp + Jy.*ct.*sp - Jz.*st);
Jp = wr.*(-Jx.*sp     + Jy.*cp);
end
