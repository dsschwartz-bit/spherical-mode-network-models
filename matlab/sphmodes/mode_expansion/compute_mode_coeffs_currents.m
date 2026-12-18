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
%     Je   : (N x 3) complex electric current density, Cartesian components
%     Jm   : (N x 3) complex magnetic current density, or [] for none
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
%   bTM, bTE : (L x M) with lval = (1:lmax).', mval = -lmax:lmax, NaN where |m| > l
%              (the same layout as psiTM/psiTE elsewhere in this toolbox).
%   info     : .lval, .mval, .k, .R (max |pos|), .kR, .lmax,
%              .Prad = 1/2 SUM(|bTM|^2 + |bTE|^2)  (radiated power, W, for peak-value phasors)
%
%   One-point (centroid) quadrature on each patch is exact for the RWG current
%   on a flat triangle times a constant; its error grows with (k h)^2 and with l,
%   where h is the patch size.

c0 = 299792458; mu0 = 4*pi*1e-7; eps0 = 1/(mu0*c0^2); eta0 = sqrt(mu0/eps0);
w = w(:);
N = size(pos, 1);
assert(size(pos,2) == 3 && numel(w) == N && isequal(size(Je), [N 3]), 'pos, w and Je must be N x 3, N x 1, N x 3');
hasJm = ~isempty(Jm);
if hasJm, assert(isequal(size(Jm), [N 3]), 'Jm must be N x 3 or []'); end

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

% spherical components of the currents
[eJr, eJt, eJp] = local_sph(Je, th, ph);
if hasJm, [mJr, mJt, mJp] = local_sph(Jm, th, ph); end

lval = (1:lmax).'; mval = -lmax:lmax; L = numel(lval); M = numel(mval);
bTM = nan(L, M); bTE = nan(L, M);
kr = k*r;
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
for li = 1:L
    l = lval(li);
    sgn = (-1)^(l+1);
    for mi = 1:M
        m = mval(mi);
        if abs(m) > l, continue; end
        % images: weight of the solved part's integral, per mode function and current type
        if G == 1
            cLe = 1; cGe = 1; cLm = 1; cGm = 1;
        else
            [pL, pG] = local_parity(l, m, Rg);
            cLe = sum(sig.*pL); cGe = sum(sig.*pG); cLm = sum(sigm.*pL); cGm = sum(sigm.*pG);
        end
        needL = cLe ~= 0 || (hasJm && cLm ~= 0);  needG = cGe ~= 0 || (hasJm && cGm ~= 0);
        eL = 0; eG = 0; mL = 0; mG = 0;
        if needL
            [Fp, Ft, Fr] = Spherical_Mode_Field_Longitudinal(l, m, "0", th, ph, kr);   % r*Lambda^(0)
            eL = sum(w .* (eJr.*Fr + eJt.*Ft + eJp.*Fp) ./ r);                  % INT Je . Lambda^(0)
            if hasJm, mL = sum(w .* (mJr.*Fr + mJt.*Ft + mJp.*Fp) ./ r); end
        end
        if needG
            [Gp, Gt] = Spherical_Mode_Field_Transverse(l, m, "0", th, ph, kr);          % r*Gamma^(0)
            eG = sum(w .* (eJt.*Gt + eJp.*Gp) ./ r);                             % INT Je . Gamma^(0)
            if hasJm, mG = sum(w .* (mJt.*Gt + mJp.*Gp) ./ r); end
        end
        bTM(li, mi) = sgn * ( sqrt(eta0)*cLe*eL + cGm*mG/sqrt(eta0) );
        bTE(li, mi) = sgn * ( cLm*mL/sqrt(eta0) - sqrt(eta0)*cGe*eG );
    end
end
info = struct('lval', lval, 'mval', mval, 'k', k, 'R', R, 'kR', k*R, 'lmax', lmax, 'n_images', G, ...
    'Prad', 0.5*(sum(abs(bTM(:)).^2, 'omitnan') + sum(abs(bTE(:)).^2, 'omitnan')));
end

function [pL, pG] = local_parity(l, m, Rg)
% Parity of r*Lambda^(0)_lm and r*Gamma^(0)_lm under each reflection: F(R r) = p R F(r),
% read off at three generic points (the functions are exactly even or odd).
persistent cache
key = sprintf('%d_%d_%s', l, m, mat2str(round(Rg(:).')));
if isempty(cache), cache = containers.Map(); end
if isKey(cache, key), v = cache(key); pL = v(1,:); pG = v(2,:); return, end
G = size(Rg, 3); pL = zeros(1, G); pG = zeros(1, G);
P0 = [0.37 0.51 0.29; -0.61 0.23 0.47; 0.18 -0.44 -0.73];            % rows: points (|r| < 1)
for g = 1:G
    P1 = P0*Rg(:,:,g).';
    [a, b] = local_cart(l, m, P0); [c, d] = local_cart(l, m, P1);
    RA = a*Rg(:,:,g).'; RB = b*Rg(:,:,g).';
    sL = real(sum(conj(RA).*c, 'all'))/sum(abs(a).^2, 'all');
    sG = real(sum(conj(RB).*d, 'all'))/sum(abs(b).^2, 'all');
    assert(abs(abs(sL) - 1) < 1e-8 && abs(abs(sG) - 1) < 1e-8, ...
        'compute_mode_coeffs_currents: the symmetry is not a reflection symmetry of the modes.');
    pL(g) = round(sL); pG(g) = round(sG);
end
cache(key) = [pL; pG];
end

function [Fc, Gc] = local_cart(l, m, P)
% r*Lambda^(0) and r*Gamma^(0) at points P (rows), Cartesian components
r = vecnorm(P, 2, 2); th = acos(P(:,3)./r); ph = mod(atan2(P(:,2), P(:,1)), 2*pi);
[Fp, Ft, Fr] = Spherical_Mode_Field_Longitudinal(l, m, "0", th, ph, 1.3*r);
[Gp, Gt] = Spherical_Mode_Field_Transverse(l, m, "0", th, ph, 1.3*r);
st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
toc = @(vr, vt, vp) [vr.*st.*cp + vt.*ct.*cp - vp.*sp, vr.*st.*sp + vt.*ct.*sp + vp.*cp, vr.*ct - vt.*st];
Fc = toc(Fr, Ft, Fp); Gc = toc(0*Gt, Gt, Gp);
end

function [Jr, Jt, Jp] = local_sph(J, th, ph)
st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
Jr =  J(:,1).*st.*cp + J(:,2).*st.*sp + J(:,3).*ct;
Jt =  J(:,1).*ct.*cp + J(:,2).*ct.*sp - J(:,3).*st;
Jp = -J(:,1).*sp     + J(:,2).*cp;
end
