function [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, freq, lmax)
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
assert(nargin == 6 && isscalar(lmax) && lmax >= 1 && lmax == round(lmax), ...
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
for li = 1:L
    l = lval(li);
    sgn = (-1)^(l+1);
    for mi = 1:M
        m = mval(mi);
        if abs(m) > l, continue; end
        [Fp, Ft, Fr] = Spherical_Mode_Field_Longitudinal(l, m, "0", th, ph, kr);   % r*Lambda^(0)
        [Gp, Gt]     = Spherical_Mode_Field_Transverse(l, m, "0", th, ph, kr);   % r*Gamma^(0)
        eL = (eJr.*Fr + eJt.*Ft + eJp.*Fp) ./ r;                        % Je . Lambda^(0)
        eG = (eJt.*Gt + eJp.*Gp) ./ r;                                  % Je . Gamma^(0)
        if hasJm
            mL = (mJr.*Fr + mJt.*Ft + mJp.*Fp) ./ r;
            mG = (mJt.*Gt + mJp.*Gp) ./ r;
        else
            mL = 0; mG = 0;
        end
        bTM(li, mi) = sgn * sum(w .* ( sqrt(eta0)*eL + mG/sqrt(eta0) ));
        bTE(li, mi) = sgn * sum(w .* ( mL/sqrt(eta0) - sqrt(eta0)*eG ));
    end
end
info = struct('lval', lval, 'mval', mval, 'k', k, 'R', R, 'kR', k*R, 'lmax', lmax, ...
    'Prad', 0.5*(sum(abs(bTM(:)).^2, 'omitnan') + sum(abs(bTE(:)).^2, 'omitnan')));
end

function [Jr, Jt, Jp] = local_sph(J, th, ph)
st = sin(th); ct = cos(th); sp = sin(ph); cp = cos(ph);
Jr =  J(:,1).*st.*cp + J(:,2).*st.*sp + J(:,3).*ct;
Jt =  J(:,1).*ct.*cp + J(:,2).*ct.*sp - J(:,3).*st;
Jp = -J(:,1).*sp     + J(:,2).*cp;
end
