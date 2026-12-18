% TEST_RECON_MAXWELL  The dominant-mode reconstruction formulas used in the
% workflow scripts,
%   TM:  E = sqrt(eta0)*b*Lambda^(+),   H = -(1/sqrt(eta0))*b*Gamma^(+)
%   TE:  E = sqrt(eta0)*b*Gamma^(+),    H =  (1/sqrt(eta0))*b*Lambda^(+)
% (Lambda = F/r, Gamma = G/r from Spherical_Mode_Field_Longitudinal / Spherical_Mode_Field_Transverse),
% must give fields that satisfy Maxwell's equations in free space with
% e^{+j omega t}:  curl E = -j k eta0 H,  curl H = j (k/eta0) E.
% Checked with central finite differences of the spherical curl at several
% points for TM and TE modes up to l = 4, and for a few-mode sum with random
% coefficients. Also checks that the far field is outgoing (E, H ~ e^{-jkr}/r,
% H = rhat x E / eta0). Errors if a check fails.

here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup.m'));   % adds matlab/ and third_party/
eta0 = 376.730313668;  k = 1;          % k = 1 rad/m, so kr = r
pts  = [2.3 0.7 1.1; 0.9 2.2 4.0; 5.0 1.4 0.3];   % (r, theta, phi)
h    = 1e-5;
worst = 0;
modes = [];
for l = 1:4, for m = -l:l, modes = [modes; l m]; end, end %#ok<AGROW>
for typ = 0:1                                  % 0 = TM, 1 = TE
    for q = 1:size(modes,1)
        b = 1;  c = {modes(q,:)};
        worst = max(worst, local_check(c, typ, b, pts, k, eta0, h));
    end
end
% random multi-mode, mixed TM/TE
rng(1); sel = modes(randperm(size(modes,1), 6), :);
cs = num2cell(sel, 2); bs = randn(6,1) + 1j*randn(6,1); ts = [0 1 0 1 1 0];
worst = max(worst, local_check(cs, ts, bs, pts, k, eta0, h));
fprintf('Maxwell residual of reconstructed fields (relative): %.2e\n', worst);
assert(worst < 1e-6, 'reconstructed fields do not satisfy Maxwell''s equations');

% far field: outgoing, H = rhat x E / eta0, |rE| independent of r
r1 = 2e5; r2 = 2e5 + pi/7;  th = 0.9; ph = 2.1;  wff = 0;   % the 1/kr terms are ~ l(l+1)/kr
for typ = 0:1
    for q = 1:size(modes,1)
        [E1, H1] = local_fields({modes(q,:)}, typ, 1, r1, th, ph, k, eta0);
        [E2, ~ ] = local_fields({modes(q,:)}, typ, 1, r2, th, ph, k, eta0);
        s = norm(E1) + eps;
        HxE = [0, -E1(3), E1(2)] / eta0;                 % rhat x E in (r, th, ph)
        wff = max(wff, norm(H1 - HxE)*eta0/s);           % O(1/kr)
        wff = max(wff, norm(r2*E2*exp(1j*k*r2) - r1*E1*exp(1j*k*r1))/(r1*s)); % e^{-jkr}/r
    end
end
fprintf('far-field outgoing-wave check (relative, l(l+1)/kr = %.1e): %.2e\n', 20/(k*r1), wff);
assert(wff < 2*20/(k*r1), 'far field is not an outgoing spherical wave');
disp('test_recon_maxwell: all checks passed');

function worst = local_check(c, typ, b, pts, k, eta0, h)
worst = 0;
for p = 1:size(pts,1)
    r = pts(p,1); th = pts(p,2); ph = pts(p,3);
    [E, H] = local_fields(c, typ, b, r, th, ph, k, eta0);
    cE = local_curl(@(rr,tt,pp) local_E(c, typ, b, rr, tt, pp, k, eta0), r, th, ph, h);
    cH = local_curl(@(rr,tt,pp) local_H(c, typ, b, rr, tt, pp, k, eta0), r, th, ph, h);
    sE = norm(E) + norm(H)*eta0 + eps;
    worst = max([worst, norm(cE + 1j*k*eta0*H)/(k*sE), norm(cH - 1j*(k/eta0)*E)*eta0/(k*sE)]);
end
end

function E = local_E(c, typ, b, r, th, ph, k, eta0), [E, ~] = local_fields(c, typ, b, r, th, ph, k, eta0); end
function H = local_H(c, typ, b, r, th, ph, k, eta0), [~, H] = local_fields(c, typ, b, r, th, ph, k, eta0); end

function [E, H] = local_fields(c, typ, b, r, th, ph, k, eta0)
% E, H as [r theta phi] at one point; sum over modes c{i} = [l m].
E = zeros(1,3); H = zeros(1,3);
for i = 1:numel(c)
    l = c{i}(1); m = c{i}(2);
    [Fp, Ft, Fr] = Spherical_Mode_Field_Longitudinal(l, m, "+", th, ph, k*r);
    [Gp, Gt]     = Spherical_Mode_Field_Transverse(l, m, "+", th, ph, k*r);
    L = [Fr Ft Fp]/r;  G = [0 Gt Gp]/r;
    if typ(min(i,end)) == 0
        E = E + sqrt(eta0)*b(i)*L;  H = H - b(i)*G/sqrt(eta0);
    else
        E = E + sqrt(eta0)*b(i)*G;  H = H + b(i)*L/sqrt(eta0);
    end
end
end

function C = local_curl(A, r, th, ph, h)
% spherical curl of A(r,th,ph) -> [Ar Ath Aph] by central differences
d = @(f, i) (f(i, +h) - f(i, -h)) / (2*h);
at = @(dr, dt, dp) A(r+dr, th+dt, ph+dp);
f = @(i, s) local_shift(at, i, s);
s = sin(th);
% helper evaluations
Ar_t = d(@(i,sg) local_comp(f(2,sg),1), 2);  Ar_p = d(@(i,sg) local_comp(f(3,sg),1), 3);
At_p = d(@(i,sg) local_comp(f(3,sg),2), 3);
sAp_t = d(@(i,sg) sin(th+sg)*local_comp(f(2,sg),3), 2);
rAp_r = d(@(i,sg) (r+sg)*local_comp(f(1,sg),3), 1);
rAt_r = d(@(i,sg) (r+sg)*local_comp(f(1,sg),2), 1);
C = [ (sAp_t - At_p)/(r*s), ...
      (Ar_p/s - rAp_r)/r, ...
      (rAt_r - Ar_t)/r ];
end

function v = local_shift(at, i, s)
switch i
    case 1, v = at(s, 0, 0);
    case 2, v = at(0, s, 0);
    case 3, v = at(0, 0, s);
end
end

function x = local_comp(v, j), x = v(j); end
