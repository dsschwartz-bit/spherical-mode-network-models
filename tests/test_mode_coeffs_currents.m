% TEST_MODE_COEFFS_CURRENTS  compute_mode_coeffs_currents against analytic sources.
%
% Point current elements (electric p = Je*w in A m, magnetic q = Jm*w in V m) at
% arbitrary positions, including the origin. Their exact far field (e^{+j omega t})
%   r E e^{jkr} = -j k eta0/(4 pi) SUM e^{jk rhat.r0} (p - rhat (rhat.p))
%                 + j k /(4 pi)    SUM e^{jk rhat.r0} (rhat x q)
% must equal the modal far field built from the computed coefficients,
%   r E e^{jkr} = sqrt(eta0) SUM [ b^(TM) (-grad Ybar) + b^(TE) (rhat x grad Ybar) ],
% (the large-kr limit of sqrt(eta0) SUM [b^(TM) Lambda^(+) + b^(TE) Gamma^(+)]),
% and 1/2 SUM |b|^2 must equal the radiated power. Errors if a check fails.

here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup.m'));   % adds matlab/ and third_party/
c0 = 299792458; mu0 = 4*pi*1e-7; eta0 = mu0*c0;   % same constants as compute_mode_coeffs_currents
f = c0;  k = 2*pi;                          % lambda = 1 m
rng(7);
cases = { ...
  'z dipole at origin',            [0 0 0],               [0 0 1],  [];  ...
  'x magnetic dipole at origin',   [0 0 0],               [],       [1 0 0]; ...
  'random electric, R<0.4 m',      0.4*(rand(5,3)-0.5),   randn(5,3)+1j*randn(5,3), []; ...
  'random magnetic, R<0.4 m',      0.4*(rand(5,3)-0.5),   [],       (randn(5,3)+1j*randn(5,3))*eta0; ...
  'mixed electric + magnetic',     0.6*(rand(8,3)-0.5),   randn(8,3)+1j*randn(8,3), (randn(8,3)+1j*randn(8,3))*eta0};
th = linspace(0.01, pi-0.01, 61).'; ph = linspace(0, 2*pi, 73); [PH, TH] = meshgrid(ph, th);
rh = cat(3, sin(TH).*cos(PH), sin(TH).*sin(PH), cos(TH));
tv = cat(3, cos(TH).*cos(PH), cos(TH).*sin(PH), -sin(TH));
pv = cat(3, -sin(PH), cos(PH), zeros(size(PH)));
worst = 0; worstP = 0;
for c = 1:size(cases,1)
    pos = cases{c,2}; N = size(pos,1); Je = cases{c,3}; Jm = cases{c,4};
    if isempty(Je), Je = zeros(N,3); end
    w = ones(N,1);
    [bTM, bTE, info] = compute_mode_coeffs_currents(pos, w, Je, Jm, f, 25);
    % exact far field (theta, phi components of r E e^{jkr})
    Eth = zeros(size(TH)); Eph = Eth;
    for n = 1:N
        ph0 = exp(1j*k*(rh(:,:,1)*pos(n,1) + rh(:,:,2)*pos(n,2) + rh(:,:,3)*pos(n,3)));
        p = reshape(Je(n,:),1,1,3);
        Eth = Eth - 1j*k*eta0/(4*pi)*ph0.*sum(p.*tv,3);
        Eph = Eph - 1j*k*eta0/(4*pi)*ph0.*sum(p.*pv,3);
        if ~isempty(Jm)
            q = reshape(Jm(n,:),1,1,3);           % rhat x q: theta comp = -q.phihat, phi comp = q.thetahat
            Eth = Eth + 1j*k/(4*pi)*ph0.*(-sum(q.*pv,3));
            Eph = Eph + 1j*k/(4*pi)*ph0.*( sum(q.*tv,3));
        end
    end
    % modal far field
    Mth = zeros(size(TH)); Mph = Mth;
    for li = 1:numel(info.lval)
        for mi = 1:numel(info.mval)
            if isnan(bTM(li,mi)), continue; end
            [gt, gp] = gradYlm(info.lval(li), info.mval(mi), TH, PH, false);
            Mth = Mth + sqrt(eta0)*(-bTM(li,mi)*gt - bTE(li,mi)*gp);
            Mph = Mph + sqrt(eta0)*(-bTM(li,mi)*gp + bTE(li,mi)*gt);
        end
    end
    e = sqrt(sum(abs(Mth-Eth).^2 + abs(Mph-Eph).^2, 'all') / sum(abs(Eth).^2 + abs(Eph).^2, 'all'));
    Pff = trapz(ph, trapz(th, (abs(Eth).^2 + abs(Eph).^2).*sin(TH), 1), 2) / (2*eta0);
    eP = abs(info.Prad - Pff)/Pff;
    fprintf('%-30s far field rel err %.2e   power: modes %.6e W, far field %.6e W (rel %.1e)\n', ...
        cases{c,1}, e, info.Prad, Pff, eP);
    worst = max(worst, e); worstP = max(worstP, eP);
end
% analytic power of the z dipole at the origin: eta0 k^2 |p|^2 / (12 pi)
[~, ~, info] = compute_mode_coeffs_currents([0 0 0], 1, [0 0 1], [], f, 5);
P0 = eta0*k^2/(12*pi);
fprintf('z dipole power: modes %.10e, analytic eta0 k^2/(12 pi) = %.10e (rel %.1e)\n', info.Prad, P0, abs(info.Prad-P0)/P0);
assert(worst < 1e-8, 'modal far field differs from the exact far field of the sources');
assert(worstP < 1e-3, 'modal power differs from the far-field power');   % limited by the theta/phi quadrature
assert(abs(info.Prad-P0)/P0 < 1e-12, 'dipole power wrong');
disp('test_mode_coeffs_currents: all checks passed');
