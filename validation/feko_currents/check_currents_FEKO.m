function out = check_currents_FEKO(outfile, lmax)
% out = check_currents_FEKO(outfile, lmax), e.g. lmax = 10.
% Checks mode_coeffs_from_FEKO_currents on a FEKO .out file with currents:
%  (a) modal far field  sqrt(eta0) SUM[b^TM(-grad Y) + b^TE(rhat x grad Y)]  vs the far
%      field radiated directly by the same currents,
%        r E e^{jkr} = -j k eta0/(4 pi) SUM_n A_n e^{jk rhat.r_n} (J_n - rhat(rhat.J_n));
%  (b) 1/2 SUM|b|^2 vs (1/(2 eta0)) INT |r E|^2 dOmega of that direct far field;
%  (c) lmax: b for l <= lmax unchanged when lmax is raised by 6;
%  (d) plane-wave excitations: optical theorem, P_scat + P_load = P_ext with
%      P_ext = -(4 pi/k) Im[e . F(khat)] |E0|^2/(2 eta0)   (e^{+j omega t}, E0 = 1 V/m),
%      khat the propagation direction, e the incident polarisation (+-thetahat or
%      +-phihat of the incidence direction; the one that balances is reported).
repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
run(fullfile(repo_root, 'setup.m'));   % adds matlab/ and third_party/
c0 = 299792458; mu0 = 4*pi*1e-7; eta0 = mu0*c0;
% Centroid samples (Quadrature 1), so the modes and the direct far field below use the
% same current samples; compare_current_quadrature checks the RWG quadrature.
t0 = tic; [res, C] = mode_coeffs_from_FEKO_currents(outfile, lmax, 'Quadrature', 1); tread = toc(t0);
% load power printed before each table
txt = splitlines(string(fileread(outfile)));
iL = find(contains(txt, "Sum of all losses:"));
th = linspace(0, pi, 91).'; ph = linspace(0, 2*pi, 121); [PH, TH] = meshgrid(ph, th);
rh = cat(3, sin(TH).*cos(PH), sin(TH).*sin(PH), cos(TH));
tv = cat(3, cos(TH).*cos(PH), cos(TH).*sin(PH), -sin(TH));
pv = cat(3, -sin(PH), cos(PH), zeros(size(PH)));
T = C.tables([C.tables.kind] == "electric");
n = numel(res);
out = struct('freq', [res.freq].', 'theta_inc', [res.theta_inc].', 'lmax', [res.lmax].', 'kR', [res.kR].', ...
    'errFF', nan(n,1), 'Pmodes', [res.Prad].', 'Pdirect', nan(n,1), 'dlmax', nan(n,1), ...
    'Pload', nan(n,1), 'Pext', nan(n,1), 'Pext_unrot', nan(n,1), 'pol', strings(n,1), 'tread', tread, 'ntri', numel(C.triangles.area));
for q = 1:n
    k = 2*pi*res(q).freq/c0; e = T(q);
    % direct radiation integral
    Eth = zeros(size(TH)); Eph = Eth;
    for i = 1:size(e.pos,1)
        a = e.area(i)*exp(1j*k*(rh(:,:,1)*e.pos(i,1) + rh(:,:,2)*e.pos(i,2) + rh(:,:,3)*e.pos(i,3)));
        J = reshape(e.J(i,:),1,1,3);
        Eth = Eth + a.*sum(J.*tv,3);  Eph = Eph + a.*sum(J.*pv,3);
    end
    Eth = -1j*k*eta0/(4*pi)*Eth;  Eph = -1j*k*eta0/(4*pi)*Eph;
    % modal far field
    [Mth, Mph] = local_modal(res(q).bTM, res(q).bTE, res(q).lval, res(q).mval, TH, PH, eta0);
    out.errFF(q) = sqrt(sum(abs(Mth-Eth).^2 + abs(Mph-Eph).^2, 'all') / sum(abs(Eth).^2 + abs(Eph).^2, 'all'));
    out.Pdirect(q) = trapz(ph, trapz(th, (abs(Eth).^2 + abs(Eph).^2).*sin(TH), 1), 2)/(2*eta0);
    % lmax convergence
    [b2TM, b2TE] = compute_mode_coeffs_currents(e.pos, e.area, e.J, [], e.freq, res(q).lmax + 6);
    L0 = numel(res(q).lval); M0 = numel(res(q).mval); off = 6;
    sub = @(B) B(1:L0, off+(1:M0));
    z = @(B) B(~isnan(B));
    out.dlmax(q) = norm([z(sub(b2TM)-res(q).bTM); z(sub(b2TE)-res(q).bTE)]) / norm([z(res(q).bTM); z(res(q).bTE)]);
    % optical theorem (plane waves)
    if ~isnan(res(q).theta_inc)
        jl = iL(find(iL < e.line, 1, 'last'));
        out.Pload(q) = str2double(regexp(txt(jl), 'losses:\s*(\S+)', 'tokens', 'once'));
        % FEKO's own incident field: E0 and propagation direction, with and without
        % its source rotation (rotated = what the reader returns in res.E0/res.k_prop)
        cand = {res(q).k_prop, res(q).E0, "rotated"; e.k_prop, e.E0, "as printed"};
        for c = 1:2
            khat = cand{c,1}; E0 = cand{c,2};
            F = zeros(1,3);                                   % r E_s e^{jkr} in direction khat
            for i = 1:size(e.pos,1)
                Jt = e.J(i,:) - khat*(khat*e.J(i,:).');
                F = F + e.area(i)*exp(1j*k*(khat*e.pos(i,:).'))*Jt;
            end
            F = -1j*k*eta0/(4*pi)*F;
            Pe = -(4*pi/k)*imag(conj(E0)*F.')/(2*eta0);
            if c == 1, out.Pext(q) = Pe; else, out.Pext_unrot(q) = Pe; end
        end
        out.pol(q) = "E0 from .out";
    end
end
end

function [Mth, Mph] = local_modal(bTM, bTE, lval, mval, TH, PH, eta0)
Mth = zeros(size(TH)); Mph = Mth;
for li = 1:numel(lval)
    for mi = 1:numel(mval)
        if isnan(bTM(li,mi)), continue; end
        [gt, gp] = gradYlm(lval(li), mval(mi), TH, PH, false);
        Mth = Mth + sqrt(eta0)*(-bTM(li,mi)*gt - bTE(li,mi)*gp);
        Mph = Mph + sqrt(eta0)*(-bTM(li,mi)*gp + bTE(li,mi)*gt);
    end
end
end
