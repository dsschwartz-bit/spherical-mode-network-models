function out = compare_current_quadrature(outfile, lmax)
% out = compare_current_quadrature(outfile, lmax), e.g. lmax = 15.
% COMPARE_CURRENT_QUADRATURE  Centroid (J constant per triangle) vs continuous RWG
% current (J(r) = Jc - (j omega sigma/2)(r - rc), 3- and 7-point rules) in the
% current-to-mode integral, for every solution in a FEKO .out file.
%   out.d71(q)   = ||b7 - b1|| / ||b7||   effect of treating J as continuous
%   out.d73(q)   = ||b7 - b3|| / ||b7||   quadrature convergence
%   out.d71_l    = per-l relative change |b7 - b1| / |b7| (rows: solutions, cols: l)
%   out.bal1/3/7 = optical theorem (P_scat + P_load)/P_ext with P_scat = 1/2 SUM|b|^2
%                  and the forward far field from the same current samples
repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
run(fullfile(repo_root, 'setup.m'));   % adds matlab/ and third_party/
c0 = 299792458; mu0 = 4*pi*1e-7; eta0 = mu0*c0;
R = cell(1,7);
for nq = [1 3 7]
    [R{nq}, C] = mode_coeffs_from_FEKO_currents(outfile, lmax, 'Quadrature', nq);
end
T = C.tables([C.tables.kind] == "electric");
txt = splitlines(string(fileread(outfile)));
iL = find(contains(txt, "Sum of all losses:"));
n = numel(R{1});
out = struct('freq', [R{1}.freq].', 'theta_inc', [R{1}.theta_inc].', 'd71', nan(n,1), 'd73', nan(n,1), ...
    'd71_l', nan(n,lmax), 'bal1', nan(n,1), 'bal3', nan(n,1), 'bal7', nan(n,1), ...
    'P1', [R{1}.Prad].', 'P7', [R{7}.Prad].', 'Pload', nan(n,1), 'sigma_found', all(arrayfun(@(e) ~isempty(e.sigma), T)));
z = @(B) B(~isnan(B));
for q = 1:n
    b = @(nq) [z(R{nq}(q).bTM); z(R{nq}(q).bTE)];
    out.d71(q) = norm(b(7) - b(1)) / norm(b(7));
    out.d73(q) = norm(b(7) - b(3)) / norm(b(7));
    for l = 1:lmax
        bl = @(nq) [R{nq}(q).bTM(l,:), R{nq}(q).bTE(l,:)];
        x7 = z(bl(7).'); x1 = z(bl(1).');
        out.d71_l(q,l) = norm(x7 - x1) / norm(x7);
    end
    e = T(q); k = 2*pi*e.freq/c0;
    jl = iL(find(iL < e.line, 1, 'last'));
    out.Pload(q) = str2double(regexp(txt(jl), 'losses:\s*(\S+)', 'tokens', 'once'));
    khat = R{1}(q).k_prop; E0 = R{1}(q).E0;
    for nq = [1 3 7]
        if nq == 1
            pos = e.pos; w = e.area; J = e.J;
        else
            [pos, w, J] = rwg_current_quadrature(e.vertices, e.J, e.sigma, e.freq, nq);
        end
        Jt = J - (J*khat.')*khat;
        F = -1j*k*eta0/(4*pi) * sum(w.*exp(1j*k*(pos*khat.')).*Jt, 1);
        Pext = -(4*pi/k)*imag(conj(E0)*F.')/(2*eta0);
        out.(sprintf('bal%d', nq))(q) = (R{nq}(q).Prad + out.Pload(q)) / Pext;
    end
end
end
