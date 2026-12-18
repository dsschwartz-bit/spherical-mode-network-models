function out = check_currents_EFIE(efie_root) %#ok<INUSD> (used inside evalc)
% CHECK_CURRENTS_EFIE  Mode coefficients from the MATLAB_EFIE MoM currents
% (mode_coeffs_from_EFIE_currents: reciprocity integral over the currents) against
% MATLAB_EFIE's own antenna_spherical_modes (projection of the far field of the same
% currents) for a dipole, a monopole on a ground plane, a two-port loop, the same loop
% solved as a quarter with two symmetry planes, and an RWG sheet strip.
%   out = check_currents_EFIE("C:\path\to\MATLAB_EFIE")
% Designs with symmetry planes are also run with the images generated explicitly
% ('Images', "explicit") and compared with the symmetry option.
% out(k): .name, .err (max |b - psi| / max |psi|), .Prad (relative difference of the physical
% 1/2 SUM |b|^2 / power_div and antenna_spherical_modes' P_rad, integrated from |E|^2), .time_currents, .time_farfield.
repo_root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
run(fullfile(repo_root, 'setup.m'));
evalc('run(fullfile(efie_root, "simulink", "setup_antenna_tools.m"))');
u = {"LengthUnit", "cm", "TimeUnit", "ns", "CheckStability", false};
D = struct('name', {}, 'ant', {});
D(end+1) = struct('name', "dipole 15 cm", 'ant', quiet(@() antenna_design("dipole", u{:}, Length=15, WireRadius=0.05)));
D(end+1) = struct('name', "monopole on ground", 'ant', quiet(@() antenna_design("dipole", u{:}, Length=15, WireRadius=0.05, SymmetryPlanes="xy", SymmetryTypes="ground")));
D(end+1) = struct('name', "loop, 2 ports", 'ant', quiet(@() antenna_design("loop", u{:}, Radius=3, WireRadius=0.05, Ports=[0 3*pi])));
D(end+1) = struct('name', "loop as a quarter", 'ant', quiet(@() antenna_design("loop", u{:}, Radius=3, WireRadius=0.05, Ports=[0 3*pi], SymmetryPlanes=["xy" "xz"], SymmetryTypes=["pmc" "pec"])));
strip = struct("shape", "plate", "normal", "y", "center", [0 0 0], "size", [0.2 15], "n", [1 20]);
plate = struct("shape", "plate", "normal", "z", "center", [0 0 0], "size", [15 15], "n", [8 8]);
try
    D(end+1) = struct('name', "sheet strip", 'ant', quiet(@() antenna_design("sheet", u{:}, Sheets=strip, SheetPorts={[-0.1 0 0; 0.1 0 0]})));
    D(end+1) = struct('name', "monopole on a plate", 'ant', quiet(@() antenna_design("custom", u{:}, Nodes=[zeros(11, 2), linspace(0, 7.5, 11)'], WireRadius=0.05, Ports=0, Sheets=plate)));
catch ME
    fprintf('check_currents_EFIE: sheet designs skipped (%s)\n', ME.message);
end
f = [0.5 1 2 3];  lmax = 8;
out = struct('name', {}, 'err', {}, 'Prad', {}, 'time_currents', {}, 'time_farfield', {});
for d = D
    t0 = tic;  [bTM, bTE, o] = mode_coeffs_from_EFIE_currents(d.ant, f, lmax);  tc = toc(t0);
    if o.n_images > 1                                     % symmetry option vs explicit images
        t0 = tic;  [xTM, xTE] = mode_coeffs_from_EFIE_currents(d.ant, f, lmax, 'Images', "explicit");  tx = toc(t0);
        x = [xTM(:); xTE(:)];  y = [bTM(:); bTE(:)];  q = ~isnan(x);
        zero_sym = y(q) == 0;
        fprintf('%-20s symmetry vs explicit images: max diff %.2e of max|b|; %d of %d modes exactly 0 by symmetry (explicit: max %.1e there); %.1f s vs %.1f s\n', ...
            d.name, max(abs(x(q) - y(q)))/max(abs(x(q))), nnz(zero_sym), nnz(q), max([0; abs(x(q & ~isnan(y) & y == 0))])/max(abs(x(q))), tc, tx);
    end
    t0 = tic;  sm = quiet(@() antenna_spherical_modes(d.ant, f, LMax=lmax, NumModes=4, MinCoupling=0));  tf = toc(t0);
    a = [bTM(:); bTE(:)];  b = [sm.psiTM(:); sm.psiTE(:)];  ok = ~isnan(a);
    e = max(abs(a(ok) - b(ok)))/max(abs(b(ok)));
    Pm = sm.P_rad;   % physical radiated power (over a ground: the upper half space)
    out(end+1) = struct('name', d.name, 'err', e, 'Prad', max(abs(o.Prad_physical(:) - Pm(:))./Pm(:)), ...
        'time_currents', tc, 'time_farfield', tf); %#ok<AGROW>
    fprintf('%-20s ports %d, max|b - psi|/max|psi| = %.2e, power diff %.2e  (%.1f s / %.1f s)\n', ...
        d.name, numel(o.port_names), e, out(end).Prad, tc, tf);
end
end

function x = quiet(f) %#ok<INUSD,STOUT> (used inside evalc)
evalc('x = f();');
end
