%GENERAL_VECTOR_SPHERICAL_MODES_EFIE  MATLAB_EFIE antenna -> spherical-mode network model.
%
% Same model as the FEKO/CST/HFSS workflows, for an antenna solved with the
% frequency-domain MoM of the MATLAB_EFIE toolbox (wires, RWG sheets,
% junctions, loads, symmetry and ground planes). The spherical-mode
% coefficients come from the MoM currents by the reciprocity integral
% (mode_coeffs_from_EFIE_currents), not from a field export:
%   1. Load the design (ReadEFIE_design) and solve it at every frequency, one
%      solution per port, 1 V at that port and the others shorted
%      (ReadEFIE_currents): port admittance Y and the current moments.
%   2. psiTM/psiTE (= b) per port and frequency from the currents. Symmetry
%      planes are applied through the modes' parity; a ground plane through
%      its image currents (expansion of the antenna and its image, the field
%      physical above the ground).
%   3. S-parameters of the antenna ports in z_ref, and of every mode:
%        S_mt = sqrt(z_ref/power_div) * psi * (I + S_tt) [* exp(-j k a)]
%      (power_div = 2 over a ground plane: the physical half's power).
%   4. Rank the modes by the Feed port's accepted-power coupling
%      T_lm = S_{mode,Feed}/sqrt(1-|S_Feed,Feed|^2), keep n_dom, and export
%      an (P + n_dom)-port Touchstone file: Feed, load1, ..., then the modes
%      (TM_L1_M0, TE_L2_Mneg1, ...), as the other workflows name them.
%
% Inputs: a MATLAB_EFIE design: a design.mat written by antenna_save(ant), its
% results folder or design name, or an antenna_design call in USER SETTINGS.
% Requires the MATLAB_EFIE toolbox (efie_root).
%
% Outputs: <snp_dir>/S_dom_psi_<antenna_name>_EFIE.s<P+n_dom>p with ADS-compatible
% port names; figures of the input impedance, T_lm and the power balance.

clear
close all
clc

here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', '..', 'setup.m'));   % adds matlab/ and third_party/

%% ===== USER SETTINGS =====
% MATLAB_EFIE toolbox folder.
efie_root = "C:\path\to\MATLAB_EFIE";

% The design: a design.mat (antenna_save), its results folder or design name.
% Or build it here with antenna_design after the toolbox is on the path, e.g.
%   design = @() antenna_design("loop", Radius=3, WireRadius=0.05, Ports=[0 3*pi], ...
%                               LengthUnit="cm", TimeUnit="ns", CheckStability=false);
design = "C:\path\to\MATLAB_EFIE\results\<design name>\design.mat";

% Frequencies in the design's frequency unit, 1/TimeUnit (GHz for TimeUnit "ns").
f_design = linspace(0.1, 3, 60);

lmax  = [];        % highest mode order; [] = ceil(ka + 4 (ka)^(1/3)) + 2 at the highest frequency
n_dom = 8;         % number of dominant modes kept as ports
feed_port = 1;     % design port named "Feed"; the others are load1, load2, ...
z_ref = 376.7303;  % reference impedance of every port (ohm)

% Symmetry planes: "symmetry" integrates the solved part only and applies the
% images through the modes' parity (faster, forbidden modes exactly 0);
% "explicit" generates the image currents.
images = "symmetry";

% SnP port ordering (mode ports):
%   'peak_freq'  - by frequency of peak |T_lm|, ascending
%   'mode_index' - by mode index j = 2*(l*(l+1)+m-1)+s, s=1 TE, s=2 TM
snp_order_method = 'mode_index';

% true (default): multiply the port-to-mode coupling by exp(-j*k*a), so the mode
% ports' phase reference is the sphere r = a enclosing the antenna (a = largest distance of the currents from the origin):
% the S-parameters are then causal (needed by the rational fit and the
% time-domain models). false: reference at the origin (the near side of the
% antenna then radiates before t = 0).
apply_ka_deembedding = true;

% DC (0 Hz) point of the SnP export:
%   'Rmin' - antenna ports from the lowest-frequency S (diagonal: real part of
%            Zin; coupling: |S| with the reactive sign), mode ports 0
%   'none' - no DC point
dc_point = 'Rmin';

% Touchstone output folder.
snp_dir = fullfile(repo_root, 'output', 'SnP');
% =========================

%% --- Plot Settings ---
LW = 2;  FS = 14;
set(groot,'defaultAxesFontSize',FS);
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');

%% --- MATLAB_EFIE design and MoM solution ---
evalc('run(fullfile(efie_root, "simulink", "setup_antenna_tools.m"))');
if isa(design, 'function_handle'), design = design(); end
ant = ReadEFIE_design(design);
antenna_name = string(ant.name);
fprintf('general_vector_spherical_modes_EFIE: design "%s", frequencies %.4g to %.4g %s\n', ...
    antenna_name, f_design(1), f_design(end), ant.freq_unit_name);

C = ReadEFIE_currents(ant, f_design, 'FeedPort', feed_port, 'Images', images);
Freq = C.freq;  numf = numel(Freq);  k = C.k;  a = C.a;  port_points = C.port_points;
P = numel(C.port_names);  int_name = C.port_names;
if isempty(lmax)
    ka_max = k(end)*a;
    lmax = ceil(ka_max + 4*ka_max^(1/3)) + 2;
end
fprintf('general_vector_spherical_modes_EFIE: %d port(s) (%s), a = %.4g m, lmax = %d, %d image(s), %d current points\n', ...
    P, strjoin(int_name, ', '), a, lmax, C.n_images, size(C.pos, 1));

%% --- Spherical-mode coefficients from the currents ---
[psiTM, psiTE, cinfo] = mode_coeffs_from_EFIE_currents(C, [], lmax);   % L x M x P x numf
lval = cinfo.lval;  mval = cinfo.mval;  L = numel(lval);  M = numel(mval);
clearvars C

%% --- S-parameters of the antenna ports and of every mode ---
I_P = eye(P);
Stt = zeros(P, P, numf);
for f = 1:numf
    Yz = z_ref*cinfo.Y(:, :, f);
    Stt(:, :, f) = (I_P + Yz) \ (I_P - Yz);
end
if apply_ka_deembedding, ka_r = reshape(exp(-1j*k*a), 1, 1, numf); else, ka_r = 1; end
n_lm = L*M;
psi_all = [reshape(psiTM, n_lm, P, numf); reshape(psiTE, n_lm, P, numf)];   % [TM; TE] x P x numf
[m_g, l_g] = meshgrid(mval, lval);
l_all = [l_g(:); l_g(:)];  m_all = [m_g(:); m_g(:)];  type_all = [zeros(n_lm,1); ones(n_lm,1)];   % 0 TM, 1 TE
ok = abs(m_all) <= l_all;
psi_all = psi_all(ok, :, :);  l_all = l_all(ok);  m_all = m_all(ok);  type_all = type_all(ok);
Smt = sqrt(z_ref/C_power_div(cinfo)) * pagemtimes(psi_all, I_P + Stt) .* ka_r;   % n_modes x P x numf

%% --- Rank the modes by the Feed port's accepted-power coupling ---
fi = feed_port;
S_ff = reshape(Stt(fi, fi, :), 1, numf);
T_all = reshape(Smt(:, fi, :), [], numf) ./ sqrt(max(1 - abs(S_ff).^2, eps));
[T_peak, T_fmax] = max(abs(T_all), [], 2);
[~, rank_order] = sort(T_peak, 'descend');
n_dom = min(n_dom, numel(rank_order));
dom = rank_order(1:n_dom);
dom_j = 2*(l_all(dom).*(l_all(dom)+1) + m_all(dom) - 1) + 1 + (type_all(dom) == 0);
if strcmpi(snp_order_method, 'mode_index')
    [~, o] = sort(dom_j, 'ascend');
else
    [~, o] = sort(T_fmax(dom), 'ascend');
end
dom = dom(o);
mode_names = strings(1, n_dom);  mode_labels = strings(1, n_dom);
for kk = 1:n_dom
    ty = "TM"; if type_all(dom(kk)) == 1, ty = "TE"; end
    m_str = "M" + abs(m_all(dom(kk)));  if m_all(dom(kk)) < 0, m_str = "Mneg" + abs(m_all(dom(kk))); end
    mode_names(kk) = ty + "_L" + l_all(dom(kk)) + "_" + m_str;
    mode_labels(kk) = sprintf('%s $l=%d,m=%d$', ty, l_all(dom(kk)), m_all(dom(kk)));
end
fprintf('general_vector_spherical_modes_EFIE: dominant modes: %s\n', strjoin(mode_names, ', '));

%% --- Network: antenna ports, then the dominant modes ---
n_tot = P + n_dom;
S = zeros(n_tot, n_tot, numf);
S(1:P, 1:P, :) = Stt;
S(P+1:end, 1:P, :) = Smt(dom, :, :);
S(1:P, P+1:end, :) = permute(Smt(dom, :, :), [2 1 3]);

%% --- Plots ---
fignum = 1;
figure(fignum); clf
Zin = z_ref*(1 + S_ff)./(1 - S_ff);
yyaxis left;  plot(Freq/1e9, real(Zin), 'LineWidth', LW); ylabel('Re $Z_{in}$ ($\Omega$)')
yyaxis right; plot(Freq/1e9, imag(Zin), 'LineWidth', LW); ylabel('Im $Z_{in}$ ($\Omega$)')
xlabel('Frequency (GHz)'); title("Feed input impedance, " + strrep(antenna_name, "_", "\_")); grid on

fignum = fignum + 1; figure(fignum); clf; hold on
for kk = 1:n_dom, plot(Freq/1e9, abs(T_all(dom(kk), :)), 'LineWidth', LW); end
xlabel('Frequency (GHz)'); ylabel('$|T_{lm}|$'); legend(mode_labels, 'Location', 'best'); grid on
title('Accepted-power coupling of the dominant modes (Feed)')

% Power with 1 W incident at the Feed: accepted = 1 - sum_p |S_p,Feed|^2 (the
% other ports are terminated in z_ref) against the power in the modes.
fignum = fignum + 1; figure(fignum); clf; hold on
P_acc = 1 - reshape(sum(abs(Stt(:, fi, :)).^2, 1), 1, numf);
P_all = reshape(sum(abs(Smt(:, fi, :)).^2, 1), 1, numf);
P_dom = reshape(sum(abs(Smt(dom, fi, :)).^2, 1), 1, numf);
plot(Freq/1e9, P_acc, 'LineWidth', LW+1); plot(Freq/1e9, P_all, '--', 'LineWidth', LW); plot(Freq/1e9, P_dom, ':', 'LineWidth', LW)
xlabel('Frequency (GHz)'); ylabel('Power (W)'); grid on
legend('$1-\sum_p|S_{p,Feed}|^2$', 'all modes $l \le l_{max}$', sprintf('%d dominant modes', n_dom), 'Location', 'best')
title('Power balance, 1 W incident at the Feed')
fprintf('general_vector_spherical_modes_EFIE: power in all modes vs accepted (lossless antenna): max relative difference %.2e; dominant modes capture %.1f%% (minimum over frequency)\n', ...
    max(abs(P_all - P_acc)./max(P_acc, eps)), 100*min(P_dom./max(P_all, eps)));

%% --- Touchstone export ---
if ~exist(snp_dir, 'dir'), mkdir(snp_dir); end
snp_path = fullfile(snp_dir, "S_dom_psi_" + antenna_name + "_EFIE.s" + n_tot + "p");
switch dc_point
    case 'none'
        rfwrite(S, Freq, snp_path, "ReferenceResistance", z_ref);
    case 'Rmin'
        S_DC = zeros(n_tot);
        for p = 1:P
            Zp = z_ref*(1 + Stt(p, p, 1))/(1 - Stt(p, p, 1));
            S_DC(p, p) = (real(Zp) - z_ref)/(real(Zp) + z_ref);
            for q = p+1:P
                s1 = Stt(p, q, 1);  S_DC(p, q) = abs(s1)*(1 - 2*(imag(s1) > 0));  S_DC(q, p) = S_DC(p, q);
            end
        end
        rfwrite(cat(3, S_DC, S), [0, Freq], snp_path, "ReferenceResistance", z_ref);
    otherwise
        error('general_vector_spherical_modes_EFIE: dc_point must be ''Rmin'' or ''none''.');
end
port_names = [int_name, mode_names];
if apply_ka_deembedding, ka_str = "exp(-jka) applied"; else, ka_str = "1 (no de-embedding)"; end
mode_delay = light_speed_mode_delay(a, port_points, apply_ka_deembedding);   % light-speed delay of the mode ports
fprintf('general_vector_spherical_modes_EFIE: light-speed mode-port delay %.4g ns (written to the SnP header).\n', mode_delay*1e9);
comment_lines = "! Touchstone file version 1.1" + newline;
comment_lines = comment_lines + "! Written by " + string(mfilename) + ".m (psi-derived, MATLAB_EFIE currents)," + ...
    " a=" + num2str(a, 3) + "m, Z0=" + num2str(z_ref, 5) + "ohms, ka_factor=" + ka_str + ", mode_delay=" + sprintf('%.6g', mode_delay) + "s" + newline;
comment_lines = comment_lines + "! Date : " + string(datetime('now')) + newline;
for pn = 1:numel(port_names)
    comment_lines = comment_lines + sprintf('! Port[%d] %s\n', pn, port_names(pn));
end
existing = fileread(snp_path);
fid_out = fopen(snp_path, 'w'); fprintf(fid_out, '%s', comment_lines); fprintf(fid_out, '%s', existing); fclose(fid_out);
fprintf('general_vector_spherical_modes_EFIE: wrote %s\n  ports: %s\n', snp_path, strjoin(port_names, ', '));

%% ================= Local functions ================= %%
function d = C_power_div(cinfo)
% power divisor of the design (2 over a ground plane: the physical half's power)
d = 1; if isfield(cinfo, 'power_div'), d = cinfo.power_div; end
end
