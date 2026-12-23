function tests = test_link_statespace
%TEST_LINK_STATESPACE  The Simulink link with the spherical modes as a state space ('ModeModel' of build_tx_rx_link_simulink).
%   runtests('tests/test_link_statespace.m')     needs Simulink, RF Blockset and RF Toolbox; about 3 min. No data files: the antennas
%   are made-up passive networks (Feed, load1 and the TM / TE modes up to L, four resonances).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
run(fullfile(fileparts(mfilename('fullpath')), '..', 'setup.m'));
tc.TestData.folder = tempname;  mkdir(tc.TestData.folder);
t = (0:2e-12:4e-9).';  assignin('base', 'wave_ss', [t, exp(-((t - 1e-9)/0.15e-9).^2).*sin(2*pi*3e9*t)]);
assignin('base', 'Z0', 50);
% r: the path delay is a whole number of steps. The model's Transport Delay holds sampled signals, else Vtheta, Vphi come up to a step late.
tc.TestData.args = {'Waveform', 'workspace', 'WaveformVar', 'wave_ss', 'SourceType', 'generator', 'r', 0.03 + 299792458*4.8e-9, 'theta_deg', 50, ...
    'phi_deg', 35, 'MaxStep', 4e-12, 'FitTolerance', -60, 'OpenModel', false, 'OutputDir', tc.TestData.folder};
end

function teardownOnce(tc)
bdclose('all');  try, rmdir(tc.TestData.folder, 's'); catch, end
evalin('base', 'clear wave_ss');
end

function testTxAgainstBlock(tc)
% few modes: both models fit the block; same field, same port voltages
net = made_up_network(2, 'small');  y = cell(1, 2);  k = 0;
for m = ["sparam" "statespace"]
    k = k + 1;  [mdl, info] = build_tx_rx_link_simulink(net, '', tc.TestData.args{:}, 'TxOnly', true, 'ModeModel', m, 'ModelName', char("ss_tx_" + m));
    verifyEqual(tc, string(info.mode_model), m);  y{k} = signals(sim(mdl), {'Vtheta', 'Vphi', 'FeedTx', 'Tx_load1'});
end
verifyLessThan(tc, apart(y{2}, y{1}), 0.02);
end

function testModesAgainstExact(tc)
% the mode voltages against the frequency-domain solution of the circuit (50 ohm generator, 50 ohm on load1): the state space is exact for an
% input that is linear over the step, the block's mode ports are not
[net, H] = made_up_network(2, 'small');  N = 2^14;  dt = 1e-12;  tt = (0:N-1)*dt;  w = evalin('base', 'wave_ss');
X = fft(interp1(w(:, 1), w(:, 2), tt, 'pchip', 0));  F = (0:N/2)/(N*dt);  S = H(F);  Vm = zeros(numel(net.names) - 2, numel(F));
for k = 1:numel(F)
    Y = (eye(2) + S(1:2, :, k))\(eye(2) - S(1:2, :, k))/net.Z0;  v = (Y + eye(2)/50)\[2*X(k)/50; 0];  Vm(:, k) = S(3:end, :, k)*(v + net.Z0*Y*v)/2;
end
vm = ifft([Vm, conj(Vm(:, N/2:-1:2))], [], 2, 'symmetric').';
for m = {'sparam', 0.015; 'statespace', 0.003}.'
    mdl = build_tx_rx_link_simulink(net, '', tc.TestData.args{:}, 'FitTolerance', -90, 'TxOnly', true, 'ModeModel', m{1}, 'ModelName', ['ss_exact_' m{1}]);
    out = sim(mdl);  s = out.logsout.getElement('Tx_modes').Values;  v = squeeze(s.Data);  if size(v, 1) ~= numel(s.Time), v = v.'; end
    cfg = evalin('base', 'link_cfg');  v(:, cfg.tx_order) = v;  E = interp1(tt, vm, s.Time, 'pchip');
    verifyLessThan(tc, norm(v - E, 'fro')/norm(E, 'fro'), m{2});
end
end

function testLinkAgainstBlock(tc)
% both antennas: the voltage received
net = made_up_network(2, 'small');  y = cell(1, 2);  k = 0;
for m = ["sparam" "statespace"]
    k = k + 1;  mdl = build_tx_rx_link_simulink(net, net, tc.TestData.args{:}, 'ModeModel', m, 'ModelName', char("ss_link_" + m));
    y{k} = signals(sim(mdl), {'Vtheta', 'Vphi', 'FeedRx'});
end
verifyLessThan(tc, apart(y{2}, y{1}), 0.02);
end

function testManyModes(tc)
% 160 modes: too many for the block, a state space by itself; any direction from one run; the step changed without building again
net = made_up_network(8, 'large');
verifyError(tc, @() build_tx_rx_link_simulink(net, '', tc.TestData.args{:}, 'TxOnly', true, 'ModeModel', 'sparam', 'ModelName', 'ss_no'), 'build_tx_rx_link_simulink:Ports');
[mdl, info] = build_tx_rx_link_simulink(net, '', tc.TestData.args{:}, 'TxOnly', true, 'ModelName', 'ss_many');
verifyEqual(tc, string(info.mode_model), "statespace");
out = sim(mdl);  y = signals(out, {'Vtheta', 'Vphi'});  [e, t] = tx_field_from_modes(out, [50 35; 120 200]);  q = t <= y.t(end);  t = t(q);  e = e(q, :, :);
verifyLessThan(tc, apart(e(:, :, 1), interp1(y.t, y.y, t, 'linear', 0)), 2e-3);
for v = {'theta', 120; 'phi', 200}.', assignin('base', v{1}, v{2}*pi/180); end
evalin('base', 'link_update_gains');  y2 = signals(sim(mdl), {'Vtheta', 'Vphi'});
verifyLessThan(tc, apart(e(:, :, 2), interp1(y2.t, y2.y, t, 'linear', 0)), 2e-3);
assignin('base', 'dt_sim', 2e-12);  y3 = signals(sim(mdl), {'Vtheta', 'Vphi'});
verifyLessThan(tc, apart(y3, y2), 0.01);
end

function testNoPathDelay(tc)
% without the path delay the field starts with the excitation (time counted from the enclosing sphere)
net = made_up_network(2, 'small');  y = cell(1, 2);
for k = 1:2
    mdl = build_tx_rx_link_simulink(net, '', tc.TestData.args{:}, 'TxOnly', true, 'PropDelay', k == 1, 'ModeModel', 'statespace', 'ModelName', sprintf('ss_delay%d', k));
    y{k} = signals(sim(mdl), {'Vtheta', 'Vphi'});
end
y{1}.t = y{1}.t - evalin('base', 'prop_t');
verifyLessThan(tc, apart(y{2}, y{1}), 5e-3);
end

function [net, exact] = made_up_network(L, name)
% Feed, load1 and all modes to order L; reciprocal and passive (scaled to a largest singular value of 0.9); matched mode ports
% exact(f): S from the two antenna ports to all ports at any f (Hz)
rng(1);  names = {'Feed', 'load1'};
for type = {'TM_', 'TE_'}, for l = 1:L, for m = -l:l
    names{end+1} = sprintf('%sL%d_M%s%d', type{1}, l, repmat('neg', 1, m < 0), abs(m)); %#ok<AGROW>
end, end, end
q = numel(names) - 2;  f = linspace(0, 20e9, 401);  s = 2i*pi*f;  w0 = 2*pi*1e9*[2.2 3.4 5 7];  bw = 0.25*w0;
R = randn(q + 2, 2, numel(w0));  R(1:2, 1:2, :) = R(1:2, 1:2, :) + pagetranspose(R(1:2, 1:2, :));     % resonances, zero at f = 0
H = resonances(R, bw, w0, s);
S = zeros(q + 2, q + 2, numel(f));  S(:, 1:2, :) = H;  S(1:2, 3:end, :) = permute(H(3:end, :, :), [2 1 3]);
g = 0.9/max(arrayfun(@(i) norm(S(:, :, i)), 1:numel(f)));  S = g*S;  exact = @(f) g*resonances(R, bw, w0, 2i*pi*f);
net = struct('S', S, 'f', f, 'Z0', 376.73, 'names', {names}, 'a', 0.03, 'ka_is_one', false, 'name', name);
end

function H = resonances(R, bw, w0, s)
H = 0;  for k = 1:numel(w0), H = H + R(:, :, k).*reshape(bw(k)*s./(s.^2 + bw(k)*s + w0(k)^2), 1, 1, []); end
end

function y = signals(out, names)
% the signals on the first one's time steps (the port voltages are logged at the RF blocks' own rate)
for k = 1:numel(names)
    v = out.yout.getElement(names{k}).Values;  [t, i] = unique(v.Time);  x = v.Data(:);  x = x(i);
    if k == 1, y = struct('t', t, 'y', x); else, y.y(:, k) = interp1(t, x, y.t, 'linear', 'extrap'); end
end
end

function r = apart(a, b)
if isstruct(a), [t, i] = unique(b.t);  [ta, j] = unique(a.t);  a = interp1(ta, a.y(j, :), t, 'linear', 0);  b = b.y(i, :); end
r = max(vecnorm(a - b)./max(vecnorm(b), 1e-3*max(vecnorm(b))));
end
