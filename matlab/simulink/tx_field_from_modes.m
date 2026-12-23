function [e, t] = tx_field_from_modes(out, dirs, t)
%TX_FIELD_FROM_MODES  Radiated far field in any number of directions from ONE run of a link model.
%   out = sim(mdl);                                  % a model of build_tx_rx_link_simulink.m
%   [e, t] = tx_field_from_modes(out, dirs)
%   e = tx_field_from_modes(out, dirs, t)
%   dirs : [theta phi] in deg, one row per direction
%   t    : times (s) on the clock of the model's Vtheta, Vphi outputs, i.e. with the path delay prop_t; default the run's own steps
%   e    : numel(t) x 2 x directions, [r*E_theta, r*E_phi] in V: what Vtheta, Vphi would be for each direction
%   The direction only enters the gains after the mode voltages, which the model logs (Tx_modes), so there is nothing to simulate again.
%   Also for models built with 'PropDelay', false. Reads link_cfg, rot_angle, Ux, Uy, Uz and prop_t from the base workspace.
cfg = evalin('base', 'link_cfg');
if ~isfield(cfg, 'tx_order') || isempty(out.logsout) || isempty(out.logsout.getElement('Tx_modes'))
    error('tx_field_from_modes:Model', 'The model does not log its mode voltages: build it again with this version of build_tx_rx_link_simulink.');
end
s = out.logsout.getElement('Tx_modes').Values;  v = squeeze(s.Data);
if size(v, 1) ~= numel(s.Time), v = v.'; end
[tm, i] = unique(s.Time);  v = v(i, :);
delay = evalin('base', 'prop_t');
if nargin < 3 || isempty(t), t = tm + delay; else, v = interp1(tm, v, t(:) - delay, 'linear', 0); end
[th, ph, Rrot] = link_directions(dirs(:, 1)*pi/180, dirs(:, 2)*pi/180, evalin('base', 'rot_angle'), evalin('base', '[Ux Uy Uz]'));
modes = cfg.tx_modes(cfg.tx_order);  nd = size(dirs, 1);  G = zeros(2, numel(modes), nd);
for k = 1:numel(modes)
    [gt, gp] = gradYlm(modes(k).l, modes(k).m, th, ph);
    if strcmp(modes(k).type, 'TM'), G(1, k, :) = -gt;  G(2, k, :) = -gp; else, G(1, k, :) = -gp;  G(2, k, :) = gt; end
end
e = pagemtimes(v, 'none', pagemtimes(Rrot, G), 'transpose');
end
