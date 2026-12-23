function link_update_statespace()
%LINK_UPDATE_STATESPACE  Matrices of the Modes_Tx and Modes_Rx blocks for the time step dt_sim in the base workspace.
%   For models built with 'ModeModel', 'statespace' (build_tx_rx_link_simulink.m), whose InitFcn it is: change dt_sim and run again.
%   Reads  : dt_sim, Modes_Tx_net, Modes_Rx_net (the fitted poles and residues)
%   Writes : Modes_Tx_A, _B, _C, _D and the same for Modes_Rx
h = evalin('base', 'dt_sim');
for b = {'Modes_Tx', 'Modes_Rx'}
    v = [b{1} '_net'];
    if ~evalin('base', sprintf('exist(''%s'', ''var'')', v)), continue, end
    N = evalin('base', v);
    if isequal(N.step, h) && evalin('base', sprintf('exist(''%s_A'', ''var'')', b{1})), continue, end
    [A, B, C, D] = mode_statespace_discrete(N, h, N.way);
    if strcmp(N.way, 'tx'), B = B*N.pick;  D = D*N.pick; else, C = N.pick*C;  D = N.pick*D; end     % taps in the Mux's / Demux's order
    N.step = h;  assignin('base', v, N);
    assignin('base', [b{1} '_A'], A);  assignin('base', [b{1} '_B'], B);  assignin('base', [b{1} '_C'], C);  assignin('base', [b{1} '_D'], D);
end
end
