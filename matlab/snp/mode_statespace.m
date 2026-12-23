function N = mode_statespace(Stt, Smt, Stm, f, tol, maxPoles)
%MODE_STATESPACE  State-space model of the mode ports of a spherical-mode network, for any number of modes.
%   N = mode_statespace(Stt, Smt, Stm, f, tol, maxPoles)
%   Stt (P x P x nf): S-parameters of the P Feed / internal ports;  Smt (Q x P x nf), Stm (P x Q x nf): between them and the Q modes;
%   f in Hz;  tol: fit tolerance in dB (default -50);  maxPoles (default 99).
%
%   The mode ports are matched (terminated in the reference impedance), so no wave comes back from them. With v+ the waves entering
%   the P ports,
%       transmitting   v- = Stt v+,   v_mode = Smt v+            receiving   v- = Stt v+ + Stm v+_mode
%   and only Stt is part of the circuit (the S-parameters block's).  Smt and Stm are filters outside it: one state per pole and port,
%   however many modes there are.
%
%   All entries share the poles of a rational fit of Stt and of the modes' main combinations (SVD).  The residues are then solved by
%   least squares over the data, with the value at f = 0 held (else a static port voltage would radiate).  If a mode misses by more than
%   tol + 10 dB, relative to the strongest mode, the poles are fitted again, 15 dB finer.
%   N.poles: one of each conjugate pair (1/s);  N.tx, N.rx: residues, poles x modes x P  (y = Re sum r x, dx/dt = p x + u);
%   N.fit_error: dB, ports and modes.  mode_statespace_discrete gives the matrices for a time step.
if nargin < 5 || isempty(tol), tol = -50; end
if nargin < 6 || isempty(maxPoles), maxPoles = 99; end
P = size(Stt, 1);  f = f(:).';  Sr = permute(Stm, [2 1 3]);  Q = size(Smt, 1);
if f(1) > 0                                   % f = 0: no radiation; at the ports Re S = S0 + c f^2 from the two lowest frequencies
    if numel(f) > 1, S0 = (f(2)^2*real(Stt(:, :, 1)) - f(1)^2*real(Stt(:, :, 2)))/(f(2)^2 - f(1)^2); else, S0 = real(Stt(:, :, 1)); end
    S0 = S0/max(1, norm(S0));
    f = [0, f];  Stt = cat(3, S0, Stt);  Smt = cat(3, zeros(Q, P), Smt);  Sr = cat(3, zeros(Q, P), Sr);
end
% the responses the poles are fitted to: the ports', and the modes' main real combinations (same poles), packed in a K x K array
Y = reshape(permute(cat(1, Smt, Sr), [3 1 2]), numel(f), []);
[U, W, ~] = svd([real(Y); imag(Y)], 'econ');  W = diag(W);
k = min(30, nnz(W > 10^(tol/20)*W(1)));
U = U(:, 1:k).*W(1:k).'/W(1)*sqrt(numel(f));
Y = [reshape(permute(Stt, [3 1 2]), numel(f), []), U(1:end/2, :) + 1j*U(end/2+1:end, :)];
K = ceil(sqrt(size(Y, 2)));  Y(:, end+1:K^2) = 0;  F = permute(reshape(Y, [], K, K), [2 3 1]);
best = Inf;
for t = tol - (0:15:60)
    [~, R] = evalc('rational(f(:), F, t, ''MaxPoles'', maxPoles)');  p = R.Poles(:);
    [tx, e1] = residues(p, f, Smt);  [rx, e2] = residues(p, f, Sr);
    if max(e1, e2) < best, best = max(e1, e2);  N = struct('poles', p, 'tx', tx, 'rx', rx); end
    if best <= tol + 10 || numel(p) >= maxPoles - 1, break, end
end
if best > tol + 10
    warning('mode_statespace:Fit', 'The modes'' fit misses by %.1f dB (asked %.1f), %d poles.', best, tol, numel(N.poles));
end
[~, ep] = residues(N.poles, f, Stt);
N.poles = N.poles(imag(N.poles) >= 0);  N.fit_error = [ep, best];
end

function [r, err] = residues(p, f, S)
% residues of all entries on the poles p, S_fit(0) = S(0) held, for one pole of each pair (its residue doubled: y = Re sum r x);
% err: the worst entry's error, dB of the strongest entry
[n, P, ~] = size(S);  s = 2j*pi*f(:);  rp = p(imag(p) == 0);  cp = p(imag(p) > 0);  nr = numel(rp);  nc = numel(cp);  r = zeros(nr + nc, n, P);
B = [1./(s - rp.'), 1./(s - cp.') + 1./(s - cp'), 1j*(1./(s - cp.') - 1./(s - cp'))];
A = [real(B); imag(B)];  w = sqrt(sum(A.^2, 1));  A = A./w;  g = real(B(1, :))./w;
Y = reshape(permute(S, [3 1 2]), [], n*P);  y0 = real(Y(1, :));  xp = pinv(g)*y0;  Z = null(g);
X = xp + Z*((A*Z)\([real(Y); imag(Y)] - A*xp));
e = sum(abs([real(Y); imag(Y)] - A*X).^2, 1);  err = 10*log10(max(e)/max(max(sum(abs(Y).^2, 1)), realmin));  X = X./w.';
r(:) = [X(1:nr, :); 2*(X(nr+1:nr+nc, :) + 1j*X(nr+nc+1:end, :))];
q = p(imag(p) >= 0);  [~, at] = ismember(q, [rp; cp]);  r = r(at, :, :);       % in the poles' order
end
