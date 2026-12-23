function [A, B, C, D] = mode_statespace_discrete(N, h, way)
%MODE_STATESPACE_DISCRETE  Discrete state space of a mode_statespace model for the time step h (s).
%   way 'tx': waves entering the ports to mode voltages (N.tx);  'rx': mode waves or currents to port waves (N.rx).
%   x(k+1) = A x(k) + B u(k), y(k) = C x(k) + D u(k): every pole exact for an input that is linear over the step, for any h.
p = N.poles;  tx = N.tx;  rx = N.rx;
z = p*h;  ez = exp(z);  f1 = (ez - 1)./z;  f2 = (ez - 1 - z)./z.^2;  q = abs(z) < 1e-2;
f1(q) = 1 + z(q)/2 + z(q).^2/6 + z(q).^3/24;  f2(q) = 1/2 + z(q)/6 + z(q).^2/24 + z(q).^3/120;
g = h*f2;  b = ez.*g + h*(f1 - f2);  n = numel(p);  k = [true(n, 1); imag(p) > 0];                     % x(k+1) = ez x + b u,  y = Re(r x) + Re(r g) u
A1 = [diag(real(ez)), -diag(imag(ez)); diag(imag(ez)), diag(real(ez))];  A = [];  B = [];  C = [];  sc = abs(p);
if strcmp(way, 'tx'), P = size(tx, 3);  Q = size(tx, 2);  D = zeros(Q, P);  else, P = size(rx, 3);  Q = size(rx, 2);  D = zeros(P, Q); end
for i = 1:P
    A = blkdiag(A, A1(k, k));
    if strcmp(way, 'tx')
        c = tx(:, :, i);  bi = zeros(2*n, P);  bi(:, i) = [real(b); imag(b)].*[sc; sc];  ci = [real(c./sc); -imag(c./sc)].';
        B = [B; bi(k, :)];  C = [C, ci(:, k)];  D(:, i) = real(c.'*g); %#ok<AGROW>
    else
        c = rx(:, :, i);  bi = [real(b.*c); imag(b.*c)].*[sc; sc];  ci = zeros(P, 2*n);  ci(i, 1:n) = 1./sc;
        B = [B; bi(k, :)];  C = [C, ci(:, k)];  D(i, :) = real(g.'*c); %#ok<AGROW>
    end
end
end
