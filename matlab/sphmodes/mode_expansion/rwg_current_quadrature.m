function [pos, w, J] = rwg_current_quadrature(V, Jc, sigma, freq, nq)
%RWG_CURRENT_QUADRATURE  Quadrature samples of a piecewise-linear (RWG) surface
%   current, for integrals INT_S J(r) . f(r) dS over a triangle mesh.
%
%   [pos, w, J] = rwg_current_quadrature(V, Jc, sigma, freq, nq)
%
%   A MoM solution with RWG basis functions gives, on each triangle, the sum of
%   its three RWG functions weighted by their coefficients. That sum is linear in
%   position, with a slope set by its surface divergence:
%       J(r) = Jc + (div_s J / 2) (r - rc),     rc = triangle centroid,
%   and continuity, div_s J + j omega sigma = 0 (e^{+j omega t}), gives
%       J(r) = Jc - (j omega sigma / 2) (r - rc).
%   (FEKO prints Jc, the value at the centroid, and sigma, the triangle's surface
%   charge density; this form reproduces FEKO's printed corner-point |J|.)
%   The same holds for magnetic currents with the magnetic charge density.
%
%   V     : (N x 3 x 3) triangle vertices (triangle, xyz, vertex 1..3), m
%   Jc    : (N x 3) complex current density at the centroids
%   sigma : (N x 1) complex surface charge density, or [] to treat J as constant
%           on each triangle (the slope term is then dropped)
%   freq  : frequency in Hz
%   nq    : quadrature points per triangle: 1 (centroid, degree 1),
%           3 (degree 2) or 7 (Dunavant, degree 5)
%
%   pos   : (N*nq x 3) sample points, w : (N*nq x 1) weights (m^2, summing to the
%           triangle areas), J : (N*nq x 3) current at the sample points.
%   Pass them to compute_mode_coeffs_currents(pos, w, J, ...).

switch nq
    case 1
        L = [1 1 1]/3;  wt = 1;
    case 3
        L = [2/3 1/6 1/6; 1/6 2/3 1/6; 1/6 1/6 2/3];  wt = [1 1 1]/3;
    case 7      % Dunavant degree-5 rule
        a1 = 0.059715871789770; b1 = 0.470142064105115;
        a2 = 0.797426985353087; b2 = 0.101286507323456;
        L = [1/3 1/3 1/3; a1 b1 b1; b1 a1 b1; b1 b1 a1; a2 b2 b2; b2 a2 b2; b2 b2 a2];
        wt = [0.225, 0.132394152788506*[1 1 1], 0.125939180544827*[1 1 1]];
    otherwise
        error('nq must be 1, 3 or 7');
end
N  = size(V, 1);
P1 = V(:,:,1); P2 = V(:,:,2); P3 = V(:,:,3);
rc = (P1 + P2 + P3)/3;
A  = 0.5*sqrt(sum(cross(P2 - P1, P3 - P1, 2).^2, 2));
slope = zeros(N, 1);
if ~isempty(sigma), slope = -1j*2*pi*freq*sigma(:)/2; end
nqp = size(L, 1);
pos = zeros(N*nqp, 3); w = zeros(N*nqp, 1); J = zeros(N*nqp, 3);
for q = 1:nqp
    r = L(q,1)*P1 + L(q,2)*P2 + L(q,3)*P3;
    idx = (q-1)*N + (1:N);
    pos(idx,:) = r;
    w(idx)     = wt(q)*A;
    J(idx,:)   = Jc + slope.*(r - rc);
end
end
