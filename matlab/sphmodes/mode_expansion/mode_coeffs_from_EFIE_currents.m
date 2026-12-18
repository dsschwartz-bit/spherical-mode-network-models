function [bTM, bTE, out] = mode_coeffs_from_EFIE_currents(ant, f, lmax, varargin)
%MODE_COEFFS_FROM_EFIE_CURRENTS  Spherical-mode coefficients b^(TM), b^(TE) from the
%   currents of the MATLAB_EFIE frequency-domain MoM.
%
%   [bTM, bTE, out] = mode_coeffs_from_EFIE_currents(ant, f, lmax)
%   [...] = mode_coeffs_from_EFIE_currents(ant, f, lmax, 'EFIERoot', folder, 'FeedPort', p)
%   [...] = mode_coeffs_from_EFIE_currents(C, [], lmax)    % C from ReadEFIE_currents (no new solve)
%
%   Reads the currents with ReadEFIE_currents (whole structure, symmetry and
%   ground images included, per volt at each port with the others shorted) and
%   evaluates the reciprocity integral of "Spherical-Waveguide Modes" with
%   compute_mode_coeffs_currents. With symmetry planes in the design, only the
%   solved part's currents are integrated and the images are applied through
%   the modes' parity (ReadEFIE_currents 'Images', "symmetry", the default).
%   The wire currents are integrated along each
%   segment (linear current, 8-point Gauss) and the RWG sheet currents at the
%   sheet quadrature points, so no far field is formed.
%
%   ant  : MATLAB_EFIE design struct (antenna_design)
%   f    : (1 x nf) frequencies in 1/ant.time_unit (e.g. GHz for TimeUnit "ns")
%   lmax : highest mode order (required); every TM and TE l = 1..lmax, m = -l..l
%   Options as ReadEFIE_currents.
%
%   bTM, bTE : (lmax x 2 lmax+1 x P x nf), rows l, columns m = -lmax..lmax, NaN
%              for |m| > l: the same layout and convention as MATLAB_EFIE's
%              antenna_spherical_modes (psiTM, psiTE) and this toolbox's psi.
%   out      : the ReadEFIE_currents struct without the moments, plus .time (s),
%              .lval, .mval, .Prad (P x nf, W per V^2: 1/2 SUM |b|^2 of the antenna
%              and its images), .Prad_physical (= .Prad/power_div: over a ground
%              plane the power radiated into the physical half space), .kR (1 x nf)
%
%   See also ReadEFIE_currents, compute_mode_coeffs_currents, mode_coeffs_from_FEKO_currents.

assert(nargin >= 3 && ~isempty(lmax), 'Give lmax, the highest mode order l: mode_coeffs_from_EFIE_currents(ant, f, lmax).');
t0 = tic;
if isstruct(ant) && isfield(ant, 'moment')
    C = ant;                                          % already read
else
    C = ReadEFIE_currents(ant, f, varargin{:});
end
nf = numel(C.freq);  P = numel(C.port_names);  N = size(C.pos, 1);
bTM = nan(lmax, 2*lmax + 1, P, nf);  bTE = bTM;  Prad = zeros(P, nf);  kR = zeros(1, nf);
pool = gcp('nocreate');  workers = 0;  if ~isempty(pool), workers = pool.NumWorkers; end   % an open pool only
pos = C.pos;  mom = C.moment;  freq = C.freq;  csym = C.sym;
parfor (i = 1:nf, workers)                       % every port at once: the mode functions once per frequency
    [tm, te, info] = compute_mode_coeffs_currents(pos, ones(N, 1), mom(:, :, :, i), [], freq(i), lmax, csym);
    bTM(:, :, :, i) = tm;  bTE(:, :, :, i) = te;  Prad(:, i) = info.Prad(:);  kR(i) = info.kR;
end
out = rmfield(C, 'moment');
out.time = toc(t0);  out.lval = (1:lmax).';  out.Prad_physical = Prad/C.power_div;  out.mval = -lmax:lmax;  out.Prad = Prad;  out.kR = kR;
end
