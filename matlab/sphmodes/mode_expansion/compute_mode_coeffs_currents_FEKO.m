function cu = compute_mode_coeffs_currents_FEKO(src, config_name, Freq, lval, mval, L, M, use_currents_method, quadrature, label)
%COMPUTE_MODE_COEFFS_CURRENTS_FEKO  TM/TE mode coefficients from the FEKO surface currents, for the workflows.
%   cu = compute_mode_coeffs_currents_FEKO(src, config_name, Freq, lval, mval,
%        L, M, use_currents_method, quadrature, label)
%   Workflow adapter of mode_coeffs_from_FEKO_currents, in the same form as
%   compute_mode_coeffs_nearfield / _farfield / _Q: coefficients on the
%   workflow's (lval, mval, Freq) grid, NaN where not available.
%
%   The coefficients come from the reciprocity integral of the currents with
%   the regular standing waves (see compute_mode_coeffs_currents) and are the
%   outgoing coefficients b^(TM), b^(TE) of the radiated field, the same
%   quantity as the near-field psiTM/psiTE, for the same FEKO excitation.
%
%   src         : path of the FEKO .out file, or the res array already returned
%                 by mode_coeffs_from_FEKO_currents (to read a large file once
%                 for several ports)
%   config_name : FEKO configuration whose currents are used; "" takes the
%                 solutions that are not plane-wave excitations (single-port
%                 workflow). If several solutions remain at one frequency, the
%                 first is used and a note is printed.
%   Freq        : (1 x numf) frequencies (Hz) of the workflow; matched to the
%                 current tables to 1e-6 relative
%   lval, mval, L, M : the workflow's mode-index grids
%   use_currents_method : if false, return at once with cu.available = false
%   quadrature  : 7 (default), 3 or 1 points per triangle (see
%                 mode_coeffs_from_FEKO_currents)
%   label       : name used in printed messages (e.g. the port name)
%
%   Needs a FEKO currents request on the metallic triangles, printed to the
%   .out file (with the surface charges, for the RWG quadrature). Over an
%   infinite ground plane the image currents are included (the expansion of the
%   antenna and its image, see mode_coeffs_from_FEKO_currents). Wire-segment
%   currents are not handled.
%
% Returns struct cu:
%   .available     - currents found for at least one workflow frequency
%   .psiTM, .psiTE - (L x M x numf) coefficients; NaN where not available
%   .Prad          - (numf x 1) radiated power 1/2 SUM |b|^2 (W)
%   .found         - (1 x numf) logical, frequencies with currents
%   .quadrature    - points per triangle used
%
% See also mode_coeffs_from_FEKO_currents, compute_mode_coeffs_currents,
% ReadFEKOout_currents, compute_mode_coeffs_nearfield.

if nargin < 9 || isempty(quadrature), quadrature = 7; end
if nargin < 10 || isempty(label), label = ""; end
numf = numel(Freq);
cu = struct('available', false, 'psiTM', nan(L,M,numf), 'psiTE', nan(L,M,numf), ...
    'Prad', nan(numf,1), 'found', false(1,numf), 'quadrature', NaN);
if ~use_currents_method, return, end
tag = "compute_mode_coeffs_currents_FEKO";
if strlength(label) > 0, tag = tag + " (" + label + ")"; end

if isstring(src) || ischar(src)
    if ~isfile(src)
        fprintf('%s: %s not found -- currents method skipped.\n', tag, src); return
    end
    txt = fileread(src);
    if ~contains(txt, 'CURRENT DENSITY VECTOR ON TRIANGLES')
        fprintf('%s: no current tables in %s (add a currents request printed to the .out file) -- currents method skipped.\n', tag, src); return
    end
    clear txt
    res = mode_coeffs_from_FEKO_currents(src, max(lval), 'Quadrature', quadrature);
else
    res = src;
end
if isempty(res)
    fprintf('%s: no current solutions -- currents method skipped.\n', tag); return
end

% solutions of the requested configuration (or the non-plane-wave ones)
if strlength(string(config_name)) > 0
    keep = strtrim([res.configuration]) == strtrim(string(config_name));
else
    keep = ~contains(upper([res.excitation]), "PLANE");
end
res = res(keep);
if isempty(res)
    if strlength(string(config_name)) > 0
        fprintf('%s: no currents for configuration "%s" -- currents method skipped.\n', tag, config_name);
    else
        fprintf('%s: only plane-wave current solutions in the file -- currents method skipped.\n', tag);
    end
    return
end

[okm, im] = ismember(mval, res(1).mval);
[okl, il] = ismember(lval, res(1).lval);
assert(all(okm) && all(okl), 'compute_mode_coeffs_currents_FEKO: mode grid mismatch.');
fr = [res.freq];
multi = false;
for f = 1:numf
    j = find(abs(fr - Freq(f)) <= 1e-6*abs(Freq(f)));
    if isempty(j), continue, end
    if numel(j) > 1, multi = true; end
    r = res(j(1));
    cu.psiTM(:,:,f) = r.bTM(il, im);
    cu.psiTE(:,:,f) = r.bTE(il, im);
    cu.Prad(f) = r.Prad;
    cu.found(f) = true;
    cu.quadrature = r.quadrature;
end
cu.available = any(cu.found);
if multi
    fprintf('%s: several current solutions at one frequency (configurations: %s) -- using the first.\n', ...
        tag, strjoin(unique([res.configuration]), ', '));
end
if ~cu.available
    fprintf('%s: the current tables have none of the workflow frequencies -- currents method skipped.\n', tag);
elseif ~all(cu.found)
    fprintf('%s: currents at %d of %d frequencies; the others are NaN.\n', tag, nnz(cu.found), numf);
end
end
