function [Plm, Ftheta] = NormalizedLegendre(l, m, THETA, method)
%NORMALIZEDLEGENDRE Normalised associated Legendre function of cos(THETA)
%   and its theta-derivative, for a single (l,m).
%
%   [Plm, Ftheta] = NormalizedLegendre(l, m, THETA, method)
%
%   method - 'numeric'  (default) normalised recursion in degree at fixed
%                       order
%            'symbolic' exact expressions: the precomputed (Wolfram) tables
%                       if they include l, otherwise the hypergeometric form
%                       built and simplified with the Symbolic Math Toolbox
%                       (slower; each (l,m) is built once, then cached)
%
%   Plm    - P̄_l^|m|(cos(THETA)), normalised as legendre(l,x,'norm'), no
%            Condon-Shortley phase. Same shape as THETA.
%   Ftheta - dP̄_l^|m|(cos(THETA))/dTHETA = -sin(THETA)*dP̄/dx
%
%   The recursion is used instead of FastLegendre_Plm because that sums an
%   explicit polynomial with large alternating terms, whose cancellation
%   loses accuracy quickly with l even when the coefficients are normalised.
%
%   The tables are FTheta_ADS_Discrete.txt and FPhi_ADS_Discrete.txt in
%   mathematica/tables. "clear NormalizedLegendre" clears the cached expressions.
%
%   See also gradYlm, TesseralHarmonic, legendre.

    if nargin < 4 || isempty(method), method = 'numeric'; end
    method = validatestring(method, {'numeric','symbolic'}, mfilename, 'method');
    m = abs(m);

    if strcmp(method, 'symbolic')
        tab = loadTables();
        if l <= tab.lMax
            [Plm, Ftheta] = fromTable(tab, l, m, THETA);
        else
            [Plm, Ftheta] = fromHypergeom(l, m, THETA);
        end
        return
    end

    x = cos(THETA);
    s = abs(sin(THETA));
    Plm = recursion(l, m, x, s);
    if nargout < 2, return; end

    % Derivative from the neighbouring orders. There is no 1/sin(theta) to
    % cancel, so this also holds at and near the poles.
    if m == 0
        Ftheta = -sqrt(l*(l+1)) * recursion(l, 1, x, s);
    else
        Ftheta = ( sqrt((l+m)*(l-m+1)) * recursion(l, m-1, x, s) ...
                 - sqrt((l-m)*(l+m+1)) * recursion(l, m+1, x, s) ) / 2;
    end
    flip = sin(THETA) < 0;             % theta outside [0,pi]
    Ftheta(flip) = -Ftheta(flip);
end

function P = recursion(l, m, x, s)
% Start from P̄_m^m = sqrt((2m+1)!!/(2*(2m)!!)) * s^m and step the degree up
% to l. Every term is normalised, so nothing overflows.
    if m > l, P = zeros(size(x)); return; end
    P = sqrt(1/2) * ones(size(x));
    for k = 1:m
        P = P .* s * sqrt((2*k+1)/(2*k));
    end
    Pprev = zeros(size(x));
    for n = m+1:l
        a = sqrt((4*n^2 - 1) / (n^2 - m^2));
        b = sqrt(((n-1)^2 - m^2) / (4*(n-1)^2 - 1));
        Pnext = a * (x.*P - b*Pprev);
        Pprev = P;
        P     = Pnext;
    end
end

function [Plm, Ftheta] = fromTable(tab, l, m, THETA)
    idx    = l^2 + l + m + 1;      % file index is l^2+l+m, from 0
    Ftheta = tab.Ftheta{idx}(THETA) + zeros(size(THETA));
    Plm    = tab.Fphi{idx}(THETA) .* sin(THETA);   % Fphi = P̄/sin(theta)

    if m == 0   % Fphi contains csc(theta): use the limits at the poles
        Plm(THETA == 0)  = sqrt(l + 1/2);
        Plm(THETA == pi) = sqrt(l + 1/2) * (-1)^l;
    end
end

function [Plm, Ftheta] = fromHypergeom(l, m, THETA)
% P̄_l^m = c * sin(th)^m * 2F1(m-l, m+l+1; m+1; (1-cos(th))/2)
% This is the form in Legendre_Pnu_m.m after an Euler transformation, which
% replaces its ((1-x)/(1+x))^(m/2) factor, singular at theta = pi, by
% sin(th)^m. For integer l the 2F1 is a polynomial.
    persistent cache
    if isempty(cache), cache = containers.Map(); end
    key = sprintf('%d,%d', l, m);
    th  = sym('th', 'real');
    if ~isKey(cache, key)
        L = sym(l);  M = sym(m);
        c = sqrt((L + 1/2) * factorial(L+M) / factorial(L-M)) / (2^M * factorial(M));
        P = c * sin(th)^M * hypergeom([M-L, M+L+1], M+1, (1 - cos(th))/2);
        cache(key) = {simplify(P), simplify(diff(P, th))};
    end
    expr = cache(key);

    % The polynomial terms cancel heavily at high l, so evaluate with extra
    % digits and round to double at the end.
    [thq, ~, back] = unique(THETA(:));    % theta repeats along phi in a grid
    old     = digits(32 + l);
    restore = onCleanup(@() digits(old));
    q       = sym(thq, 'f');
    P       = double(vpa(subs(expr{1}, th, q)));
    F       = double(vpa(subs(expr{2}, th, q)));
    Plm     = reshape(P(back), size(THETA));
    Ftheta  = reshape(F(back), size(THETA));
end

function tab = loadTables()
    persistent cache
    if isempty(cache)
        here   = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'mathematica', 'tables');
        Ftheta = parseTable(fullfile(here, 'FTheta_ADS_Discrete.txt'));
        Fphi   = parseTable(fullfile(here, 'FPhi_ADS_Discrete.txt'));
        lMax   = sqrt(numel(Ftheta)) - 1;
        assert(numel(Ftheta) == numel(Fphi) && lMax == round(lMax) && ...
               ~any(cellfun(@isempty, [Ftheta, Fphi])), ...
               'NormalizedLegendre:BadTable', ...
               'The F_theta/F_phi tables in %s are incomplete.', here);
        cache = struct('Ftheta', {Ftheta}, 'Fphi', {Fphi}, 'lMax', lMax, 'dir', here);
    end
    tab = cache;
end

function F = parseTable(file)
% Each data line is "<index> <expression in theta>"
    tok = regexp(fileread(file), '^(\d+)[ \t]+(\S[^\r\n]*)', 'tokens', 'lineanchors');
    F = cell(1, numel(tok));
    for k = 1:numel(tok)
        expr = strrep(tok{k}{2}, '**', '^');
        expr = regexprep(expr, '([*/^])', '.$1');   % elementwise
        F{str2double(tok{k}{1}) + 1} = str2func(['@(theta) ' expr]);
    end
end
