% Checks the 'numeric' and 'symbolic' options of gradYlm, TesseralHarmonic,
% Spherical_Mode_Field_Longitudinal, Spherical_Mode_Field_Transverse and Spherical_Mode_Potential. Errors if a check fails.
here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup.m'));   % adds matlab/ and third_party/

theta = linspace(0, pi, 181);            % includes both poles
phi   = linspace(0, 2*pi, 25);
[PHI, THETA] = meshgrid(phi, theta);
kr = 15;
maxdiff = @(a,b) max(abs(a(:) - b(:)));   % max() skips NaN, so check separately

%% Recursion against the symbolic tables, every mode up to l = 11
worst = struct('Ylm', 0, 'grad', 0, 'field', 0, 'potential', 0);
for l = 1:11
    for m = -l:l
        worst.Ylm = max(worst.Ylm, maxdiff( ...
            TesseralHarmonic(l, m, THETA, PHI, 'symbolic'), TesseralHarmonic(l, m, THETA, PHI)));

        [at, ap] = gradYlm(l, m, THETA, PHI, 0, 'symbolic');
        [bt, bp] = gradYlm(l, m, THETA, PHI, 0);
        assert(~anynan([at ap bt bp]));
        worst.grad = max([worst.grad, maxdiff(at, bt), maxdiff(ap, bp)]);

        for d = 1:2
            [ap, at, ar] = Spherical_Mode_Field_Longitudinal(l, m, d, THETA, PHI, kr, 'symbolic');
            [bp, bt, br] = Spherical_Mode_Field_Longitudinal(l, m, d, THETA, PHI, kr);
            [gp, gt] = Spherical_Mode_Field_Transverse(l, m, d, THETA, PHI, kr, 'symbolic');
            [hp, ht] = Spherical_Mode_Field_Transverse(l, m, d, THETA, PHI, kr);
            assert(~anynan([gp gt hp ht]));
            assert(~anynan([at ap ar bt bp br]));
            worst.field = max([worst.field, maxdiff(at,bt), maxdiff(ap,bp), maxdiff(ar,br), maxdiff(gt,ht), maxdiff(gp,hp)]);
            worst.potential = max(worst.potential, maxdiff( ...
                Spherical_Mode_Potential(l, m, d, THETA, PHI, kr, 'symbolic'), ...
                Spherical_Mode_Potential(l, m, d, THETA, PHI, kr)));
        end
    end
end
disp(worst);
assert(all(structfun(@(v) v < 1e-11, worst)), 'Table and recursive results differ');

%% Recursion against MATLAB's legendre, every order
worstLeg = 0;
for l = [0 1 12 20 40 100]
    P = legendre(l, cos(theta), 'norm');
    for m = 0:l
        worstLeg = max(worstLeg, maxdiff(NormalizedLegendre(l, m, theta), P(m+1,:)));
    end
end
fprintf('Recursion vs legendre, l up to 100: %.1e\n', worstLeg);
assert(worstLeg < 1e-10);

%% High l against the symbolic hypergeometric form (Symbolic Math Toolbox)
% P̄_l^m = c*sin(th)^m * 2F1(m-l, m+l+1; m+1; (1-cos(th))/2). The derivative
% is taken symbolically and evaluated in 50-digit arithmetic.
syms t
tq = [0.02 0.3 1.1 pi/2 2.5 3.1];
worstHyp = 0;
for l = [15 25 40]
    for m = [0 1 2 round(l/2) l-1 l]
        c = sqrt((sym(l)+1/2)*factorial(sym(l+m))/factorial(sym(l-m)))/(sym(2)^m*factorial(sym(m)));
        P = c*sin(t)^m*hypergeom([m-l, m+l+1], m+1, (1-cos(t))/2);
        Pref = double(vpa(subs(P,         t, sym(tq,'f')), 50));
        Fref = double(vpa(subs(diff(P,t), t, sym(tq,'f')), 50));
        [Plm, Fth] = NormalizedLegendre(l, m, tq);
        worstHyp = max([worstHyp, maxdiff(Plm,Pref), maxdiff(Fth,Fref)/l]);
    end
end
fprintf('Recursion vs symbolic hypergeometric, l up to 40: %.1e\n', worstHyp);
assert(worstHyp < 1e-11);

%% 'symbolic' beyond the tables, through the public functions
worstSym = 0;  digitsBefore = digits;
for lm = [12 12 12 12 20 20 30; 0 1 -3 12 -1 7 25]
    l = lm(1);  m = lm(2);
    [at, ap] = gradYlm(l, m, THETA, PHI, 0, 'symbolic');
    [bt, bp] = gradYlm(l, m, THETA, PHI, 0);
    Ya = TesseralHarmonic(l, m, THETA, PHI, 'symbolic');
    Yb = TesseralHarmonic(l, m, THETA, PHI);
    assert(~anynan([at ap Ya]));
    worstSym = max([worstSym, maxdiff(at,bt), maxdiff(ap,bp), maxdiff(Ya,Yb)]);
end
fprintf('Symbolic beyond the tables vs recursion: %.1e\n', worstSym);
assert(worstSym < 1e-11 && digits == digitsBefore);
disp('All checks passed.');

function tf = anynan(x)
    tf = any(isnan(x(:)));
end