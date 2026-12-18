% TEST_LAMBDA_GAMMA  Checks Spherical_Mode_Field_Longitudinal (r*Lambda) and
% Spherical_Mode_Field_Transverse(r*Gamma) against the formulas of "Spherical-Waveguide
% Modes" (modal_expansion_in_terms_of_currents), implemented independently
% here (finite Riccati-Hankel sum, legendre() without the CS phase, finite-
% difference gradients), for the outgoing (+), incoming (-), standing (0) and
% singular standing (-1) waves. Also checks the standing-wave combinations, the
% Wronskian used in the reciprocity derivation, the legacy jrF relation, and
% the orthonormality of the angular parts. Errors if a check fails.

here = fileparts(mfilename('fullpath'));
run(fullfile(here, '..', 'setup.m'));   % adds matlab/ and third_party/
hp = @(l,x) exp(-1j*x).*sum(arrayfun(@(n) factorial(l+n)/factorial(l-n)/factorial(n)./( 2j*x).^n, 0:l));
hm = @(l,x) exp(+1j*x).*sum(arrayfun(@(n) factorial(l+n)/factorial(l-n)/factorial(n)./(-2j*x).^n, 0:l));
h0 = @(l,x) 0.5*(hp(l,x) + (-1)^(l+1)*hm(l,x));
hy = @(l,x) 0.5j*(hp(l,x) - (-1)^(l+1)*hm(l,x));   % hbar^(-1) = yhat/j^(l+1), singular at r = 0
dx = @(f,x) (f(x+1e-6) - f(x-1e-6))/2e-6;
Pn = @(l,m,th) subsref(legendre(l,cos(th)), struct('type','()','subs',{{abs(m)+1,':'}}))*(-1)^abs(m);
Nn = @(l,m) sqrt((l+0.5)/(l*(l+1))*factorial(l-abs(m))/factorial(l+abs(m)));
Am = @(m,ph) (m<0)*sin(-m*ph)/sqrt(pi) + (m==0)/sqrt(2*pi) + (m>0)*cos(m*ph)/sqrt(pi);
Yb = @(l,m,th,ph) Nn(l,m)*Pn(l,m,th).*Am(m,ph);

th = 0.7; ph = 1.1; kr = 2.3; e = 1e-6;
tol_fd = 1e-6;     % finite-difference checks (relative)
tol    = 1e-12;    % exact identities (relative)
dirs = {"+", "-", "0", "-1"};  rad = {@(l,x)hp(l,x), @(l,x)hm(l,x), @(l,x)h0(l,x), @(l,x)hy(l,x)};  sg = [1 -1 1 1];
worst_fd = 0; worst = 0;
for l = 1:5
    for m = -l:l
        Y   = Yb(l,m,th,ph);
        gth = (Yb(l,m,th+e,ph) - Yb(l,m,th-e,ph))/2/e;
        gph = (Yb(l,m,th,ph+e) - Yb(l,m,th,ph-e))/2/e/sin(th);
        for q = 1:4
            f = @(x) rad{q}(l,x);  jj = sg(q)*1j;
            Lref = [l*(l+1)/(jj*kr)*f(kr)*Y, dx(f,kr)/jj*gth, dx(f,kr)/jj*gph];  % [r th ph]
            Gref = [-f(kr)*gph, f(kr)*gth];                                     % [th ph]
            [Fp,Ft,Fr] = Spherical_Mode_Field_Longitudinal(l,m,dirs{q},th,ph,kr);
            [Gp,Gt]    = Spherical_Mode_Field_Transverse(l,m,dirs{q},th,ph,kr);
            s = max(abs([Lref Gref])) + eps;
            worst_fd = max(worst_fd, max(abs([Fr Ft Fp Gt Gp] - [Lref Gref]))/s);
        end
        % standing-wave combinations
        [Lp_p,Lt_p,Lr_p] = Spherical_Mode_Field_Longitudinal(l,m,"+",th,ph,kr);
        [Lp_m,Lt_m,Lr_m] = Spherical_Mode_Field_Longitudinal(l,m,"-",th,ph,kr);
        [Lp_0,Lt_0,Lr_0] = Spherical_Mode_Field_Longitudinal(l,m,"0",th,ph,kr);
        [Gp_p,Gt_p] = Spherical_Mode_Field_Transverse(l,m,"+",th,ph,kr);
        [Gp_m,Gt_m] = Spherical_Mode_Field_Transverse(l,m,"-",th,ph,kr);
        [Gp_0,Gt_0] = Spherical_Mode_Field_Transverse(l,m,"0",th,ph,kr);
        s = max(abs([Lp_p Lt_p Lr_p Gp_p Gt_p])) + eps;
        worst = max(worst, max(abs([Lp_0 Lt_0 Lr_0] - ([Lp_p Lt_p Lr_p] - (-1)^(l+1)*[Lp_m Lt_m Lr_m])/2))/s);
        worst = max(worst, max(abs([Gp_0 Gt_0] - ([Gp_p Gt_p] + (-1)^(l+1)*[Gp_m Gt_m])/2))/s);
        % singular standing wave: Lambda^(-1) = (j/2)(Lambda^+ + (-1)^(l+1) Lambda^-),
        %                         Gamma^(-1)  = (j/2)(Gamma^+  - (-1)^(l+1) Gamma^-)
        [Lp_y,Lt_y,Lr_y] = Spherical_Mode_Field_Longitudinal(l,m,"-1",th,ph,kr);
        [Gp_y,Gt_y]      = Spherical_Mode_Field_Transverse(l,m,"-1",th,ph,kr);
        worst = max(worst, max(abs([Lp_y Lt_y Lr_y] - 0.5j*([Lp_p Lt_p Lr_p] + (-1)^(l+1)*[Lp_m Lt_m Lr_m])))/s);
        worst = max(worst, max(abs([Gp_y Gt_y] - 0.5j*([Gp_p Gt_p] - (-1)^(l+1)*[Gp_m Gt_m])))/s);
        % old numbering 3 = -1; legacy Spherical_Mode_Field(...,3,...) = -r*Lambda^(-1)
        [Lp_3,Lt_3,Lr_3] = Spherical_Mode_Field_Longitudinal(l,m,3,th,ph,kr);
        [jp3,jt3,jr3]    = Spherical_Mode_Field (l,m,3,th,ph,kr);
        worst = max(worst, max(abs([Lp_3 Lt_3 Lr_3] - [Lp_y Lt_y Lr_y]))/s);
        worst = max(worst, max(abs([jp3 jt3 jr3] + [Lp_y Lt_y Lr_y]))/s);
        % legacy jrF = (+j, -j, +j) * r*Lambda
        for q = 1:3
            pd = [2 1 0];
            [Fp,Ft,Fr] = Spherical_Mode_Field_Longitudinal(l,m,pd(q),th,ph,kr);
            [jp,jt,jr] = Spherical_Mode_Field (l,m,pd(q),th,ph,kr);
            worst = max(worst, max(abs([jp jt jr] - sg(q)*1j*[Fp Ft Fr]))/s);
        end
    end
    % Wronskian W{hbar^(-), hbar^(+)} = -2j (reciprocity derivation)
    W = hm(l,kr)*dx(@(x)hp(l,x),kr) - dx(@(x)hm(l,x),kr)*hp(l,kr);
    worst_fd = max(worst_fd, abs(W + 2j)/2);
end
fprintf('Lambda/Gamma vs document formulas (finite differences): max rel err %.2e\n', worst_fd);
fprintf('standing-wave, legacy jrF identities:                  max rel err %.2e\n', worst);
assert(worst_fd < tol_fd, 'Lambda/Gamma disagree with the document formulas');
assert(worst    < tol,    'standing-wave or legacy jrF identity failed');

% orthonormality of the angular parts on the sphere (far field of + modes):
%   int (r*Lambda_t)·conj(r*Lambda_t) dOmega = |hbar'|^2 delta,  Lambda_t . Gamma = 0
th = linspace(0,pi,181).'; ph = linspace(0,2*pi,361); [PH,TH] = meshgrid(ph,th);
modes = [1 0; 1 1; 2 -1; 2 2; 3 0; 3 -3];  n = size(modes,1);
Gr = zeros(n); X = zeros(n);
for a = 1:n
    [Fpa,Fta] = Spherical_Mode_Field_Longitudinal(modes(a,1),modes(a,2),"+",TH,PH,kr);
    [Gpa,Gta] = Spherical_Mode_Field_Transverse(modes(a,1),modes(a,2),"+",TH,PH,kr);
    for b = 1:n
        [Fpb,Ftb] = Spherical_Mode_Field_Longitudinal(modes(b,1),modes(b,2),"+",TH,PH,kr);
        [Gpb,Gtb] = Spherical_Mode_Field_Transverse(modes(b,1),modes(b,2),"+",TH,PH,kr);
        I  = @(z) trapz(ph, trapz(th, z.*sin(TH), 1), 2);
        Gr(a,b) = I(Gpa.*conj(Gpb) + Gta.*conj(Gtb)) / abs(hp(modes(a,1),kr)*hp(modes(b,1),kr));
        X(a,b)  = I(Fpa.*conj(Gpb) + Fta.*conj(Gtb));
    end
end
fprintf('Gamma Gram matrix vs identity: %.2e;  max |<Lambda_t, Gamma>|: %.2e\n', max(abs(Gr - eye(n)),[],'all'), max(abs(X),[],'all'));
assert(max(abs(Gr - eye(n)),[],'all') < 1e-3, 'Gamma angular parts are not orthonormal');
assert(max(abs(X),[],'all') < 1e-3, 'Lambda and Gamma are not orthogonal');
disp('test_Lambda_Gamma: all checks passed');
