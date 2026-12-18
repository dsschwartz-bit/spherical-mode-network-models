function [F_phi, F_theta, F_r] = Spherical_Mode_Field_Longitudinal(l, m, prop_dir, THETA, PHI, kr, method)
%SPHERICAL_MODE_FIELD_LONGITUDINAL  r times the vector spherical wave function Lambda_lm,
%   the mode function that carries the longitudinal (radial) field component.
%   Note: despite the name it also has transverse (theta, phi) components -
%   Lambda = radial part + gradient part; compare Spherical_Mode_Field_Transverse
%   (Gamma), which is purely transverse. Conventions of
%   "Spherical-Waveguide Modes" (modal_expansion_in_terms_of_currents):
%
%     r*Lambda_lm^(+-) = rhat * l(l+1)/((+-j) kr) * psi_lm^(+-)
%                      + d/d((+-j) kr) grad_{theta,phi} psi_lm^(+-)
%
%     psi_lm^(+-) = hbar_l^(+-)(kr) * Ybar_lm(theta,phi)
%
%   with e^{+j omega t}, the phase-normalised Riccati-Hankel functions
%     hbar_l^(+) = hhat_l^(2)/j^(l+1),  hbar_l^(-) = hhat_l^(1)/(-j)^(l+1),
%     hbar_l^(0) = jhat_l/j^(l+1) = (hbar^(+) + (-1)^(l+1) hbar^(-))/2,
%   and Ybar_lm the power-normalised tesseral harmonic (no Condon-Shortley
%   phase, m<0 sine, m>0 cosine, includes 1/sqrt(l(l+1))).
%
%   Standing wave:  Lambda^(0) = (Lambda^(+) - (-1)^(l+1) Lambda^(-))/2,
%   which works out to the same expression as Lambda^(+) with hbar^(0) in
%   place of hbar^(+) (the 1/(+j) factor is kept).
%   Standing wave singular at the origin (not used in the derivation):
%     hbar_l^(-1) = yhat_l/j^(l+1) = (j/2)(hbar^(+) - (-1)^(l+1) hbar^(-)),
%     Lambda^(-1) = (j/2)(Lambda^(+) + (-1)^(l+1) Lambda^(-)),
%   again Lambda^(+) with hbar^(-1) in place of hbar^(+).
%
%   Fields:  TM:  E = sqrt(eta0)*b*Lambda,   H = -(1/sqrt(eta0))*b*Gamma
%            TE:  E = sqrt(eta0)*b*Gamma,    H =  (1/sqrt(eta0))*b*Lambda
%   (Gamma: see Spherical_Mode_Field_Transverse.)
%
%   prop_dir : 2 or "+"  outgoing   hbar^(+), factor 1/(+j)
%              1 or "-"  incoming   hbar^(-), factor 1/(-j)
%              0 or "0"  standing   hbar^(0), factor 1/(+j)
%             -1 or "-1" singular   hbar^(-1) = yhat_l/j^(l+1), factor 1/(+j)
%              3         same as -1 (old numbering; the old Spherical_Mode_Field
%                        used 1j*yhat_l/j^(l+1) here)
%   method (optional): 'numeric' (default) or 'symbolic'; see NormalizedLegendre.
%
%   Outputs F_phi, F_theta, F_r are the components of r*Lambda_lm, ordered
%   (phi, theta, r) like Spherical_Mode_Field.
%
%   Relation to the older Spherical_Mode_Field ("jrF"):
%     jrF^(+) = +j*r*Lambda^(+),  jrF^(-) = -j*r*Lambda^(-),  jrF^(0) = +j*r*Lambda^(0),
%     jrF^(3) = -r*Lambda^(-1)

if nargin < 7, method = 'numeric'; end
[R, dR, pm] = local_radial(l, prop_dir, kr);

jpm = pm*1j;   % (+-j)

Y = TesseralHarmonic(l, m, THETA, PHI, method) / sqrt(l*(l+1));   % Ybar_lm
[gY_th, gY_ph] = gradYlm(l, m, THETA, PHI, 0, method);           % grad Ybar_lm

F_r     = (l*(l+1)) ./ (jpm*kr) .* R .* Y;
F_theta = (dR ./ jpm) .* gY_th;
F_phi   = (dR ./ jpm) .* gY_ph;
end

function [R, dR, pm] = local_radial(l, prop_dir, kr)
% Phase-normalised Riccati functions hbar_l(kr), their kr-derivatives,
% and the sign pm of the (+-j) factor in Lambda.
jl1 = 1j.^(l+1);
if isstring(prop_dir) || ischar(prop_dir)
    switch char(prop_dir)
        case '+', prop_dir = 2;
        case '-', prop_dir = 1;
        case '0', prop_dir = 0;
        case '-1', prop_dir = -1;
        otherwise, error('prop_dir must be "+", "-", "0" or "-1" (or 2, 1, 0, -1)');
    end
end
switch prop_dir
    case 0
        R  = sphericalRicatti_j(l,kr) ./ jl1;
        dR = sphericalRicatti_j_prime(l,kr) ./ jl1;          pm = +1;
    case 1
        R  = sphericalRicatti_h(l,1,kr) .* jl1;              % = hhat^(1)/(-j)^(l+1)
        dR = sphericalRicatti_h_prime(l,1,kr) .* jl1;        pm = -1;
    case 2
        R  = sphericalRicatti_h(l,2,kr) ./ jl1;
        dR = sphericalRicatti_h_prime(l,2,kr) ./ jl1;        pm = +1;
    case {-1, 3}
        R  = sphericalRicatti_y(l,kr) ./ jl1;                % hbar^(-1), singular at r = 0
        dR = sphericalRicatti_y_prime(l,kr) ./ jl1;          pm = +1;
    otherwise
        error('prop_dir should be 0 (standing), 1 / "-" (incoming), 2 / "+" (outgoing) or -1 (singular standing)')
end
end
