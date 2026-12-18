function [G_phi, G_theta] = Spherical_Mode_Field_Transverse(l, m, prop_dir, THETA, PHI, kr, method)
%SPHERICAL_MODE_FIELD_TRANSVERSE  r times the purely transverse vector spherical wave
%   function Gamma_lm (no radial component; see Spherical_Mode_Field_Longitudinal
%   for Lambda_lm), in the conventions of "Spherical-Waveguide Modes"
%   (modal_expansion_in_terms_of_currents):
%
%     r*Gamma_lm^(+-) = rhat x grad_{theta,phi} psi_lm^(+-)
%                     = hbar_l^(+-)(kr) * ( phihat dYbar/dtheta
%                                         - thetahat (1/sin theta) dYbar/dphi )
%
%   (rhat x thetahat = phihat, rhat x phihat = -thetahat.)  No (+-j) factor,
%   so the standing wave Gamma^(0) = (Gamma^(+) + (-1)^(l+1) Gamma^(-))/2 is
%   simply hbar^(0) in place of hbar^(+-), and the standing wave singular at the
%   origin, Gamma^(-1) = (j/2)(Gamma^(+) - (-1)^(l+1) Gamma^(-)), is hbar^(-1) =
%   yhat_l/j^(l+1) in place of hbar^(+-).
%
%   Fields:  TM:  E = sqrt(eta0)*b*Lambda,   H = -(1/sqrt(eta0))*b*Gamma
%            TE:  E = sqrt(eta0)*b*Gamma,    H =  (1/sqrt(eta0))*b*Lambda
%   (Lambda: see Spherical_Mode_Field_Longitudinal, which documents the radial functions
%   and harmonics.)
%
%   prop_dir : 2 or "+" outgoing, 1 or "-" incoming, 0 or "0" standing,
%              -1 or "-1" standing singular at the origin (3: same, old numbering)
%   method (optional): 'numeric' (default) or 'symbolic'.
%   Outputs G_phi, G_theta are the components of r*Gamma_lm, ordered
%   (phi, theta); Gamma has no radial component.

if nargin < 7, method = 'numeric'; end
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
    case 0, R = sphericalRicatti_j(l,kr) ./ jl1;
    case 1, R = sphericalRicatti_h(l,1,kr) .* jl1;
    case 2, R = sphericalRicatti_h(l,2,kr) ./ jl1;
    case {-1, 3}, R = sphericalRicatti_y(l,kr) ./ jl1;      % hbar^(-1), singular at r = 0
    otherwise
        error('prop_dir should be 0 (standing), 1 / "-" (incoming), 2 / "+" (outgoing) or -1 (singular standing)')
end

[gY_th, gY_ph] = gradYlm(l, m, THETA, PHI, 0, method);   % grad Ybar_lm

G_theta = -R .* gY_ph;
G_phi   =  R .* gY_th;
end
