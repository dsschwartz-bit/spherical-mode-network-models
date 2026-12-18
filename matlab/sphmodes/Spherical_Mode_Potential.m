function Psi_lm = Spherical_Mode_Potential(l,m,prop_dir,THETA,PHI,kr,method)
%SPHERICAL_MODE_POTENTIAL  Scalar (Debye) potential of spherical mode (l,m).
%   Psi_lm = Spherical_Mode_Potential(l,m,prop_dir,THETA,PHI,kr,method) returns
%       R_l(kr) * Y_lm(THETA,PHI) / sqrt(l(l+1))
%   with Y_lm the tesseral harmonic (TesseralHarmonic).
%   This is psi_lm of "Spherical-Waveguide Modes" divided by sqrt(l(l+1))
%   (Y_lm here is not divided by sqrt(l(l+1))). prop_dir selects the
%   phase-normalised Riccati function R_l(kr) (exp(+jwt) convention):
%       2 : kr h_l^(2)(kr) / j^(l+1)    hbar^(+), outgoing
%       1 : j^(l+1) * kr h_l^(1)(kr)    hbar^(-) = hhat^(1)/(-j)^(l+1), incoming
%       0 : kr j_l(kr) / j^(l+1)        hbar^(0), standing, regular at the origin
%      -1 : kr y_l(kr) / j^(l+1)        hbar^(-1), standing, singular at the origin
%           (3 is accepted for -1)
%   Before Dec 2026, 0 and 3 used j^(l+1) in place of 1/j^(l+1), a factor
%   (-1)^(l+1); no workflow in this repository uses them.
%   THETA, PHI in radians (same-size arrays); kr = k*r.
%   method (optional): how the Legendre function is evaluated, 'numeric'
%   (default; normalised recursion) or 'symbolic' (exact expressions from
%   the Mathematica tables up to l = 11, symbolic beyond). See
%   NormalizedLegendre.
%
%   See also Spherical_Mode_Field_Longitudinal, Spherical_Mode_Field_Transverse,
%   TesseralHarmonic.
if nargin < 7, method = 'numeric'; end

j_l_1=1j.^(l+1);
switch prop_dir
    case 0 
        Rl_kr = sphericalRicatti_j(l,kr)./(j_l_1) ;
    case 1
        Rl_kr = sphericalRicatti_h(l,1,kr).*(j_l_1) ;
    case 2
        Rl_kr = sphericalRicatti_h(l,2,kr)./(j_l_1) ;
    case {-1, 3}
        Rl_kr = sphericalRicatti_y(l,kr)./(j_l_1) ;
    otherwise
        error("propagation direction should be 0 for standing (at origin), 1 for incoming, or 2 for outgoing")
end

Psi_lm = Rl_kr.*TesseralHarmonic(l,m,THETA,PHI,method)/sqrt(l*(l+1));

end