function [jrFlm_phi,jrFlm_theta,jrFlm_r] = Spherical_Mode_Field(l,m,prop_dir,THETA,PHI,kr,method)
%SPHERICAL_MODE_FIELD  Legacy "jrF" vector spherical wave function, kept for
%   older scripts. New code should call Spherical_Mode_Field_Longitudinal (r*Lambda_lm)
%   and Spherical_Mode_Field_Transverse(r*Gamma_lm), which follow the conventions of
%   "Spherical-Waveguide Modes" (modal_expansion_in_terms_of_currents).
%
%   jrF is r*Lambda without the 1/(+-j) factor:
%     prop_dir 2 (outgoing, +):  jrF = +j * r*Lambda^(+)
%     prop_dir 1 (incoming, -):  jrF = -j * r*Lambda^(-)
%     prop_dir 0 (standing)   :  jrF = +j * r*Lambda^(0)
%     prop_dir 3 (y-type)     :  jrF = -r*Lambda^(-1)   (radial function
%                                 j*yhat_l/j^(l+1) = j*hbar^(-1))
%   i.e. components [phi, theta, r] = [R' dY_phi, R' dY_theta, sqrt(l(l+1)) R/kr Y]
%   with Y the tesseral harmonic, dY = gradYlm and R the radial function
%   (j^(l+1) kr h^(1), kr h^(2)/j^(l+1), kr j/j^(l+1), j kr y/j^(l+1) for 1, 2, 0, 3).
%   Outputs for prop_dir 1 and 2 (the ones the workflows use) are unchanged.
%   Before Dec 2026, prop_dir 0 used j^(l+1) kr j_l (a factor (-1)^(l+1)
%   from now) and 3 used j^(l+1) kr y_l.
%
% method (optional): 'numeric' (default) or 'symbolic'; see NormalizedLegendre.
if nargin < 7, method = 'numeric'; end

if (isnumeric(prop_dir) && prop_dir == 1) || (~isnumeric(prop_dir) && strcmp(char(prop_dir),'-'))
    jpm = -1j;
elseif isnumeric(prop_dir) && prop_dir == 3
    jpm = -1;                 % old y-type: j*hbar^(-1) with no 1/j factor = -r*Lambda^(-1)
else
    jpm = 1j;
end
[F_phi, F_theta, F_r] = Spherical_Mode_Field_Longitudinal(l,m,prop_dir,THETA,PHI,kr,method);
jrFlm_r     = jpm*F_r;
jrFlm_theta = jpm*F_theta;
jrFlm_phi   = jpm*F_phi;
end
