function Plm = Tesseral_Plm(l,m,THETA,method)
%TESSERAL_PLM  Normalised associated Legendre function of a tesseral harmonic.
%   Plm = Tesseral_Plm(l,m,THETA,method) returns
%       sqrt((l+1/2)(l-|m|)!/(l+|m|)!) * P_l^|m|(cos THETA)
%   without the Condon-Shortley phase, so that int_0^pi Plm^2 sin(theta)
%   dtheta = 1. This is the theta factor of TesseralHarmonic; Tesseral_Phim
%   is the phi factor. THETA (radians) may be any array; returns 0 if |m| > l.
%
%   method (optional): how the Legendre function is evaluated, 'numeric'
%   (default; normalised recursion) or 'symbolic' (exact expressions from
%   the Mathematica tables up to l = 11, symbolic beyond). See
%   NormalizedLegendre.
%
%   See also TesseralHarmonic, Tesseral_Phim, gradYlm, NormalizedLegendre.
if nargin < 4, method = 'numeric'; end
if abs(m)>l
    Plm=0;
else
    Plm = NormalizedLegendre(l, m, THETA, method);
end

end