function [th_p, ph_p, Rrot, R] = link_directions(theta, phi, rot_angle, U)
%LINK_DIRECTIONS  Observation directions in the frame of the rotated Tx antenna.
%   [th_p, ph_p, Rrot, R] = link_directions(theta, phi, rot_angle, U)
%   theta, phi (rad): n directions;  rot_angle (rad) about the axis U: rotation R (3 x 3) of the antenna.
%   th_p, ph_p (n x 1): the directions in the antenna's own frame;  Rrot (2 x 2 x n): its (theta', phi') field components to the
%   (theta, phi) components at the observer, Cart2Sph(theta, phi) * R * Sph2Cart(theta', phi').
u = U(:)/norm(U);
K = [0 -u(3) u(2); u(3) 0 -u(1); -u(2) u(1) 0];
R = eye(3) + sin(rot_angle)*K + (1 - cos(rot_angle))*(K*K);               % Rodrigues
that = @(t, p) [cos(t)*cos(p); cos(t)*sin(p); -sin(t)];
phat = @(t, p) [-sin(p); cos(p); 0];
n = numel(theta);  th_p = zeros(n, 1);  ph_p = th_p;  Rrot = zeros(2, 2, n);
poletol = 1e-9;                % gradYlm finds the poles by exact equality: snap to them (sin(pi) = 1.2e-16 would give 0*Inf noise)
for i = 1:n
    t = theta(i);  p = phi(i);
    if abs(sin(t)) < poletol, t = round(t/pi)*pi; end
    nb = R.'*[sin(t)*cos(p); sin(t)*sin(p); cos(t)];
    if hypot(nb(1), nb(2)) < poletol
        % a pole of the antenna's frame: phi' is undefined, so take the azimuth the observation direction's own theta-hat arrives with
        % (keeps Rrot a proper, continuous rotation)
        th_p(i) = (nb(3) < 0)*pi;  tb = R.'*that(t, p);
        if nb(3) >= 0, ph_p(i) = atan2(tb(2), tb(1)); else, ph_p(i) = atan2(-tb(2), -tb(1)); end
    else
        th_p(i) = acos(max(-1, min(1, nb(3))));  ph_p(i) = atan2(nb(2), nb(1));
    end
    Rrot(:, :, i) = [that(t, p).'; phat(t, p).']*R*[that(th_p(i), ph_p(i)), phat(th_p(i), ph_p(i))];
end
end
