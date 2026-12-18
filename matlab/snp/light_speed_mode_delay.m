function tau = light_speed_mode_delay(a, port_pos, apply_ka_deembedding)
%LIGHT_SPEED_MODE_DELAY  Delay that can be taken out of the mode ports before rational fitting.
%   tau = light_speed_mode_delay(a, port_pos, apply_ka_deembedding)
%
%   The antenna is excited at its ports at t = 0 and nothing travels faster
%   than light, so referred to the origin the coupling of any mode to port p
%   starts no earlier than -|r_p|/c (the feed radiating straight at the
%   observer). With the mode ports referred to the enclosing sphere
%   (exp(-jka), apply_ka_deembedding = true) every antenna-to-mode coupling
%   therefore starts at or after
%       tau = (a - max_p |r_p|) / c  >= 0,
%   which is exact rather than a bound: the feed region radiates at t = 0.
%   A matched delay line of tau on each mode port reproduces this delay
%   exactly, so the rational fit only has to model S_mt exp(+s tau)
%   (generate_rationalfit_spice, mode_delay = "auto"). One delay for every
%   mode port: a line on mode port m delays its coupling to every antenna port.
%
%   a        : radius of the enclosing sphere (m), the one used for exp(-jka)
%   port_pos : (n x 3) every point of every antenna port (feed and load ports) in m,
%              relative to the expansion origin; a distributed (edge) port is excited
%              over its whole length at t = 0, so give all its points (both ends of
%              each port edge, ReadFEKOout_port_points); NaN rows (unknown) give tau = 0
%   apply_ka_deembedding : false (origin reference) gives tau = 0
%   tau      : delay in s; 0 when it cannot be guaranteed or when a port lies on
%              the enclosing sphere, a - max|r_p| <= 1e-4 a: the delay is then
%              discarded rather than kept as a round-off value (single precision, the
%              5-6 digits FEKO prints the mesh with, or a wire port located at its
%              segment's midpoint, slightly inside the sphere through its ends)
%
%   See also generate_rationalfit_spice, add_mode_delay_lines_to_netlist.

c0 = 299792458;
tau = 0;
if ~apply_ka_deembedding || isempty(port_pos) || any(isnan(port_pos(:))) || ~isfinite(a)
    return
end
gap = a - max(vecnorm(port_pos, 2, 2));
if gap <= 1e-4*max(a, eps)                    % a port on the enclosing sphere: no delay
    return
end
tau = gap/c0;
end
