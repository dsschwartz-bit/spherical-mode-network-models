function add_mode_delay_lines_to_netlist(ckt_path, mode_ports, tau, z0)
%ADD_MODE_DELAY_LINES_TO_NETLIST  Matched delay lines on the mode ports of a rational-fit netlist.
%   add_mode_delay_lines_to_netlist(ckt_path, mode_ports, tau, z0)
%
%   For a netlist whose rational part was fitted to S_mt exp(+s tau) (the
%   mode-port delay taken out, generate_rationalfit_spice), puts the delay back:
%   each mode port node X is renamed X_dly inside the subcircuit, and a
%   lossless line matched to the port's reference impedance joins the two,
%       Tdly_X X X_ref X_dly X_ref Z0=z0 TD=tau
%   A matched line multiplies the waves through that port by exp(-s tau): the
%   antenna-to-mode couplings get the delay back, the antenna-port block is
%   unchanged (and the mode-to-mode block, zero, stays zero). Ports with
%   separate reference nodes (generateSPICE SeparateReferenceNodes, X_ref) are
%   expected. Overwrites ckt_path.
%
%   See also light_speed_mode_delay, generate_rationalfit_spice.

if tau <= 0 || isempty(mode_ports), return, end
L = splitlines(string(fileread(ckt_path)));
iS = find(startsWith(upper(strtrim(L)), ".SUBCKT"), 1);
iE = find(startsWith(upper(strtrim(L)), ".ENDS"), 1, 'last');
assert(~isempty(iS) && ~isempty(iE), 'add_mode_delay_lines_to_netlist: no .SUBCKT ... .ENDS in %s', ckt_path);
hdr = split(strtrim(L(iS)));
mode_ports = string(mode_ports(:)).';
missing = mode_ports(~ismember(mode_ports, hdr) | ~ismember(mode_ports + "_ref", hdr));
assert(isempty(missing), 'add_mode_delay_lines_to_netlist: ports %s (or their _ref nodes) not in the .SUBCKT line.', strjoin(missing, ', '));
if any(contains(L, "Tdly_")), error('add_mode_delay_lines_to_netlist: %s already has delay lines.', ckt_path); end
for i = iS+1:iE-1
    s = strtrim(L(i));
    if s == "" || startsWith(s, ["*", ".", "+"]), continue, end
    tok = split(s).';
    hit = ismember(tok(2:end), mode_ports);
    if any(hit)
        tok([false hit]) = tok([false hit]) + "_dly";
        L(i) = strjoin(tok, " ");
    end
end
add = "* Mode-port delay lines (light-speed delay taken out before fitting): TD = " + sprintf('%.6g', tau) + " s";
for p = mode_ports
    add(end+1) = sprintf('Tdly_%s %s %s_ref %s_dly %s_ref Z0=%.10g TD=%.10g', p, p, p, p, p, z0, tau); %#ok<AGROW>
end
L = [L(1:iE-1); add(:); L(iE:end)];
fid = fopen(ckt_path, 'w'); fprintf(fid, '%s', strjoin(L, newline)); fclose(fid);
end
