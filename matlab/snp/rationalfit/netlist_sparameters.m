function S = netlist_sparameters(ckt_path, port_names, freq, z0)
%NETLIST_SPARAMETERS  S-parameters of a rational-fit SPICE subcircuit, by nodal analysis.
%   S = netlist_sparameters(ckt_path, port_names, freq, z0)
%
%   Solves the .SUBCKT of ckt_path in the frequency domain with every port
%   (node X against X_ref, as generateSPICE writes them with
%   SeparateReferenceNodes) terminated in z0, the references grounded.
%   Elements: R, C, L, G (VCCS), F (CCCS), V (0 V sources, as ammeters) and
%   T (lossless line, Z0= TD=). Used to check a netlist against its data.
%   freq in Hz; S is N x N x numel(freq).
%
%   See also generate_rationalfit_spice, add_mode_delay_lines_to_netlist.

T = splitlines(string(fileread(ckt_path)));
a = find(startsWith(upper(strtrim(T)), ".SUBCKT"), 1);  b = find(startsWith(upper(strtrim(T)), ".ENDS"), 1, 'last');
T = arrayfun(@(s) split(strtrim(s)).', T(a+1:b-1), 'UniformOutput', false);
T = T(cellfun(@(t) t(1) ~= "" && ~startsWith(t(1), ["*", "."]), T));
kind = upper(cellfun(@(t) extractBefore(t(1), 2), T));
V = T(kind == "V");  vname = cellfun(@(t) t(1), V);
port_names = string(port_names(:)).';  refs = port_names + "_ref";
node = string.empty;
for i = 1:numel(T)
    t = T{i};
    switch kind(i)
        case {"G", "T"}, node = [node, t(2:5)]; %#ok<AGROW>
        otherwise,       node = [node, t(2:3)]; %#ok<AGROW>
    end
end
node = setdiff(unique(node), ["0", refs]);                      % references grounded
n = numel(node);  nv = numel(V);  N = numel(port_names);  dim = n + 1 + nv;
at = @(s) (s == "0" || any(refs == s))*0 + (~(s == "0" || any(refs == s)))*sum((node == s).*(1:n)) + 1;   % row 1 = ground
val = @(s) str2double(regexprep(s, '^.*=', ''));
G0 = zeros(dim);  C0 = G0;  Tl = {};
inc = @(p, q) accumarray([p; q], [1; -1], [dim 1]);
for i = 1:numel(T)
    t = T{i};
    switch kind(i)
        case "R", d = inc(at(t(2)), at(t(3)));  G0 = G0 + d*d.'/val(t(4));
        case "C", d = inc(at(t(2)), at(t(3)));  C0 = C0 + d*d.'*val(t(4));
        case "G", d = inc(at(t(2)), at(t(3)));  e = inc(at(t(4)), at(t(5)));  G0 = G0 + d*e.'*val(t(6));
        case "F", d = inc(at(t(2)), at(t(3)));  j = n + 1 + find(vname == t(4));  G0(:, j) = G0(:, j) + d*val(t(5));
        case "V", d = inc(at(t(2)), at(t(3)));  j = n + 1 + find(vname == t(1));  G0(:, j) = G0(:, j) + d;  G0(j, :) = G0(j, :) + d.';
        case "T"
            z = val(t(contains(upper(t), "Z0=")));  td = val(t(contains(upper(t), "TD=")));
            Tl(end+1, :) = {inc(at(t(2)), at(t(3))), inc(at(t(4)), at(t(5))), z, td}; %#ok<AGROW>
        case "L", error('netlist_sparameters: inductors are not supported.');
        otherwise, error('netlist_sparameters: element %s not supported.', t(1));
    end
end
D = zeros(dim, N);
for p = 1:N, D(at(port_names(p)), p) = 1; end
G0 = G0 + D*D.'/z0;
S = zeros(N, N, numel(freq));  r = 2:dim;
for i = 1:numel(freq)
    w = 2*pi*freq(i);  A = G0 + 1j*w*C0;
    for k = 1:size(Tl, 1)                                       % lossless line: y11 = y22 = -j cot(th)/Z, y12 = y21 = j/(Z sin th)
        th = w*Tl{k, 4};  y11 = -1j*cot(th)/Tl{k, 3};  y12 = 1j/(Tl{k, 3}*sin(th));
        d1 = Tl{k, 1};  d2 = Tl{k, 2};
        A = A + y11*(d1*d1.' + d2*d2.') + y12*(d1*d2.' + d2*d1.');
    end
    x = zeros(dim, N);  x(r, :) = A(r, r)\(2/z0*D(r, :));
    S(:, :, i) = D.'*x - eye(N);
end
end
