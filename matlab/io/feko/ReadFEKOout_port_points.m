function [P, info] = ReadFEKOout_port_points(outfile)
%READFEKOOUT_PORT_POINTS  Every point of every port, source and load of a FEKO .out file.
%   [P, info] = ReadFEKOout_port_points(outfile)
%
%   For the light-speed mode-port delay (light_speed_mode_delay) the extent of
%   each port matters, not only its centre: a distributed port is excited over
%   its whole length at t = 0. Collected, from every configuration:
%     - wire ports (voltage sources / loads at a segment or node):
%       "Location of the port in m: x = .., y = .., z = .."
%     - edge ports: both end points of every mesh edge listed on an
%       "Indices of the edges:" line (sources, loads and S-parameter ports),
%       from the triangle and edge tables of the mesh.
%   P    : (n x 3) points in m (empty if none was found)
%   info : .n_wire, .n_edges, .missing_edges (edge numbers not in the mesh)
%
%   Loads that are not network ports are included too, which can only make
%   the delay smaller (safe).
%
%   See also light_speed_mode_delay, ReadFEKOout, ReadFEKOout_loadports.

t = splitlines(string(fileread(outfile)));
P = zeros(0, 3);
num = '([+-]?\d+\.?\d*(?:[Ee][+-]?\d+)?)';

% wire ports
iw = find(contains(t, "Location of the port in m:"));
for i = iw(:).'
    tok = regexp(t(i), ['x\s*=\s*' num ',?\s*y\s*=\s*' num ',?\s*z\s*=\s*' num], 'tokens', 'once');
    if ~isempty(tok), P(end+1, :) = str2double(tok); end %#ok<AGROW>
end
n_wire = size(P, 1);

% edge ports: edge numbers, then their end points from the mesh
ie = find(contains(t, "Indices of the edges:"));
E = [];
for i = ie(:).'
    v = str2double(regexp(extractAfter(t(i), "Indices of the edges:"), '-?\d+', 'match'));
    E = [E, abs(v)]; %#ok<AGROW>
end
E = unique(E(~isnan(E)));
missing = [];
if ~isempty(E)
    [tri_no, V] = local_triangles(t);
    [edge_no, korp, poip] = local_edges(t);
    for e = E
        j = find(edge_no == e, 1);
        k = []; if ~isempty(j), k = find(tri_no == korp(j), 1); end
        if isempty(k), missing(end+1) = e; continue, end %#ok<AGROW>
        sv = setdiff(1:3, poip(j));                      % the free vertex is POIP; the edge is the other two
        P = [P; squeeze(V(k, :, sv)).']; %#ok<AGROW>
    end
    if ~isempty(missing)
        warning('ReadFEKOout_port_points:edges', '%d port edge(s) not found in the mesh tables of %s.', numel(missing), outfile);
    end
end
info = struct('n_wire', n_wire, 'n_edges', numel(E), 'missing_edges', missing);
end

function [idx, V] = local_triangles(t)
% "DATA OF THE METALLIC TRIANGLES": 4 lines per triangle (number, label, vertex 1; vertex 2; vertex 3; normal, area)
idx = []; V = zeros(0, 3, 3);
i0 = find(contains(t, "DATA OF THE METALLIC TRIANGLES"), 1);
if isempty(i0), return, end
k = i0 + find(contains(t(i0+1:min(i0+10, end)), "area in m*m"), 1) + 1;
while k + 3 <= numel(t) && ~isempty(regexp(t(k), '^\s*\d+\s+\S', 'once'))
    p1 = split(strtrim(t(k))); p2 = split(strtrim(t(k+1))); p3 = split(strtrim(t(k+2)));
    idx(end+1, 1) = str2double(p1(1)); %#ok<AGROW>
    V(end+1, :, :) = [str2double(p1(end-5:end-3)), str2double(p2(end-2:end)), str2double(p3(end-2:end))]; %#ok<AGROW>
    k = k + 4;
end
end

function [no, korp, poip] = local_edges(t)
% "DATA OF THE METALLIC EDGES": no. type length ... KORP KORM POIP POIM (as ReadFEKOout reads it)
no = []; korp = []; poip = []; last = 0;
i0 = find(contains(t, "DATA OF THE METALLIC EDGES"), 1);
if isempty(i0), return, end
for k = i0+1:numel(t)
    m = regexp(strtrim(t(k)), '^(\d+)\s+\d+\s+[\dE+\-\.]+\s+\S+\s+\S+\s+-?\d+\s+(-?\d+)\s+(-?\d+)\s+(\d+)\s+(\d+)', 'tokens', 'once');
    if isempty(m)
        if contains(t(k), "DATA OF THE") || (~isempty(no) && k - last > 3), break, end
        continue
    end
    last = k;
    no(end+1, 1) = str2double(m(1)); korp(end+1, 1) = abs(str2double(m(2))); poip(end+1, 1) = str2double(m(4)); %#ok<AGROW>
end
end
