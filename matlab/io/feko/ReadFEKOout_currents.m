function C = ReadFEKOout_currents(outfile)
%READFEKOOUT_CURRENTS  Surface currents on metallic triangles from a FEKO .out file.
%
%   C = ReadFEKOout_currents(outfile)
%
%   Reads the triangle mesh ("DATA OF THE METALLIC TRIANGLES") and every
%   current table that a FEKO currents request prints into the .out file:
%       VALUES OF THE ELECTRIC CURRENT DENSITY VECTOR ON TRIANGLES in A/m
%       VALUES OF THE MAGNETIC CURRENT DENSITY VECTOR ON TRIANGLES in V/m  (if present)
%   Each table gives, per triangle, the centre position and the Cartesian
%   components Jx, Jy, Jz as magnitude and phase (degrees, FEKO's e^{+j omega t}).
%
%   Output struct C:
%     .file
%     .ground     infinite ground plane: struct('type', "PEC" or "PMC", 'z', z in m),
%                 or [] if none (FEKO prints only the physical currents; the image
%                 currents are added by mode_coeffs_from_FEKO_currents)
%     .triangles  .index (N x 1), .label (N x 1 string),
%                 .vertices (N x 3 x 3: triangle, xyz, vertex 1..3),
%                 .normal (N x 3), .area (N x 1, m^2), .centroid (N x 3)
%     .tables(k)  one element per current table, in file order:
%                 .kind          "electric" (A/m) or "magnetic" (V/m)
%                 .configuration configuration name ("" if not printed)
%                 .excitation    e.g. "INCIDENT PLANE ELECTROMAGNETIC WAVE"
%                 .source        source name (e.g. "PlaneWaveSource1")
%                 .freq          frequency in Hz
%                 .theta_inc, .phi_inc   plane-wave direction of incidence (deg), NaN otherwise
%                 .k_prop        plane wave: propagation unit vector (1 x 3) as printed
%                 .E0            plane wave: complex field vector (1 x 3, V/m) as printed
%                 .rot_xyz       plane wave: "Rotation about the axes" X, Y, Z (deg)
%                 .k_prop_rot, .E0_rot   the same vectors with that rotation applied
%                                (R = Rz*Ry*Rx; FEKO prints them before the rotation)
%                 .request       name of the currents request
%                 .index         triangle numbers of the rows (N x 1)
%                 .pos           centre positions from the table (N x 3, m)
%                 .J             complex current density (N x 3, Cartesian)
%                 .area          area of each row's triangle (N x 1, m^2)
%                 .centroid      vertex mean of each row's triangle (N x 3, m)
%                 .vertices      vertices of each row's triangle (N x 3 x 3)
%                 .sigma         surface charge density of the same solution (N x 1,
%                                As/m^2 for electric, Vs/m^2 for magnetic), from the
%                                "SURFACE CHARGE DENSITY ON TRIANGLES" table that FEKO
%                                prints after the current table ([] if absent). With
%                                continuity, div_s J = -j omega sigma, so the RWG current
%                                on a triangle is J(r) = J + (div_s J/2)(r - centroid).
%                 .line          line number of the table header in the .out file
%
%   Only metallic-triangle currents are read. Wire-segment currents are not.
%   Symmetry: FEKO prints currents on every triangle of the full mesh, so no
%   unfolding is needed. An infinite ground plane is reported in .ground; its
%   image currents are not part of the tables.

t = splitlines(string(fileread(outfile)));
C = struct('file', string(outfile), 'triangles', local_triangles(t), 'tables', []);

C.ground = local_ground(t);

% header lines that label each table
iFreq = find(contains(t, "FREQ ="));
iExc  = find(startsWith(strtrim(t), "EXCITATION BY"));
iCfg  = find(startsWith(strtrim(t), "CONFIGURATION:"));
iReq  = find(contains(t, "Current request with name:"));
iName = find(startsWith(strtrim(t), "Name:"));
iDir  = find(contains(t, "Direction of incidence:"));

hdr = find(~cellfun(@isempty, regexp(cellstr(t), ...
    'VALUES OF THE (ELECTRIC|MAGNETIC) CURRENT DENSITY VECTOR ON TRIANGLES', 'once')));
qhdr = find(~cellfun(@isempty, regexp(cellstr(t), ...
    'VALUES OF THE (ELECTRIC|MAGNETIC) SURFACE CHARGE DENSITY ON TRIANGLES', 'once')));
tables = repmat(struct('kind', "", 'configuration', "", 'excitation', "", 'source', "", ...
    'freq', NaN, 'theta_inc', NaN, 'phi_inc', NaN, 'k_prop', nan(1,3), 'E0', nan(1,3), ...
    'rot_xyz', [0 0 0], 'k_prop_rot', nan(1,3), 'E0_rot', nan(1,3), 'request', "", ...
    'index', [], 'pos', [], 'J', [], 'area', [], 'centroid', [], 'vertices', [], 'sigma', [], 'line', NaN), numel(hdr), 1);
for k = 1:numel(hdr)
    h = hdr(k);
    T = tables(k);
    T.line = h;
    if contains(t(h), "MAGNETIC"), T.kind = "magnetic"; else, T.kind = "electric"; end
    % labels: the most recent occurrence before the table
    j = local_last(iFreq, h); if j, T.freq = str2double(regexp(t(j), 'FREQ =\s*(\S+)', 'tokens', 'once')); end
    j = local_last(iCfg, h);  if j, T.configuration = strtrim(extractAfter(t(j), "CONFIGURATION:")); end
    j = local_last(iReq, h);  if j, T.request = strtrim(extractAfter(t(j), "Current request with name:")); end
    je = local_last(iExc, h);
    if je
        T.excitation = strtrim(extractAfter(strtrim(t(je)), "EXCITATION BY"));
        j = iName(find(iName > je & iName < h, 1)); if ~isempty(j), T.source = strtrim(extractAfter(strtrim(t(j)), "Name:")); end
        j = iDir(find(iDir > je & iDir < h, 1));
        if ~isempty(j)
            tok = regexp(t(j), 'THETA =\s*(\S+)\s+PHI =\s*(\S+)', 'tokens', 'once');
            T.theta_inc = str2double(tok(1)); T.phi_inc = str2double(tok(2));
        end
        T = local_planewave(T, t(je:h));
    end
    % table rows: after the column-header line starting with "number", until a blank line
    r0 = h + find(startsWith(strtrim(t(h+1:min(h+10, end))), "number"), 1) + 1;
    r1 = r0;
    while r1 <= numel(t) && strlength(strtrim(t(r1))) > 0, r1 = r1 + 1; end
    rows = t(r0:r1-1);
    if isempty(rows)
        warning('ReadFEKOout_currents:empty', 'Current table at line %d is empty.', h);
        tables(k) = T; continue
    end
    v = sscanf(char(strjoin(rows, " ")), '%f');
    ncol = numel(v) / numel(rows);
    assert(ncol == round(ncol) && ncol >= 10, 'Unexpected current table format at line %d.', h);
    v = reshape(v, ncol, []).';
    T.index = v(:,1);
    T.pos   = v(:,2:4);
    T.J     = v(:,[5 7 9]) .* exp(1j*deg2rad(v(:,[6 8 10])));
    [ok, ia] = ismember(T.index, C.triangles.index);
    assert(all(ok), 'Current table at line %d refers to triangles not in the mesh data.', h);
    T.area     = C.triangles.area(ia);
    T.centroid = C.triangles.centroid(ia,:);
    T.vertices = C.triangles.vertices(ia,:,:);
    % surface charge of the same solution: the next charge table of the same kind
    % before the next current table
    nextH = numel(t) + 1; if k < numel(hdr), nextH = hdr(k+1); end
    jq = qhdr(qhdr > h & qhdr < nextH & contains(t(qhdr), upper(T.kind)));
    if ~isempty(jq)
        q0 = jq(1) + find(startsWith(strtrim(t(jq(1)+1:min(jq(1)+10, end))), "number"), 1) + 1;
        q1 = q0; while q1 <= numel(t) && strlength(strtrim(t(q1))) > 0, q1 = q1 + 1; end
        w = sscanf(char(strjoin(t(q0:q1-1), " ")), '%f');
        if mod(numel(w), 3) == 0
            w = reshape(w, 3, []).';
            [okq, iq] = ismember(T.index, w(:,1));
            if all(okq), T.sigma = w(iq,2) .* exp(1j*deg2rad(w(iq,3))); end
        end
    end
    tables(k) = T;
end
C.tables = tables;
end

function T = local_planewave(T, b)
% propagation vector, field vector and rotation printed in a plane-wave excitation block
num = @(pat) str2double(regexp(strjoin(b, newline), pat, 'tokens', 'once'));
kx = num('BETA0X =\s*(\S+)'); ky = num('BETA0Y =\s*(\S+)'); kz = num('BETA0Z =\s*(\S+)');
if all(~isnan([kx ky kz])), T.k_prop = [kx ky kz]; else, return; end
E0 = nan(1,3); c = 'XYZ';
for i = 1:3
    tok = regexp(strjoin(b, newline), ['\|E0' c(i) '\| =\s*(\S+)\s+ARG\(E0' c(i) '\) =\s*(\S+)'], 'tokens', 'once');
    if ~isempty(tok), E0(i) = str2double(tok{1})*exp(1j*deg2rad(str2double(tok{2}))); end
end
T.E0 = E0;
ir = find(contains(b, "Rotation about the axes"), 1);
if ~isempty(ir)
    rx = str2double(regexp(b(ir+1), 'X =\s*(\S+)', 'tokens', 'once'));
    ry = str2double(regexp(b(ir+2), 'Y =\s*(\S+)', 'tokens', 'once'));
    rz = str2double(regexp(b(ir+3), 'Z =\s*(\S+)', 'tokens', 'once'));
    rot = [rx ry rz]; rot(isnan(rot)) = 0; T.rot_xyz = rot;
end
a = deg2rad(T.rot_xyz);
Rx = [1 0 0; 0 cos(a(1)) -sin(a(1)); 0 sin(a(1)) cos(a(1))];
Ry = [cos(a(2)) 0 sin(a(2)); 0 1 0; -sin(a(2)) 0 cos(a(2))];
Rz = [cos(a(3)) -sin(a(3)) 0; sin(a(3)) cos(a(3)) 0; 0 0 1];
R = Rz*Ry*Rx;
T.k_prop_rot = (R*T.k_prop.').';
T.E0_rot     = (R*T.E0.').';
end

function gnd = local_ground(t)
% "AN INFINITE GROUND PLANE IS PRESENT" followed by "Perfect electric (magnetic)
% conductor plane ... z = ..." (as ReadFEKOout reads it)
gnd = [];
i = find(contains(t, "AN INFINITE GROUND PLANE IS PRESENT"), 1);
if isempty(i), return, end
j = i + find(strlength(strtrim(t(i+1:min(i+6, end)))) > 0, 1);
if isempty(j), return, end
z = str2double(regexp(t(j), 'z\s*=\s*([\dE+\-\.]+)', 'tokens', 'once'));
if contains(t(j), "electric"), typ = "PEC"; elseif contains(t(j), "magnetic"), typ = "PMC"; else, typ = ""; end
if strlength(typ) == 0 || isnan(z)
    warning('ReadFEKOout_currents:groundplane', 'Unrecognised ground-plane line: %s', strtrim(t(j))); return
end
gnd = struct('type', typ, 'z', z);
end

function j = local_last(idx, h)
j = idx(find(idx < h, 1, 'last'));
if isempty(j), j = 0; end
end

function tri = local_triangles(t)
i0 = find(contains(t, "DATA OF THE METALLIC TRIANGLES"), 1);
assert(~isempty(i0), 'No "DATA OF THE METALLIC TRIANGLES" block found.');
k = i0 + find(contains(t(i0+1:i0+10), "area in m*m"), 1) + 1;   % first triangle line
idx = []; lab = strings(0,1); V = zeros(0,3,3); nrm = zeros(0,3); A = zeros(0,1);
while k + 3 <= numel(t) && ~isempty(regexp(t(k), '^\s*\d+\s+\S', 'once'))
    p1 = split(strtrim(t(k)));   p2 = split(strtrim(t(k+1)));
    p3 = split(strtrim(t(k+2))); p4 = split(strtrim(t(k+3)));
    idx(end+1,1) = str2double(p1(1));                              %#ok<AGROW>
    lab(end+1,1) = strjoin(p1(2:end-6), " ");                      %#ok<AGROW>
    V(end+1,:,:) = [str2double(p1(end-5:end-3)), str2double(p2(end-2:end)), str2double(p3(end-2:end))]; %#ok<AGROW>
    nrm(end+1,:) = str2double(p4(1:3)).';                          %#ok<AGROW>
    A(end+1,1)   = str2double(p4(4));                              %#ok<AGROW>
    k = k + 4;
end
tri = struct('index', idx, 'label', lab, 'vertices', V, 'normal', nrm, 'area', A, ...
             'centroid', mean(V, 3));
end
