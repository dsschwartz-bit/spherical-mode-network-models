function ant = ReadEFIE_design(src, efie_root)
%READEFIE_DESIGN  Load a MATLAB_EFIE antenna design (antenna_design struct).
%
%   ant = ReadEFIE_design(src)
%   ant = ReadEFIE_design(src, efie_root)
%
%   src : a design.mat written by antenna_save(ant) (MATLAB_EFIE results folder,
%         <results>/<design name>/design.mat), the folder that holds it, or a
%         design name, looked up with the toolkit's em_results_dir; or an
%         antenna_design struct, returned as is.
%   efie_root (optional): MATLAB_EFIE folder; its simulink/setup_antenna_tools.m is
%         run so that the toolkit's functions (and em_results_dir) are on the path.
%
%   The design keeps its own units: ant.length_unit (m per length unit),
%   ant.time_unit (s per time unit); frequencies are given in 1/ant.time_unit
%   (ant.freq_unit_name, e.g. GHz for TimeUnit "ns").
%
%   See also ReadEFIE_currents, general_vector_spherical_modes_EFIE.

if nargin >= 2 && strlength(string(efie_root)) > 0
    evalc('run(fullfile(efie_root, "simulink", "setup_antenna_tools.m"))');
end
if isstruct(src)
    ant = src;
else
    src = string(src);
    if isfolder(src)
        file = fullfile(src, "design.mat");
    elseif isfile(src)
        file = src;
    else
        assert(exist('em_results_dir', 'file') == 2, 'ReadEFIE_design:path', ...
            '%s is not a file or folder, and the MATLAB_EFIE toolkit (em_results_dir) is not on the path.', src);
        file = fullfile(em_results_dir(src), "design.mat");
    end
    assert(isfile(file), 'ReadEFIE_design:file', 'No design file %s.', file);
    S = load(file);
    assert(isfield(S, 'ant'), 'ReadEFIE_design:file', '%s holds no variable "ant" (write it with antenna_save(ant)).', file);
    ant = S.ant;
end
need = ["length_unit", "time_unit", "port_nodes", "wire_opts"];
miss = need(~isfield(ant, need));
assert(isempty(miss), 'ReadEFIE_design:struct', 'Not a MATLAB_EFIE design (missing %s).', strjoin(miss, ', '));
if ~isfield(ant, 'name') || strlength(string(ant.name)) == 0, ant.name = "efie_design"; end
end
