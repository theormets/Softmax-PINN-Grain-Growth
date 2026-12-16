function T = portable_readtable(varargin)
% Resolve packaged model inventory paths.
% Other readtable operations are unchanged.

T = readtable(varargin{:});

if ~ismember('FinalPath', T.Properties.VariableNames)
    return
end

pkg = fileparts(fileparts(mfilename('fullpath')));
paths = string(T.FinalPath);

for k = 1:numel(paths)

    p = replace(paths(k), char(92), '/');

    marker = '04_Additional_Experiments/';
    idx = strfind(char(p), marker);

    assert(~isempty(idx), ...
        'Unrecognized model inventory path: %s', char(p));

    rel = extractAfter(p, idx(end)-1);
    parts = split(rel, '/');

    candidate = fullfile(pkg, parts{:});

    assert(isfile(candidate), ...
        'Missing packaged model: %s', char(candidate));

    paths(k) = string(candidate);

end

T.FinalPath = paths;

end
