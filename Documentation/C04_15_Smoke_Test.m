clear; clc;

pkg = getenv('PINN_PACKAGE');
assert(isfolder(pkg));

addpath(fullfile(pkg,'03_Verified_Scripts'));

% Test from a different working directory.
cd(tempdir);

fprintf('MATLAB version: %s\n',version);
fprintf('GPU available: %d\n',canUseGPU);

a = fullfile(pkg,'04_Additional_Experiments');

inv = fullfile(pkg,'05_Results', ...
    'B10_1_Final_Inventory', ...
    '20261205_151456_064', ...
    'Model_Inventory.csv');

M = portable_readtable(inv,'TextType','string');

assert(height(M)==19);
assert(all(isfile(M.FinalPath)));

for k=1:height(M)
    assert(startsWith(M.FinalPath(k),string(pkg)));
end

fprintf('PASS: All 19 circular paths resolve locally.\n');

% Check all final networks.
files = dir(fullfile(a,'**','*_Final.mat'));
assert(numel(files)==28);

for k=1:numel(files)
    p=fullfile(files(k).folder,files(k).name);
    S=load(p,'cpuNet','snaps','times');

    assert(isfield(S,'cpuNet'));
    assert(isfield(S,'snaps'));
    assert(isfield(S,'times'));
    assert(~isempty(S.cpuNet));
    assert(~isempty(S.snaps));

    fprintf('PASS %02d/28: %s\n',k,files(k).name);
    clear S
end

% Check reference datasets.
C=load(fullfile(a,'B07_3_Thin_Interface_FDM', ...
    '20261204_080152_690','NAC_Extended.mat'), ...
    'p','times','result');

assert(~isempty(C.result));
assert(max(C.times)>=20);

E=load(fullfile(a,'E01_Elliptical_Benchmark', ...
    '20261206_130942_125','NAC_Ellipse_Reference.mat'), ...
    'p','times','refs');

assert(~isempty(E.refs));
assert(max(E.times)>=5);

fprintf('PASS: Circular reference T=20.\n');
fprintf('PASS: Elliptical reference T=5.\n');
fprintf('MATLAB SMOKE TEST PASSED\n');
