clear; clc;

pkg = getenv('PINN_PACKAGE');
assert(isfolder(pkg),'Package not found');

addpath(fullfile(pkg,'03_Verified_Scripts'));

% Run outside the original research directory.
cd(tempdir);

fprintf('===== FINAL MATLAB SMOKE TEST =====\n');
fprintf('MATLAB version: %s\n',version);
fprintf('GPU available: %d\n',canUseGPU);
fprintf('Working directory: %s\n',pwd);

a = fullfile(pkg,'04_Additional_Experiments');

%% 1. Circular model path resolution

fprintf('\n===== 1. PORTABLE MODEL PATHS =====\n');

inv = fullfile(pkg,'05_Results', ...
    'B10_1_Final_Inventory', ...
    '20261205_151456_064', ...
    'Model_Inventory.csv');

M = portable_readtable(inv,'TextType','string');

assert(height(M)==19);
assert(all(isfile(M.FinalPath)));
assert(all(startsWith(M.FinalPath, ...
    string(pkg)+filesep)));

fprintf('PASS: All 19 circular paths resolve locally.\n');

%% 2. Final network inventory

fprintf('\n===== 2. NETWORK LOADING AND INFERENCE =====\n');

files = dir(fullfile(a,'**','*_Final.mat'));

assert(numel(files)==37, ...
    'Expected exactly 37 final networks.');

nCirc = 0;
nEllipse = 0;
nAni = 0;

nLoad = 0;
nInfer = 0;
nHard = 0;
nSoft = 0;

maxHardPartition = 0;

issues = strings(0,1);

% Small diagnostic input batch.
% This checks executable inference, not prediction accuracy.
X = single([ ...
     0.00,  0.10, -0.20,  0.40, -0.40;
     0.00, -0.10,  0.20,  0.30, -0.30;
     0.00,  0.25,  0.50,  0.75,  1.00]);

dlX = dlarray(X,'CB');

for k = 1:numel(files)

    p = fullfile(files(k).folder,files(k).name);

    if contains(p,'E03_Anisotropic_GB')
        nAni = nAni + 1;
        group = 'Anisotropic';

    elseif contains(p,'E01_Elliptical_Benchmark')
        nEllipse = nEllipse + 1;
        group = 'Elliptical';

    else
        nCirc = nCirc + 1;
        group = 'Circular';
    end

    try
        S = load(p,'cpuNet','snaps','times');

        assert(isfield(S,'cpuNet'));
        assert(isfield(S,'snaps'));
        assert(isfield(S,'times'));

        assert(~isempty(S.cpuNet));
        assert(~isempty(S.snaps));
        assert(~isempty(S.times));
        assert(all(isfinite(S.times(:))));

        nLoad = nLoad + 1;

        % CPU-only diagnostic forward pass.
        net = dlupdate(@gather,S.cpuNet);

        Y = predict(net,dlX);
        Y = double(gather(extractdata(Y)));

        assert(size(Y,1)==3, ...
            'Expected three network outputs.');

        assert(size(Y,2)==size(X,2), ...
            'Unexpected output batch size.');

        assert(all(isfinite(Y(:))), ...
            'Nonfinite inference outputs.');

        nInfer = nInfer + 1;

        % Check whether Softmax is embedded in the saved
        % network or is applied externally in the workflow.
        isSoft = contains(files(k).name,'NAC_Soft_');

        rawPartition = max(abs(sum(Y,1)-1));

        if ~isSoft

            layers = net.Layers;

            hasSoftmax = any(arrayfun(@(j) ...
                contains(lower(class(layers(j))), ...
                'softmax'),1:numel(layers)));

            if hasSoftmax
                eta = Y;
                mode = 'embedded Softmax';
            else
                Z = Y - max(Y,[],1);
                eta = exp(Z);
                eta = eta ./ sum(eta,1);
                mode = 'external Softmax diagnostic';
            end

            partition = max(abs(sum(eta,1)-1));

            assert(all(eta(:)>=-1e-6));
            assert(all(eta(:)<=1+1e-6));
            assert(partition<1e-6);

            maxHardPartition = max( ...
                maxHardPartition,partition);

            nHard = nHard + 1;

        else
            % Do not impose a hard partition constraint
            % on the soft-constrained ablation models.
            partition = rawPartition;
            mode = 'raw soft-model output';
            nSoft = nSoft + 1;
        end

        fprintf(['PASS %02d/37 | %s | %s | ' ...
            'partition=%.3e | %s\n'], ...
            k,group,files(k).name,partition,mode);

        clear S net Y eta

    catch ME

        fprintf('FAIL %02d/37: %s\n',k,p);
        fprintf('Reason: %s\n',ME.message);

        issues(end+1,1) = string(p) + ...
            " : " + string(ME.message);
    end
end

%% 3. Checkpoint and candidate-pool inventory

fprintf('\n===== 3. ARCHIVED TRAINING RECORDS =====\n');

ck = dir(fullfile(a,'**','NAC_*_epoch_*.mat'));
ap = dir(fullfile(a,'**','AdaptivePool_epoch_*.mat'));

fprintf('Network checkpoints: %d/1480\n',numel(ck));
fprintf('Adaptive candidate pools: %d/156\n',numel(ap));

assert(numel(ck)==1480);
assert(numel(ap)==156);

%% 4. Isotropic reference datasets

fprintf('\n===== 4. ISOTROPIC REFERENCES =====\n');

C = load(fullfile(a,'B07_3_Thin_Interface_FDM', ...
    '20261204_080152_690','NAC_Extended.mat'), ...
    'p','times','result');

assert(~isempty(C.result));
assert(max(C.times)>=20);

fprintf('PASS: Circular reference T=20.\n');

clear C

E = load(fullfile(a,'E01_Elliptical_Benchmark', ...
    '20261206_130942_125','NAC_Ellipse_Reference.mat'), ...
    'p','times','refs');

assert(~isempty(E.refs));
assert(max(E.times)>=5);

fprintf('PASS: Elliptical reference T=5.\n');

clear E

%% 5. Anisotropic reference datasets

fprintf('\n===== 5. ANISOTROPIC REFERENCES =====\n');

ani = fullfile(a,'E03_Anisotropic_GB');

wulff = fullfile(ani, ...
    'E03_2_20261211_144933_037', ...
    'Ani04_201.mat');

three = fullfile(ani, ...
    'E03_3_20261211_154718_478', ...
    'Ani04_201.mat');

assert(isfile(wulff));
assert(isfile(three));

W = load(wulff);
assert(~isempty(fieldnames(W)));

fprintf('PASS: Numerical Wulff dataset loaded.\n');
disp(fieldnames(W));

clear W

A = load(three);
assert(~isempty(fieldnames(A)));

fprintf('PASS: Anisotropic three-grain dataset loaded.\n');
disp(fieldnames(A));

clear A

%% 6. Final summary

fprintf('\n===== FINAL VERIFICATION SUMMARY =====\n');

fprintf('Circular networks: %d/19\n',nCirc);
fprintf('Elliptical networks: %d/9\n',nEllipse);
fprintf('Anisotropic networks: %d/9\n',nAni);

fprintf('Network loading: %d/37\n',nLoad);
fprintf('Finite forward passes: %d/37\n',nInfer);

fprintf('Hard-constrained diagnostics: %d/35\n',nHard);
fprintf('Soft-constrained diagnostics: %d/2\n',nSoft);

fprintf('Maximum hard partition error: %.6e\n', ...
    maxHardPartition);

fprintf('Network checkpoints: %d/1480\n',numel(ck));
fprintf('Adaptive candidate pools: %d/156\n',numel(ap));

fprintf('Total network issues: %d\n',numel(issues));

if ~isempty(issues)
    disp(issues);
end

assert(nCirc==19);
assert(nEllipse==9);
assert(nAni==9);
assert(nLoad==37);
assert(nInfer==37);
assert(nHard==35);
assert(nSoft==2);
assert(isempty(issues));

fprintf('\n===== FINAL MATLAB SMOKE TEST PASSED =====\n');
