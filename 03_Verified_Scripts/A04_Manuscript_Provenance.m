%% A04 - Manuscript Data Provenance
% Compare original publication data and numerical tables
% No training or modification of original research files

clear; clc;
format long g;

%% 1. Directories

rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));

outDir = fullfile(rootDir, ...
    'AC_PINN_2026_Verified_Work', ...
    '02_Data_Verification');

reportFile = fullfile(outDir, ...
    'A04_Manuscript_Provenance.txt');

if isfile(reportFile)
    delete(reportFile);
end

diary(reportFile);
diary on;

fprintf('\n========================================\n');
fprintf('A04: MANUSCRIPT DATA PROVENANCE\n');
fprintf('========================================\n');
fprintf('MATLAB: %s\n',version);
fprintf('Audit date: %s\n',datestr(now));

%% 2. Read original CSV tables

csvFiles = {
    'pub_out/Table_CurvatureSlopes.csv'
    'pub_out/Table_InterfaceL2.csv'
    'pub_out/Table_TJAngleErrors.csv'
    'figs_20260305_161125/Table_Slope_R2.csv'
    'figs_20260305_161125/Table_TJ_angles.csv'
    'figs_20260305_161125/Table_Energy.csv'
    'figs_20260305_161125/Table_R2.csv'
};

csvRecords = cell(numel(csvFiles),1);

for k = 1:numel(csvFiles)

    fprintf('\n========================================\n');
    fprintf('CSV FILE %d\n',k);
    fprintf('%s\n',csvFiles{k});
    fprintf('========================================\n');

    f = fullfile(rootDir,csvFiles{k});

    if isfile(f)

        T = readtable(f, ...
            'VariableNamingRule','preserve');

        disp(T);

        csvRecords{k} = T;

    else
        fprintf('FILE NOT FOUND\n');
    end

end

%% 3. Load original manuscript data

S = load(fullfile(rootDir,'training.mat'), ...
    'snap_fdm','snap_u','snap_i', ...
    'plot_times','R2_fdm','R2_u','R2_i', ...
    'E_fdm','E_u','E_i', ...
    'angles_fdm_top','angles_u_top', ...
    'angles_i_top','results');

%% 4. Load original publication package

P = load(fullfile(rootDir, ...
    'pub_out','results_pack.mat'));

%% 5. Snapshot provenance

fprintf('\n========================================\n');
fprintf('SNAPSHOT COMPARISON\n');
fprintf('training.mat vs results_pack.mat\n');
fprintf('========================================\n');

fields = {'snap_fdm','snap_u','snap_i'};
labels = {'FDM','PINN-U','PINN-I'};

diffMax = nan(numel(S.plot_times),3);
diffRMSE = nan(numel(S.plot_times),3);
identical = false(numel(S.plot_times),3);

for g = 1:3

    name = fields{g};

    fprintf('\n--- %s ---\n',labels{g});

    for k = 1:numel(S.plot_times)

        A = double(gather(S.(name){k}));
        B = double(gather(P.(name){k}));

        if ~isequal(size(A),size(B))

            fprintf('t=%.2f: SIZE MISMATCH\n', ...
                S.plot_times(k));

            continue;

        end

        D = A-B;

        diffMax(k,g) = max(abs(D(:)));
        diffRMSE(k,g) = sqrt(mean(D(:).^2));

        identical(k,g) = isequaln(A,B);

        fprintf(['t=%.2f | MaxDiff=%.12e | ' ...
                 'RMSE=%.12e | Identical=%d\n'], ...
            S.plot_times(k), ...
            diffMax(k,g), ...
            diffRMSE(k,g), ...
            identical(k,g));

    end

end

Tcompare = table( ...
    S.plot_times(:), ...
    diffMax(:,1),diffMax(:,2),diffMax(:,3), ...
    diffRMSE(:,1),diffRMSE(:,2),diffRMSE(:,3), ...
    identical(:,1),identical(:,2),identical(:,3), ...
    'VariableNames', ...
    {'Time','MaxDiff_FDM','MaxDiff_U','MaxDiff_I', ...
     'RMSE_FDM','RMSE_U','RMSE_I', ...
     'Identical_FDM','Identical_U','Identical_I'});

disp(Tcompare);

writetable(Tcompare,fullfile(outDir, ...
    'A04_Snapshot_Comparison.csv'));

%% 6. Inspect saved result structures

fprintf('\n========================================\n');
fprintf('RESULTS_PACK STRUCTURES\n');
fprintf('========================================\n');

fprintf('\nPhysical parameters:\n');
disp(P.params);

fprintf('\nCurvature results:\n');
disp(P.R2);

fprintf('\nEnergy results:\n');
disp(P.energy);

fprintf('\nTriple-junction results:\n');
disp(P.tj);

fprintf('\nError metrics:\n');
disp(P.errors);

%% 7. Refit saved R2 trajectories

fprintf('\n========================================\n');
fprintf('CURVATURE FITTING INTERVAL SENSITIVITY\n');
fprintf('========================================\n');

t = S.plot_times(:);

R = [S.R2_fdm(:), ...
     S.R2_u(:), ...
     S.R2_i(:)];

theory = -0.004;

% Test different fitting intervals
% Diagnostic only: not for selecting favourable results

for startIdx = 1:numel(t)-2

    idx = startIdx:numel(t);

    fprintf('\nFitting interval: %.2f to %.2f\n', ...
        t(idx(1)),t(idx(end)));

    for g = 1:3

        fit = polyfit(t(idx),R(idx,g),1);

        relativeError = ...
            100*abs((fit(1)-theory)/theory);

        fprintf(['%-8s | Slope=%+.10f | ' ...
                 'Relative error=%.6f %%\n'], ...
            labels{g},fit(1),relativeError);

    end

end

%% 8. Triple-junction averaging sensitivity

fprintf('\n========================================\n');
fprintf('TRIPLE-JUNCTION ERROR AVERAGING\n');
fprintf('========================================\n');

angles = {
    S.angles_fdm_top
    S.angles_u_top
    S.angles_i_top
};

for g = 1:3

    fprintf('\n--- %s ---\n',labels{g});

    E = abs(angles{g}-120);

    for startIdx = 1:numel(t)

        idx = startIdx:numel(t);

        selected = E(idx,:);

        meanError = mean(selected(:),'omitnan');

        fprintf('t=%.2f to %.2f | MAE=%.8f deg\n', ...
            t(idx(1)),t(idx(end)),meanError);

    end

end

%% 9. Save audit outputs

save(fullfile(outDir,'A04_Provenance_Results.mat'), ...
    'csvFiles','csvRecords','Tcompare', ...
    'diffMax','diffRMSE','identical');

fprintf('\n========================================\n');
fprintf('A04 PROVENANCE AUDIT COMPLETED\n');
fprintf('========================================\n');

fprintf('Output directory:\n%s\n',outDir);

diary off;