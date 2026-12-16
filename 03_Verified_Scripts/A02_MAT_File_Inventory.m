
clear; clc;

rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));

outDir = fullfile(rootDir, ...
    'AC_PINN_2026_Verified_Work', ...
    '02_Data_Verification');

if ~exist(outDir,'dir')
    mkdir(outDir);
end

reportFile = fullfile(outDir,'A02_MAT_File_Inventory.txt');

diary(reportFile);
diary on;

fprintf('\n========================================\n');
fprintf('A02: SAVED MAT FILE INVENTORY\n');
fprintf('========================================\n');
fprintf('MATLAB Version: %s\n',version);
fprintf('Project directory: %s\n',rootDir);
fprintf('Audit date: %s\n',datestr(now));

files = {
    '../training_2_4000.mat'
    '../AC3phase_results.mat'
    'training.mat'
    'Copy_of_training.mat'
    'training_neumanBC.mat'
    'pub_out/results_pack.mat'
    'pub_out_neumanBC/run_20260301_000619/TrainingHistory.mat'
    'pub_out_neumanBC/run_20260301_000619/Results_All.mat'
    'pub_out_neumanBC/run_20260301_000619/TrainedNets.mat'
};

for k = 1:numel(files)

    filePath = fullfile(rootDir,files{k});

    fprintf('\n========================================\n');
    fprintf('FILE %d OF %d\n',k,numel(files));
    fprintf('%s\n',files{k});
    fprintf('========================================\n');

    if ~isfile(filePath)
        fprintf('STATUS: FILE NOT FOUND\n');
        continue;
    end

    info = dir(filePath);

    fprintf('File size: %.3f MB\n',info.bytes/1e6);
    fprintf('Modified: %s\n',info.date);

    try
        vars = whos('-file',filePath);

        fprintf('Number of variables: %d\n\n',numel(vars));

        fprintf('%-30s %-22s %-18s %s\n', ...
            'VARIABLE','DIMENSIONS','CLASS','BYTES');

        fprintf('%s\n',repmat('-',1,90));

        for j = 1:numel(vars)

            dimText = sprintf('%dx',vars(j).size);
            dimText(end) = [];

            fprintf('%-30s %-22s %-18s %.0f\n', ...
                vars(j).name,dimText, ...
                vars(j).class,vars(j).bytes);
        end

        fprintf('\nSTATUS: SUCCESS\n');

    catch ME
        fprintf('STATUS: ERROR\n');
        fprintf('%s\n',ME.message);
    end
end

fprintf('\n========================================\n');
fprintf('A02 INVENTORY COMPLETED\n');
fprintf('========================================\n');

diary off;

