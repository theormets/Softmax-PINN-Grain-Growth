%% A03 - Original Dataset Comparison
% Read-only verification of recovered Allen-Cahn PINN experiments
% No training or modification of original datasets

clear; clc;

%% 1. Directories

rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));

outDir = fullfile(rootDir, ...
    'AC_PINN_2026_Verified_Work', ...
    '02_Data_Verification');

reportFile = fullfile(outDir,'A03_Dataset_Comparison.txt');

if isfile(reportFile)
    delete(reportFile);
end

diary(reportFile);
diary on;

fprintf('\n========================================\n');
fprintf('A03: ORIGINAL DATASET COMPARISON\n');
fprintf('========================================\n');
fprintf('MATLAB: %s\n',version);
fprintf('GPU available: %d\n',canUseGPU);
fprintf('Audit date: %s\n',datestr(now));

%% 2. Original datasets

files = {
    fullfile(rootDir,'..','training_2_4000.mat')
    fullfile(rootDir,'training.mat')
    fullfile(rootDir,'training_neumanBC.mat')
};

names = {
    'Experiment 1 - Earlier PINN'
    'Experiment 2 - Manuscript PINN'
    'Experiment 3 - Neumann BC PINN'
};

%% 3. Parameters to recover

paramNames = {
    'A','B','L','kappa','alpha_t', ...
    'ngrain','Nx','Ny','dx','dy','dt', ...
    'Lx1','Lx2','Ly1','Ly2', ...
    'radius0','delta','tfinal', ...
    'numLayers','numNeurons', ...
    'Nu_pool','Ni_pool','Nb_pool', ...
    'warmupEpochs','maxEpochs','batchF', ...
    'p_interface','p_bc', ...
    'w_ic','w_sum','w_bc', ...
    'initialLearnRate','decayRate', ...
    'decaySteps','lambda_reg', ...
    'interface_tol','timeBiasPow', ...
    'useGPU'
};

%% 4. Additional numerical results

metricNames = {
    'plot_times', ...
    'E_fdm','E_u','E_i', ...
    'R2_fdm','R2_u','R2_i', ...
    'pfit_fdm','pfit_u','pfit_i', ...
    'slope_theory', ...
    'relSlopeErrU','relSlopeErrI', ...
    'errF','errU','errI', ...
    'viol_fdm','viol_u','viol_i', ...
    'violF','violU','violI', ...
    'globalL2_u','globalL2_i', ...
    'intL2_u','intL2_i', ...
    'bcDiagU','bcDiagI'
};

requested = unique([paramNames,metricNames]);

%% 5. Read saved parameters

records = cell(numel(files),1);
comparison = cell(numel(paramNames),4);

comparison(:,1) = paramNames(:);

for k = 1:numel(files)

    fprintf('\n========================================\n');
    fprintf('%s\n',names{k});
    fprintf('========================================\n');
    fprintf('Source: %s\n',files{k});

    if ~isfile(files{k})
        fprintf('ERROR: File not found\n');
        continue;
    end

    info = whos('-file',files{k});
    available = {info.name};

    selected = intersect(requested,available,'stable');

    S = load(files{k},selected{:});
    records{k} = S;

    fprintf('\n--- SAVED PARAMETERS ---\n');

    for j = 1:numel(paramNames)

        name = paramNames{j};

        if isfield(S,name)

            value = S.(name);

            fprintf('%-24s : ',name);
            disp(value);

            comparison{j,k+1} = mat2str(value);

        else

            fprintf('%-24s : Not saved\n',name);

            comparison{j,k+1} = 'Not saved';

        end

    end

    fprintf('\n--- SAVED NUMERICAL RESULTS ---\n');

    for j = 1:numel(metricNames)

        name = metricNames{j};

        if isfield(S,name)

            fprintf('\n%s:\n',name);
            disp(S.(name));

        end

    end

    %% Check saved network objects

    fprintf('\n--- SAVED NETWORKS ---\n');

    netNames = {
        'netU','netI','netU_cpu','netI_cpu'
    };

    for j = 1:numel(netNames)

        idx = find(strcmp(available,netNames{j}),1);

        if ~isempty(idx)

            fprintf('%-15s : AVAILABLE (%s)\n', ...
                netNames{j},info(idx).class);

        else

            fprintf('%-15s : Not saved\n',netNames{j});

        end

    end

end

%% 6. Parameter comparison table

T = cell2table(comparison, ...
    'VariableNames', ...
    {'Parameter','Earlier_PINN', ...
     'Manuscript_PINN','Neumann_PINN'});

fprintf('\n========================================\n');
fprintf('COMBINED PARAMETER COMPARISON\n');
fprintf('========================================\n');

disp(T);

writetable(T, ...
    fullfile(outDir,'A03_Parameter_Comparison.csv'));

%% 7. Check whether original and backup are identical

fprintf('\n========================================\n');
fprintf('BACKUP FILE VERIFICATION\n');
fprintf('========================================\n');

original = fullfile(rootDir,'training.mat');
backup = fullfile(rootDir,'Copy_of_training.mat');

if isfile(original) && isfile(backup)

    [status,msg] = system(sprintf( ...
        'sha256sum "%s" "%s"',original,backup));

    if status == 0

        fprintf('%s\n',msg);

        tokens = regexp(msg,'(?m)^[a-fA-F0-9]{64}', ...
            'match');

        if numel(tokens) == 2

            if strcmp(tokens{1},tokens{2})

                fprintf('RESULT: Files are identical.\n');

            else

                fprintf('RESULT: Files are different.\n');

            end

        end

    else

        fprintf('Checksum could not be calculated.\n');

    end

end

%% 8. Save recovered numerical data

save(fullfile(outDir,'A03_Recovered_Parameters.mat'), ...
    'records','names','files','T');

fprintf('\n========================================\n');
fprintf('A03 DATASET COMPARISON COMPLETED\n');
fprintf('========================================\n');
fprintf('Output directory:\n%s\n',outDir);

diary off;