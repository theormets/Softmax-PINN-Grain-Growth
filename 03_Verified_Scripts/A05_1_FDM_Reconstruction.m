%% A05.1 - FDM Governing Equation Reconstruction
% Compare four Allen-Cahn formulations against recovered data.
% Original research files remain unchanged.
% No PINN training.

clear; clc;
format long g;

%% 1. Directories

rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));

workDir = fullfile(rootDir,'AC_PINN_2026_Verified_Work');

outDir = fullfile(workDir,'02_Data_Verification');

reportFile = fullfile(outDir,'A05_1_FDM_Reconstruction.txt');

if isfile(reportFile)
    delete(reportFile);
end

diary(reportFile);
diary on;

fprintf('\n============================================\n');
fprintf('A05.1: FDM GOVERNING EQUATION RECONSTRUCTION\n');
fprintf('============================================\n');

%% 2. Load recovered manuscript dataset

S = load(fullfile(rootDir,'training.mat'), ...
    'A','B','L','kappa','alpha_t', ...
    'dx','dy','dt','x','y', ...
    'etas0','plot_times','snap_fdm');

A = S.A;
B = S.B;
L = S.L;
kappa = S.kappa;
alpha_t = S.alpha_t;

dx = S.dx;
dy = S.dy;
dt = S.dt;

times = S.plot_times(:);
nt = numel(times);

E0 = double(gather(S.etas0));

fprintf('\nSaved physical parameters:\n');
fprintf('A       = %.10g\n',A);
fprintf('B       = %.10g\n',B);
fprintf('L       = %.10g\n',L);
fprintf('kappa   = %.10g\n',kappa);
fprintf('alpha_t = %.10g\n',alpha_t);
fprintf('dx      = %.10g\n',dx);
fprintf('dy      = %.10g\n',dy);
fprintf('dt      = %.10g\n',dt);

fprintf('\nInitial condition size:\n');
disp(size(E0));

fprintf('Initial partition error: %.12e\n', ...
    max(abs(sum(E0,3)-1),[],'all'));

fprintf('Initial snapshot difference: %.12e\n', ...
    max(abs(E0-double(S.snap_fdm{1})),[],'all'));

%% 3. Define alternative formulations

caseNames = {
    'A_OriginalSigns_Normalized'
    'B_CorrectSigns_Normalized'
    'C_CorrectSigns_Unconstrained'
    'D_CorrectSigns_Projected'
};

nCases = numel(caseNames);

RMSE = nan(nt,nCases);
MaxDiff = nan(nt,nCases);
SumError = nan(nt,nCases);
MinEta = nan(nt,nCases);
MaxEta = nan(nt,nCases);
Energy = nan(nt,nCases);

allSnaps = cell(nCases,1);
runSeconds = nan(nCases,1);

%% 4. Reconstruct FDM solutions

for c = 1:nCases

    fprintf('\n============================================\n');
    fprintf('CASE %d: %s\n',c,caseNames{c});
    fprintf('============================================\n');

    timer = tic;

    snaps = reconstructFDM( ...
        E0,times,dx,dy,dt,A,B,L,kappa,alpha_t,c);

    runSeconds(c) = toc(timer);

    allSnaps{c} = snaps;

    for k = 1:nt

        E = snaps{k};
        Ref = double(gather(S.snap_fdm{k}));

        D = E-Ref;

        RMSE(k,c) = sqrt(mean(D(:).^2));

        MaxDiff(k,c) = max(abs(D(:)));

        SumError(k,c) = ...
            max(abs(sum(E,3)-1),[],'all');

        MinEta(k,c) = min(E(:));
        MaxEta(k,c) = max(E(:));

        Energy(k,c) = computeEnergy(E,dx,dy,A,B,kappa);

        fprintf(['t=%.2f | RMSE=%.10e | ' ...
                 'MaxDiff=%.10e | SumError=%.10e | ' ...
                 'Energy=%.10e\n'], ...
            times(k),RMSE(k,c),MaxDiff(k,c), ...
            SumError(k,c),Energy(k,c));

    end

    fprintf('Elapsed time: %.4f seconds\n',runSeconds(c));

end

%% 5. Recompute reference energy

referenceEnergy = zeros(nt,1);

for k = 1:nt

    referenceEnergy(k) = computeEnergy( ...
        double(S.snap_fdm{k}),dx,dy,A,B,kappa);

end

%% 6. Combined reconstruction summary

fprintf('\n============================================\n');
fprintf('RECONSTRUCTION SUMMARY\n');
fprintf('============================================\n');

meanRMSE = mean(RMSE(2:end,:),1);
maximumDifference = max(MaxDiff,[],1);

Summary = table( ...
    string(caseNames), ...
    meanRMSE(:), ...
    maximumDifference(:), ...
    runSeconds(:), ...
    'VariableNames', ...
    {'Formulation','MeanSnapshotRMSE', ...
     'MaximumDifference','ElapsedSeconds'});

disp(Summary);

[bestRMSE,bestCase] = min(meanRMSE);

fprintf('\nClosest reconstructed formulation:\n');
fprintf('%s\n',caseNames{bestCase});
fprintf('Mean snapshot RMSE = %.12e\n',bestRMSE);

if maximumDifference(bestCase) < 1e-10

    fprintf('RESULT: Near-exact numerical reconstruction.\n');

else

    fprintf('RESULT: Closest match only; exact provenance unconfirmed.\n');

end

%% 7. Energy comparison

EnergyTable = array2table( ...
    [times referenceEnergy Energy], ...
    'VariableNames', ...
    {'Time','Recovered_FDM','FDM_A', ...
     'FDM_B','FDM_C','FDM_D'});

fprintf('\nFREE ENERGY COMPARISON\n');
disp(EnergyTable);

%% 8. Save audit outputs

writetable(Summary,fullfile(outDir, ...
    'A05_1_FDM_Reconstruction_Summary.csv'));

writetable(EnergyTable,fullfile(outDir, ...
    'A05_1_FDM_Energy_Comparison.csv'));

save(fullfile(outDir,'A05_1_FDM_Reconstructed_Data.mat'), ...
    'times','caseNames','allSnaps', ...
    'RMSE','MaxDiff','SumError', ...
    'MinEta','MaxEta','Energy', ...
    'referenceEnergy','Summary','EnergyTable', ...
    '-v7.3');

fprintf('\n============================================\n');
fprintf('A05.1 RECONSTRUCTION COMPLETED\n');
fprintf('============================================\n');

diary off;

%% =========================================================
% LOCAL FUNCTIONS
% ==========================================================

function snaps = reconstructFDM( ...
    E0,times,dx,dy,dt,A,B,L,kappa,alpha_t,caseID)

    E = E0;

    nstep = round(times(end)/dt);
    saveSteps = round(times/dt);

    snaps = cell(numel(times),1);
    snaps{1} = E;

    p = 2;

    for step = 1:nstep

        old = E;
        sumSq = sum(old.^2,3);

        RHS = zeros(size(old));

        for g = 1:size(old,3)

            eta = old(:,:,g);

            lap = laplacianNeumann(eta,dx,dy);

            reaction = A*eta ...
                - B*eta.^3 ...
                - 2*eta.*(sumSq-eta.^2);

            if caseID == 1

                % Original uploaded FDM implementation

                E(:,:,g) = eta ...
                    - dt*(L/alpha_t)*(reaction-kappa*lap);

            else

                % Correct Allen-Cahn reaction signs

                RHS(:,:,g) = ...
                    (L/alpha_t)*(reaction+kappa*lap);

            end

        end

        if caseID == 1

            E = E./(sum(E,3)+1e-14);

        elseif caseID == 2

            E = old + dt*RHS;
            E = E./(sum(E,3)+1e-14);

        elseif caseID == 3

            E = old + dt*RHS;

        elseif caseID == 4

            % Orthogonal projection of evolution rate.
            % Enforces zero sum of phase evolution rates.
            % Does not independently enforce positivity.

            RHS = RHS-mean(RHS,3);

            E = old + dt*RHS;

        end

        if p <= numel(times) && step == saveSteps(p)

            snaps{p} = E;

            p = p+1;

        end

    end

end

function lap = laplacianNeumann(U,dx,dy)

    [Ny,Nx] = size(U);

    ip = [2:Ny Ny];
    im = [1 1:Ny-1];

    jp = [2:Nx Nx];
    jm = [1 1:Nx-1];

    lap = ...
        (U(ip,:)+U(im,:)-2*U)/dy^2 ...
        + (U(:,jp)+U(:,jm)-2*U)/dx^2;

end

function E = computeEnergy(etas,dx,dy,A,B,kappa)

    e1 = etas(:,:,1);
    e2 = etas(:,:,2);
    e3 = etas(:,:,3);

    [e1x,e1y] = gradient(e1,dx,dy);
    [e2x,e2y] = gradient(e2,dx,dy);
    [e3x,e3y] = gradient(e3,dx,dy);

    bulk = -A/2*(e1.^2+e2.^2+e3.^2) ...
        + B/4*(e1.^4+e2.^4+e3.^4);

    inter = e1.^2.*e2.^2 ...
        + e1.^2.*e3.^2 ...
        + e2.^2.*e3.^2;

    gradT = kappa/2*( ...
        e1x.^2+e1y.^2 ...
        + e2x.^2+e2y.^2 ...
        + e3x.^2+e3y.^2);

    E = sum(bulk(:)+inter(:)+gradT(:))*dx*dy;

end