clear;
clc;

W = fileparts(fileparts(mfilename('fullpath')));

A = fullfile(W,'04_Additional_Experiments',...
    'E03_Anisotropic_GB');

P = fullfile(A,...
    'E03_4_5_20261211_190424_940','seed_2026');

R = fullfile(A,'E03_3_20261211_154718_478');

fprintf('\n===== ANISOTROPIC FDM =====\n');
whos('-file',fullfile(R,'Ani04_201.mat'));

fprintf('\n===== COMBINED REFERENCE =====\n');
whos('-file',fullfile(R,'NAC_Anisotropic_Reference.mat'));

fprintf('\n===== NAC-U =====\n');
whos('-file',fullfile(P,'NAC_U_Final.mat'));

fprintf('\n===== NAC-I =====\n');
whos('-file',fullfile(P,'NAC_I_Final.mat'));

fprintf('\n===== NAC-ITJ =====\n');
whos('-file',fullfile(P,'NAC_ITJ_Final.mat'));

fprintf('\n===== ISOTROPIC RMSE COLOUR SCALE =====\n');

F = fullfile(W,'06_Figures',...
    'C03_2_2_Microstructure_ErrorMaps_v4',...
    '20261208_192823_397','Figure_Notes.txt');

if isfile(F)
    fprintf('%s\n',fileread(F));
else
    fprintf('Figure notes not found.\n');
end

fprintf('\n===== INVENTORY COMPLETED =====\n');
