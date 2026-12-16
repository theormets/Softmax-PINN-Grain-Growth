
clear;
clc;
close all;

WORK = '/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';

SRC = fullfile(WORK, ...
    '04_Additional_Experiments', ...
    'E03_Anisotropic_GB', ...
    'E03_2_20261211_144933_037');

FILE = fullfile(SRC,'E03_2_Wulff_FDM.fig');

assert(isfile(FILE),'Original Wulff figure not found.');

fprintf('\n===== M02.2a WULFF FIGURE INSPECTION =====\n');

fig = openfig(FILE,'invisible');

axs = findall(fig,'Type','axes');
axs = flipud(axs(:));

fprintf('Number of axes: %d\n',numel(axs));

for k = 1:numel(axs)

    ax = axs(k);

    fprintf('\n===== AXIS %d =====\n',k);

    fprintf('Title:\n');
    disp(ax.Title.String);

    fprintf('X label:\n');
    disp(ax.XLabel.String);

    fprintf('Y label:\n');
    disp(ax.YLabel.String);

    fprintf('Position:\n');
    disp(ax.Position);

    fprintf('X limits:\n');
    disp(ax.XLim);

    fprintf('Y limits:\n');
    disp(ax.YLim);

    lines = findall(ax,'Type','line');
    lines = flipud(lines(:));

    fprintf('Number of curves: %d\n',numel(lines));

    for j = 1:numel(lines)

        h = lines(j);

        fprintf('\nCurve %d\n',j);

        fprintf('DisplayName: %s\n', ...
            char(string(h.DisplayName)));

        fprintf('Data points: %d\n',numel(h.XData));

        fprintf('LineStyle: %s\n',h.LineStyle);

        fprintf('Marker: %s\n',h.Marker);

        fprintf('Color: ');
        disp(h.Color);

        if ~isempty(h.YData)
            fprintf('Y range: %.8e to %.8e\n', ...
                min(h.YData(:)),max(h.YData(:)));
        end

    end

end

fprintf('\n===== EXISTING LEGENDS =====\n');

lgds = findall(fig,'Type','legend');

for k = 1:numel(lgds)

    fprintf('\nLegend %d:\n',k);
    disp(lgds(k).String);

end

fprintf('\n===== EXISTING NUMERICAL FILES =====\n');

files = dir(SRC);

for k = 1:numel(files)
    if ~files(k).isdir
        fprintf('%s | %.2f KB\n', ...
            files(k).name,files(k).bytes/1024);
    end
end

close(fig);

fprintf('\n===== M02.2a INSPECTION COMPLETED =====\n');

