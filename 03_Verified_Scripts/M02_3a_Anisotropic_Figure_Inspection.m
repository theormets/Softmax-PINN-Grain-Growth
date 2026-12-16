
clear;
clc;
close all;

WORK = '/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';

SRC = fullfile(WORK, ...
    '04_Additional_Experiments', ...
    'E03_Anisotropic_GB', ...
    'E03_3_20261211_154718_478');

FILE = fullfile(SRC,'E03_3_Evolution.fig');

assert(isfile(FILE),'Source figure missing.');

fprintf('\n===== M02.3a ANISOTROPIC FIGURE INSPECTION =====\n');

fig = openfig(FILE,'invisible');

axs = findall(fig,'Type','axes');
axs = flipud(axs(:));

fprintf('Number of axes: %d\n',numel(axs));

for k = 1:numel(axs)

    ax = axs(k);

    fprintf('\n===== AXIS %d =====\n',k);

    fprintf('Title: ');
    disp(ax.Title.String);

    fprintf('X label: ');
    disp(ax.XLabel.String);

    fprintf('Y label: ');
    disp(ax.YLabel.String);

    fprintf('Position: ');
    disp(ax.Position);

    fprintf('X limits: ');
    disp(ax.XLim);

    fprintf('Y limits: ');
    disp(ax.YLim);

    fprintf('Data aspect ratio: ');
    disp(ax.DataAspectRatio);

    children = ax.Children;

    fprintf('Graphics objects: %d\n',numel(children));

    for j = 1:numel(children)

        h = children(j);

        fprintf('Object %d: %s\n',j,h.Type);

        if isprop(h,'DisplayName')
            fprintf('Display name: %s\n', ...
                char(string(h.DisplayName)));
        end

        if isprop(h,'CData')
            fprintf('CData size: ');
            disp(size(h.CData));
        end

        if strcmp(h.Type,'line')

            fprintf('Data points: %d\n',numel(h.XData));

            fprintf('Y range: %.8e to %.8e\n', ...
                min(h.YData(:)),max(h.YData(:)));

        end

    end

end

fprintf('\n===== LEGENDS =====\n');

lgds = findall(fig,'Type','legend');

for k = 1:numel(lgds)
    disp(lgds(k).String);
end

fprintf('\n===== SOURCE FILES =====\n');

files = dir(SRC);

for k = 1:numel(files)
    if ~files(k).isdir
        fprintf('%s | %.2f KB\n', ...
            files(k).name,files(k).bytes/1024);
    end
end

close(fig);

fprintf('\n===== M02.3a INSPECTION COMPLETED =====\n');

