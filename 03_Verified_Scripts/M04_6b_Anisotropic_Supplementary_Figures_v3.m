function M04_6b_Anisotropic_Supplementary_Figures_v3

clc;
close all;

fprintf('\n===== M04.6b ANISOTROPIC SUPPLEMENTARY FIGURES =====\n');

%% 1. Source directories

W = fileparts(fileparts(mfilename('fullpath')));

A = fullfile(W,'04_Additional_Experiments',...
    'E03_Anisotropic_GB');

P = fullfile(A,...
    'E03_4_5_20261211_190424_940','seed_2026');

R = fullfile(A,'E03_3_20261211_154718_478');

REF = fullfile(R,'NAC_Anisotropic_Reference.mat');

runID = char(datetime('now',...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(W,'10_Final_Manuscript',...
    '02_Figures','Supplementary',...
    'M04_6b_Anisotropic_Supplementary_Figures_v3',runID);

mkdir(OUT);

%% 2. Load verified FDM reference

C = load(REF,'refs','times','x','y','p');

x = double(C.x);
y = double(C.y);

assert(numel(x)==201 && numel(y)==201);
assert(isequal(double(C.times(:)),(0:5)'));

dx = mean(diff(x));
dy = mean(diff(y));

assert(abs(dx-0.01)<1e-12);
assert(abs(dy-0.01)<1e-12);

ts = [0 1 3 5];

names = {'FDM','NAC-U','NAC-I','NAC-ITJ'};

tags = {'NAC_U','NAC_I','NAC_ITJ'};

D = cell(4,4);

sourcePaths = strings(4,1);
sourcePaths(1) = string(REF);

for j = 1:4
    D{1,j} = snapshot(C.refs,C.times,ts(j));
end

%% 3. Load saved PINN snapshots

for i = 1:3

    path = fullfile(P,[tags{i} '_Final.mat']);

    assert(isfile(path),'Missing PINN file');

    B = load(path,'snaps','times','x','y','rmse');

    assert(isequal(double(B.x),x));
    assert(isequal(double(B.y),y));

    assert(isequal(double(B.times(:)),...
        double(C.times(:))));

    sourcePaths(i+1) = string(path);

    for j = 1:4

        D{i+1,j} = snapshot(B.snaps,B.times,ts(j));

        U = D{i+1,j};
        V = D{1,j};

        err = sqrt(mean((U-V).^2,'all'));

        k = find(abs(double(B.times)-ts(j))<1e-8);

        assert(isscalar(k));

        assert(abs(err-double(B.rmse(k)))<1e-6,...
            'Stored RMSE verification failed.');

    end
end

%% 4. Numerical verification

Model = strings(16,1);
Time = zeros(16,1);
GlobalRMSE = zeros(16,1);
CentralArea = zeros(16,1);
PartitionMax = zeros(16,1);
LocalRMSMax = zeros(16,1);

k = 0;

for i = 1:4

    for j = 1:4

        k = k+1;

        U = D{i,j};
        V = D{1,j};

        Z = sqrt(mean((U-V).^2,3));

        [~,lab] = max(U,[],3);

        Model(k) = string(names{i});
        Time(k) = ts(j);

        GlobalRMSE(k) = sqrt(mean((U-V).^2,'all'));

        CentralArea(k) = nnz(lab==1)*dx*dy;

        PartitionMax(k) = max(abs(sum(U,3)-1),[],'all');

        LocalRMSMax(k) = max(Z,[],'all');

        assert(PartitionMax(k)<1e-6,...
            'Partition verification failed.');

    end
end

CHECKS = table(Model,Time,GlobalRMSE,...
    CentralArea,PartitionMax,LocalRMSMax);

writetable(CHECKS,...
    fullfile(OUT,'RMSE_Verification.csv'));

writetable(table(string(names(:)),sourcePaths,...
    'VariableNames',{'Model','SourcePath'}),...
    fullfile(OUT,'Source_Paths.csv'));

FDMarea = CentralArea(Model=="FDM" & Time==5);

assert(abs(FDMarea-0.2467)<1e-10,...
    'FDM final area mismatch.');

target = [0.026393 0.018453 0.023697];

fprintf('\n===== FINAL-TIME VERIFICATION =====\n');

fprintf('FDM final area: %.6f PASS\n',FDMarea);

for i = 1:3

    val = GlobalRMSE(...
        Model==string(names{i+1}) & Time==5);

    assert(abs(val-target(i))<2e-6,...
        'Manuscript RMSE mismatch.');

    fprintf('%-8s RMSE = %.8f PASS\n',...
        names{i+1},val);

end

disp(CHECKS(Time==5,:));

%% 5. Common colour scale

% Existing isotropic colour scale = [0, 0.35].

isoLimit = 0.35;

Z = cell(3,1);
maxLocal = zeros(3,1);

for i = 1:3

    Z{i} = sqrt(mean((D{i+1,4}-D{1,4}).^2,3));

    maxLocal(i) = max(Z{i},[],'all');

end

% Preserve the isotropic scale whenever possible.
% Increase only if necessary to avoid clipping.

if max(maxLocal)<=isoLimit

    lim = isoLimit;

    scaleMessage = ...
        'Isotropic colour scale retained without clipping.';

else

    lim = ceil(max(maxLocal)*20)/20;

    scaleMessage = ...
        'Colour scale increased to avoid clipping.';

end

fprintf('\nMaximum anisotropic local RMS: %.8f\n',...
    max(maxLocal));

fprintf('Applied colour scale: [0, %.4f]\n',lim);

fprintf('%s\n',scaleMessage);

%% 6. Anisotropic PINN microstructure evolution

colors = [240 180 75;
          145 185 215;
          168 205 166]/255;

Wfig = 1790;
Hfig = 1535;

f = figure('Visible','off','Color','w',...
    'Units','pixels',...
    'Position',[30 30 Wfig Hfig]);

for i = 1:4

    for j = 1:4

        ax = axes(f,'Position',...
            [200+(j-1)*375,...
             Hfig-85-i*290-(i-1)*40,...
             290,290]./[Wfig Hfig Wfig Hfig]);

        U = D{i,j};

        [~,lab] = max(U,[],3);

        imagesc(ax,x,y,lab);

        colormap(ax,colors);

        clim(ax,[0.5 3.5]);

        hold(ax,'on');

        borders(ax,x,y,U,'k','-',1.3);

        if i>1

            borders(ax,x,y,D{1,j},...
                [0.75 0 0.45],'--',1.8);

        end

        setupAxis(ax);

        xlim(ax,[-0.5 0.5]);
        ylim(ax,[-0.5 0.5]);

        xticks(ax,[-0.5 0 0.5]);
        yticks(ax,[-0.5 0 0.5]);

        if i==1

            title(ax,sprintf('t = %g',ts(j)),...
                'FontWeight','bold',...
                'FontSize',24);

        end

        if j==1

            ylabel(ax,names{i},...
                'FontSize',24,...
                'FontWeight','bold');

        else

            ax.YTickLabel = [];

        end

        if i<4

            ax.XTickLabel = [];

        else

            xlabel(ax,'x');

        end

    end
end

exportAll(f,OUT,'FigS_Anisotropic_Microstructure');

close(f);

fprintf('\nAnisotropic microstructure figure exported.\n');

%% 7. Anisotropic spatial RMSE maps

f = figure('Visible','off','Color','w',...
    'Units','pixels',...
    'Position',[30 30 1900 650]);

lefts = [0.065 0.305 0.545];

for i = 1:3

    ax = axes(f,'Position',...
        [lefts(i),0.18,0.215,0.70]);

    imagesc(ax,x,y,Z{i});

    colormap(ax,parula(256));

    clim(ax,[0 lim]);

    hold(ax,'on');

    borders(ax,x,y,D{1,4},'c','--',1.1);

    setupAxis(ax);

    title(ax,sprintf('(%c) %s',...
        char(96+i),names{i+1}),...
        'FontSize',22,...
        'FontWeight','bold');

    xlabel(ax,'x','FontSize',22);

    if i==1

        ylabel(ax,'y','FontSize',22);

    else

        ax.YTickLabel = [];

    end

end

%% Shared colour bar

cax = axes(f,'Position',[0.88 0.18 0.01 0.70]);

colormap(cax,parula(256));

clim(cax,[0 lim]);

axis(cax,'off');

cb = colorbar(cax);

cb.Location = 'eastoutside';
cb.AxisLocation = 'out';
cb.Position = [0.865 0.22 0.018 0.52];
cb.Ticks = 0:0.05:lim;

cb.FontName = 'Times New Roman';
cb.FontSize = 19;

cb.Label.String = '';

annotation(f,'textbox',[0.79 0.77 0.17 0.14],...
    'String',{'Local phase-wise','RMS error'},...
    'FontName','Times New Roman',...
    'FontSize',18,...
    'HorizontalAlignment','center',...
    'VerticalAlignment','middle',...
    'EdgeColor','none');

exportAll(f,OUT,'FigS_Anisotropic_Spatial_RMSE');

close(f);

fprintf('\nAnisotropic spatial RMSE figure exported.\n');

%% 8. Save figure data and verification report

save(fullfile(OUT,'Figure_Data.mat'),...
    'D','Z','x','y','ts','names','lim',...
    'sourcePaths','CHECKS');

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M04.6b Anisotropic supplementary figures\n');

fprintf(fid,'Seed: 2026\n');
fprintf(fid,'Anisotropy strength: 0.04 (selected source)\n');
fprintf(fid,'Reference: %s\n',REF);

fprintf(fid,'Grid: 201 x 201\n');
fprintf(fid,'Morphology times: 0, 1, 3, 5\n');
fprintf(fid,'Spatial RMSE time: 5\n');

fprintf(fid,'FDM final area: %.8f PASS\n',FDMarea);

for i = 1:3

    val = GlobalRMSE(...
        Model==string(names{i+1}) & Time==5);

    fprintf(fid,'%s final RMSE: %.8f PASS\n',...
        names{i+1},val);

    fprintf(fid,'%s maximum local RMS: %.8f\n',...
        names{i+1},maxLocal(i));

end

fprintf(fid,'Maximum partition deviation: %.8e\n',...
    max(PartitionMax));

fprintf(fid,'Isotropic colour limit: %.8f\n',isoLimit);

fprintf(fid,'Applied colour limit: %.8f\n',lim);

fprintf(fid,'%s\n',scaleMessage);

fprintf(fid,'No retraining or FDM integration performed.\n');

fprintf(fid,'Figures generated from saved snapshots.\n');

fclose(fid);

fprintf('\n===== ALL NUMERICAL CHECKS PASSED =====\n');

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M04.6b COMPLETED =====\n');

end

%% Local helper functions

function U = snapshot(sn,t,ti)

k = find(abs(double(t)-ti)<1e-8);

assert(isscalar(k));

U = double(sn{k});

assert(isequal(size(U),[201 201 3]));

assert(all(isfinite(U),'all'));

end

function setupAxis(ax)

axis(ax,'image');
axis(ax,'xy');

xlim(ax,[-1 1]);
ylim(ax,[-1 1]);

xticks(ax,[-1 0 1]);
yticks(ax,[-1 0 1]);

set(ax,...
    'FontName','Times New Roman',...
    'FontSize',20,...
    'LineWidth',1,...
    'Box','on',...
    'TickDir','out',...
    'Layer','top');

end

function borders(ax,x,y,U,c,ls,lw)

[~,lab] = max(U,[],3);

for q = 1:2

    contour(ax,x,y,double(lab==q),...
        [0.5 0.5],...
        'Color',c,...
        'LineStyle',ls,...
        'LineWidth',lw);

end

end

function exportAll(f,out,base)

drawnow;

exportgraphics(f,fullfile(out,[base '.pdf']),...
    'ContentType','vector',...
    'BackgroundColor','white');

exportgraphics(f,fullfile(out,[base '.png']),...
    'Resolution',600,...
    'BackgroundColor','white');

exportgraphics(f,fullfile(out,[base '.tiff']),...
    'Resolution',600,...
    'BackgroundColor','white');

exportgraphics(f,fullfile(out,[base '_Raster600.pdf']),...
    'ContentType','image',...
    'Resolution',600,...
    'BackgroundColor','white');

savefig(f,fullfile(out,[base '.fig']));

end
