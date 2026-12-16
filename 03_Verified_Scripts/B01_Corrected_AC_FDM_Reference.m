%% B01: Corrected Allen-Cahn reference and initial-condition comparison
% Run from verified scripts directory. No original files are modified.
clear; clc;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
work = fullfile(root,'AC_PINN_2026_Verified_Work');
out = fullfile(work,'04_Additional_Experiments','B01_FDM_Reference');
if ~isfolder(out), mkdir(out); end
report = fullfile(out,'B01_Report.txt');
if isfile(report), delete(report); end
diary(report); diary on;
cleanupDiary = onCleanup(@() diary('off'));
S=load(fullfile(root,'training.mat'),'A','B','L','kappa','alpha_t','dx','dy','dt','x','y','etas0','radius0','delta','plot_times');
p=S; p=rmfield(p,{'etas0','x','y','plot_times'});
x=S.x; y=S.y; [X,Y]=meshgrid(x,y);
Esharp=double(gather(S.etas0));
% Smooth the radial coordinate at the origin as well as the vertical interface.
r=sqrt(X.^2+Y.^2+1e-12);
a=0.5*(1+tanh((S.radius0-r)/S.delta));
q=0.5*(1-tanh(X/S.delta));
Esmooth=cat(3,a,q.*(1-a),(1-q).*(1-a));
labels=["AC_Original_IC";"NAC_Original_IC";"AC_Smooth_IC";"NAC_Smooth_IC"];
times=(0:0.01:1)';
steps=round(times/p.dt); assert(max(abs(steps*p.dt-times))<1e-10);
assert(p.dt*(p.L/p.alpha_t)*p.kappa*(1/p.dx^2+1/p.dy^2)<=0.5,'Diffusion stability limit exceeded');
fprintf('B01 | MATLAB %s\n',version); disp(p);
results=cell(4,1); summary=table();
for c=1:4
    if c<=2, E=Esharp; else, E=Esmooth; end
    normalized=mod(c,2)==0;
    fprintf('\n=== %s ===\n',labels(c)); timer=tic;
    n=numel(times); snaps=cell(n,1); metrics=zeros(n,7);
    k=1; prevEnergy=energy(E,p); maxRise=0; violations=0; maxStepSum=0; minStepEta=inf; maxStepEta=-inf;
    for s=0:steps(end)
        if s>0
            Q=p.A*E-p.B*E.^3-2*E.*(sum(E.^2,3)-E.^2);
            lap=(E([2:end end],:,:)+E([1 1:end-1],:,:)-2*E)/p.dy^2 + ...
                (E(:,[2:end end],:)+E(:,[1 1:end-1],:)-2*E)/p.dx^2;
            G=(p.L/p.alpha_t)*(Q+p.kappa*lap);
            if normalized
                % Exact continuous-time counterpart of normalization, no clipping.
                G=G-E.*sum(G,3);
            end
            E=E+p.dt*G;
            assert(all(isfinite(E(:))),'Nonfinite solution');
        end
        en=energy(E,p); rise=en-prevEnergy;
        if s>0 && rise>1e-10, violations=violations+1; end
        maxRise=max(maxRise,rise); prevEnergy=en;
        se=max(abs(sum(E,3)-1),[],'all'); lo=min(E(:)); hi=max(E(:));
        maxStepSum=max(maxStepSum,se); minStepEta=min(minStepEta,lo); maxStepEta=max(maxStepEta,hi);
        if k<=n && s==steps(k)
            snaps{k}=E;
            area=sum(E(:,:,1)>0.5,'all')*p.dx*p.dy;
            % Area-equivalent radius squared: descriptive, not exact circle-law validation.
            metrics(k,:)=[times(k),en,se,lo,hi,area,area/pi];
            if mod(k-1,20)==0, fprintf('t=%.2f E=%+.8f sumerr=%.3e bounds=[%.6g, %.6g]\n',times(k),en,se,lo,hi); end
            k=k+1;
        end
    end
    T=array2table(metrics,'VariableNames',{'Time','Energy','PartitionMax','MinEta','MaxEta','Grain1Area','AreaEquivalentR2'});
    results{c}=struct('label',labels(c),'normalized',normalized,'snapshots',{snaps},'metrics',T);
    row=table(labels(c),T.Energy(1),T.Energy(end),violations,maxRise,maxStepSum,minStepEta,maxStepEta,toc(timer), ...
        'VariableNames',{'Case','EnergyInitial','EnergyFinal','EnergyRiseSteps','MaxEnergyRise','MaxPartitionError','MinEta','MaxEta','Seconds'});
    summary=[summary;row];
    writetable(T,fullfile(out,char(labels(c)+"_Metrics.csv")));
    % Save each case immediately so completed runs survive interruptions.
    result=results{c}; save(fullfile(out,char(labels(c)+".mat")),'result','p','x','y','-v7.3');
end
fprintf('\n=== B01 SUMMARY ===\n'); disp(summary); writetable(summary,fullfile(out,'B01_Summary.csv'));
% Compare AC and NAC under identical initial conditions.
D=zeros(numel(times),3); D(:,1)=times;
for k=1:numel(times)
    for j=1:2
        a=results{2*j-1}.snapshots{k}; b=results{2*j}.snapshots{k};
        D(k,j+1)=sqrt(mean((a-b).^2,'all'));
    end
end
writetable(array2table(D,'VariableNames',{'Time','Sharp_AC_vs_NAC_RMSE','Smooth_AC_vs_NAC_RMSE'}),fullfile(out,'B01_Equation_Difference.csv'));
fig=figure('Color','w','Visible','off','Position',[100 100 1100 760]);
tiledlayout(4,3,'TileSpacing','compact','Padding','compact');
for c=1:4
    for k=[1 51 101]
        nexttile; imagesc(x,y,max(0,min(1,results{c}.snapshots{k}))); axis image xy off;
        title(sprintf('%s | t=%.2f',strrep(char(labels(c)),'_',' '),times(k)),'FontSize',10);
    end
end
exportgraphics(fig,fullfile(out,'B01_Microstructures.png'),'Resolution',200); close(fig);
fig=figure('Color','w','Visible','off'); hold on;
for c=1:4, plot(times,results{c}.metrics.Energy,'LineWidth',1.5); end
xlabel('Time'); ylabel('Discrete free energy'); legend(strrep(labels,'_',' '),'Location','best'); grid on;
exportgraphics(fig,fullfile(out,'B01_Energy.png'),'Resolution',200); close(fig);
fprintf('\nB01 COMPLETE. Energy rises counted at every time step (absolute tolerance 1e-10).\n');
fprintf('Output: %s\n',out); diary off; clear cleanupDiary;

function F=energy(E,p)
% Edge-based discrete gradient energy consistent with the Neumann stencil.
bulk=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3);
for i=1:size(E,3), for j=i+1:size(E,3), bulk=bulk+E(:,:,i).^2.*E(:,:,j).^2; end, end
F=p.dx*p.dy*(sum(bulk,'all')+p.kappa/2*(sum((diff(E,1,2)/p.dx).^2,'all')+sum((diff(E,1,1)/p.dy).^2,'all')));
end
