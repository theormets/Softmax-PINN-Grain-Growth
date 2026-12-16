%% B02: spatial and temporal refinement of the B01 smooth benchmarks
clear; clc;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
work=fullfile(root,'AC_PINN_2026_Verified_Work');
b01=fullfile(work,'04_Additional_Experiments','B01_FDM_Reference');
out=fullfile(work,'04_Additional_Experiments','B02_Convergence');
if ~isfolder(out), mkdir(out); end
logfile=fullfile(out,'B02_Report.txt'); if isfile(logfile), delete(logfile); end
diary(logfile); diary on; clean=onCleanup(@() diary('off'));
times=(0:0.2:1)'; rows=table();
for normalized=[false true]
    if normalized, tag="NAC"; else, tag="AC"; end
    S=load(fullfile(b01,char(tag+"_Smooth_IC.mat")),'result','p','x','y');
    p=S.p; base=S.result.snapshots(1:20:end); assert(numel(base)==6);
    fprintf('\n=== %s convergence ===\n',tag);
    configs=[101 1e-4;401 1e-4;201 2e-4;201 5e-5];
    runs=cell(4,1);
    for k=1:4
        n=configs(k,1); dt=configs(k,2); tic;
        [sn,xx,checks]=solveAC(n,dt,times,p,normalized);
        runs{k}=struct('snapshots',{sn},'x',xx,'checks',checks,'N',n,'dt',dt);
        fprintf('N=%d dt=%g elapsed=%.2fs maxPartition=%.3e bounds=[%.8g,%.8g]\n',n,dt,toc,checks(1),checks(2),checks(3));
    end
    % Comparisons on common physical nodes; finer time step fixed for time study.
    % Space errors are compared at the same dt, not against the exact solution.
    a=cellfun(@(e)e(1:2:end,1:2:end,:),base,'UniformOutput',false);
    b=cellfun(@(e)e(1:2:end,1:2:end,:),runs{2}.snapshots,'UniformOutput',false);
    pairs={runs{1}.snapshots,a; base,b; runs{3}.snapshots,base; base,runs{4}.snapshots};
    labels=["space_101_vs_201";"space_201_vs_401";"time_2e-4_vs_1e-4";"time_1e-4_vs_5e-5"];
    for k=1:4
        er=zeros(6,1); mx=er;
        for j=1:6
            d=pairs{k,1}{j}-pairs{k,2}{j}; er(j)=sqrt(mean(d.^2,'all')); mx(j)=max(abs(d),[],'all');
        end
        row=table(repmat(tag,6,1),repmat(labels(k),6,1),times,er,mx,'VariableNames',{'Equation','Comparison','Time','RMSE','MaxDiff'});
        rows=[rows;row]; fprintf('%s | final RMSE %.6e | final max %.6e\n',labels(k),er(end),mx(end));
    end
    save(fullfile(out,char(tag+"_Refinement.mat")),'runs','times','p','-v7.3');
end
writetable(rows,fullfile(out,'B02_Convergence.csv')); disp(rows(rows.Time==1,:));
fprintf('\nB02 COMPLETE. Inspect spatial and temporal refinement errors before selecting reference resolution.\n');
diary off; clear clean;
function [sn,x,checks]=solveAC(n,dt,times,p,normalized)
x=linspace(-1,1,n); h=x(2)-x(1); [X,Y]=meshgrid(x,x);
assert(dt*(p.L/p.alpha_t)*p.kappa*2/h^2<=0.5,'Diffusion CFL exceeded');
a=0.5*(1+tanh((p.radius0-sqrt(X.^2+Y.^2+1e-12))/p.delta)); q=0.5*(1-tanh(X/p.delta));
E=cat(3,a,q.*(1-a),(1-q).*(1-a));
steps=round(times/dt); assert(max(abs(steps*dt-times))<1e-10); sn=cell(numel(times),1); sn{1}=E; j=2;
checks=[max(abs(sum(E,3)-1),[],'all'),min(E(:)),max(E(:))];
for s=1:steps(end)
    Q=p.A*E-p.B*E.^3-2*E.*(sum(E.^2,3)-E.^2);
    lap=(E([2:end end],:,:)+E([1 1:end-1],:,:)+E(:,[2:end end],:)+E(:,[1 1:end-1],:)-4*E)/h^2;
    G=p.L/p.alpha_t*(Q+p.kappa*lap);
    if normalized, G=G-E.*sum(G,3); end
    E=E+dt*G;
    assert(all(isfinite(E),'all'),'Nonfinite FDM result');
    checks=[max(checks(1),max(abs(sum(E,3)-1),[],'all')),min(checks(2),min(E(:))),max(checks(3),max(E(:)))];
    if j<=numel(times)&&s==steps(j), sn{j}=E; j=j+1; end
end
end
