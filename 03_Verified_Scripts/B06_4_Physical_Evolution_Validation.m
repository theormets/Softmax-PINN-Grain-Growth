% Read-only analysis of verified B01 and B04 results. MATLAB R2025a.
root='/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';
ref=fullfile(root,'04_Additional_Experiments','B01_FDM_Reference');
runDir=fullfile(root,'04_Additional_Experiments','B04_Final_Training','run_20261203_224011');
out=fullfile(root,'05_Results','B06_4_Physical_Evolution',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
tags={'AC_U','AC_I','NAC_U','NAC_I'}; T=table(); F=table();
for g=1:2
    if g==1, form='AC'; else, form='NAC'; end
    R=load(fullfile(ref,[form '_Smooth_IC.mat'])); p=R.p; times=R.result.metrics.Time; E0=double(R.result.snapshots{1});
    x=R.x; y=R.y; [X,Y]=meshgrid(x,y);
    fig=figure('Visible','off','Color','w','Position',[50 50 1500 800]); tiledlayout(3,6,'TileSpacing','compact','Padding','compact');
    for j=1:101
        E=double(R.result.snapshots{j}); [a,b,c]=geom(E,p); moved=sqrt(mean((E-E0).^2,'all')); [~,id]=max(E,[],3); [~,id0]=max(E0,[],3);
        F=[F;table(string(form),times(j),moved,a,b,c,mean(id~=id0,'all'),R.result.metrics.Energy(j),'VariableNames',{'Equation','Time','StationaryRMSE','Grain1Area','Radius','SoftGrain1Area','ChangedLabelFraction','Energy'})];
    end
    for m=0:2
        if m>0, S=load(fullfile(runDir,[tags{2*g-2+m} '_Final.mat']),'snaps','times','rmse','x','y','p'); assert(isequal(S.x,x)&&isequal(S.y,y)&&isequaln(S.p,p),'Grid or parameters mismatch'); end
        for k=1:6
            t=(k-1)/5; [d,j]=min(abs(times-t)); assert(d<1e-9); E=double(R.result.snapshots{j});
            if m==0, P=E; name=[form '_FDM']; else, assert(abs(S.times(k)-t)<1e-9); P=double(S.snaps{k}); name=tags{2*g-2+m}; end
            assert(isequal(size(P),size(E))&&all(isfinite(P),'all'));
            nexttile; imagesc(x,y,max(0,min(1,P))); axis image xy off; hold on; contour(X,Y,E(:,:,1),[.5 .5],'w:','LineWidth',0.8); title(sprintf('%s | t=%.1f',strrep(name,'_',' '),t));
            if m==0, continue; end
            err=P-E; rm=sqrt(mean(err.^2,'all')); assert(abs(rm-S.rmse(k))<1e-6,'Stored RMSE mismatch');
            base=sqrt(mean((E-E0).^2,'all')); skill=NaN; if base>1e-12, skill=1-rm/base; end
            % Two genuinely present phases: avoids zero-zero bulk equality.
            sorted=sort(E,3,'descend'); mask=sorted(:,:,2)>=0.1; mask3=repmat(mask,1,1,3); ir=sqrt(mean(err(mask3).^2));
            [a,r,s]=geom(P,p); [ar,rr,sr]=geom(E,p); [~,id]=max(P,[],3); [~,idr]=max(E,[],3);
            T=[T;table(string(name),t,rm,base,skill,ir,mean(mask,'all'),a,ar,r,rr,s,sr,mean(id~=idr,'all'),energy(P,p),energy(E,p),max(abs(sum(P,3)-sum(E,3)),[],'all'),'VariableNames',{'Model','Time','RMSE','StationaryRMSE','Skill','InterfaceRMSE','InterfaceFraction','Area','RefArea','Radius','RefRadius','SoftArea','RefSoftArea','LabelMismatch','Energy','RefEnergy','PhaseSumError'})];
        end
    end
    exportgraphics(fig,fullfile(out,[form '_Microstructures.png']),'Resolution',220); close(fig);
end
writetable(T,fullfile(out,'PINN_Physical_Metrics.csv')); writetable(F,fullfile(out,'FDM_Evolution.csv'));
fig=figure('Visible','off','Color','w'); tiledlayout(2,2); cols={'RMSE','Skill','Radius','Energy'};
for j=1:4
    nexttile; hold on; for m=1:4, q=T(T.Model==string(tags{m}),:); plot(q.Time,q.(cols{j}),'-o','DisplayName',strrep(tags{m},'_',' ')); end
    if j==1 || j>=3
        for g=1:2, if g==1, form='AC'; else, form='NAC'; end; q=F(F.Equation==string(form),:); if j==1, v=q.StationaryRMSE; else, v=q.(cols{j}); end; plot(q.Time,v,'--','DisplayName',[form ' reference']); end
    end
    xlabel('Time'); ylabel(cols{j}); grid on; legend('Location','best','FontSize',7);
end
exportgraphics(fig,fullfile(out,'Physical_Metrics.png'),'Resolution',220); close(fig);
disp(T(T.Time==1,:)); disp(F(F.Time==0|F.Time==1,:)); fprintf('B06.4 COMPLETE: %s\n',out);
function [a,r,s]=geom(E,p)
a=sum(E(:,:,1)>0.5,'all')*p.dx*p.dy; r=sqrt(a/pi); s=sum(E(:,:,1),'all')*p.dx*p.dy;
end
function v=energy(E,p)
b=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3); for i=1:3, for j=i+1:3, b=b+E(:,:,i).^2.*E(:,:,j).^2; end, end
v=p.dx*p.dy*(sum(b,'all')+p.kappa/2*(sum((diff(E,1,2)/p.dx).^2,'all')+sum((diff(E,1,1)/p.dy).^2,'all')));
end
