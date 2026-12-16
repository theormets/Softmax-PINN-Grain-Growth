function B10_3_Consolidated_Tables
% Read-only aggregation of the verified B10.2 outputs. No training.
work=fileparts(fileparts(mfilename('fullpath')));
src=fullfile(work,'05_Results','B10_2_Independent_Reevaluation','20261205_151841_557');
A=readtable(fullfile(src,'Model_Reevaluation.csv'),'TextType','string');
G=readtable(fullfile(src,'All_TimeMetrics.csv'),'TextType','string');
P=readtable(fullfile(src,'All_Physical.csv'),'TextType','string');
C=readtable(fullfile(src,'All_PartitionMetrics.csv'),'TextType','string');
assert(height(A)==19 && all(A.AuditPass) && all(A.DerivativePass));
assert(height(G)==159 && height(P)==318);
assert(height(unique(A(:,{'Model','Horizon','Seed'}),'rows'))==19);
assert(all(G.RMSEDifference<=1e-6));
out=fullfile(work,'05_Results','B10_3_Consolidated_Tables',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out); diary(fullfile(out,'B10_3_Report.txt')); cleanup=onCleanup(@() diary('off'));
A.FinalAreaRelativeErrorPct=zeros(height(A),1); A.FinalArea=zeros(height(A),1); A.RefFinalArea=zeros(height(A),1);
A.MeanInterfaceRMSE=zeros(height(A),1); A.FinalSkill=zeros(height(A),1); A.R2Slope=zeros(height(A),1); A.RefR2Slope=zeros(height(A),1); A.R2SlopeErrorPct=zeros(height(A),1);
A.EnergyDrop=zeros(height(A),1); A.RefEnergyDrop=zeros(height(A),1); A.EnergyDropCapturedPct=zeros(height(A),1); A.EnergyRiseCount=zeros(height(A),1); A.FinalTJAngleMAE=nan(height(A),1); A.FinalTJPositionError=nan(height(A),1); A.FinalValidTJCount=zeros(height(A),1); A.PrematureAreaLoss=false(height(A),1);
A.UniformSumRMSE=zeros(height(A),1); A.InterfaceSumRMSE=zeros(height(A),1);
% Reference area recovered directly from saved FDM snapshots, never inferred from absolute error.
F=load(fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'p','result','times');
refArea=zeros(21,1);
for t=0:20
 [d,j]=min(abs(F.times(:)-t)); assert(d<1e-8); [~,lab]=max(F.result.snapshots{j},[],3); refArea(t+1)=nnz(lab==1)*F.p.dx*F.p.dy;
end
for i=1:height(A)
 t=A.Horizon(i); m=A.Model(i); s=A.Seed(i);
 g=sortrows(G(G.Model==m & G.Horizon==t & G.Seed==s,:),'Time');
 p=P(P.Model==m & P.Horizon==t & P.Seed==s,:); q=sortrows(p(p.Side==1,:),'Time');
 c=C(C.Model==m & C.Horizon==t & C.Seed==s,:);
 assert(isequal(g.Time,(0:t)') && isequal(q.Time,(0:t)') && height(p)==2*(t+1));
 assert(sum(p.Valid & p.Time>0)==A.ValidTJCount(i));
 assert(max(abs(q.AreaError-abs(q.Area-refArea(1:t+1))))<1e-10);
 A.FinalArea(i)=q.Area(end); A.RefFinalArea(i)=refArea(t+1); A.FinalAreaRelativeErrorPct(i)=100*abs(q.Area(end)-refArea(t+1))/refArea(t+1);
 A.MeanInterfaceRMSE(i)=mean(g.InterfaceRMSE(2:end)); A.FinalSkill(i)=g.Skill(end);
 % Equivalent radius squared = area/pi. OLS over all integer times, including t=0.
 z=polyfit(q.Time,q.Area/pi,1); r=polyfit(q.Time,refArea(1:t+1)/pi,1); A.R2Slope(i)=z(1); A.RefR2Slope(i)=r(1); A.R2SlopeErrorPct(i)=100*abs(z(1)-r(1))/abs(r(1));
 A.EnergyDrop(i)=q.Energy(1)-q.Energy(end); A.RefEnergyDrop(i)=q.RefEnergy(1)-q.RefEnergy(end); A.EnergyDropCapturedPct(i)=100*A.EnergyDrop(i)/A.RefEnergyDrop(i); A.EnergyRiseCount(i)=sum(diff(q.Energy)>1e-10);
 f=p.Time==t & p.Valid; A.FinalValidTJCount(i)=sum(f); A.FinalTJAngleMAE(i)=mean(p.TJAngleMAE(f),'omitnan'); A.FinalTJPositionError(i)=mean(p.TJPositionError(f),'omitnan');
 A.PrematureAreaLoss(i)=any(q.Area==0 & refArea(1:t+1)>0);
 A.UniformSumRMSE(i)=c.SumRMSE(c.Region=="UniformValidation"); A.InterfaceSumRMSE(i)=c.SumRMSE(c.Region=="InterfaceValidation");
end
A.TrainingMinutes=A.TrainingSeconds/60;
A.TJValidFraction=A.ValidTJCount./A.ExpectedTJCount;
writetable(A,fullfile(out,'All19_Verified_Metrics.csv'));
base=A.Horizon==5 & ~startsWith(A.Model,"NAC_Soft"); B=A(base,:); assert(height(B)==12);
metrics={'IC_RMSE','PDE_Uniform_RMSE','PDE_Interface_RMSE','BC_RMSE','MeanPositiveTimeRMSE','FinalRMSE','MeanInterfaceRMSE','FinalInterfaceRMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','PartitionMax','UniformSumRMSE','InterfaceSumRMSE','TrainingMinutes','FinalSkill','EnergyDropCapturedPct'};
S=table(); E=table(); paired=table();
models=["NAC_U","NAC_I","NAC_ITJ","NAC_A"];
for m=models
 b=sortrows(B(B.Model==m,:),'Seed'); assert(isequal(b.Seed,[2026;2027;2028]));
 for k=1:numel(metrics)
  name=metrics{k}; v=b.(name); ok=isfinite(v); % Do not omit failed runs from field or area statistics.
  S=[S;table(m,string(name),sum(ok),mean(v(ok)),std(v(ok),0),sum(b.ValidTJCount),sum(b.ExpectedTJCount),'VariableNames',{'Model','Metric','NFiniteSeeds','Mean','SampleSD','ValidTJCount','ExpectedTJCount'})];
 end
 E=[E;table(m,sum(b.PrematureAreaLoss),height(b),sum(b.ValidTJCount),sum(b.ExpectedTJCount),'VariableNames',{'Model','PrematureAreaLossRuns','TotalRuns','ValidTJCount','ExpectedTJCount'})];
end
% Paired effect: positive = smaller error for comparison method. TJ comparisons require full validity.
for pair=["NAC_U","NAC_I";"NAC_I","NAC_ITJ";"NAC_I","NAC_A"]'
 ref=pair(1); cmp=pair(2);
 for s=2026:2028
  a=B(B.Model==ref & B.Seed==s,:); b=B(B.Model==cmp & B.Seed==s,:);
  for name=["FinalRMSE","FinalInterfaceRMSE","FinalAreaRelativeErrorPct","MeanTJAngleMAE","MeanTJPositionError"]
   x=a.(char(name)); y=b.(char(name)); valid=isfinite(x)&&isfinite(y)&&x>0;
   if startsWith(name,"MeanTJ"), valid=valid && a.ValidTJCount==a.ExpectedTJCount && b.ValidTJCount==b.ExpectedTJCount; end
   effect=NaN; if valid, effect=100*(x-y)/x; end
   paired=[paired;table(ref,cmp,s,name,x,y,valid,effect,'VariableNames',{'Baseline','Comparison','Seed','Metric','BaselineValue','ComparisonValue','Comparable','ErrorReductionPct'})];
  end
 end
end
writetable(B,fullfile(out,'T5_IndividualSeeds.csv')); writetable(S,fullfile(out,'T5_MeanSD.csv')); writetable(E,fullfile(out,'T5_FailureCounts.csv')); writetable(paired,fullfile(out,'T5_PairedEffects.csv'));
H=A(A.Seed==2026 & ~startsWith(A.Model,"NAC_Soft"),:); writetable(H,fullfile(out,'Horizon_Comparison.csv'));
D=A(A.Seed==2026 & A.Horizon==5 & ismember(A.Model,["NAC_U","NAC_I","NAC_Soft_U","NAC_Soft_I"]),:); assert(height(D)==4); writetable(D,fullfile(out,'Softmax_Ablation.csv'));
fprintf('B10.3 complete | models %d | snapshots %d | TJ valid %d/%d\n',height(A),height(G),sum(A.ValidTJCount),sum(A.ExpectedTJCount));
disp(A(:,{'Model','Horizon','Seed','FinalRMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount','ExpectedTJCount','PrematureAreaLoss'}));
disp(S(ismember(S.Metric,["FinalRMSE","FinalAreaRelativeErrorPct","MeanTJAngleMAE","MeanTJPositionError"]),:)); disp(E);
fprintf('Output: %s\n',out);
end
