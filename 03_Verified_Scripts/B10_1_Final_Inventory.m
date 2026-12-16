function B10_1_Final_Inventory
% Read-only audit of frozen full runs. No GPU, no training, no source writes.
work=fileparts(fileparts(mfilename('fullpath')));
a=fullfile(work,'04_Additional_Experiments');
out=fullfile(work,'05_Results','B10_1_Final_Inventory',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out);
base=fullfile(a,'B08_Thin_NAC_Full','run_20261204_124325');
ext=fullfile(a,'B08_2f_TJ_Adaptive_Full','run_20261204_172840');
t10=fullfile(a,'B08_3_Long_Horizon_T10','run_20261204_191531');
t20=fullfile(a,'B08_4_Long_Horizon_T20','run_20261204_213833');
ms=fullfile(a,'B09_1_MultiSeed_T5','run_20261205_064454');
soft=fullfile(a,'B09_2_Softmax_Ablation','run_20261205_133405');
D={base,5,2026,["NAC_U","NAC_I"];ext,5,2026,["NAC_ITJ","NAC_A"];t10,10,2026,["NAC_U","NAC_I","NAC_A"];t20,20,2026,["NAC_U","NAC_I"];fullfile(ms,'seed_2027'),5,2027,["NAC_U","NAC_I","NAC_ITJ","NAC_A"];fullfile(ms,'seed_2028'),5,2028,["NAC_U","NAC_I","NAC_ITJ","NAC_A"];soft,5,2026,["NAC_Soft_U","NAC_Soft_I"]};
M=table(); F=table(); C=table();
ref=load(fullfile(base,'Configuration.mat'),'V','VI','VB','VIC');
for i=1:size(D,1)
    d=D{i,1}; T=D{i,2}; seed=D{i,3};
    config=fullfile(d,'Configuration.mat'); configOK=false; sameValidation=false; configNote="";
    try
        q=load(config,'cfg','p','V','VI','VB','VIC','times');
        configOK=q.cfg.T==T && q.cfg.seed==seed && q.cfg.epochs==4000 && q.cfg.warmup==1000 && q.cfg.hiddenLayers==9 && q.cfg.width==40 && q.cfg.batchF==4096 && q.cfg.batchIC==4096 && q.cfg.batchBC==512 && q.cfg.wIC==100 && q.cfg.wBC==10 && q.p.L==5 && q.p.alpha_t==1 && abs(q.p.kappa-.0004)<1e-12 && abs(q.p.delta-.04)<1e-12 && isequal(q.times(:),(0:T)');
        sameValidation=isequal(q.V,ref.V)&&isequal(q.VI,ref.VI)&&isequal(q.VB,ref.VB)&&isequal(q.VIC,ref.VIC);
    catch ME, configNote=string(ME.message); end
    C=[C;table(string(d),T,seed,configOK,sameValidation,configNote,'VariableNames',{'Directory','Horizon','Seed','ConfigOK','SameNormalizedValidation','Note'})];
    for tag=D{i,4}
        final=fullfile(d,char(tag+"_Final.mat"));
        required=["cpuNet","hist","warmHistory","cfg","p","x","y","times","snaps","rmse","row"];
        schema=false; dataOK=false; note=""; finalRMSE=NaN; maxSum=NaN; histRows=NaN; nParams=NaN; activation="";
        try
            w=whos('-file',final); schema=all(ismember(required,string({w.name})));
            assert(schema,'Missing expected final MAT variables');
            b=load(final,'cpuNet','hist','warmHistory','cfg','p','x','y','times','snaps','rmse','row');
            histRows=size(b.hist,1); nParams=sum(cellfun(@numel,b.cpuNet.Learnables.Value)); activation=string(class(b.cpuNet.Layers(end)));
            maxSum=0; finite=true; shape=true; bounds=true;
            for k=1:numel(b.snaps)
                E=double(b.snaps{k}); shape=shape&&isequal(size(E),[201 201 3]); finite=finite&&all(isfinite(E(:))); bounds=bounds&&all(E(:)>=-1e-7 & E(:)<=1+1e-7); maxSum=max(maxSum,max(abs(sum(E,3)-1),[],'all'));
            end
            finalRMSE=b.rmse(end);
            dataOK=isa(b.cpuNet,'dlnetwork')&&histRows==4000&&all(isfinite(b.hist(:)))&&numel(b.warmHistory)==1000&&all(isfinite(b.warmHistory(:)))&&b.cfg.seed==seed&&b.cfg.T==T&&b.cfg.epochs==4000&&isequal(b.times(:),(0:T)')&&numel(b.snaps)==T+1&&numel(b.rmse)==T+1&&all(isfinite(b.rmse(:)))&&shape&&finite&&bounds&&abs(finalRMSE-b.row.FinalRMSE)<1e-12;
            clear b E;
        catch ME, note=string(ME.message); end
        ck=0; missing=""; bad="";
        for e=100:100:4000
            path=fullfile(d,sprintf('%s_epoch_%05d.mat',tag,e));
            if ~isfile(path), missing=missing+" "+string(e); continue; end
            ck=ck+1;
            try
                w=whos('-file',path); assert(all(ismember(["cpuNet","epoch","history","cfg","p"],string({w.name})))); z=load(path,'epoch'); assert(z.epoch==e);
            catch, bad=bad+" "+string(e); end
        end
        tm=isfile(fullfile(d,char(tag+"_TimeMetrics.csv")));
        ph=isfile(fullfile(d,char(tag+"_Physical.csv"))); % original U/I physical files live in ext
        if strcmp(d,base), ph=isfile(fullfile(ext,char(tag+"_Physical.csv"))); end
        pools=0; if tag=="NAC_A", for e=101:100:3901, pools=pools+isfile(fullfile(d,sprintf('AdaptivePool_epoch_%05d.mat',e))); end, end
        expectedPools=39*double(tag=="NAC_A");
        hard=~startsWith(tag,"NAC_Soft"); constraintOK=~hard || maxSum<1e-6;
        pass=configOK&&sameValidation&&schema&&dataOK&&constraintOK&&ck==40&&strlength(bad)==0&&tm&&ph&&pools==expectedPools;
        M=[M;table(tag,T,seed,string(final),schema,dataOK,histRows,nParams,activation,finalRMSE,maxSum,ck,missing,bad,tm,ph,pools,expectedPools,pass,note,'VariableNames',{'Model','Horizon','Seed','FinalPath','SchemaOK','DataOK','HistoryRows','Parameters','LastLayerClass','StoredFinalRMSE','StoredPartitionMax','CheckpointCount','MissingEpochs','BadCheckpointEpochs','TimeCSV','PhysicalCSV','AdaptivePools','ExpectedPools','InventoryPass','Note'})];
        fprintf('%s T=%d seed=%d | checkpoints %d/40 | pools %d/%d | PASS=%d\n',tag,T,seed,ck,pools,expectedPools,pass);
    end
    entries=dir(fullfile(d,'*')); entries=entries(~[entries.isdir]);
    for k=1:numel(entries), F=[F;table(string(fullfile(d,entries(k).name)),entries(k).bytes,'VariableNames',{'Path','Bytes'})]; end
end
writetable(M,fullfile(out,'Model_Inventory.csv')); writetable(C,fullfile(out,'Configuration_Audit.csv')); writetable(F,fullfile(out,'File_Inventory.csv'));
assert(height(M)==19); fprintf('\nModels passing: %d/19\nCheckpoints present: %d/760\nAdaptive pools present: %d/%d\nOutput: %s\n',sum(M.InventoryPass),sum(M.CheckpointCount),sum(M.AdaptivePools),sum(M.ExpectedPools),out); disp(M(:,{'Model','Horizon','Seed','StoredFinalRMSE','StoredPartitionMax','InventoryPass','Note'}));
% Source presence inventory (not source equivalence or cryptographic verification).
scripts=["B08_1_Thin_NAC_PINN_Training.m","B08_2f_TJ_Adaptive_Full.m","B08_3_Long_Horizon_T10.m","B08_4_Long_Horizon_T20.m","B09_1_MultiSeed_T5.m","B09_2_Softmax_Ablation.m"]';
paths=fullfile(work,'03_Verified_Scripts',scripts); present=isfile(paths); writetable(table(scripts,paths,present),fullfile(out,'Source_Inventory.csv'));
end
