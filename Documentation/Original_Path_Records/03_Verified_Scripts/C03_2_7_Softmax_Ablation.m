function C03_2_7_Softmax_Ablation
% Publication figure from rounded verified circular ablation tables.
% No training, inference or modification of original results.
root='/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';
assert(isfolder(root),'Verified project root not found: %s',root);
out=fullfile(root,'06_Figures','C03_2_7_Softmax_Ablation',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
% Rows: uniform, interface-biased; columns: hard, soft.
V={ [1.38e-7 7.30e-3;1.47e-7 3.97e-3], ...
    [0.01774 0.01727;0.01217 0.01408], ...
    [0.06495 0.06332;0.04481 0.05161], ...
    [1.643 1.48;0.123 0.780]};
labels={'Maximum partition error','Final field RMSE','Final interface RMSE','Final area error (%)'};
colors=[0.12 0.39 0.70;0.85 0.39 0.12];
f=figure('Color','w','Units','pixels','Position',[80 80 1800 1400],'Visible','off');
pos=[.10 .57 .36 .32;.59 .57 .36 .32;.10 .17 .36 .32;.59 .17 .36 .32];
for k=1:4
 ax=axes(f,'Position',pos(k,:)); hold(ax,'on');
 % Logarithmic bars start at a positive visible baseline, not zero.
 if k==1, base=1e-8; else, base=0; end
 b=bar(ax,V{k},'grouped','BarWidth',.75,'BaseValue',base);
 for j=1:2, b(j).FaceColor=colors(j,:); b(j).EdgeColor='none'; end
 set(ax,'FontName','Times New Roman','FontSize',22,'LineWidth',1.1,'TickDir','out','Box','on','XTick',[1 2],'XTickLabel',{'Uniform','Interface-biased'},'XLim',[.5 2.5]);
 ylabel(ax,labels{k}); title(ax,sprintf('(%c)',char(96+k)),'FontSize',24,'FontWeight','bold');
 if k==1
  set(ax,'YScale','log','YLim',[1e-8 1e-2],'YTick',10.^(-8:2:-2));
 else
  ylim(ax,[0 max(V{k}(:))*1.20]);
 end
end
la=axes(f,'Position',[.18 .035 .64 .055],'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(la,'on');
for j=1:2
 x=.06+(j-1)*.49;
 rectangle(la,'Position',[x .28 .055 .44],'FaceColor',colors(j,:),'EdgeColor','none');
 names={'Hard (Softmax)','Soft (penalty)'};
 text(la,x+.075,.5,names{j},'FontName','Times New Roman','FontSize',23,'VerticalAlignment','middle');
end
stem=fullfile(out,'Fig11_Softmax_Ablation');
exportgraphics(f,[stem '.pdf'],'ContentType','vector');
exportgraphics(f,[stem '.png'],'Resolution',600);
exportgraphics(f,[stem '.tiff'],'Resolution',600);
savefig(f,[stem '.fig']); close(f);
T=table(["Uniform";"Uniform";"Interface-biased";"Interface-biased"],["Hard";"Soft";"Hard";"Soft"],reshape(V{1}.',[],1),reshape(V{2}.',[],1),reshape(V{3}.',[],1),reshape(V{4}.',[],1),'VariableNames',{'Sampling','Enforcement','PartitionMax','FinalRMSE','InterfaceRMSE','AreaErrorPct'});
writetable(T,fullfile(out,'Reported_Ablation.csv'));
E=table(["NAC-U";"NAC-I";"NAC-ITJ"],[1.4218655e-7;1.4151487e-7;1.4480065e-7],'VariableNames',{'Model','PartitionMax'});
writetable(E,fullfile(out,'Elliptical_Seed2026_Partition.csv'));
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Circular T=5 seed 2026; rounded manuscript and supplementary values. Soft penalty=100. No post-normalization. Elliptical seed 2026 values from E01.1, not a soft ablation. Logarithmic bars have baseline 1e-8. No simulation or inference.\n'); fclose(fid);
fprintf('Completed: %s\n',out);
end
