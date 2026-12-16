% C03.2.1: Supplementary FDM convergence figure, both geometries.
% Uses documented rounded convergence values, not newly computed solutions.
% Sources: existing circular supplementary convergence table; final E01
% verified master record, numerical verification table (7 Dec 2026).
clear; close all; clc;
root='/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';
assert(isfolder(root),'Verified work directory not found. Edit root if moved.');
out=fullfile(root,'06_Figures','C03_2_1_FDM_Convergence_v3',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
% columns: time, spatial coarse/fine, temporal coarse/fine, reported orders
C=[1 8.510e-4 2.016e-4 1.236e-7 6.178e-8 2.077 1;2 9.308e-4 2.207e-4 1.163e-7 5.817e-8 2.077 1;5 1.175e-3 2.783e-4 1.019e-7 5.095e-8 2.078 1;10 1.664e-3 3.941e-4 1.162e-7 5.811e-8 2.078 1;15 2.314e-3 5.503e-4 1.508e-7 7.542e-8 2.072 1;20 3.204e-3 7.652e-4 2.119e-7 1.059e-7 2.066 1];
E=[1 8.877e-4 2.104e-4 1.894e-7 9.468e-8 2.077 1;2 9.943e-4 2.360e-4 1.539e-7 7.697e-8 2.075 1;3 1.120e-3 2.662e-4 1.456e-7 7.281e-8 2.073 1;4 1.255e-3 2.983e-4 1.458e-7 7.291e-8 2.073 1;5 1.389e-3 3.300e-4 1.529e-7 7.646e-8 2.074 1];
vars={'Time','SpatialCoarse','SpatialFine','TemporalCoarse','TemporalFine','OrderSpace','OrderTime'};
writetable(array2table(C,'VariableNames',vars),fullfile(out,'Circular_reported_values.csv'));
writetable(array2table(E,'VariableNames',vars),fullfile(out,'Elliptical_reported_values.csv'));
assert(all(C(:,2)>C(:,3)) && all(E(:,2)>E(:,3)) && all(C(:,4)>C(:,5)) && all(E(:,4)>E(:,5)));
% Explicit axes positions reserve a dedicated legend strip.
f=figure('Color','w','Units','pixels','Position',[50 50 1800 1550]);
font='Times New Roman'; blue=[.12 .39 .70]; orange=[.86 .38 .12];
pos=[.12 .64 .35 .28; .60 .64 .35 .28; .12 .20 .35 .28; .60 .20 .35 .28];
for k=1:4
 ax=axes('Parent',f,'Units','normalized','Position',pos(k,:)); hold(ax,'on'); box(ax,'on');
 set(ax,'FontName',font,'FontSize',22,'LineWidth',1.2,'TickDir','out','XLim',[0 20.5],'XTick',[0 5 10 15 20]);
 if k<=2
  j=2*k;
  plot(ax,C(:,1),C(:,j),'-o','Color',blue,'LineWidth',2,'MarkerSize',8);
  plot(ax,C(:,1),C(:,j+1),'--o','Color',blue,'LineWidth',2,'MarkerSize',8,'MarkerFaceColor',blue);
  plot(ax,E(:,1),E(:,j),'-s','Color',orange,'LineWidth',2,'MarkerSize',8);
  plot(ax,E(:,1),E(:,j+1),'--s','Color',orange,'LineWidth',2,'MarkerSize',8,'MarkerFaceColor',orange);
  if k==1
   set(ax,'YScale','log','YLim',[1.7e-4 3.8e-3],'YTick',[2e-4 5e-4 1e-3 2e-3 3e-3], ...
    'YTickLabel',{'2e-4','5e-4','1e-3','2e-3','3e-3'});
   ylabel(ax,'Spatial RMSE'); title(ax,'(a) Spatial refinement');
  else
   set(ax,'YScale','linear','YLim',[.4e-7 2.3e-7],'YTick',[.5 1 1.5 2]*1e-7);
   ax.YAxis.Exponent=-7;
   ylabel(ax,'Temporal RMSE'); title(ax,'(b) Temporal refinement');
  end
 else
  j=k+3;
  if k==3, yline(ax,2,':k','LineWidth',1.5); ylim(ax,[1.98 2.10]); title(ax,'(c) Spatial order');
  else, yline(ax,1,':k','LineWidth',1.5); ylim(ax,[.95 1.05]); title(ax,'(d) Temporal order'); end
  plot(ax,C(:,1),C(:,j),'-o','Color',blue,'LineWidth',2,'MarkerSize',9);
  plot(ax,E(:,1),E(:,j),'-s','Color',orange,'LineWidth',2,'MarkerSize',6);
  ylabel(ax,'Observed order');
 end
 xlabel(ax,'Time');
 % Keep titles and x-labels separated by a dedicated inter-row gap.
 ax.PositionConstraint='innerposition';
end
% Dedicated invisible axes: legend cannot overlap or resize data panels.
axLeg=axes('Parent',f,'Units','normalized','Position',[.06 .045 .88 .065], ...
 'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(axLeg,'on');
xx=[.01 .22 .41 .63 .82];
labels={'Circular: coarse','Circular: fine','Elliptical: coarse','Elliptical: fine','Ideal order'};
colors={blue,blue,orange,orange,[0 0 0]}; styles={'-','--','-','--',':'};
markers={'o','o','s','s','none'};
for k=1:5
 plot(axLeg,xx(k)+[0 .037],[.5 .5],'Color',colors{k},'LineStyle',styles{k},'LineWidth',2);
 if k<5
  face='none'; if mod(k,2)==0, face=colors{k}; end
  plot(axLeg,xx(k)+.0185,.5,'LineStyle','none','Marker',markers{k}, ...
   'MarkerSize',8,'Color',colors{k},'MarkerFaceColor',face,'LineWidth',1.5);
 end
 text(axLeg,xx(k)+.044,.5,labels{k},'FontName',font,'FontSize',18, ...
  'VerticalAlignment','middle','Interpreter','none');
end
drawnow;
% Temporal orders coincide to the precision reported in the source tables.
exportgraphics(f,fullfile(out,'FigS01_FDM_Convergence.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(out,'FigS01_FDM_Convergence.png'),'Resolution',600);
exportgraphics(f,fullfile(out,'FigS01_FDM_Convergence.tiff'),'Resolution',600);
savefig(f,fullfile(out,'FigS01_FDM_Convergence.fig'));
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Values transcribed from rounded circular supplementary table and final E01 numerical verification table. No interpolation or rerun. Lines connect reported times. Elliptical horizon 5; circular horizon 20. Temporal orders coincide at reported precision.\n'); fclose(fid);
fprintf('Outputs: %s\n',out);
