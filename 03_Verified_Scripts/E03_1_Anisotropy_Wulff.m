function E03_1_Anisotropy_Wulff
% Theoretical benchmark only. No FDM, PINN or GPU required.
root=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(root,'03_Verified_Scripts')),'Save in 03_Verified_Scripts first.');
out=fullfile(root,'04_Additional_Experiments','E03_Anisotropic_GB',['E03_1_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
mkdir(out); diary(fullfile(out,'E03_1_Report.txt')); cleanup=onCleanup(@()diary('off'));
kappa=4e-4; L=5; R0=0.3; m=4; theta0=0; rho=1e-3; strengths=[0 .02 .04 .06];
th=linspace(0,2*pi,3601)'; n=[cos(th),sin(th)]; tang=[-sin(th),cos(th)];
rows=table(); curves=table(); C=lines(numel(strengths));
f=figure('Color','w','Position',[100 100 1200 800]); tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax1=nexttile(tl); hold(ax1,'on'); axis(ax1,'equal'); grid(ax1,'on'); title(ax1,'(a) GB energy polar plot'); xlabel(ax1,'\gamma cos\theta / \gamma_0'); ylabel(ax1,'\gamma sin\theta / \gamma_0');
ax2=nexttile(tl); hold(ax2,'on'); grid(ax2,'on'); title(ax2,'(b) Interfacial stiffness'); xlabel(ax2,'Normal angle (deg)'); ylabel(ax2,'(\gamma+\gamma^{\prime\prime})/\gamma_0');
ax3=nexttile(tl); hold(ax3,'on'); axis(ax3,'equal'); grid(ax3,'on'); title(ax3,'(c) Equal-area theoretical Wulff contours'); xlabel(ax3,'x'); ylabel(ax3,'y');
ax4=nexttile(tl); hold(ax4,'on'); grid(ax4,'on'); title(ax4,'(d) Wulff curvature'); xlabel(ax4,'Normal angle (deg)'); ylabel(ax4,'Curvature');
for j=1:numel(strengths)
 e=strengths(j); a=1+e*cos(m*(th-theta0)); ap=-m*e*sin(m*(th-theta0)); stiff=1+(1-m^2)*e*cos(m*(th-theta0)); assert(min(stiff)>0);
 W=a.*n+ap.*tang; Aexact=pi*(1+(1-m^2)*e^2/2); Anum=polyarea(W(:,1),W(:,2)); assert(abs(Anum-Aexact)<1e-5);
 scale=sqrt(pi*R0^2/Aexact); W=scale*W; curv=1./(scale*stiff);
 % Check Wulff half-plane inequalities for a subset of support normals.
 ids=1:10:numel(th); support=max(W*n(ids,:)',[],1)'; err=max(abs(support-scale*a(ids))); assert(err<1e-8);
 label=sprintf('epsilon = %.2f',e);
 plot(ax1,a.*n(:,1),a.*n(:,2),'Color',C(j,:),'LineWidth',1.6,'DisplayName',label);
 plot(ax2,th*180/pi,stiff,'Color',C(j,:),'LineWidth',1.6,'DisplayName',label);
 plot(ax3,W(:,1),W(:,2),'Color',C(j,:),'LineWidth',1.6,'DisplayName',label);
 plot(ax4,th*180/pi,curv,'Color',C(j,:),'LineWidth',1.6,'DisplayName',label);
 rows=[rows;table(e,min(a),max(a),min(stiff),max(stiff),Aexact,Anum,scale,polyarea(W(:,1),W(:,2)),err,'VariableNames',{'Epsilon','EnergyMin','EnergyMax','StiffnessMin','StiffnessMax','UnscaledAreaExact','UnscaledAreaNumerical','Scale','ScaledArea','SupportMaxError'})];
 curves=[curves;table(repmat(e,numel(th),1),th,a,ap,stiff,W(:,1),W(:,2),curv,'VariableNames',{'Epsilon','ThetaRad','EnergyRatio','EnergyDerivative','StiffnessRatio','WulffX','WulffY','Curvature'})];
end
for ax=[ax1 ax2 ax3 ax4], set(ax,'FontName','Times New Roman','FontSize',12,'LineWidth',1,'Box','on'); legend(ax,'Location','best'); end
xlim(ax2,[0 360]); xlim(ax4,[0 360]);
% Regularized energy gradient test at zero, small and interface-scale gradients.
rng(2026); P=[0 0;rho 0;rho rho;1e-2 -2e-2;randn(100,2)*10]; E=0.04;
J=flux(P,E,kappa,rho); h=1e-6; Jfd=zeros(size(P));
for d=1:2, D=zeros(size(P)); D(:,d)=h; Jfd(:,d)=(energy(P+D,E,kappa,rho)-energy(P-D,E,kappa,rho))/(2*h); end
fluxError=max(abs(J-Jfd),[],'all'); isoError=max(abs(flux(P,0,kappa,rho)-kappa*P),[],'all');
assert(all(isfinite(J),'all') && fluxError<1e-8 && isoError<1e-14,'Flux verification failed');
% Sample the Hessian of regularized energy (not a proof of ellipticity).
Ptest=[0 0; reshape(logspace(-6,2,60)'*cos(th(1:30:end))',[],1), reshape(logspace(-6,2,60)'*sin(th(1:30:end))',[],1)];
hh=1e-7; H=zeros(size(Ptest,1),2,2);
for d=1:2, D=zeros(size(Ptest)); D(:,d)=hh; H(:,:,d)=(flux(Ptest+D,E,kappa,rho)-flux(Ptest-D,E,kappa,rho))/(2*hh); end
lmin=inf; symerr=0; for j=1:size(H,1), M=squeeze(H(j,:,:)); lmin=min(lmin,min(eig((M+M')/2))); symerr=max(symerr,max(abs(M-M'),[],'all')); end
fprintf('Flux derivative max absolute difference: %.12g\n',fluxError); fprintf('Isotropic flux max difference: %.12g\n',isoError); fprintf('Sampled Hessian minimum eigenvalue: %.12g; symmetry difference: %.12g\n',lmin,symerr); assert(lmin>0,'Sampled ellipticity failed');
writetable(rows,fullfile(out,'E03_1_WulffSummary.csv')); writetable(curves,fullfile(out,'E03_1_WulffCurves.csv'));
save(fullfile(out,'E03_1_Theory.mat'),'kappa','L','R0','m','theta0','rho','strengths','rows','curves','fluxError','isoError','lmin','symerr');
exportgraphics(f,fullfile(out,'E03_1_Wulff.png'),'Resolution',600); exportgraphics(f,fullfile(out,'E03_1_Wulff.pdf'),'ContentType','vector'); savefig(f,fullfile(out,'E03_1_Wulff.fig'));
disp(rows); fprintf('E03.1 THEORY CHECKS PASS: %s\n',out);
end
function f=energy(P,e,k,rho)
x=P(:,1); y=P(:,2); s=x.^2+y.^2; H=x.^4-6*x.^2.*y.^2+y.^4; a=1+e*H./(s+rho^2).^2; f=k/2*s.*a.^2;
end
function J=flux(P,e,k,rho)
x=P(:,1); y=P(:,2); s=x.^2+y.^2; d=s+rho^2; H=x.^4-6*x.^2.*y.^2+y.^4; gradH=[4*x.^3-12*x.*y.^2,4*y.^3-12*y.*x.^2]; a=1+e*H./d.^2; gradA=e*(gradH./d.^2-4*H.*P./d.^3); J=k*(a.^2.*P+s.*a.*gradA);
end
