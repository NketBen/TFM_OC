function RFID_RSSI_AoA_Diagnostics_v2_2_2026(root)
% Diagnostico offline V2.2. No modifica V2.1 ni repite simulaciones.
if nargin<1, root=fullfile('results','comparison_v21_standard'); end
assert(isfile(fullfile(root,'replicas.csv')),'No se encuentra replicas.csv');
out=fullfile(root,'diagnostics_v22'); if ~exist(out,'dir'), mkdir(out); end
T=readtable(fullfile(root,'replicas.csv')); keys={'RX','Scenario','LossLevel','Replica'};
assert(height(unique(T(:,[keys {'Method'}])))==height(T),'Registros duplicados');
R=T(T.Method==1,:); A=T(T.Method==2,:);
% Usar nombres propios para evitar dependencia de sufijos de innerjoin.
R=sortrows(R,keys); A=sortrows(A,keys); assert(isequal(R(:,keys),A(:,keys)));
P=R(:,keys); P.AoAminusRSSI_pp=A.Global2m_pct-R.Global2m_pct; P.RSSIminusAoA_mean_m=R.Mean_m-A.Mean_m;
writetable(P,fullfile(out,'paired_differences.csv'));
G=unique(T(:,keys(1:3))); C=[]; S=[];
metrics={'Coverage_pct','Global2m_pct','Mean_m','RMSE_m','P90_m'};
for i=1:height(G)
 k=T.RX==G.RX(i)&T.Scenario==G.Scenario(i)&T.LossLevel==G.LossLevel(i);
 p=P.RX==G.RX(i)&P.Scenario==G.Scenario(i)&P.LossLevel==G.LossLevel(i);
 [m,l,h,n]=ci(P.AoAminusRSSI_pp(p)); C=[C;G.RX(i) G.Scenario(i) G.LossLevel(i) n m l h]; %#ok<AGROW>
 for method=1:2
  q=T(k&T.Method==method,:); row=[G.RX(i) G.Scenario(i) G.LossLevel(i) method height(q)];
  for j=1:numel(metrics), [m,l,h]=ci(q.(metrics{j})); row=[row m l h]; end %#ok<AGROW>
  S=[S;row]; %#ok<AGROW>
 end
end
CT=array2table(C,'VariableNames',{'RX','Scenario','LossLevel','N','Difference_pp','CI_low','CI_high'}); writetable(CT,fullfile(out,'paired_CI95.csv'));
names={'RX','Scenario','LossLevel','Method','N'}; for j=1:numel(metrics), names=[names {[metrics{j} '_mean'],[metrics{j} '_low'],[metrics{j} '_high']}]; end
ST=array2table(S,'VariableNames',names); ST.O2_mean_pass=ST.Global2m_pct_mean>=90; ST.O2_CI_pass=ST.Global2m_pct_low>=90; writetable(ST,fullfile(out,'metrics_CI95.csv'));
for s=unique(T.Scenario)'
 for e=unique(T.LossLevel)'
  f=figure('Visible','off'); hold on; for m=1:2, q=sortrows(ST(ST.Scenario==s&ST.LossLevel==e&ST.Method==m,:),'RX'); y=q.Global2m_pct_mean; errorbar(q.RX,y,y-q.Global2m_pct_low,q.Global2m_pct_high,'-o','LineWidth',1.4); end
  yline(90,'--'); xlabel('Receptores'); ylabel('Precision global <=2 m (%)'); ylim([0 105]); legend('RSSI M10','AoA M4','O2','Location','best'); grid on; title(sprintf('S%d E%d: media e IC95%%',s,e)); savefigs(f,out,sprintf('precision_S%d_E%d',s,e));
 end
end
F=dir(fullfile(root,'example_RX*_S*_E*.mat')); assert(~isempty(F),'No hay archivos example MAT');
D=[]; B=[]; H=[]; L=[]; U=[]; V=[];
for i=1:numel(F)
 tok=regexp(F(i).name,'example_RX(\d+)_S(\d+)_E(\d+)\.mat','tokens','once'); if isempty(tok), continue; end
 id=str2double(tok); d=load(fullfile(root,F(i).name)); c=d.c; z=d.rt.z; mask=isfinite(z); assert(isequal(mask,logical(d.at.mask))); assert(isequal(d.rt.truth,d.at.truth));
 nr=sum(mask,3); rawOK=all(isfinite(d.at.raw),3); p=d.rt.truth; [nt,ns,~]=size(p); n=nt*ns; xy=reshape(p,[],2); errors={d.er,d.ea}; tag=sprintf('RX%d_S%d_E%d',id);
 f=figure('Visible','off'); hold on;
 for m=1:2
  err=errors{m}; valid=isfinite(err); x=sort(err(valid)); stairs([0;x(:)],[0;(1:numel(x))'/n],'LineWidth',1.5);
  % Denominador global: los fallos no desaparecen de la CDF.
  D=[D;id m n 100*mean(valid(:)) 100*mean(nr(:)>=3) 100*mean(nr(:)>=1) 100*mean(rawOK(:)) 100*mean(valid(:)&nr(:)>=3) 100*mean(err(:)<=2) 100*mean(valid(:)&err(:)>5) 100*mean(valid(:)&err(:)>10) 100*mean(valid(:)&err(:)>20)]; %#ok<AGROW>
  for k=0:id(1), sel=nr==k; if any(sel(:)), B=[B;id m k nnz(sel) 100*mean(valid(sel)) 100*mean(err(sel)<=2) 100*mean(valid(sel)&err(sel)>10)]; end; end %#ok<AGROW>
  for t=1:ns, v=err(:,t); H=[H;id m t (t-c.changeStep)*c.dt mean(v(isfinite(v))) 100*mean(v<=2) 100*mean(isfinite(v))]; end %#ok<AGROW>
  % Recuperacion: dos muestras consecutivas <=2 m tras el salto.
  delays=nan(nt,1); for a=1:nt, good=err(a,c.changeStep:end)<=2; k=find(good(1:end-1)&good(2:end),1); if ~isempty(k), delays(a)=(k-1)*c.dt; end; end
  U=[U;id m nt nnz(isfinite(delays)) 100*mean(isfinite(delays)) mean(delays(isfinite(delays))) 100*mean(delays<=3*c.dt)]; %#ok<AGROW>
  f2=figure('Visible','off'); scatter(xy(valid(:),1),xy(valid(:),2),14,err(valid),'filled'); hold on; geometry(d.A,c); colorbar; caxis([0 10]); title(sprintf('%s metodo %d: error (m), escala 0-10',tag,m)); savefigs(f2,out,sprintf('map_error_%s_M%d',tag,m));
  f2=figure('Visible','off'); histogram(err(valid),0:1:max(21,ceil(max([0;err(valid)])))); xlabel('Error (m)'); ylabel('Frecuencia'); title(sprintf('%s metodo %d',tag,m)); grid on; savefigs(f2,out,sprintf('hist_%s_M%d',tag,m));
 end
 xlabel('Error (m)'); ylabel('Fraccion global'); ylim([0 1]); xline(2,'--'); legend('RSSI M10','AoA M4','2 m','Location','best'); grid on; title(tag,'Interpreter','none'); savefigs(f,out,['cdf_' tag]);
 f=figure('Visible','off'); hold on; for m=1:2, q=H(H(:,1)==id(1)&H(:,2)==id(2)&H(:,3)==id(3)&H(:,4)==m,:); plot(q(:,6),q(:,8),'-o'); end; xline(0,'--'); xlabel('Tiempo relativo a reubicacion (s)'); ylabel('Precision global (%)'); legend('RSSI','AoA','Reubicacion'); grid on; savefigs(f,out,['temporal_' tag]);
 % Clasificacion geometrica segun el modelo original V2.1 (no corregido).
 hits=zeros(n,id(1)); for a=1:id(1), hits(:,a)=rackhits(xy,d.A(a,:),c.racks); end
 ang=reshape(d.at.angles,n,[]); theta=atan2d(xy(:,2)-d.A(:,2)',xy(:,1)-d.A(:,1)'); ae=abs(mod(ang-theta+180,360)-180); mk=reshape(mask,n,[]);
 for los=0:1, sel=(hits==0)==logical(los); obs=sel&mk; L=[L;id los nnz(sel) nnz(obs) 100*nnz(obs)/nnz(sel) mean(ae(obs))]; end %#ok<AGROW>
 % Radio mapa nominal del receptor 1 (modelo real, sin ruido).
 if id(3)==0
  [X,Y]=meshgrid(0:.5:c.W,0:.5:c.H); pts=[X(:) Y(:)]; a=d.A(1,:); power=-(c.PL0+10*c.nReal*log10(max(sqrt(sum((pts-a).^2,2)),1))+c.scenarios(id(2),1)*rackhits(pts,a,c.racks));
  f=figure('Visible','off'); imagesc(0:.5:c.W,0:.5:c.H,reshape(power,size(X))); set(gca,'YDir','normal'); hold on; geometry(d.A,c); colorbar; title('RSSI nominal (dBm), receptor 1'); savefigs(f,out,['radio_' tag]);
 end
 % Comparacion estricta de observaciones retenidas en E1.
 if id(3)==1
  f0=fullfile(root,sprintf('example_RX%d_S%d_E0.mat',id(1),id(2))); if isfile(f0)
   d0=load(f0); assert(isequal(d0.rt.truth,p)&&isequal(d0.A,d.A)&&isequal(d0.rp,d.rp)&&isequal(d0.ap,d.ap)); assert(all(~mask(:)|d0.at.mask(:))); assert(isequaln(d0.at.angles(mask),d.at.angles(mask)));
   a0=reshape(d0.at.angles,n,[]); ae0=abs(mod(a0-theta+180,360)-180); removed=reshape(d0.at.mask&~mask,n,[]);
   for los=0:1, sel=(hits==0)==logical(los); lost=sel&removed; kept=sel&mk; V=[V;id(1:2) los nnz(lost) nnz(kept) mean(ae0(lost)) mean(ae0(kept))]; end %#ok<AGROW>
  end
 end
 fprintf('Diagnostico %d/%d: %s\n',i,numel(F),tag);
end
write(D,{'RX','Scenario','LossLevel','Method','N','Estimate_pct','Observable3_pct','DetectionProxy_pct','AoARaw_pct','EstimateAndObservable_pct','Global2m_pct','ErrorGT5_pct','ErrorGT10_pct','ErrorGT20_pct'},'example_diagnostics');
write(B,{'RX','Scenario','LossLevel','Method','AvailableRX','N','Estimate_pct','Global2m_pct','ErrorGT10_pct'},'error_by_receivers');
write(H,{'RX','Scenario','LossLevel','Method','Step','RelativeTime_s','Mean_m','Global2m_pct','Estimate_pct'},'temporal');
write(U,{'RX','Scenario','LossLevel','Method','Assets','Recovered','Recovered_pct','MeanDelayRecovered_s','RecoveredWithin3Periods_pct'},'recovery');
write(L,{'RX','Scenario','LossLevel','LOS','Links','Observed','Observed_pct','MeanAngularError_deg'},'link_quality');
write(V,{'RX','Scenario','LOS','Removed','Retained','RemovedAngularError_deg','RetainedAngularError_deg'},'discarded_links');
fprintf('Diagnostico finalizado: %s\n',out);
 function write(x,nm,fn), if isempty(x), x=zeros(0,numel(nm)); end; writetable(array2table(x,'VariableNames',nm),fullfile(out,[fn '.csv'])); end
end
function [m,l,h,n]=ci(x)
x=x(isfinite(x)); n=numel(x); m=mean(x); l=NaN; h=NaN; if n<2, return; end
% Cuantil t bilateral sin Statistics Toolbox: inversa beta incompleta.
b=betaincinv(.05,(n-1)/2,.5); t=sqrt((n-1)*(1/b-1)); w=t*std(x)/sqrt(n); l=m-w; h=m+w;
end
function geometry(A,c)
for j=1:size(c.racks,1), b=c.racks(j,:); rectangle('Position',[b(1) b(3) b(2)-b(1) b(4)-b(3)],'EdgeColor',[.3 .3 .3]); end
plot(A(:,1),A(:,2),'k^','MarkerFaceColor','w'); axis equal; xlim([0 c.W]); ylim([0 c.H]); xlabel('x (m)'); ylabel('y (m)');
end
function savefigs(f,out,name)
print(f,fullfile(out,[name '.png']),'-dpng','-r300'); savefig(f,fullfile(out,[name '.fig'])); close(f);
end
function hits=rackhits(P,B,racks)
% Replica literal de la interseccion V2.1 para coherencia retrospectiva.
np=size(P,1); hits=zeros(np,1); D=B-P;
for r=1:size(racks,1), box=racks(r,:); tmin=zeros(np,1); tmax=ones(np,1); valid=true(np,1);
 for ax=1:2, low=box(2*ax-1); high=box(2*ax); p=P(:,ax); d=D(:,ax); parallel=abs(d)<1e-10; valid=valid&~(parallel&(p<low|p>high)); d(parallel)=1; ta=(low-p)./d; tb=(high-p)./d; tmin=max(tmin,min(ta,tb)); tmax=min(tmax,max(ta,tb)); end
 hits=hits+double(valid&tmax>=tmin&tmax>0&tmin<1);
end
end
