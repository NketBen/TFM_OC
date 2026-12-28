function RFID_5G_Communication_v2_0_2026(mode)
% MATLAB R2019b+, sin toolboxes. Modelo conceptual, no pila real.
% RFID_5G_Communication_v2_0_2026('quick') para prueba inicial.
if nargin==0, mode='standard'; end
c.T=5; c.duration=60; c.reps=10; c.N=[100 500 1000 2000 3000 5000];
c.channels=[1 2 4 8 16]; c.K=[1 3 5]; c.R=[12 20]; c.rate=1e6;
c.bytes=60; c.air=8*c.bytes/c.rate; c.sens=-93; c.capture=9;
c.noise=-108; c.Ptx=0; c.PL0=40.2; c.n=2.5;
c.rackLoss=[8.5 8.5 12]; c.shadow=[1.5 3 3]; c.window=.025;
c.mu=2000; c.ingest=40000; c.lan=1e9; c.obsBytes=100; c.outBytes=150;
c.backhaul=.050; c.jitter=.010; c.loss=.001; c.retry=.050;
c.battery=1600; c.idle=.02; c.tx=10; c.cpu=5; c.prep=.010;
if strcmpi(mode,'quick'), c.N=[100 1000 5000]; c.channels=[1 8 16]; c.K=[1 5]; c.R=20; c.reps=2; c.duration=10; end
if ~any(strcmpi(mode,{'quick','standard','full'})), error('Modo: quick, standard o full'); end
% Barrido principal y sensibilidad un factor cada vez (evita factorial enorme).
[ss,nn,cc,kk,rr]=ndgrid(1:3,c.N,c.channels,c.K,c.R);
D=[ss(:),nn(:),cc(:),kk(:),rr(:)]; D=[D,repmat([c.rate c.capture c.T 1],size(D,1),1)];
if strcmpi(mode,'full')
 for n=[1000 5000], for r=[12 14 15 16 18 20]
  for rate=[250e3 1e6 2e6], D(end+1,:)=[2 n 8 5 r rate 9 5 1]; end
  for cap=[6 9 12], D(end+1,:)=[2 n 8 5 r 1e6 cap 5 1]; end
  for T=[1 2 5 10], D(end+1,:)=[2 n 8 5 r 1e6 9 T 1]; end
  D(end+1,:)=[2 n 8 5 r 1e6 9 5 0]; % sin captura
 end,end
end
D=unique(D,'rows','stable');
out=fullfile('results',['communication_v2_0_' lower(mode)]); if ~exist(out,'dir'), mkdir(out); end
racks=[]; for x=8:8:48, racks=[racks;x x+2 5 18;x x+2 22 35]; end
names={'Scenario','Tags','Channels','BurstPackets','Readers','Rate_bps','Capture_dB','Period_s','CaptureEnabled','Replica','G','ALOHA_PDR_pct','Overlap_pct','LinkPDR_pct','BelowSensitivity_pct','CollisionLoss_pct','NoiseLoss_pct','CapturedLink_pct','Detection_pct','Observability_pct','Delivered_pct','AssetCoverage_pct','RhoOffered','RhoObserved','RhoIngest','LAN_kbps','WMS_kbps','LatencyMean_ms','LatencyP95_ms','TimelyGlobal_pct','UpdateGapP95_s','Current_mA','Battery_years','BurstAnyPacket_pct','Burst3Packets_pct'};
rows=nan(size(D,1)*c.reps,numel(names)); z=0;
for d=1:size(D,1)
 for rep=1:c.reps
  rng(20260000+rep,'twister'); v=simulate(c,D(d,:),racks); z=z+1; rows(z,:)=[D(d,:) rep v];
 end
 fprintf('Configuracion %d/%d terminada\n',d,size(D,1));
 if mod(d,10)==0, writetable(array2table(rows(1:z,:),'VariableNames',names),fullfile(out,'replicas_partial.csv')); end
end
raw=array2table(rows,'VariableNames',names); writetable(raw,fullfile(out,'replicas.csv'));
M=nan(size(D,1),2*(numel(names)-10));
for d=1:size(D,1)
 v=rows((d-1)*c.reps+(1:c.reps),11:end); count=sum(isfinite(v),1);
 % t de Student para 10 replicas; quick usa 2 replicas (df=1).
 tcrit=2.262157; if c.reps==2, tcrit=12.706205; end
 ci=tcrit*std(v,0,1,'omitnan')./sqrt(count); ci(count~=c.reps)=NaN;
 M(d,:)=[mean(v,1,'omitnan') ci];
end
S=array2table([D M],'VariableNames',[names(1:9),names(11:end),strcat(names(11:end),'_CI95half')]);
writetable(S,fullfile(out,'summary.csv')); save(fullfile(out,'simulation.mat'),'c','raw','S','racks');
metrics={'ALOHA_PDR_pct','Overlap_pct','LinkPDR_pct','CollisionLoss_pct','Detection_pct','Observability_pct','Delivered_pct','LatencyP95_ms','TimelyGlobal_pct','Battery_years','RhoOffered','RhoIngest','LAN_kbps','UpdateGapP95_s'};
for j=1:numel(metrics)
 f=figure('Visible','off'); hold on;
 for C=c.channels
  q=S(S.Scenario==2 & S.Readers==20 & S.BurstPackets==5 & S.Channels==C & S.Rate_bps==1e6 & S.Capture_dB==9 & S.Period_s==5 & S.CaptureEnabled==1,:); q=sortrows(q,'Tags');
  plot(q.Tags,q.(metrics{j}),'-o','DisplayName',sprintf('%d canales',C));
 end
 grid on; xlabel('Etiquetas'); ylabel(metrics{j},'Interpreter','none'); title('Mixto, 20 receptores, K=5'); legend('Location','best'); saveas(f,fullfile(out,[metrics{j} '.png'])); close(f);
end
fprintf('Resultados: %s\n',out); disp(S(S.Scenario==2 & S.Tags==5000 & S.Channels==8 & S.BurstPackets==5 & S.Readers==20 & S.Rate_bps==1e6 & S.Capture_dB==9 & S.Period_s==5 & S.CaptureEnabled==1,1:35));
end
function v=simulate(c,D,racks)
s=D(1); N=D(2); C=D(3); K=D(4); R=D(5); rate=D(6); cap=D(7); T=D(8); capture=D(9); air=8*c.bytes/rate;
% Posiciones estaticas; fases aleatorias y jitter por actualizacion.
pos=rand(N,2).*[60 40]; phase=rand(N,1)*T;
base=phase+(-1:ceil(c.duration/T)+1)*T; base=base+.02*(rand(size(base))-.5);
ids=repmat((1:N)',1,size(base,2)); ids=ids(:); base=base(:); U=numel(base);
core=base>=0 & base<c.duration; M=sum(core);
% Separacion aleatoria no solapada dentro de ventana de 25 ms.
% La primera trama sale al inicio; las demas con huecos aleatorios.
off=zeros(U,K); if K>1, off(:,2:end)=sort(rand(U,K-1),2)*(c.window-K*air)+(1:K-1)*air; end
assert(c.window>=K*air,'Ventana insuficiente');
t=base+off; t=t(:); uid=repmat((1:U)',K,1); tag=ids(uid); ch=1+mod(tag-1,C); active=core(uid);
A=anchors(R); P=zeros(N,R);
for a=1:R
 dist=max(1,sqrt(sum((pos-A(a,:)).^2,2))); H=zeros(N,1);
 for b=1:size(racks,1), H=H+crossRect(pos,A(a,:),racks(b,:)); end
 P(:,a)=c.Ptx-c.PL0-10*c.n*log10(dist)-c.rackLoss(s)*H+c.shadow(s)*randn(N,1);
end
obs=false(U,R); packetOK=false(numel(t),1); overlap=0; below=0; col=0; noiseLoss=0; received=0; captured=0;
for channel=1:C
 ix=find(ch==channel); [tt,o]=sort(t(ix)); ix=ix(o); L=numel(ix); if L==0, continue; end
 left=zeros(L,1); right=left; l=1; r=1;
 for k=1:L
  while tt(k)-tt(l)>=air, l=l+1; end
  r=max(r,k); while r<L && tt(r+1)-tt(k)<air, r=r+1; end
  left(k)=l; right(k)=r;
 end
 ov=right>left; ac=active(ix); overlap=overlap+sum(ac & ov);
 for a=1:R
  p=P(tag(ix),a); lin=10.^(p/10); cs=[0;cumsum(lin)];
  % Conservador: suma todos los interferentes que solapan cualquier parte.
  interf=max(0,cs(right+1)-cs(left)-lin); strong=p>=c.sens;
  noiseOK=lin/10^(c.noise/10)>=10^(cap/10);
  sinrOK=lin./(interf+10^(c.noise/10))>=10^(cap/10);
  if capture, ok=strong & noiseOK & sinrOK; else, ok=strong & noiseOK & ~ov; end
  below=below+sum(ac & ~strong); noiseLoss=noiseLoss+sum(ac & strong & ~noiseOK);
  col=col+sum(ac & strong & noiseOK & ~ok); received=received+sum(ac & ok); captured=captured+sum(ac & ok & ov);
  packetOK(ix(ok))=true; obs(uid(ix(ok)),a)=true;
 end
end
count=sum(obs,2); burstCount=sum(reshape(packetOK,U,K),2); idx=find(core & count>0); [~,o]=sort(base(idx)); idx=idx(o);
% Agregacion al cerrar ventana; colas FIFO LAN, ingestion y localizacion.
ready=zeros(numel(idx),1); done=ready; fLAN=0; fIn=0; fLoc=0;
for j=1:numel(idx)
 k=idx(j); fLAN=max(fLAN,base(k)+c.window)+count(k)*8*c.obsBytes/c.lan;
 fIn=max(fIn,fLAN)+count(k)/c.ingest; ready(j)=fIn;
 fLoc=max(fLoc,ready(j))+1/c.mu; done(j)=fLoc;
end
delay=max(0,c.backhaul+c.jitter*randn(size(done))); fail=rand(size(done))<c.loss;
delay(fail)=delay(fail)+c.retry; fail(fail)=rand(sum(fail),1)<c.loss;
valid=count(idx)>=3 & ~fail; arrival=done(valid)+delay(valid); latency=arrival-base(idx(valid)); delivered=ids(idx(valid));
[~,o]=sortrows([delivered arrival],[1 2]); di=delivered(o); ar=arrival(o); gaps=diff(ar); gaps=gaps(diff(di)==0);
G=N*K*air/(C*T); I=c.idle+(c.tx-c.idle)*K*air/T+(c.cpu-c.idle)*c.prep/T;
den=M*K*R; assert(received+below+col+noiseLoss==den,'Balance de paquetes incorrecto');
v=[G 100*exp(-2*G) 100*overlap/(M*K) 100*received/den 100*below/den 100*col/den 100*noiseLoss/den 100*captured/den 100*mean(count(core)>0) 100*mean(count(core)>=3) 100*sum(valid)/M 100*numel(unique(delivered))/N N/T/c.mu numel(idx)/c.duration/c.mu sum(count(core))/c.duration/c.ingest sum(count(core))*8*c.obsBytes/c.duration/1e3 sum(valid)*8*c.outBytes/c.duration/1e3 1000*avg(latency) 1000*pct(latency,95) 100*sum(latency<=.1)/M pct(gaps,95) I c.battery/I/8760 100*mean(burstCount(core)>=1) 100*mean(burstCount(core)>=3)];
end
function A=anchors(n)
switch n, case 12, nx=4;ny=3; case 14,nx=7;ny=2; case 15,nx=5;ny=3; case 16,nx=4;ny=4; case 18,nx=6;ny=3; case 20,nx=5;ny=4; end
[x,y]=meshgrid(linspace(3,57,nx),linspace(3,37,ny)); A=[x(:) y(:)];
end
function hit=crossRect(P,A,B)
% Interseccion segmento-rectangulo mediante intervalos parametricos.
lo=zeros(size(P,1),1); hi=ones(size(lo)); valid=true(size(lo));
for j=1:2
 d=A(j)-P(:,j); a=B(2*j-1); b=B(2*j); par=abs(d)<1e-12;
 valid=valid & (~par | (P(:,j)>=a & P(:,j)<=b)); d(par)=1;
 u=(a-P(:,j))./d; v=(b-P(:,j))./d; u0=min(u,v); v0=max(u,v); u0(par)=-Inf; v0(par)=Inf;
 lo=max(lo,u0); hi=min(hi,v0);
end
hit=valid & hi>lo;
end
function y=avg(x), if isempty(x), y=NaN; else, y=mean(x); end, end
function y=pct(x,p)
x=sort(x(:)); if isempty(x), y=NaN; return; end
q=1+(numel(x)-1)*p/100; l=floor(q); h=ceil(q); y=x(l)+(q-l)*(x(h)-x(l));
end
