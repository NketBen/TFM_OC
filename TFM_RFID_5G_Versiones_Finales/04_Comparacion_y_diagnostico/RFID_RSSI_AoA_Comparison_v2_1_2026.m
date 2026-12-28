function RFID_RSSI_AoA_Comparison_v2_1_2026(mode,useParallel,resumeRun)
% V2.1: M10/M4, calibracion E0 congelada, E1 mascara de los mismos paquetes.
if nargin<1, mode='medium'; end
if nargin<2, useParallel=false; end
if nargin<3, resumeRun=true; end
mode=lower(char(mode));
c=v10config(); c.rssiMin=-93; c.PL0=40.2;
b=c; b.K=c.T; b.changeAt=c.changeStep; b.minRx=3; b.nTrials=65;
b.maxIter=7; b.oriStd=.8; b.temporalWindow=5;
angular=[2 7 5;2.5 10 9;3.5 15 14];
ids=1:6; scenes=1:3; reps=10; nv=60; nt=100;
switch mode
 case 'quick', ids=[1 6]; scenes=2; reps=2; nv=4; nt=6;
 case 'medium', ids=[1 4 6]; scenes=2; reps=5; nv=30; nt=50;
 case 'standard'
 case 'full', reps=30;
 otherwise, error('Modo no reconocido');
end
root=fullfile('results',['comparison_v21_' mode]);
if ~exist(root,'dir'), mkdir(root); end
cp=fullfile(root,'checkpoints'); if ~exist(cp,'dir'), mkdir(cp); end
[g,prior]=v10grid(c); maps=cell(1,6); anchors=cell(1,6); jobs=[];
for j=ids
 [x,y]=meshgrid(linspace(6,54,c.anchors(j,2)),linspace(5,35,c.anchors(j,3)));
 anchors{j}=[x(:),y(:)]; maps{j}=v10meanRSSI(g,anchors{j},c.racks,c.nMap,c.rackMap,c.PL0);
 for sc=scenes, for rep=1:reps, jobs(end+1,:)=[j sc rep]; end,end %#ok<AGROW>
end
n=size(jobs,1); done=false(n,1); results=cell(n,1);
signature={ 'v21-fixed-E0-1',mode,c,b,angular,jobs,nv,nt};
for k=1:n
 f=fullfile(cp,sprintf('job_%04d.mat',k));
 if resumeRun && exist(f,'file')
  q=load(f,'result','signatureSaved');
  assert(isequaln(q.signatureSaved,signature),'Checkpoint incompatible; use resumeRun=false');
  results{k}=q.result; done(k)=true;
 elseif ~resumeRun && exist(f,'file'), delete(f);
 end
end
pending=find(~done); initial=sum(done); timer=tic; batchSize=1;
if useParallel
 try
  pool=gcp('nocreate'); if isempty(pool), pool=parpool; end
  batchSize=pool.NumWorkers;
 catch ME
  warning('Paralelismo no disponible: %s. Ejecucion secuencial.',ME.message); useParallel=false;
 end
end
fprintf('V2.1 %s: %d/%d trabajos recuperados (2 niveles por trabajo).\n',mode,initial,n);
exportResults(root,results,done,c,b,angular);
for start=1:batchSize:numel(pending)
 ix=pending(start:min(start+batchSize-1,numel(pending))); batch=cell(numel(ix),1);
 if useParallel
  parfor h=1:numel(ix)
   k=ix(h); job=jobs(k,:); j=job(1);
   batch{h}=runJob(c,b,anchors{j},g,maps{j},prior,job,angular,nv,nt,cp,k,signature);
  end
 else
  k=ix(1); job=jobs(k,:); j=job(1);
  batch{1}=runJob(c,b,anchors{j},g,maps{j},prior,job,angular,nv,nt,cp,k,signature);
 end
 for h=1:numel(ix)
  k=ix(h); results{k}=batch{h}; done(k)=true; q=batch{h};
  for e=1:2
   fprintf('RX=%d S=%d E=%d rep=%d | global RSSI %.2f AoA %.2f\n',q.rows(2*e-1,1:4),q.rows(2*e-1,7),q.rows(2*e,7));
  end
  if jobs(k,3)==1
   for e=1:2
    ex=q.examples{e}; save(fullfile(root,sprintf('example_RX%d_S%d_E%d.mat',q.rows(1,1),jobs(k,2),e-1)),'-struct','ex');
   end
  end
 end
 exportResults(root,results,done,c,b,angular);
 elapsed=toc(timer); eta=elapsed/max(1,sum(done)-initial)*(n-sum(done));
 fprintf('Progreso %d/%d (%.1f%%) | transcurrido %.1f min | restante estimado %.1f min\n',sum(done),n,100*sum(done)/n,elapsed/60,eta/60);
end
fprintf('Resultados: %s\n',root);
end

function result=runJob(c,b,A,g,map,prior,job,angular,nv,nt,cp,k,signatureSaved)
s=job(2); rep=job(3); N=size(A,1); seed=100000+1000*s+rep;
[rv,av]=commonData(c,b,A,s,angular(s,:),nv,seed);
av.raw=precomputeRawSeeded(b,A,av,7,seed+300000);
best=-inf; rp=[7 .7 3 0];
% changeDelta solo afecta M5, no M10: se elimina el barrido redundante.
for th=[5 7.5], for pw=[0 .7], for tw=[3 10]
 er=m10only(c,rv,A,g,map,prior,th,pw,tw); score=sum(er(:)<=2)/numel(er);
 if score>best, best=score; rp=[th pw tw 0]; end
end,end,end
best=-inf; ap=[3 2 4];
for gate=[2.5 4 6], for cf=[2 3], for ref=[3 5]
 m=evaluate(b,A,av,4,7,gate,cf,ref);
 score=mean(m.valid(:)&m.err(:)<=2)+.05*mean(m.detected)-.015*mean(m.falseAlarms);
 if score>best, best=score; ap=[gate cf ref]; end
end,end,end
[rt0,at0,rt1,at1]=commonData(c,b,A,s,angular(s,:),nt,seed+100000);
assert(isequal(rt0.truth,rt1.truth)&&isequal(rt0.truth,at0.truth)&&isequal(rt1.truth,at1.truth));
assert(all(~at1.mask(:)|at0.mask(:))); assert(isequaln(at0.angles(at1.mask),at1.angles(at1.mask)));
result.rows=[]; result.paired=[]; result.examples=cell(1,2); result.params=[N s rep rp ap];
for level=0:1
 if level==0, rt=rt0; at=at0; else, rt=rt1; at=at1; end
 assert(isequal(isfinite(rt.z),at.mask));
 at.raw=precomputeRawSeeded(b,A,at,7,seed+400000);
 er=m10only(c,rt,A,g,map,prior,rp(1),rp(2),rp(3));
 ma=evaluate(b,A,at,4,7,ap(1),ap(2),ap(3)); ea=ma.err; ea(~ma.valid)=NaN;
 rr=commonMetrics(er); aa=commonMetrics(ea);
 result.rows=[result.rows; N s level rep 1 rr; N s level rep 2 aa];
 both=isfinite(er)&isfinite(ea); result.paired=[result.paired;N s level rep rr(2)-aa(2) mean(er(both)-ea(both)) 100*mean(both(:))];
 if rep==1, result.examples{level+1}=struct('rt',rt,'at',at,'er',er,'ea',ea,'A',A,'c',c,'rp',rp,'ap',ap); end
end
% Comprobacion de equivalencia M10 en un subconjunto de la primera replica.
if rep==1
 r=rt0; r.z=r.z(1,:,:); r.truth=r.truth(1,:,:);
 old=v10evaluate(c,r,A,g,map,prior,rp(1),rp(2),rp(3),0);
 fast=m10only(c,r,A,g,map,prior,rp(1),rp(2),rp(3));
 assert(isequaln(old.errors(:,:,10),fast),'M10 optimizado no equivalente');
end
f=fullfile(cp,sprintf('job_%04d.mat',k)); tmp=[f '.tmp.mat'];
save(tmp,'result','signatureSaved'); movefile(tmp,f,'f');
end

function exportResults(root,results,done,c,b,angular)
if ~any(done), return; end
r=results(done); rows=cellfun(@(x)x.rows,r,'UniformOutput',false); rows=vertcat(rows{:});
p=cellfun(@(x)x.paired,r,'UniformOutput',false); p=vertcat(p{:});
params=cellfun(@(x)x.params,r,'UniformOutput',false); params=vertcat(params{:});
T=array2table(rows,'VariableNames',{'RX','Scenario','LossLevel','Replica','Method','Coverage_pct','Global2m_pct','Conditional2m_pct','Mean_m','RMSE_m','P90_m'});
P=array2table(p,'VariableNames',{'RX','Scenario','LossLevel','Replica','RSSIminusAoA_Global_pp','RSSIminusAoA_CommonError_m','JointCoverage_pct'});
writetable(T,fullfile(root,'replicas.csv')); writetable(P,fullfile(root,'paired.csv'));
writetable(array2table(params,'VariableNames',{'RX','Scenario','Replica','Threshold','PriorWeight','Window','ChangeDelta','Gate','Confirmations','RefLen'}),fullfile(root,'parameters.csv'));
S=[]; keys=unique(rows(:,[1 2 3 5]),'rows');
for k=1:size(keys,1)
 ix=all(rows(:,[1 2 3 5])==keys(k,:),2); S=[S;keys(k,:) sum(ix) mean(rows(ix,6:end),1,'omitnan')];
end
writetable(array2table(S,'VariableNames',{'RX','Scenario','LossLevel','Method','Replicas','Coverage_pct','Global2m_pct','Conditional2m_pct','Mean_m','RMSE_m','P90_m'}),fullfile(root,'summary.csv'));
D=[]; keys=unique(rows(:,[1 2 4 5]),'rows');
for k=1:size(keys,1)
 ix=all(rows(:,[1 2 4 5])==keys(k,:),2); a=rows(ix & rows(:,3)==0,6:11); b1=rows(ix & rows(:,3)==1,6:11);
 D=[D;keys(k,:) b1-a];
end
writetable(array2table(D,'VariableNames',{'RX','Scenario','Replica','Method','DeltaCoverage_pp','DeltaGlobal2m_pp','DeltaConditional2m_pp','DeltaMean_m','DeltaRMSE_m','DeltaP90_m'}),fullfile(root,'E1_minus_E0.csv'));
save(fullfile(root,'comparison.mat'),'T','P','S','D','c','b','angular','done');
end

function [r,a,r1,a1]=commonData(c,b,A,s,ang,n,seed)
% Posiciones independientes de la densidad y de los modelos de observacion.
rng(seed,'twister'); p0=v10truth(c,n); p1=v10truth(c,n);
for i=1:n
 while norm(p1(i,:)-p0(i,:))<5, p1(i,:)=v10truth(c,1); end
end
R=size(A,1); r.truth=zeros(n,c.T,2); r.z=nan(n,c.T,R); r.changeStep=c.changeStep;
a.angles=nan(n,c.T,R); a.mask=false(n,c.T,R);
r1=r; a1=a;
rng(seed+10000,'twister'); ori=b.oriStd*randn(1,R);
for i=1:n
 drift=zeros(1,R);
 for t=1:c.T
  if t==1 || t==c.changeStep
   if t==1, p=p0(i,:); else, p=p1(i,:); end
   hits=v10rackHitsToAnchors(p,A,c.racks); los=hits==0;
   mu=-(c.PL0+10*c.nReal*log10(max(sqrt(sum((A-p).^2,2))',1))+hits*c.scenarios(s,1));
   shadow=c.scenarios(s,2)*randn(1,R); extra=zeros(1,R); ix=hits>=2; extra(ix)=max(0,3+randn(1,sum(ix)));
   sig=ang(2)*ones(1,R); sig(los)=ang(1);
   bias=ang(3)*randn(1,R).*(~los)+ori;
   theta=atan2d(p(2)-A(:,2),p(1)-A(:,1))';
  end
  r.truth(i,t,:)=reshape(p,1,1,2);
  packets=mu+shadow-extra+c.sigmaFast*randn(c.burst,R);
  filtered=packets; filtered(filtered<c.rssiMin)=NaN;
  z1=mean(filtered,1,'omitnan'); mask1=isfinite(z1);
  z=mean(packets,1,'omitnan'); mask=isfinite(z);
  drift=.8*drift+sqrt(1-.8^2)*.45.*sig.*randn(1,R);
  az=wrap180(theta+bias+drift+.65.*sig.*randn(1,R)); az(~mask)=NaN;
  r.z(i,t,:)=reshape(z,1,1,R); a.angles(i,t,:)=reshape(az,1,1,R); a.mask(i,t,:)=reshape(mask,1,1,R);
  r1.z(i,t,:)=reshape(z1,1,1,R); az(~mask1)=NaN;
  a1.angles(i,t,:)=reshape(az,1,1,R); a1.mask(i,t,:)=reshape(mask1,1,1,R);
 end
end
a.truth=r.truth; r1.truth=r.truth; a1.truth=r.truth;
end

function err=m10only(c,data,A,g,map,prior,threshold,priorWeight,temporalWindow)
[nTags,nT,nr]=size(data.z); err=nan(nTags,nT);
falseAlarm10=zeros(nTags,1); detectionTime10=nan(nTags,1);
for i=1:nTags
 changeMean=nan(1,nr); changeCount=zeros(1,nr); cusum=0; lastDiff10=[];
 for t=1:nT
  z=reshape(data.z(i,t,:),1,nr); available=isfinite(z);
  if sum(available)<c.minReceivers, continue; end
  ixNew=available; alpha=2/(temporalWindow+1);
  idx6=v10selectRobust(z,A,available,max(3,round(.6*nr)));
  est6=v10wkEstimate(z,idx6,g,map,c.kNN);
        % M10 DEFINITIVO: ADAPTACIÓN ÁGIL + MÉTRICA L2 EUCLÍDEA EN SEÑAL
        % =========================================================================
        diff10 = nan(1, nr); 
        diff10(ixNew) = z(ixNew) - mean(z(ixNew));
        
        if ~isempty(lastDiff10)
            both = isfinite(diff10) & isfinite(lastDiff10);
            if sum(both) >= c.minReceivers
                innov10 = sqrt(mean((diff10(both) - lastDiff10(both)).^2));
                if innov10 > 4.5 || cusum > threshold * 1.2
                    if t < data.changeStep
                        falseAlarm10(i) = falseAlarm10(i) + 1;
                    elseif isnan(detectionTime10(i))
                        detectionTime10(i) = t;
                    end
                    changeMean(:) = NaN; 
                    changeCount(:) = 0; 
                    cusum = 0;
                    lastDiff10 = diff10;
                else
                    cusum = max(0, cusum + innov10 - threshold / 2);
                    common = isfinite(diff10);
                    oldRef = lastDiff10(common); newRef = diff10(common);
                    oldRef(~isfinite(oldRef)) = newRef(~isfinite(oldRef));
                    lastDiff10(common) = 0.70 * oldRef + 0.30 * newRef;
                end
            end
        else
            lastDiff10 = diff10;
        end
        
        first10 = ixNew & ~isfinite(changeMean);
        changeMean(first10) = z(first10);
        old10 = ixNew & isfinite(changeMean) & ~first10;
        changeMean(old10) = (1 - alpha) * changeMean(old10) + alpha * z(old10);
        changeCount(ixNew) = min(changeCount(ixNew) + 1, temporalWindow);
        
        ok10 = isfinite(changeMean);
        if sum(ok10) >= c.minReceivers
            idx10 = v10selectRobust(changeMean, A, ok10, max(3, round(0.6 * nr)));
            zc10 = changeMean(idx10) - mean(changeMean(idx10));
            mc10 = bsxfun(@minus, map(:, idx10), mean(map(:, idx10), 2));
            
            % Distancia L2 Euclidea en espacio diferencial de RSSI:
            d10 = sqrt(sum(bsxfun(@minus, mc10, zc10).^2, 2));
            [~, order10] = sort(d10, 'ascend');
            top10 = order10(1:min(c.kNN, numel(order10)));
            w10 = 1 ./ (d10(top10) + 1e-4).^2; 
            w10 = w10 / sum(w10);
            est10_raw = sum(bsxfun(@times, g(top10, :), w10), 1);
            
            % Ponderacion anti-inercia
            convergencia = min(1.0, max(changeCount(ok10)) / 3.0);
            est10 = convergencia * est10_raw + (1.0 - convergencia) * est6;
        else
            est10 = est6;
        end
        
        if priorWeight > 0
            est10 = v10softPrior(est10, g, prior, priorWeight);
        end
        
  err(i,t)=norm(est10-reshape(data.truth(i,t,:),1,2));
 end
end
end

function raw = precomputeRawSeeded(c, A, d, threshold, seed)
[nTags, K, ~] = size(d.angles); 
raw = nan(nTags, K, 2);
for t = 1:nTags
    for k = 1:K
        z = reshape(d.angles(t, k, :), [], 1); 
        mask = reshape(d.mask(t, k, :), [], 1);
        if sum(mask) < c.minRx, continue; end
        rng(seed+1000*t+k,'twister');
        [p, ok] = ransacAoA(A(mask, :), z(mask), threshold, c);
        if ok, raw(t, k, :) = reshape(p, 1, 1, 2); end
    end
end
end

function v=commonMetrics(e)
x=e(isfinite(e)); cov=100*numel(x)/numel(e); hit=100*sum(x<=2)/numel(e);
if isempty(x), v=[cov hit NaN NaN NaN NaN]; else
 v=[cov hit 100*mean(x<=2) mean(x) sqrt(mean(x.^2)) v10percentile(x,90)]; end
end

function c = v10config()
c.W = 60; 
c.H = 40; 
c.PL0 = 40; 
c.nReal = 2.5; 
c.nMap = 2.43; 
c.rackMap = 8.2;
c.sigmaFast = 2; 
c.sigmaModel = 2.0; 
c.dt = 5; 
c.burst = 5; 
c.kNN = 4;
c.rssiMin = -95; 
c.minReceivers = 3; 
c.nVal = 60; 
c.nTest = 100; 
c.reps = 10; % replicas independientes; ejecucion considerablemente mas lenta
c.T = 24; 
c.changeStep = 13; 
c.out = fullfile('results', 'v23');
c.anchors = [12 4 3; 14 7 2; 15 5 3; 16 4 4; 18 6 3; 20 5 4];
c.scenarios = [8.5 1.5; 8.5 3; 12 3];
c.racks = [12 14 4 36; 22 24 4 36; 32 34 4 36; 42 44 4 36];
end

%% GENERACIÓN DE MALLA OFFLINE (Paso 0.5 m sin zonas inaccesibles)
function [g, prior] = v10grid(c)
[x, y] = meshgrid(1:0.5:c.W-1, 1:0.5:c.H-1);
g = [x(:), y(:)];

inside = false(size(g, 1), 1);
for r = 1:size(c.racks, 1)
    b = c.racks(r, :);
    inside = inside | (g(:, 1) > b(1) & g(:, 1) < b(2) & g(:, 2) > b(3) & g(:, 2) < b(4));
end
g = g(~inside, :);

faces = reshape(c.racks(:, 1:2)', [], 1);
dx = min(abs(bsxfun(@minus, g(:, 1), faces')), [], 2);
prior = 0.25 + 0.75 * exp(-0.5 * (dx / 1.5).^2);
prior = prior / mean(prior);
end

%% MODELADO DE POSICIONES REALES DE TEST
function truth = v10truth(c, n)
truth = zeros(n, 2); 
faces = reshape(c.racks(:, 1:2)', [], 1);
for i = 1:n
    if rand < 0.8
        f = faces(randi(numel(faces)));
        leftFaces = c.racks(:, 1);
        if any(abs(f - leftFaces) < 1e-9), side = -1; else, side = 1; end
        truth(i, :) = [f + side * (0.3 + 1.2 * rand), 4 + 32 * rand];
    else
        for k = 1:200
            p = [1 + 58 * rand, 1 + 38 * rand];
            if ~v10inside(p, c.racks), break; end
        end
        truth(i, :) = p;
    end
end
end

function yes = v10inside(p, racks)
yes = false;
for k = 1:size(racks, 1)
    b = racks(k, :);
    yes = yes || (p(1) > b(1) && p(1) < b(2) && p(2) > b(3) && p(2) < b(4));
end
end

%% GENERACIÓN DE OBSERVACIONES ONLINE
function data = v10observations(c, A, rackReal, sigmaPersist, seed, nTags)
rng(seed, 'twister');
truth1 = v10truth(c, nTags); 
truth2 = v10truth(c, nTags);
for i = 1:nTags
    k = 0;
    while norm(truth2(i, :) - truth1(i, :)) < 5 && k < 200
        truth2(i, :) = v10truth(c, 1); 
        k = k + 1;
    end
end

nr = size(A, 1); 
z = nan(nTags, c.T, nr); 
truth = zeros(nTags, c.T, 2);

for i = 1:nTags
    shadow = randn(1, nr) * sigmaPersist;
    extra = zeros(1, nr);
    for t = 1:c.T
        if t == c.changeStep
            shadow = randn(1, nr) * sigmaPersist; 
        end
        if t < c.changeStep
            p = truth1(i, :); 
        else
            p = truth2(i, :); 
        end
        truth(i, t, :) = p;
        mu = v10meanRSSI(p, A, c.racks, c.nReal, rackReal, c.PL0);
        
        if t == 1 || t == c.changeStep
            hits = v10rackHitsToAnchors(p, A, c.racks);
            extra = zeros(1, nr); 
            sel = hits >= 2;
            extra(sel) = max(0, 3 + randn(1, sum(sel)));
        end
        
        packets = bsxfun(@plus, mu + shadow - extra, randn(c.burst, nr) * c.sigmaFast);
        packets(packets < c.rssiMin) = NaN;
        for a = 1:nr
            q = packets(:, a); 
            q = q(~isnan(q));
            if ~isempty(q), z(i, t, a) = mean(q); end
        end
    end
end
data.z = z; 
data.truth = truth; 
data.changeStep = c.changeStep;
end

%% MODELADO DE ATENUACIÓN RSSI
function mu = v10meanRSSI(P, A, racks, n, rackLoss, PL0)
np = size(P, 1); 
na = size(A, 1); 
mu = zeros(np, na);
for a = 1:na
    d = sqrt(sum(bsxfun(@minus, P, A(a, :)).^2, 2));
    hits = v10rackHits(P, A(a, :), racks);
    mu(:, a) = -(PL0 + 10 * n * log10(max(d, 1)) + hits * rackLoss);
end
end

function hits = v10rackHitsToAnchors(P, A, racks)
hits = zeros(1, size(A, 1));
for a = 1:size(A, 1)
    hits(a) = v10rackHits(P, A(a, :), racks); 
end
end

function hits = v10rackHits(P, B, racks)
np = size(P, 1); 
hits = zeros(np, 1);
for r = 1:size(racks, 1)
    box = racks(r, :); 
    D = bsxfun(@minus, B, P);
    tmin = zeros(np, 1); 
    tmax = ones(np, 1); 
    valid = true(np, 1);
    for axis = 1:2
        low = box(axis*2 - 1); 
        high = box(axis*2);
        p = P(:, axis); 
        d = D(:, axis);
        parallel = abs(d) < 1e-10;
        valid = valid & ~(parallel & (p < low | p > high));
        safe = d; 
        safe(parallel) = 1;
        ta = (low - p) ./ safe; 
        tb = (high - p) ./ safe;
        tmin = max(tmin, min(ta, tb)); 
        tmax = min(tmax, max(ta, tb));
    end
    hits = hits + double(valid & tmax >= tmin & tmax > 0 & tmin < 1);
end
end

%% EVALUACIÓN DE LOS 10 MÉTODOS DE LOCALIZACIÓN
function met = v10evaluate(c, data, A, g, map, prior, threshold, priorWeight, temporalWindow, changeDelta)
[nTags, nT, nr] = size(data.z); 
nm = 10;
err = nan(nTags, nT, nm);
falseAlarm = zeros(nTags, 1); 
detected = false(nTags, 1);
falseAlarm5 = zeros(nTags, 1); 
detected5 = false(nTags, 1);
    falseAlarm10 = zeros(nTags,1);
    detectionTime10 = nan(nTags,1);
    detectionTime5 = nan(nTags,1);

for i = 1:nTags
    sumZ = zeros(1, nr); countZ = zeros(1, nr); lastReference = [];
    zHistory = nan(temporalWindow, nr); nHistory = 0; prevDiff = []; changeStreak = 0;
    adaptiveHistory = nan(temporalWindow, nr); adaptiveN = 0; adaptiveRef = []; adaptiveStreak = 0;
    robustMean = nan(1, nr); robustCount = zeros(1, nr);
    changeMean = nan(1, nr); changeCount = zeros(1, nr); cusum = 0; lastDiff10 = [];
    
    for t = 1:nT
        z = reshape(data.z(i, t, :), 1, nr); 
        available = isfinite(z);
        if sum(available) < c.minReceivers, continue; end
        
        % M1: W-kNN diferencial instantaneo
        idx = find(available);
        [~, ord] = sort(z(idx), 'descend');
        idx = idx(ord(1:min(numel(ord), max(3, round(0.6*nr)))));
        zc = z(idx) - mean(z(idx));
        mc = bsxfun(@minus, map(:, idx), mean(map(:, idx), 2));
        d = sum(abs(bsxfun(@minus, mc, zc)), 2);
        [~, order] = sort(d, 'ascend');
        kk = order(1:min(c.kNN, numel(order)));
        w = 1 ./ (d(kk) + 1e-4).^2; 
        w = w / sum(w);
        est1 = sum(bsxfun(@times, g(kk, :), w), 1);
        
        % M5: W-kNN diferencial temporal con ventana movil
        diffNow = nan(1, nr);
        diffNow(available) = z(available) - mean(z(available));
        if ~isempty(prevDiff)
            common = isfinite(diffNow) & isfinite(prevDiff);
            if sum(common) >= c.minReceivers
                innovation = sqrt(mean((diffNow(common) - prevDiff(common)).^2));
                if innovation > threshold, changeStreak = changeStreak + 1;
                else, changeStreak = 0; end
                if changeStreak >= 2
                    zHistory(:) = NaN; nHistory = 0; changeStreak = 0;
                    if t < data.changeStep, falseAlarm5(i) = falseAlarm5(i) + 1; end
                    if t >= data.changeStep && isnan(detectionTime5(i)), detected5(i) = true; detectionTime5(i) = t; end
                end
            end
        end
        if isempty(prevDiff), prevDiff = diffNow;
        else
            common = isfinite(diffNow);
            previous = prevDiff(common); current = diffNow(common);
            previous(~isfinite(previous)) = current(~isfinite(previous));
            prevDiff(common) = 0.5 * previous + 0.5 * current;
        end
        nHistory = min(nHistory + 1, temporalWindow);
        if nHistory > 1, zHistory(2:nHistory, :) = zHistory(1:nHistory-1, :); end
        zHistory(1, :) = z;
        zAvg = nan(1, nr);
        for aa = 1:nr
            values = zHistory(1:nHistory, aa);
            values = values(isfinite(values));
            if ~isempty(values), zAvg(aa) = mean(values); end
        end
        validAvg = isfinite(zAvg);
        if sum(validAvg) >= c.minReceivers
            inds = find(validAvg); 
            [~, ord5] = sort(zAvg(inds), 'descend');
            inds = inds(ord5(1:min(numel(ord5), max(3, round(0.6*nr)))));
            zCentered = zAvg(inds) - mean(zAvg(inds));
            mapCentered = bsxfun(@minus, map(:, inds), mean(map(:, inds), 2));
            dist5 = sum(abs(bsxfun(@minus, mapCentered, zCentered)), 2);
            [~, ordCand] = sort(dist5, 'ascend');
            top = ordCand(1:min(c.kNN, numel(ordCand)));
            weight5 = 1 ./ (dist5(top) + 1e-4).^2; 
            weight5 = weight5 / sum(weight5);
            est5 = sum(bsxfun(@times, g(top, :), weight5), 1);
            if changeDelta > 0
                spatialScore = dist5 - changeDelta * log(prior);
                [~, bestMap] = min(spatialScore);
                if norm(g(bestMap, :) - est5) <= 2, est5 = 0.8*est5 + 0.2*g(bestMap, :); end
            end
        else
            est5 = est1;
        end
        
        % M6: Seleccion angular robusta (Instantaneo)
        idx6 = v10selectRobust(z, A, available, max(3, round(0.6*nr)));
        est6 = v10wkEstimate(z, idx6, g, map, c.kNN);
        
        % M7: W-kNN adaptativo
        diff7 = nan(1, nr); diff7(available) = z(available) - mean(z(available));
        reset7 = false;
        if ~isempty(adaptiveRef)
            both = isfinite(diff7) & isfinite(adaptiveRef);
            if sum(both) >= c.minReceivers
                innovation7 = sqrt(mean((diff7(both) - adaptiveRef(both)).^2));
                if innovation7 > threshold, adaptiveStreak = adaptiveStreak + 1;
                else, adaptiveStreak = 0; end
                if adaptiveStreak >= 2, reset7 = true; adaptiveStreak = 0; end
            end
        end
        if reset7, adaptiveHistory(:) = NaN; adaptiveN = 0; end
        if isempty(adaptiveRef), adaptiveRef = diff7;
        else
            ix7 = isfinite(diff7);
            old = adaptiveRef(ix7); now = diff7(ix7);
            old(~isfinite(old)) = now(~isfinite(old));
            adaptiveRef(ix7) = 0.75 * old + 0.25 * now;
        end
        adaptiveN = min(adaptiveN + 1, temporalWindow);
        if adaptiveN > 1, adaptiveHistory(2:adaptiveN, :) = adaptiveHistory(1:adaptiveN-1, :); end
        adaptiveHistory(1, :) = z;
        z7 = nan(1, nr);
        for aa = 1:nr
            zz = adaptiveHistory(1:adaptiveN, aa); zz = zz(isfinite(zz));
            if ~isempty(zz), z7(aa) = mean(zz); end
        end
        ok7 = isfinite(z7);
        if sum(ok7) >= c.minReceivers
            idx7 = v10selectRobust(z7, A, ok7, max(3, round(0.6*nr)));
            est7 = v10wkEstimate(z7, idx7, g, map, c.kNN);
        else
            est7 = est6;
        end
        
        % M8: Huber IRLS robusto
        [est8, ~] = v10robustEstimate(z, A, g, map, c);
        
        % M9: Filtro de media exponencial sin reinicio
        alpha = 2 / (temporalWindow + 1);
        ixNew = isfinite(z);
        first = ixNew & ~isfinite(robustMean);
        robustMean(first) = z(first);
        old = ixNew & isfinite(robustMean) & ~first;
        robustMean(old) = (1 - alpha) * robustMean(old) + alpha * z(old);
        robustCount(ixNew) = min(robustCount(ixNew) + 1, temporalWindow);
        [est9, ~] = v10robustEstimate(robustMean, A, g, map, c);
        if any(~isfinite(est9)), est9 = est8; end
        
        % =========================================================================
        % M10 DEFINITIVO: ADAPTACIÓN ÁGIL + MÉTRICA L2 EUCLÍDEA EN SEÑAL
        % =========================================================================
        diff10 = nan(1, nr); 
        diff10(ixNew) = z(ixNew) - mean(z(ixNew));
        
        if ~isempty(lastDiff10)
            both = isfinite(diff10) & isfinite(lastDiff10);
            if sum(both) >= c.minReceivers
                innov10 = sqrt(mean((diff10(both) - lastDiff10(both)).^2));
                if innov10 > 4.5 || cusum > threshold * 1.2
                    if t < data.changeStep
                        falseAlarm10(i) = falseAlarm10(i) + 1;
                    elseif isnan(detectionTime10(i))
                        detectionTime10(i) = t;
                    end
                    changeMean(:) = NaN; 
                    changeCount(:) = 0; 
                    cusum = 0;
                    lastDiff10 = diff10;
                else
                    cusum = max(0, cusum + innov10 - threshold / 2);
                    common = isfinite(diff10);
                    oldRef = lastDiff10(common); newRef = diff10(common);
                    oldRef(~isfinite(oldRef)) = newRef(~isfinite(oldRef));
                    lastDiff10(common) = 0.70 * oldRef + 0.30 * newRef;
                end
            end
        else
            lastDiff10 = diff10;
        end
        
        first10 = ixNew & ~isfinite(changeMean);
        changeMean(first10) = z(first10);
        old10 = ixNew & isfinite(changeMean) & ~first10;
        changeMean(old10) = (1 - alpha) * changeMean(old10) + alpha * z(old10);
        changeCount(ixNew) = min(changeCount(ixNew) + 1, temporalWindow);
        
        ok10 = isfinite(changeMean);
        if sum(ok10) >= c.minReceivers
            idx10 = v10selectRobust(changeMean, A, ok10, max(3, round(0.6 * nr)));
            zc10 = changeMean(idx10) - mean(changeMean(idx10));
            mc10 = bsxfun(@minus, map(:, idx10), mean(map(:, idx10), 2));
            
            % Distancia L2 Euclidea en espacio diferencial de RSSI:
            d10 = sqrt(sum(bsxfun(@minus, mc10, zc10).^2, 2));
            [~, order10] = sort(d10, 'ascend');
            top10 = order10(1:min(c.kNN, numel(order10)));
            w10 = 1 ./ (d10(top10) + 1e-4).^2; 
            w10 = w10 / sum(w10);
            est10_raw = sum(bsxfun(@times, g(top10, :), w10), 1);
            
            % Ponderacion anti-inercia
            convergencia = min(1.0, max(changeCount(ok10)) / 3.0);
            est10 = convergencia * est10_raw + (1.0 - convergencia) * est6;
        else
            est10 = est6;
        end
        
        if priorWeight > 0
            est10 = v10softPrior(est10, g, prior, priorWeight);
        end
        
        % M2, M3 y M4: Bayes
        varInst = c.sigmaModel^2 + 3^2 + c.sigmaFast^2 / c.burst;
        diff = bsxfun(@minus, map(:, available), z(available));
        ll = -sum(diff.^2, 2) / (2 * varInst);
        [~, im] = max(ll); 
        est2 = g(im, :);
        
        changed = false;
        if ~isempty(lastReference)
            [~, ix] = min(sum(bsxfun(@minus, g, lastReference).^2, 2));
            residual = z(available) - map(ix, available);
            innov = sqrt(mean(residual.^2));
            changed = (innov > threshold);
            if changed && t < data.changeStep, falseAlarm(i) = falseAlarm(i) + 1; end
            if changed && t >= data.changeStep, detected(i) = true; end
        end
        if changed
            sumZ = zeros(1, nr); countZ = zeros(1, nr);
        end
        sumZ(available) = sumZ(available) + z(available);
        countZ(available) = countZ(available) + 1;
        good = countZ > 0; 
        zmean = sumZ(good) ./ countZ(good);
        
        variance = 3^2 + c.sigmaModel^2 + c.sigmaFast^2 ./ (c.burst * countZ(good));
        residual = bsxfun(@minus, map(:, good), zmean);
        llTemp = -0.5 * sum(bsxfun(@rdivide, residual.^2, variance), 2);
        [~, it] = max(llTemp); 
        est3 = g(it, :);
        [~, itmap] = max(llTemp + priorWeight * log(prior)); 
        est4 = g(itmap, :);
        lastReference = est3;
        
        estimates = [est1; est2; est3; est4; est5; est6; est7; est8; est9; est10];
        p = reshape(data.truth(i, t, :), 1, 2);
        for method = 1:nm
            err(i, t, method) = norm(estimates(method, :) - p);
        end
    end
end

met.errors = err;
met.coverage = zeros(1, nm); 
met.hitConditional = zeros(1, nm); 
met.hitGlobal = zeros(1, nm);
met.meanError = zeros(1, nm); 
met.rmse = zeros(1, nm); 
met.p90 = zeros(1, nm);
met.hitBefore = zeros(1, nm); 
met.hitAfter = zeros(1, nm);

for j = 1:nm
    e = err(:, :, j); 
    good = isfinite(e); 
    values = e(good);
    met.coverage(j) = 100 * mean(good(:));
    met.hitGlobal(j) = 100 * sum(values <= 2) / numel(e);
    if isempty(values)
        met.hitConditional(j) = 0; met.meanError(j) = NaN; met.rmse(j) = NaN; met.p90(j) = NaN;
    else
        met.hitConditional(j) = 100 * mean(values <= 2);
        met.meanError(j) = mean(values); 
        met.rmse(j) = sqrt(mean(values.^2));
        met.p90(j) = v10percentile(values, 90);
    end
    e1 = e(:, 1:data.changeStep-1); 
    e2 = e(:, data.changeStep:end);
    met.hitBefore(j) = 100 * sum(e1(:) <= 2) / numel(e1);
    met.hitAfter(j)  = 100 * sum(e2(:) <= 2) / numel(e2);
end
% Metricas de detector independientes para M5 y M10.
% Solo se considera deteccion en los dos primeros instantes posteriores al salto
% para evitar contabilizar falsas detecciones tardias como aciertos utiles.
met.falseAlarmsByMethod = nan(1,nm);
met.detectionPctByMethod = nan(1,nm);
met.delayMeanByMethod = nan(1,nm);
met.detectionWithin2ByMethod = nan(1,nm);
met.falseAlarmsByMethod(5) = mean(falseAlarm5);
met.falseAlarmsByMethod(10) = mean(falseAlarm10);
met.detectionPctByMethod(5) = 100*mean(isfinite(detectionTime5));
met.detectionPctByMethod(10) = 100*mean(isfinite(detectionTime10));
for jj = [5,10]
    if jj == 5, tt = detectionTime5; else, tt = detectionTime10; end
    validDetection = isfinite(tt);
    if any(validDetection)
        met.delayMeanByMethod(jj) = mean(tt(validDetection)-data.changeStep)*c.dt;
    end
    met.detectionWithin2ByMethod(jj) = 100*mean(validDetection & ...
        (tt-data.changeStep <= 1));
end
met.falseAlarms = mean(falseAlarm); 
met.detectionPct = 100 * mean(detected);
met.falseAlarms5 = mean(falseAlarm5); 
met.detectionPct5 = 100 * mean(detected5);
end

%% CÁLCULO DE PERCENTILES
function q = v10percentile(x, p)
x = sort(x(:)); 
if isempty(x), q = NaN; return; end
h = 1 + (numel(x) - 1) * p / 100; 
lo = floor(h); hi = ceil(h);
q = x(lo) + (h - lo) * (x(hi) - x(lo));
end

%% SELECCIÓN ROBUSTA DE ANCHORS
function idx = v10selectRobust(z, A, available, k)
valid = find(available);
if numel(valid) <= k, idx = valid; return; end
[~, ord] = sort(z(valid), 'descend');
pool = valid(ord(1:min(numel(valid), max(k, ceil(0.8 * numel(valid))))));
center = mean(A, 1); 
vectors = bsxfun(@minus, A(pool, :), center);
angles = atan2(vectors(:, 2), vectors(:, 1));
quality = (z(pool) - min(z(pool))) / (max(z(pool)) - min(z(pool)) + eps);
idx = zeros(1, k); 
chosen = false(numel(pool), 1);
for j = 1:k
    score = -inf(numel(pool), 1);
    for a = 1:numel(pool)
        if chosen(a), continue; end
        if j == 1
            diversity = 0;
        else
            pickedAngles = atan2(A(idx(1:j-1), 2) - center(2), A(idx(1:j-1), 1) - center(1));
            delta = abs(atan2(sin(angles(a) - pickedAngles), cos(angles(a) - pickedAngles)));
            diversity = min(delta) / pi;
        end
        score(a) = 0.65 * quality(a) + 0.35 * diversity;
    end
    [~, best] = max(score); 
    chosen(best) = true; 
    idx(j) = pool(best);
end
end

%% W-kNN DIFERENCIAL
function est = v10wkEstimate(z, idx, g, map, k)
if nargin < 5, k = 4; end
zc = z(idx) - mean(z(idx));
mc = bsxfun(@minus, map(:, idx), mean(map(:, idx), 2));
d = sum(abs(bsxfun(@minus, mc, zc)), 2);
[~, order] = sort(d, 'ascend');
top = order(1:min(k, numel(order)));
w = 1 ./ (d(top) + 1e-4).^2; 
w = w / sum(w);
est = sum(bsxfun(@times, g(top, :), w), 1);
end

%% ESTIMADOR HUBER IRLS ROBUSTO
function [est, qual] = v10robustEstimate(z, A, g, map, c)
valid = find(isfinite(z)); 
qual = NaN;
if numel(valid) < c.minReceivers, est = [NaN, NaN]; return; end
pre = v10wkEstimate(z, valid, g, map, c.kNN);
[~, ind] = min(sum(bsxfun(@minus, g, pre).^2, 2));
res = z(valid) - map(ind, valid);
res = res - median(res);
scale = max(2, 1.4826 * median(abs(res - median(res))));
normalized = abs(res) / scale;
weights = min(1, 1.5 ./ max(normalized, eps));
[~, ord] = sort(weights, 'descend');
keep = valid(ord(1:max(c.minReceivers, ceil(0.75 * numel(valid)))));
if numel(keep) < 3, keep = valid; end

obs = z(keep) - mean(z(keep));
pred = bsxfun(@minus, map(:, keep), mean(map(:, keep), 2));
r = bsxfun(@minus, pred, obs);
s = max(2, scale); 
u = abs(r) / s;
loss = 0.5 * min(u, 1.5).^2 + 1.5 * max(0, u - 1.5);
d = sum(loss, 2);
[~, order] = sort(d, 'ascend');
top = order(1:min(c.kNN, numel(order)));
w = 1 ./ (d(top) + 0.05).^2; 
w = w / sum(w);
est = sum(bsxfun(@times, g(top, :), w), 1);
qual = mean(weights);
end

%% PRIOR SUAVE ESTRUCTURAL
function est = v10softPrior(est, g, prior, weight)
if any(~isfinite(est)), return; end
ix = find(sum(bsxfun(@minus, g, est).^2, 2) <= 1.5^2);
if isempty(ix), return; end
[~, j] = max(prior(ix)); 
target = g(ix(j), :);
step = target - est; 
dist = norm(step);
if dist > 0, est = est + min(0.3 * weight, dist) * step / dist; end
end


function raw = precomputeRaw(c, A, d, threshold)
[nTags, K, ~] = size(d.angles); 
raw = nan(nTags, K, 2);
for t = 1:nTags
    for k = 1:K
        z = reshape(d.angles(t, k, :), [], 1); 
        mask = reshape(d.mask(t, k, :), [], 1);
        if sum(mask) < c.minRx, continue; end
        [p, ok] = ransacAoA(A(mask, :), z(mask), threshold, c);
        if ok, raw(t, k, :) = reshape(p, 1, 1, 2); end
    end
end
end

%% Evaluacion con Maquina de Estados Secuencial Optimizada
function out = evaluate(c, A, d, method, th, gate, confirmations, refLen)
[nTags, K, ~] = size(d.raw);
out.err = inf(nTags, K); 
out.valid = false(nTags, K);
out.alarms = zeros(nTags, 1); 
out.falseAlarms = zeros(nTags, 1);
out.detected = false(nTags, 1); 
out.detectionDelay = nan(nTags, 1);

for t = 1:nTags
    history = nan(K, 2); 
    state = 1; % 1=ESTACIONARIO, 2=SOSPECHA, 3=NUEVA_UBICACION
    proposal = nan(confirmations, 2); 
    pending = 0; 
    newCount = 0;
    alarmTimes = []; 
    prevOutput = [NaN, NaN];
    confirmedIdx = 1;
    
    for k = 1:K
        raw = reshape(d.raw(t, k, :), 1, 2);
        if any(~isfinite(raw)), continue; end
        history(k, :) = raw; 
        p = raw;
        
        if method == 2 || method == 3
            hh = history(max(1, k - c.temporalWindow + 1):k, :);
            hh = hh(all(isfinite(hh), 2), :);
            if method == 3 && all(isfinite(prevOutput))
                if norm(raw - prevOutput) > c.changeThreshold
                    pending = pending + 1;
                else
                    pending = 0;
                end
                if pending >= 2
                    history(1:k-1, :) = NaN; 
                    hh = raw; 
                    pending = 0;
                    alarmTimes(end+1) = k; %#ok<AGROW>
                end
            end
            if ~isempty(hh), p = median(hh, 1); end
            
        elseif method == 4
            if state == 1
                past = history(max(1, k - refLen):k-1, :);
                past = past(all(isfinite(past), 2), :);
                if isempty(past)
                    ref = raw;
                else
                    ref = median(past, 1);
                end
                
                if ~isempty(past) && norm(raw - ref) > gate
                    state = 2; 
                    pending = 1; 
                    proposal(1, :) = raw;
                    p = raw; 
                else
                    stable = history(max(1, k - c.temporalWindow + 1):k, :);
                    stable = stable(all(isfinite(stable), 2), :);
                    p = median(stable, 1);
                end
                
            elseif state == 2
                if norm(raw - proposal(1, :)) <= gate
                    pending = pending + 1;
                    proposal(min(pending, confirmations), :) = raw;
                    p = raw;
                    if pending >= confirmations
                        state = 3; 
                        newCount = 0;
                        history(1:k-1, :) = NaN; 
                        confirmedIdx = k;
                        alarmTimes(end+1) = k; %#ok<AGROW>
                        pending = 0;
                    end
                else
                    proposal(:) = NaN; 
                    proposal(1, :) = raw; 
                    pending = 1; 
                    p = raw;
                end
                
            else
                % Estado 3 (NUEVA_UBICACION): promedia sobre las muestras confirmadas post-salto
                newCount = newCount + 1;
                recentNew = history(confirmedIdx:k, :);
                recentNew = recentNew(all(isfinite(recentNew), 2), :);
                if ~isempty(recentNew)
                    p = median(recentNew, 1);
                else
                    p = raw;
                end
                
                if newCount >= refLen
                    state = 1;
                end
            end
        end
        
        prevOutput = p;
        valid = all(isfinite(p)) && p(1) >= -5 && p(1) <= c.W + 5 && ...
                                    p(2) >= -5 && p(2) <= c.H + 5;
        if valid
            out.valid(t, k) = true;
            truth = reshape(d.truth(t, k, :), 1, 2);
            out.err(t, k) = norm(p - truth);
        end
    end
    
    out.alarms(t) = numel(alarmTimes);
    hit = alarmTimes(alarmTimes >= c.changeAt & alarmTimes <= c.changeAt + 2);
    out.detected(t) = ~isempty(hit);
    if ~isempty(hit), out.detectionDelay(t) = (hit(1) - c.changeAt) * c.dt; end
    out.falseAlarms(t) = sum(alarmTimes < c.changeAt | alarmTimes > c.changeAt + 2);
end
end

%% RANSAC Direccional con Descarte de Pares Singulares
function [p, ok] = ransacAoA(A, z, threshold, c)
N = numel(z); 
p = [NaN, NaN]; 
ok = false;
if N < 3, return; end

bestScore = -inf; 
bestInliers = false(N, 1); 
bestP = p;

rayDir = [cosd(z), sind(z)];

for trial = 1:c.nTrials
    ix = randperm(N, 2);
    
    % Descarte de pares cuasi-paralelos o colineales (|sin(delta)| < 0.25)
    angDiff = abs(wrap180(z(ix(1)) - z(ix(2))));
    if angDiff < 15 || angDiff > 165, continue; end
    
    [candidate, valid] = fitAoA(A(ix, :), z(ix), false, threshold, c);
    if ~valid, continue; end
    
    % Verificacion direccional hacia adelante (Ray-Casting frontal)
    dispVec = candidate - A;
    forwardDot = sum(dispVec .* rayDir, 2);
    
    residual = abs(wrap180(z - atan2d(dispVec(:, 2), dispVec(:, 1))));
    inliers = (residual <= threshold) & (forwardDot > 0);
    if sum(inliers) < 3, continue; end
    
    score = sum(inliers) - 0.01 * sum(min(residual, threshold)) / max(threshold, eps);
    if score > bestScore
        bestScore = score; 
        bestInliers = inliers; 
        bestP = candidate;
    end
end

if bestScore == -inf
    [p, ok] = fitAoA(A, z, true, threshold, c); 
    return;
end

[p, ok] = fitAoA(A(bestInliers, :), z(bestInliers), true, threshold, c);
if ~ok
    p = bestP; 
    ok = all(isfinite(p));
end
end

%% Estimador WLS Direccional con Ponderacion Inversa a la Distancia + Huber
function [p, ok] = fitAoA(A, z, robust, huber, c)
z = z(:); 
p = [NaN, NaN]; 
ok = false;
if numel(z) < 2, return; end

normal = [-sind(z), cosd(z)];
rayDir = [cosd(z), sind(z)];
b = sum(normal .* A, 2);
w = ones(size(z));

for it = 1:c.maxIter
    H = normal' * (normal .* w);
    rhs = normal' * (w .* b);
    if rcond(H) < 1e-8, return; end
    x = H \ rhs;
    if any(~isfinite(x)), return; end
    p = x';
    
    % Asegurar que el punto estimado este al frente de los receptores
    dispVec = p - A;
    isForward = sum(dispVec .* rayDir, 2) > -0.2;
    if sum(isForward) < 2, ok = false; return; end
    
    if ~robust, break; end
    
    az = atan2d(dispVec(:, 2), dispVec(:, 1));
    residual = abs(wrap180(z - az));
    distEst = max(hypot(dispVec(:, 1), dispVec(:, 2)), 1.0);
    
    % Ponderacion geometrica (1/d) combinada con Huber
    wHuber = min(1.0, huber ./ max(residual, 1e-6));
    wDist  = 1.0 ./ distEst;
    w = wHuber .* wDist;
end

ok = all(isfinite(p)) && p(1) >= -5 && p(1) <= c.W + 5 && p(2) >= -5 && p(2) <= c.H + 5;
end

function x = wrap180(x)
x = mod(x + 180, 360) - 180;
end

function p = percentile90(x)
x = sort(x(:)); 
n = numel(x); 
u = 1 + 0.9 * (n - 1); 
i = floor(u); 
j = ceil(u);
p = x(i) + (u - i) * (x(j) - x(i));
end

