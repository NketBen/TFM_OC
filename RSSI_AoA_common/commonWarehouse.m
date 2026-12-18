function d = commonWarehouse(A,scenario,seed,nTags)
% Canal comun V2: cinco paquetes, sesgo angular persistente, trazabilidad.
% Conserva las leyes de observacion de common V1; cambia las realizaciones.
validateattributes(A,{'numeric'},{'real','finite','2d','ncols',2,'nonempty'});
validateattributes(scenario,{'numeric'},{'scalar','integer','>=',1,'<=',3});
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','<=',2^32-1-5000000});
validateattributes(nTags,{'numeric'},{'scalar','integer','positive'});
old = rng; cleanup = onCleanup(@() rng(old)); %#ok<NASGU>
c.W=60; c.H=40; c.PL0=40; c.nReal=2.5;
c.racks=[12 14 4 36;22 24 4 36;32 34 4 36;42 44 4 36];
c.T=24; c.changeStep=13; c.burst=5; c.sigmaFast=2; c.rssiMin=-95;
prop=[8.5 1.5;8.5 3;12 3]; angular=[2 7 5;2.5 10 9;3.5 15 14];
% Posiciones independientes de la densidad y del escenario de propagacion.
rng(seed,'twister');
p1=v10truth(c,nTags); p2=v10truth(c,nTags);
for i=1:nTags
    while norm(p2(i,:)-p1(i,:))<5
        p2(i,:)=v10truth(c,1);
    end
end
N=size(A,1); T=c.T; K=c.burst; dims=[nTags T N];
% Flujos separados: no se condiciona el ruido angular a la recepcion.
s1=RandStream('mt19937ar','Seed',seed+1000000);
s2=RandStream('mt19937ar','Seed',seed+2000000);
s3=RandStream('mt19937ar','Seed',seed+3000000);
s4=RandStream('mt19937ar','Seed',seed+4000000);
s5=RandStream('mt19937ar','Seed',seed+5000000);
d.truth=zeros(nTags,T,2); d.z=nan(dims); d.angles=nan(dims);
d.mask=false(dims); d.changeStep=c.changeStep;
for name={'distance','hits','shadow','extra','meanRSSI','angularBias','angularSigma','angularDrift','angleTrue'}
    d.channel.(name{1})=zeros(dims);
end
d.channel.los=false(dims); d.channel.fast=zeros(nTags,T,N,K);
d.channel.packetRSSI=nan(nTags,T,N,K); d.channel.packetMask=false(nTags,T,N,K);
ori=.8*randn(s3,1,N); ch=angular(scenario,:);
for i=1:nTags
    drift=zeros(1,N);
    for t=1:T
        if t<c.changeStep, pos=p1(i,:); else, pos=p2(i,:); end
        if t==1 || t==c.changeStep
            dist=sqrt(sum(bsxfun(@minus,A,pos).^2,2))';
            h=v10rackHitsToAnchors(pos,A,c.racks); los=h==0;
            sh=prop(scenario,2)*randn(s1,1,N);
            ex=max(0,3+randn(s1,1,N)).*(h>=2);
            mu=-(c.PL0+10*c.nReal*log10(max(dist,1))+h*prop(scenario,1));
            sig=ch(2)*ones(1,N); sig(los)=ch(1);
            bias=ori+ch(3)*randn(s4,1,N).*(~los);
            theta=atan2d(pos(2)-A(:,2),pos(1)-A(:,1))';
        end
        d.truth(i,t,:)=reshape(pos,1,1,2);
        fast=c.sigmaFast*randn(s2,K,N);
        packets=bsxfun(@plus,mu+sh-ex,fast); valid=packets>=c.rssiMin;
        drift=.8*drift+sqrt(1-.8^2)*.45.*sig.*randn(s5,1,N);
        angle=mod(theta+bias+drift+.65.*sig.*randn(s5,1,N)+180,360)-180;
        for r=1:N
            if any(valid(:,r))
                d.z(i,t,r)=mean(packets(valid(:,r),r));
                d.angles(i,t,r)=angle(r); d.mask(i,t,r)=true;
            end
        end
        d.channel.distance(i,t,:)=reshape(dist,1,1,N);
        d.channel.hits(i,t,:)=reshape(h,1,1,N);
        d.channel.los(i,t,:)=reshape(los,1,1,N);
        d.channel.shadow(i,t,:)=reshape(sh,1,1,N);
        d.channel.extra(i,t,:)=reshape(ex,1,1,N);
        d.channel.meanRSSI(i,t,:)=reshape(mu,1,1,N);
        d.channel.angularBias(i,t,:)=reshape(bias,1,1,N);
        d.channel.angularSigma(i,t,:)=reshape(sig,1,1,N);
        d.channel.angularDrift(i,t,:)=reshape(drift,1,1,N);
        d.channel.angleTrue(i,t,:)=reshape(theta,1,1,N);
        d.channel.fast(i,t,:,:)=reshape(fast',1,1,N,K);
        d.channel.packetRSSI(i,t,:,:)=reshape(packets',1,1,N,K);
        d.channel.packetMask(i,t,:,:)=reshape(valid',1,1,N,K);
    end
end
assert(isequal(isfinite(d.z),d.mask));
assert(isequal(isfinite(d.angles),d.mask));
assert(isequal(any(d.channel.packetMask,4),d.mask));
assert(isequal(d.channel.los,d.channel.hits==0));
assert(all(d.channel.distance(:)>=0));
d.meta=struct('version','commonWarehouse_v2','seed',seed,'scenario',scenario, ...
    'nTags',nTags,'nRx',N,'anchors',A,'config',c,'prop',prop,'angular',angular,'orientation',ori);
end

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
        lo = min(ta,tb); hi = max(ta,tb);
        lo(parallel) = -Inf; hi(parallel) = Inf;
        tmin = max(tmin, lo); 
        tmax = min(tmax, hi);
    end
    hits = hits + double(valid & tmax >= tmin & tmax > 0 & tmin < 1);
end
end

