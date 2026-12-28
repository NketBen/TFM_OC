function RSSI_fingerprinting_common_1_2026(mode)
% Plataforma comun commonWarehouse: M1-M15 (RSSI) + M16 (Hibrido RSSI+AoA).
% Configurado por defecto para N=20 receptores y 20 etiquetas en test.
if nargin < 1, mode = 'pilot'; end
c = v10config();
c.out = fullfile('results', ['RSSI_common_' mode]);

switch mode
    case 'quick',  c.anchors = [20 5 4]; c.nVal = 20; c.nTest = 100; c.reps = 2;  scenarios = 1:2;
	case 'nominal', c.anchors = [12 4 3]; c.nVal = 40; c.nTest = 100; c.reps = 5; scenarios = 1:3;
    case 'pilot',  c.anchors = [20 5 4]; c.nVal = 40; c.nTest = 100; c.reps = 5;  scenarios = 1:3;
    case 'sweep',  c.anchors = [12 4 3; 16 4 4; 18 6 3; 20 5 4; 24 6 4]; c.nVal = 40; c.nTest = 20; c.reps = 5; scenarios = 1:3;
    case 'final',  c.anchors = [20 5 4]; c.nVal = 60; c.nTest = 100; c.reps = 20; scenarios = 1:3;
    otherwise, error('Modo desconocido');
end
if ~exist(c.out, 'dir'), mkdir(c.out); end

rows = []; params = [];
% O9 M16: registros adicionales, solo para las replicas de prueba.
o9Assets = {}; o9Traces = {}; o9Replicas = {};
for j = 1:size(c.anchors, 1)
    N = c.anchors(j, 1);
    [x, y] = meshgrid(linspace(6, 54, c.anchors(j, 2)), linspace(5, 35, c.anchors(j, 3)));
    A = [x(:), y(:)];
    [g, prior] = v10gridFine(c, 0.25);
    map = v10meanRSSI(g, A, c.racks, c.nMap, c.rackMap, c.PL0);
    
    H = zeros(size(map)); D = H; ThetaGrid = H;
    for r = 1:N
        H(:, r) = v10rackHits(g, A(r, :), c.racks);
        D(:, r) = log10(max(1, sqrt(sum(bsxfun(@minus, g, A(r, :)).^2, 2))));
        ThetaGrid(:, r) = atan2d(g(:, 2) - A(r, 2), g(:, 1) - A(r, 1));
    end
    
    for sc = scenarios
        val = commonWarehouse(A, sc, 1000, c.nVal);
        cal = commonWarehouse(A, sc, 9000, max(200, 4*c.nVal));
        model = fitMapTobitSpatial(c, cal, A, g, H, D);
        model.thetaGrid = ThetaGrid;
        
        % Calibracion M10 base
        best = -Inf; base = [5 0.7 5 0];
        for th = [4.5 6.5], for pr = [0.5 1.0], for tw = [4 8], for cd = [0 1.5]
            m = v10evaluate(c, val, A, g, map, prior, th, pr, tw, cd);
            if m.hitGlobal(10) > best, best = m.hitGlobal(10); base = [th pr tw cd]; end
        end, end, end, end
        
        % Calibracion secuencial M11-M16
        q = [1 0.75 0.65 0.8 0.5 0.8 0.35];
        Q = zeros(6, 7);
        for stage = 11:16
            switch stage
                case 11, paramGrid = [0; 1; 2]; cols = 1;
                case 12, [f, w] = ndgrid([.6 .8 1.0], [.5 .75]); paramGrid = [f(:) w(:)]; cols = 2:3;
                case 13, paramGrid = [0.3; 0.8; 1.5]; cols = 4;
                case 14, paramGrid = [0; 0.3; 0.6]; cols = 5;
                case 15, paramGrid = [0.3; 0.8; 1.5]; cols = 6;
                case 16, paramGrid = [0.15; 0.35; 0.65]; cols = 7;
            end
            best = -Inf; chosen = q;
            for k = 1:size(paramGrid, 1)
                trial = q; trial(cols) = paramGrid(k, :);
                e = runNewCommon(c, val, A, g, map, prior, model, base, trial, stage);
                score = 100 * sum(e(:) <= 2) / numel(e) - 0.1 * mean(max(0, e(isfinite(e)) - 2));
                if score > best, best = score; chosen = trial; end
            end
            q = chosen; Q(stage-10, :) = q;
            params = [params; N sc stage q best]; %#ok<AGROW>
            fprintf('RX=%d S=%d M%d validacion %.2f%%\n', N, sc, stage, best);
        end
        
        for rep = 1:c.reps
            seed = 100000 + rep;
            if strcmp(mode, 'final'), seed = 300000 + rep; end
            test = commonWarehouse(A, sc, seed, c.nTest);
            m = v10evaluate(c, test, A, g, map, prior, base(1), base(2), base(3), base(4));
            for k = 1:10
                rows = [rows; N sc rep k m.coverage(k) m.hitGlobal(k) m.meanError(k) m.rmse(k) m.p90(k) m.hitBefore(k) m.hitAfter(k)]; %#ok<AGROW>
            end
            for stage = 11:16
                % Se mantiene una unica ejecucion del estimador por metodo.
                % M16 devuelve ademas un registro pasivo de sus resets y posiciones.
                if stage == 16
                    [e, logO9] = runNewCommon(c, test, A, g, map, prior, model, base, Q(stage-10, :), stage);
                    [aO9,tO9,rO9] = cwo9Tablas(e,logO9,test,c,N,sc,rep,seed);
                    o9Assets{end+1,1} = aO9; %#ok<AGROW>
                    o9Traces{end+1,1} = tO9; %#ok<AGROW>
                    o9Replicas{end+1,1} = rO9; %#ok<AGROW>
                else
                    e = runNewCommon(c, test, A, g, map, prior, model, base, Q(stage-10, :), stage);
                end
                v = e(isfinite(e)); b = e(:, 1:test.changeStep-1); a = e(:, test.changeStep:end);
                rows = [rows; N sc rep stage 100*numel(v)/numel(e) 100*sum(v<=2)/numel(e) mean(v) sqrt(mean(v.^2)) v10percentile(v, 90) 100*sum(b(:)<=2)/numel(b) 100*sum(a(:)<=2)/numel(a)]; %#ok<AGROW>
            end
        end
        
        for mCheck = [10, 15, 16]
            ix = rows(:,1)==N & rows(:,2)==sc & rows(:,4)==mCheck;
            fprintf('--> TEST N=%d S=%d M%02d: P(e<=2m)=%6.2f%% (Error=%.2fm, P90=%.2fm, Antes=%5.2f%%, Despues=%5.2f%%)\n', ...
                N, sc, mCheck, mean(rows(ix,6)), mean(rows(ix,7)), mean(rows(ix,9)), mean(rows(ix,10)), mean(rows(ix,11)));
        end
    end
end

T = array2table(rows, 'VariableNames', {'RX','Scenario','Replica','Method','Coverage_pct','Global2m_pct','Mean_m','RMSE_m','P90_m','Before_pct','After_pct'});
writetable(T, fullfile(c.out, 'rssi_common_replicas.csv'));
save(fullfile(c.out, 'rssi_common_resultados.mat'), 'T', 'c');
% O9: exportar las trazas antes de las graficas generales.
cwo9Export(o9Assets,o9Traces,o9Replicas,c,T);
% === INICIO GRAFICAS ANADIDAS (solo postprocesado) ===
try
    generarGraficasCommon_2026(T, c.out, 'RSSI');
catch ME
    warning('GraficasCommon:Exportacion', ...
        'Resultados guardados; no se pudieron generar todas las graficas: %s', ME.message);
end
% === FIN GRAFICAS ANADIDAS ===
end

%% Calibracion EM-Tobit + Correccion Residual Espacial IDW
function model = fitMapTobitSpatial(c, cal, A, g, H, D)
X = []; y = []; isCens = false(0, 1);
for i = 1:size(cal.z, 1)
    for t = [1 cal.changeStep]
        pos = reshape(cal.truth(i, t, :), 1, 2);
        h = v10rackHitsToAnchors(pos, A, c.racks)';
        d = log10(max(1, sqrt(sum(bsxfun(@minus, A, pos).^2, 2))));
        z = reshape(cal.z(i, t, :), [], 1); ok = isfinite(z);
        X = [X; ones(size(d)) d h double(h>=2)]; %#ok<AGROW>
        zImp = z; zImp(~ok) = c.rssiMin - 1.5;
        y = [y; zImp]; %#ok<AGROW>
        isCens = [isCens; ~ok]; %#ok<AGROW>
    end
end
isCens = logical(isCens);
b = X(~isCens, :) \ y(~isCens);
sigmaEst = std(y(~isCens) - X(~isCens, :)*b);

for it = 1:8
    muPred = X * b;
    if any(isCens)
        alpha = (c.rssiMin - muPred(isCens)) / max(sigmaEst, 1.5);
        pdfVal = exp(-0.5*alpha.^2) / sqrt(2*pi);
        cdfVal = max(1e-6, 0.5*erfc(-alpha/sqrt(2)));
        y(isCens) = muPred(isCens) - sigmaEst * (pdfVal ./ cdfVal);
    end
    res = y - muPred;
    w = min(1, 3.5 ./ max(abs(res)/max(sigmaEst, 1.5), eps));
    b = (X'*bsxfun(@times, X, w) + 1e-3*eye(4)) \ (X'*(w.*y));
    sigmaEst = max(2.0, sqrt(sum(w.*(y - X*b).^2) / sum(w)));
end

model.mu = b(1) + b(2)*D + b(3)*H + b(4)*(H>=2);

% Correccion espacial residual suave por antena (IDW Gaussiano)
for a = 1:size(A, 1)
    posCal = []; resCal = [];
    for i = 1:size(cal.z, 1)
        for t = [1 cal.changeStep]
            zVal = cal.z(i, t, a);
            if isfinite(zVal)
                p = reshape(cal.truth(i, t, :), 1, 2);
                [~, ixG] = min(sum(bsxfun(@minus, g, p).^2, 2));
                posCal(end+1, :) = p; %#ok<AGROW>
                resCal(end+1, 1) = zVal - model.mu(ixG, a); %#ok<AGROW>
            end
        end
    end
    if numel(resCal) >= 10
        d2 = bsxfun(@plus, sum(g.^2, 2), sum(posCal.^2, 2)') - 2*(g * posCal');
        W_idw = exp(-d2 / (2 * 4.5^2));
        model.mu(:, a) = model.mu(:, a) + (W_idw * resCal) ./ (sum(W_idw, 2) + 1e-6);
    end
end

res = y(~isCens) - X(~isCens, :)*b;
model.var = zeros(size(H));
for h = 0:2
    if h < 2, ix = X(~isCens, 3)==h; mask = H==h; else, ix = X(~isCens, 3)>=2; mask = H>=2; end
    if sum(ix) > 10, s = max(2.2, std(res(ix))); else, s = max(2.2, sigmaEst); end
    model.var(mask) = s^2 + 0.5*c.sigmaModel^2;
end
model.pdet = zeros(size(H));
for u = -4:0.5:4
    w = exp(-u^2/2)*0.5/sqrt(2*pi);
    p = 0.5*erfc((c.rssiMin - model.mu - u*sqrt(model.var)) / (sqrt(2)*c.sigmaFast));
    model.pdet = model.pdet + w*(1 - (1-p).^c.burst);
end
model.pdet = min(0.98, max(0.02, model.pdet));
end

%% Estimacion secuencial M11-M15 (RSSI Huber-Gauss) + M16 (Hibrido RSSI+AoA)
function [err, logO9] = runNewCommon(c, data, A, g, map, prior, model, base, q, stage)
[n, T, N] = size(data.z); err = nan(n, T);
% Instrumentacion pasiva: solo si el llamador solicita el 2o resultado M16.
recordO9 = nargout > 1 && stage == 16;
logO9 = [];
if recordO9
    logO9 = struct('reset',false(n,T),'evaluated',false(n,T),'pos',nan(n,T,2));
end
alpha = 2 / (base(3) + 1); kTop = max(c.kNN, 6);

for i = 1:n
    avg = nan(1, N); age = inf(1, N); count = zeros(1, N); ref = nan(1, N);
    cusum = 0; prev = []; lastMask = false(1, N); sinceReset = 99;
    
    for t = 1:T
        z = reshape(data.z(i, t, :), 1, N); ok = isfinite(z);
        age = age + 1; age(ok) = 0; expired = age > q(1); avg(expired) = NaN; count(expired) = 0;
        if sum(ok) < c.minReceivers, sinceReset = sinceReset + 1; continue; end
        
        dif = nan(1, N); dif(ok) = z(ok) - mean(z(ok)); both = ok & isfinite(ref);
        reset = false;
        if sum(both) >= c.minReceivers
            innov = sqrt(mean((dif(both) - ref(both)).^2));
            reset = innov > 4.2 || cusum > base(1)*1.15;
            cusum = max(0, cusum + innov - base(1)/2);
        end
        if stage >= 14 && t > 1 && sum(lastMask) >= c.minReceivers
            jaccard = sum(ok & lastMask) / max(1, sum(ok | lastMask));
            reset = reset || (jaccard < 0.55);
        end
        % Registrar la decision ORIGINAL, sin modificar su condicion.
        if recordO9
            logO9.evaluated(i,t) = true;
            logO9.reset(i,t) = reset;
        end
        if reset
            avg(:) = NaN; count(:) = 0; ref(:) = NaN; cusum = 0; prev = []; sinceReset = 0;
        else
            sinceReset = sinceReset + 1;
        end
        
        old = ok & isfinite(ref); ref(old) = 0.7*ref(old) + 0.3*dif(old); ref(ok & ~old) = dif(ok & ~old);
        fresh = ok & ~isfinite(avg); old = ok & isfinite(avg);
        avg(fresh) = z(fresh); avg(old) = (1-alpha)*avg(old) + alpha*z(old);
        count(ok) = min(count(ok) + 1, base(3)); valid = isfinite(avg);
        
        if stage == 11
            idx = v10selectRobust(avg, A, valid, max(3, round(0.65*N)));
        else
            idx = selectNew(avg, A, valid, max(3, round(q(2)*N)), q(3));
        end
        
        if stage <= 12
            obs = avg(idx) - mean(avg(idx)); pred = bsxfun(@minus, map(:, idx), mean(map(:, idx), 2));
            cost = sum(bsxfun(@minus, pred, obs).^2, 2);
            [~, ord] = sort(cost); top = ord(1:min(kTop, numel(ord)));
            w = 1 ./ (sqrt(cost(top)) + 1e-4).^2; est = sum(bsxfun(@times, g(top, :), w/sum(w)), 1);
            idx6 = v10selectRobust(z, A, ok, max(3, round(0.65*N)));
            est6 = v10wkEstimate(z, idx6, g, map, c.kNN);
            a = min(1, max(count(valid))/3); est = a*est + (1-a)*est6;
            est = v10softPrior(est, g, prior, base(2));
        else
            v = model.var(:, idx) + c.sigmaFast^2 ./ max(1, c.burst*count(idx));
            r = bsxfun(@minus, avg(idx), model.mu(:, idx));
            b = median(r, 2);
            resNorm = abs(bsxfun(@minus, r, b)) ./ sqrt(v);
            huberLoss = 0.5 * min(resNorm, 1.5).^2 + 1.5 * max(0, resNorm - 1.5);
            cost = 2 * sum(huberLoss + 0.5*log(v), 2) - 2*q(4)*log(prior);
            
            if stage >= 14
                miss = ~ok;
                pHit  = min(0.98, max(0.02, model.pdet(:, ok)));
                pMiss = min(0.95, max(0.05, 1 - model.pdet(:, miss)));
                cost = cost - 2*q(5)*(sum(log(pHit), 2) + sum(log(pMiss), 2));
            end
            
            if stage == 16 && isfield(data, 'angles')
                angObs = reshape(data.angles(i, t, idx), 1, []);
                angOk  = isfinite(angObs);
                if any(angOk)
                    dAng = mod(bsxfun(@minus, model.thetaGrid(:, idx(angOk)), angObs(angOk)) + 180, 360) - 180;
                    angNorm = abs(dAng) / 6.0;
                    angLoss = 0.5 * min(angNorm, 1.5).^2 + 1.5 * max(0, angNorm - 1.5);
                    cost = cost + 2 * q(7) * sum(angLoss, 2);
                end
            end
            
            if stage >= 15 && ~isempty(prev) && sinceReset >= 2
                distSq = sum(bsxfun(@minus, g, prev).^2, 2);
                cost = cost + q(6)*min(distSq/3.0, 12);
            end
            
            [~, ord] = sort(cost); top = ord(1:min(kTop, numel(ord)));
            dc = cost(top) - cost(top(1));
            scaleTemp = max(0.5, median(dc(2:end)));
            w = exp(-dc / scaleTemp);
            est = sum(bsxfun(@times, g(top, :), w/sum(w)), 1);
            if stage >= 15, est = v10softPrior(est, g, prior, 0.5*q(4)); end
        end
        prev = est; lastMask = ok;
        err(i, t) = norm(est - reshape(data.truth(i, t, :), 1, 2));
        if recordO9
            logO9.pos(i,t,:) = reshape(est,1,1,2);
        end
    end
end
end

%% GENERACIÓN DE MALLA OFFLINE FINA (Paso 0.25 m)
function [g, prior] = v10gridFine(c, step)
if nargin<2, step=0.25; end
[x, y] = meshgrid(1:step:c.W-1, 1:step:c.H-1);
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

%% SELECCIÓN DE RECEPTORES PARAMETRIZADA
function idx=selectNew(z,A,available,k,w)
valid=find(available); if numel(valid)<=k,idx=valid;return;end
[~,ord]=sort(z(valid),'descend'); pool=valid(ord);
center=mean(A,1); ang=atan2(A(pool,2)-center(2),A(pool,1)-center(1));
quality=(z(pool)-min(z(pool)))/(max(z(pool))-min(z(pool))+eps);
idx=zeros(1,k); chosen=false(size(pool));
for j=1:k
    score=-inf(size(pool));
    for a=1:numel(pool)
        if chosen(a),continue;end
        diversity=0;
        if j>1
            pa=atan2(A(idx(1:j-1),2)-center(2),A(idx(1:j-1),1)-center(1));
            diversity=min(abs(atan2(sin(ang(a)-pa),cos(ang(a)-pa))))/pi;
        end
        score(a)=w*quality(a)+(1-w)*diversity;
    end
    [~,b]=max(score); chosen(b)=true; idx(j)=pool(b);
end
end

%% CONFIGURACIÓN BASE DEL SISTEMA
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
c.reps = 5;
c.T = 24; 
c.changeStep = 13; 
c.out = fullfile('results', 'RSSI_common_v2');
c.anchors = [12 4 3; 14 7 2; 15 5 3; 16 4 4; 18 6 3; 20 5 4];
c.scenarios = [8.5 1.5; 8.5 3; 12 3];
c.racks = [12 14 4 36; 22 24 4 36; 32 34 4 36; 42 44 4 36];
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
        lo = min(ta,tb); hi = max(ta,tb);
        lo(parallel) = -Inf; hi(parallel) = Inf;
        tmin = max(tmin, lo); 
        tmax = min(tmax, hi);
    end
    hits = hits + double(valid & tmax >= tmin & tmax > 0 & tmin < 1);
end
end

%% EVALUACIÓN DE LOS 10 MÉTODOS BASE (M1-M10)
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
        
        % M1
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
        
        % M5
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
        
        % M6
        idx6 = v10selectRobust(z, A, available, max(3, round(0.6*nr)));
        est6 = v10wkEstimate(z, idx6, g, map, c.kNN);
        
        % M7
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
        
        % M8 y M9
        [est8, ~] = v10robustEstimate(z, A, g, map, c);
        alpha = 2 / (temporalWindow + 1);
        ixNew = isfinite(z);
        first = ixNew & ~isfinite(robustMean);
        robustMean(first) = z(first);
        old = ixNew & isfinite(robustMean) & ~first;
        robustMean(old) = (1 - alpha) * robustMean(old) + alpha * z(old);
        robustCount(ixNew) = min(robustCount(ixNew) + 1, temporalWindow);
        [est9, ~] = v10robustEstimate(robustMean, A, g, map, c);
        if any(~isfinite(est9)), est9 = est8; end
        
        % M10
        diff10 = nan(1, nr); 
        diff10(ixNew) = z(ixNew) - mean(z(ixNew));
        if ~isempty(lastDiff10)
            both = isfinite(diff10) & isfinite(lastDiff10);
            if sum(both) >= c.minReceivers
                innov10 = sqrt(mean((diff10(both) - lastDiff10(both)).^2));
                if innov10 > 4.5 || cusum > threshold * 1.2
                    if t < data.changeStep, falseAlarm10(i) = falseAlarm10(i) + 1;
                    elseif isnan(detectionTime10(i)), detectionTime10(i) = t; end
                    changeMean(:) = NaN; changeCount(:) = 0; cusum = 0; lastDiff10 = diff10;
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
            d10 = sqrt(sum(bsxfun(@minus, mc10, zc10).^2, 2));
            [~, order10] = sort(d10, 'ascend');
            top10 = order10(1:min(c.kNN, numel(order10)));
            w10 = 1 ./ (d10(top10) + 1e-4).^2; 
            w10 = w10 / sum(w10);
            est10_raw = sum(bsxfun(@times, g(top10, :), w10), 1);
            convergencia = min(1.0, max(changeCount(ok10)) / 3.0);
            est10 = convergencia * est10_raw + (1.0 - convergencia) * est6;
        else
            est10 = est6;
        end
        if priorWeight > 0, est10 = v10softPrior(est10, g, prior, priorWeight); end
        
        % M2, M3 y M4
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
        if changed, sumZ = zeros(1, nr); countZ = zeros(1, nr); end
        sumZ(available) = sumZ(available) + z(available);
        countZ(available) = countZ(available) + 1;
        good = countZ > 0; 
        zmean = sumZ(good) ./ countZ(good);
        variance = 3^2 + c.sigmaModel^2 + c.sigmaFast^2 ./ (c.burst * countZ(good));
        residual = bsxfun(@minus, map(:, good), zmean);
        llTemp = -0.5 * sum(bsxfun(@rdivide, residual.^2, variance), 2);
        [~, it] = max(llTemp); est3 = g(it, :);
        [~, itmap] = max(llTemp + priorWeight * log(prior)); est4 = g(itmap, :);
        lastReference = est3;
        
        estimates = [est1; est2; est3; est4; est5; est6; est7; est8; est9; est10];
        p = reshape(data.truth(i, t, :), 1, 2);
        for method = 1:nm
            err(i, t, method) = norm(estimates(method, :) - p);
        end
    end
end

met.coverage = zeros(1, nm); met.hitConditional = zeros(1, nm); met.hitGlobal = zeros(1, nm);
met.meanError = zeros(1, nm); met.rmse = zeros(1, nm); met.p90 = zeros(1, nm);
met.hitBefore = zeros(1, nm); met.hitAfter = zeros(1, nm);

for j = 1:nm
    e = err(:, :, j); good = isfinite(e); values = e(good);
    met.coverage(j) = 100 * mean(good(:));
    met.hitGlobal(j) = 100 * sum(values <= 2) / numel(e);
    if isempty(values)
        met.hitConditional(j) = 0; met.meanError(j) = NaN; met.rmse(j) = NaN; met.p90(j) = NaN;
    else
        met.hitConditional(j) = 100 * mean(values <= 2);
        met.meanError(j) = mean(values); met.rmse(j) = sqrt(mean(values.^2));
        met.p90(j) = v10percentile(values, 90);
    end
    e1 = e(:, 1:data.changeStep-1); e2 = e(:, data.changeStep:end);
    met.hitBefore(j) = 100 * sum(e1(:) <= 2) / numel(e1);
    met.hitAfter(j)  = 100 * sum(e2(:) <= 2) / numel(e2);
end
met.falseAlarmsByMethod = nan(1,nm); met.detectionPctByMethod = nan(1,nm);
met.delayMeanByMethod = nan(1,nm); met.detectionWithin2ByMethod = nan(1,nm);
met.falseAlarmsByMethod(5) = mean(falseAlarm5); met.falseAlarmsByMethod(10) = mean(falseAlarm10);
met.detectionPctByMethod(5) = 100*mean(isfinite(detectionTime5));
met.detectionPctByMethod(10) = 100*mean(isfinite(detectionTime10));
for jj = [5,10]
    if jj == 5, tt = detectionTime5; else, tt = detectionTime10; end
    validDetection = isfinite(tt);
    if any(validDetection), met.delayMeanByMethod(jj) = mean(tt(validDetection)-data.changeStep)*c.dt; end
    met.detectionWithin2ByMethod(jj) = 100*mean(validDetection & (tt-data.changeStep <= 1));
end
met.falseAlarms = mean(falseAlarm); met.detectionPct = 100 * mean(detected);
met.falseAlarms5 = mean(falseAlarm5); met.detectionPct5 = 100 * mean(detected5);
end

function q = v10percentile(x, p)
x = sort(x(:)); 
if isempty(x), q = NaN; return; end
h = 1 + (numel(x) - 1) * p / 100; 
lo = floor(h); hi = ceil(h);
q = x(lo) + (h - lo) * (x(hi) - x(lo));
end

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

%% === FUNCIONES LOCALES DE GRAFICAS (ANADIDAS) ===
function generarGraficasCommon_2026(datos, carpeta, familia)
% GRAFICAS DEL ESCENARIO COMUN (solo postprocesado).
% Llamada automatica desde los ejecutables: datos = tabla T ya guardada.
% Tambien admite un CSV existente, sin repetir la simulacion:
% generarGraficasCommon_2026('results/RSSI_common_nominal/rssi_common_replicas.csv')
% No modifica tablas, configuraciones, RNG ni algoritmos de localizacion.
% IC95%: t de Student sobre las replicas, no sobre las muestras temporales.
% Compatible con MATLAB R2018b+, sin Statistics and Machine Learning Toolbox.

if nargin < 1, error('Indique una tabla de resultados o un archivo CSV.'); end
if ischar(datos) || (isstring(datos) && isscalar(datos))
    archivo = char(datos);
    if nargin < 2 || isempty(carpeta)
        carpeta = fileparts(archivo);
    end
    T = readtable(archivo);
elseif istable(datos)
    T = datos;
    if nargin < 2, carpeta = pwd; end
else
    error('Se requiere una tabla MATLAB o una ruta CSV.');
end
if isempty(carpeta), carpeta = pwd; end
if nargin < 3 || isempty(familia)
    if ismember('Det_pct', T.Properties.VariableNames)
        familia = 'AoA';
    else
        familia = 'RSSI';
    end
end
familia = char(familia);
isAoA = strcmpi(familia, 'AoA');
if ~isAoA && ~strcmpi(familia, 'RSSI')
    error('Familia desconocida: %s', familia);
end

req = {'RX','Scenario','Replica','Method','Coverage_pct','Global2m_pct', ...
       'Mean_m','RMSE_m','P90_m','Before_pct','After_pct'};
if isAoA, req = [req {'Det_pct','FalseAlarms'}]; end
assert(all(ismember(req, T.Properties.VariableNames)), ...
       'Faltan columnas necesarias en la tabla de resultados.');
assert(height(T)>0, 'Tabla de resultados vacia.');
keys = T{:, {'RX','Scenario','Replica','Method'}};
assert(isnumeric(keys) && all(isfinite(keys(:))), 'Identificadores no numericos.');
assert(size(unique(keys,'rows'),1)==height(T), 'Hay replicas duplicadas.');

% Solo las configuraciones realmente presentes. No se interpola ni se
% incorporan resultados de otras campanas, modos o ejecutables.
rx = unique(T.RX).';
sc = unique(T.Scenario).';
mm = unique(T.Method).';
if isAoA
    pref = 'aoa_common';
    displayFamily = 'AoA comun';
    mainMethods = 4;
    beforeAfterMethod = 4;
else
    pref = 'rssi_common';
    displayFamily = 'RSSI / hibrido comun';
    mainMethods = [10 15 16];
    beforeAfterMethod = 16;
end
mainMethods = intersect(mainMethods, mm, 'stable');
if isempty(mainMethods), mainMethods = mm(end); end
output = fullfile(char(carpeta), 'graficas');
if ~exist(output, 'dir'), mkdir(output); end

% 1. Barrido O2 y cobertura O1, todos los metodos, por escenario.
for s = sc
    sname = cwgScenarioName(s);
    cwgMethodFigure(T, rx, s, mm, 'Global2m_pct', 90, ...
        'Objetivo O2 (90%)', 'P(error <= 2 m) global (%)', ...
        sprintf('%s: barrido O2, %s', displayFamily, sname), ...
        output, sprintf('%s_barrido_O2_S%d', pref, s), true, isAoA);
    cwgMethodFigure(T, rx, s, mm, 'Coverage_pct', 95, ...
        'Objetivo O1 (95%)', 'Cobertura de localizacion (%)', ...
        sprintf('%s: cobertura O1, %s', displayFamily, sname), ...
        output, sprintf('%s_cobertura_O1_S%d', pref, s), true, isAoA);
end

% 2. Sensibilidad NLOS: una figura por metodo principal, tres escenarios.
% Cada punto es la media de las replicas de la campana actual.
for m = mainMethods
    f = cwgNewFigure(1000, 620);
    cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
    ax = axes('Parent', f); hold(ax,'on');
    for j = 1:numel(sc)
        s = sc(j);
        [av, ~] = cwgSeries(T, rx, s, m, 'Global2m_pct');
        cwgLine(ax,rx,av,nan(size(av)),j,cwgScenarioLegend(s),false);
    end
    cwgXAxis(ax, rx);
    cwgThreshold(ax,90,'Objetivo O2 (90%)');
    cwgFinishAxis(ax,'P(error <= 2 m) global (%)', ...
        sprintf('%s: sensibilidad NLOS, %s',displayFamily,cwgMethodName(m,isAoA)),true);
    legend(ax,'Location','eastoutside','Interpreter','none');
    cwgSave(f,output,sprintf('%s_sensibilidad_NLOS_M%d',pref,m));
    clear cleanup
end

% 3. Errores de localizacion: error medio, RMSE y P90 por escenario
% para los metodos de referencia (M10/M15/M16 o M4).
for s = sc
    f = cwgNewFigure(1100, 780);
    cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
    metrics = {'Mean_m','RMSE_m','P90_m'};
    ylabels = {'Error medio (m)','RMSE (m)','P90 del error (m)'};
    for k = 1:3
        ax = subplot(3,1,k,'Parent',f); hold(ax,'on');
        for j = 1:numel(mainMethods)
            m = mainMethods(j);
            [av, ci] = cwgSeries(T,rx,s,m,metrics{k});
            cwgLine(ax,rx,av,ci,j,cwgMethodName(m,isAoA),true);
        end
        cwgXAxis(ax,rx);
        cwgFinishAxis(ax,ylabels{k}, ...
            sprintf('%s: %s - %s (IC95%%)',displayFamily,cwgScenarioName(s),ylabels{k}),false);
        legend(ax,'Location','eastoutside','Interpreter','none');
    end
    cwgSave(f,output,sprintf('%s_errores_S%d',pref,s));
    clear cleanup
end

% 4. Comparacion antes/despues del cambio. NO es tiempo de recuperacion O9.
if ismember(beforeAfterMethod, mm)
    f = cwgNewFigure(1100, 640);
    cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
    ax = axes('Parent',f); hold(ax,'on');
    co = lines(max(3,numel(sc)));
    for j = 1:numel(sc)
        s = sc(j);
        [a,~] = cwgSeries(T,rx,s,beforeAfterMethod,'Before_pct');
        [b,~] = cwgSeries(T,rx,s,beforeAfterMethod,'After_pct');
        plot(ax,rx,a,'-o','LineWidth',1.6,'Color',co(j,:), ...
            'DisplayName',sprintf('S%d antes',s));
        plot(ax,rx,b,'--s','LineWidth',1.6,'Color',co(j,:), ...
            'DisplayName',sprintf('S%d despues',s));
    end
    cwgXAxis(ax,rx);
    cwgThreshold(ax,90,'Referencia O2 (90%)');
    cwgFinishAxis(ax,'P(error <= 2 m) global (%)', ...
        sprintf('%s: antes y despues del cambio, M%d',displayFamily,beforeAfterMethod),true);
    legend(ax,'Location','eastoutside','Interpreter','none');
    cwgSave(f,output,sprintf('%s_tras_cambio_M%d',pref,beforeAfterMethod));
    clear cleanup
end

% 5. Objetivos especificos: M15/M10 y M16/M15 en S2, o detector AoA.
if ~isAoA && ismember(2,sc)
    if all(ismember([10 15],mm))
        cwgO7(T,rx,output,pref);
    end
    if all(ismember([15 16],mm))
        cwgO8(T,rx,output,pref);
    end
elseif isAoA
    detMethods = intersect([3 4],mm,'stable');
    if ~isempty(detMethods)
        for s = sc
            cwgDetector(T,rx,s,detMethods,output,pref);
        end
    end
end

fprintf('Graficas PNG (300 ppp) y FIG guardadas en: %s\n',output);
end

function cwgMethodFigure(T,rx,s,mm,metric,target,targetLabel,yl,ttl,output,stem,pct,isAoA)
f = cwgNewFigure(1320,680);
cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
ax = axes('Parent',f); hold(ax,'on');
for j = 1:numel(mm)
    m = mm(j);
    [av,ci] = cwgSeries(T,rx,s,m,metric);
    cwgLine(ax,rx,av,ci,j,cwgMethodName(m,isAoA),true);
end
cwgXAxis(ax,rx);
cwgThreshold(ax,target,targetLabel);
cwgFinishAxis(ax,yl,[ttl ' (media e IC95%)'],pct);
legend(ax,'Location','eastoutside','Interpreter','none','FontSize',9);
cwgSave(f,output,stem);
end

function cwgO7(T,rx,output,pref)
% Reduccion de medias del error, no media de ratios por replica.
red = nan(size(rx));
cov = nan(size(rx));
for i = 1:numel(rx)
    [a,b,ok] = cwgPair(T,rx(i),2,10,15,'Mean_m');
    if ok && mean(a)>0, red(i) = 100*(1-mean(b)/mean(a)); end
    [cv,~] = cwgSeries(T,rx(i),2,15,'Coverage_pct');
    cov(i) = cv;
end
f = cwgNewFigure(1120,530);
cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
ax = subplot(1,2,1,'Parent',f); hold(ax,'on');
cwgLine(ax,rx,red,nan(size(red)),1,'Reduccion M15 respecto a M10',false);
cwgXAxis(ax,rx);
cwgThreshold(ax,30,'Objetivo O7 (30%)');
cwgFinishAxis(ax,'Reduccion del error medio (%)','O7: reduccion relativa en S2',false);
legend(ax,'Location','best','Interpreter','none');
ax = subplot(1,2,2,'Parent',f); hold(ax,'on');
cwgLine(ax,rx,cov,nan(size(cov)),2,'Cobertura M15',false);
cwgXAxis(ax,rx);
cwgThreshold(ax,95,'Cobertura minima (95%)');
cwgFinishAxis(ax,'Cobertura M15 (%)','O7: cobertura en S2',true);
legend(ax,'Location','best','Interpreter','none');
cwgSave(f,output,[pref '_O7_mejora_RSSI_S2']);
end

function cwgO8(T,rx,output,pref)
% Comparacion pareada por Replica dentro del MISMO ejecutable.
% IC95 de las diferencias M16-M15, no resta de dos IC independientes.
av = nan(size(rx));
ci = nan(size(rx));
for i = 1:numel(rx)
    [a,b,ok] = cwgPair(T,rx(i),2,15,16,'Global2m_pct');
    if ok, [av(i),ci(i)] = cwgStats(b-a); end
end
f = cwgNewFigure(1040,620);
cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
ax = axes('Parent',f); hold(ax,'on');
cwgLine(ax,rx,av,ci,1,'Diferencia M16 - M15 (IC95%)',true);
cwgXAxis(ax,rx);
cwgThreshold(ax,15,'Mejora minima O8 (15 pp)');
plot(ax,xlim(ax),[0 0],':','Color',[.35 .35 .35],'LineWidth',1.2, ...
    'DisplayName','Referencia 0 pp');
cwgFinishAxis(ax,'Mejora de precision global (pp)', ...
    'O8: mejora hibrida respecto a M15 en S2',false);
legend(ax,'Location','eastoutside','Interpreter','none');
cwgSave(f,output,[pref '_O8_mejora_hibrida_S2']);
end

function cwgDetector(T,rx,s,mm,output,pref)
% Solo metodos que implementan detector M3/M4. El CSV no contiene el
% tiempo de recuperacion individual requerido por O9, no se inventa.
f = cwgNewFigure(1100,580);
cleanup = onCleanup(@()cwgClose(f)); %#ok<NASGU>
metrics = {'Det_pct','FalseAlarms'};
targets = [95 .10];
yl = {'Reubicaciones detectadas (%)','Falsas alarmas por activo y ensayo'};
tlabels = {'Minimo 95%','Maximo 0,10'};
shortTitles = {'Deteccion','Falsas alarmas'};
for k = 1:2
    ax = subplot(1,2,k,'Parent',f); hold(ax,'on');
    for j = 1:numel(mm)
        [av,ci] = cwgSeries(T,rx,s,mm(j),metrics{k});
        cwgLine(ax,rx,av,ci,j,cwgMethodName(mm(j),true),true);
    end
    cwgXAxis(ax,rx);
    cwgThreshold(ax,targets(k),tlabels{k});
    cwgFinishAxis(ax,yl{k},sprintf('O9 parcial: %s, %s (IC95%%)', ...
        cwgScenarioName(s),shortTitles{k}),k==1);
    legend(ax,'Location','best','Interpreter','none','FontSize',9);
end
cwgSave(f,output,sprintf('%s_O9_deteccion_falsas_alarmas_S%d',pref,s));
end

function [a,b,ok] = cwgPair(T,N,s,mA,mB,metric)
iA = T.RX==N & T.Scenario==s & T.Method==mA;
iB = T.RX==N & T.Scenario==s & T.Method==mB;
[ra,ia] = sort(T.Replica(iA)); [rb,ib] = sort(T.Replica(iB));
z = T.(metric);
a = z(iA); a = a(ia);
b = z(iB); b = b(ib);
ok = ~isempty(ra) && isequal(ra,rb) && all(isfinite(a)) && all(isfinite(b));
if ~ok
    warning('GraficasCommon:ParesIncompletos', ...
        'RX=%d S%d M%d/M%d: replicas incompletas; punto omitido.',N,s,mA,mB);
end
end

function [av,ci] = cwgSeries(T,rx,s,m,metric)
av = nan(size(rx)); ci = nan(size(rx));
z = T.(metric);
for i = 1:numel(rx)
    ix = T.RX==rx(i) & T.Scenario==s & T.Method==m;
    [av(i),ci(i)] = cwgStats(z(ix));
end
end

function [av,ci] = cwgStats(z)
z = z(isfinite(z));
n = numel(z);
av = NaN; ci = NaN;
if n == 0, return; end
av = mean(z);
if n < 2, return; end
% Cuantil bilateral de Student: P(|t|>tcrit)=0.05.
% betaincinv es MATLAB base; no se necesita tinv de Statistics Toolbox.
df = n-1;
b = betaincinv(0.05,df/2,0.5);
tcrit = sqrt(df*(1/b-1));
ci = tcrit*std(z,0)/sqrt(n);
end

function cwgLine(ax,x,y,ci,j,label,withCI)
co = lines(7);
markers = {'o','s','d','^','v','>','<','p','h','x','+'};
styles = {'-','--',':','-.'};
c = co(mod(j-1,size(co,1))+1,:);
marker = markers{mod(j-1,numel(markers))+1};
ls = styles{mod(floor((j-1)/7),numel(styles))+1};
plot(ax,x,y,'Color',c,'LineStyle',ls,'Marker',marker, ...
    'LineWidth',1.55,'MarkerSize',5.5,'DisplayName',label);
if withCI
    good = isfinite(y) & isfinite(ci);
    if any(good)
        errorbar(ax,x(good),y(good),ci(good),ci(good), ...
            'Color',c,'LineStyle','none','LineWidth',1.0, ...
            'CapSize',5,'HandleVisibility','off');
    end
end
end

function cwgXAxis(ax,rx)
if numel(rx)==1
    xlim(ax,[rx(1)-1 rx(1)+1]); % un solo marcador, sin interpolacion
else
    pad = max(.3,.035*(rx(end)-rx(1)));
    xlim(ax,[rx(1)-pad rx(end)+pad]);
end
set(ax,'XTick',rx);
xlabel(ax,'Numero de receptores');
end

function cwgThreshold(ax,value,label)
plot(ax,xlim(ax),[value value],'k--','LineWidth',1.45,'DisplayName',label);
end

function cwgFinishAxis(ax,yl,ttl,pct)
ylabel(ax,yl); title(ax,ttl,'Interpreter','none','FontSize',12);
grid(ax,'on'); box(ax,'on');
set(ax,'FontSize',10,'GridAlpha',0.20);
if pct
    % No recortar los IC cuando, por ejemplo, n=2 (intervalos amplios).
    l = ylim(ax);
    ylim(ax,[min(0,l(1)) max(103,l(2))]);
end
end

function f = cwgNewFigure(w,h)
f = figure('Color','w','Visible','off','Units','pixels', ...
    'Position',[60 60 w h],'PaperPositionMode','auto');
end

function cwgSave(f,output,stem)
drawnow;
print(f,fullfile(output,[stem '.png']),'-dpng','-r300');
savefig(f,fullfile(output,[stem '.fig']));
end

function cwgClose(f)
if isgraphics(f,'figure'), close(f); end
end

function label = cwgScenarioName(s)
switch s
    case 1, label = 'S1 nominal';
    case 2, label = 'S2 mixto';
    case 3, label = 'S3 NLOS severo';
    otherwise, label = sprintf('S%d',s);
end
end

function label = cwgScenarioLegend(s)
switch s
    case 1, label = 'S1: rack 8.5 dB, sigmaP 1.5 dB';
    case 2, label = 'S2: rack 8.5 dB, sigmaP 3.0 dB';
    case 3, label = 'S3: rack 12.0 dB, sigmaP 3.0 dB';
    otherwise, label = sprintf('S%d',s);
end
end

function label = cwgMethodName(m,isAoA)
if isAoA
    names = {'M1 RANSAC-WLS','M2 Temporal','M3 Cambio simple','M4 FSM-Warehouse'};
else
    names = {'M1 WkNN diferencial','M2 Bayes instantaneo', ...
        'M3 Bayes temporal','M4 Bayes temporal + mapa', ...
        'M5 WkNN diferencial temporal','M6 WkNN seleccion robusta', ...
        'M7 WkNN temporal adaptativo','M8 Residuos robustos', ...
        'M9 Residuos + temporal','M10 Temporal adaptativo L2', ...
        'M11 RSSI','M12 RSSI','M13 RSSI','M14 RSSI','M15 RSSI robusto', ...
        'M16 Hibrido RSSI-AoA'};
end
if m>=1 && m<=numel(names) && m==round(m)
    label = names{m};
else
    label = sprintf('M%d',m);
end
end


%% === EVALUACION Y EXPORTACION O9 M16 (SOLO POSTPROCESADO) ===
function [AT,TT,RT] = cwo9Tablas(err,logO9,data,c,N,sc,rep,seed)
% Genera una fila por activo, una por instante y una por replica.
[n,K] = size(err);
kc = data.changeStep;
M = evaluarO9M16_common_2026(err,logO9.reset,logO9.evaluated,kc,c.dt);
key = repmat([N sc rep 16 seed],n,1);
AT = array2table([key (1:n)' repmat([kc M.Time_s(kc)],n,1) ...
    double(M.Detected) M.DetectionDelay_s M.FirstResetAfterChange_s ...
    M.FalseAlarms M.ExtraResetsInWindow M.NumResets M.RecoveryStep ...
    M.RecoveryDelay_s double(M.Recovered15) double(M.RecoveredEver) ...
    M.PostFail M.DetectorEvaluations M.ValidEstimates], ...
    'VariableNames',{'RX','Scenario','Replica','Method','Seed','Asset', ...
    'ChangeStep','ChangeTime_s','Detected','DetectionDelay_s', ...
    'FirstResetAfterChange_s','FalseAlarms','ExtraResetsInWindow','NumResets', ...
    'RecoveryStep','RecoveryDelay_s','Recovered15','RecoveredEver', ...
    'PostFailedEstimates','DetectorEvaluations','ValidEstimates'});
[asset,step] = ndgrid(1:n,1:K);
times = repmat(M.Time_s,n,1);
rel = repmat(M.RelativeTime_s,n,1);
window = repmat(M.DetectionWindow,n,1);
TX = data.truth(:,:,1); TY = data.truth(:,:,2);
EX = logO9.pos(:,:,1); EY = logO9.pos(:,:,2);
TT = array2table([repmat([N sc rep 16 seed],n*K,1) asset(:) step(:) ...
    times(:) rel(:) TX(:) TY(:) EX(:) EY(:) err(:) ...
    double(M.Valid(:)) double(M.Good(:)) double(logO9.evaluated(:)) ...
    double(logO9.reset(:)) double(window(:)) double(M.FalseAlarm(:))], ...
    'VariableNames',{'RX','Scenario','Replica','Method','Seed','Asset','Step', ...
    'Time_s','TimeFromChange_s','TruthX_m','TruthY_m','EstimateX_m','EstimateY_m', ...
    'Error_m','Valid','Within2m','DetectorEvaluated','Reset','DetectionWindow','FalseAlarm'});
D=sum(M.Detected); FA=sum(M.FalseAlarms);
R15=sum(M.Recovered15); Rall=sum(M.RecoveredEver);
PD=100*D/n; MFA=FA/n; PR=100*R15/n;
RT=array2table([N sc rep 16 seed n D FA R15 Rall PD MFA PR ...
    cwo9Median(M.DetectionDelay_s) cwo9Median(M.RecoveryDelay_s) ...
    double(PD>=95 && MFA<=.10 && PR>=90)], ...
    'VariableNames',{'RX','Scenario','Replica','Method','Seed','Cases', ...
    'Detected_n','FalseAlarms_n','Recovered15_n','RecoveredEver_n', ...
    'Detection_pct','FalseAlarms_per_asset','Recovery15_pct', ...
    'MedianDetection_s_Accepted','MedianRecovery_s_Ever','O9_PointPass'});
end

function v = cwo9Median(x)
x = x(isfinite(x));
v = NaN;
if ~isempty(x), v = median(x); end
end

function cwo9Export(assets, traces, replicas, c, T)
% Los resultados O1/O2 y el MAT original ya estan guardados.
% No se modifica su esquema, ni se sobrescriben los archivos preexistentes
% de otras campanas. Los nuevos registros se escriben en una subcarpeta O9.
AT = vertcat(assets{:});
TT = vertcat(traces{:});
RT = vertcat(replicas{:});
AT = sortrows(AT,{'RX','Scenario','Replica','Asset'});
TT = sortrows(TT,{'RX','Scenario','Replica','Asset','Step'});
RT = sortrows(RT,{'RX','Scenario','Replica'});
assert(height(AT)==sum(RT.Cases),'O9: numero de activos inconsistente.');
assert(height(TT)==height(AT)*c.T,'O9: numero de instantes inconsistente.');
assert(sum(AT.Detected)==sum(RT.Detected_n),'O9: detecciones inconsistentes.');
assert(sum(AT.FalseAlarms)==sum(RT.FalseAlarms_n),'O9: alarmas inconsistentes.');
assert(sum(AT.Recovered15)==sum(RT.Recovered15_n),'O9: recuperaciones inconsistentes.');
% Verificacion independiente: la traza M16 debe reproducir los indicadores
% del CSV original (misma ejecucion, sin cambios en el estimador).
baseT=T(T.Method==16,:);
assert(height(baseT)==height(RT),'O9: numero de replicas M16 inconsistente.');
for j=1:height(RT)
    ix=TT.RX==RT.RX(j) & TT.Scenario==RT.Scenario(j) & TT.Replica==RT.Replica(j);
    q=TT(ix,:); b=q.TimeFromChange_s<0; a=q.TimeFromChange_s>=0;
    k=baseT.RX==RT.RX(j) & baseT.Scenario==RT.Scenario(j) & baseT.Replica==RT.Replica(j);
    expected=[100*mean(q.Valid) 100*mean(q.Within2m) ...
        100*mean(q.Within2m(b)) 100*mean(q.Within2m(a))];
    original=baseT{k,{'Coverage_pct','Global2m_pct','Before_pct','After_pct'}};
    assert(isequal(size(original),[1 4]) && all(abs(expected-original)<1e-9), ...
        'O9: la traza no reproduce las metricas M16 de la replica.');
end

rx = unique(RT.RX).'; scenarios = unique(RT.Scenario).';
rows = [];
for N=rx
    for s=scenarios
        q=RT(RT.RX==N & RT.Scenario==s,:);
        if isempty(q), continue; end
        a=AT(AT.RX==N & AT.Scenario==s,:);
        n=sum(q.Cases); D=sum(q.Detected_n); FA=sum(q.FalseAlarms_n);
        R=sum(q.Recovered15_n); Rall=sum(q.RecoveredEver_n);
        PD=100*D/n; MFA=FA/n; PR=100*R/n;
        % IC95 sobre las replicas (media no ponderada de las tasas por replica).
        % Los modos originales tienen nTest constante por replica, por lo que
        % media por replica y proporcion global agregada coinciden.
        [md,hd]=cwgStats(q.Detection_pct);
        [mf,hf]=cwgStats(q.FalseAlarms_per_asset);
        [mr,hr]=cwgStats(q.Recovery15_pct);
        rows=[rows; N s 16 height(q) n D FA R Rall PD MFA PR ...
            md-hd md+hd mf-hf mf+hf mr-hr mr+hr ...
            cwo9Median(a.DetectionDelay_s) cwo9Median(a.RecoveryDelay_s) ...
            double(PD>=95) double(MFA<=.10) double(PR>=90) ...
            double(PD>=95 && MFA<=.10 && PR>=90)]; %#ok<AGROW>
    end
end
ST=array2table(rows,'VariableNames',{'RX','Scenario','Method','Replicas','Cases', ...
    'Detected_n','FalseAlarms_n','Recovered15_n','RecoveredEver_n', ...
    'Detection_pct','FalseAlarms_per_asset','Recovery15_pct', ...
    'Detection_IC95_low','Detection_IC95_high','FalseAlarms_IC95_low','FalseAlarms_IC95_high', ...
    'Recovery15_IC95_low','Recovery15_IC95_high', ...
    'MedianDetection_s_Accepted','MedianRecovery_s_Ever', ...
    'PassDetection','PassFalseAlarms','PassRecovery15','O9_PointPass'});

folder=fullfile(c.out,'O9');
if ~exist(folder,'dir'), mkdir(folder); end
writetable(TT,fullfile(folder,'rssi_common_O9_M16_trazas.csv'));
writetable(AT,fullfile(folder,'rssi_common_O9_M16_activos.csv'));
writetable(RT,fullfile(folder,'rssi_common_O9_M16_replicas.csv'));
writetable(ST,fullfile(folder,'rssi_common_O9_M16_resumen.csv'));
O9config=struct('Metodo',16,'UmbralError_m',2,'VentanaDeteccion_s',[0 10], ...
    'TiempoRecuperacionMax_s',15,'DeteccionMin_pct',95, ...
    'FalsasAlarmasMaxPorActivo',.10,'RecuperacionMin_pct',90, ...
    'DefinicionAlarma','reset adaptativo existente de M16', ...
    'DefinicionFA','todos los resets fuera de la ventana de deteccion', ...
    'DefinicionRecuperacion','segunda estimacion del primer par consecutivo valido desde el cambio real');
save(fullfile(folder,'rssi_common_O9_M16_resultados.mat'),'TT','AT','RT','ST','O9config','c');

fprintf('\n=== O9 M16: evaluacion en reloj discreto de la simulacion ===\n');
for k=1:height(ST)
    fprintf('RX=%d S%d: deteccion %.2f%% | FA %.3f/activo | recuperacion <=15 s %.2f%% | O9 puntual=%d\n', ...
        ST.RX(k),ST.Scenario(k),ST.Detection_pct(k),ST.FalseAlarms_per_asset(k), ...
        ST.Recovery15_pct(k),ST.O9_PointPass(k));
end
fprintf('Resultados O9 guardados en: %s\n',folder);
try
    cwo9Graficas(AT,RT,c);
catch ME
    warning('O9M16:Graficas','Datos O9 guardados; error al exportar graficas: %s',ME.message);
end
end

function cwo9Graficas(AT,RT,c)
out=fullfile(c.out,'graficas');
if ~exist(out,'dir'), mkdir(out); end
rx=unique(RT.RX).'; sc=unique(RT.Scenario).';
metrics={'Detection_pct','FalseAlarms_per_asset','Recovery15_pct'};
limits=[95 .10 90];
yl={'Deteccion (%)','Falsas alarmas por activo y ensayo','Recuperacion en <=15 s (%)'};
thresholds={'Minimo 95%','Maximo 0,10','Minimo 90%'};
ttl={'Deteccion de reubicaciones','Falsas alarmas','Recuperacion de precision'};
for s=sc
    f=cwgNewFigure(1170,850);
    cleanup=onCleanup(@()cwgClose(f)); %#ok<NASGU>
    for k=1:3
        ax=subplot(3,1,k,'Parent',f); hold(ax,'on');
        av=nan(size(rx)); ci=nan(size(rx));
        for j=1:numel(rx)
            q=RT.RX==rx(j) & RT.Scenario==s;
            z=RT.(metrics{k});
            [av(j),ci(j)]=cwgStats(z(q));
        end
        cwgLine(ax,rx,av,ci,k,'M16: media e IC95%',true);
        cwgXAxis(ax,rx);
        cwgThreshold(ax,limits(k),thresholds{k});
        cwgFinishAxis(ax,yl{k},sprintf('O9 M16 - %s: %s',cwgScenarioName(s),ttl{k}),k~=2);
        legend(ax,'Location','eastoutside','Interpreter','none');
    end
    cwgSave(f,out,sprintf('rssi_common_O9_M16_S%d',s));
    clear cleanup

    % CDF empirica incondicional: denominador TODOS los casos, incluidos
    % los no recuperados (no sube artificialmente a 100%).
    f=cwgNewFigure(1050,620);
    cleanup=onCleanup(@()cwgClose(f)); %#ok<NASGU>
    ax=axes('Parent',f); hold(ax,'on');
    co=lines(max(1,numel(rx)));
    for j=1:numel(rx)
        a=AT(AT.RX==rx(j) & AT.Scenario==s,:);
        if isempty(a), continue; end
        delay=a.RecoveryDelay_s;
        observed=delay(isfinite(delay));
        % Incluir 15 s y el ultimo instante simulado del tramo posterior.
        % La CDF permanece plana despues de la ultima recuperacion.
        last=max([15; (c.T-max(a.ChangeStep))*c.dt; observed]);
        x=unique([0; observed; 15; last]).';
        y=zeros(size(x));
        for k=1:numel(x), y(k)=100*sum(isfinite(delay) & delay<=x(k))/height(a); end
        stairs(ax,x,y,'Color',co(j,:),'LineWidth',1.6, ...
            'DisplayName',sprintf('%d RX',rx(j)));
    end
    grid(ax,'on'); box(ax,'on');
    ylim(ax,[0 103]); xl=xlim(ax); xlim(ax,[0 max(16,xl(2))]);
    plot(ax,xlim(ax),[90 90],'k--','LineWidth',1.4,'DisplayName','Minimo 90%');
    plot(ax,[15 15],ylim(ax),'k:','LineWidth',1.4,'DisplayName','Limite 15 s');
    xlabel(ax,'Tiempo desde la reubicacion (s)');
    ylabel(ax,'Casos recuperados acumulados (%)');
    title(ax,sprintf('O9 M16 - %s: recuperacion acumulada (todos los casos)',cwgScenarioName(s)), ...
        'Interpreter','none','FontSize',12);
    set(ax,'FontSize',10);
    legend(ax,'Location','eastoutside','Interpreter','none');
    cwgSave(f,out,sprintf('rssi_common_O9_M16_CDF_recuperacion_S%d',s));
    clear cleanup
end
end

function M = evaluarO9M16_common_2026(err, reset, evaluated, changeStep, dt)
% Evaluacion OFFLINE del detector existente de M16. No ejecuta ni ajusta M16.
% reset: eventos reales de reinicio adaptativo del algoritmo.
% evaluated: el detector dispuso del minimo numero de RX en ese instante.
% La ventana de deteccion (0..10 s inclusivos) coincide con AoA M4
% (instantes changeStep..changeStep+2 cuando dt=5 s).
% La recuperacion se mide desde el cambio REAL, no desde una alarma.
% Los casos no evaluados/no recuperados permanecen en los denominadores.
[n,K] = size(err);
assert(isnumeric(err) && isreal(err) && n>0 && K>1,'Matriz de error invalida.');
assert(islogical(reset) && isequal(size(reset),[n K]),'Mascara reset invalida.');
assert(islogical(evaluated) && isequal(size(evaluated),[n K]),'Mascara evaluated invalida.');
assert(~any(reset(:) & ~evaluated(:)),'Un reset requiere evaluacion del detector.');
assert(isscalar(changeStep) && isfinite(changeStep) && changeStep==fix(changeStep) && changeStep>=1 && changeStep<K, ...
    'Instante de cambio invalido.');
assert(isscalar(dt) && isfinite(dt) && dt>0,'Periodo temporal invalido.');

t = (0:K-1)*dt;
relative = t-t(changeStep);
tol = 1e-9;
detectWindow = relative>=-tol & relative<=10+tol;
post = (1:K)>=changeStep;
valid = isfinite(err) & err>=0;
good = valid & err<=2;
M.Time_s = t;
M.RelativeTime_s = relative;
M.DetectionWindow = detectWindow;
M.Valid = valid;
M.Good = good;
M.FalseAlarm = reset & repmat(~detectWindow,n,1);
M.NumResets = sum(reset,2);
M.FalseAlarms = sum(M.FalseAlarm,2);
M.ExtraResetsInWindow = max(0,sum(reset(:,detectWindow),2)-1);
M.DetectorEvaluations = sum(evaluated,2);
M.ValidEstimates = sum(valid,2);
M.PostFail = sum(~good(:,post),2);
M.Detected = false(n,1);
M.DetectionDelay_s = nan(n,1);
M.FirstResetAfterChange_s = nan(n,1);
M.RecoveryStep = nan(n,1);
M.RecoveryDelay_s = nan(n,1);
M.RecoveredEver = false(n,1);
M.Recovered15 = false(n,1);
for i=1:n
    k = find(reset(i,:) & detectWindow,1,'first');
    if ~isempty(k)
        M.Detected(i)=true;
        M.DetectionDelay_s(i)=relative(k);
    end
    k = find(reset(i,:) & post,1,'first');
    if ~isempty(k), M.FirstResetAfterChange_s(i)=relative(k); end
    % Dos estimaciones consecutivas, ambas posteriores o simultaneas al
    % cambio. Una observacion perdida / invalida rompe la consecutividad.
    pair = good(i,changeStep:K-1) & good(i,changeStep+1:K);
    j = find(pair,1,'first');
    if ~isempty(j)
        k = changeStep+j; % indice de la SEGUNDA estimacion del primer par
        M.RecoveryStep(i)=k;
        M.RecoveryDelay_s(i)=relative(k);
        M.RecoveredEver(i)=true;
        M.Recovered15(i)=relative(k)<=15+tol;
    end
end
end
