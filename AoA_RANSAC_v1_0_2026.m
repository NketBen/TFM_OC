function AoA_RANSAC_v1_0_2026()
% V1.0: AoA RANSAC con Ray-Casting Direccional, Ponderacion Geometrica WLS
% y Detector de Reubicacion Secuencial de Estado Finito.
% Comparacion pareada, validacion independiente y prueba independiente.
% MATLAB R2018b o posterior. Sin toolboxes obligatorias.
clc; close all;

c.W = 60; 
c.H = 40; 
c.dt = 5; 
c.nRx = [12 14 15 16 18 20];
c.shapes = [4 3; 7 2; 5 3; 4 4; 6 3; 5 4];
c.nRep = 5; 
c.nVal = 80; 
c.nTest = 180; 
c.K = 24; 
c.changeAt = 13;
c.minChange = 5; 
c.falseWindow = 2;
c.maxRange = 85; 
c.minRx = 3; 
c.nTrials = 65; 
c.maxIter = 7;
c.oriStd = 0.8; 
c.temporalWindow = 5; 
c.changeThreshold = 2.5;

c.names = {'Nominal (LOS dominante)', 'Mixto (Racks industriales)', 'NLOS_severo'};
% [fraction_LOS, sigma_LOS_deg, sigma_NLOS_deg, bias_NLOS_deg, dropout]
c.channel = [
    0.85, 2.0,  7.0,  5.0, 0.03;   % Escenario 1: Nominal
    0.55, 2.5, 10.0,  9.0, 0.10;   % Escenario 2: Mixto
    0.25, 3.5, 15.0, 14.0, 0.22    % Escenario 3: NLOS severo
];

c.methods = {'RANSAC Direccional', 'RANSACTemporal', 'RANSACCambioV10', 'RANSACDetectorV10'};
root = fullfile('results', 'v10'); 
if ~exist(root, 'dir'), mkdir(root); end

rows = zeros(numel(c.nRx) * 3 * c.nRep * 4, 21); 
r = 0;

fprintf('=========================================================================\n');
fprintf('V10 AoA RANSAC Optimizado | Barrido N=[%s] | dt=%g s | %d replicas\n', num2str(c.nRx), c.dt, c.nRep);
fprintf('=========================================================================\n');

for s = 1:3
    for j = 1:numel(c.nRx)
        N = c.nRx(j); 
        A = anchors(c, c.shapes(j, :));
        
        for rep = 1:c.nRep
            rng(230000 + 10000*s + 100*j + rep, 'twister');
            val  = makeData(c, A, c.channel(s, :), c.nVal);
            test = makeData(c, A, c.channel(s, :), c.nTest);
            
            % Precomputo RANSAC optimizado (Ray-Casting + WLS geometrico)
            rng(800000 + 10000*s + 100*j + rep, 'twister');
            val.raw = precomputeRaw(c, A, val, 7);
            
            rng(900000 + 10000*s + 100*j + rep, 'twister');
            test.raw = precomputeRaw(c, A, test, 7);
            
            % Umbral angular RANSAC fijado a priori (7 grados)
            bestThr = 7;
            
            % Calibracion del detector sobre conjunto de validacion independiente
            bestScore = -inf; 
            bestGate = 3; 
            bestConfirm = 2; 
            bestRef = 4;
            
            for gate = [2.5, 4.0, 6.0]
                for confirmations = [2, 3]
                    for refLen = [3, 5]
                        rv = evaluate(c, A, val, 4, bestThr, gate, confirmations, refLen);
                        score = mean(rv.valid(:) & rv.err(:) <= 2) + ...
                                0.05 * mean(rv.detected) - 0.015 * mean(rv.falseAlarms);
                        if score > bestScore
                            bestScore = score; 
                            bestGate = gate; 
                            bestConfirm = confirmations; 
                            bestRef = refLen;
                        end
                    end
                end
            end
            
            % Evaluacion sobre el conjunto de test independiente
            for m = 1:4
                res = evaluate(c, A, test, m, bestThr, bestGate, bestConfirm, bestRef);
                ee = res.err(res.valid);
                if isempty(ee)
                    mu = NaN; rm = NaN; p90 = NaN;
                else
                    mu = mean(ee); 
                    rm = sqrt(mean(ee.^2)); 
                    p90 = percentile90(ee);
                end
                
                p2  = 100 * mean(res.valid(:) & res.err(:) <= 2);
                cov = 100 * mean(res.valid(:));
                
                before  = res.valid(:, 1:c.changeAt-1) & res.err(:, 1:c.changeAt-1) <= 2;
                after   = res.valid(:, c.changeAt:end) & res.err(:, c.changeAt:end) <= 2;
                pBefore = 100 * mean(before(:)); 
                pAfter  = 100 * mean(after(:));
                
                delay = nan(c.nTest, 1);
                for t = 1:c.nTest
                    ix = find(res.valid(t, c.changeAt:end) & res.err(t, c.changeAt:end) <= 2, 1, 'first');
                    if ~isempty(ix), delay(t) = (ix - 1) * c.dt; end
                end
                detection = 100 * mean(isfinite(delay));
                if any(isfinite(delay)), meanDelay = mean(delay(isfinite(delay))); else, meanDelay = NaN; end
                
                detPct = 100 * mean(res.detected);
                detDelay = res.detectionDelay(isfinite(res.detectionDelay));
                if isempty(detDelay), detMean = NaN; else, detMean = mean(detDelay); end
                
                r = r + 1;
                rows(r, :) = [N, s, rep, m, mu, rm, p90, p2, cov, pBefore, pAfter, ...
                              detection, meanDelay, bestThr, bestGate, bestConfirm, ...
                              mean(res.alarms), detPct, mean(res.falseAlarms), detMean, bestRef];
            end
        end
        
        sel = rows(1:r, :);
        sel = sel(sel(:, 1) == N & sel(:, 2) == s & sel(:, 4) == 4, :);
        fprintf('%-25s N=%2d: M4 P(e<=2m)=%5.2f%% (P90=%.2fm, reposo=%5.2f%%, tras cambio=%5.2f%%)\n', ...
            c.names{s}, N, mean(sel(:, 8)), mean(sel(:, 7)), mean(sel(:, 10)), mean(sel(:, 11)));
    end
end

names = {'Receptores', 'Escenario', 'Replica', 'Metodo', 'ErrorMedio_m', 'RMSE_m', 'P90_m', ...
         'PctLE2mGlobal', 'CoberturaPct', 'PctLE2mAntes', 'PctLE2mDespues', ...
         'RecuperacionPct', 'DemoraRecuperacion_s', 'RansacUmbralDeg', ...
         'UmbralCambio_m', 'Confirmaciones', 'AlarmasPorActivo', ...
         'CambiosDetectadosPct', 'FalsasAlarmasPorActivo', 'DemoraDeteccion_s', 'LongitudReferencia'};
T = array2table(rows(1:r, :), 'VariableNames', names);
writetable(T, fullfile(root, 'v10_por_replica.csv'));
save(fullfile(root, 'v10_resultados.mat'), 'T', 'c');

% Evaluacion PEC2: M4 AoA, resultados independientes y modelos analiticos.
v10objetivosPEC2(c, T, root);

%% Grafica 1: Escenario Nominal
figure('Color', 'w', 'Name', 'V10 AoA Nominal'); hold on;
co = lines(4);
for m = 1:4
    y = zeros(1, numel(c.nRx)); lo = y; hi = y;
    for j = 1:numel(c.nRx)
        x = T.PctLE2mGlobal(T.Receptores == c.nRx(j) & T.Escenario == 1 & T.Metodo == m);
        y(j) = mean(x); lo(j) = min(x); hi(j) = max(x);
    end
    errorbar(c.nRx, y, y - lo, hi - y, '-o', 'LineWidth', 1.5, 'Color', co(m, :), 'DisplayName', c.methods{m});
end
plot([12, 20], [90, 90], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Objetivo O2 (90%)');
grid on; xlabel('Numero de receptores AoA'); ylabel('P(error <= 2 m) global (%)');
title('V10: AoA y RANSAC Direccional, Escenario Nominal');
legend('Location', 'best');
saveas(gcf, fullfile(root, 'v10_barrido_nominal.png'));

%% Grafica 2: Sensibilidad NLOS (Metodo 4)
figure('Color', 'w', 'Name', 'V10 Sensibilidad NLOS'); hold on;
colorsNLOS = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125];
for s = 1:3
    y = zeros(size(c.nRx));
    for j = 1:numel(c.nRx)
        y(j) = mean(T.PctLE2mGlobal(T.Receptores == c.nRx(j) & T.Escenario == s & T.Metodo == 4));
    end
    plot(c.nRx, y, '-s', 'LineWidth', 1.8, 'Color', colorsNLOS(s, :), 'DisplayName', c.names{s});
end
plot([12, 20], [90, 90], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Objetivo O2 (90%)');
grid on; xlabel('Numero de receptores AoA'); ylabel('P(error <= 2 m) global (%)');
title('V10: Detector Secuencial, Sensibilidad NLOS');
legend('Location', 'best');
saveas(gcf, fullfile(root, 'v10_sensibilidad_NLOS.png'));

%% Grafica 3: Rendimiento Tras Cambio de Ubicacion
figure('Color', 'w', 'Name', 'V10 Tras Cambio'); hold on;
for m = [1, 2, 4]
    y = zeros(size(c.nRx));
    for j = 1:numel(c.nRx)
        y(j) = mean(T.PctLE2mDespues(T.Receptores == c.nRx(j) & T.Escenario == 1 & T.Metodo == m));
    end
    plot(c.nRx, y, '-o', 'LineWidth', 1.5, 'DisplayName', c.methods{m});
end
plot([12, 20], [90, 90], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Objetivo O2 (90%)');
grid on; xlabel('Numero de receptores AoA'); ylabel('P(error <= 2 m) tras reubicacion (%)');
title('V10: Rendimiento Post-Reubicacion (Escenario Nominal)');
legend('Location', 'best');
saveas(gcf, fullfile(root, 'v10_tras_cambio.png'));

fprintf('\nSimulacion finalizada. Resultados guardados en %s\n', root);
end

%% Generacion de Receptores
function A = anchors(c, shape)
[x, y] = meshgrid(linspace(2, c.W - 2, shape(1)), linspace(2, c.H - 2, shape(2)));
A = [x(:), y(:)];
end

%% Generacion de Datos AoA con Ruido y Deriva
function d = makeData(c, A, ch, nTags)
N = size(A, 1); 
K = c.K;
d.truth  = nan(nTags, K, 2); 
d.angles = nan(nTags, K, N); 
d.mask   = false(nTags, K, N);
ori = c.oriStd * randn(1, N); 

for t = 1:nTags
    p0 = [3 + (c.W - 6)*rand, 3 + (c.H - 6)*rand];
    p1 = p0;
    while norm(p1 - p0) < 5
        p1 = [3 + (c.W - 6)*rand, 3 + (c.H - 6)*rand];
    end
    
    los0 = rand(1, N) < ch(1); 
    los1 = rand(1, N) < ch(1);
    sig0 = ch(3) * ones(1, N); sig0(los0) = ch(2);
    sig1 = ch(3) * ones(1, N); sig1(los1) = ch(2);
    bias0 = ch(4) * randn(1, N) .* (~los0) + ori;
    bias1 = ch(4) * randn(1, N) .* (~los1) + ori;
    drift = zeros(1, N);
    
    for k = 1:K
        if k < c.changeAt
            p = p0; sig = sig0; bias = bias0;
        else
            p = p1; sig = sig1; bias = bias1;
        end
        d.truth(t, k, :) = reshape(p, 1, 1, 2);
        dx = p(1) - A(:, 1); 
        dy = p(2) - A(:, 2);
        theta = atan2d(dy, dx)';
        drift = 0.8 * drift + sqrt(1 - 0.8^2) * 0.45 .* sig .* randn(1, N);
        z = wrap180(theta + bias + drift + 0.65 .* sig .* randn(1, N));
        available = (rand(1, N) > ch(5)) & (hypot(dx, dy)' < c.maxRange);
        d.angles(t, k, :) = reshape(z, 1, 1, N);
        d.mask(t, k, :) = reshape(available, 1, 1, N);
    end
end
end

%% Precomputo RANSAC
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

%% OBJETIVOS PEC2 O1-O6: AoA V26 M4
function v10objetivosPEC2(c,T,root)
% O1/O2 proceden de test AoA independiente. O3-O6 son modelos analiticos
% parametrizados y NO mediciones de 5G, baterias o gateway reales.
% IMPORTANTE: para N=12 y N=20 se usan las mismas configuraciones que
% en el barrido AoA. El modelo AoA no equivale al modelo espacial RSSI.

p = struct();
p.beacon_s = 5;
p.air_ms = 5;
p.edgeAoA_ms = 18; % HIPOTESIS: 12 ms base + 6 ms DOA/RANSAC
p.transport5G_ms = 55;
p.wms_ms = 10;
p.gatewayCapacity_msg_s = 1800; % HIPOTESIS, no benchmark de hardware
p.tagsNominal = 1000;
p.tagsMax = 5000;
p.battery_mAh = 2000;
p.usableBatteryFraction = 0.80;
p.currentAverage_mA = 0.035;
p.sleepCurrent_mA = 0.015;
p.chargePerBeacon_mAh = (p.currentAverage_mA-p.sleepCurrent_mA)*p.beacon_s/3600;
p.beaconSweep_s = [1 2 5 10 15 20 30];
p.tagsSweep = [100 500 1000 2000 3000 4000 5000];

latency_s = (p.air_ms+p.edgeAoA_ms+p.transport5G_ms+p.wms_ms)/1000;
updateMean_s = p.beacon_s/2+latency_s;
lifeYears = p.battery_mAh*p.usableBatteryFraction/p.currentAverage_mA/24/365.25;
rhoMax = (p.tagsMax/p.beacon_s)/p.gatewayCapacity_msg_s;

% IC95 sobre replicas independientes (n=5): t_(0.975,4)=2.776445.
% No se tratan los 24 instantes del mismo activo como independientes.
tcrit = 2.7764451051977987;
configs = [12 16 20];
summary = zeros(numel(configs)*3,10); rr=0;
for s=1:3
    for j=1:numel(configs)
        N=configs(j);
        ix = T.Receptores==N & T.Escenario==s & T.Metodo==4;
        q=T.PctLE2mGlobal(ix); cov=T.CoberturaPct(ix);
        if isempty(q), error('Faltan replicas AoA: escenario %d, N=%d',s,N); end
        nq=numel(q);
        if nq<2, error('Se necesitan >=2 replicas para IC95'); end
        ciQ=tcrit*std(q)/sqrt(nq);
        ciCov=tcrit*std(cov)/sqrt(nq);
        rr=rr+1;
        summary(rr,:)=[N,s,nq,mean(cov),max(0,mean(cov)-ciCov), ...
            min(100,mean(cov)+ciCov),mean(q),max(0,mean(q)-ciQ), ...
            min(100,mean(q)+ciQ),mean(T.P90_m(ix))];
    end
end
S=array2table(summary,'VariableNames',{'Receptores','Escenario','Replicas', ...
    'CoberturaMedia','CoberturaIC95Inf','CoberturaIC95Sup', ...
    'P2mGlobalMedia','P2mIC95Inf','P2mIC95Sup','P90Media_m'});
writetable(S,fullfile(root,'v10_resumen_IC95_M4.csv'));

% O1/O2: reportar configuracion nominal N=12 y alternativas N=16,20.
% El criterio de PEC2 aplica al escenario nominal (s=1).
R=cell(numel(configs)*6,9); rr=0;
for j=1:numel(configs)
    N=configs(j);
    ix=S.Receptores==N & S.Escenario==1;
    values=[S.CoberturaMedia(ix),S.P2mGlobalMedia(ix), ...
        latency_s,updateMean_s,lifeYears,rhoMax];
    low=[S.CoberturaIC95Inf(ix),S.P2mIC95Inf(ix),NaN,NaN,NaN,NaN];
    limits=[95,90,1,5,1,1];
    units={'%','%','s','s','anios','adimensional'};
    origin={'Simulacion AoA M4','Simulacion AoA M4','Modelo analitico', ...
        'Modelo analitico','Modelo energetico','Modelo de cola'};
    for k=1:6
        rr=rr+1;
        if k==3 || k==6, pass=values(k)<limits(k);
        elseif k==4, pass=values(k)<=limits(k);
        else, pass=values(k)>=limits(k); end
        if k<=2, reinforced=low(k)>=limits(k); else, reinforced=false; end
        R(rr,:)={N,sprintf('O%d',k),values(k),limits(k),units{k}, ...
            origin{k},pass,low(k),reinforced};
    end
end
K=cell2table(R,'VariableNames',{'Receptores','Objetivo','Valor','Umbral', ...
    'Unidad','Origen','Cumple','IC95Inferior','CumpleIC95Reforzado'});
writetable(K,fullfile(root,'v10_objetivos_PEC2_O1_O6.csv'));

% E2/E4: analisis de sensibilidad de etiquetas y periodo de beacon.
EE=zeros(numel(p.tagsSweep)*numel(p.beaconSweep_s),8); ii=0;
for b=p.beaconSweep_s
    current_mA=p.sleepCurrent_mA+3600*p.chargePerBeacon_mAh/b;
    years=p.battery_mAh*p.usableBatteryFraction/current_mA/24/365.25;
    for tags=p.tagsSweep
        arrival=tags/b;
        rho=arrival/p.gatewayCapacity_msg_s;
        ii=ii+1;
        EE(ii,:)=[tags,b,arrival,p.gatewayCapacity_msg_s,rho, ...
            b/2+latency_s,current_mA,years];
    end
end
E=array2table(EE,'VariableNames',{'Etiquetas','Beacon_s','Lambda_msg_s', ...
    'Mu_msg_s','Rho','ActualizacionMedia_s','CorrienteMedia_mA','Autonomia_anios'});
writetable(E,fullfile(root,'v10_sensibilidad_E2_E4.csv'));

fid=fopen(fullfile(root,'v10_hipotesis_O3_O6.txt'),'w');
if fid<0, error('No se pudo crear archivo de hipotesis'); end
fprintf(fid,'AoA V10 - O3-O6: MODELOS ANALITICOS; NO VALIDACION EXPERIMENTAL.\n');
fprintf(fid,'Latencia: aire %.2f ms, edge AoA %.2f ms, 5G %.2f ms, WMS %.2f ms.\n', ...
    p.air_ms,p.edgeAoA_ms,p.transport5G_ms,p.wms_ms);
fprintf(fid,'Capacidad gateway asumida %.0f mensajes/s; 5000 etiquetas, beacon %.1f s.\n', ...
    p.gatewayCapacity_msg_s,p.beacon_s);
fprintf(fid,'Bateria %.0f mAh; fraccion util %.2f; I media %.4f mA; I reposo %.4f mA.\n', ...
    p.battery_mAh,p.usableBatteryFraction,p.currentAverage_mA,p.sleepCurrent_mA);
fprintf(fid,'O4 Tb/2+TE2E es tiempo medio de espera para evento aleatorio, NO intervalo maximo.\n');
fprintf(fid,'O5 no incluye degradacion termica, curva de descarga ni potencia adicional de etiquetas.\n');
fprintf(fid,'O6 rho=lambda/mu supone capacidad de servicio constante; no modela colisiones ni jitter.\n');
fprintf(fid,'O1/O2 IC95 calculado entre 5 replicas con t de Student; resultados condicionados al simulador.\n');
fprintf(fid,'AoA usa posiciones uniformes y probabilidades LOS; RSSI usa posiciones concentradas cerca de racks.\n');
fprintf(fid,'E2/E4 son barridos analiticos; E1/E3/E5/E6 corresponden a simulacion AoA.\n');
fclose(fid);

fprintf('\n===== PEC2 O1-O6 - AoA V10 M4, ESCENARIO NOMINAL =====\n');
for j=1:height(K)
    fprintf('N=%2d %s: %.4f %s (umbral %.3f) -> cumple=%d [%s]\n', ...
        K.Receptores(j),K.Objetivo{j},K.Valor(j),K.Unidad{j}, ...
        K.Umbral(j),K.Cumple(j),K.Origen{j});
end
fprintf('O3-O6: resultados hipoteticos de modelos analiticos, NO mediciones.\n');
end
