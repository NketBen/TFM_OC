function RSSI_fingerprinting_v1_0_2026()
% V1_2026 - RFID activo: NLOS geometrico + activos cuasiestaticos.
% M10 Definitivo con distancia L2 en espacio de senal diferencial +
% detector agil de reubicacion CUSUM.
% El cumplimiento de todos objetivos se decide exclusivamente a partir de resultados de test.
% Las muestras temporales de un mismo activo NO se consideran independientes.
% Debe utilizar MATLAB R2018b o posterior. Sin toolboxes obligatorias.
clc; close all;
c = v10config();
if ~exist(c.out,'dir'), mkdir(c.out); end
fprintf('V1_0 RSSI_fingerprinting | Barrido [12 14 15 16 18 20] | dt=%g s | %d replicas\n', c.dt, c.reps);

rows = zeros(0,24); 
savedExample = false;

for si = 1:size(c.anchors, 1)
    N  = c.anchors(si, 1); 
    nx = c.anchors(si, 2); 
    ny = c.anchors(si, 3);
    [ax, ay] = meshgrid(linspace(6, 54, nx), linspace(5, 35, ny)); 
    A = [ax(:), ay(:)];
    
    [candidates, priorBase] = v10grid(c);
    map = v10meanRSSI(candidates, A, c.racks, c.nMap, c.rackMap, c.PL0);
    
    for sc = 1:size(c.scenarios, 1)
        rackReal     = c.scenarios(sc, 1); 
        sigmaPersist = c.scenarios(sc, 2);
        
        % Validacion independiente: Seleccion de parametros sin contaminar test
        val = v10observations(c, A, rackReal, sigmaPersist, 1000 + 100*si + sc, c.nVal);
        best = -Inf; 
        selected = [7, 0.7, 3, 0.5];
        
        for threshold = [5, 7.5]
            for priorWeight = [0, 0.7]
                for temporalWindow = [3, 10]
                    for changeDelta = [0, 1.5]
                        m = v10evaluate(c, val, A, candidates, map, priorBase, ...
                                        threshold, priorWeight, temporalWindow, changeDelta);
                        score = m.hitGlobal(10);
                        if score > best
                            best = score; 
                            selected = [threshold, priorWeight, temporalWindow, changeDelta];
                        end
                    end
                end
            end
        end
        
        % Evaluacion sobre el conjunto de test independiente
        for rep = 1:c.reps
            seed = 100000 + 1000*si + 100*sc + rep;
            test = v10observations(c, A, rackReal, sigmaPersist, seed, c.nTest);
            m = v10evaluate(c, test, A, candidates, map, priorBase, ...
                            selected(1), selected(2), selected(3), selected(4));
            for method = 1:10
                rows(end+1, :) = [N, nx, ny, sc, rep, method, rackReal, sigmaPersist, ...
                    selected(1), selected(2), m.coverage(method), m.hitConditional(method), ...
                    m.hitGlobal(method), m.meanError(method), m.rmse(method), m.p90(method), ...
                    m.hitBefore(method), m.hitAfter(method), m.falseAlarmsByMethod(method), m.detectionPctByMethod(method), ...
                    m.delayMeanByMethod(method), m.detectionWithin2ByMethod(method), ...
                    m.falseAlarms5, m.detectionPct5]; %#ok<AGROW>
            end
            if ~savedExample && si == size(c.anchors, 1) && sc == 1 && rep == 1
                save(fullfile(c.out, 'v10_ejemplo_datos.mat'), 'test', 'A', 'candidates', 'map');
                savedExample = true;
            end
        end
        
        ix4  = rows(:, 1) == N & rows(:, 4) == sc & rows(:, 6) == 4;
        ix6  = rows(:, 1) == N & rows(:, 4) == sc & rows(:, 6) == 6;
        ix10 = rows(:, 1) == N & rows(:, 4) == sc & rows(:, 6) == 10;
        fprintf('N=%2d (%dx%d) | rack=%.1f dB, sigmaP=%.1f dB | M4=%.2f%%, M6=%.2f%%, M10=%.2f%%, Cobertura M10=%.2f%%\n', ...
            N, nx, ny, rackReal, sigmaPersist, mean(rows(ix4, 13)), mean(rows(ix6, 13)), mean(rows(ix10, 13)), mean(rows(ix10, 11)));
    end
end

names = {'Receptores', 'Nx', 'Ny', 'Escenario', 'Replica', 'Metodo', 'RackReal_dB', ...
    'SigmaPersist_dB', 'UmbralInnovacion', 'PesoPrior', 'CoberturaPct', ...
    'PctLE2mCondicional', 'PctLE2mGlobal', 'ErrorMedio_m', 'RMSE_m', 'P90_m', ...
    'PctLE2mAntes', 'PctLE2mDespues', 'FalsasAlarmasPorActivo', 'DeteccionPct', ...
    'RetardoDeteccionMedio_s', 'DeteccionEn2MuestrasPct', ...
    'FalsasAlarmasM5PorActivo', 'DeteccionM5Pct'};
T = array2table(rows, 'VariableNames', names);
writetable(T, fullfile(c.out, 'v10_resultados_por_replica.csv'));
save(fullfile(c.out, 'v10_resultados.mat'), 'T', 'c');

% Intervalos de confianza entre replicas (unidad independiente = replica).
% Se informa IC normal aproximado; con pocas replicas es orientativo.
summaryRows = zeros(0,12);
for si2 = 1:size(c.anchors,1)
    for sc2 = 1:size(c.scenarios,1)
        ix = rows(:,1)==c.anchors(si2,1) & rows(:,4)==sc2 & rows(:,6)==10;
        z = rows(ix,:);
        metric = z(:,13); n = numel(metric);
        sem = std(metric,0)/sqrt(n);
        ciLow = mean(metric)-1.96*sem; ciHigh = mean(metric)+1.96*sem;
        summaryRows(end+1,:) = [c.anchors(si2,1),sc2,n,mean(metric), ...
            max(0,ciLow),min(100,ciHigh),mean(z(:,11)),mean(z(:,14)), ...
            mean(z(:,16)),mean(z(:,19)),mean(z(:,20)),mean(z(:,22))]; %#ok<AGROW>
    end
end
S = array2table(summaryRows,'VariableNames', {'Receptores','Escenario','NReplicas', ...
    'PctLE2mGlobalMedia','IC95Inferior','IC95Superior','CoberturaMedia', ...
    'ErrorMedio_m','P90_m','FalsasAlarmasM10PorActivo', ...
    'DeteccionM10Pct','DeteccionM10En2MuestrasPct'});
writetable(S,fullfile(c.out,'v10_resumen_IC95_M10.csv'));
fprintf('O2: evaluar IC95 inferior >= 90%% (criterio conservador), no solo media >= 90%%.\n');

methods = {'WkNN diferencial', 'Bayes instantaneo', 'Bayes temporal', 'Bayes temporal + mapa', ...
           'WkNN diferencial temporal', 'WkNN seleccion robusta', 'WkNN temporal adaptativo', ...
           'M8 residuos robustos', 'M9 residuos + temporal', 'M10 temporal adaptativo L2'};

figure('Color', 'w', 'Name', 'V10 O2 escenario nominal'); hold on;
co = lines(10);
for j = 1:10
    av = zeros(size(c.anchors, 1), 1); 
    low = av; high = av;
    for i = 1:size(c.anchors, 1)
        z = rows(rows(:, 1) == c.anchors(i, 1) & rows(:, 4) == 1 & rows(:, 6) == j, 13);
        av(i) = mean(z); low(i) = min(z); high(i) = max(z);
    end
    errorbar(c.anchors(:, 1), av, av - low, high - av, '-o', 'Color', co(j, :), ...
        'LineWidth', 1.5, 'DisplayName', methods{j});
end
plot([12, 20], [90, 90], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Objetivo O2 (90%)');
xlabel('Numero de receptores'); 
ylabel('P(error <= 2 m) global (%)');
title('V10: Evaluacion Independiente (Escenario Nominal)'); 
grid on; legend('Location', 'best');
saveas(gcf, fullfile(c.out, 'v10_barrido_O2.png'));

figure('Color', 'w', 'Name', 'V10 sensibilidad NLOS'); hold on;
for sc = 1:size(c.scenarios, 1)
    y = zeros(size(c.anchors, 1), 1);
    for i = 1:numel(y)
        z = rows(rows(:, 1) == c.anchors(i, 1) & rows(:, 4) == sc & rows(:, 6) == 10, 13);
        y(i) = mean(z);
    end
    plot(c.anchors(:, 1), y, '-o', 'LineWidth', 1.6, 'DisplayName', ...
        sprintf('Rack %.1f dB, sigmaP %.1f dB', c.scenarios(sc, 1), c.scenarios(sc, 2)));
end
plot([12, 20], [90, 90], 'k--', 'LineWidth', 1.5, 'DisplayName', 'Objetivo O2 (90%)');
xlabel('Numero de receptores'); 
ylabel('P(error <= 2 m) global (%)');
title('V10: Sensibilidad NLOS, M10 Adaptativo L2'); 
grid on; legend('Location', 'best');
saveas(gcf, fullfile(c.out, 'v10_sensibilidad_NLOS.png'));

v10tablaFinalM10(c, S);
v10objetivosPEC2(c, S);
fprintf('\nSimulacion completada exitosamente. Archivos guardados en %s\n', c.out);
end

%% CONFIGURACIÓN DEL SISTEMA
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

%% EVALUACION INTEGRADA DE OBJETIVOS PEC2 O1-O6
% O1/O2: medidos con M10 sobre datos de test independientes.
% O3-O6: modelos analiticos parametrizados, NO simulacion de red 5G ni ensayo de hardware.
function v10objetivosPEC2(c, S)
% HIPOTESIS EDITABLES. Sustituir por medidas de equipo/5G cuando existan.
p = struct();
p.beacon_s = 5;
p.air_ms = 5;
p.edge_ms = 12;
p.transport5G_ms = 55;
p.wms_ms = 10;
p.capacityGateway_msg_s = 2000;
p.tagsNominal = 1000;
p.tagsMax = 5000;
p.battery_mAh = 2000;
p.currentAverage_mA = 0.035;
p.usableBatteryFraction = 0.80; % margen por envejecimiento/autodescarga
p.secondsPerYear = 365.25*24*3600;
p.beaconSweep_s = [1 2 5 10 15 20 30];
p.tagsSweep = [100 500 1000 2000 3000 4000 5000];
% Modelo energetico simplificado: corriente media especificada a 5 s,
% descomposicion en corriente de reposo y carga por transmision.
% Estos dos parametros son HIPOTESIS, no valores medidos.
p.sleepCurrent_mA = 0.015;
p.chargePerBeacon_mAh = (p.currentAverage_mA-p.sleepCurrent_mA)*p.beacon_s/3600;

latency_ms = p.air_ms+p.edge_ms+p.transport5G_ms+p.wms_ms;
latency_s = latency_ms/1000;
% Espera media a la siguiente emision para un evento aleatorio uniforme.
% La frescura efectiva NO equivale a latencia extremo a extremo.
updateMean_s = p.beacon_s/2+latency_s;
lifeYears = (p.battery_mAh*p.usableBatteryFraction / p.currentAverage_mA)/24/365.25;
lambdaMax = p.tagsMax/p.beacon_s;
rhoMax = lambdaMax/p.capacityGateway_msg_s;

% Configuracion nominal de PEC2: N=12. Tambien se informa N=20 elegido.
chosen = [12 20];
R = cell(numel(chosen)*6,7); rr=0;
for jj=1:numel(chosen)
    n=chosen(jj);
    ix = S.Receptores==n & S.Escenario==1;
    if sum(ix)~=1, error('No existe resumen nominal unico para N=%d',n); end
    cov = S.CoberturaMedia(ix);
    acc = S.PctLE2mGlobalMedia(ix);
    values = [cov,acc,latency_s,updateMean_s,lifeYears,rhoMax];
    limits = [95,90,1,5,1,1];
    units = {'%','%','s','s','anios','adimensional'};
    origins = {'Simulacion M10','Simulacion M10','Modelo analitico', ...
               'Modelo analitico','Modelo energetico','Modelo de cola'};
    for k=1:6
        rr=rr+1;
        if k==3 || k==6, pass=values(k)<limits(k);
        else, pass=values(k)>=limits(k); end
        if k==4, pass=values(k)<=limits(k); end
        R(rr,:)={n,sprintf('O%d',k),values(k),limits(k),units{k},origins{k},pass};
    end
end
K = cell2table(R,'VariableNames',{'Receptores','Objetivo','Valor','Umbral', ...
    'Unidad','Origen','Cumple'});
writetable(K,fullfile(c.out,'v10_objetivos_PEC2_O1_O6.csv'));

% E2: escalabilidad; E4: sensibilidad de intervalo beacon y bateria.
EE = zeros(numel(p.tagsSweep)*numel(p.beaconSweep_s),8); pos=0;
for b=p.beaconSweep_s
    current_mA = p.sleepCurrent_mA + 3600*p.chargePerBeacon_mAh/b;
    years = p.battery_mAh*p.usableBatteryFraction/current_mA/24/365.25;
    for tags=p.tagsSweep
        arrival=tags/b;
        utilization=arrival/p.capacityGateway_msg_s;
        pos=pos+1;
        EE(pos,:)=[tags,b,arrival,p.capacityGateway_msg_s,utilization, ...
                   b/2+latency_s,current_mA,years];
    end
end
E = array2table(EE,'VariableNames',{'Etiquetas','Beacon_s','Lambda_msg_s', ...
    'Mu_msg_s','Rho','ActualizacionMedia_s','CorrienteMedia_mA','Autonomia_anios'});
writetable(E,fullfile(c.out,'v10_sensibilidad_E2_E4.csv'));

% Archivo de hipotesis auditable, sin toolboxes.
fid=fopen(fullfile(c.out,'v10_hipotesis_O3_O6.txt'),'w');
if fid<0, error('No se puede guardar hipotesis O3-O6'); end
fprintf(fid,'O3-O6: MODELOS ANALITICOS, NO VALIDACION EXPERIMENTAL DE 5G O BATERIA.\n');
fprintf(fid,'Aire %.3f ms; edge %.3f ms; 5G %.3f ms; WMS %.3f ms.\n', ...
    p.air_ms,p.edge_ms,p.transport5G_ms,p.wms_ms);
fprintf(fid,'Beacon nominal %.3f s; capacidad gateway %.1f mensajes/s.\n', ...
    p.beacon_s,p.capacityGateway_msg_s);
fprintf(fid,'Bateria %.1f mAh; fraccion util %.3f; corriente nominal %.5f mA.\n', ...
    p.battery_mAh,p.usableBatteryFraction,p.currentAverage_mA);
fprintf(fid,'Modelo energetico sensibilidad: I_sleep %.5f mA; carga/beacon %.9f mAh.\n', ...
    p.sleepCurrent_mA,p.chargePerBeacon_mAh);
fprintf(fid,'El modelo rho=lambda/mu presupone servicio medio constante y no evalua jitter ni perdidas.\n');
fprintf(fid,'El tiempo medio de actualizacion es Tb/2 + latencia, NO garantiza un maximo de 5 s.\n');
fprintf(fid,'La autonomia no incluye curva de descarga ni efectos de temperatura.\n');
fclose(fid);

fprintf('\n===== OBJETIVOS PEC2 (ESCENARIO NOMINAL) =====\n');
for j=1:height(K)
    fprintf('N=%2d %s: %.4f %s (umbral %.3f) -> %d [%s]\n', ...
        K.Receptores(j),K.Objetivo{j},K.Valor(j),K.Unidad{j}, ...
        K.Umbral(j),K.Cumple(j),K.Origen{j});
end
fprintf('ADVERTENCIA: O3-O6 dependen de supuestos editables; no son resultados de medicion.\n');
end

%% TABLA FINAL M10: RESULTADOS NOMINALES (GENERADA AUTOMATICAMENTE)
function v10tablaFinalM10(c, S)
nom = S(S.Escenario == 1, :);
[~, order] = sort(nom.Receptores);
nom = nom(order, :);
% Cumplimiento observado O2 y comprobacion adicional mediante IC95 inferior.
cumple = repmat({'No'}, height(nom), 1);
cumple(nom.PctLE2mGlobalMedia >= 90) = {'Si'};
cumple(nom.PctLE2mGlobalMedia >= 90 & nom.IC95Inferior < 90) = {'Si*'};
Tfinal = table(nom.Receptores, nom.PctLE2mGlobalMedia, nom.IC95Inferior, ...
    nom.ErrorMedio_m, nom.P90_m, cumple, ...
    'VariableNames', {'Receptores','PrecisionLE2m_pct','IC95Inferior_pct', ...
    'ErrorMedio_m','P90_m','CumpleO2'});
fprintf('\n===== RESULTADOS DEFINITIVOS RSSI V10 - M10 (NOMINAL) =====\n');
fprintf('%5s | %12s | %12s | %12s | %8s | %9s\n', ...
    'N Rx','Prec. <=2m','IC95 inf.','Error medio','P90','Cumple O2');
for i=1:height(Tfinal)
    fprintf('%5d | %11.2f%% | %11.2f%% | %10.2f m | %6.2f m | %9s\n', ...
        Tfinal.Receptores(i),Tfinal.PrecisionLE2m_pct(i), ...
        Tfinal.IC95Inferior_pct(i),Tfinal.ErrorMedio_m(i), ...
        Tfinal.P90_m(i),Tfinal.CumpleO2{i});
end
fprintf('* Cumple O2 observado, pero IC95 inferior < 90%%.\n');
writetable(Tfinal, fullfile(c.out,'v10_tabla_final_M10_nominal.csv'));
end
