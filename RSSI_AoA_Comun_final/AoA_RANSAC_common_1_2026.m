function AoA_RANSAC_common_1_2026(mode)
% AoA RANSAC + WLS ponderado por RSSI/distancia + FSM sobre commonWarehouse.
% Compatible con MATLAB R2018b+. Sin toolboxes obligatorias.
if nargin < 1, mode = 'pilot'; end
clc; close all;

c.W = 60; c.H = 40; c.dt = 5;
c.racks = [12 14 4 36; 22 24 4 36; 32 34 4 36; 42 44 4 36];
c.K = 24; c.changeAt = 13; c.minRx = 3;
c.nTrials = 80; c.maxIter = 8;
c.temporalWindow = 5; c.changeThreshold = 2.5;
c.names = {'Nominal (S1)', 'Mixto Racks (S2)', 'NLOS Severo (S3)'};
c.methods = {'M1 RANSAC-WLS', 'M2 Temporal', 'M3 CambioSimple', 'M4 FSM-Warehouse'};

switch mode
    case 'quick',  c.nRx = 20; c.shapes = [5 4]; c.nRep = 2;  c.nVal = 20; c.nTest = 100; scenarios = 1:2;
	case 'nominal', c.nRx = 12; c.shapes = [4 3]; c.nRep = 5; c.nVal = 40; c.nTest = 100; scenarios = 1:3;
    case 'pilot',  c.nRx = 20; c.shapes = [5 4]; c.nRep = 5;  c.nVal = 40; c.nTest = 100; scenarios = 1:3;
    case 'sweep',  c.nRx = [12 16 18 20 24]; c.shapes = [4 3; 4 4; 6 3; 5 4; 6 4]; c.nRep = 5; c.nVal = 40; c.nTest = 100; scenarios = 1:3;
    case 'final',  c.nRx = 20; c.shapes = [5 4]; c.nRep = 20; c.nVal = 60; c.nTest = 100; scenarios = 1:3;
    otherwise, error('Modo desconocido');
end

root = fullfile('results', ['AoA_common_' mode]);
if ~exist(root, 'dir'), mkdir(root); end
[g, prior] = buildWarehouseGrid(c, 0.25);

rows = [];
fprintf('=========================================================================\n');
fprintf('AoA RANSAC sobre commonWarehouse | N=[%s] | nTest=%d tags | %d replicas\n', ...
    num2str(c.nRx), c.nTest, c.nRep);
fprintf('=========================================================================\n');

for s = scenarios
    for j = 1:numel(c.nRx)
        N = c.nRx(j);
        A = anchorsWarehouse(c, c.shapes(j, :));
        
        % Calibracion sobre validacion independiente (misma semilla base que RSSI)
        val = commonWarehouse(A, s, 1000, c.nVal);
        val.raw = precomputeRawWarehouse(c, A, val, 6.5, g, prior);
        
        bestThr = 6.5; bestScore = -inf;
        bestGate = 3.0; bestConfirm = 2; bestRef = 4;
        for gate = [2.2, 3.2, 4.5]
            for confirmations = [2, 3]
                for refLen = [3, 5]
                    rv = evaluateWarehouse(c, val, 4, gate, confirmations, refLen, g, prior);
                    score = mean(rv.valid(:) & rv.err(:) <= 2) + ...
                            0.05 * mean(rv.detected) - 0.015 * mean(rv.falseAlarms);
                    if score > bestScore
                        bestScore = score; bestGate = gate;
                        bestConfirm = confirmations; bestRef = refLen;
                    end
                end
            end
        end
        
        for rep = 1:c.nRep
            seed = 100000 + rep;
            if strcmp(mode, 'final'), seed = 300000 + rep; end
            test = commonWarehouse(A, s, seed, c.nTest);
            test.raw = precomputeRawWarehouse(c, A, test, bestThr, g, prior);
            
            for m = 1:4
                res = evaluateWarehouse(c, test, m, bestGate, bestConfirm, bestRef, g, prior);
                ee = res.err(res.valid);
                if isempty(ee), mu = NaN; rm = NaN; p90 = NaN;
                else, mu = mean(ee); rm = sqrt(mean(ee.^2)); p90 = percentile90(ee); end
                
                p2  = 100 * mean(res.valid(:) & res.err(:) <= 2);
                cov = 100 * mean(res.valid(:));
                before  = res.valid(:, 1:c.changeAt-1) & res.err(:, 1:c.changeAt-1) <= 2;
                after   = res.valid(:, c.changeAt:end) & res.err(:, c.changeAt:end) <= 2;
                
                rows = [rows; N, s, rep, m, mu, rm, p90, p2, cov, ...
                        100*mean(before(:)), 100*mean(after(:)), ...
                        100*mean(res.detected), mean(res.falseAlarms)]; %#ok<AGROW>
            end
        end
        sel = rows(rows(:,1)==N & rows(:,2)==s & rows(:,4)==4, :);
        fprintf('%-20s N=%2d | M4 P(e<=2m)=%6.2f%% (Error=%.2fm, P90=%.2fm, Antes=%5.2f%%, Despues=%5.2f%%)\n', ...
            c.names{s}, N, mean(sel(:,8)), mean(sel(:,5)), mean(sel(:,7)), mean(sel(:,10)), mean(sel(:,11)));
    end
end

names = {'RX','Scenario','Replica','Method','Mean_m','RMSE_m','P90_m', ...
         'Global2m_pct','Coverage_pct','Before_pct','After_pct','Det_pct','FalseAlarms'};
T = array2table(rows, 'VariableNames', names);
writetable(T, fullfile(root, 'aoa_common_replicas.csv'));
save(fullfile(root, 'aoa_common_resultados.mat'), 'T', 'c');
% === INICIO GRAFICAS ANADIDAS (solo postprocesado) ===
try
    generarGraficasCommon_2026(T, root, 'AoA');
catch ME
    warning('GraficasCommon:Exportacion', ...
        'Resultados guardados; no se pudieron generar todas las graficas: %s', ME.message);
end
% === FIN GRAFICAS ANADIDAS ===
end

%% Receptores alineados con commonWarehouse [6..54] x [5..35]
function A = anchorsWarehouse(c, shape)
[x, y] = meshgrid(linspace(6, 54, shape(1)), linspace(5, 35, shape(2)));
A = [x(:), y(:)];
end

%% Malla valida de almacen y prior estructural
function [g, prior] = buildWarehouseGrid(c, step)
[x, y] = meshgrid(1:step:c.W-1, 1:step:c.H-1);
g = [x(:), y(:)];
inside = false(size(g, 1), 1);
for r = 1:size(c.racks, 1)
    b = c.racks(r, :);
    inside = inside | (g(:,1) > b(1) & g(:,1) < b(2) & g(:,2) > b(3) & g(:,2) < b(4));
end
g = g(~inside, :);
faces = reshape(c.racks(:, 1:2)', [], 1);
dx = min(abs(bsxfun(@minus, g(:, 1), faces')), [], 2);
prior = 0.25 + 0.75 * exp(-0.5 * (dx / 1.5).^2);
prior = prior / mean(prior);
end

%% Precomputo RANSAC Direccional ponderado por RSSI (mayor RSSI => LOS probable)
function raw = precomputeRawWarehouse(c, A, d, threshold, g, prior)
[nTags, K, ~] = size(d.angles);
raw = nan(nTags, K, 2);
for t = 1:nTags
    for k = 1:K
        mask = reshape(d.mask(t, k, :), [], 1);
        if sum(mask) < c.minRx, continue; end
        zAng  = reshape(d.angles(t, k, mask), [], 1);
        zRssi = reshape(d.z(t, k, mask), [], 1);
        [p, ok] = ransacAoAWarehouse(A(mask, :), zAng, zRssi, threshold, c);
        if ok
            p = projectToValidWarehouse(p, g, prior, 0.35);
            raw(t, k, :) = reshape(p, 1, 1, 2);
        end
    end
end
end

function [p, ok] = ransacAoAWarehouse(A, zAng, zRssi, threshold, c)
N = numel(zAng); p = [NaN, NaN]; ok = false;
if N < 3, return; end

% Peso a priori por potencia RSSI: enlaces fuertes tienen alta probabilidad LOS (h=0)
snrW = max(0.15, (zRssi - (-95)) / 40).^2;
snrW = snrW / max(snrW);

bestScore = -inf; bestInliers = false(N, 1); bestP = p;
rayDir = [cosd(zAng), sind(zAng)];

for trial = 1:c.nTrials
    ix = randperm(N, 2);
    angDiff = abs(wrap180(zAng(ix(1)) - zAng(ix(2))));
    if angDiff < 18 || angDiff > 162, continue; end
    
    [cand, valid] = fitAoAWarehouse(A(ix, :), zAng(ix), snrW(ix), false, threshold, c);
    if ~valid, continue; end
    
    dispVec = cand - A;
    forwardDot = sum(dispVec .* rayDir, 2);
    residual = abs(wrap180(zAng - atan2d(dispVec(:, 2), dispVec(:, 1))));
    inliers = (residual <= threshold) & (forwardDot > 0);
    if sum(inliers) < 3, continue; end
    
    % Puntuacion ponderada por calidad RSSI de los inliers
    score = sum(snrW(inliers)) - 0.02 * sum(snrW(inliers) .* residual(inliers)) / threshold;
    if score > bestScore
        bestScore = score; bestInliers = inliers; bestP = cand;
    end
end

if bestScore == -inf
    [p, ok] = fitAoAWarehouse(A, zAng, snrW, true, threshold, c);
    return;
end
[p, ok] = fitAoAWarehouse(A(bestInliers, :), zAng(bestInliers), snrW(bestInliers), true, threshold, c);
if ~ok, p = bestP; ok = all(isfinite(p)); end
end

function [p, ok] = fitAoAWarehouse(A, z, snrW, robust, huber, c)
z = z(:); snrW = snrW(:); p = [NaN, NaN]; ok = false;
if numel(z) < 2, return; end
normal = [-sind(z), cosd(z)];
rayDir = [cosd(z), sind(z)];
b = sum(normal .* A, 2);
w = snrW;

for it = 1:c.maxIter
    H = normal' * (normal .* w);
    rhs = normal' * (w .* b);
    if rcond(H) < 1e-8, return; end
    x = H \ rhs;
    if any(~isfinite(x)), return; end
    p = x';
    
    dispVec = p - A;
    if sum(sum(dispVec .* rayDir, 2) > -0.2) < 2, ok = false; return; end
    if ~robust, break; end
    
    az = atan2d(dispVec(:, 2), dispVec(:, 1));
    residual = abs(wrap180(z - az));
    distEst = max(hypot(dispVec(:, 1), dispVec(:, 2)), 1.0);
    wHuber = min(1.0, huber ./ max(residual, 1e-6));
    w = snrW .* wHuber ./ distEst;
end
ok = all(isfinite(p)) && p(1) >= 0 && p(1) <= c.W && p(2) >= 0 && p(2) <= c.H;
end

%% Proyeccion fuera de estanterias y atraccion suave hacia frentes de carga
function p = projectToValidWarehouse(p, g, prior, weight)
if any(~isfinite(p)), return; end
ix = find(sum(bsxfun(@minus, g, p).^2, 2) <= 1.5^2);
if isempty(ix)
    [~, near] = min(sum(bsxfun(@minus, g, p).^2, 2));
    p = g(near, :);
    return;
end
[~, j] = max(prior(ix));
target = g(ix(j), :);
step = target - p; dist = norm(step);
if dist > 0, p = p + min(0.35 * weight, dist) * step / dist; end
end

%% Evaluacion secuencial con FSM
function out = evaluateWarehouse(c, d, method, gate, confirmations, refLen, g, prior)
[nTags, K, ~] = size(d.raw);
out.err = inf(nTags, K); out.valid = false(nTags, K);
out.falseAlarms = zeros(nTags, 1); out.detected = false(nTags, 1);

for t = 1:nTags
    history = nan(K, 2); state = 1;
    proposal = nan(confirmations, 2); pending = 0; newCount = 0;
    alarmTimes = []; prevOutput = [NaN, NaN]; confirmedIdx = 1;
    
    for k = 1:K
        raw = reshape(d.raw(t, k, :), 1, 2);
        if any(~isfinite(raw)), continue; end
        history(k, :) = raw; p = raw;
        
        if method == 2 || method == 3
            hh = history(max(1, k - c.temporalWindow + 1):k, :);
            hh = hh(all(isfinite(hh), 2), :);
            if method == 3 && all(isfinite(prevOutput))
                if norm(raw - prevOutput) > c.changeThreshold, pending = pending + 1;
                else, pending = 0; end
                if pending >= 2
                    history(1:k-1, :) = NaN; hh = raw; pending = 0;
                    alarmTimes(end+1) = k; %#ok<AGROW>
                end
            end
            if ~isempty(hh), p = median(hh, 1); end
        elseif method == 4
            if state == 1
                past = history(max(1, k - refLen):k-1, :);
                past = past(all(isfinite(past), 2), :);
                if isempty(past), ref = raw; else, ref = median(past, 1); end
                if ~isempty(past) && norm(raw - ref) > gate
                    state = 2; pending = 1; proposal(1, :) = raw; p = raw;
                else
                    stable = history(max(1, k - c.temporalWindow + 1):k, :);
                    stable = stable(all(isfinite(stable), 2), :);
                    p = median(stable, 1);
                end
            elseif state == 2
                if norm(raw - proposal(1, :)) <= gate
                    pending = pending + 1;
                    proposal(min(pending, confirmations), :) = raw; p = raw;
                    if pending >= confirmations
                        state = 3; newCount = 0; history(1:k-1, :) = NaN;
                        confirmedIdx = k; alarmTimes(end+1) = k; %#ok<AGROW>
                        pending = 0;
                    end
                else
                    proposal(:) = NaN; proposal(1, :) = raw; pending = 1; p = raw;
                end
            else
                newCount = newCount + 1;
                recentNew = history(confirmedIdx:k, :);
                recentNew = recentNew(all(isfinite(recentNew), 2), :);
                if ~isempty(recentNew), p = median(recentNew, 1); else, p = raw; end
                if newCount >= refLen, state = 1; end
            end
        end
        p = projectToValidWarehouse(p, g, prior, 0.30);
        prevOutput = p;
        if all(isfinite(p))
            out.valid(t, k) = true;
            out.err(t, k) = norm(p - reshape(d.truth(t, k, :), 1, 2));
        end
    end
    hit = alarmTimes(alarmTimes >= c.changeAt & alarmTimes <= c.changeAt + 2);
    out.detected(t) = ~isempty(hit);
    out.falseAlarms(t) = sum(alarmTimes < c.changeAt | alarmTimes > c.changeAt + 2);
end
end

function x = wrap180(x), x = mod(x + 180, 360) - 180; end
function p = percentile90(x)
x = sort(x(:)); n = numel(x); u = 1 + 0.9 * (n - 1); i = floor(u); j = ceil(u);
p = x(i) + (u - i) * (x(j) - x(i));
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
