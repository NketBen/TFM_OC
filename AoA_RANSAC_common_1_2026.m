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