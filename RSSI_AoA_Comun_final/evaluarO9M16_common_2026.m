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
