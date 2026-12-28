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
