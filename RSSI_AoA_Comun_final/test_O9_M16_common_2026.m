function test_O9_M16_common_2026()
% Pruebas unitarias de la evaluacion O9 (no ejecuta los estimadores).
% Ejecutar desde la carpeta actualizada: test_O9_M16_common_2026
n=8; K=8; kc=3; dt=5;
E=3*ones(n,K);
E(1,3:4)=1;       % recuperacion a 5 s
E(2,4:5)=1;       % recuperacion a 10 s
E(3,5:6)=1;       % recuperacion EXACTAMENTE a 15 s
E(4,6:7)=1;       % recuperacion tardia, 20 s
E(5,[3 5])=1; E(5,4)=NaN;  % perdida intermedia rompe el par
E(6,[2 3])=1;    % par cruza el cambio: no cuenta
E(7,:)=NaN;      % ninguna estimacion
E(8,3:4)=2;      % umbral inclusivo de 2 m
reset=false(n,K);
reset(1,[2 3 4 6])=true;
reset(2,5)=true;
reset(3,6)=true; % alarma fuera de la ventana: 15 s
reset(6,2)=true;
reset(8,4)=true;
evaluated=true(n,K);
evaluated(7,:)=false; evaluated(5,4)=false;
M=evaluarO9M16_common_2026(E,reset,evaluated,kc,dt);
assert(isequaln(M.RecoveryDelay_s,[5;10;15;20;NaN;NaN;NaN;5]));
assert(isequal(M.Recovered15,logical([1;1;1;0;0;0;0;1])));
assert(isequal(M.RecoveredEver,logical([1;1;1;1;0;0;0;1])));
assert(isequal(M.Detected,logical([1;1;0;0;0;0;0;1])));
assert(isequaln(M.DetectionDelay_s,[0;10;NaN;NaN;NaN;NaN;NaN;5]));
assert(isequal(M.FalseAlarms,[2;0;1;0;0;1;0;0]));
assert(isequal(M.ExtraResetsInWindow,[1;0;0;0;0;0;0;0]));
assert(isequal(M.DetectionWindow,logical([0 0 1 1 1 0 0 0])));
assert(M.DetectorEvaluations(7)==0 && M.ValidEstimates(7)==0);
assert(sum(M.Detected)==3 && sum(M.Recovered15)==4 && sum(M.FalseAlarms)==4);
fprintf('O9 M16: todas las pruebas unitarias han pasado.\n');
end
