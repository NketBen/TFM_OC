function verificar_pareado()
% Ejecutar despues de ambos programas desde su carpeta de trabajo.
R=fullfile('results','RSSI_common_v2'); A=fullfile('results','AoA_common_v2');
count=0; ref=cell(5,1); refVal=[];
for N=[12 14 15 16 18 20]
 for s=1:3
  for rep=1:5
   f=sprintf('common_RX%d_S%d_R%d.mat',N,s,rep);
   x=load(fullfile(R,f),'A','val','test'); y=load(fullfile(A,f),'A','val','test');
   assert(isequaln(x,y),'Datos distintos: %s',f);
   if isempty(ref{rep}), ref{rep}=x.test.truth; end
   if isempty(refVal), refVal=x.val.truth; end
   assert(isequaln(ref{rep},x.test.truth),'Posiciones test distintas: %s',f);
   assert(isequaln(refVal,x.val.truth),'Posiciones val distintas: %s',f);
   count=count+1;
  end
 end
end
fprintf('Verificados %d pares completos y posiciones comunes en todo el barrido.\n',count);
end
