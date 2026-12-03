%% Pulido automotriz con UR30: CI geometrica + Levenberg-Marquardt, polinomio quintico + curvas parametricas
clear; clc; close all;

%Recuerden que todo hasta el momento usa el sistema de unidades mks,
% por lo tanto d[m] angulos [rad] tiempo [s]

usar_RoboDK = 1;   %1 = mandar la trayectoria a RoboDK, 0 = solo simulacion en MATLAB

%% 1. Datos del pulido
% Zona del cofre: sector de cilindro (corona del cofre) con eje paralelo al eje y
Rc = 1.20;                     %radio de curvatura de la corona del cofre [m]
P_cima = [0.80; 0; -0.35];     %punto mas alto de la corona (phi = 0) [m]
phi_lim = 12;                  %semiangulo de la zona a pulir [°] (pasadas de -phi_lim a +phi_lim)
y_lim = [-0.15, 0.15];         %ancho de la zona a pulir sobre el eje y [m]

D_pad = 0.150;                 %diametro del pad de pulido [m]
traslape = 0.50;               %traslape entre pasadas (50 %)
v_pul = 0.050;                 %velocidad de avance del pad [m/s]
t_rampa = 1;                   %tiempo de aceleracion y de frenado en cada pasada [s]
t_paso = 3;                    %tiempo del cambio de pasada [s]
d_pres = 0.002;                %compresion del pad contra la pintura [m] (presion de contacto)

d_ret = 0.10;                  %distancia de aproximacion y de retiro sobre la normal [m]
t_ret = 4;                     %tiempo de aproximacion y de retiro [s]
d_tool = 0.12;                 %TCP de la pulidora sobre el eje z de la brida [m]
metodo_CI = 'geometrico';      %CI usada para el punto de aproximacion: 'geometrico' o 'LM'

%condiciones iniciales del robot (HOME)
q_home = deg2rad([0, -90, -90, 0, 90, 0]);

h = 0.1;                                           %paso de tiempo [s]
opciones = odeset('RelTol',1e-8,'AbsTol',1e-10);   %tolerancias finas para precision

%% 2. Geometria del cofre y orientacion de la pulidora
C_eje = P_cima - [0; 0; Rc];        %punto sobre el eje de la corona
Rp = Rc - d_pres;                   %radio que recorre el TCP (pad comprimido d_pres)

paso = D_pad*(1 - traslape);                            %separacion entre pasadas [m]
N_pas = floor((y_lim(2) - y_lim(1))/paso + 1e-9) + 1;   %numero de pasadas
y_pas = y_lim(1) + (0:N_pas-1)*paso;                    %posicion y de cada pasada
L_pas = Rp*2*deg2rad(phi_lim);                          %longitud de cada pasada [m]

%orientacion en la cima: z de la pulidora hacia abajo (contra la pintura) y
%giro sobre su eje: el mas cercano al eje x de la brida en HOME
[~,~,~,~,~,~,~,R_home] = funcionCD_UR30_IK_Engine(q_home,0,0,0,[0 0 0],d_tool);
a0 = [0; 0; -1];
xt = R_home(:,1) - (R_home(:,1)'*a0)*a0;  xt = xt/norm(xt);    %eje x de la pulidora
R0 = [xt, cross(a0,xt), a0];                                    %orientacion en la cima

%inicio y fin de cada pasada (zig-zag: ida en las impares, regreso en las pares)
phi_ini = zeros(1,N_pas); sentido = zeros(1,N_pas);
for k=1:N_pas
    if mod(k,2)==1
        phi_ini(k) = -deg2rad(phi_lim); sentido(k) =  1;
    else
        phi_ini(k) =  deg2rad(phi_lim); sentido(k) = -1;
    end
end
phi_fin = phi_ini + sentido*L_pas/Rp;

fprintf('Zona a pulir: %d pasadas de %.1f mm, separadas %.1f mm (traslape %.0f %%)\n', N_pas, L_pas*1e3, paso*1e3, traslape*100);

%% 3. CI de los puntos clave: METODO GEOMETRICO y LEVENBERG-MARQUARDT
% En cada inicio/fin de pasada la pulidora tiene otra orientacion (R cambia con phi)
fprintf('\n--- CI de los puntos clave (geometrico vs LM, semilla HOME) ---\n');
fprintf('Punto            phi[°]   vector UR [°]                    it LM  t geo[ms]  t LM[ms]  |q_geo - q_LM| [°]\n');
q_geo_ini = zeros(6,N_pas);
for k=1:N_pas
    for m=1:2
        if m==1, phi = phi_ini(k); nom = sprintf('Inicio pasada %d', k);
        else,    phi = phi_fin(k); nom = sprintf('Fin pasada %d   ', k); end
        [Rd, n] = orient_cofre(phi, R0);
        Pd = [C_eje(1); y_pas(k); C_eje(3)] + Rp*n;
        rvd_deg = rad2deg(rotationToURVector(Rd))';       %formato UR (RoboDK)
        [qg,~,t_geo] = CI_geometrica_UR30([Rd, Pd; 0 0 0 1], d_tool, q_home);
        [ql,it,~,t_LM] = CI_LM_UR30(q_home, Pd(1), Pd(2), Pd(3), rvd_deg, d_tool);
        ql = q_home(:) + atan2(sin(ql - q_home(:)), cos(ql - q_home(:)));
        if m==1, q_geo_ini(:,k) = qg; end
        fprintf('%s  %6.1f  [%8.3f, %8.3f, %8.3f]  %4d  %8.3f  %8.3f  %.2e\n', nom, rad2deg(phi), rvd_deg, it, t_geo*1e3, t_LM*1e3, max(abs(rad2deg(qg - ql))));
    end
end

%punto de aproximacion: d_ret sobre la normal del inicio de la primera pasada
[Rd1, n1] = orient_cofre(phi_ini(1), R0);
P_ini1  = [C_eje(1); y_pas(1); C_eje(3)] + Rp*n1;
P_aprox = P_ini1 + d_ret*n1;
rvd_deg = rad2deg(rotationToURVector(Rd1))';

[q_aprox_geo,Q_geo] = CI_geometrica_UR30([Rd1, P_aprox; 0 0 0 1], d_tool, q_home);
[q_aprox_LM,it,err] = CI_LM_UR30(q_home, P_aprox(1), P_aprox(2), P_aprox(3), rvd_deg, d_tool);
q_aprox_LM = q_home(:) + atan2(sin(q_aprox_LM - q_home(:)), cos(q_aprox_LM - q_home(:)));   %mismos angulos pero lo mas cerca posible de HOME

fprintf('\nPunto de aproximacion [m]: [%.4f, %.4f, %.4f] | orientacion UR [°]: [%.3f, %.3f, %.3f]\n', P_aprox, rvd_deg);
fprintf('q geometrico [°]: [%.3f, %.3f, %.3f, %.3f, %.3f, %.3f] (%d soluciones reales)\n', rad2deg(q_aprox_geo), size(Q_geo,1));
fprintf('q LM         [°]: [%.3f, %.3f, %.3f, %.3f, %.3f, %.3f] (%d iteraciones, error %.2e)\n', rad2deg(q_aprox_LM), it, err);
if strcmp(metodo_CI, 'LM')
    q_aprox = q_aprox_LM;
else
    q_aprox = q_aprox_geo;
end

%% 4. Fase 1: HOME -> aproximacion (polinomio quintico por articulacion)
[t1,q1] = quintico_articular(q_home, q_aprox, 10, h);

%% 5. Fase 2: aproximacion -> contacto con la pintura (recta con polinomio quintico)
seg2 = seg_recta(P_aprox, -n1, d_ret, t_ret, Rd1);
[t2,q2]=ode45(@(t,q) cc_pulido_UR30(t,q,seg2,d_tool),[0:h:seg2.tramos(end)],q1(end,:),opciones);

%% 6. Fase 3: pulido en zig-zag (pasadas sobre arcos + cambios de pasada en recta)
segs = {};
for k=1:N_pas
    C_k = [C_eje(1); y_pas(k); C_eje(3)];
    segs{end+1} = seg_arco(C_k, Rp, phi_ini(k), sentido(k), L_pas, v_pul, t_rampa, R0);
    if k < N_pas
        [Rd_f, n_f] = orient_cofre(phi_fin(k), R0);
        segs{end+1} = seg_recta(C_k + Rp*n_f, [0; 1; 0], paso, t_paso, Rd_f);
    end
end

t3 = []; q3 = []; id3 = []; tl3 = [];      %tiempo, articulaciones, segmento y tiempo local
q0 = q2(end,:);
for k=1:numel(segs)
    T_k = segs{k}.tramos(end);
    ts_k = unique([0:h:T_k, T_k]);
    [tk,qk]=ode45(@(t,q) cc_pulido_UR30(t,q,segs{k},d_tool),ts_k,q0,opciones);
    if isempty(t3), t_off = 0; else, t_off = t3(end); end
    t3 = [t3; tk + t_off];  q3 = [q3; qk];  id3 = [id3; k*ones(size(tk))];  tl3 = [tl3; tk];
    q0 = qk(end,:);
end

%% 7. Fase 4: retiro de la pintura (recta con polinomio quintico)
[Rd_N, n_N] = orient_cofre(phi_fin(N_pas), R0);
P_finN = [C_eje(1); y_pas(N_pas); C_eje(3)] + Rp*n_N;
seg4 = seg_recta(P_finN, n_N, d_ret, t_ret, Rd_N);
[t4,q4]=ode45(@(t,q) cc_pulido_UR30(t,q,seg4,d_tool),[0:h:seg4.tramos(end)],q3(end,:),opciones);

%% 8. Fase 5: regreso a HOME (polinomio quintico por articulacion)
[t5,q5] = quintico_articular(q4(end,:), q_home, 10, h);

%% 9. Resultados
q_tot = [q1; q2; q3; q4; q5];
P_tot = zeros(3, size(q_tot,1));
for i=1:size(q_tot,1)
    [~,~,~,~,x,y,z]=funcionCD_UR30_IK_Engine(q_tot(i,:),0,0,0,[0 0 0],d_tool);
    P_tot(:,i)=[x;y;z];
end

%Fase 3: velocidad, errores, angulo con la normal y compresion del pad
n3 = length(t3);
P3=zeros(3,n3); e_pos=zeros(n3,1); e_ori=e_pos; ang_n=e_pos; pres=e_pos; s_min=e_pos;
for i=1:n3
    seg = segs{id3(i)};
    [Xd, Rd] = trayectoria_pulido(tl3(i), seg);
    [~,ep,~,J,x,y,z,R]=funcionCD_UR30_IK_Engine(q3(i,:),Xd(1),Xd(2),Xd(3),Rd,d_tool);
    P3(:,i)=[x;y;z];
    e_pos(i)=norm(ep);
    e_ori(i)=rad2deg(acos(max(-1,min(1,(trace(Rd'*R)-1)/2))));
    r_xz = [x - C_eje(1); 0; z - C_eje(3)];           %del eje de la corona al TCP
    n_real = r_xz/norm(r_xz);                          %normal de la pintura bajo el pad
    ang_n(i) = rad2deg(acos(max(-1,min(1,-R(:,3)'*n_real))));   %angulo pulidora - normal
    pres(i) = Rc - norm(r_xz);                         %compresion real del pad
    s_min(i) = min(svd(J));
end
dt3 = diff(t3); ok = dt3 > 1e-9 & id3(1:end-1)==id3(2:end);
v_real = sqrt(sum(diff(P3,1,2).^2,1))'./max(dt3,1e-9);   %velocidad real del TCP [m/s]
t_v = t3(1:end-1) + dt3/2;
es_arco = cellfun(@(sg) strcmp(sg.tipo,'arco'), segs);
idx_c = false(size(t_v));                          %muestras a velocidad constante en las pasadas
for k=find(es_arco)
    tr = segs{k}.tramos;
    t_ini_k = t3(find(id3==k,1));
    idx_c = idx_c | (ok & id3(1:end-1)==k & t_v > t_ini_k + tr(2) & t_v < t_ini_k + tr(3));
end
en_pasada = es_arco(id3)';
dq3 = rad2deg(diff(q3)./max(dt3,1e-9));

fprintf('\n--- RESULTADOS PULIDO ---\n');
fprintf('Area pulida: %.0f x %.0f mm en %d pasadas, tiempo de pulido %.1f s\n', L_pas*1e3, (y_lim(2)-y_lim(1)+D_pad)*1e3, N_pas, t3(end));
fprintf('Velocidad en tramos constantes: %.4f a %.4f mm/s (deseada %.1f)\n', min(v_real(idx_c))*1e3, max(v_real(idx_c))*1e3, v_pul*1e3);
fprintf('Angulo pulidora - normal (en pasadas): max %.6f °\n', max(ang_n(en_pasada)));
fprintf('Compresion del pad: %.4f a %.4f mm (deseada %.1f)\n', min(pres)*1e3, max(pres)*1e3, d_pres*1e3);
fprintf('Error max de posicion: %.6f mm\n', max(e_pos)*1e3);
fprintf('Error max de orientacion: %.6f °\n', max(e_ori));
fprintf('Variacion de orientacion en cada pasada: %.1f ° (de %.1f a %.1f)\n', 2*phi_lim, -phi_lim, phi_lim);
fprintf('sigma_min del Jacobiano (minimo): %.3f\n', min(s_min));
fprintf('Velocidad articular max [°/s]: [%.1f, %.1f, %.1f, %.1f, %.1f, %.1f]\n', max(abs(dq3(ok,:)),[],1));

%validacion: q del control cinematico al inicio de cada pasada vs CI geometrica
for k=1:N_pas
    i_k = find(id3 == 2*k-1, 1);
    fprintf('Pasada %d: |q control - q CI geometrica| = %.2e °\n', k, max(abs(rad2deg(q3(i_k,:)' - q_geo_ini(:,k)))));
end

%Graficas
t_tot = [t1; t2+t1(end)];
t_tot = [t_tot; t3+t_tot(end)];
t_tot = [t_tot; t4+t_tot(end)];
t_tot = [t_tot; t5+t_tot(end)];

figure;
plot(t_tot,rad2deg(q_tot)); grid on
title('Posiciones articulares (todas las fases)'); xlabel('t [s]'); ylabel('[°]')
legend('q1','q2','q3','q4','q5','q6')

figure;
subplot(3,1,1); plot(t_v(ok),v_real(ok)*1e3); grid on; title('Velocidad del pad (pasadas y cambios de pasada)'); ylabel('[mm/s]')
subplot(3,1,2); plot(t3,ang_n); grid on; title('Angulo entre la pulidora y la normal de la pintura'); ylabel('[°]')
subplot(3,1,3); plot(t3,e_pos*1e3,t3,e_ori); grid on; title('Errores'); legend('posicion [mm]','orientacion [°]'); xlabel('t [s]')

%Planificacion de una pasada: polinomio quintico por tramos (acelera / v constante / frena)
tq = [0:0.01:segs{1}.tramos(end)]; sq = zeros(size(tq)); dsq = sq;
for i=1:length(tq), [sq(i),dsq(i)] = quintico_tramos(tq(i),segs{1}.S,segs{1}.tramos); end
figure;
subplot(2,1,1); plot(tq,sq*1e3); grid on; title('Pasada 1: distancia recorrida s(t) (quintico por tramos)'); ylabel('[mm]')
subplot(2,1,2); plot(tq,dsq*1e3); grid on; title('Pasada 1: velocidad ds/dt'); ylabel('[mm/s]'); xlabel('t [s]')

figure; hold on
%superficie del cofre (corona)
[PH, YY] = meshgrid(linspace(-1.3*deg2rad(phi_lim), 1.3*deg2rad(phi_lim), 30), linspace(y_lim(1)-0.12, y_lim(2)+0.12, 10));
surf(C_eje(1) + Rc*sin(PH), YY, C_eje(3) + Rc*cos(PH), 'FaceColor', [0.75 0.1 0.1], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot3(P_tot(1,:),P_tot(2,:),P_tot(3,:),'--b');
plot3(P3(1,:),P3(2,:),P3(3,:),'k','LineWidth',2);
for i=1:25:n3
    [~,~,~,~,~,~,~,R]=funcionCD_UR30_IK_Engine(q3(i,:),0,0,0,[0 0 0],d_tool);
    quiver3(P3(1,i),P3(2,i),P3(3,i),-0.08*R(1,3),-0.08*R(2,3),-0.08*R(3,3),0,'g','LineWidth',1.5);
end
P_sup = [C_eje(1) + Rc*sin(PH(:))'; YY(:)'; C_eje(3) + Rc*cos(PH(:))'];
lim = [min([P_sup P_aprox],[],2)-0.05, max([P_sup P_aprox],[],2)+0.05];
grid on; axis equal; view(-35,25)
xlim(lim(1,:)); ylim(lim(2,:)); zlim(lim(3,:))
title('Pulido del cofre en zig-zag'); xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]')

%% 10. Conexion a RoboDK
if usar_RoboDK
    RDK = Robolink; %Hacemos la conexión Matlab-RoboDK
    path = RDK.getParam('PATH_LIBRARY'); %Configuración de librería
    RDK.ItemList(); %Para visualizar todos los elementos disponibles en RoboDK
    %RDK.setRunMode(6);
    robot=RDK.Item('UR30'); %Creamos el objeto robot en matlab de la clase UR30 (conectamos el robot a matlab)
    fprintf('Robot configurado:\t %s \n', robot.Name()) %imprimimos para asegurarnos que configuramos adecuadamente

    fprintf('Fase 1: moviendo a la aproximacion ... \n')
    for i=1:length(t1), robot.MoveJ(rad2deg(q1(i,:))); end
    fprintf('Fase 2: apoyando el pad en la pintura ... \n')
    for i=1:length(t2), robot.MoveJ(rad2deg(q2(i,:))); end
    fprintf('Fase 3: puliendo (%d pasadas) ... \n', N_pas)
    for i=1:length(t3), robot.MoveJ(rad2deg(q3(i,:))); end
    fprintf('Fase 4: retirando de la pintura ... \n')
    for i=1:length(t4), robot.MoveJ(rad2deg(q4(i,:))); end
    fprintf('Fase 5: regresando a HOME ... \n')
    for i=1:length(t5), robot.MoveJ(rad2deg(q5(i,:))); end
    estado_final=robot.Joints() %mapeamos el estado actual del robot
end

%% Funciones para solucion
function dq = cc_pulido_UR30(t,q,seg,d_tool)

% Definir valores deseados (curva parametrica recorrida con polinomio quintico)
[Xd, Rd, dXd] = trayectoria_pulido(t, seg);

% Cinematica directa, Jacobiano 6x6 y errores
[~,ep,ew_vec,J] = funcionCD_UR30_IK_Engine(q,Xd(1),Xd(2),Xd(3),Rd,d_tool);
e = [-ep; -ew_vec];        %[X - Xd ; error de orientacion]

Ji = pinv(J); % Calculo inversa

% Matriz de ganancias
kx = 1; ky = 1; kz = 1; ko = 1;
K = diag([kx ky kz ko ko ko]); %Matriz diagonal de ganancias de control

%Definir la ecuación de control cinemático
dq = Ji*(dXd - K*e);
end

function [Xd, Rd, dXd] = trayectoria_pulido(t, seg)
%Planificacion de trayectorias combinando metodos:
% - Metodo 2 (curvas parametricas): la forma del camino (recta o arco de circunferencia)
% - Metodo 3 (polinomio quintico por tramos): como se recorre en el tiempo, s(t)
[s,ds] = quintico_tramos(t, seg.S, seg.tramos);
if strcmp(seg.tipo, 'recta')
    %Recta: P = P0 + u*s, orientacion fija
    Xd  = seg.P0 + seg.u*s;
    Rd  = seg.Rd;
    dXd = [seg.u*ds; 0; 0; 0];     %velocidad lineal deseada y velocidad angular = 0
else
    %Arco sobre la corona del cofre: P = C + Rp*n(phi), con phi = phi0 + s/Rp
    phi  = seg.phi0 + seg.sentido*s/seg.Rp;
    dphi = seg.sentido*ds/seg.Rp;
    [Rd, n] = orient_cofre(phi, seg.R0);       %la pulidora siempre normal a la pintura
    Xd  = seg.C + seg.Rp*n;
    dXd = [seg.Rp*dphi*[cos(phi); 0; -sin(phi)];   %velocidad lineal (tangente al arco)
           dphi*[0; 1; 0]];                        %velocidad angular (giro sobre el eje y)
end
end

function [t,q] = quintico_articular(qa, qb, tf, h)
%Trayectoria de cada articulacion con polinomio quintico (reposo -> reposo)
to=0;
%Matriz de tiempos
A=[   to^5      to^4        to^3        to^2        to      1;...
    5*to^4      4*to^3      3*to^2      2*to        1       0;...
    20*to^3     12*to^2     6*to        2           0       0;...
    tf^5        tf^4        tf^3        tf^2        tf      1;...
    5*tf^4      4*tf^3      3*tf^2      2*tf        1       0;...
    20*tf^3     12*tf^2     6*tf        2           0       0];
t=[to:h:tf]';
q=zeros(length(t),6);
for k=1:6
    %Vector de condiciones
    B=[qa(k);0;0;qb(k);0;0];
    X=inv(A)*B;
    a5=X(1); a4=X(2); a3=X(3); a2=X(4); a1=X(5); a0=X(6);
    q(:,k)=a5*t.^5 + a4*t.^4 + a3*t.^3 + a2*t.^2 + a1.*t + a0;
end
end

function S = coef_quintico(cond, tramos)
%Coeficientes [a5;a4;a3;a2;a1;a0] de cada tramo (tiempo local, to = 0)
N = length(tramos)-1;
S = zeros(6,N);
for k=1:N
    to=0; tf=tramos(k+1)-tramos(k);
    A=[   to^5      to^4        to^3        to^2        to      1;...
        5*to^4      4*to^3      3*to^2      2*to        1       0;...
        20*to^3     12*to^2     6*to        2           0       0;...
        tf^5        tf^4        tf^3        tf^2        tf      1;...
        5*tf^4      4*tf^3      3*tf^2      2*tf        1       0;...
        20*tf^3     12*tf^2     6*tf        2           0       0];
    B=[cond(k,1); cond(k,2); 0; cond(k+1,1); cond(k+1,2); 0];
    S(:,k)=inv(A)*B;
end
end

function [s,ds] = quintico_tramos(t,S,tramos)
%Evalua el polinomio quintico del tramo que corresponde al tiempo t
N = size(S,2);
k = N;
for m=1:N
    if t < tramos(m+1)
        k=m;
        break;
    end
end
tq = min(t, tramos(end)) - tramos(k);      %tiempo local del tramo
a5=S(1,k); a4=S(2,k); a3=S(3,k); a2=S(4,k); a1=S(5,k); a0=S(6,k);
s  = a5*tq^5 + a4*tq^4 + a3*tq^3 + a2*tq^2 + a1*tq + a0;
ds = 5*a5*tq^4 + 4*a4*tq^3 + 3*a3*tq^2 + 2*a2*tq + a1;
if t > tramos(end)
    ds = 0;
end
end

function seg = seg_recta(P0, u, L, t_seg, Rd)
%Segmento recto reposo -> reposo (un tramo quintico)
seg.tipo = 'recta'; seg.P0 = P0; seg.u = u; seg.Rd = Rd;
seg.tramos = [0, t_seg];
seg.S = coef_quintico([0, 0; L, 0], seg.tramos);
end

function seg = seg_arco(C, Rp, phi0, sentido, L, v, t_rampa, R0)
%Pasada de pulido sobre el arco: acelera / velocidad v constante / frena
s_r = v*t_rampa/2;                 %distancia recorrida en cada rampa [m]
t_c = (L - 2*s_r)/v;               %tiempo a velocidad constante [s]
seg.tipo = 'arco'; seg.C = C; seg.Rp = Rp; seg.phi0 = phi0; seg.sentido = sentido; seg.R0 = R0;
seg.tramos = [0, t_rampa, t_rampa + t_c, 2*t_rampa + t_c];
cond = [0,       0;
        s_r,     v;
        L - s_r, v;
        L,       0];               %[s, ds/dt] en cada frontera
seg.S = coef_quintico(cond, seg.tramos);
end

function [error_f, ep, ew_vec, J, xrobot, yrobot, zrobot, R] = funcionCD_UR30_IK_Engine(var, xd, yd, zd, rvd_deg, d_tool)
    q1=var(1); q2=var(2); q3=var(3); q4=var(4); q5=var(5); q6=var(6);

    % Parámetros DH - UR30
    d = [0.2363, 0, 0, 0.2010, 0.1593, 0.1543];
    a = [0, -0.6370, -0.5037, 0, 0, 0];
    alp = [pi/2, 0, 0, pi/2, -pi/2, 0];

    % Matrices DH
    T = eye(4); T_stack = cell(1,6);
    qs = [q1,q2,q3,q4,q5,q6];
    for j=1:6
        ct=cos(qs(j)); st=sin(qs(j)); ca=cos(alp(j)); sa=sin(alp(j));
        Aj = [ct -st*ca st*sa a(j)*ct; st ct*ca -ct*sa a(j)*st; 0 sa ca d(j); 0 0 0 1];
        T = T * Aj; T_stack{j} = T;
    end
    T = T * [1 0 0 0; 0 1 0 0; 0 0 1 d_tool; 0 0 0 1];   % Herramienta (TCP de la pulidora)

    xrobot=T(1,4); yrobot=T(2,4); zrobot=T(3,4); R=T(1:3,1:3);

    % Jacobiano Geométrico
    J = zeros(6,6); o_n = T(1:3,4);
    z_p = [0;0;1]; o_p = [0;0;0];
    J(:,1) = [cross(z_p, o_n - o_p); z_p];
    for j=2:6
        J(:,j) = [cross(T_stack{j-1}(1:3,3), o_n - T_stack{j-1}(1:3,4)); T_stack{j-1}(1:3,3)];
    end

    % Error de Posición
    ep = [xd-xrobot; yd-yrobot; zd-zrobot];

    % Error de Orientación (Vectorial para compatibilidad con J)
    % rvd_deg puede ser el vector UR [°] (formato RoboDK) o directamente la matriz Rd (3x3)
    if isequal(size(rvd_deg),[3 3])
        Rd = rvd_deg;
    else
        Rd = urVectorToRotation(deg2rad(rvd_deg));
    end
    ew_vec = 0.5 * (cross(R(:,1), Rd(:,1)) + cross(R(:,2), Rd(:,2)) + cross(R(:,3), Rd(:,3)));

    % Error escalar para control
    error_f = norm(ep) + norm(ew_vec);

    % Singularidad (paper: sigma_min(J) < 1e-4)
    if min(svd(J)) < 1e-4
        error_f = norm(ep) + norm(ew_vec)+1000;
        disp('Singularidad')
    end
end

function R = urVectorToRotation(rv)
    theta = norm(rv);
    if theta < eps, R = eye(3); return; end
    u = rv / theta;
    Ux = [0 -u(3) u(2); u(3) 0 -u(1); -u(2) u(1) 0];
    R = eye(3) + sin(theta) * Ux + (1 - cos(theta)) * (Ux * Ux);
end

function rv = rotationToURVector(R)
%Matriz de rotacion -> vector de rotacion UR (eje*angulo) [rad]
%(el angulo se calcula con atan2 para no perder precision cerca de 180°:
% con la pulidora hacia abajo el giro es justo de 180°)
w = [R(3,2) - R(2,3); R(1,3) - R(3,1); R(2,1) - R(1,2)];
theta = atan2(norm(w)/2, (trace(R) - 1)/2);
if theta < 1e-9
    rv = [0; 0; 0];
elseif pi - theta < 1e-6
    B = (R + eye(3))/2;
    [~, k] = max(diag(B));
    u = B(:,k)/sqrt(B(k,k));
    rv = u*theta;
else
    u = w/(2*sin(theta));
    rv = u*theta;
end
end

function [q, Q, tiempo_computo] = CI_geometrica_UR30(Td, d_tool, q_ref)
%Cinematica inversa geometrica del UR30 (Lema de atan2, igual que CI_UR3_Geo_posicion.m)
%Td: pose deseada del TCP (4x4) | q_ref: configuracion de referencia para escoger la rama
%Q: las 8 soluciones (hombro, muñeca, codo) | q: la mas cercana a q_ref
tic;
%% Parámetros de DH del robot (UR30)
d1=0.2363; d4=0.2010; d5=0.1593; d6=0.1543;
a2=-0.6370; a3=-0.5037;

%% Pose deseada del robot (se quita la herramienta: 0T6 = 0T7 * inv(6T7))
nx=Td(1,1); ox=Td(1,2); ax=Td(1,3);
ny=Td(2,1); oy=Td(2,2); ay=Td(2,3);
nz=Td(3,1); oz=Td(3,2); az=Td(3,3);
p = Td(1:3,4) - d_tool*Td(1:3,3);
px=p(1); py=p(2); pz=p(3);

%% Solución de CI (las 8 ramas)
Q = [];
for hombro = [1 -1]
    for muneca = [1 -1]
        for codo = [1 -1]
            %Cálculo de q1
            r2 = (px - ax*d6)^2 + (py - ay*d6)^2 - (-d4)^2;
            if r2 < 0, continue; end                      %fuera de alcance
            q1=atan2(py-ay*d6,px-ax*d6)-atan2(-d4, hombro*sqrt(r2));
            %Operaciones preliminares a q5
            S5=muneca*sqrt((-sin(q1)*nx + cos(q1)*ny)^2 + (-sin(q1)*ox + cos(q1)*oy)^2);
            if abs(S5) < 1e-9, continue; end              %singularidad de muñeca (q5 = 0)
            %Cálculo de q5
            q5=atan2(S5,sin(q1)*ax-cos(q1)*ay);
            %Cálculo de q6
            q6=atan2(((-sin(q1)*ox + cos(q1)*oy)/(S5)),((sin(q1)*nx - cos(q1)*ny)/(S5)));
            %Operaciones preliminares
            q234=atan2((-az/S5),(-(cos(q1)*ax + sin(q1)*ay)/(S5)));
            B1= (cos(q1)*px + sin(q1)*py - d5*sin(q234) + d6*cos(q234)*S5);
            B2= (pz - d1 + d5*cos(q234)+d6*sin(q234)*S5);
            A= -2*B2*a2;
            B= 2*B1*a2;
            C= +B1^2 + B2^2 + a2^2 - a3^2;
            if A^2 + B^2 - C^2 < 0, continue; end         %fuera de alcance
            %Cálculo de q2
            q2=atan2(B,A) - atan2(C, codo*sqrt(A^2 + B^2 - C^2));
            q23=atan2((B2-a2*sin(q2))/(a3),(B1-a2*cos(q2))/a3);
            q4=q234-q23;
            q3=q23-q2;
            Q=[Q; q1 q2 q3 q4 q5 q6];
        end
    end
end

%% Se escoge la solucion mas cercana a q_ref (y se lleva cerca de q_ref con +-2pi)
q = [];
if ~isempty(Q)
    dQ = atan2(sin(Q - q_ref(:)'), cos(Q - q_ref(:)'));
    [~, k] = min(sum(dQ.^2, 2));
    q = q_ref(:) + dQ(k,:)';
end
tiempo_computo = toc;
end

function [q, i, error_actual, tiempo_computo] = CI_LM_UR30(q_start, xd, yd, zd, rvd_deg, d_tool)
%Cinematica inversa por Levenberg-Marquardt (LMFINAL_PAPER.m)

% 2. PARÁMETROS DE OPTIMIZACIÓN
max_iter = 1000;
tol = 1e-8;
mu = 1e-3;
q = q_start(:);

% 4. INICIAR MEDICIÓN DE TIEMPO
tic;

for i = 1:max_iter
    % Llamada a la función de cinemática y error
    [error_actual, ep, ew_vec, J] = funcionCD_UR30_IK_Engine(q, xd, yd, zd, rvd_deg, d_tool);

    if error_actual < tol
        break;
    end

    % Vector de error completo (6x1)
    e_vector = [ep; ew_vec];

    % Cálculo de Levenberg-Marquardt
    A = J' * J + mu * eye(6);
    g = J' * e_vector;
    dq = A \ g;

    q_new = q + dq;

    % Evaluar mejora
    error_nuevo = funcionCD_UR30_IK_Engine(q_new, xd, yd, zd, rvd_deg, d_tool);

    if error_nuevo < error_actual
        q = q_new;
        mu = mu / 10; % Aceptar paso
    else
        mu = mu * 10; % Rechazar paso
    end
end

% 5. FINALIZAR MEDICIÓN DE TIEMPO
tiempo_computo = toc;
end

function [Rd, n] = orient_cofre(phi, R0)
%Orientacion de la pulidora sobre la corona del cofre
%Se gira R0 (pulidora vertical en la cima) un angulo phi sobre el eje y de la corona
Ry = [ cos(phi) 0 sin(phi);
       0        1 0;
      -sin(phi) 0 cos(phi)];
Rd = Ry*R0;                 %orientacion deseada: z de la pulidora = -normal
n  = [sin(phi); 0; cos(phi)];   %normal de la pintura (hacia afuera)
end
