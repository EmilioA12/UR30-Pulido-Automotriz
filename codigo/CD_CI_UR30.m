%% Calculo por CD por DH y CI (geometrica y LM) para UR30 - Pulido automotriz

clear; clc; close all

usar_RoboDK = 1;   %1 = conectar con RoboDK, 0 = solo calculo en MATLAB (CD en HOME)

%% Conexion a RoboDK
if usar_RoboDK
    RDK = Robolink; %Hacemos la conexión Matlab-RoboDK
    path = RDK.getParam('PATH_LIBRARY'); %Configuración de librería
    RDK.ItemList(); %Para visualizar todos los elementos disponibles en RoboDK
    robot=RDK.Item('UR30'); %Creamos el objeto robot en matlab de la clase UR30 (conectamos el robot a matlab)
    fprintf('Robot configurado:\t %s \n', robot.Name()) %imprimimos para asegurarnos que configuramos adecuadamente
    j=robot.Joints(); %mapeamos las posiciones angulares de cada articulación del robot
    j=deg2rad(j);
else
    j=deg2rad([0, -90, -90, 0, 90, 0]); %HOME
end

%% 1. CINEMATICA DIRECTA
%% Definir parámetros del robot (DH oficial de Universal Robots - UR30)

%Joint 1
a1=0;
d1=0.2363;
alpha1=pi/2;
theta1=j(1);

%Joint 2
a2=-0.6370;
d2=0;
alpha2=0;
theta2=j(2);

%Joint 3
a3=-0.5037;
d3=0;
alpha3=0;
theta3=j(3);

%Joint 4
a4=0;
d4=0.2010;
alpha4=pi/2;
theta4=j(4);

%Joint 5
a5=0;
d5=0.1593;
alpha5=-pi/2;
theta5=j(5);

%Joint 6
a6=0;
d6=0.1543;
alpha6=0;
theta6=j(6);


%% Realizo transformaciones desde base a brida

T01 = [cos(theta1), -sin(theta1)*cos(alpha1), sin(theta1)*sin(alpha1), a1*cos(theta1);
       sin(theta1), cos(theta1)*cos(alpha1), -cos(theta1)*sin(alpha1), a1*sin(theta1);
           0,            sin(alpha1),                 cos(alpha1),          d1;
           0,                  0                           0                 1        ];

T12 = [cos(theta2), -sin(theta2)*cos(alpha2), sin(theta2)*sin(alpha2), a2*cos(theta2);
       sin(theta2), cos(theta2)*cos(alpha2), -cos(theta2)*sin(alpha2), a2*sin(theta2);
           0,            sin(alpha2),                 cos(alpha2),          d2;
           0,                  0                           0                 1        ];

T23 = [cos(theta3), -sin(theta3)*cos(alpha3), sin(theta3)*sin(alpha3), a3*cos(theta3);
       sin(theta3), cos(theta3)*cos(alpha3), -cos(theta3)*sin(alpha3), a3*sin(theta3);
           0,            sin(alpha3),                 cos(alpha3),          d3;
           0,                  0                           0                 1        ];

T34 = [cos(theta4), -sin(theta4)*cos(alpha4), sin(theta4)*sin(alpha4), a4*cos(theta4);
       sin(theta4), cos(theta4)*cos(alpha4), -cos(theta4)*sin(alpha4), a4*sin(theta4);
           0,            sin(alpha4),                 cos(alpha4),          d4;
           0,                  0                           0                 1        ];

T45 = [cos(theta5), -sin(theta5)*cos(alpha5), sin(theta5)*sin(alpha5), a5*cos(theta5);
       sin(theta5), cos(theta5)*cos(alpha5), -cos(theta5)*sin(alpha5), a5*sin(theta5);
           0,            sin(alpha5),                 cos(alpha5),          d5;
           0,                  0                           0                 1        ];

T56 = [cos(theta6), -sin(theta6)*cos(alpha6), sin(theta6)*sin(alpha6), a6*cos(theta6);
       sin(theta6), cos(theta6)*cos(alpha6), -cos(theta6)*sin(alpha6), a6*sin(theta6);
           0,            sin(alpha6),                 cos(alpha6),          d6;
           0,                  0                           0                 1        ];

CD = T01 * T12 * T23 * T34 * T45 * T56

%% Prosproscesamiento

pos_x = CD(1,4)*1e3
pos_y = CD(2,4)*1e3
pos_z = CD(3,4)*1e3
ori_UR = rad2deg(rotationToURVector(CD(1:3,1:3)))'   %orientacion en formato UR (RoboDK) [°]

if usar_RoboDK
    Pose_RoboDK = robot.Pose()   %comparar con la CD (RoboDK da la posicion en mm)
end

%% 2. CINEMATICA INVERSA: 4 orientaciones distintas (se varia R)
% Puntos de la tarea de pulido:
%   1-3: sobre la corona del cofre (cilindro de radio Rc con eje paralelo a y),
%        pulidora normal a la pintura -> R cambia con el angulo phi
%   4  : panel vertical (puerta / salpicadera), pulidora horizontal girada 15°
Rc = 1.20; P_cima = [0.80; 0; -0.35]; C_eje = P_cima - [0;0;Rc];
d_tool = 0.12;      %TCP de la pulidora sobre el eje z de la brida [m]
q_home = [0, -pi/2, -pi/2, 0, pi/2, 0];

%orientacion de referencia: pulidora vertical hacia abajo, x lo mas cercano al x de la brida en HOME
[~,~,~,~,~,~,~,R_home] = funcionCD_UR30_IK_Engine(q_home,0,0,0,[0 0 0],d_tool);
a0 = [0;0;-1];
xt = R_home(:,1) - (R_home(:,1)'*a0)*a0;  xt = xt/norm(xt);
R0 = [xt, cross(a0,xt), a0];

phi_p = deg2rad([-12, 0, 12]);
y_p   = [-0.15, 0, 0.15];
N_p = 4;
Pd = zeros(3,N_p); Rd_p = zeros(3,3,N_p);
for k=1:3
    [Rd_p(:,:,k), n] = orient_cofre(phi_p(k), R0);
    Pd(:,k) = [C_eje(1); y_p(k); C_eje(3)] + Rc*n;
end
%punto 4: panel vertical (normal de la puerta = -x girada 15° sobre z)
a4p = [cosd(15); sind(15); 0];                         %eje z de la pulidora (contra la puerta)
xt4 = [0;0;-1];  yt4 = cross(a4p, xt4);
Rd_p(:,:,4) = [xt4, yt4, a4p];
Pd(:,4) = [0.95; -0.20; 0.25];

nombres = {'Cofre phi=-12°','Cofre phi=0°','Cofre phi=+12°','Puerta vertical'};
q_geo = zeros(6,N_p); q_LM = zeros(6,N_p);

for k=1:N_p
    Rd = Rd_p(:,:,k);
    Td = [Rd, Pd(:,k); 0 0 0 1];
    rvd_deg = rad2deg(rotationToURVector(Rd))';          %formato UR (RoboDK)

    fprintf('\n=============== Pose %d: %s ===============\n', k, nombres{k});
    fprintf('Posicion deseada [m]: [%.4f, %.4f, %.4f]\n', Pd(:,k));
    fprintf('Orientacion deseada (formato UR) [°]: [%.3f, %.3f, %.3f]\n', rvd_deg);
    disp('Matriz de rotacion deseada R ='); disp(Rd);

    % --- Metodo geometrico ---
    [qg, Qg, t_geo] = CI_geometrica_UR30(Td, d_tool, q_home);
    [~,~,~,~,xg,yg,zg,Rg] = funcionCD_UR30_IK_Engine(qg,0,0,0,[0 0 0],d_tool);
    e_pos_g = norm([xg;yg;zg] - Pd(:,k));
    e_ori_g = rad2deg(acos(max(-1,min(1,(trace(Rd'*Rg)-1)/2))));
    q_geo(:,k) = qg;
    fprintf('-- Geometrico: %d soluciones reales, tiempo %.5f s\n', size(Qg,1), t_geo);
    fprintf('   q [°]: [%.3f, %.3f, %.3f, %.3f, %.3f, %.3f]\n', rad2deg(qg));
    fprintf('   Error CD: posicion %.2e mm | orientacion %.2e °\n', e_pos_g*1e3, e_ori_g);

    % --- Metodo Levenberg-Marquardt (semilla HOME) ---
    [ql, it, err, t_LM] = CI_LM_UR30(q_home, Pd(1,k), Pd(2,k), Pd(3,k), rvd_deg, d_tool);
    ql = q_home(:) + atan2(sin(ql - q_home(:)), cos(ql - q_home(:)));   %mismos angulos, cerca de HOME
    q_LM(:,k) = ql;
    fprintf('-- Levenberg-Marquardt: %d iteraciones, tiempo %.5f s, error final %.3e\n', it, t_LM, err);
    fprintf('   q [°]: [%.3f, %.3f, %.3f, %.3f, %.3f, %.3f]\n', rad2deg(ql));
    fprintf('-- Diferencia geometrico vs LM: %.2e °\n', max(abs(rad2deg(qg - ql))));
end

%% Mover robot a las soluciones de la CI
if usar_RoboDK
    for k=1:N_p
        pause(2);
        fprintf('Moviendo el robot a la pose %d (%s) ... \n', k, nombres{k})
        robot.MoveJ(rad2deg(q_geo(:,k))') %Usamos el comando de MoveJ y movemos el robot
        estado_final=robot.Joints() %mapeamos el estado actual del robot
    end
    pause(2);
    robot.MoveJ(rad2deg(q_home)) %regreso a HOME
end

%% FUNCIONES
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
