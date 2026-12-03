%% Control Cinemático de un robot UR30 (seguimiento de un circulo - curva parametrica)
clear; clc; close all;

%Recuerden que todo hasta el momento usa el sistema de unidades mks, 
% por lo tanto d[m] angulos [rad] tiempo [s]

usar_RoboDK = 1;   %1 = mandar la trayectoria a RoboDK, 0 = solo simulacion en MATLAB

%condiciones iniciales del robot
q1i=deg2rad(0); q2i=deg2rad(-90);  q3i=deg2rad(-90); q4i=deg2rad(0); q5i=deg2rad(90); q6i=deg2rad(0);
qi=[q1i,q2i, q3i, q4i, q5i, q6i];

%vector de tiempo de simulacion
ti=0; h=0.1; tf=35;
ts=[ti:h:tf];

%Solucion utilizando Runge-Kutta 4-5 orden
opciones = odeset('RelTol',1e-8,'AbsTol',1e-10);   %tolerancias finas para precision
[t,q]=ode45(@cc_UR30,ts,qi,opciones);

%% Graficas
xr=zeros(length(t),1); yr=xr; zr=xr;
for i=1:length(t)
    [xr(i),yr(i),zr(i)]=cin_dir(q(i,:));
end
r = 0.20; w = 2*pi/15;
xd = 0.80 + r*cos(w*t); yd = 0.00 + r*sin(w*t); zd = -0.10*ones(size(t));

figure;
subplot(2,1,1); plot(t,xd,'--',t,yd,'--',t,zd,'--',t,xr,t,yr,t,zr); grid on
title('Deseado vs real'); legend('xd','yd','zd','x','y','z'); ylabel('[m]')
subplot(2,1,2); plot(t,sqrt((xd-xr).^2+(yd-yr).^2+(zd-zr).^2)*1e3); grid on
title('Error de posicion'); ylabel('[mm]'); xlabel('t [s]')

figure;
plot3(xd,yd,zd,'--',xr,yr,zr); grid on; view(135,25)
title('Trayectoria en el espacio de trabajo'); legend('Deseada','Real'); xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]')

e_c = sqrt((xd-xr).^2+(yd-yr).^2+(zd-zr).^2);
fprintf('Error de posicion despues de 10 s: max %.6f mm\n', max(e_c(t>10))*1e3);

%% Conexion a RoboDK
if usar_RoboDK
    RDK = Robolink; %Hacemos la conexión Matlab-RoboDK
    path = RDK.getParam('PATH_LIBRARY'); %Configuración de librería
    RDK.ItemList(); %Para visualizar todos los elementos disponibles en RoboDK
    %RDK.setRunMode(6);
    robot=RDK.Item('UR30'); %Creamos el objeto robot en matlab de la clase UR30 (conectamos el robot a matlab)
    fprintf('Robot configurado:\t %s \n', robot.Name()) %imprimimos para asegurarnos que configuramos adecuadamente

    for i=1:length(t)
        robot.MoveJ(rad2deg(q(i,:)));
    end
    robot.MoveJ(rad2deg(q(end,:)));
end

%% Funciones para solucion
function dq = cc_UR30(t,q)

% Descompongo vector q en q1 ... q6
q1 = q(1); q2 = q(2); q3 = q(3); q4 = q(4); q5 = q(5); q6 = q(6);

% Cinemática Directa
x = 1543*sin(q1)*cos(q5)/10000 + 201*sin(q1)/1000 - 1593*sin(q2)*sin(q3)*sin(q4)*cos(q1)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q1)*cos(q4)/10000 + 5037*sin(q2)*sin(q3)*cos(q1)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q1)*cos(q3)/10000 + 1593*sin(q2)*cos(q1)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q1)*cos(q2)/10000 + 1593*sin(q3)*cos(q1)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q1)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*cos(q1)*cos(q2)*cos(q3)/10000 - 637*cos(q1)*cos(q2)/1000;
y = -1593*sin(q1)*sin(q2)*sin(q3)*sin(q4)/10000 + 1543*sin(q1)*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 + 5037*sin(q1)*sin(q2)*sin(q3)/10000 + 1543*sin(q1)*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 + 1593*sin(q1)*sin(q2)*cos(q3)*cos(q4)/10000 + 1543*sin(q1)*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 + 1593*sin(q1)*sin(q3)*cos(q2)*cos(q4)/10000 + 1593*sin(q1)*sin(q4)*cos(q2)*cos(q3)/10000 - 1543*sin(q1)*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*sin(q1)*cos(q2)*cos(q3)/10000 - 637*sin(q1)*cos(q2)/1000 - 1543*cos(q1)*cos(q5)/10000 - 201*cos(q1)/1000;
z = 1543*sin(q2)*sin(q3)*sin(q4)*sin(q5)/10000 + 1593*sin(q2)*sin(q3)*cos(q4)/10000 + 1593*sin(q2)*sin(q4)*cos(q3)/10000 - 1543*sin(q2)*sin(q5)*cos(q3)*cos(q4)/10000 - 5037*sin(q2)*cos(q3)/10000 - 637*sin(q2)/1000 + 1593*sin(q3)*sin(q4)*cos(q2)/10000 - 1543*sin(q3)*sin(q5)*cos(q2)*cos(q4)/10000 - 5037*sin(q3)*cos(q2)/10000 - 1543*sin(q4)*sin(q5)*cos(q2)*cos(q3)/10000 - 1593*cos(q2)*cos(q3)*cos(q4)/10000 + 2363/10000;
X = [x;
     y;
     z];

% Jacobiano y su inversa/pseudoinversa

j11 = 1593*sin(q1)*sin(q2)*sin(q3)*sin(q4)/10000 - 1543*sin(q1)*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 - 5037*sin(q1)*sin(q2)*sin(q3)/10000 - 1543*sin(q1)*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 - 1593*sin(q1)*sin(q2)*cos(q3)*cos(q4)/10000 - 1543*sin(q1)*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 - 1593*sin(q1)*sin(q3)*cos(q2)*cos(q4)/10000 - 1593*sin(q1)*sin(q4)*cos(q2)*cos(q3)/10000 + 1543*sin(q1)*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000 + 5037*sin(q1)*cos(q2)*cos(q3)/10000 + 637*sin(q1)*cos(q2)/1000 + 1543*cos(q1)*cos(q5)/10000 + 201*cos(q1)/1000;
j12 = -1543*sin(q2)*sin(q3)*sin(q4)*sin(q5)*cos(q1)/10000 - 1593*sin(q2)*sin(q3)*cos(q1)*cos(q4)/10000 - 1593*sin(q2)*sin(q4)*cos(q1)*cos(q3)/10000 + 1543*sin(q2)*sin(q5)*cos(q1)*cos(q3)*cos(q4)/10000 + 5037*sin(q2)*cos(q1)*cos(q3)/10000 + 637*sin(q2)*cos(q1)/1000 - 1593*sin(q3)*sin(q4)*cos(q1)*cos(q2)/10000 + 1543*sin(q3)*sin(q5)*cos(q1)*cos(q2)*cos(q4)/10000 + 5037*sin(q3)*cos(q1)*cos(q2)/10000 + 1543*sin(q4)*sin(q5)*cos(q1)*cos(q2)*cos(q3)/10000 + 1593*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j13 = -1543*sin(q2)*sin(q3)*sin(q4)*sin(q5)*cos(q1)/10000 - 1593*sin(q2)*sin(q3)*cos(q1)*cos(q4)/10000 - 1593*sin(q2)*sin(q4)*cos(q1)*cos(q3)/10000 + 1543*sin(q2)*sin(q5)*cos(q1)*cos(q3)*cos(q4)/10000 + 5037*sin(q2)*cos(q1)*cos(q3)/10000 - 1593*sin(q3)*sin(q4)*cos(q1)*cos(q2)/10000 + 1543*sin(q3)*sin(q5)*cos(q1)*cos(q2)*cos(q4)/10000 + 5037*sin(q3)*cos(q1)*cos(q2)/10000 + 1543*sin(q4)*sin(q5)*cos(q1)*cos(q2)*cos(q3)/10000 + 1593*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j14 = -1543*sin(q2)*sin(q3)*sin(q4)*sin(q5)*cos(q1)/10000 - 1593*sin(q2)*sin(q3)*cos(q1)*cos(q4)/10000 - 1593*sin(q2)*sin(q4)*cos(q1)*cos(q3)/10000 + 1543*sin(q2)*sin(q5)*cos(q1)*cos(q3)*cos(q4)/10000 - 1593*sin(q3)*sin(q4)*cos(q1)*cos(q2)/10000 + 1543*sin(q3)*sin(q5)*cos(q1)*cos(q2)*cos(q4)/10000 + 1543*sin(q4)*sin(q5)*cos(q1)*cos(q2)*cos(q3)/10000 + 1593*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j15 = -1543*sin(q1)*sin(q5)/10000 + 1543*sin(q2)*sin(q3)*cos(q1)*cos(q4)*cos(q5)/10000 + 1543*sin(q2)*sin(q4)*cos(q1)*cos(q3)*cos(q5)/10000 + 1543*sin(q3)*sin(q4)*cos(q1)*cos(q2)*cos(q5)/10000 - 1543*cos(q1)*cos(q2)*cos(q3)*cos(q4)*cos(q5)/10000;
j16 = 0;
j21 = 1543*sin(q1)*cos(q5)/10000 + 201*sin(q1)/1000 - 1593*sin(q2)*sin(q3)*sin(q4)*cos(q1)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q1)*cos(q4)/10000 + 5037*sin(q2)*sin(q3)*cos(q1)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q1)*cos(q3)/10000 + 1593*sin(q2)*cos(q1)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q1)*cos(q2)/10000 + 1593*sin(q3)*cos(q1)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q1)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*cos(q1)*cos(q2)*cos(q3)/10000 - 637*cos(q1)*cos(q2)/1000;
j22 = -1543*sin(q1)*sin(q2)*sin(q3)*sin(q4)*sin(q5)/10000 - 1593*sin(q1)*sin(q2)*sin(q3)*cos(q4)/10000 - 1593*sin(q1)*sin(q2)*sin(q4)*cos(q3)/10000 + 1543*sin(q1)*sin(q2)*sin(q5)*cos(q3)*cos(q4)/10000 + 5037*sin(q1)*sin(q2)*cos(q3)/10000 + 637*sin(q1)*sin(q2)/1000 - 1593*sin(q1)*sin(q3)*sin(q4)*cos(q2)/10000 + 1543*sin(q1)*sin(q3)*sin(q5)*cos(q2)*cos(q4)/10000 + 5037*sin(q1)*sin(q3)*cos(q2)/10000 + 1543*sin(q1)*sin(q4)*sin(q5)*cos(q2)*cos(q3)/10000 + 1593*sin(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j23 = -1543*sin(q1)*sin(q2)*sin(q3)*sin(q4)*sin(q5)/10000 - 1593*sin(q1)*sin(q2)*sin(q3)*cos(q4)/10000 - 1593*sin(q1)*sin(q2)*sin(q4)*cos(q3)/10000 + 1543*sin(q1)*sin(q2)*sin(q5)*cos(q3)*cos(q4)/10000 + 5037*sin(q1)*sin(q2)*cos(q3)/10000 - 1593*sin(q1)*sin(q3)*sin(q4)*cos(q2)/10000 + 1543*sin(q1)*sin(q3)*sin(q5)*cos(q2)*cos(q4)/10000 + 5037*sin(q1)*sin(q3)*cos(q2)/10000 + 1543*sin(q1)*sin(q4)*sin(q5)*cos(q2)*cos(q3)/10000 + 1593*sin(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j24 = -1543*sin(q1)*sin(q2)*sin(q3)*sin(q4)*sin(q5)/10000 - 1593*sin(q1)*sin(q2)*sin(q3)*cos(q4)/10000 - 1593*sin(q1)*sin(q2)*sin(q4)*cos(q3)/10000 + 1543*sin(q1)*sin(q2)*sin(q5)*cos(q3)*cos(q4)/10000 - 1593*sin(q1)*sin(q3)*sin(q4)*cos(q2)/10000 + 1543*sin(q1)*sin(q3)*sin(q5)*cos(q2)*cos(q4)/10000 + 1543*sin(q1)*sin(q4)*sin(q5)*cos(q2)*cos(q3)/10000 + 1593*sin(q1)*cos(q2)*cos(q3)*cos(q4)/10000;
j25 = 1543*sin(q1)*sin(q2)*sin(q3)*cos(q4)*cos(q5)/10000 + 1543*sin(q1)*sin(q2)*sin(q4)*cos(q3)*cos(q5)/10000 + 1543*sin(q1)*sin(q3)*sin(q4)*cos(q2)*cos(q5)/10000 - 1543*sin(q1)*cos(q2)*cos(q3)*cos(q4)*cos(q5)/10000 + 1543*sin(q5)*cos(q1)/10000;
j26 = 0;
j31 = 0;
j32 = -1593*sin(q2)*sin(q3)*sin(q4)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 + 5037*sin(q2)*sin(q3)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 + 1593*sin(q2)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 + 1593*sin(q3)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*cos(q2)*cos(q3)/10000 - 637*cos(q2)/1000;
j33 = -1593*sin(q2)*sin(q3)*sin(q4)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 + 5037*sin(q2)*sin(q3)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 + 1593*sin(q2)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 + 1593*sin(q3)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*cos(q2)*cos(q3)/10000;
j34 = -1593*sin(q2)*sin(q3)*sin(q4)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 + 1593*sin(q2)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 + 1593*sin(q3)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000;
j35 = 1543*sin(q2)*sin(q3)*sin(q4)*cos(q5)/10000 - 1543*sin(q2)*cos(q3)*cos(q4)*cos(q5)/10000 - 1543*sin(q3)*cos(q2)*cos(q4)*cos(q5)/10000 - 1543*sin(q4)*cos(q2)*cos(q3)*cos(q5)/10000;
j36 = 0;

J = [j11 j12 j13 j14 j15 j16;
     j21 j22 j23 j24 j25 j26;
     j31 j32 j33 j34 j35 j36]; %Construcción de jacobiano

Ji = pinv(J); % Calculo pseudoinversa - J es de 3x6 (no es cuadrada)

% Definir valores deseados
% Metodo 2 (curva parametrica): circulo horizontal sobre el cofre,
% como la pasada orbital de una pulidora
r = 0.20; w = 2*pi/15;
xd = 0.80 + r*cos(w*t);
yd =  0.00 + r*sin(w*t);
zd = -0.10;
Xd = [xd; yd; zd];

dxd = -r*w*sin(w*t);
dyd =  r*w*cos(w*t);
dzd = 0;
dXd = [dxd; dyd; dzd];

% Matriz de ganancias
kx = 1; ky = 1; kz=1;
K = [kx 0 0;
      0 ky 0
      0 0 kz]; %Matriz diagonal de ganancias de control


%Definir la ecuación de control cinemático
dq = Ji*(dXd - K*(X-Xd));
end

function [x,y,z]=cin_dir(q)
q1 = q(1); q2 = q(2); q3 = q(3); q4 = q(4); q5 = q(5); q6 = q(6);

x = 1543*sin(q1)*cos(q5)/10000 + 201*sin(q1)/1000 - 1593*sin(q2)*sin(q3)*sin(q4)*cos(q1)/10000 + 1543*sin(q2)*sin(q3)*sin(q5)*cos(q1)*cos(q4)/10000 + 5037*sin(q2)*sin(q3)*cos(q1)/10000 + 1543*sin(q2)*sin(q4)*sin(q5)*cos(q1)*cos(q3)/10000 + 1593*sin(q2)*cos(q1)*cos(q3)*cos(q4)/10000 + 1543*sin(q3)*sin(q4)*sin(q5)*cos(q1)*cos(q2)/10000 + 1593*sin(q3)*cos(q1)*cos(q2)*cos(q4)/10000 + 1593*sin(q4)*cos(q1)*cos(q2)*cos(q3)/10000 - 1543*sin(q5)*cos(q1)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*cos(q1)*cos(q2)*cos(q3)/10000 - 637*cos(q1)*cos(q2)/1000;
y = -1593*sin(q1)*sin(q2)*sin(q3)*sin(q4)/10000 + 1543*sin(q1)*sin(q2)*sin(q3)*sin(q5)*cos(q4)/10000 + 5037*sin(q1)*sin(q2)*sin(q3)/10000 + 1543*sin(q1)*sin(q2)*sin(q4)*sin(q5)*cos(q3)/10000 + 1593*sin(q1)*sin(q2)*cos(q3)*cos(q4)/10000 + 1543*sin(q1)*sin(q3)*sin(q4)*sin(q5)*cos(q2)/10000 + 1593*sin(q1)*sin(q3)*cos(q2)*cos(q4)/10000 + 1593*sin(q1)*sin(q4)*cos(q2)*cos(q3)/10000 - 1543*sin(q1)*sin(q5)*cos(q2)*cos(q3)*cos(q4)/10000 - 5037*sin(q1)*cos(q2)*cos(q3)/10000 - 637*sin(q1)*cos(q2)/1000 - 1543*cos(q1)*cos(q5)/10000 - 201*cos(q1)/1000;
z = 1543*sin(q2)*sin(q3)*sin(q4)*sin(q5)/10000 + 1593*sin(q2)*sin(q3)*cos(q4)/10000 + 1593*sin(q2)*sin(q4)*cos(q3)/10000 - 1543*sin(q2)*sin(q5)*cos(q3)*cos(q4)/10000 - 5037*sin(q2)*cos(q3)/10000 - 637*sin(q2)/1000 + 1593*sin(q3)*sin(q4)*cos(q2)/10000 - 1543*sin(q3)*sin(q5)*cos(q2)*cos(q4)/10000 - 5037*sin(q3)*cos(q2)/10000 - 1543*sin(q4)*sin(q5)*cos(q2)*cos(q3)/10000 - 1593*cos(q2)*cos(q3)*cos(q4)/10000 + 2363/10000;
end
