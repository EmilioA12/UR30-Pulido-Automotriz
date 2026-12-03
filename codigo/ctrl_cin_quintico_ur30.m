%% Control Cinemático de un robot UR30 con polinomio quíntico (satisfacer un punto)
clear; clc; close all;

%Recuerden que todo hasta el momento usa el sistema de unidades mks,
% por lo tanto d[m] angulos [rad] tiempo [s]

usar_RoboDK = 1;   %1 = mandar la trayectoria a RoboDK, 0 = solo simulacion en MATLAB

%condiciones iniciales del robot (HOME)
q1i=deg2rad(0); q2i=deg2rad(-90);  q3i=deg2rad(-90); q4i=deg2rad(0); q5i=deg2rad(90); q6i=deg2rad(0);
qi=[q1i,q2i, q3i, q4i, q5i, q6i];

%% Cinemática directa del punto inicial
[xo,yo,zo]=cin_dir(qi);

%% Trayectorias para x, y, z
%Condiciones iniciales y finales
%Punto deseado: aproximacion de la primera pasada de pulido (10 cm sobre el cofre)
vo=0; aco=0;
xf=0.53; yf=-0.15; zf=-0.28;
vf=0; acf=0;
to=0; tf=10;

%Matriz de tiempos
A=[to^5 to^4 to^3 to^2 to 1;...
    5*to^4 4*to^3 3*to^2 2*to 1 0;...
    20*to^3 12*to^2 6*to 2 0 0;...
    tf^5 tf^4 tf^3 tf^2 tf 1;...
    5*tf^4 4*tf^3 3*tf^2 2*tf 1 0;...
    20*tf^3 12*tf^2 6*tf 2 0 0];

%Vector de condiciones
Bx=[xo;vo;aco;xf;vf;acf];
By=[yo;vo;aco;yf;vf;acf];
Bz=[zo;vo;aco;zf;vf;acf];

%X=A\B;% es lo mismo que X=inv(A)*B Calcula inversa de A y multiplica por B
Cx=inv(A)*Bx; %[a5;a4;a3;a2;a1;a0] de x
Cy=inv(A)*By; %[a5;a4;a3;a2;a1;a0] de y
Cz=inv(A)*Bz; %[a5;a4;a3;a2;a1;a0] de z

%vector de tiempo de simulacion
ti=0; h=0.1; tsim=15;
ts=[ti:h:tsim];

%Solucion utilizando Runge-Kutta 4-5 orden
opciones = odeset('RelTol',1e-8,'AbsTol',1e-10);   %tolerancias finas para precision
[t,q]=ode45(@(t,q) cc_UR30(t,q,Cx,Cy,Cz,tf),ts,qi,opciones);

%% Graficas
%Trayectorias deseadas del quintico
tq=[to:0.001:tf];
figure;
subplot(3,1,1); plot(tq,polyval(Cx,tq),tq,polyval(Cy,tq),tq,polyval(Cz,tq)); grid on; title('Posición deseada'); legend('xd','yd','zd'); ylabel('[m]')
subplot(3,1,2); plot(tq,polyval(polyder(Cx),tq),tq,polyval(polyder(Cy),tq),tq,polyval(polyder(Cz),tq)); grid on; title('Velocidad deseada'); ylabel('[m/s]')
subplot(3,1,3); plot(tq,polyval(polyder(polyder(Cx)),tq),tq,polyval(polyder(polyder(Cy)),tq),tq,polyval(polyder(polyder(Cz)),tq)); grid on; title('Aceleración deseada'); ylabel('[m/s^2]'); xlabel('t [s]')

%Posicion real del robot (cinematica directa de q)
xr=zeros(length(t),1); yr=xr; zr=xr;
for i=1:length(t)
    [xr(i),yr(i),zr(i)]=cin_dir(q(i,:));
end
tc=min(t,tf);
figure;
plot(t,polyval(Cx,tc),'--',t,polyval(Cy,tc),'--',t,polyval(Cz,tc),'--',t,xr,t,yr,t,zr); grid on
title('Deseado vs real'); legend('xd','yd','zd','x','y','z'); xlabel('t [s]'); ylabel('[m]')

figure;
plot3(polyval(Cx,tq),polyval(Cy,tq),polyval(Cz,tq),'--',xr,yr,zr); grid on; view(135,25)
title('Trayectoria en el espacio de trabajo'); legend('Deseada','Real'); xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]')

%Error final en el punto
e_final = norm([xr(end)-xf; yr(end)-yf; zr(end)-zf]);
fprintf('Punto deseado [m]: [%.4f, %.4f, %.4f]\n', xf, yf, zf);
fprintf('Punto alcanzado [m]: [%.4f, %.4f, %.4f]\n', xr(end), yr(end), zr(end));
fprintf('Error final de posicion: %.6f mm\n', e_final*1e3);
fprintf('q final [°]: [%.3f, %.3f, %.3f, %.3f, %.3f, %.3f]\n', rad2deg(q(end,:)));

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
end

%% Funciones para solucion
function dq = cc_UR30(t,q,Cx,Cy,Cz,tf)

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

% Definir valores deseados (polinomio quintico)
if t <= tf
    tq = t;
else
    tq = tf; %despues de tf se queda en el punto final
end
xd = Cx(1)*tq^5 + Cx(2)*tq^4 + Cx(3)*tq^3 + Cx(4)*tq^2 + Cx(5)*tq + Cx(6);
yd = Cy(1)*tq^5 + Cy(2)*tq^4 + Cy(3)*tq^3 + Cy(4)*tq^2 + Cy(5)*tq + Cy(6);
zd = Cz(1)*tq^5 + Cz(2)*tq^4 + Cz(3)*tq^3 + Cz(4)*tq^2 + Cz(5)*tq + Cz(6);
Xd = [xd; yd; zd];

dxd = 5*Cx(1)*tq^4 + 4*Cx(2)*tq^3 + 3*Cx(3)*tq^2 + 2*Cx(4)*tq + Cx(5);
dyd = 5*Cy(1)*tq^4 + 4*Cy(2)*tq^3 + 3*Cy(3)*tq^2 + 2*Cy(4)*tq + Cy(5);
dzd = 5*Cz(1)*tq^4 + 4*Cz(2)*tq^3 + 3*Cz(3)*tq^2 + 2*Cz(4)*tq + Cz(5);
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
