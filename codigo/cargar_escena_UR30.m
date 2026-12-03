%% Carga de la estacion de pulido en RoboDK: carroceria, pedestal y pulidora para el UR30
% Correr UNA vez con RoboDK abierto y el UR30 en la estacion; despues correr pulido_UR30.m
%
% - Los STL estan en mm.
% - Carroceria, pedestal y cinta estan modelados en coordenadas de la BASE del robot,
%   por eso se cargan colgados del marco de la base con pose identidad. El cofre coincide
%   con el cilindro de pulido_UR30.m (Rc = 1.20 m, cima en [0.80, 0, -0.35] m, eje paralelo a y).
% - La pulidora esta modelada en coordenadas de la BRIDA; la cara del pad queda en z = 120 mm
%   (TCP), igual que d_tool = 0.12 en los scripts.

clear; clc;

%Carpeta con los STL: por defecto la subcarpeta modelos_3D junto a este script.
%Si los STL estan en otro lado, escribe aqui la ruta completa, por ejemplo:
%carpeta = 'C:\Users\miloa\Documents\RoboDK\modelos_3D';
carpeta = fullfile(fileparts(mfilename('fullpath')), 'modelos_3D');
if ~isfile(fullfile(carpeta, 'carroceria.stl'))
    carpeta = uigetdir(pwd, 'Selecciona la carpeta donde estan los STL (carroceria.stl, pulidora_*.stl ...)');
    if isequal(carpeta, 0) || ~isfile(fullfile(carpeta, 'carroceria.stl'))
        error('No se encontro carroceria.stl en la carpeta seleccionada');
    end
end
fprintf('STL en: %s\n', carpeta);
subir_base = 1;     %1 = subir la base del robot 1350 mm para que el coche quede sobre el piso de RoboDK

%% Conexion a RoboDK
RDK = Robolink; %Hacemos la conexión Matlab-RoboDK
robot = RDK.Item('UR30', RDK.ITEM_TYPE_ROBOT); %Creamos el objeto robot en matlab
if ~robot.Valid()
    error('No se encontro el robot UR30 en la estacion de RoboDK');
end
fprintf('Robot configurado:\t %s \n', robot.Name())
base = robot.Parent();   %marco de referencia de la base del robot

%% Se borran los modelos si ya se habian cargado antes (para poder volver a correr el script)
nombres = {'Carroceria','Vidrios','Llantas','Rines','Faros','Calaveras','Cinta zona pulido','Pedestal UR30','Pulidora'};
for k=1:numel(nombres)
    it = RDK.Item(nombres{k});
    if it.Valid() && strcmp(it.Name(), nombres{k})   %Item() regresa la coincidencia mas cercana: se confirma el nombre exacto
        it.Delete();
    end
end

%% Pedestal y base del robot
if subir_base
    P = base.Pose();
    P(3,4) = 1350;                %la base del robot queda a 1.35 m del piso (altura del pedestal)
    base.setPose(P);
end

%% Carroceria (archivo, nombre, color [R G B])
piezas = {
    'carroceria.stl',            'Carroceria',        [0.72 0.05 0.06];   %rojo metalico
    'vidrios.stl',               'Vidrios',           [0.10 0.14 0.20];
    'llantas.stl',               'Llantas',           [0.08 0.08 0.08];
    'rines.stl',                 'Rines',             [0.78 0.78 0.80];
    'faros.stl',                 'Faros',             [0.95 0.95 0.85];
    'calaveras.stl',             'Calaveras',         [0.85 0.08 0.05];
    'cinta_zona_pulido.stl',     'Cinta zona pulido', [0.10 0.35 0.85];   %cinta de enmascarar azul
    'pedestal.stl',              'Pedestal UR30',     [0.45 0.47 0.50]};

for k=1:size(piezas,1)
    obj = RDK.AddFile(fullfile(carpeta, piezas{k,1}), base);  %se cuelga del marco de la base
    if ~obj.Valid(), error('RoboDK no pudo cargar %s', fullfile(carpeta, piezas{k,1})); end
    obj.setPose(eye(4));                                      %ya esta en coordenadas de la base
    obj.setName(piezas{k,2});
    obj.setColor(piezas{k,3});
    fprintf('Cargado: %s\n', piezas{k,2});
end

%% Pulidora como herramienta del robot (TCP en z = 120 mm)
T_tcp = [eye(3), [0; 0; 120]; 0 0 0 1];                 %pose del TCP respecto a la brida [mm]
pulidora = robot.AddTool(T_tcp, 'Pulidora');

partes = {
    'pulidora_1_placa.stl',       [0.75 0.75 0.78];     %placa adaptadora (aluminio)
    'pulidora_2_compensador.stl', [0.15 0.15 0.17];     %compensador de fuerza (fuelle)
    'pulidora_3_motor.stl',       [0.20 0.30 0.60];     %motor
    'pulidora_4_plato.stl',       [0.08 0.08 0.08];     %plato de respaldo
    'pulidora_5_pad.stl',         [1.00 0.55 0.10]};    %pad de espuma Ø150 mm

for k=1:size(partes,1)
    obj = RDK.AddFile(fullfile(carpeta, partes{k,1}));
    if ~obj.Valid(), error('RoboDK no pudo cargar %s', fullfile(carpeta, partes{k,1})); end
    obj.setColor(partes{k,2});
    pulidora.AddGeometry(obj, eye(4));    %copia la geometria a la herramienta (marco de la brida)
    obj.Delete();
end
robot.setPoseTool(pulidora);              %herramienta activa del robot
fprintf('Herramienta lista: %s (TCP z = 120 mm)\n', pulidora.Name());

%% Robot en HOME
robot.MoveJ([0, -90, -90, 0, 90, 0]);
disp('Estacion lista. Ahora corre pulido_UR30.m');
