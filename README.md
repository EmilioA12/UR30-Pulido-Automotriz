# Pulido automotriz con un robot UR30

Proyecto de robótica: un UR30 pule en zig-zag la corona del cofre de un automóvil, siempre perpendicular a la pintura y a 50 mm/s. Se resolvió en MATLAB y se simuló en RoboDK.

**Reporte (GitHub Pages):** https://emilioa12.github.io/UR30-Pulido-Automotriz/

## Contenido

| Carpeta / archivo | Qué hay |
| --- | --- |
| `index.html`, `css/`, `img/` | La página del reporte |
| `codigo/` | Scripts de MATLAB: cinemática directa e inversa, control cinemático, tarea de pulido y carga de la estación en RoboDK |
| `video/` | Grabación de la simulación en RoboDK |
| `modelos_3D/` | STL (mm) de la carrocería, el pedestal y la pulidora, más el generador en Python |
| `resultados/` | Salidas de consola de cada script |

## Cómo reproducirlo

1. Abre RoboDK con un UR30 y agrega la API de RoboDK al path de MATLAB.
2. Corre `codigo/cargar_escena_UR30.m` una vez (carga el auto, el pedestal y la pulidora).
3. Corre `CD_CI_UR30.m`, `ctrl_cin_quintico_ur30.m`, `ctrl_cin_ur30.m` y `pulido_UR30.m`. Con `usar_RoboDK = 0` funcionan sin RoboDK.
