"""Genera los modelos 3D (STL binario, en mm) para la estacion de pulido UR30 en RoboDK.

Carroceria, pedestal y cinta: en coordenadas de la BASE del robot (se cargan con pose identidad).
Pulidora: en coordenadas de la BRIDA (z = eje de la herramienta), cara del pad en z = 120 mm.
El cofre coincide exactamente con el cilindro de pulido_UR30.m:
   Rc = 1.20 m, P_cima = [0.80, 0, -0.35] m, eje paralelo a y.
"""
import numpy as np, struct, os, sys

OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/modelos/stl'
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------- utilidades
def write_stl(path, tris, name):
    tris = np.asarray(tris, dtype=np.float64)
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    L = np.linalg.norm(n, axis=1, keepdims=True); L[L == 0] = 1
    n = n / L
    with open(path, 'wb') as f:
        f.write(name.encode()[:80].ljust(80, b' '))
        f.write(struct.pack('<I', len(tris)))
        rec = np.zeros(len(tris), dtype=[('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')])
        rec['n'] = n; rec['v'] = tris
        f.write(rec.tobytes())
    return len(tris)

def grid_tris(P, close_u=False, close_v=False, flip=False):
    """P: (nu, nv, 3) -> triangulos de la malla estructurada."""
    nu, nv, _ = P.shape
    T = []
    iu = range(nu if close_u else nu - 1)
    iv = range(nv if close_v else nv - 1)
    for i in iu:
        i2 = (i + 1) % nu
        for j in iv:
            j2 = (j + 1) % nv
            a, b, c, d = P[i, j], P[i2, j], P[i2, j2], P[i, j2]
            if flip:
                T += [[a, c, b], [a, d, c]]
            else:
                T += [[a, b, c], [a, c, d]]
    return T

def cyl_z(r, z0, z1, n=72, cap0=True, cap1=True, x=0, y=0):
    """Cilindro con eje z (para la pulidora y el pedestal)."""
    t = np.linspace(0, 2*np.pi, n, endpoint=False)
    c = np.stack([x + r*np.cos(t), y + r*np.sin(t)], 1)
    T = []
    for k in range(n):
        a0 = [*c[k], z0]; b0 = [*c[(k+1) % n], z0]
        a1 = [*c[k], z1]; b1 = [*c[(k+1) % n], z1]
        T += [[a0, b0, b1], [a0, b1, a1]]
        if cap0: T.append([[x, y, z0], b0, a0])
        if cap1: T.append([[x, y, z1], a1, b1])
    return T

def revolve_z(profile, n=96):
    """Superficie de revolucion alrededor de z. profile: lista (r, z)."""
    t = np.linspace(0, 2*np.pi, n, endpoint=False)
    pr = np.asarray(profile, float)
    P = np.zeros((n, len(pr), 3))
    for i, ti in enumerate(t):
        P[i, :, 0] = pr[:, 0]*np.cos(ti); P[i, :, 1] = pr[:, 0]*np.sin(ti); P[i, :, 2] = pr[:, 1]
    return grid_tris(P, close_u=True)

def box(x0, x1, y0, y1, z0, z1):
    v = np.array([[x0,y0,z0],[x1,y0,z0],[x1,y1,z0],[x0,y1,z0],[x0,y0,z1],[x1,y0,z1],[x1,y1,z1],[x0,y1,z1]])
    f = [(0,2,1),(0,3,2),(4,5,6),(4,6,7),(0,1,5),(0,5,4),(1,2,6),(1,6,5),(2,3,7),(2,7,6),(3,0,4),(3,4,7)]
    return [[v[a], v[b], v[c]] for a, b, c in f]

M = 1000.0  # m -> mm

# ================================================================= CARROCERIA
Rc, XC, ZCIMA = 1.20, 0.80, -0.35
ZEJE = ZCIMA - Rc
X0, X1 = 0.25, 4.85            # defensa delantera / trasera
Z_PISO = -1.35                 # piso del taller (robot sobre pedestal de 1.35 m)
Z_FONDO = -1.17                # bajo de la carroceria
Z_ESTRIBO = -1.12              # parte baja de los costados
R_RUEDA, R_ARCO = 0.32, 0.36
X_EJES = [1.15, 3.90]
Z_RUEDA = Z_PISO + R_RUEDA
Y_TUNEL = 0.62                 # inicio del hueco de las ruedas

def z_cofre(x):
    return ZEJE + np.sqrt(Rc**2 - (x - XC)**2)

def lerp(a, b, u): return a + (b - a)*u

def perfil(x):
    """Parametros de la seccion en x: z_top, w_top, z_sh (hombro), W (semiancho)."""
    if x <= 0.40:                                   # nariz
        u = (0.40 - x)/0.15
        ztop = -0.66 + (z_cofre(0.40) + 0.66)*np.sqrt(max(0.0, 1 - u**2))
        wtop = 0.70; zsh = ztop - 0.10
    elif x <= 1.20:                                 # COFRE (cilindro exacto)
        ztop = z_cofre(x); wtop = 0.70; zsh = ztop - 0.10
    elif x <= 2.10:                                 # parabrisas
        u = (x - 1.20)/0.90
        ztop = lerp(z_cofre(1.20), 0.12, 1 - (1 - u)**2)
        wtop = lerp(0.70, 0.58, u); zsh = lerp(z_cofre(1.20) - 0.10, -0.47, u)
    elif x <= 3.40:                                 # techo
        u = (x - 2.10)/1.30
        ztop = 0.12 + 0.03*np.sin(np.pi*u); wtop = 0.58; zsh = lerp(-0.47, -0.45, u)
    elif x <= 4.15:                                 # medallon
        u = (x - 3.40)/0.75
        ztop = lerp(0.12, -0.33, u**2); wtop = lerp(0.58, 0.70, u); zsh = lerp(-0.45, -0.41, u)
    elif x <= 4.70:                                 # cajuela
        u = (x - 4.15)/0.55
        ztop = lerp(-0.33, -0.36, u); wtop = 0.70; zsh = ztop - 0.08
    else:                                           # cola
        u = (x - 4.70)/0.15
        ztop = -0.70 + 0.34*np.sqrt(max(0.0, 1 - u**2)); wtop = 0.70; zsh = ztop - 0.08
    # semiancho en planta (nariz y cola redondeadas)
    if x < 0.70:
        W = 0.80 + 0.10*np.sqrt(max(0.0, 1 - ((0.70 - x)/0.45)**2))
    elif x > 4.45:
        W = 0.84 + 0.06*np.sqrt(max(0.0, 1 - ((x - 4.45)/0.40)**2))
    else:
        W = 0.90
    # costado bajo: estribo o arco de rueda
    zs = Z_ESTRIBO
    for xe in X_EJES:
        if abs(x - xe) < R_ARCO:
            zs = max(zs, Z_RUEDA + np.sqrt(R_ARCO**2 - (x - xe)**2))
    return ztop, wtop, zsh, W, zs

def seccion(x):
    """Media seccion (y >= 0) desde el centro del fondo hasta el centro del techo,
    siempre con el mismo numero de puntos. Devuelve (y, z, etiqueta_tramo)."""
    ztop, wtop, zsh, W, zs = perfil(x)
    rb = 0.06
    pts = []
    def add(ys, zs_, tag):
        for a, b in zip(ys, zs_):
            if pts and abs(pts[-1][0] - a) < 1e-12 and abs(pts[-1][1] - b) < 1e-12:
                continue
            pts.append((a, b, tag))
    add(np.linspace(0, Y_TUNEL, 7), np.full(7, Z_FONDO), 'fondo')
    add(np.full(5, Y_TUNEL), np.linspace(Z_FONDO, zs, 5), 'tunel')
    add(np.linspace(Y_TUNEL, W - rb, 5), np.full(5, zs), 'estribo')
    t = np.linspace(-np.pi/2, 0, 5)
    add(W - rb + rb*np.cos(t), zs + rb + rb*np.sin(t), 'estribo')
    add(np.full(7, W), np.linspace(zs + rb, zsh, 7), 'costado')
    t = np.linspace(0, np.pi/2, 19)
    add(wtop + (W - wtop)*np.cos(t), zsh + (ztop - zsh)*np.sin(t), 'hombro')
    add(np.linspace(wtop, 0, 15), np.full(15, ztop), 'techo')
    return pts

# estaciones en x (finas en el cofre: 5 mm -> error de cuerda < 0.003 mm)
xs = np.unique(np.concatenate([
    np.linspace(X0, 0.40, 16), np.arange(0.40, 1.20, 0.005), np.linspace(1.20, 2.10, 46),
    np.linspace(2.10, 3.40, 27), np.linspace(3.40, 4.15, 31), np.linspace(4.15, 4.70, 12),
    np.linspace(4.70, X1, 16), np.array([x for xe in X_EJES for x in np.linspace(xe - R_ARCO, xe + R_ARCO, 37)])]))

half = [seccion(x) for x in xs]
npts = {len(h) for h in half}
assert len(npts) == 1, npts
nh = npts.pop()
# seccion completa: lado +y (centro abajo -> centro arriba) y lado -y de regreso
S = np.zeros((len(xs), 2*nh - 2, 3)); TAG = []
for i, (x, h) in enumerate(zip(xs, half)):
    full = h + [(-a, b, t) for (a, b, t) in reversed(h[1:-1])]
    S[i, :, 0] = x; S[i, :, 1] = [p[0] for p in full]; S[i, :, 2] = [p[1] for p in full]
    if i == 0: TAG = [p[2] for p in full]
ns = S.shape[1]

def es_vidrio(x, y, z, tag):
    ztop, wtop, zsh, W, zs = perfil(x)
    if tag not in ('hombro', 'techo') or z < zsh + 0.04:
        return False
    ay = abs(y)
    if 1.24 <= x <= 2.07:                    # parabrisas + ventanas delanteras
        return abs(ay - wtop) > 0.035          # pilar A
    if 2.07 < x <= 3.43:                     # ventanas laterales (el techo plano es pintura)
        return tag == 'hombro' and ay > wtop + 0.02 and abs(x - 2.75) > 0.05   # pilar B
    if 3.43 < x <= 4.10:                     # medallon + ventana trasera
        return abs(ay - wtop) > 0.035          # pilar C
    return False

pintura, vidrio = [], []
for i in range(len(xs) - 1):
    for j in range(ns):
        j2 = (j + 1) % ns
        a, b, c, d = S[i, j], S[i+1, j], S[i+1, j2], S[i, j2]
        cen = (a + b + c + d)/4
        tag = TAG[j] if TAG[j] == TAG[j2] else TAG[j]
        quad = [[a, c, b], [a, d, c]]          # normales hacia afuera
        (vidrio if es_vidrio(cen[0], cen[1], cen[2], tag) else pintura).extend(quad)

# tapas delantera y trasera (abanico)
for i, flip in [(0, False), (len(xs) - 1, True)]:
    cen = S[i].mean(0)
    for j in range(ns):
        a, b = S[i, j], S[i, (j + 1) % ns]
        pintura.append([cen, a, b] if not flip else [cen, b, a])

# -------- llantas y rines (eje paralelo a y)
def rueda(xe, lado):
    yc_out = lado*0.885; yc_in = lado*0.665
    n = 72; t = np.linspace(0, 2*np.pi, n, endpoint=False)
    llanta, rin = [], []
    # perfil de la llanta en (r, y): banda de rodamiento redondeada + costados
    prof = [(0.20, yc_in), (0.29, yc_in), (0.315, yc_in + lado*0.02), (0.32, yc_in + lado*0.06),
            (0.32, yc_out - lado*0.06), (0.315, yc_out - lado*0.02), (0.29, yc_out), (0.20, yc_out)]
    P = np.zeros((n, len(prof), 3))
    for k, tk in enumerate(t):
        for m, (r, y) in enumerate(prof):
            P[k, m] = [xe + r*np.cos(tk), y, Z_RUEDA + r*np.sin(tk)]
    llanta += grid_tris(P, close_u=True, flip=(lado < 0))
    # rin: disco hundido con 5 rayos + maza
    yr = yc_out - lado*0.025
    prof_r = [(0.20, yc_out), (0.20, yr), (0.07, yr - lado*0.01), (0.045, yr + lado*0.005), (0.0, yr + lado*0.005)]
    P = np.zeros((n, len(prof_r), 3))
    for k, tk in enumerate(t):
        for m, (r, y) in enumerate(prof_r):
            P[k, m] = [xe + r*np.cos(tk), y, Z_RUEDA + r*np.sin(tk)]
    rin += grid_tris(P, close_u=True, flip=(lado < 0))
    for k in range(5):
        a = 2*np.pi*k/5
        for (r0, r1, w) in [(0.06, 0.195, 0.025)]:
            c, s = np.cos(a), np.sin(a); pc, ps = -s, c
            y0, y1 = yr - lado*0.002, yr + lado*0.012
            quad = []
            for (rr, ww) in [(r0, -w), (r1, -w), (r1, w), (r0, w)]:
                quad.append((xe + rr*c + ww*pc, Z_RUEDA + rr*s + ww*ps))
            v0 = [[qx, y0, qz] for qx, qz in quad]; v1 = [[qx, y1, qz] for qx, qz in quad]
            for m in range(4):
                m2 = (m + 1) % 4
                rin += [[v0[m], v0[m2], v1[m2]], [v0[m], v1[m2], v1[m]]]
            rin += [[v1[0], v1[1], v1[2]], [v1[0], v1[2], v1[3]]]
    # disco interior para cerrar
    yi = yc_in
    for k in range(n):
        a0 = [xe + 0.20*np.cos(t[k]), yi, Z_RUEDA + 0.20*np.sin(t[k])]
        a1 = [xe + 0.20*np.cos(t[(k+1) % n]), yi, Z_RUEDA + 0.20*np.sin(t[(k+1) % n])]
        rin.append([[xe, yi, Z_RUEDA], a0, a1])
    return llanta, rin

llantas, rines = [], []
for xe in X_EJES:
    for lado in (1, -1):
        l, r = rueda(xe, lado); llantas += l; rines += r

# -------- faros (delanteros) y calaveras (traseras): parches sobre la carroceria
def parche(x_fn, y0, y1, z0, z1, off, nu=8, nv=6):
    """Parche siguiendo la tapa/nariz: x = x_fn(y,z) + off (hacia afuera)."""
    P = np.zeros((nu, nv, 3))
    for i, y in enumerate(np.linspace(y0, y1, nu)):
        for j, z in enumerate(np.linspace(z0, z1, nv)):
            P[i, j] = [x_fn(y, z) + off, y, z]
    return P

luces_f, luces_t = [], []
for lado in (1, -1):
    P = parche(lambda y, z: X0, lado*0.55, lado*0.78, -0.80, -0.70, -0.003)
    luces_f += grid_tris(P, flip=(lado > 0))
    P = parche(lambda y, z: X1, lado*0.55, lado*0.80, -0.62, -0.52, 0.003)
    luces_t += grid_tris(P, flip=(lado < 0))

# -------- cinta de enmascarar alrededor de la zona de pulido (0.5 mm sobre la pintura)
PHI_Z = np.deg2rad(12) + 0.075/Rc         # zona que toca el pad (pasadas + radio del pad)
Y_Z = 0.15 + 0.075
ANCHO = 0.018; ELEV = 0.0005
cinta = []
def tira_phi(y0, y1, ph0, ph1, n=60):
    P = np.zeros((n, 2, 3))
    for i, ph in enumerate(np.linspace(ph0, ph1, n)):
        for j, y in enumerate((y0, y1)):
            r = Rc + ELEV
            P[i, j] = [XC + r*np.sin(ph), y, ZEJE + r*np.cos(ph)]
    return P
ph_c = ANCHO/Rc
cinta += grid_tris(tira_phi(Y_Z, Y_Z + ANCHO, -PHI_Z - ph_c, PHI_Z + ph_c), flip=True)
cinta += grid_tris(tira_phi(-Y_Z - ANCHO, -Y_Z, -PHI_Z - ph_c, PHI_Z + ph_c), flip=True)
cinta += grid_tris(tira_phi(-Y_Z, Y_Z, -PHI_Z - ph_c, -PHI_Z, n=4), flip=True)
cinta += grid_tris(tira_phi(-Y_Z, Y_Z, PHI_Z, PHI_Z + ph_c, n=4), flip=True)

# -------- pedestal del robot (base del robot en z = 0)
pedestal = []
pedestal += cyl_z(0.150, -0.020, 0.0)                 # placa superior
pedestal += cyl_z(0.110, Z_PISO + 0.020, -0.020, cap0=False, cap1=False)   # columna
pedestal += box(-0.225, 0.225, -0.225, 0.225, Z_PISO, Z_PISO + 0.020)       # placa al piso

piezas_coche = {
    'carroceria.stl': pintura, 'vidrios.stl': vidrio, 'llantas.stl': llantas, 'rines.stl': rines,
    'faros.stl': luces_f, 'calaveras.stl': luces_t, 'cinta_zona_pulido.stl': cinta, 'pedestal.stl': pedestal,
}
for nom, T in piezas_coche.items():
    n = write_stl(os.path.join(OUT, nom), np.asarray(T)*M, nom[:-4])
    print(f'{nom:28s} {n:7d} triangulos')

# ================================================================= PULIDORA (marco de la brida)
# z = 0: cara de la brida del UR30 | z = 120 mm: cara del pad (TCP)
pul = {}
# placa adaptadora ISO (aluminio) con 4 tornillos
T = cyl_z(0.045, 0.0, 0.010)
for k in range(4):
    a = np.pi/4 + k*np.pi/2
    T += cyl_z(0.0045, 0.010, 0.014, n=16, x=0.0315*np.cos(a), y=0.0315*np.sin(a))
pul['pulidora_1_placa.stl'] = T
# compensador de fuerza (fuelle neumatico): perfil ondulado
prof = [(0.0, 0.010), (0.050, 0.010)]
for k, z in enumerate(np.linspace(0.010, 0.040, 13)):
    prof.append((0.050 if k % 2 == 0 else 0.044, z))
prof += [(0.050, 0.040), (0.0, 0.040)]
pul['pulidora_2_compensador.stl'] = revolve_z(prof)
# motor (carcasa) con aletas y caja de conexion lateral
prof = [(0.0, 0.040), (0.040, 0.040)]
for k, z in enumerate(np.linspace(0.044, 0.080, 10)):
    prof += [(0.040, z - 0.002), (0.043, z - 0.001), (0.043, z + 0.001), (0.040, z + 0.002)]
prof += [(0.040, 0.085), (0.030, 0.088), (0.0, 0.088)]
T = revolve_z(prof)
T += box(0.036, 0.062, -0.016, 0.016, 0.050, 0.078)        # caja del conector
T += cyl_z(0.008, 0.078, 0.092, n=20, x=0.052, y=0.0)        # prensaestopas del cable
pul['pulidora_3_motor.stl'] = T
# flecha + plato de respaldo
prof = [(0.0, 0.088), (0.015, 0.088), (0.015, 0.096), (0.065, 0.100), (0.070, 0.104), (0.070, 0.108), (0.0, 0.108)]
pul['pulidora_4_plato.stl'] = revolve_z(prof)
# pad de espuma Ø150 (cara en z = 120 = TCP), borde redondeado
prof = [(0.0, 0.108), (0.072, 0.108), (0.075, 0.111), (0.075, 0.117), (0.072, 0.120), (0.0, 0.120)]
pul['pulidora_5_pad.stl'] = revolve_z(prof)

for nom, T in pul.items():
    n = write_stl(os.path.join(OUT, nom), np.asarray(T)*M, nom[:-4])
    print(f'{nom:28s} {n:7d} triangulos')

np.save('/home/claude/modelos/secciones.npy', S)
