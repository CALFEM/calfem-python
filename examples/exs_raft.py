# -*- coding: utf-8 -*-
"""
Losa de cimentación sobre terreno elástico (Winkler), con y sin despegue.

Unidades: kN, m. El eje z va hacia abajo: cargas y asientos positivos hacia abajo;
momento positivo = tracción en la cara inferior.
"""

import matplotlib.pyplot as plt
import calfem.plates as cfp

# Losa de 14 x 10 x 0.60 m. Balasto ya corregido por el tamaño de la losa.
Lx, Ly, t = 14.0, 10.0, 0.60
E, nu, kw = 30e6, 0.2, 15e3
coords, topo = cfp.rect_mesh(Lx, Ly, 70, 50)

# Pilares de 0.50 x 0.50 m, combinación con viento fuerte: x, y, N (kN), Mx (kNm, positivo si empuja hacia +x)
pilares = [
    (1, 1, 100, 600), (7, 1, 700, 600), (13, 1, 1200, 600),
    (1, 5, 100, 900), (7, 5, 1000, 900), (13, 5, 1900, 900),
    (1, 9, 100, 600), (7, 9, 700, 600), (13, 9, 1200, 600),
]

losa = cfp.Slab(coords, topo, t, E, nu, kw=kw)
losa.load_area(25 * t)
for x, y, N, Mx in pilares:
    losa.load_column(x, y, N, 0.5, 0.5, Mx=Mx)

for despegue in (False, True):
    r = losa.solve(uplift=despegue)
    print("Con despegue" if despegue else "Terreno que admite tracciones")
    print(f"  Carga / reacción del terreno: {losa.f[0::3].sum():.1f} / {r.soil_forces.sum():.1f} kN")
    print(f"  Asiento máximo / mínimo: {r.w.max()*1000:.2f} / {r.w.min()*1000:.2f} mm")
    print(f"  Presión máxima / mínima: {r.pressure.max():.1f} / {r.pressure.min():.1f} kPa")
    print(f"  Superficie en contacto: {r.contact*100:.1f} %")

inferior, superior = r.reinforcement()
print(f"Armado inferior, máximo x / y: {inferior[:, 0].max():.1f} / {inferior[:, 1].max():.1f} kNm/m")
print(f"Armado superior, máximo x / y: {-superior[:, 0].min():.1f} / {-superior[:, 1].min():.1f} kNm/m")

fig, ejes = plt.subplots(2, 2, figsize=(13, 9))
r.plot(r.w * 1000, "Asiento (mm)", ax=ejes[0, 0], mesh=False)
r.plot(r.pressure, "Presión sobre el terreno (kPa)", ax=ejes[0, 1], mesh=False)
r.plot(inferior[:, 0], "Armado inferior x (kNm/m)", ax=ejes[1, 0], mesh=False)
r.plot(superior[:, 0], "Armado superior x (kNm/m)", ax=ejes[1, 1], mesh=False)
fig.tight_layout()
plt.show()
