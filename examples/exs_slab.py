# -*- coding: utf-8 -*-
"""
Losa maciza en L con un hueco, dos bordes sobre muro y pilares interiores.

Unidades: kN, m. El eje z va hacia abajo: cargas y flechas positivas hacia abajo;
momento positivo = tracción en la cara inferior.
"""

import matplotlib.pyplot as plt
import calfem.plates as cfp

# Geometría: contorno en L, hueco de ascensor y pilares de 0.40 x 0.40 m
contorno = [(0, 0), (12, 0), (12, 6), (6, 6), (6, 11), (0, 11)]
hueco = [(2.5, 7), (4.5, 7), (4.5, 9), (2.5, 9)]
pilares = [(6, 5), (11.5, 0.5), (11.5, 5.5), (5.5, 10.5)]
b = 0.40

coords, topo = cfp.slab_mesh(contorno, 0.20, holes=[hueco], points=pilares[:1])

t, E, nu = 0.25, 30e6, 0.2
losa = cfp.Slab(coords, topo, t, E, nu)

# Muros en los bordes izquierdo e inferior (apoyo simple)
losa.fix(losa.nodes_on((0, 0), (0, 11)))
losa.fix(losa.nodes_on((0, 0), (6, 0)))

# Pilares: su rigidez axial EA/h repartida en su sección (planta de 3 m)
for x, y in pilares:
    losa.add_column(x, y, E * b**2 / 3.0, b, b)

# Cargas: peso propio + cargas muertas + sobrecarga, con coeficientes parciales
losa.load_area(1.35 * (25 * t + 2.0) + 1.5 * 3.0)

r = losa.solve()
inferior, superior = r.reinforcement()

print(f"Elementos: {len(topo)}   Nodos: {len(coords)}")
print(f"Carga total: {losa.f[0::3].sum():.1f} kN")
print(f"Suma de reacciones: {r.reactions.sum() + r.spring_forces.sum():.1f} kN")
print(f"Flecha elástica máxima: {r.w.max() * 1000:.2f} mm")
print(f"Momento inferior de armado, máximo x / y: {inferior[:, 0].max():.1f} / {inferior[:, 1].max():.1f} kNm/m")

# Sobre un pilar el pico depende de la malla: se usa la media en una banda
x, y = pilares[0]
media = r.mean_on_line(superior[:, 0], (x, y - 0.75), (x, y + 0.75))
print(f"Momento superior x sobre el pilar interior, media en 1.50 m: {media:.1f} kNm/m")

fig, ejes = plt.subplots(1, 3, figsize=(15, 5))
r.plot(r.w * 1000, "Flecha (mm)", ax=ejes[0])
r.plot(inferior[:, 0], "Armado inferior x (kNm/m)", ax=ejes[1])
r.plot(superior[:, 0], "Armado superior x (kNm/m)", ax=ejes[2])
fig.tight_layout()
plt.show()
