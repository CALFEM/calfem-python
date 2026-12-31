# CALFEM para Python

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Documentación](https://img.shields.io/badge/Docs-ReadTheDocs-green.svg)](https://calfem-for-python.readthedocs.io/en/latest/)
[![PyPI](https://img.shields.io/pypi/v/calfem-python)](https://pypi.org/project/calfem-python/)

**CALFEM** (*Computer Aided Learning of the Finite Element Method*) es una herramienta interactiva para el aprendizaje y aplicación del **Método de Elementos Finitos (MEF)**. Originalmente desarrollado para MATLAB por la División de Mecánica Estructural de la Universidad de Lund (Suecia) desde finales de los años 70, ahora está disponible para Python como software de código abierto.

---

## 📚 Sobre CALFEM

CALFEM para Python es una adaptación de la versión original de MATLAB, diseñada para hacer el método de elementos finitos más accesible a estudiantes, investigadores y profesionales. A diferencia de MATLAB (que requiere licencias comerciales costosas), **Python es gratuito y de código abierto**, lo que permite un uso académico, personal y comercial sin barreras económicas.

### 🎯 Características principales

- ✅ Implementación completa del Método de Elementos Finitos
- ✅ Soporte para análisis estructural, térmico y de consolidación
- ✅ Generación y visualización de mallas 1D, 2D y 3D
- ✅ Herramientas de preprocesamiento y postprocesamiento
- ✅ Editor de geometría interactivo
- ✅ Visualización avanzada con matplotlib, VTK y otras librerías
- ✅ Compatibilidad con generadores de mallas externos (GMSH)
- ✅ Licencia MIT: uso libre en proyectos académicos y comerciales

---

## 📖 Documentación

- **Documentación oficial**: [calfem-for-python.readthedocs.io](https://calfem-for-python.readthedocs.io/en/latest/)
- **Manual original (MATLAB)**: [manual.pdf](https://github.com/CALFEM/calfem-python/tree/master/reports/manual.pdf)
- **Manual mejorado para mallas**: [manual-mesh-module.pdf](https://github.com/CALFEM/calfem-python/tree/master/reports/manual-mesh-module.pdf)

---

## 🚀 Instalación

### Requisitos previos

- **Python 3.10 o superior**
- **pip** (gestor de paquetes de Python)

### Instalación mediante pip

```bash
# Este repositorio
pip install git+https://github.com/me1lopig/calfem-python_ITQ.git

# Versión oficial de la Universidad de Lund
pip install calfem-python
```

### Instalación desde el código fuente

```bash
# Clonar el repositorio
git clone https://github.com/me1lopig/calfem-python_ITQ.git
cd calfem-python_ITQ

# Instalar en modo desarrollo
pip install -e .
```

---

## 🔧 Dependencias

### Dependencias obligatorias

Se instalan solas con el paquete:

- `numpy` - Cálculos numéricos
- `scipy` - Funciones científicas avanzadas
- `matplotlib` - Visualización 2D
- `tabulate` - Formateo de tablas
- `gmsh` - Generación de mallas. No hace falta instalar el programa GMSH aparte

En Linux, GMSH puede necesitar además la librería del sistema `libglu1-mesa`.

### Dependencias opcionales

| Grupo | Instala | Para qué |
|---|---|---|
| `notebook` | plotly, nbformat, ipython, ipywidgets, anywidget | Figuras interactivas en cuadernos |
| `3d` | vedo, vtk | Visualización 3D |
| `qt` | qtpy, PySide6 | Editor de geometría y ventanas Qt |
| `export` | meshio, h5py, pyvtk | Exportar a ParaView y otros formatos |
| `all` | Todo lo anterior | |

Por ejemplo, desde la carpeta del repositorio:

```bash
pip install -e ".[notebook,3d]"
```

### Si vienes de la versión 3.6

La 4.0 elimina `core_compat`, `solver`, `vis_visvis` y `vis_vtk`, y cambia lo que devuelven algunas funciones. **Algunos scripts antiguos pueden ejecutarse sin error y dar otro resultado**, sobre todo si usan `*` con la matriz de `hooke`, `soli8s`, o el vector de cargas de `plante`. Consulta la [guía de migración](docs/docs/migration_4.md) (en inglés).

---

## 📂 Estructura del proyecto

```
calfem-python/
├── src/
│   └── calfem/
│       ├── core.py          # Funciones principales de MEF
│       ├── plates.py        # Losas y losas de cimentación
│       ├── mesh.py          # Generación y manejo de mallas
│       ├── utils.py         # Condiciones de contorno, cargas y tablas
│       ├── editor.py        # Editor de geometría interactivo
│       ├── vis_*.py         # Módulos de visualización
│       └── __init__.py
├── examples/                # Ejemplos de uso
├── tests/                   # Pruebas unitarias
├── docs/                    # Documentación
└── reports/                 # Informes y manuales
```

---

## 🎓 Ejemplo de uso

### Ejemplo básico: Análisis de una viga en voladizo

Viga de 4 m empotrada en un extremo, con 10 kN en la punta:

```python
import numpy as np
import calfem.core as cfc

# Datos (N, m)
L, P = 4.0, 10e3
ep = [210e9, 1e-2, 2e-4]          # E, A, I
ex, ey = np.array([0, L]), np.array([0, 0])

# Matriz de rigidez y ensamblaje (3 grados de libertad por nodo: u, v, giro)
K = np.zeros((6, 6))
f = np.zeros((6, 1))
edof = np.array([1, 2, 3, 4, 5, 6])
cfc.assem(edof, K, cfc.beam2e(ex, ey, ep))

# Carga en la punta, empotramiento en el nodo 1 y solución
f[4] = -P
a, r = cfc.solveq(K, f, np.array([1, 2, 3]))

# Esfuerzos (N, V, M) en 21 puntos
es, edi, eci = cfc.beam2s(ex, ey, ep, a, [0, 0], 21)

print(f"Flecha en la punta: {a[4, 0]*1000:.3f} mm")               # -5.079 mm = -PL³/(3EI)
print(f"Momento en el empotramiento: {es[0, 2]/1000:.1f} kN·m")   # -40.0 kN·m = -PL
```

---

## 📊 Visualización

Con los resultados del ejemplo anterior:

```python
import calfem.vis_mpl as cfv

# Viga sin deformar y deformada
cfv.figure(1)
cfv.eldraw2(ex, ey, [2, 1, 0])
cfv.dispbeam2(ex, ey, edi, [1, 2, 1], 100)     # deformada x100

# Diagrama de momentos
cfv.figure(2)
cfv.secforce2(ex, ey, es[:, 2], [2, 1], 2e-5)

cfv.show_and_wait()
```

En la carpeta [examples](examples) hay más casos, incluidos mallados 2D y 3D con GMSH.

---

## 🧱 Losas y losas de cimentación

El módulo `calfem.plates`, propio de este repositorio, calcula losas de forma libre, con huecos y pilares, y losas sobre terreno elástico con despegue. Es un cálculo elástico lineal con espesor constante.

### Cómo funciona

Siempre se siguen los mismos cinco pasos:

1. **Malla:** `rect_mesh` para rectángulos o `slab_mesh` para polígonos con huecos.
2. **Modelo:** `Slab(coords, topo, t, E, nu)`, con `kw` si hay terreno.
3. **Apoyos:** `fix`, `clamp` o `add_column`. No hacen falta si la losa apoya en el terreno.
4. **Cargas:** `load_area`, `load_column` o `load_line`.
5. **Cálculo:** `solve()` devuelve flechas, esfuerzos, reacciones y presiones.

**Signos y unidades:** el eje *z* va hacia abajo, así que cargas y flechas son positivas hacia abajo. Un momento positivo tracciona la cara inferior, y `Mx` es el que resisten las barras paralelas a *x*. Los ejemplos usan kN y m, con E en kPa.

### Ejemplo 1: losa con hueco, muro y pilares

```python
import calfem.plates as cfp

# 1. Malla: losa de 8 x 6 m con un hueco de 1 x 1 m, elementos de 0.25 m
coords, topo = cfp.slab_mesh([(0, 0), (8, 0), (8, 6), (0, 6)], 0.25,
                             holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]])

# 2. Modelo: 25 cm de canto
losa = cfp.Slab(coords, topo, t=0.25, E=30e6, nu=0.2)

# 3. Apoyos: muro en el borde izquierdo y dos pilares de 40 x 40 cm (k = E·A/h)
losa.fix(losa.nodes_on((0, 0), (0, 6)))
for y in (0.5, 5.5):
    losa.add_column(7.5, y, k=1.6e6, bx=0.4, by=0.4)

# 4. Cargas: 10 kN/m2 en toda la losa y 5 kN/m2 más en una zona (x1, x2, y1, y2)
losa.load_area(10)
losa.load_area(5, (4, 6, 2, 4))

# 5. Cálculo
r = losa.solve()
print(f"Flecha máxima: {r.w.max()*1000:.2f} mm")
print(f"Mx máximo: {r.M[:, 0].max():.1f} kNm/m")
```

### Ejemplo 2: losa de cimentación

```python
import calfem.plates as cfp

# Losa de 14 x 10 x 0.60 m sobre un terreno con balasto de 15000 kN/m3
coords, topo = cfp.rect_mesh(14, 10, 70, 50)
losa = cfp.Slab(coords, topo, t=0.6, E=30e6, nu=0.2, kw=15e3)

losa.load_area(25 * 0.6)                          # peso propio
losa.load_column(1, 5, 900, 0.5, 0.5, Mx=200)     # x, y, N, sección; Mx empuja hacia +x
losa.load_column(13, 5, 1500, 0.5, 0.5)

r = losa.solve(uplift=True)                       # el terreno no admite tracciones
print(f"Asiento máximo: {r.w.max()*1000:.2f} mm")
print(f"Presión máxima: {r.pressure.max():.1f} kPa")
print(f"Superficie en contacto: {r.contact*100:.0f} %")
```

### Resultados

| Resultado | Contenido |
|---|---|
| `r.w` | Flecha o asiento en cada nodo |
| `r.M`, `r.V` | `[Mx, My, Mxy]` y `[Vx, Vy]` en cada nodo |
| `r.reactions`, `r.spring_forces` | Reacciones en apoyos fijos y en pilares |
| `r.pressure`, `r.contact` | Presión sobre el terreno y fracción de superficie en contacto |
| `r.reinforcement()` | Momentos de armado de Wood-Armer: inferiores y superiores |
| `r.mean_on_line(valores, p1, p2)` | Valor medio en una banda |
| `r.plot(valores, "Título")` | Mapa de colores |

Por ejemplo, con cualquiera de las dos losas anteriores:

```python
import matplotlib.pyplot as plt

inferior, superior = r.reinforcement()            # columnas: x, y
r.plot(inferior[:, 0], "Armado inferior x (kNm/m)")
plt.show()
```

### Precauciones

- **Pilares:** el pico de momento depende de la malla. Usa la media en una banda con `mean_on_line`.
- **Balasto:** `kw` debe estar corregido por el tamaño de la losa; no vale directamente el K30 del ensayo de placa.
- **Despegue:** con `uplift=True` hay que calcular cada combinación completa, sin sumar hipótesis.
- **Levantamiento:** los muros y pilares también sujetan hacia arriba. Revisa si alguna reacción es negativa.
- **No incluye** punzonamiento, dimensionado de armadura, fisuración ni espesor variable.

Más detalle, tabla de apoyos y validación en la [guía de losas](docs/docs/losas.md). Ejemplos completos: [exs_slab.py](examples/exs_slab.py) y [exs_raft.py](examples/exs_raft.py).

---

## 🔬 Casos de uso

CALFEM es ideal para:

- **Educación**: Aprendizaje del Método de Elementos Finitos en cursos universitarios
- **Investigación**: Prototipado rápido de modelos de elementos finitos
- **Desarrollo profesional**: Implementación de soluciones personalizadas de MEF
- **Análisis estructural**: Cálculo de tensiones, deformaciones y modos de vibración
- **Análisis térmico**: Distribución de temperatura en estructuras
- **Mecánica de sólidos**: Análisis de deformaciones en materiales

---

## 📜 Licencia

Este proyecto está licenciado bajo la **Licencia MIT**:

```
MIT License

Copyright (c) 2018-2024 Division of Structural Mechanics

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.
```

Consulte el archivo [LICENSE](LICENSE) para más detalles.

---

## 🤝 Contribuciones

¡Las contribuciones son bienvenidas! Si desea contribuir al proyecto:

1. **Reportar problemas**: Abra un *issue* en [GitHub Issues](https://github.com/CALFEM/calfem-python/issues)
2. **Enviar mejoras**: Realice un *fork* del repositorio y envíe un *Pull Request*
3. **Mejorar la documentación**: Ayude a traducir o mejorar la documentación

### Normas para contribuciones

- Siga el estilo de código existente
- Incluya pruebas para nuevas funcionalidades
- Actualice la documentación según sea necesario
- Mantenga la compatibilidad con versiones anteriores cuando sea posible

---

## 📞 Contacto

- **Repositorio oficial**: [github.com/CALFEM/calfem-python](https://github.com/CALFEM/calfem-python)
- **Autores principales**: Jonas Lindemann (jonas.lindemann@lunarc.lu.se)
- **División de Mecánica Estructural**: Universidad de Lund, Suecia

---

## 📚 Referencias académicas

Si utiliza CALFEM en sus investigaciones, considere citar las siguientes publicaciones:

- Forsman, K. (2017). *VisCon: Ett visualiseringsverktyg för tvådimensionell konsolidering i undervisningssammanhang* [PDF](http://www.byggmek.lth.se/fileadmin/byggnadsmekanik/publications/tvsm5000/web5225.pdf)
- Edholm, A. (2013). *Meshing and visualisation routines in the Python version of CALFEM* [PDF](http://www.byggmek.lth.se/fileadmin/byggnadsmekanik/publications/tvsm5000/web5187.pdf)
- Ottosson, A. (2010). *Implementation of CALFEM for Python* [PDF](http://www.byggmek.lth.se/fileadmin/byggnadsmekanik/publications/tvsm5000/web5167.pdf)
- Eriksson, K. (2021). *CALFEM Geometry Editor - An interactive geometry editor for CALFEM*
- Åmand, A. (2022). *Development of visualisation functions for CALFEM for Python*

---

## 🏷️ Metadatos del proyecto

| Propiedad | Valor |
|-----------|-------|
| **Versión actual** | 4.0.0.dev0 (en desarrollo) |
| **Licencia** | MIT |
| **Lenguaje** | Python 3.10+ |
| **Estado** | Beta (Desarrollo activo) |
| **Audiencia** | Desarrolladores, Estudiantes, Investigadores |
| **Palabras clave** | elementos finitos, MEF, análisis estructural, simulación numérica |

---

*© 2018-2024 División de Mecánica Estructural, Universidad de Lund*
