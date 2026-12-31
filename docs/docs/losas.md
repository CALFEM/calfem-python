# Losas y losas de cimentación

El módulo `calfem.plates` calcula losas y losas de cimentación en régimen elástico lineal, con espesor constante. No modifica `calfem.core`.

| Función | Uso |
|---|---|
| `platrs` | Esfuerzos del elemento rectangular delgado `platre` |
| `plat4e`, `plat4s` | Cuadrilátero MITC4, para placas delgadas y gruesas |
| `rect_mesh`, `slab_mesh` | Malla de un rectángulo, o de un polígono con huecos y pilares (GMSH) |
| `Slab` | Modelo: apoyos, cargas, balasto y despegue |
| `wood_armer` | Momentos de armado |

## Convenio de signos

- El eje *z* va **hacia abajo**: cargas, flechas y presiones son positivas hacia abajo.
- Giros, como en `platre`: `rx` = ∂w/∂y, `ry` = −∂w/∂x.
- `Mx` es el momento que resisten las barras **paralelas a x**. Un momento positivo tracciona la cara inferior.
- Sirve cualquier sistema coherente de unidades, por ejemplo kN y m, con E en kPa.

## Losa

```python
import calfem.plates as cfp

coords, topo = cfp.slab_mesh([(0, 0), (8, 0), (8, 6), (0, 6)], 0.25,
                             holes=[[(1, 1), (2, 1), (2, 2), (1, 2)]])
losa = cfp.Slab(coords, topo, t=0.25, E=30e6, nu=0.2)
losa.fix(losa.nodes_on((0, 0), (0, 6)))               # muro
losa.add_column(7.5, 3, k=1.6e6, bx=0.4, by=0.4)      # pilar, k = EA/h
losa.load_area(10)                                    # kN/m2
r = losa.solve()

print(r.w.max(), r.M[:, 0].max())
inferior, superior = r.reinforcement()
r.plot(r.w, "Flecha")
```

`load_area` también admite una zona, `load_area(5, (x1, x2, y1, y2))`. Solo se carga la parte de esa zona que cae sobre la losa: ni los huecos ni lo que quede fuera del contorno reciben carga.

### Apoyos

| Condición | Código |
|---|---|
| Apoyo simple | `fix(nodos)` |
| Apoyo simple sin torsión, borde paralelo a *y* / a *x* | `fix(nodos, ("w", "rx"))` / `fix(nodos, ("w", "ry"))` |
| Empotramiento | `clamp(nodos)` |
| Simetría, eje paralelo a *y* / a *x* | `fix(nodos, "ry")` / `fix(nodos, "rx")` |
| Pilar o pilote elástico | `add_column(x, y, k, bx, by)` |

Los apoyos y pilares **también impiden el levantamiento**. Hay que revisar si alguna reacción es negativa.

## Losa de cimentación

```python
coords, topo = cfp.rect_mesh(14, 10, 70, 50)
losa = cfp.Slab(coords, topo, t=0.6, E=30e6, nu=0.2, kw=15e3)   # balasto en kN/m3
losa.load_area(25 * 0.6)
losa.load_column(1, 5, 900, 0.5, 0.5, Mx=200)     # Mx = N·ex: empuja hacia +x
losa.load_column(13, 5, 1500, 0.5, 0.5)
r = losa.solve(uplift=True)                       # el terreno no admite tracciones

print(r.pressure.max(), r.contact)
```

- `kw` puede ser un valor o uno por elemento, para rigidizar bordes o separar zonas de terreno.
- Con `uplift=True` el problema **no es lineal**: hay que resolver cada combinación completa, no sumar hipótesis.
- Si la losa vuelca, `solve` da un error.

## Momentos de armado

`r.reinforcement()` devuelve los momentos de Wood-Armer en cada nodo, `[x, y]`: los inferiores ≥ 0 y los superiores ≤ 0. Son momentos de cálculo si las cargas ya están mayoradas. El módulo no dimensiona la armadura.

## Limitaciones

- **Picos sobre pilares.** El momento máximo bajo una carga o apoyo concentrado depende de la malla. Se recomienda usar la media en una banda, con `r.mean_on_line(...)`.
- **Cortantes junto a apoyos.** Los valores nodales `V` están suavizados. No se comprueba punzonamiento.
- **Balasto.** `kw` debe estar corregido por el tamaño de la cimentación; no vale directamente el K30 del ensayo de placa. El modelo de Winkler no reproduce la interacción entre zonas cargadas: una carga uniforme da asiento uniforme.
- **Hormigón.** Flechas elásticas, sin fisuración ni fluencia.
- **Sin efecto membrana** ni espesor variable.

## Validación

`tests/test_plates.py` compara con soluciones de referencia:

| Caso | Referencia | Tolerancia de la prueba |
|---|---|---|
| Placa rectangular apoyada, delgada y gruesa | Navier, Mindlin | 0,5 % en flecha, 1 % en momentos |
| Placa cuadrada empotrada | Timoshenko | 1 % en flecha, 2 % en momentos |
| Panel interior sobre pilares | Timoshenko | 1 % en flecha, 2 % en momentos |
| Placa circular empotrada, malla libre | Exacta | 1,5 % en flecha, 4 % en el borde |
| Carga puntual sobre balasto | Westergaard | 1 % |
| Franja sobre balasto | `beam2we` | 3 % |
| Zapata rígida excéntrica, con y sin despegue | Leyes trapecial y triangular | 1 % y 3 % |
