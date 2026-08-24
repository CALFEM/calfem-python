# Viga Streamlit - Análisis de Vigas Biapoyadas

📊 **Aplicación Streamlit para cálculo de esfuerzos en vigas biapoyadas**

## 🚀 Características

- ✅ **Cargas Puntuales**: Múltiples cargas concentradas en cualquier posición
- ✅ **Cargas Distribuidas**: Cargas uniformes a lo largo de segmentos
- ✅ **Cargas Térmicas**: Efectos de expansión térmica
- ✅ **Visualización 2D**: Diagramas de fuerza cortante, momento flector y deformada
- ✅ **Visualización 3D**: Vista tridimensional de la viga deformada
- ✅ **Cálculo de Reacciones**: Reacciones en los apoyos A y B
- ✅ **Valores Máximos**: Identificación de esfuerzos y deformaciones máximas
- ✅ **Exportación de Datos**: Descarga de resultados en formato CSV

## 📦 Requisitos

```txt
streamlit>=1.28.0
numpy>=1.24.0
matplotlib>=3.7.0
pandas>=2.0.0
scipy>=1.10.0
```

## 🛠️ Instalación

1. **Clonar el repositorio o navegar a la carpeta:**
```bash
cd viga_streamlit
```

2. **Instalar dependencias:**
```bash
pip install -r requirements.txt
```

3. **Ejecutar la aplicación:**
```bash
streamlit run app.py
```

La aplicación se abrirá automáticamente en tu navegador en `http://localhost:8501`

## 🎯 Uso

### 1. Configuración de la Viga
- **Longitud**: Define la longitud total de la viga (1-20 m)
- **Módulo de Elasticidad (E)**: Propiedad del material (210 GPa para acero)
- **Momento de Inercia (I)**: Geometría de la sección transversal

### 2. Definición de Cargas

#### Cargas Puntuales
- **Posición**: Distancia desde el apoyo A (0 a L)
- **Fuerza**: Magnitud de la carga (positiva hacia abajo, negativa hacia arriba)

#### Cargas Distribuidas
- **Inicio/Fin**: Rango de aplicación de la carga
- **Intensidad**: Magnitud por unidad de longitud (N/m)

#### Cargas Térmicas
- **Inicio/Fin**: Rango de aplicación del cambio térmico
- **ΔT**: Variación de temperatura (°C)

### 3. Visualización de Resultados
- **Esquema de la Viga**: Representación gráfica con todas las cargas
- **Reacciones**: Valores de las reacciones en los apoyos
- **Diagramas**: Fuerza cortante, momento flector y deformada
- **Vista 3D**: Representación tridimensional de la deformación
- **Datos Detallados**: Tabla con valores en puntos clave

## 📊 Salidas

### Diagramas Generados
1. **Fuerza Cortante**: Muestra la variación de la fuerza cortante a lo largo de la viga
2. **Momento Flector**: Muestra la variación del momento flector
3. **Deformada**: Muestra la forma deformada de la viga (amplificada para visualización)

### Valores Máximos
- Fuerza cortante máxima
- Momento flector máximo
- Deformación máxima

### Exportación
- **CSV**: Descarga todos los datos calculados en formato CSV

## 📚 Teoría

### Fórmulas Utilizadas

#### Fuerza Cortante (V)
```
V(x) = R_A - Σ F_i * H(x - x_i)
```
Donde H es la función escalón de Heaviside

#### Momento Flector (M)
```
M(x) = R_A * x - Σ F_i * (x - x_i) * H(x - x_i)
```

#### Deformación (w)
Se calcula mediante integración numérica de:
```
w"" = M(x) / (E * I)
w" = ∫ w"" dx
w = ∫ w" dx
```

### Materiales Típicos

| Material | E (GPa) | α (1/°C) |
|----------|---------|----------|
| Acero | 210 | 1.2 × 10⁻⁵ |
| Aluminio | 70 | 2.3 × 10⁻⁵ |
| Hormigón | 30 | 1.0 × 10⁻⁵ |
| Madera | 10 | 5.0 × 10⁻⁶ |

## 🎨 Interfaz

### Estructura de la Aplicación

```
┌─────────────────────────────────────────────────────────┐
│            🏗️ Cálculo de Viga Biapoyada               │
├─────────────────────────────────────────────────────────┤
│  ⚙️ Configuración de la Viga                           │
│  [Longitud] [Módulo E] [Momento I]                    │
├─────────────────────────────────────────────────────────┤
│  ⚡ Cargas Aplicadas                                   │
│  [Pestaña: Puntuales] [Distribuidas] [Térmicas]        │
├─────────────────────────────────────────────────────────┤
│  🔄 [Botón: Calcular y Visualizar]                    │
├─────────────────────────────────────────────────────────┤
│  📐 Esquema de la Viga                                │
│  [Gráfico de la viga con cargas]                      │
├─────────────────────────────────────────────────────────┤
│  ⚖️ Reacciones en Apoyos                              │
│  [R_A] [R_B]                                          │
├─────────────────────────────────────────────────────────┤
│  📊 Diagramas de Esfuerzos                            │
│  [Fuerza Cortante] [Momento Flector] [Deformada]      │
├─────────────────────────────────────────────────────────┤
│  📈 Valores Máximos                                   │
│  [V_max] [M_max] [w_max]                              │
└─────────────────────────────────────────────────────────┘
```

## 🔧 Personalización

### Modificar Propiedades del Material
Edita los valores predeterminados en la sección de configuración:
```python
E = 2.1e11  # Módulo de elasticidad del acero
I = 1e-4    # Momento de inercia
```

### Añadir Nuevos Tipos de Cargas
El código está estructurado para facilitar la adición de nuevos tipos de cargas:
1. Añadir una nueva pestaña en la interfaz
2. Crear un formulario para el nuevo tipo de carga
3. Implementar los métodos de cálculo en la clase `Beam`

## ⚠️ Limitaciones

1. **Deformación Aproximada**: El cálculo de deformación es una aproximación simplificada
2. **Peso Propio**: No se considera el peso propio de la viga
3. **Cargas Térmicas**: Modelo simplificado de expansión térmica
4. **Vigas Continuas**: Solo soporta vigas biapoyadas simples
5. **Secciones Variables**: No soporta vigas con sección transversal variable

## 📝 Ejemplo de Uso

### Caso 1: Viga con Carga Puntual en el Centro
- Longitud: 5 m
- E: 210 GPa
- I: 1 × 10⁻⁴ m⁴
- Carga puntual: 1000 N en x = 2.5 m

**Resultados esperados:**
- R_A = R_B = 500 N
- M_max = 625 N·m (en el centro)
- V_max = 500 N

### Caso 2: Viga con Carga Distribuida Uniforme
- Longitud: 4 m
- E: 210 GPa
- I: 1 × 10⁻⁴ m⁴
- Carga distribuida: 500 N/m en toda la viga

**Resultados esperados:**
- R_A = R_B = 1000 N
- M_max = 1000 N·m (en el centro)
- V_max = 1000 N (en los apoyos)

## 🐛 Solución de Problemas

### Error: "ModuleNotFoundError: No module named 'streamlit'"
```bash
pip install streamlit
```

### Error: "Matplotlib no encontrado"
```bash
pip install matplotlib
```

### La aplicación no se abre en el navegador
- Verifica que no tienes otros procesos usando el puerto 8501
- Prueba con: `streamlit run app.py --server.port 8502`

## 📞 Contacto

Para preguntas o sugerencias, consulta el repositorio principal de CALFEM:
- [GitHub: CALFEM/calfem-python](https://github.com/CALFEM/calfem-python)

## 📄 Licencia

Este software se distribuye bajo la licencia MIT. Consulta el archivo LICENSE en el repositorio principal.

---

**Versión:** 1.0.0  
**Última actualización:** 24 de agosto de 2025  
**Desarrollado con:** Streamlit, Matplotlib, NumPy
