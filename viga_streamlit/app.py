#!/usr/bin/env python3
"""
Aplicación Streamlit para cálculo de esfuerzos en viga biapoyada

Características:
- Cargas puntuales múltiples
- Cargas lineales (distribuidas)
- Cargas térmicas
- Visualización de diagramas de esfuerzo cortante y momento flector
- Visualización de deformada
"""

import sys
from pathlib import Path
from typing import List, Dict, Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from calculo_viga import Beam, Resultados


# ============================================================================
# CONFIGURACIÓN DE LA APLICACIÓN
# ============================================================================

st.set_page_config(
    page_title="Cálculo de Viga Biapoyada",
    page_icon="🏗️",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Estilo personalizado
st.markdown("""
    <style>
    .main-header {
        font-size: 2.5rem;
        font-weight: bold;
        color: #1f77b4;
        text-align: center;
        margin-bottom: 1rem;
    }
    .sub-header {
        font-size: 1.5rem;
        font-weight: bold;
        color: #2c3e50;
        margin-top: 1.5rem;
        margin-bottom: 1rem;
    }
    .result-box {
        background-color: #f0f2f6;
        padding: 1rem;
        border-radius: 0.5rem;
        border-left: 4px solid #1f77b4;
    }
    .stAlert {
        margin-top: 1rem;
    }
    </style>
""", unsafe_allow_html=True)


# ============================================================================
# FORMULARIOS DE CARGAS
# ============================================================================

class LoadManager:
    """Gestor de cargas para la interfaz"""
    
    @staticmethod
    def create_point_load_form(key_prefix: str, length: float) -> Dict[str, Any]:
        """Crear formulario para carga puntual"""
        with st.expander(f"Carga Puntual {key_prefix}", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                position = st.number_input(
                    f"Posición (m) {key_prefix}",
                    min_value=0.0,
                    max_value=max(length, 20.0),
                    value=2.0,
                    step=0.1,
                    key=f"point_pos_{key_prefix}"
                )
            with col2:
                force = st.number_input(
                    f"Fuerza (N) {key_prefix}",
                    min_value=-10000.0,
                    max_value=10000.0,
                    value=1000.0,
                    step=100.0,
                    key=f"point_force_{key_prefix}"
                )
            return {
                'position': position,
                'force': force,
                'type': 'point'
            }
    
    @staticmethod
    def create_distributed_load_form(key_prefix: str, length: float) -> Dict[str, Any]:
        """Crear formulario para carga distribuida"""
        with st.expander(f"Carga Distribuida {key_prefix}", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                start = st.number_input(
                    f"Inicio (m) {key_prefix}",
                    min_value=0.0,
                    max_value=max(length, 20.0),
                    value=1.0,
                    step=0.1,
                    key=f"dist_start_{key_prefix}"
                )
            with col2:
                end = st.number_input(
                    f"Fin (m) {key_prefix}",
                    min_value=0.0,
                    max_value=max(length, 20.0),
                    value=3.0,
                    step=0.1,
                    key=f"dist_end_{key_prefix}"
                )
            with col3:
                intensity = st.number_input(
                    f"Intensidad (N/m) {key_prefix}",
                    min_value=-10000.0,
                    max_value=10000.0,
                    value=500.0,
                    step=100.0,
                    key=f"dist_intensity_{key_prefix}"
                )
            return {
                'start': start,
                'end': end,
                'intensity': intensity,
                'type': 'distributed'
            }
    
    @staticmethod
    def create_thermal_load_form(key_prefix: str, length: float) -> Dict[str, Any]:
        """Crear formulario para carga térmica"""
        with st.expander(f"Carga Térmica {key_prefix}", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                start = st.number_input(
                    f"Inicio (m) {key_prefix}",
                    min_value=0.0,
                    max_value=max(length, 20.0),
                    value=0.0,
                    step=0.1,
                    key=f"thermal_start_{key_prefix}"
                )
            with col2:
                end = st.number_input(
                    f"Fin (m) {key_prefix}",
                    min_value=0.0,
                    max_value=max(length, 20.0),
                    value=5.0,
                    step=0.1,
                    key=f"thermal_end_{key_prefix}"
                )
            with col3:
                delta_T = st.number_input(
                    f"ΔT (°C) {key_prefix}",
                    min_value=-100.0,
                    max_value=100.0,
                    value=50.0,
                    step=5.0,
                    key=f"thermal_delta_{key_prefix}"
                )
            return {
                'start': start,
                'end': end,
                'delta_T': delta_T,
                'type': 'thermal'
            }


# ============================================================================
# FUNCIONES DE VISUALIZACIÓN
# ============================================================================

def plot_beam_with_loads(beam_length: float, point_loads: List[Dict],
                        distributed_loads: List[Dict], thermal_loads: List[Dict]):
    """Dibujar la viga con sus cargas"""
    fig, ax = plt.subplots(figsize=(12, 4))
    
    # Dibujar la viga
    ax.plot([0, beam_length], [0, 0], 'k-', linewidth=4)
    
    # Dibujar apoyos
    # Apoyo izquierdo (articulado)
    ax.plot([0, 0], [-0.5, 0.1], 'k-', linewidth=2)
    ax.plot([-0.2, 0.2], [-0.5, -0.5], 'k-', linewidth=2)
    ax.text(0, -0.7, 'A', fontsize=12, ha='center', va='center', 
           bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))
    
    # Apoyo derecho (deslizante)
    ax.plot([beam_length, beam_length], [-0.5, 0.1], 'k-', linewidth=2)
    ax.plot([beam_length-0.2, beam_length+0.2], [-0.5, -0.5], 'k-', linewidth=2)
    ax.text(beam_length, -0.7, 'B', fontsize=12, ha='center', va='center',
           bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))
    
    # Cargas positivas hacia abajo: la flecha termina en la viga
    max_force = max((abs(c['force']) for c in point_loads), default=0) or 1
    for load in point_loads:
        pos, force = load['position'], load['force']
        if force == 0:
            continue
        side = 1 if force > 0 else -1
        tail = side * (0.6 + 0.8 * abs(force) / max_force)
        ax.annotate('', xy=(pos, 0), xytext=(pos, tail),
                    arrowprops=dict(arrowstyle='-|>', color='red', lw=2))
        ax.text(pos, tail + 0.08 * side, f"{abs(force):.0f} N", ha='center',
                va='bottom' if side > 0 else 'top', color='red', fontsize=10)
    
    max_q = max((abs(c['intensity']) for c in distributed_loads), default=0) or 1
    for load in distributed_loads:
        x1, x2, q = load['start'], load['end'], load['intensity']
        if q == 0:
            continue
        side = 1 if q > 0 else -1
        height = side * (0.25 + 0.35 * abs(q) / max_q)
        ax.add_patch(Rectangle((x1, 0), x2-x1, height, alpha=0.3, color='blue', ec='blue'))
        for x_arrow in np.linspace(x1, x2, max(3, int(x2-x1) + 1)):
            ax.annotate('', xy=(x_arrow, 0), xytext=(x_arrow, height),
                        arrowprops=dict(arrowstyle='-|>', color='blue'))
        ax.text((x1 + x2) / 2, height + 0.05 * side, f"{abs(q):.0f} N/m", ha='center',
                va='bottom' if side > 0 else 'top', color='blue', fontsize=10)
    
    # Dibujar cargas térmicas (representadas como gradiente de color)
    for load in thermal_loads:
        x1, x2 = load['start'], load['end']
        delta_T = load['delta_T']
        
        # Dibujar rectángulo de color para representar calor
        height = 0.2
        y_pos = -1.1
        color = 'orange' if delta_T > 0 else 'lightblue'
        
        rect = Rectangle((x1, y_pos), x2-x1, height, 
                        alpha=0.2, color=color, ec='none')
        ax.add_patch(rect)
        
        mid_x = (x1 + x2) / 2
        sign = "+" if delta_T > 0 else ""
        ax.text(mid_x, y_pos + height/2, 
               f"{sign}{delta_T:.0f}°C", ha='center', va='center',
               color='darkorange' if delta_T > 0 else 'darkblue', fontsize=10)
    
    # Configuración del gráfico
    ax.set_xlim(-0.5, beam_length + 0.5)
    ax.set_ylim(-2, 2)
    ax.set_xlabel('Longitud (m)', fontsize=12)
    ax.set_ylabel('Cargas', fontsize=12)
    ax.set_title('Esquema de la Viga con Cargas', fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.set_aspect('auto')
    ax.set_yticks([])
    
    st.pyplot(fig)
    plt.close()


def plot_diagrams(beam: Beam, res: Resultados):
    """Dibujar diagramas de fuerza cortante, momento flector y deformada"""
    x, V, M = res.x, res.V, res.M
    w_mm = res.w * 1000
    
    # Crear figura con 3 subplots
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(12, 12))
    
    # Diagrama de fuerza cortante
    ax1.plot(x, V, 'r-', linewidth=2, label='Fuerza Cortante')
    ax1.axhline(0, color='k', linestyle='--', alpha=0.3)
    ax1.fill_between(x, V, 0, alpha=0.3, color='red')
    ax1.set_xlabel('Posición (m)', fontsize=10)
    ax1.set_ylabel('Fuerza Cortante (N)', fontsize=10)
    ax1.set_title('Diagrama de Fuerza Cortante', fontsize=12, fontweight='bold')
    ax1.grid(True, alpha=0.3)
    ax1.legend()
    
    # Diagrama de momento flector
    ax2.plot(x, M, 'b-', linewidth=2, label='Momento Flector')
    ax2.axhline(0, color='k', linestyle='--', alpha=0.3)
    ax2.fill_between(x, M, 0, alpha=0.3, color='blue')
    ax2.set_xlabel('Posición (m)', fontsize=10)
    ax2.set_ylabel('Momento Flector (N·m)', fontsize=10)
    ax2.set_title('Diagrama de Momento Flector', fontsize=12, fontweight='bold')
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    
    # Diagrama de deformada
    ax3.plot(x, w_mm, 'g-', linewidth=2, label='Deformada')
    ax3.plot([0, beam.length], [0, 0], 'k--', alpha=0.5, label='Viga sin deformar')
    ax3.set_xlabel('Posición (m)', fontsize=10)
    ax3.set_ylabel('Flecha (mm)', fontsize=10)
    ax3.set_title('Diagrama de Deformada', fontsize=12, fontweight='bold')
    ax3.grid(True, alpha=0.3)
    ax3.legend()
    
    # Ajustar diseño
    plt.tight_layout()
    st.pyplot(fig)
    plt.close()


def plot_3d_view(beam: Beam, res: Resultados, point_loads: List[Dict],
                 distributed_loads: List[Dict]):
    """Vista 3D de la viga deformada"""
    x, w = res.x, res.w
    
    # Normalizar para visualización
    max_deflection = np.max(np.abs(w)) if np.max(np.abs(w)) > 0 else 1
    scale_factor = 0.5 / max_deflection
    w_scaled = w * scale_factor
    
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Viga sin deformar
    ax.plot([0, beam.length], [0, 0], [0, 0], 'k--', linewidth=2, label='Sin deformar')
    
    # Viga deformada
    ax.plot(x, np.zeros_like(x), w_scaled, 'g-', linewidth=3, label='Deformada')
    
    # Apoyos
    ax.scatter([0, beam.length], [0, 0], [0, 0], color='red', s=100, label='Apoyos')
    
    # Cargas (positivas hacia abajo), con la punta de la flecha en la viga
    max_force = max((abs(c['force']) for c in point_loads), default=0) or 1
    for load in point_loads:
        dz = load['force'] / max_force
        if dz:
            ax.quiver(load['position'], 0, dz, 0, 0, -dz, color='red', arrow_length_ratio=0.15)
    
    max_q = max((abs(c['intensity']) for c in distributed_loads), default=0) or 1
    for load in distributed_loads:
        dz = 0.5 * load['intensity'] / max_q
        if dz:
            for x_pos in np.linspace(load['start'], load['end'], 5):
                ax.quiver(x_pos, 0, dz, 0, 0, -dz, color='blue', arrow_length_ratio=0.15)
    
    ax.set_ylim(-1, 1)
    ax.set_zlim(-1.2, 1.2)
    ax.set_xlabel('Longitud (m)', fontsize=12)
    ax.set_ylabel('Ancho', fontsize=12)
    ax.set_zlabel('Flecha (amplificada)', fontsize=12)
    ax.set_title('Vista 3D de la Viga Deformada', fontsize=14, fontweight='bold')
    ax.legend()
    
    st.pyplot(fig)
    plt.close()


# ============================================================================
# INTERFAZ DE USUARIO
# ============================================================================

def show_results(beam: Beam, res: Resultados, point_loads: List[Dict],
                 distributed_loads: List[Dict], thermal_loads: List[Dict]):
    """Mostrar esquema, reacciones, diagramas y tabla de resultados"""
    st.markdown('<p class="sub-header">📐 Esquema de la Viga</p>', unsafe_allow_html=True)
    plot_beam_with_loads(beam.length, point_loads, distributed_loads, thermal_loads)
    
    st.markdown('<p class="sub-header">⚖️ Reacciones en Apoyos</p>', unsafe_allow_html=True)
    col1, col2 = st.columns(2)
    col1.metric("Reacción en A", f"{res.R_A:.2f} N")
    col2.metric("Reacción en B", f"{res.R_B:.2f} N")
    st.caption("Positivas hacia arriba.")
    
    st.markdown('<p class="sub-header">📊 Diagramas de Esfuerzos</p>', unsafe_allow_html=True)
    plot_diagrams(beam, res)
    
    st.markdown('<p class="sub-header">📈 Valores Máximos</p>', unsafe_allow_html=True)
    col1, col2, col3 = st.columns(3)
    col1.metric("Fuerza Cortante Máxima", f"{np.max(np.abs(res.V)):.2f} N")
    col2.metric("Momento Flector Máximo", f"{np.max(np.abs(res.M)):.2f} N·m")
    col3.metric("Flecha Máxima", f"{np.max(np.abs(res.w)) * 1000:.4f} mm")
    st.caption("En valor absoluto.")
    
    if thermal_loads:
        st.metric("Desplazamiento horizontal del apoyo B", f"{res.alargamiento * 1000:.4f} mm")
        st.caption("Un cambio de temperatura uniforme en el canto alarga la viga, "
                   "pero no produce flecha ni esfuerzos, porque B puede deslizar.")
    
    if st.checkbox("Mostrar vista 3D de la deformada"):
        st.markdown('<p class="sub-header">🎯 Vista 3D</p>', unsafe_allow_html=True)
        plot_3d_view(beam, res, point_loads, distributed_loads)
    
    with st.expander("📋 Datos Detallados"):
        df = pd.DataFrame({
            'Posición (m)': res.x,
            'Fuerza Cortante (N)': res.V,
            'Momento Flector (N·m)': res.M,
            'Flecha (m)': res.w,
        })
        st.dataframe(df)
        st.download_button(
            label="📥 Descargar datos como CSV",
            data=df.to_csv(index=False).encode('utf-8-sig'),
            file_name="viga_resultados.csv",
            mime="text/csv"
        )


def main():
    """Función principal de la aplicación"""
    
    # Encabezado
    st.markdown('<p class="main-header">🏗️ Cálculo de Viga Biapoyada</p>', unsafe_allow_html=True)
    st.markdown("""
        Aplicación para análisis de vigas biapoyadas con cargas puntuales, distribuidas y térmicas.
        Visualización de diagramas de fuerza cortante, momento flector y deformada.
    """)
    
    # ========================================================================
    # CONFIGURACIÓN DE LA VIGA
    # ========================================================================
    
    st.markdown('<p class="sub-header">⚙️ Configuración de la Viga</p>', unsafe_allow_html=True)
    
    col1, col2, col3, col4 = st.columns(4)
    
    with col1:
        length = st.number_input(
            "Longitud de la viga (m)",
            min_value=1.0,
            max_value=20.0,
            value=5.0,
            step=0.1,
            help="Longitud total de la viga",
            key="length"
        )
    
    with col2:
        E = st.number_input(
            "Módulo de Elasticidad (Pa)",
            min_value=1e9,
            max_value=1e12,
            value=2.1e11,  # Acero
            step=1e10,
            format="%.2e",
            help="Módulo de Young del material (210 GPa para acero)"
        )
    
    with col3:
        I = st.number_input(
            "Momento de Inercia (m⁴)",
            min_value=1e-8,
            max_value=1e-2,
            value=1e-4,  # Sección típica
            step=1e-5,
            format="%.2e",
            help="Momento de inercia de la sección transversal"
        )
    
    with col4:
        alpha = st.number_input(
            "Coef. de dilatación α (1/°C)",
            min_value=0.0,
            max_value=1e-4,
            value=1.2e-5,  # Acero
            step=1e-6,
            format="%.2e",
            help="Solo interviene en las cargas térmicas"
        )
    
    # Crear objeto viga
    beam = Beam(length=length, E=E, I=I, alpha=alpha)
    
    # ========================================================================
    # CARGAS
    # ========================================================================
    
    st.markdown('<p class="sub-header">⚡ Cargas Aplicadas</p>', unsafe_allow_html=True)
    
    # Pestañas para diferentes tipos de cargas
    tab1, tab2, tab3 = st.tabs(["Cargas Puntuales", "Cargas Distribuidas", "Cargas Térmicas"])
    
    # Cargas puntuales
    point_loads = []
    with tab1:
        num_point_loads = st.number_input(
            "Número de cargas puntuales",
            min_value=0,
            max_value=10,
            value=1,
            step=1,
            key="num_point"
        )
        
        for i in range(num_point_loads):
            load = LoadManager.create_point_load_form(str(i+1), length)
            point_loads.append(load)
    
    # Cargas distribuidas
    distributed_loads = []
    with tab2:
        num_distributed_loads = st.number_input(
            "Número de cargas distribuidas",
            min_value=0,
            max_value=5,
            value=0,
            step=1,
            key="num_dist"
        )
        
        for i in range(num_distributed_loads):
            load = LoadManager.create_distributed_load_form(str(i+1), length)
            distributed_loads.append(load)
    
    # Cargas térmicas
    thermal_loads = []
    with tab3:
        num_thermal_loads = st.number_input(
            "Número de cargas térmicas",
            min_value=0,
            max_value=5,
            value=0,
            step=1,
            key="num_thermal"
        )
        
        for i in range(num_thermal_loads):
            load = LoadManager.create_thermal_load_form(str(i+1), length)
            thermal_loads.append(load)
    
    # ========================================================================
    # VISUALIZACIÓN Y RESULTADOS
    # ========================================================================
    
    # Se recuerda la pulsación: marcar la casilla 3D no debe borrar los resultados
    if st.button("🔄 Calcular y Visualizar", type="primary"):
        st.session_state["calculado"] = True
    
    if st.session_state.get("calculado"):
        try:
            res = beam.calcular(point_loads, distributed_loads, thermal_loads)
        except ValueError as e:
            st.error(f"{e}. Revise los datos de entrada.")
        else:
            show_results(beam, res, point_loads, distributed_loads, thermal_loads)
    
    # ========================================================================
    # INFORMACIÓN ADICIONAL
    # ========================================================================
    
    with st.expander("ℹ️ Información y Ayuda"):
        st.markdown("""
        ### Sobre la Aplicación
        
        Esta aplicación permite analizar vigas biapoyadas con diferentes tipos de cargas:
        
        - **Cargas Puntuales**: Fuerzas concentradas en puntos específicos
        - **Cargas Distribuidas**: Cargas uniformes a lo largo de un segmento
        - **Cargas Térmicas**: Efectos de expansión térmica
        
        ### Limitaciones
        
        - Viga de Bernoulli: no se incluye la deformación por cortante
        - No se considera el peso propio de la viga
        - Temperatura uniforme en el canto (sin gradiente): solo alarga la viga
        
        ### Método de Cálculo
        
        Elementos finitos con CALFEM (`beam2e` y `beam2s`), con nodos en cada carga.
        Cargas positivas hacia abajo; flecha positiva hacia arriba; momento positivo
        si tracciona la fibra inferior.
        
        ### Materiales Típicos
        
        | Material | Módulo de Elasticidad (E) | Coeficiente Térmico (α) |
        |----------|--------------------------|-------------------------|
        | Acero | 210 GPa | 1.2 × 10⁻⁵ /°C |
        | Aluminio | 70 GPa | 2.3 × 10⁻⁵ /°C |
        | Hormigón | 30 GPa | 1.0 × 10⁻⁵ /°C |
        | Madera | 10 GPa | 5.0 × 10⁻⁶ /°C |
        """)
    
    # Pie de página
    st.markdown("---")
    st.markdown("""
        <div style='text-align: center; color: #666; padding: 1rem;'>
            <p>Desarrollado con Streamlit y CALFEM | Versión 1.1.0</p>
        </div>
    """, unsafe_allow_html=True)


# ============================================================================
# EJECUCIÓN
# ============================================================================

if __name__ == "__main__":
    main()
