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

import streamlit as st
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Arrow
from typing import List, Tuple, Dict, Any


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
# CLASES Y FUNCIONES DE CÁLCULO
# ============================================================================

class Beam:
    """Clase para representar una viga biapoyada"""
    
    def __init__(self, length: float, E: float, I: float, A: float = 1.0, 
                 alpha: float = 1.2e-5, T_ref: float = 20.0):
        """
        Inicializar viga biapoyada
        
        Args:
            length: Longitud de la viga (m)
            E: Módulo de elasticidad (Pa)
            I: Momento de inercia (m^4)
            A: Área de la sección transversal (m^2)
            alpha: Coeficiente de expansión térmica (1/°C)
            T_ref: Temperatura de referencia (°C)
        """
        self.length = length
        self.E = E
        self.I = I
        self.A = A
        self.alpha = alpha
        self.T_ref = T_ref
        
    def calculate_reactions(self, point_loads: List[Dict], 
                           distributed_loads: List[Dict],
                           thermal_loads: List[Dict]) -> Tuple[float, float]:
        """
        Calcular reacciones en los apoyos
        
        Args:
            point_loads: Lista de cargas puntuales [{'position': x, 'force': F}]
            distributed_loads: Lista de cargas distribuidas [{'start': x1, 'end': x2, 'intensity': q}]
            thermal_loads: Lista de cargas térmicas [{'start': x1, 'end': x2, 'delta_T': ΔT}]
        
        Returns:
            Tuple con reacciones (R_A, R_B)
        """
        # Calcular carga total equivalente de cargas distribuidas
        total_distributed_force = 0
        total_distributed_moment = 0
        
        for load in distributed_loads:
            x1, x2 = load['start'], load['end']
            q = load['intensity']
            L = x2 - x1
            total_distributed_force += q * L
            total_distributed_moment += q * L * (x1 + L/2)
        
        # Calcular fuerza equivalente de cargas térmicas
        # Para viga biapoyada, la carga térmica genera fuerzas axiales, no momentos
        # Pero consideramos el efecto en la deformación
        
        # Sumar cargas puntuales
        total_point_force = sum(load['force'] for load in point_loads)
        total_point_moment = sum(load['force'] * load['position'] for load in point_loads)
        
        # Carga total
        total_force = total_point_force + total_distributed_force
        total_moment = total_point_moment + total_distributed_moment
        
        # Para viga biapoyada simple
        R_B = (total_force * self.length/2 + total_moment) / self.length
        R_A = total_force + total_distributed_force - R_B
        
        return R_A, R_B
    
    def calculate_shear_force(self, x: np.ndarray, point_loads: List[Dict],
                            distributed_loads: List[Dict]) -> np.ndarray:
        """Calcular fuerza cortante en puntos x"""
        V = np.zeros_like(x)
        
        # Inicializar con reacciones
        R_A, R_B = self.calculate_reactions(point_loads, distributed_loads, [])
        V[:] = R_A
        
        # Restar cargas puntuales
        for load in point_loads:
            pos = load['position']
            force = load['force']
            mask = x >= pos
            V[mask] -= force
        
        # Añadir efecto de cargas distribuidas
        for load in distributed_loads:
            x1, x2 = load['start'], load['end']
            q = load['intensity']
            
            # Encontrar puntos dentro del rango de carga distribuida
            in_range = (x >= x1) & (x <= x2)
            if np.any(in_range):
                # Para carga distribuida, la fuerza cortante disminuye linealmente
                x_in_range = x[in_range]
                # Distancia desde el inicio de la carga
                d = x_in_range - x1
                V[in_range] -= q * d
            
            # Añadir el efecto completo de la carga distribuida después de x2
            after_range = x > x2
            if np.any(after_range):
                V[after_range] -= q * (x2 - x1)
        
        return V
    
    def calculate_bending_moment(self, x: np.ndarray, point_loads: List[Dict],
                               distributed_loads: List[Dict]) -> np.ndarray:
        """Calcular momento flector en puntos x"""
        M = np.zeros_like(x)
        R_A, R_B = self.calculate_reactions(point_loads, distributed_loads, [])
        
        for i, xi in enumerate(x):
            moment = R_A * xi
            
            # Restar momento de cargas puntuales
            for load in point_loads:
                if xi >= load['position']:
                    moment -= load['force'] * (xi - load['position'])
            
            # Añadir efecto de cargas distribuidas
            for load in distributed_loads:
                x1, x2 = load['start'], load['end']
                q = load['intensity']
                
                if xi > x2:
                    # Carga completa aplicada
                    L = x2 - x1
                    moment -= q * L * (xi - x1 - L/2)
                elif xi > x1:
                    # Carga parcial
                    d = xi - x1
                    moment -= q * d * d / 2
            
            M[i] = moment
        
        return M
    
    def calculate_deflection(self, x: np.ndarray, point_loads: List[Dict],
                           distributed_loads: List[Dict],
                           thermal_loads: List[Dict]) -> np.ndarray:
        """Calcular deformación de la viga"""
        # Para simplificación, usamos método aproximado
        # En una viga real, esto requeriría resolver la ecuación diferencial
        
        # Calcular momento flector
        M = self.calculate_bending_moment(x, point_loads, distributed_loads)
        
        # Integrar para obtener rotación (simplificado)
        # w'' = M/(EI), w' = integral(M/(EI)), w = integral(w')
        # Usamos integración numérica
        
        # Añadir efecto térmico (expansión)
        delta_T_total = np.zeros_like(x)
        for load in thermal_loads:
            x1, x2 = load['start'], load['end']
            delta_T = load['delta_T']
            mask = (x >= x1) & (x <= x2)
            delta_T_total[mask] += delta_T
        
        # Deformación térmica: α * ΔT * L (simplificado para visualización)
        thermal_deflection = self.alpha * delta_T_total * x
        
        # Deformación por flexión (simplificada)
        # Usamos aproximación: w ≈ (M * x^2) / (2 * E * I) para carga puntual
        # Esto es una simplificación para visualización
        if len(point_loads) > 0:
            # Para carga puntual en el centro
            mid_force = sum(load['force'] for load in point_loads if abs(load['position'] - self.length/2) < 0.01)
            if mid_force != 0:
                bending_deflection = -mid_force * x * (3*self.length - x) / (48 * self.E * self.I) * x
            else:
                bending_deflection = -M * x**2 / (2 * self.E * self.I)
        else:
            bending_deflection = -M * x**2 / (2 * self.E * self.I)
        
        # Combinar deformaciones
        return bending_deflection + thermal_deflection


class LoadManager:
    """Gestor de cargas para la interfaz"""
    
    @staticmethod
    def create_point_load_form(key_prefix: str = "") -> Dict[str, Any]:
        """Crear formulario para carga puntual"""
        with st.expander(f"Carga Puntual {key_prefix}", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                position = st.number_input(
                    f"Posición (m) {key_prefix}",
                    min_value=0.0,
                    max_value=10.0,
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
    def create_distributed_load_form(key_prefix: str = "") -> Dict[str, Any]:
        """Crear formulario para carga distribuida"""
        with st.expander(f"Carga Distribuida {key_prefix}", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                start = st.number_input(
                    f"Inicio (m) {key_prefix}",
                    min_value=0.0,
                    max_value=10.0,
                    value=1.0,
                    step=0.1,
                    key=f"dist_start_{key_prefix}"
                )
            with col2:
                end = st.number_input(
                    f"Fin (m) {key_prefix}",
                    min_value=0.0,
                    max_value=10.0,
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
    def create_thermal_load_form(key_prefix: str = "") -> Dict[str, Any]:
        """Crear formulario para carga térmica"""
        with st.expander(f"Carga Térmica {key_prefix}", expanded=True):
            col1, col2, col3 = st.columns(3)
            with col1:
                start = st.number_input(
                    f"Inicio (m) {key_prefix}",
                    min_value=0.0,
                    max_value=10.0,
                    value=0.0,
                    step=0.1,
                    key=f"thermal_start_{key_prefix}"
                )
            with col2:
                end = st.number_input(
                    f"Fin (m) {key_prefix}",
                    min_value=0.0,
                    max_value=10.0,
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
    
    # Apoyo derecho (articulado)
    ax.plot([beam_length, beam_length], [-0.5, 0.1], 'k-', linewidth=2)
    ax.plot([beam_length-0.2, beam_length+0.2], [-0.5, -0.5], 'k-', linewidth=2)
    ax.text(beam_length, -0.7, 'B', fontsize=12, ha='center', va='center',
           bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))
    
    # Dibujar cargas puntuales
    for i, load in enumerate(point_loads):
        pos = load['position']
        force = load['force']
        
        # Flecha hacia arriba o abajo según el signo
        arrow_dir = 1 if force > 0 else -1
        arrow_length = abs(force) / 1000  # Escalar para visualización
        
        ax.arrow(pos, 0, 0, arrow_dir * arrow_length,
                 head_width=0.3, head_length=0.1, fc='red', ec='red',
                 length_includes_head=True)
        ax.text(pos, arrow_dir * arrow_length + 0.2 * arrow_dir,
               f"{abs(force):.0f} N", ha='center', va='bottom' if force > 0 else 'top',
               color='red', fontsize=10)
    
    # Dibujar cargas distribuidas
    for i, load in enumerate(distributed_loads):
        x1, x2 = load['start'], load['end']
        q = load['intensity']
        
        # Dibujar rectángulo de carga
        height = abs(q) / 2000
        y_pos = height if q > 0 else -height
        
        rect = Rectangle((x1, 0), x2-x1, y_pos, 
                        alpha=0.3, color='blue', ec='blue')
        ax.add_patch(rect)
        
        # Flechas de carga
        num_arrows = max(3, int((x2-x1)/1))
        for j in range(num_arrows):
            x_arrow = x1 + (x2-x1) * (j+0.5) / num_arrows
            arrow_dir = 1 if q > 0 else -1
            ax.arrow(x_arrow, 0, 0, arrow_dir * height/2,
                    head_width=0.1, head_length=0.05, fc='blue', ec='blue',
                    length_includes_head=True)
        
        # Etiqueta
        mid_x = (x1 + x2) / 2
        ax.text(mid_x, y_pos + (0.3 if q > 0 else -0.3),
               f"{abs(q):.0f} N/m", ha='center', va='bottom' if q > 0 else 'top',
               color='blue', fontsize=10)
    
    # Dibujar cargas térmicas (representadas como gradiente de color)
    for load in thermal_loads:
        x1, x2 = load['start'], load['end']
        delta_T = load['delta_T']
        
        # Dibujar rectángulo de color para representar calor
        height = 0.2
        y_pos = 0.3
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


def plot_diagrams(beam: Beam, x: np.ndarray, point_loads: List[Dict],
                  distributed_loads: List[Dict], thermal_loads: List[Dict]):
    """Dibujar diagramas de fuerza cortante y momento flector"""
    
    # Calcular valores
    V = beam.calculate_shear_force(x, point_loads, distributed_loads)
    M = beam.calculate_bending_moment(x, point_loads, distributed_loads)
    w = beam.calculate_deflection(x, point_loads, distributed_loads, thermal_loads)
    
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
    
    # Diagrama de deformada (amplificado)
    # Normalizar deformación para visualización
    max_deflection = np.max(np.abs(w)) if np.max(np.abs(w)) > 0 else 1
    scale_factor = 0.5 / max_deflection if max_deflection > 0 else 1
    w_scaled = w * scale_factor
    
    ax3.plot(x, w_scaled, 'g-', linewidth=2, label='Deformada')
    ax3.plot([0, beam.length], [0, 0], 'k--', alpha=0.5, label='Viga sin deformar')
    ax3.set_xlabel('Posición (m)', fontsize=10)
    ax3.set_ylabel('Deformación (escala amplificada)', fontsize=10)
    ax3.set_title('Diagrama de Deformada', fontsize=12, fontweight='bold')
    ax3.grid(True, alpha=0.3)
    ax3.legend()
    
    # Ajustar diseño
    plt.tight_layout()
    st.pyplot(fig)
    plt.close()
    
    return V, M, w


def plot_3d_view(beam: Beam, x: np.ndarray, point_loads: List[Dict],
                distributed_loads: List[Dict], thermal_loads: List[Dict]):
    """Vista 3D de la viga deformada"""
    from mpl_toolkits.mplot3d import Axes3D
    
    # Calcular deformación
    w = beam.calculate_deflection(x, point_loads, distributed_loads, thermal_loads)
    
    # Normalizar para visualización
    max_deflection = np.max(np.abs(w)) if np.max(np.abs(w)) > 0 else 1
    scale_factor = 2.0 / max_deflection if max_deflection > 0 else 1
    w_scaled = w * scale_factor
    
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Viga sin deformar
    ax.plot([0, beam.length], [0, 0], [0, 0], 'k--', linewidth=2, label='Sin deformar')
    
    # Viga deformada
    ax.plot(x, w_scaled, np.zeros_like(x), 'g-', linewidth=3, label='Deformada')
    
    # Apoyos
    ax.scatter([0, beam.length], [0, 0], [0, 0], color='red', s=100, label='Apoyos')
    
    # Cargas puntuales
    for load in point_loads:
        pos = load['position']
        force = load['force']
        ax.scatter([pos], [0], [0], color='red', s=50)
        # Flecha de fuerza
        ax.quiver(pos, 0, 0, 0, 0, force/1000, color='red', arrow_length_ratio=0.1)
    
    # Cargas distribuidas (representadas como flechas)
    for load in distributed_loads:
        x1, x2 = load['start'], load['end']
        q = load['intensity']
        num_points = 5
        for x_pos in np.linspace(x1, x2, num_points):
            ax.quiver(x_pos, 0, 0, 0, 0, q/2000, color='blue', arrow_length_ratio=0.1)
    
    ax.set_xlabel('Longitud (m)', fontsize=12)
    ax.set_ylabel('Deformación (amplificada)', fontsize=12)
    ax.set_zlabel('Altura', fontsize=12)
    ax.set_title('Vista 3D de la Viga Deformada', fontsize=14, fontweight='bold')
    ax.legend()
    
    st.pyplot(fig)
    plt.close()


# ============================================================================
# INTERFAZ DE USUARIO
# ============================================================================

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
    
    col1, col2, col3 = st.columns(3)
    
    with col1:
        length = st.number_input(
            "Longitud de la viga (m)",
            min_value=1.0,
            max_value=20.0,
            value=5.0,
            step=0.1,
            help="Longitud total de la viga"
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
    
    # Crear objeto viga
    beam = Beam(length=length, E=E, I=I)
    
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
            load = LoadManager.create_point_load_form(str(i+1))
            if load['position'] <= length:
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
            load = LoadManager.create_distributed_load_form(str(i+1))
            if load['start'] < load['end'] and load['end'] <= length:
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
            load = LoadManager.create_thermal_load_form(str(i+1))
            if load['start'] < load['end'] and load['end'] <= length:
                thermal_loads.append(load)
    
    # ========================================================================
    # VISUALIZACIÓN Y RESULTADOS
    # ========================================================================
    
    if st.button("🔄 Calcular y Visualizar", type="primary"):
        
        # Validación
        if length <= 0:
            st.error("La longitud de la viga debe ser mayor que cero")
            return
        
        # Crear array de puntos para cálculo
        num_points = 1000
        x = np.linspace(0, length, num_points)
        
        # Mostrar esquema de la viga
        st.markdown('<p class="sub-header">📐 Esquema de la Viga</p>', unsafe_allow_html=True)
        plot_beam_with_loads(length, point_loads, distributed_loads, thermal_loads)
        
        # Calcular reacciones
        try:
            R_A, R_B = beam.calculate_reactions(point_loads, distributed_loads, thermal_loads)
            
            # Mostrar reacciones
            st.markdown('<p class="sub-header">⚖️ Reacciones en Apoyos</p>', unsafe_allow_html=True)
            col1, col2 = st.columns(2)
            with col1:
                st.metric("Reacción en A", f"{R_A:.2f} N", delta=f"{R_A/abs(R_A)*100:.1f}%" if R_A != 0 else None)
            with col2:
                st.metric("Reacción en B", f"{R_B:.2f} N", delta=f"{R_B/abs(R_B)*100:.1f}%" if R_B != 0 else None)
            
            # Verificar equilibrio
            total_force = sum(load['force'] for load in point_loads) + \
                          sum(load['intensity'] * (load['end'] - load['start']) for load in distributed_loads)
            
            if abs(R_A + R_B - total_force) > 1e-6:
                st.warning(f"Advertencia: Las reacciones no equilibran completamente las cargas. Diferencia: {R_A + R_B - total_force:.2f} N")
            
            # Mostrar diagramas
            st.markdown('<p class="sub-header">📊 Diagramas de Esfuerzos</p>', unsafe_allow_html=True)
            V, M, w = plot_diagrams(beam, x, point_loads, distributed_loads, thermal_loads)
            
            # Valores máximos
            st.markdown('<p class="sub-header">📈 Valores Máximos</p>', unsafe_allow_html=True)
            
            col1, col2, col3 = st.columns(3)
            with col1:
                max_shear = np.max(np.abs(V))
                st.metric("Fuerza Cortante Máxima", f"{max_shear:.2f} N")
            with col2:
                max_moment = np.max(np.abs(M))
                st.metric("Momento Flector Máximo", f"{max_moment:.2f} N·m")
            with col3:
                max_deflection = np.max(np.abs(w))
                st.metric("Deformación Máxima", f"{max_deflection:.6f} m")
            
            # Vista 3D
            if st.checkbox("Mostrar vista 3D de la deformada"):
                st.markdown('<p class="sub-header">🎯 Vista 3D</p>', unsafe_allow_html=True)
                plot_3d_view(beam, x, point_loads, distributed_loads, thermal_loads)
            
            # Datos detallados
            with st.expander("📋 Datos Detallados"):
                st.write("### Valores en puntos clave")
                
                # Crear tabla con valores
                data = {
                    'Posición (m)': x[::100],  # Cada 100 puntos
                    'Fuerza Cortante (N)': V[::100],
                    'Momento Flector (N·m)': M[::100],
                    'Deformación (m)': w[::100]
                }
                
                df = st.dataframe(data)
                
                # Descargar datos
                st.download_button(
                    label="📥 Descargar datos como CSV",
                    data=df.to_csv(index=False).encode('utf-8'),
                    file_name="viga_resultados.csv",
                    mime="text/csv"
                )
            
        except Exception as e:
            st.error(f"Error en el cálculo: {str(e)}")
            st.error("Verifique los parámetros de entrada")
    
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
        
        - La deformación se calcula de forma aproximada
        - No se considera el peso propio de la viga
        - Las cargas térmicas se modelan de forma simplificada
        
        ### Fórmulas Utilizadas
        
        - **Fuerza Cortante**: V = R_A - ΣF (cargas a la izquierda)
        - **Momento Flector**: M = R_A * x - ΣF * (x - x_i)
        - **Deformación**: Aproximación basada en la ecuación de la elástica
        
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
            <p>Desarrollado con Streamlit y CALFEM | Versión 1.0.0</p>
        </div>
    """, unsafe_allow_html=True)


# ============================================================================
# EJECUCIÓN
# ============================================================================

if __name__ == "__main__":
    main()
