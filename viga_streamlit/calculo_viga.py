"""
Motor de cálculo de vigas biapoyadas con CALFEM (elementos beam2e / beam2s).

Sin dependencias de Streamlit. Unidades SI (m, N, Pa, °C).

Convenio de signos:
- Cargas: positivas hacia abajo.
- Reacciones: positivas hacia arriba.
- Cortante V: positivo si la resultante a la izquierda de la sección va hacia arriba.
- Momento M: positivo si tracciona la fibra inferior.
- Flecha w: positiva hacia arriba (una viga cargada hacia abajo da w < 0).

A es un apoyo fijo y B un apoyo deslizante en horizontal.
"""

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np

# Usa el CALFEM de este repositorio, sin necesidad de instalarlo
_SRC = str(Path(__file__).resolve().parent.parent / "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import calfem.core as cfc  # noqa: E402

PUNTOS_POR_TRAMO = 201


@dataclass
class Resultados:
    """Resultados a lo largo de la viga.

    En la posición de una carga puntual x aparece dos veces: con los valores
    a la izquierda y a la derecha del salto de cortante.
    """
    R_A: float
    R_B: float
    x: np.ndarray
    V: np.ndarray
    M: np.ndarray
    w: np.ndarray
    alargamiento: float  # desplazamiento horizontal de B por temperatura (m)


class Beam:
    """Viga biapoyada de sección constante."""

    def __init__(self, length: float, E: float, I: float, A: float = 1e-2,
                 alpha: float = 1.2e-5):
        for nombre, valor in (("longitud", length), ("E", E), ("I", I), ("A", A)):
            if not valor > 0:
                raise ValueError(f"El valor de {nombre} debe ser mayor que cero")
        self.length = float(length)
        self.E = E
        self.I = I
        self.A = A  # no influye en la flexión
        self.alpha = alpha

    def _validar(self, puntuales, distribuidas, termicas):
        L = self.length
        for c in puntuales:
            if not 0 <= c["position"] <= L:
                raise ValueError(f"Carga puntual fuera de la viga: x = {c['position']} m")
        for c in [*distribuidas, *termicas]:
            if not 0 <= c["start"] < c["end"] <= L:
                raise ValueError(f"Tramo de carga no válido: de {c['start']} a {c['end']} m")

    def _resolver(self, nodos, puntuales, distribuidas):
        """Resuelve la viga con un elemento beam2e entre cada dos nodos."""
        n = len(nodos)
        ep = [self.E, self.A, self.I]
        K = np.zeros((3 * n, 3 * n))
        f = np.zeros((3 * n, 1))

        for c in puntuales:
            i = int(np.argmin(np.abs(nodos - c["position"])))
            f[3 * i + 1] -= c["force"]

        elementos = []
        for i in range(n - 1):
            ex = [nodos[i], nodos[i + 1]]
            medio = sum(ex) / 2
            q = sum(c["intensity"] for c in distribuidas if c["start"] < medio < c["end"])
            edof = np.arange(3 * i + 1, 3 * i + 7)
            Ke, fe = cfc.beam2e(ex, [0, 0], ep, [0, -q])
            cfc.assem(edof, K, Ke, f, fe)
            elementos.append((ex, edof, q))

        # Fijos: u y v en A, v en B
        a, r = cfc.solveq(K, f, np.array([1, 2, 3 * n - 1]))
        a, r = np.asarray(a).ravel(), np.asarray(r).ravel()

        tramos = []
        for ex, edof, q in elementos:
            es, edi, eci = cfc.beam2s(ex, [0, 0], ep, a[edof - 1], [0, -q], PUNTOS_POR_TRAMO)
            # CALFEM usa V = -dM/dx; aquí V = dM/dx
            tramos.append((ex[0] + np.ravel(eci), -es[:, 1], es[:, 2], edi[:, 1], q))
        return r[1], r[3 * n - 2], tramos

    def calcular(self, puntuales: Sequence[Dict] = (), distribuidas: Sequence[Dict] = (),
                 termicas: Sequence[Dict] = ()) -> Resultados:
        """
        puntuales:    [{'position': x, 'force': F}]
        distribuidas: [{'start': x1, 'end': x2, 'intensity': q}]
        termicas:     [{'start': x1, 'end': x2, 'delta_T': dT}], uniformes en el canto
        """
        self._validar(puntuales, distribuidas, termicas)

        puntos: List[float] = [0.0, self.length / 2, self.length]
        puntos += [c["position"] for c in puntuales]
        puntos += [c[k] for c in distribuidas for k in ("start", "end")]
        nodos = np.unique(np.round(puntos, 9))
        R_A, R_B, tramos = self._resolver(nodos, puntuales, distribuidas)

        # Nodo donde se anula el cortante, para dar el momento máximo exacto
        extra = [x[0] + V[0] / q for x, V, _, _, q in tramos if q and V[0] * V[-1] < 0]
        if extra:
            nodos = np.unique(np.round([*nodos, *extra], 9))
            R_A, R_B, tramos = self._resolver(nodos, puntuales, distribuidas)

        # Un calentamiento uniforme en el canto no flecta una viga isostática: solo la alarga
        alargamiento = self.alpha * sum(c["delta_T"] * (c["end"] - c["start"]) for c in termicas)

        x, V, M, w = (np.concatenate([t[k] for t in tramos]) for k in range(4))
        return Resultados(float(R_A), float(R_B), x, V, M, w, float(alargamiento))
