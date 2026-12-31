# -*- coding: utf-8 -*-
"""Pruebas de viga_streamlit frente a soluciones exactas de resistencia de materiales."""

import sys
from pathlib import Path

import numpy as np
import pytest

APP_DIR = Path(__file__).parent.parent / "viga_streamlit"
sys.path.insert(0, str(APP_DIR))

from calculo_viga import Beam

E, I = 2.1e11, 1e-4
EI = E * I


def P(x, F):
    return {"position": x, "force": F}


def Q(x1, x2, q):
    return {"start": x1, "end": x2, "intensity": q}


def test_puntual_centrada():
    r = Beam(5, E, I).calcular([P(2.5, 1000)])
    assert np.allclose([r.R_A, r.R_B], 500)
    assert np.isclose(r.M.max(), 1250)
    assert np.isclose(r.w.min(), -1000 * 5**3 / (48 * EI))


@pytest.mark.parametrize("a", [0.3, 2.0, 3.7])
def test_puntual_excentrica(a):
    L, F = 5.0, 1000.0
    b = L - a
    r = Beam(L, E, I).calcular([P(a, F)])
    assert np.allclose([r.R_A, r.R_B], [F * b / L, F * a / L])
    assert np.isclose(r.M.max(), F * a * b / L)
    c = min(a, b)
    exacta = F * c * (L**2 - c**2) ** 1.5 / (9 * np.sqrt(3) * L * EI)
    assert np.isclose(-r.w.min(), exacta, rtol=1e-4)


def test_uniforme_completa():
    L, q = 4.0, 500.0
    r = Beam(L, E, I).calcular((), [Q(0, L, q)])
    assert np.allclose([r.R_A, r.R_B], q * L / 2)
    assert np.isclose(r.M.max(), q * L**2 / 8)
    assert np.isclose(r.w.min(), -5 * q * L**4 / (384 * EI))


def test_uniforme_parcial():
    # R_B = q b (x1 + b/2) / L ; M max = R_A x1 + R_A^2 / (2 q)
    r = Beam(6, E, I).calcular((), [Q(1, 3, 600)])
    assert np.allclose([r.R_A, r.R_B], [800, 400])
    assert np.isclose(r.M.max(), 800 * 1 + 800**2 / (2 * 600))


def test_combinacion_cumple_equilibrio_y_contorno():
    r = Beam(8, E, I).calcular([P(1, 2000), P(6.5, -700), P(0, 300)], [Q(2, 7, 400), Q(4, 8, -150)])
    assert np.isclose(r.R_A + r.R_B, 2000 - 700 + 300 + 2000 - 600)
    assert np.isclose(r.R_B * 8, 2000 * 1 - 700 * 6.5 + 2000 * 4.5 - 600 * 6)
    assert np.allclose(r.M[[0, -1]], 0, atol=1e-6)
    assert np.allclose(r.w[[0, -1]], 0, atol=1e-12)
    # V = dM/dx
    dx = np.diff(r.x)
    ok = dx > 0
    assert np.allclose(np.diff(r.M)[ok] / dx[ok], ((r.V[1:] + r.V[:-1]) / 2)[ok], atol=1e-2)


def test_temperatura_uniforme_solo_alarga():
    r = Beam(5, E, I, alpha=1.2e-5).calcular(termicas=[{"start": 1, "end": 4, "delta_T": 50}])
    assert np.isclose(r.alargamiento, 1.2e-5 * 50 * 3)
    assert np.allclose([r.R_A, r.R_B, np.abs(r.M).max(), np.abs(r.w).max()], 0)


@pytest.mark.parametrize("cargas", [([P(6, 1)], []), ([], [Q(3, 2, 1)]), ([], [Q(1, 6, 1)])])
def test_cargas_no_validas(cargas):
    with pytest.raises(ValueError):
        Beam(5, E, I).calcular(*cargas)


def test_app():
    testing = pytest.importorskip("streamlit.testing.v1")
    at = testing.AppTest.from_file(str(APP_DIR / "app.py"), default_timeout=60).run()
    at.button[0].click().run()
    assert not at.error and not at.exception
    valores = {m.label: m.value for m in at.metric}
    assert valores["Reacción en A"] == "600.00 N"
    assert valores["Reacción en B"] == "400.00 N"
    assert valores["Momento Flector Máximo"] == "1200.00 N·m"
    # La vista 3D no debe borrar los resultados
    at.checkbox[0].check().run()
    assert not at.error and not at.exception and at.metric
    # Una carga que queda fuera al acortar la viga se avisa, no se ignora en silencio
    at.number_input(key="length").set_value(1.5).run()
    assert at.error and not at.metric
