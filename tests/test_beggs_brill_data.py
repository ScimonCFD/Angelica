"""
Beggs-Brill liquid holdup against measured data (v1.41.0).

Data — READ IN SOURCE (full text through Europe PMC, PMC12552571, read
2026-12-04): das Neves, Vieira, Cenzi, Fabro, Foresti, Castro (2025),
"Dataset of two-phase flow in a horizontal pipe: synchronized measurements of
acceleration, pressure, void fraction and high-velocity camera", Data in Brief
63, 112117.  Air–water, horizontal steel pipe, D = 0.0805 m (Table 3); void
fraction trapped by quick-closing valves and measured by fluid drainage,
± 0.01–0.02 (Table 4).  Liquid holdup H_L = 1 − void fraction.

Table 4 is printed with decimal commas and dropped points ("0586" for
0.586 m/s); the values are read as such.  Left out: point 13 (Table 4
repeats point 12's velocities, while Table 1 gives 1.353 / 1.399 m/s) and
points 21–22 (their liquid velocities are garbled, "2,96,673").  Points 1–7,
20 and 23 have no drainage measurement.

In a horizontal pipe Beggs-Brill's holdup depends only on the input liquid
fraction λ_L = j_L/(j_L + j_G) and the Froude number v_m²/(g·D), so the gas
density (1.33–2.81 kg/m³ across the points, not given per point) does not
enter.  All points are slug flow (Table 1); Beggs-Brill puts points 14 and
17–19 in its distributed pattern, point 14 only 0.8 % above its L4
boundary (N_Fr 4.071 against 4.039), so its error's sign is sensitive.

Sensitivity to the data choices (v1.41.0 review): Table 1 lists different
velocities from Table 4 for most points (point 12: 1.315 / 0.845 against
1.172 / 0.904 m/s; Table 4 evidently has copying errors).  Table 4 is used
because it pairs the velocities with the quick-closing measurements.  With
Table 1's velocities: mean −0.045, mean absolute 0.052, min −0.122; adding
points 13, 21, 22 (14 points): mean −0.050.  With the other void-fraction
methods instead of drainage: image −0.076 / 0.083, resistive sensor
−0.053 / 0.067 (mean / mean absolute).  The under-prediction holds in every
case.

Obtained (11 points): H_L(Beggs-Brill) − H_L(measured) from −0.146 (point
12) to +0.038; mean −0.043, mean absolute 0.057 — the correlation
under-predicts the liquid holdup here on average, by more than the ±0.01–0.02 of
the measurement.  Bounds: a regression guard set after the results, not an
accuracy claim (no published accuracy of Beggs-Brill for these conditions
was read).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from angelica.closures.beggs_brill import beggs_brill_gradient  # noqa: E402

# point: (j_L m/s, j_G m/s, void fraction by drainage)
NEVES_2025 = {
    8: (0.586, 0.519, 0.36), 9: (0.584, 0.987, 0.55), 10: (0.592, 1.481, 0.57),
    11: (1.191, 0.382, 0.19), 12: (1.172, 0.904, 0.25), 14: (1.315, 0.478, 0.22),
    15: (1.266, 0.962, 0.36), 16: (1.226, 1.661, 0.37), 17: (2.154, 0.512, 0.16),
    18: (2.038, 1.041, 0.24), 19: (2.005, 1.207, 0.22),
}
D, ROUGHNESS = 0.0805, 0.000596


def holdup(j_l: float, j_g: float) -> float:
    v_m = j_l + j_g
    return beggs_brill_gradient(v_m, j_l / v_m, 998.0, 2.0, 1e-3, 1.8e-5, D, ROUGHNESS, 0.0).holdup


def test_horizontal_holdup_against_measurements():
    errors = {k: holdup(jl, jg) - (1.0 - a) for k, (jl, jg, a) in NEVES_2025.items()}
    mean = sum(errors.values()) / len(errors)
    mean_abs = sum(abs(e) for e in errors.values()) / len(errors)
    assert mean == pytest.approx(-0.043, abs=0.005)
    assert mean_abs == pytest.approx(0.057, abs=0.005)
    assert -0.16 < min(errors.values()) and max(errors.values()) < 0.05, errors


def test_gas_density_does_not_enter_the_horizontal_holdup():
    """The reason the unknown per-point gas density does not matter."""
    v_m, c_l = 1.5, 0.4
    a = beggs_brill_gradient(v_m, c_l, 998.0, 1.33, 1e-3, 1.8e-5, D, ROUGHNESS, 0.0).holdup
    b = beggs_brill_gradient(v_m, c_l, 998.0, 2.81, 1e-3, 1.8e-5, D, ROUGHNESS, 0.0).holdup
    assert a == b
