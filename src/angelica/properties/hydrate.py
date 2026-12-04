"""
Gas-hydrate formation conditions — van der Waals–Platteeuw model.

Equilibrium of water between liquid water (L) and hydrate (H), with the
empty hydrate lattice (β) as intermediate state:

    Δμ_w^{β−L}(T, P) = Δμ_w^{β−H}(T, P)

Hydrate side (van der Waals & Platteeuw 1959):

    Δμ_w^{β−H} / RT = −Σ_m ν_m · ln(1 − Σ_j θ_mj),
    θ_mj = C_mj·f_j / (1 + Σ_k C_mk·f_k),     C_mj = (A_mj / T)·exp(B_mj / T)

with guest fugacities f_j (atm) from the Peng-Robinson EOS of the hydrate
formers (dry basis; water is assumed present in excess).  ν: sI small 1/23,
large 3/23; sII small 2/17, large 1/17.

Water side (Holder et al. 1980 form), liquid-water basis for T ≥ T0:

    Δμ_w^{β−L} / RT = Δμ0 / (R·T0) − ∫_{T0}^{T} Δh_w / (R·T²) dT + Δv_w·P / (R·T) − ln x_w
    Δh_w(T) = Δh0_L + ∫_{T0}^{T} Δcp dT,   Δcp = −38.12 + 0.141·(T − T0)  J/(mol·K)

Parameters
----------
Langmuir constants: Munck, Skjold-Jørgensen & Rasmussen (1988), Chem. Eng.
Sci. 43, 2661, as tabulated (A in K/atm, B in K) by Antunes et al. (2018),
Braz. J. Chem. Eng. 35, 265, Table 2.

Empty-lattice reference properties (T0 = 273.15 K): sI Δμ0 = 1264 J/mol,
Δh0 = 1151 J/mol (ice), Δv0 = 3.0 cm³/mol (ice); sII 883 J/mol, 808 J/mol,
3.4 cm³/mol (Holder et al. 1980, the set Munck's constants were fitted with;
values as tabulated by Dongre et al. 2022, Sci. Rep. 12, 16688, Table 1).
Liquid basis: Δh0_L = Δh0 − 6009.5 J/mol (ice fusion), Δv0_L = Δv0 + 1.6 cm³/mol.
Δcp from Holder & Hand (1982), as given by Dongre et al. (2022), Eq. 7.

Validation status
-----------------
- Quadruple points of CH4, C2H6, C3H8 and CO2 (Sloan & Koh values seen
  through a secondary source): within 7.3 % in pressure at Q1 and 0.8 K at Q2.
- Methane solubility in water (the Henry term), against the measurements of
  Böttger, Kamps & Maurer (2016), Fluid Phase Equilib. 407, 209 — read in the
  NIST ThermoML archive: 283 K and 298 K, 1.2–10.4 MPa, all 13 points
  inside their expanded uncertainty (deviations −4.1 … +3.5 %).
- High pressure (Sloan & Koh values quoted by Algaba et al. 2024,
  arXiv:2408.01819, Table III — secondary source): methane at 40 MPa
  295.4 K against 297 K (−1.6 K); CO2 at 10 MPa +0.4 K and at 40 MPa −1.3 K.
- Pure methane, 274–289 K, 2.9–14.2 MPa, against Semenov et al. (2024),
  Data in Brief 53, 110138, Table 1 (read in source): the model is 0.60 to
  0.91 K too cold (test_hydrate.py).
- Methane + 4.34 % propane (sII), 276–294 K, 1.0–9.6 MPa, against Semenov
  et al. (2023), Data in Brief 49, 109303, Table 1 (read in source): up to
  +0.29 K near 1 MPa, −1.57 K at 9.57 MPa — cold at high pressure, as for
  methane; beyond 1 K above about 5 MPa.  (All the hydrate data read so far
  come from one laboratory, Gubkin University.)
- CO2, 274–283 K, 1.3–4.5 MPa, against Semenov et al. (2022), Data in
  Brief 42, 108289, Table 2 (read in source): +0.05 to +0.32 K.
- Multicomponent natural gases (C2, C4, N2, CO2 together) and methane above
  289 K are NOT validated.

Known deviations
----------------
- Methane: the dissolved-gas term raises the formation pressure by only
  0.7 % at 273 K, 2 % at 285 K, 4 % at 290 K and 7 % at 295 K.  It is not
  the cause of the model running high at the warm end; whether Munck et al.
  fitted their constants with or without it could not be established (the
  1988 paper was not accessible).  Antunes et al. (2018) apply a solubility
  correction to every gas with these same constants, and so does this
  module.
- CO2 above about 40 MPa (liquid CO2): Henry's law without a Poynting
  factor over-predicts the dissolved CO2 (the molality is taken proportional
  to the fugacity without limit), and the predicted hydrate temperature
  falls instead of rising: 280.8 K at 100 MPa against 289.7 K.  A Poynting
  factor with the usual v̄ = 32 cm³/mol would correct the trend, but with the
  NIST Henry constants it puts the methane solubility 5–10 % below the
  measurements above, so it was not added.

Scope and limitations
---------------------
- Liquid water–hydrate–gas (Lw-H-V and Lw-H-Lhc) only, T ≥ 273.15 K; the
  ice branch is not implemented.
- Inhibitors (methanol, MEG) through the water activity of inhibitor.py
  (roadmap 2b.3); no salts.  The hydrate formers dissolved in the water
  lower its activity (x_w < 1, Henry's law with NIST constants, no Poynting
  correction); this matters most for CO2 (x_CO2 ≈ 0.02–0.03).
- Structure H and heavy guests (C5+) are not hydrate formers here; they only
  dilute the gas and lower the formers' fugacities.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache

_R = 8.314462618
_T0 = 273.15
_ATM = 101_325.0
_H_FUS_ICE = 6009.5           # J/mol
_DV_FUS_ICE = 1.6e-6          # m³/mol, v_liquid − v_ice (liquid is denser)


@dataclass(frozen=True)
class _Structure:
    name: str
    nu_small: float
    nu_large: float
    dmu0: float                # J/mol
    dh0_ice: float             # J/mol
    dv0_ice: float             # m³/mol


STRUCTURES = (
    _Structure("sI", 1.0 / 23.0, 3.0 / 23.0, 1264.0, 1151.0, 3.0e-6),
    _Structure("sII", 2.0 / 17.0, 1.0 / 17.0, 883.0, 808.0, 3.4e-6),
)

# Munck et al. (1988): (A×10³ K/atm, B K) for (small, large) cavities.
_MUNCK = {
    # CAS:        sI small        sI large         sII small        sII large
    "74-82-8":   ((0.7228, 3187), (23.35, 2653), (0.2207, 3453), (100.0, 1916)),   # methane
    "74-84-0":   ((0.0, 0.0),     (3.039, 3861), (0.0, 0.0),     (240.0, 2967)),   # ethane
    "74-98-6":   ((0.0, 0.0),     (0.0, 0.0),    (0.0, 0.0),     (5.455, 4638)),   # propane
    "75-28-5":   ((0.0, 0.0),     (0.0, 0.0),    (0.0, 0.0),     (189.3, 3800)),   # isobutane
    "106-97-8":  ((0.0, 0.0),     (0.0, 0.0),    (0.0, 0.0),     (30.51, 3699)),   # n-butane
    "7727-37-9": ((1.617, 2905),  (6.078, 2431), (0.1742, 3082), (18.00, 1728)),   # nitrogen
    "124-38-9":  ((0.2474, 3410), (42.46, 2813), (0.0845, 3615), (851.0, 2025)),   # CO2
}
HYDRATE_FORMER_CAS = frozenset(_MUNCK)

# Henry's-law solubility in water, NIST Chemistry WebBook (R. Sander's
# compilation, NIST SRD 69): k_H(T) = k°_H·exp(D·(1/T − 1/298.15)),
# k°_H in mol/(kg·bar), D = d ln k_H / d(1/T) in K.  For each gas the most
# frequent entry that has a temperature dependence.
_HENRY = {
    "74-82-8": (0.0014, 1600.0),     # methane
    "74-84-0": (0.0019, 2300.0),     # ethane
    "74-98-6": (0.0015, 2700.0),     # propane
    "75-28-5": (0.00081, 2700.0),    # isobutane
    "106-97-8": (0.0012, 3100.0),    # n-butane
    "7727-37-9": (0.00065, 1300.0),  # nitrogen
    "124-38-9": (0.034, 2400.0),     # CO2
}
_M_WATER = 0.018015                   # kg/mol


def water_mole_fraction(T: float, fug_atm: dict[str, float]) -> float:
    """Mole fraction of water in the aqueous liquid with the dissolved hydrate
    formers: molality m_j = k_H,j(T)·f_j (Henry), x_w = (1/M_w) / (1/M_w + Σ m_j).
    The Poynting factor exp(−v̄_j^∞·P/RT) is neglected (no sourced partial
    molar volumes); it would lower the solubility by about 5–7 % at 5 MPa."""
    m_total = 0.0
    for cas, f_atm in fug_atm.items():
        k0, D = _HENRY.get(cas, (0.0, 0.0))
        m_total += k0 * math.exp(D * (1.0 / T - 1.0 / 298.15)) * f_atm * 1.01325
    return (1.0 / _M_WATER) / (1.0 / _M_WATER + m_total)


def _water_activity(T: float, P: float, fug: dict[str, float], y_water: float | None,
                    inhibitor: tuple[str, float] | None = None) -> float:
    """Mole fraction (activity basis) of water for the vdW-P liquid term.

    With liquid water present, the aqueous phase with the dissolved formers
    (``water_mole_fraction``).  With ``y_water`` (the water mole fraction of
    an undersaturated gas, roadmap 2b.1): the water activity relative to pure
    liquid water, y_w·P/P_sat(T) (ideal vapour, Raoult — the free-water
    model), when that is the smaller: no free water, hydrate–vapour
    equilibrium.  At saturation the two coincide and the curve is the
    water-saturated one.

    Known bias (estimated by the v1.35.0 review, not measured): the strict
    activity is y_w·P·φ_w/(P_sat·φ_sat·exp(v_L(P−P_sat)/RT)).  Omitting the
    Poynting factor raises a_w by about 5.5 % at 70 bar and 10 °C, and the
    vapour fugacity coefficient of water in methane roughly 10–15 % more;
    with dT/d ln a_w ≈ 12 K the undersaturated hydrate temperature is about
    0.6–2 K too warm — on the safe side for a hydrate check."""
    x_w = water_mole_fraction(T, fug)
    if inhibitor is not None:                 # roadmap 2b.3: inhibitor in the free water
        from .inhibitor import water_activity
        x_w *= water_activity(inhibitor[0], inhibitor[1], T)
    if y_water is None:
        return x_w
    from .free_water import water_psat_pa
    return min(x_w, y_water * P / water_psat_pa(T))


def _checked_water_fraction(y: float | None) -> float | None:
    """The water mole fraction of a gas, rounded for the caches: None (water
    in excess) or a finite value in [0, 1]."""
    if y is None:
        return None
    y = float(y)
    if not (math.isfinite(y) and 0.0 <= y <= 1.0):
        raise ValueError(f"water_mole_fraction_gas must be finite and in [0, 1] (got {y})")
    return float(f"{y:.8g}")


def _langmuir(cas: str, structure: int, cavity: int, T: float) -> float:
    """Langmuir constant (1/atm) of a guest in a cavity (0 small, 1 large)."""
    A, B = _MUNCK[cas][2 * structure + cavity]
    if A == 0.0:
        return 0.0
    return A * 1e-3 / T * math.exp(B / T)


def _dmu_water_liquid(st: _Structure, T: float, P: float, x_w: float = 1.0) -> float:
    """Δμ_w^{β−L}/RT on the liquid-water basis."""
    dh0_l = st.dh0_ice - _H_FUS_ICE
    dv_l = st.dv0_ice + _DV_FUS_ICE

    def dh(Tp: float) -> float:
        d = Tp - _T0
        return dh0_l - 38.12 * d + 0.5 * 0.141 * d * d

    # ∫ Δh/(R T²) dT by Simpson's rule (smooth integrand)
    n = 40
    a, b = _T0, T
    hstep = (b - a) / n
    s = dh(a) / a**2 + dh(b) / b**2
    for i in range(1, n):
        Tp = a + i * hstep
        s += (4 if i % 2 else 2) * dh(Tp) / Tp**2
    integral = s * hstep / 3.0 / _R
    return st.dmu0 / (_R * _T0) - integral + dv_l * P / (_R * T) - math.log(x_w)


def _dmu_water_hydrate(st_index: int, T: float, fug_atm: dict[str, float]) -> float:
    """Δμ_w^{β−H}/RT from cavity occupancies."""
    st = STRUCTURES[st_index]
    total = 0.0
    for cavity, nu in ((0, st.nu_small), (1, st.nu_large)):
        cf = sum(_langmuir(cas, st_index, cavity, T) * f for cas, f in fug_atm.items())
        total += nu * math.log1p(cf)          # −ν ln(1 − Σθ) = ν ln(1 + Σ C f)
    return total


def _former_fugacities(component_names, zs, T: float, P: float, eos_name: str) -> dict[str, float]:
    """Fugacities (atm) of the hydrate formers in the dry hydrocarbon fluid."""
    from .compositional_fluid import _get_flash_obj
    flash_obj = _get_flash_obj(tuple(component_names), eos_name)
    consts = flash_obj.constants
    try:
        res = flash_obj.flash(T=T, P=P, zs=list(zs))
        phase = res.gas if res.gas is not None else res.phases[0]
        fugs = phase.fugacities()
    except ZeroDivisionError:                 # single component: no stability test
        phase = flash_obj.gas.to(T=T, P=P, zs=list(zs))
        phase.constants, phase.correlations = flash_obj.gas.constants, flash_obj.gas.correlations
        fugs = phase.fugacities()
    return {cas: f / _ATM for cas, f in zip(consts.CASs, fugs) if cas in HYDRATE_FORMER_CAS and f > 0.0}


@dataclass(frozen=True)
class HydratePoint:
    temperature_c: float
    pressure_pa: float
    structure: str


def _dry_basis(component_names, zs):
    from .free_water import find_water_index
    w = find_water_index(tuple(component_names))
    names = tuple(n for i, n in enumerate(component_names) if i != w)
    z = [x for i, x in enumerate(zs) if i != w]
    s = sum(z)
    return names, tuple(x / s for x in z)


def _solve_formation_pressure(names: tuple[str, ...], zs: tuple[float, ...], T: float, eos_name: str,
                              p_guess: float | None = None, y_water: float | None = None,
                              inhibitor: tuple[str, float] | None = None):
    """(P_eq, structure) with the lowest formation pressure, or None.

    With ``p_guess`` (e.g. the previous point of a curve) the root is
    bracketed by ×1.25 steps around it; otherwise by stepping up from 0.2 bar
    (at very high pressure the Δv·P term can make the empty lattice stable
    again, so the ends of the range may share a sign).  Regula falsi
    (Illinois) refines the bracket to 1e-5 in ln P.
    """
    from .compositional_fluid import _get_flash_obj
    cas = _get_flash_obj(names, eos_name).constants.CASs
    if not any(c in HYDRATE_FORMER_CAS and z > 0.0 for c, z in zip(cas, zs)):
        return None
    ln_lo_lim, ln_hi_lim = math.log(2e4), math.log(1.5e8)
    step = math.log(1.25)
    best = None
    sii_formers = {"74-98-6", "75-28-5", "106-97-8"}          # propane, butanes: sII only
    order = (1, 0) if any(c in sii_formers and z > 0.0 for c, z in zip(cas, zs)) else (0, 1)
    for si in order:
        st = STRUCTURES[si]

        def F(lnP: float, st=st, si=si) -> float:
            P = math.exp(lnP)
            fug = _former_fugacities(names, zs, T, P, eos_name)
            return (_dmu_water_liquid(st, T, P, _water_activity(T, P, fug, y_water, inhibitor))
                    - _dmu_water_hydrate(si, T, fug))

        if best is not None and F(math.log(best[0])) > 0.0:
            continue                          # not stable at the other structure's pressure
        bracket = None
        guess = best[0] if best is not None else p_guess
        if guess is not None:
            a = min(max(math.log(guess), ln_lo_lim), ln_hi_lim)
            f_a = F(a)
            if f_a > 0.0:                      # below the root: step up
                while a < ln_hi_lim and bracket is None:
                    b = a + step
                    f_b = F(b)
                    if f_b <= 0.0:
                        bracket = (a, b, f_a, f_b)
                    a, f_a = b, f_b
            else:                              # above the root: step down
                b, f_b = a, f_a
                while b > ln_lo_lim and bracket is None:
                    a = b - step
                    f_a = F(a)
                    if f_a > 0.0:
                        bracket = (a, b, f_a, f_b)
                    b, f_b = a, f_a
        if bracket is None:
            a = ln_lo_lim
            f_a = F(a)
            while a < ln_hi_lim:
                b = a + step
                f_b = F(b)
                if f_a > 0.0 >= f_b:
                    bracket = (a, b, f_a, f_b)
                    break
                a, f_a = b, f_b
        if bracket is None:
            continue                          # this structure does not form in range
        lo, hi, f_lo, f_hi = bracket
        side = 0
        x = 0.5 * (lo + hi)
        for _ in range(60):
            x = hi - f_hi * (hi - lo) / (f_hi - f_lo) if f_hi != f_lo else 0.5 * (lo + hi)
            fx = F(x)
            if abs(fx) < 1e-12 or hi - lo < 1e-5:
                break
            if fx > 0.0:
                lo, f_lo = x, fx
                if side == 1:
                    f_hi *= 0.5
                side = 1
            else:
                hi, f_hi = x, fx
                if side == -1:
                    f_lo *= 0.5
                side = -1
        P_eq = math.exp(x)
        if best is None or P_eq < best[0]:
            best = (P_eq, st.name)
    return best


@lru_cache(maxsize=4096)
def _formation_pressure(names: tuple[str, ...], zs: tuple[float, ...], T: float, eos_name: str,
                        y_water: float | None = None, inhibitor: tuple[str, float] | None = None):
    return _solve_formation_pressure(names, zs, T, eos_name, y_water=y_water, inhibitor=inhibitor)


_T_LOW_INHIBITED = 213.15     # K: lower end of the liquid-water branch with an inhibitor


def _lowest_temperature(inh: tuple[str, float] | None) -> float:
    """Lowest T (K) of the liquid-water branch: 0 °C for pure water; with an
    inhibitor −60 °C.  No ice phase is modelled: below the solution's ice
    point the water is treated as (metastable) liquid.  The ice point is not
    used as the limit because the fitted activity puts it too high at high
    methanol content (8.9 K at 50 %, see inhibitor.py), which would hide
    hydrate that forms above the real ice point."""
    return _T0 if inh is None else _T_LOW_INHIBITED


def hydrate_formation_pressure(component_names, zs, temperature_c: float, eos_name: str = "PR",
                               water_mole_fraction_gas: float | None = None,
                               inhibitor: tuple[str, float] | None = None) -> HydratePoint | None:
    """Pressure (Pa) above which hydrate forms at ``temperature_c`` (≥ 0 °C,
    or ≥ −60 °C with an inhibitor), and the stable structure;
    None if no former is present or it does not form below 1500 bar.
    ``water_mole_fraction_gas``: the water content of an undersaturated gas
    (None: water in excess, the water-saturated curve).  ``inhibitor``:
    ``(name, mass fraction in the free water)``, e.g. ``("methanol", 0.2)``
    (roadmap 2b.3)."""
    from .inhibitor import check_inhibitor
    inh = check_inhibitor(inhibitor)
    names, z = _dry_basis(component_names, zs)
    T = temperature_c + 273.15
    if T < _lowest_temperature(inh) - 1e-9:
        raise ValueError("Below the liquid-water branch (0 °C, or −60 °C with an inhibitor): "
                         "the ice branch is not implemented.")
    z_r = tuple(round(x, 8) for x in z)
    yw = _checked_water_fraction(water_mole_fraction_gas)
    if yw == 0.0:
        return None                           # a gas with no water forms no hydrate
    res = _formation_pressure(names, z_r, round(T, 4), eos_name.upper(), yw, inh)
    if res is None:
        return None
    return HydratePoint(temperature_c, res[0], res[1])


@lru_cache(maxsize=4096)
def _formation_temperature(names: tuple[str, ...], zs: tuple[float, ...], P: float, eos_name: str,
                           y_water: float | None = None, inhibitor: tuple[str, float] | None = None):
    """Highest T (K) at which some structure is stable at pressure P, or None
    (none above the lowest temperature of the liquid-water branch)."""
    from .compositional_fluid import _get_flash_obj
    cas = _get_flash_obj(names, eos_name).constants.CASs
    if not any(c in HYDRATE_FORMER_CAS and z > 0.0 for c, z in zip(cas, zs)):
        return None
    best = None
    T_lo0, T_hi0 = _lowest_temperature(inhibitor), _T0 + 45.0
    for si, st in enumerate(STRUCTURES):
        def G(T: float) -> float:
            fug = _former_fugacities(names, zs, T, P, eos_name)
            return (_dmu_water_liquid(st, T, P, _water_activity(T, P, fug, y_water, inhibitor))
                    - _dmu_water_hydrate(si, T, fug))

        g_lo = G(T_lo0)
        if g_lo > 0.0:
            continue                          # not stable even at 0 °C (or the ice point)
        g_hi = G(T_hi0)
        if g_hi <= 0.0:
            T_eq = T_hi0                      # still stable at 45 °C: report the cap
        else:
            # Regula falsi (Illinois): G is smooth in T, a few steps suffice.
            lo, hi, g_l, g_h = T_lo0, T_hi0, g_lo, g_hi
            T_eq = 0.5 * (lo + hi)
            side = 0
            for _ in range(60):
                T_eq = hi - g_h * (hi - lo) / (g_h - g_l)
                g = G(T_eq)
                if abs(g) < 1e-9 or hi - lo < 1e-4:
                    break
                if g <= 0.0:
                    lo, g_l = T_eq, g
                    if side == -1:
                        g_h *= 0.5
                    side = -1
                else:
                    hi, g_h = T_eq, g
                    if side == 1:
                        g_l *= 0.5
                    side = 1
        if best is None or T_eq > best[0]:
            best = (T_eq, st.name)
    return best


def hydrate_formation_temperature(component_names, zs, pressure_pa: float, eos_name: str = "PR",
                                  water_mole_fraction_gas: float | None = None,
                                  inhibitor: tuple[str, float] | None = None) -> HydratePoint | None:
    """Temperature (°C) below which hydrate forms at ``pressure_pa``, and the
    stable structure; None when no hydrate is stable above 0 °C (−60 °C with
    an inhibitor) at that
    pressure (45 °C is reported as a cap).  ``water_mole_fraction_gas``: the
    water content of an undersaturated gas (None: water in excess).
    ``inhibitor``: ``(name, mass fraction in the free water)``; then None
    means no hydrate above −60 °C."""
    from .inhibitor import check_inhibitor
    inh = check_inhibitor(inhibitor)
    names, z = _dry_basis(component_names, zs)
    z_r = tuple(round(x, 8) for x in z)
    yw = _checked_water_fraction(water_mole_fraction_gas)
    if yw == 0.0:
        return None                           # a gas with no water forms no hydrate
    res = _formation_temperature(names, z_r, float(round(pressure_pa, -2)), eos_name.upper(), yw, inh)
    if res is None:
        return None
    return HydratePoint(res[0] - 273.15, pressure_pa, res[1])


def hydrate_curve(component_names, zs, t_min_c: float = 0.0, t_max_c: float = 30.0,
                  n: int = 31, eos_name: str = "PR", p_max_pa: float = 1.0e8,
                  water_mole_fraction_gas: float | None = None,
                  inhibitor: tuple[str, float] | None = None) -> list[HydratePoint]:
    """Formation curve: points (T, P_formation, structure) from t_min to t_max,
    stopping after the first point above ``p_max_pa`` (the curve is steep, and
    points far above a plot's range only cost time).  Each point starts its
    search from the previous one (warm start).  ``water_mole_fraction_gas``:
    the curve of a gas with that water content (None: water in excess).
    ``inhibitor``: ``(name, mass fraction in the free water)``; points below
    −60 °C are left out."""
    from .inhibitor import check_inhibitor
    inh = check_inhibitor(inhibitor)
    t_low = _lowest_temperature(inh)
    yw = _checked_water_fraction(water_mole_fraction_gas)
    if yw == 0.0:
        return []                             # a gas with no water forms no hydrate
    names, z = _dry_basis(component_names, zs)
    z_r = tuple(round(x, 8) for x in z)
    pts: list[HydratePoint] = []
    guess = None
    for i in range(n):
        T = t_min_c + (t_max_c - t_min_c) * i / max(n - 1, 1)
        if inh is not None and T + 273.15 < t_low:
            continue
        res = _solve_formation_pressure(names, z_r, max(T + 273.15, t_low), eos_name.upper(), guess,
                                        y_water=yw, inhibitor=inh)
        if res is None:
            continue
        guess = res[0]
        pts.append(HydratePoint(T, res[0], res[1]))
        if res[0] > p_max_pa:
            break
    return pts


def hydrate_curve_at_water_content(component_names, zs, t_min_c: float = 0.0, t_max_c: float = 30.0,
                                   n: int = 31, eos_name: str = "PR",
                                   p_max_pa: float = 1.0e8,
                                   inhibitor: tuple[str, float] | None = None) -> list[HydratePoint]:
    """Hydrate curve of a feed that may contain water, with the compositional
    solver's rule (roadmap 2b.1): at a point where the hydrocarbons are all
    vapour (HC flash VF ≥ 0.999) the gas carries the feed's water, y_w = z_w,
    and the point is the hydrate–vapour one at that water content; where any
    hydrocarbon liquid is present the water-saturated point (conservative:
    the condensate would concentrate the water in the gas).  A dense phase
    above the cricondenbar that the flash labels liquid also takes the
    saturated point, so the curve can step back down to the saturated one
    (C1/C2/C3 with 60 ppm water: 116 bar at 5 °C, then 25.5 bar at 10 °C,
    where the hydrate–vapour point would be 173 bar).  Where the gas is
    all vapour and forms no hydrate in the curve's range the point is
    omitted.  No water component: the water-saturated curve."""
    from .compositional_fluid import _hc_phase_compositions
    from .free_water import find_water_index
    names = tuple(component_names)
    w = find_water_index(names)
    total = sum(zs)
    saturated = hydrate_curve(names, zs, t_min_c, t_max_c, n, eos_name, p_max_pa, inhibitor=inhibitor)
    if w is None or total <= 0.0 or zs[w] <= 0.0:
        return saturated
    y_w = float(zs[w]) / total
    hc_names = tuple(c for i, c in enumerate(names) if i != w)
    hc = [float(z) for i, z in enumerate(zs) if i != w]
    s = sum(hc)
    if s <= 0.0:
        return saturated
    hc_zs = tuple(round(z / s, 10) for z in hc)
    wet = {round(p.temperature_c, 9): p for p in hydrate_curve(names, zs, t_min_c, t_max_c, n, eos_name,
                                                               p_max_pa, water_mole_fraction_gas=y_w,
                                                               inhibitor=inhibitor)}

    def all_vapour(pt: HydratePoint) -> bool:
        try:
            return _hc_phase_compositions(hc_names, float(pt.pressure_pa), float(pt.temperature_c), hc_zs,
                                          eos_name)[2] >= 0.999
        except Exception:
            return False                      # unknown: keep the conservative point

    pts = []
    for sat in saturated:
        p = wet.get(round(sat.temperature_c, 9))
        if p is not None and all_vapour(p):
            pts.append(p)
        elif p is None and all_vapour(sat):
            continue                          # dry gas: no hydrate within the curve's pressure range
        else:
            pts.append(sat)
    return pts


_DEPRESSION_GASES = ((("methane",), (1.0,)),                                         # sI
                     (("methane", "ethane", "propane"), (0.90, 0.07, 0.03)))      # sII
_DEPRESSION_P_MIN = 3e6


def inhibitor_depression_k(pressure_pa: float, inhibitor) -> float:
    """Hydrate temperature depression (K) of an inhibitor, for the black-oil
    (gas-gravity chart) check, which has no composition to give the vdW-P
    model: the smaller (conservative) of the depressions of two reference
    gases at the same pressure, methane (sI) and a C1/C2/C3 gas (sII), among
    those that form hydrate there; if neither does (very low pressure), the
    value at 3 MPa.  At 70 bar, 30 % methanol: 16.36 and 14.91 K — the
    gas-dependence this leaves out (CO2 would be 20.9 K: not covered)."""
    from .inhibitor import check_inhibitor
    inh = check_inhibitor(inhibitor)
    if inh is None:
        return 0.0

    def drops_at(P: float) -> list[float]:
        out = []
        for names, zs in _DEPRESSION_GASES:
            pure = hydrate_formation_temperature(names, zs, P)
            if pure is None:
                continue
            inhibited = hydrate_formation_temperature(names, zs, P, inhibitor=inh)
            low = inhibited.temperature_c if inhibited is not None else _T_LOW_INHIBITED - 273.15
            out.append(pure.temperature_c - low)
        return out

    drops = drops_at(float(pressure_pa)) or drops_at(_DEPRESSION_P_MIN)
    return min(drops) if drops else 0.0


# ── Gas-gravity method (Katz chart) for black-oil fluids ──────────────────────
#
# A black-oil fluid knows only its gas gravity, not a composition, so its
# hydrate check uses the classic gas-gravity chart of Katz (1945), reproduced
# in the GPSA Engineering Data Book.  Chart readings (pressure in psia at
# 30–80 °F for gravities 0.6–1.0) from F. Janna, "Correlation for predicting
# hydrate formation", B.Eng. dissertation, Universiti Teknologi PETRONAS
# (2015), Tables 4.1a–4.5a, column "Experiment".  The dissertation calls that
# column "experimental data retrieved from the literature" and builds its own
# correlation by "computerization of the SG method chart", stating that the
# chart points differ from it by less than 5 %; it never says in so many
# words that the column is a reading of the chart.  That is the most likely
# origin (round values at fixed gravities and 5 °F steps), but it is an
# inference.  Cross-check: the Towler-Mokhatab correlation, an independent
# fit of gas-gravity data tabulated in the same dissertation (Tables
# 4.1b–4.5b), agrees within 1.8 °F at 500 psia for all gravities; it gives
# higher temperatures as pressure and gravity rise (2.4 °F at 2000 psia for
# gravity 0.6, 8.5 °F for gravity 1.0), where a log-linear fit cannot follow
# the steepening curve.  Interpolation is linear in ln P and in gravity.  Below 0.6 the chart is
# anchored at pure methane (0.5537) by the van der Waals–Platteeuw curve
# above.  The chart is an engineering estimate: it does not see the propane
# or CO2 content that a composition-based prediction would.
_KATZ_T_F = (30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0)
_KATZ_P_PSIA = {
    0.6: (130, 185, 258, 359, 510, 709, 990, 1400, 2300, 4220, 7800),
    0.7: (85, 123, 175, 249, 358, 510, 729, 1063, 1937, 3539, 6500),
    0.8: (68, 98, 143, 209, 299, 423, 611, 940, 1709, 3080, 5650),
    0.9: (55, 77, 115, 170, 240, 350, 510, 840, 1500, 2700, 5000),
    1.0: (45, 62, 90, 127.13, 190, 299, 424.53, 720, 1280.25, 2400, 4265),
}
_METHANE_GRAVITY = 16.043 / 28.964
_PSI = 6894.757


def _katz_lnP_curve(gas_gravity: float) -> list[float]:
    """ln P (Pa) at the chart temperatures for a gas gravity (interpolated)."""
    grav = sorted(_KATZ_P_PSIA)
    g = min(max(gas_gravity, _METHANE_GRAVITY), grav[-1])
    if g >= grav[0]:
        for g0, g1 in zip(grav, grav[1:]):
            if g0 <= g <= g1:
                w = (g - g0) / (g1 - g0)
                return [(1 - w) * math.log(a * _PSI) + w * math.log(b * _PSI)
                        for a, b in zip(_KATZ_P_PSIA[g0], _KATZ_P_PSIA[g1])]
    # between pure methane (vdW-P) and the 0.6 chart line
    w = (g - _METHANE_GRAVITY) / (grav[0] - _METHANE_GRAVITY)
    out = []
    for t_f, p06 in zip(_KATZ_T_F, _KATZ_P_PSIA[grav[0]]):
        t_c = max((t_f - 32.0) / 1.8, 0.0)
        pm = hydrate_formation_pressure(["methane"], [1.0], t_c)
        ln_m = math.log(pm.pressure_pa) if pm is not None else math.log(p06 * _PSI)
        out.append((1 - w) * ln_m + w * math.log(p06 * _PSI))
    return out


def katz_hydrate_pressure(gas_gravity: float, temperature_c: float) -> float:
    """Hydrate formation pressure (Pa) from the gas-gravity chart."""
    t_f = temperature_c * 1.8 + 32.0
    lnp = _katz_lnP_curve(gas_gravity)
    Ts = _KATZ_T_F
    i = 0 if t_f <= Ts[0] else (len(Ts) - 2 if t_f >= Ts[-1] else
                                 max(k for k in range(len(Ts) - 1) if Ts[k] <= t_f))
    w = (t_f - Ts[i]) / (Ts[i + 1] - Ts[i])
    return math.exp(lnp[i] + w * (lnp[i + 1] - lnp[i]))


def katz_hydrate_temperature(gas_gravity: float, pressure_pa: float) -> HydratePoint | None:
    """Hydrate formation temperature (°C) at ``pressure_pa`` from the chart;
    None below the 0 °C pressure, capped at the chart's 80 °F (26.7 °C)."""
    lnp = _katz_lnP_curve(gas_gravity)
    ln_target = math.log(max(pressure_pa, 1.0))
    Ts = _KATZ_T_F
    p0 = katz_hydrate_pressure(gas_gravity, 0.0)
    if pressure_pa < p0:
        return None
    if ln_target >= lnp[-1]:
        return HydratePoint((Ts[-1] - 32.0) / 1.8, pressure_pa, "gas-gravity chart (cap)")
    for k in range(len(Ts) - 1):
        if lnp[k] <= ln_target <= lnp[k + 1]:
            t_f = Ts[k] + (ln_target - lnp[k]) / (lnp[k + 1] - lnp[k]) * (Ts[k + 1] - Ts[k])
            return HydratePoint(max((t_f - 32.0) / 1.8, 0.0), pressure_pa, "gas-gravity chart")
    return HydratePoint(0.0, pressure_pa, "gas-gravity chart")
