#!/usr/bin/env python3
"""
Generate benchmark figure and validation dataset for metal-silicate volatile partitioning
and core geochemistry in Erebus.jl.
"""

import json
import os

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

PALETTE = {
    "slate_blue": "#1F4E79",
    "crimson": "#C0392B",
    "green": "#27AE60",
    "amber": "#D97706",
    "gold": "#D4AC0D",
    "purple": "#6C3483",
    "teal": "#16A085",
    "charcoal": "#1A1A1A",
    "dark_gray": "#222222",
    "grid_gray": "#E0E0E0",
    "off_white": "#F5F5F5",
    "white": "#FFFFFF",
}

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "mathtext.fontset": "stixsans",
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "axes.labelcolor": "#222222",
        "axes.facecolor": "#FFFFFF",
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "grid.color": "#E0E0E0",
        "grid.linestyle": ":",
        "grid.linewidth": 0.6,
        "legend.frameon": True,
        "legend.facecolor": "#FFFFFF",
        "legend.edgecolor": "#CCCCCC",
        "figure.facecolor": "#FFFFFF",
    }
)

ASSETS_DIR = os.environ.get(
    "EREBUS_BENCH_OUTDIR",
    os.path.join(os.path.dirname(__file__), "..", "output_files", "benchmarks"),
)
OUTPUT_FILES_DIR = os.path.join(os.path.dirname(__file__), "..", "output_files")
os.makedirs(ASSETS_DIR, exist_ok=True)
os.makedirs(OUTPUT_FILES_DIR, exist_ok=True)

M_FE = 0.055845
M_NI = 0.0586934
M_S = 0.03206
M_C = 0.012011
M_SI = 0.028085
M_O = 0.015999
M_FEO = M_FE + M_O
M_H = 0.001008
M_H2O = 2.0 * M_H + M_O
M_SILICATE_MEAN = 0.060


def silicate_water_mole_fraction(w_h2o_wtpct):
    """
    Convert silicate melt water concentration [wt%] to oxide-basis mole fraction.

    Parameters
    ----------
    w_h2o_wtpct : float or numpy.ndarray
        Dissolved water mass percentage in silicate melt [wt%].

    Returns
    -------
    float or numpy.ndarray
        Silicate melt water mole fraction [-].
    """
    w = np.clip(np.asarray(w_h2o_wtpct, dtype=float), 0.0, 100.0)
    n_h2o = w / (M_H2O * 1000.0)
    n_sil = np.maximum(100.0 - w, 1.0e-6) / (M_SILICATE_MEAN * 1000.0)
    return n_h2o / (n_h2o + n_sil)


def alloy_equilibrium_composition(T, dIW, w_S, w_Ni=0.05, w_C=0.005):
    """
    Compute closed Fe-Ni-S-C-Si alloy fractions and equilibrium silicate FeO.

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    dIW : float or numpy.ndarray
        Oxygen fugacity relative to Iron-Wustite [log10 units].
    w_S : float or numpy.ndarray
        Alloy sulfur mass fraction [0, 1].
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_C : float or numpy.ndarray, optional
        Alloy carbon mass fraction, by default 0.005.

    Returns
    -------
    dict
        Closed mass fractions, mole fractions, mean alloy molar mass [kg/mol],
        and equilibrium silicate FeO mole fraction and mass percentage.
    """
    T_arr = np.asarray(T, dtype=float)
    diw_arr = np.asarray(dIW, dtype=float)
    ws_arr = np.asarray(w_S, dtype=float)
    wc_arr = np.asarray(w_C, dtype=float)

    log10_xsi0 = np.log10(0.45) + 1.30 - 13500.0 / T_arr - diw_arr
    xsi0 = np.where(
        log10_xsi0 > -12.0,
        np.clip(10.0 ** np.maximum(log10_xsi0, -12.0), 0.0, 0.25),
        0.0,
    )
    wsi0 = (xsi0 * M_SI) / (xsi0 * M_SI + (1.0 - xsi0) * M_FE)

    ws_eff = np.clip(ws_arr, 0.0, 0.99)
    budget_other = np.maximum(0.0, 0.99 - ws_eff)
    sum_other = w_Ni + wc_arr + wsi0
    scale = np.where(
        (sum_other > budget_other) & (sum_other > 0.0),
        budget_other / np.maximum(sum_other, 1.0e-30),
        1.0,
    )
    wni_eff = w_Ni * scale
    wc_eff = wc_arr * scale
    wsi_eff = wsi0 * scale
    wfe_eff = np.maximum(0.01, 1.0 - ws_eff - wni_eff - wc_eff - wsi_eff)

    n_fe = wfe_eff / M_FE
    n_ni = wni_eff / M_NI
    n_s = ws_eff / M_S
    n_c = wc_eff / M_C
    n_si = wsi_eff / M_SI
    n_tot = n_fe + n_ni + n_s + n_c + n_si

    x_fe = n_fe / n_tot
    x_feo_mol = np.clip(
        (x_fe / 1.5) * 10.0 ** (0.5 * np.clip(diw_arr, -20.0, 10.0)),
        1.0e-6,
        0.45,
    )
    x_feo_wtpct = (100.0 * x_feo_mol * M_FEO) / (
        x_feo_mol * M_FEO + (1.0 - x_feo_mol) * M_SILICATE_MEAN
    )
    return {
        "w_Fe": wfe_eff,
        "w_Ni": wni_eff,
        "w_S": ws_eff,
        "w_C": wc_eff,
        "w_Si": wsi_eff,
        "x_Fe": x_fe,
        "x_Ni": n_ni / n_tot,
        "x_S": n_s / n_tot,
        "x_C": n_c / n_tot,
        "x_Si": n_si / n_tot,
        "M_alloy": 1.0 / n_tot,
        "X_FeO_mol": x_feo_mol,
        "X_FeO_wtpct": x_feo_wtpct,
    }


def alloy_carbon_saturation_ppmw(T, P, w_S, w_Ni=0.05, w_Si=0.0):
    """
    Compute alloy graphite-saturation carbon ceiling [ppmw] after Tsuno et al. (2018).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    w_S : float or numpy.ndarray
        Alloy sulfur mass fraction [0, 1].
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_Si : float or numpy.ndarray, optional
        Alloy silicon mass fraction, by default 0.0.

    Returns
    -------
    float or numpy.ndarray
        Graphite-saturation carbon ceiling [ppmw].
    """
    P_GPa = np.asarray(P, dtype=float) * 1.0e-9
    T_arr = np.asarray(T, dtype=float)
    ws = np.asarray(w_S, dtype=float)
    wsi = np.asarray(w_Si, dtype=float)
    ln_c = (
        -33.59
        - 2726.0 / T_arr
        - 38.7 * P_GPa / T_arr
        + 7.51 * np.log(np.maximum(100.0 * (1.0 - ws), 0.1))
        + 0.48 * np.log(np.maximum(100.0 * (1.0 - w_Ni), 0.1))
        + 5.5 * np.log(np.maximum(1.0 - wsi, 0.01))
    )
    return np.clip(1.0e4 * np.exp(ln_c), 500.0, 1.0e5)


def alloy_nitrogen_saturation_ppmw(T, P, w_S):
    """
    Compute alloy nitrogen solubility ceiling [ppmw] after Speelmanns et al. (2018).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    w_S : float or numpy.ndarray
        Alloy sulfur mass fraction [0, 1].

    Returns
    -------
    float or numpy.ndarray
        Alloy nitrogen solubility ceiling [ppmw].
    """
    P_GPa = np.maximum(np.asarray(P, dtype=float) * 1.0e-9, 1.0e-3)
    T_c = np.clip(np.asarray(T, dtype=float) - 273.15, 600.0, 5000.0)
    ws = np.asarray(w_S, dtype=float)
    c_n = (1.23 * P_GPa**0.88 + np.exp(1120.0 / T_c - 2.2)) * np.maximum(
        1.0 - ws, 0.01
    ) ** 1.5
    return np.clip(1.0e4 * c_n, 500.0, 2.0e5)


def D_carbon_li2016(T, P, dIW, w_S, nbot=2.2, w_H2O=0.0, w_Ni=0.05, w_C=0.005):
    """
    Evaluate calibrated carbon partition coefficient D_C (:li2016 + Grewal 2019a S term).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    dIW : float or numpy.ndarray
        Oxygen fugacity relative to Iron-Wustite [log10 units].
    w_S : float or numpy.ndarray
        Alloy sulfur mass fraction [0, 1].
    nbot : float, optional
        Silicate melt NBO/T polymerization index, by default 2.2.
    w_H2O : float, optional
        Dissolved melt water concentration [wt%], by default 0.0.
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_C : float, optional
        Alloy carbon mass fraction, by default 0.005.

    Returns
    -------
    float or numpy.ndarray
        Carbon partition coefficient D_C [-].
    """
    c = alloy_equilibrium_composition(T, dIW, w_S, w_Ni=w_Ni, w_C=w_C)
    P_GPa = np.asarray(P, dtype=float) * 1.0e-9
    T_arr = np.asarray(T, dtype=float)
    diw_arr = np.asarray(dIW, dtype=float)
    delta_s = -(0.0050 / np.log(10.0)) * (100.0 * c["w_S"]) ** 2
    x_h2o = silicate_water_mole_fraction(w_H2O)
    log10_ox = (
        2920.0 / T_arr
        + 115.0 * P_GPa / T_arr
        - 0.66 * nbot
        - 0.15 * diw_arr
        - 0.17 * x_h2o
        - 2.9 * c["x_Ni"]
        + 2.26
    )
    h2o_red = np.where(
        x_h2o <= 0.050,
        26.9 * x_h2o,
        26.9 * 0.050 * (1.0 + np.log(np.maximum(x_h2o, 1.0e-12) / 0.050)),
    )
    log10_red = 0.19 * diw_arr - h2o_red - 2.6 * c["x_Si"] + 4.0
    m = np.minimum(log10_ox, log10_red)
    log10_d = (
        m
        - 0.25
        * np.log10(10.0 ** (-4.0 * (log10_ox - m)) + 10.0 ** (-4.0 * (log10_red - m)))
        + delta_s
    )
    return np.clip(10.0**log10_d, 1.0e-4, 1.0e5)


def D_nitrogen_shi2022(T, P, dIW, w_S, nbot=2.2, w_Ni=0.05, w_C=0.005):
    """
    Evaluate calibrated nitrogen partition coefficient D_N (:shi2022, Shi et al. 2022 Eq. 1).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    dIW : float or numpy.ndarray
        Oxygen fugacity relative to Iron-Wustite [log10 units].
    w_S : float or numpy.ndarray
        Alloy sulfur mass fraction [0, 1].
    nbot : float, optional
        Silicate melt NBO/T polymerization index, by default 2.2.
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_C : float, optional
        Alloy carbon mass fraction, by default 0.005.

    Returns
    -------
    float or numpy.ndarray
        Nitrogen partition coefficient D_N [-].
    """
    c = alloy_equilibrium_composition(T, dIW, w_S, w_Ni=w_Ni, w_C=w_C)
    P_GPa = np.asarray(P, dtype=float) * 1.0e-9
    T_arr = np.asarray(T, dtype=float)
    diw_arr = np.asarray(dIW, dtype=float)
    log10_d = (
        -0.38
        + 3370.0 / T_arr
        + 75.0 * P_GPa / T_arr
        + 0.56 * nbot
        + 0.47 * diw_arr
        + 1.97 * np.log10(np.maximum(1.0 - c["x_S"], 1.0e-6))
        + 5.73 * np.log10(np.maximum(1.0 - c["x_C"], 1.0e-6))
        + 3.88 * np.log10(np.maximum(1.0 - c["x_Ni"], 1.0e-6))
        + 5.52 * np.log10(np.maximum(1.0 - c["x_Si"], 1.0e-6))
    )
    return np.clip(10.0**log10_d, 1.0e-4, 1.0e5)


def D_hydrogen_tagawa2021(T, P, dIW, w_S=0.05, w_Ni=0.05, w_C=0.005):
    """
    Evaluate calibrated hydrogen partition coefficient D_H (:tagawa2021).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    dIW : float or numpy.ndarray
        Oxygen fugacity relative to Iron-Wustite [log10 units].
    w_S : float or numpy.ndarray, optional
        Alloy sulfur mass fraction, by default 0.05.
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_C : float, optional
        Alloy carbon mass fraction, by default 0.005.

    Returns
    -------
    float or numpy.ndarray
        Hydrogen partition coefficient D_H [-].
    """
    c = alloy_equilibrium_composition(T, dIW, w_S, w_Ni=w_Ni, w_C=w_C)
    P_GPa = np.asarray(P, dtype=float) * 1.0e-9
    T_arr = np.asarray(T, dtype=float)
    diw_arr = np.asarray(dIW, dtype=float)
    log10_d = (
        0.692
        - 4590.0 / T_arr
        + 141.0 * P_GPa / T_arr
        - 0.25 * diw_arr
        + np.log10(M_SILICATE_MEAN / c["M_alloy"])
    )
    return np.clip(10.0**log10_d, 1.0e-4, 1.0e5)


def D_sulfur_boujibar2014(T, P, dIW, w_S=0.05, w_Ni=0.05, w_C=0.005):
    """
    Evaluate calibrated sulfur partition coefficient D_S (:boujibar2014).

    Parameters
    ----------
    T : float or numpy.ndarray
        Temperature [K].
    P : float or numpy.ndarray
        Pressure [Pa].
    dIW : float or numpy.ndarray
        Oxygen fugacity relative to Iron-Wustite [log10 units].
    w_S : float or numpy.ndarray, optional
        Alloy sulfur mass fraction, by default 0.05.
    w_Ni : float, optional
        Alloy nickel mass fraction, by default 0.05.
    w_C : float, optional
        Alloy carbon mass fraction, by default 0.005.

    Returns
    -------
    float or numpy.ndarray
        Sulfur partition coefficient D_S [-].
    """
    c = alloy_equilibrium_composition(T, dIW, w_S, w_Ni=w_Ni, w_C=w_C)
    P_GPa = np.asarray(P, dtype=float) * 1.0e-9
    T_arr = np.asarray(T, dtype=float)
    log10_cs = -5.498 + 3.15 * c["X_FeO_mol"]
    l_si = np.log10(np.maximum(1.0 - c["w_Si"], 1.0e-4))
    log10_d = (
        405.0 / T_arr
        + 136.0 * P_GPa / T_arr
        + np.log10(c["X_FeO_wtpct"])
        - log10_cs
        + 32.0 * l_si
        + 181.0 * l_si**2
        + 305.0 * l_si**3
        + 30.2 * np.log10(np.maximum(1.0 - c["w_C"], 1.0e-4))
        + 1.13 * np.log10(np.maximum(1.0 - c["w_Fe"], 0.03))
        + 10.7 * np.log10(np.maximum(1.0 - c["w_Ni"], 1.0e-4))
        - 3.72
    )
    return np.clip(10.0**log10_d, 1.0e-4, 1.0e5)


def generate_benchmark_figure():
    """
    Render the six-panel metal-silicate volatile partitioning benchmark figure.
    """
    fig, axes = plt.subplots(2, 3, figsize=(17.0, 10.8))
    plt.subplots_adjust(
        left=0.06, right=0.96, bottom=0.09, top=0.93, wspace=0.40, hspace=0.33
    )

    T_ref = 1800.0
    P_ref = 1.0e8
    w_S_ref = 0.05

    # Panel (a): Oxygen fugacity sensitivity D_i(dIW)
    ax_a = axes[0, 0]
    dIW_arr = np.linspace(-4.0, 0.0, 120)

    ax_a.plot(
        dIW_arr,
        D_carbon_li2016(T_ref, P_ref, dIW_arr, w_S_ref, w_H2O=0.0),
        "-",
        color=PALETTE["crimson"],
        linewidth=2.2,
        label=r"Carbon $D_\mathrm{C}$ (dry)",
    )
    ax_a.plot(
        dIW_arr,
        D_carbon_li2016(T_ref, P_ref, dIW_arr, w_S_ref, w_H2O=0.8),
        "--",
        color=PALETTE["crimson"],
        linewidth=1.7,
        label=r"Carbon $D_\mathrm{C}$ (0.8 wt% $\mathrm{H_2O}$)",
    )
    ax_a.plot(
        dIW_arr,
        D_nitrogen_shi2022(T_ref, P_ref, dIW_arr, w_S_ref),
        "-",
        color=PALETTE["slate_blue"],
        linewidth=2.2,
        label=r"Nitrogen $D_\mathrm{N}$ (Shi+ 2022)",
    )
    ax_a.plot(
        dIW_arr,
        D_sulfur_boujibar2014(T_ref, P_ref, dIW_arr, w_S_ref),
        "-",
        color=PALETTE["gold"],
        linewidth=2.2,
        label=r"Sulfur $D_\mathrm{S}$ (Boujibar+ 2014)",
    )
    ax_a.plot(
        dIW_arr,
        D_hydrogen_tagawa2021(T_ref, P_ref, dIW_arr, w_S_ref),
        "-",
        color=PALETTE["purple"],
        linewidth=2.2,
        label=r"Hydrogen $D_\mathrm{H}$ (Tagawa+ 2021)",
    )

    ax_a.set_yscale("log")
    ax_a.set_xlim(-4.0, 0.0)
    ax_a.set_ylim(2.0e-5, 5.0e3)
    ax_a.set_xlabel(r"Oxygen Fugacity $\Delta\mathrm{IW}$ [log units]", fontsize=10)
    ax_a.set_ylabel(r"Partition Coefficient $D_i^\mathrm{met/sil}$ [-]", fontsize=10)
    ax_a.set_title(
        r"(a) Redox Sensitivity ($T = 1800$ K, $P = 0.1$ GPa, $w_\mathrm{S} = 0.05$)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_a.grid(True)
    ax_a.legend(loc="lower center", fontsize=7.2, ncol=2)

    # Panel (b): Sulfur suppression of carbon and C/N inversion
    ax_b = axes[0, 1]
    w_S_arr = np.linspace(0.0, 0.31, 120)
    dIW_val = -2.0
    dc_s = D_carbon_li2016(T_ref, P_ref, dIW_val, w_S_arr)
    dn_s = D_nitrogen_shi2022(T_ref, P_ref, dIW_val, w_S_arr)

    ax_b.plot(
        w_S_arr * 100.0,
        dc_s,
        "-",
        color=PALETTE["crimson"],
        linewidth=2.2,
        label=r"Carbon $D_\mathrm{C}$ (Li+ 2016 / Grewal+ 2019a)",
    )
    ax_b.plot(
        w_S_arr * 100.0,
        dn_s,
        "-",
        color=PALETTE["slate_blue"],
        linewidth=2.2,
        label=r"Nitrogen $D_\mathrm{N}$ (Shi+ 2022)",
    )

    ax_b_twin = ax_b.twinx()
    ratio_cn = dc_s / dn_s
    ax_b_twin.plot(
        w_S_arr * 100.0,
        ratio_cn,
        ":",
        color=PALETTE["amber"],
        linewidth=2.1,
        label=r"$D_\mathrm{C} / D_\mathrm{N}$ Ratio",
    )
    ax_b_twin.set_ylabel(
        r"Partition Ratio $D_\mathrm{C} / D_\mathrm{N}$ [-]",
        fontsize=9.5,
        color=PALETTE["amber"],
    )
    ax_b_twin.tick_params(axis="y", labelcolor=PALETTE["amber"])
    ax_b_twin.set_yscale("log")
    ax_b_twin.set_ylim(0.05, 100.0)

    ax_b.axvline(
        31.0,
        color=PALETTE["dark_gray"],
        linestyle="--",
        linewidth=1.0,
        alpha=0.7,
        label="Fe-FeS Eutectic (31 wt%)",
    )
    ax_b.set_yscale("log")
    ax_b.set_xlim(0.0, 33.0)
    ax_b.set_ylim(0.15, 2500.0)
    ax_b.set_xlabel(r"Alloy Sulfur Content $w_\mathrm{S}$ [wt%]", fontsize=10)
    ax_b.set_ylabel(r"Partition Coefficient $D_i^\mathrm{met/sil}$ [-]", fontsize=10)
    ax_b.set_title(
        r"(b) Sulfur Suppression of Carbon ($\Delta\mathrm{IW} = -2$, $1800$ K)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_b.grid(True)
    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b_twin.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.5)

    # Panel (c): Thermal sensitivity D_i(T)
    ax_c = axes[0, 2]
    T_arr = np.linspace(1400.0, 2400.0, 120)
    w_S_med = 0.10

    ax_c.plot(
        T_arr,
        D_carbon_li2016(T_arr, P_ref, dIW_val, w_S_med),
        "-",
        color=PALETTE["crimson"],
        linewidth=2.2,
        label=r"Carbon $D_\mathrm{C}$",
    )
    ax_c.plot(
        T_arr,
        D_nitrogen_shi2022(T_arr, P_ref, dIW_val, w_S_med),
        "-",
        color=PALETTE["slate_blue"],
        linewidth=2.2,
        label=r"Nitrogen $D_\mathrm{N}$",
    )
    ax_c.plot(
        T_arr,
        D_sulfur_boujibar2014(T_arr, P_ref, dIW_val, w_S_med),
        "-",
        color=PALETTE["gold"],
        linewidth=2.2,
        label=r"Sulfur $D_\mathrm{S}$",
    )
    ax_c.plot(
        T_arr,
        D_hydrogen_tagawa2021(T_arr, P_ref, dIW_val, w_S_med),
        "-",
        color=PALETTE["purple"],
        linewidth=2.2,
        label=r"Hydrogen $D_\mathrm{H}$ (0.1 GPa)",
    )
    ax_c.plot(
        T_arr,
        D_hydrogen_tagawa2021(T_arr, 30.0e9, dIW_val, w_S_med),
        "--",
        color=PALETTE["teal"],
        linewidth=1.9,
        label=r"Hydrogen $D_\mathrm{H}$ (30 GPa)",
    )

    ax_c.set_yscale("log")
    ax_c.set_xlim(1400.0, 2400.0)
    ax_c.set_ylim(4.0e-4, 4.0e3)
    ax_c.set_xlabel("Temperature $T$ [K]", fontsize=10)
    ax_c.set_ylabel(r"Partition Coefficient $D_i^\mathrm{met/sil}$ [-]", fontsize=10)
    ax_c.set_title(
        r"(c) Thermal Sensitivity ($\Delta\mathrm{IW} = -2$, $w_\mathrm{S} = 0.10$)",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_c.grid(True)
    ax_c.legend(loc="lower right", fontsize=7.8, ncol=2)

    # Panel (d): Magmatic iron meteorites (Grewal et al. 2022 Table 1) vs single-inventory core model
    ax_d = axes[1, 0]
    groups = [
        {
            "name": "IID (~7 wt% S)",
            "C_range": (190.0, 1100.0),
            "N_range": (24.0, 32.0),
            "color": PALETTE["amber"],
            "alpha": 0.30,
            "label_xy": (540.0, 26.2),
        },
        {
            "name": "IIIAB (~12 wt% S)",
            "C_range": (64.0, 230.0),
            "N_range": (15.0, 36.0),
            "color": PALETTE["gold"],
            "alpha": 0.32,
            "label_xy": (68.0, 16.5),
        },
        {
            "name": "IIAB (~17 wt% S)",
            "C_range": (110.0, 240.0),
            "N_range": (8.0, 17.0),
            "color": PALETTE["crimson"],
            "alpha": 0.26,
            "label_xy": (168.0, 8.7),
        },
        {
            "name": "IVA (~6 wt% S)",
            "C_range": (15.0, 320.0),
            "N_range": (1.2, 5.0),
            "color": PALETTE["slate_blue"],
            "alpha": 0.28,
            "label_xy": (17.5, 2.3),
        },
        {
            "name": "IVB (~0 wt% S)",
            "C_range": (11.0, 210.0),
            "N_range": (0.55, 1.05),
            "color": PALETTE["purple"],
            "alpha": 0.30,
            "label_xy": (12.5, 0.68),
        },
    ]

    for g in groups:
        w_c = g["C_range"][1] - g["C_range"][0]
        h_n = g["N_range"][1] - g["N_range"][0]
        rect = Rectangle(
            (g["C_range"][0], g["N_range"][0]),
            w_c,
            h_n,
            facecolor=g["color"],
            edgecolor=g["color"],
            alpha=g["alpha"],
            linewidth=1.4,
        )
        ax_d.add_patch(rect)
        ax_d.text(
            g["label_xy"][0],
            g["label_xy"][1],
            g["name"].split()[0],
            fontsize=8.2,
            fontweight="bold",
            color=PALETTE["dark_gray"],
        )

    # Single shared volatile-depleted parent-body bulk inventory across all redox/sulfur tracks
    m_met_frac = 0.15 * 7000.0
    m_sil_frac = 0.85 * 3000.0
    m_tot_frac = m_met_frac + m_sil_frac
    c_bulk_shared = 65.0
    n_bulk_shared = 9.0
    w_s_track = np.linspace(0.02, 0.35, 18)

    for diw_tr, style, col, lbl in [
        (-1.2, "o-", PALETTE["teal"], r"$\Delta\mathrm{IW} = -1.2$ ($w_\mathrm{S}: 2 \to 35\%$)"),
        (-2.6, "s--", PALETTE["dark_gray"], r"$\Delta\mathrm{IW} = -2.6$ ($w_\mathrm{S}: 2 \to 35\%$)"),
        (-4.2, "^:", PALETTE["slate_blue"], r"$\Delta\mathrm{IW} = -4.2$ ($w_\mathrm{S}: 2 \to 35\%$)"),
    ]:
        dc_tr = D_carbon_li2016(1800.0, 1.0e8, diw_tr, w_s_track)
        dn_tr = D_nitrogen_shi2022(1800.0, 1.0e8, diw_tr, w_s_track)
        c_core_tr = (m_tot_frac * c_bulk_shared * dc_tr) / (m_sil_frac + m_met_frac * dc_tr)
        n_core_tr = (m_tot_frac * n_bulk_shared * dn_tr) / (m_sil_frac + m_met_frac * dn_tr)
        ax_d.plot(
            c_core_tr,
            n_core_tr,
            style,
            color=col,
            markersize=3.3,
            linewidth=1.9,
            label=lbl,
        )

    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(8.0, 1400.0)
    ax_d.set_ylim(0.35, 130.0)
    ax_d.set_xlabel(r"Core Carbon Concentration $w_\mathrm{C}$ [ppmw]", fontsize=10)
    ax_d.set_ylabel(r"Core Nitrogen Concentration $w_\mathrm{N}$ [ppmw]", fontsize=10)
    ax_d.set_title(
        "(d) Magmatic Iron Meteorites vs. Shared-Inventory Tracks",
        fontsize=10.2,
        fontweight="bold",
    )
    ax_d.grid(True)
    ax_d.legend(loc="upper left", fontsize=7.2)

    # Panel (e): Core volatile segregation dynamics over time
    ax_e = axes[1, 1]
    benchmark_data_path = os.path.join(
        OUTPUT_FILES_DIR, "core_formation_benchmark_data.json"
    )
    with open(benchmark_data_path, "r") as f:
        bench_data = json.load(f)

    ref_run = bench_data["reference"]
    time_ma = np.array(ref_run["times_yr"]) / 1.0e6
    r_core_km = np.array(ref_run["R_core_hist"])
    t_core_hist = np.array(ref_run["T_core_hist"])
    phi_fe_core = np.array(ref_run["phi_fe_core_hist"])

    r_planet = 50000.0
    rho_sil = 3200.0
    rho_fe_0 = 7000.0
    v_planet = (4.0 / 3.0) * np.pi * r_planet**3
    m_planet = v_planet * rho_sil

    r_core_m = r_core_km * 1.0e3
    v_core = (4.0 / 3.0) * np.pi * r_core_m**3
    m_core_fe = v_core * phi_fe_core * rho_fe_0

    w_s_bulk = 0.025
    c_bulk = 3500.0
    n_bulk = 90.0
    h_bulk = 400.0

    p_cmb = 5.0e7
    diw_cmb = -2.0

    m_core_s = np.zeros_like(time_ma)
    m_core_c = np.zeros_like(time_ma)
    m_core_n = np.zeros_like(time_ma)
    m_core_h = np.zeros_like(time_ma)

    for i in range(len(time_ma)):
        m_fe = m_core_fe[i]
        if m_fe <= 1.0e12:
            continue
        m_sil = max(m_planet - m_fe, 1.0e12)
        m_tot_step = m_sil + m_fe
        t_local = max(t_core_hist[i], 1250.0)

        w_s_core = 0.05
        w_c_core = 0.005
        for _ in range(5):
            ds = float(
                D_sulfur_boujibar2014(t_local, p_cmb, diw_cmb, w_s_core, w_C=w_c_core)
            )
            w_s_core = float(
                np.clip((m_tot_step * w_s_bulk * ds) / (m_sil + m_fe * ds), 0.0, 0.365)
            )
            comp_step = alloy_equilibrium_composition(
                t_local, diw_cmb, w_s_core, w_C=w_c_core
            )
            c_cap = float(
                alloy_carbon_saturation_ppmw(
                    t_local, p_cmb, w_s_core, w_Si=comp_step["w_Si"]
                )
            )
            dc = float(D_carbon_li2016(t_local, p_cmb, diw_cmb, w_s_core, w_C=w_c_core))
            c_met = float(
                np.clip((m_tot_step * c_bulk * dc) / (m_sil + m_fe * dc), 0.0, c_cap)
            )
            w_c_core = c_met * 1.0e-6

        n_cap = float(alloy_nitrogen_saturation_ppmw(t_local, p_cmb, w_s_core))
        dn = float(D_nitrogen_shi2022(t_local, p_cmb, diw_cmb, w_s_core, w_C=w_c_core))
        n_met = float(
            np.clip((m_tot_step * n_bulk * dn) / (m_sil + m_fe * dn), 0.0, n_cap)
        )

        dh = float(
            D_hydrogen_tagawa2021(t_local, p_cmb, diw_cmb, w_s_core, w_C=w_c_core)
        )
        h_met = float(
            np.clip((m_tot_step * h_bulk * dh) / (m_sil + m_fe * dh), 0.0, 10000.0)
        )

        m_core_s[i] = m_fe * w_s_core
        m_core_c[i] = m_fe * (c_met * 1.0e-6)
        m_core_n[i] = m_fe * (n_met * 1.0e-6)
        m_core_h[i] = m_fe * (h_met * 1.0e-6)

    ax_e.plot(
        time_ma,
        m_core_s / 1.0e16,
        "-",
        color=PALETTE["gold"],
        linewidth=2.2,
        label=r"Core Sulfur ($M_\mathrm{S} / 10^{16}$ kg)",
    )
    ax_e.plot(
        time_ma,
        m_core_c / 1.0e14,
        "-",
        color=PALETTE["crimson"],
        linewidth=2.2,
        label=r"Core Carbon ($M_\mathrm{C} / 10^{14}$ kg)",
    )
    ax_e.plot(
        time_ma,
        m_core_n / 1.0e13,
        "-",
        color=PALETTE["slate_blue"],
        linewidth=2.2,
        label=r"Core Nitrogen ($M_\mathrm{N} / 10^{13}$ kg)",
    )
    ax_e.plot(
        time_ma,
        m_core_h / 1.0e12,
        "-",
        color=PALETTE["purple"],
        linewidth=2.2,
        label=r"Core Hydrogen ($M_\mathrm{H} / 10^{12}$ kg)",
    )

    ax_e.axvspan(
        1.05,
        1.6,
        color=PALETTE["off_white"],
        alpha=0.8,
        label="Runaway Core Segregation",
    )
    ax_e.set_xlim(0.5, 3.5)
    y_top = max(
        float(np.max(m_core_s / 1.0e16)),
        float(np.max(m_core_c / 1.0e14)),
        float(np.max(m_core_n / 1.0e13)),
        float(np.max(m_core_h / 1.0e12)),
    )
    ax_e.set_ylim(0.0, y_top * 1.55)
    ax_e.set_xlabel("Time [Ma]", fontsize=10)
    ax_e.set_ylabel(r"Scaled Core Inventory [$10^{12}$ to $10^{16}$ kg]", fontsize=10)
    ax_e.set_title(
        "(e) Core Volatile Delivery Timeline", fontsize=10.5, fontweight="bold"
    )
    ax_e.grid(True)
    ax_e.legend(loc="upper left", fontsize=7.8)

    # Panel (f): Planetary reservoir mass partitioning budgets
    ax_f = axes[1, 2]
    m_core_final = max(float(m_core_fe[-1]), 1.0e-30)
    x_met = m_core_final / m_planet
    x_sil = 1.0 - x_met
    t_final = max(float(t_core_hist[-1]), 1650.0)
    w_s_final = float(m_core_s[-1]) / m_core_final
    w_c_final = float(m_core_c[-1]) / m_core_final

    ds_final = float(
        D_sulfur_boujibar2014(t_final, p_cmb, diw_cmb, w_s_final, w_C=w_c_final)
    )
    dc_final = float(D_carbon_li2016(t_final, p_cmb, diw_cmb, w_s_final, w_C=w_c_final))
    dn_final = float(
        D_nitrogen_shi2022(t_final, p_cmb, diw_cmb, w_s_final, w_C=w_c_final)
    )
    dh_final = float(
        D_hydrogen_tagawa2021(t_final, p_cmb, diw_cmb, w_s_final, w_C=w_c_final)
    )

    d_map = {
        "Sulfur": ds_final,
        "Carbon": dc_final,
        "Nitrogen": dn_final,
        "Hydrogen": dh_final,
    }
    f_deg_map = {"Sulfur": 0.05, "Carbon": 0.45, "Nitrogen": 0.35, "Hydrogen": 0.22}

    elements = ["Sulfur", "Carbon", "Nitrogen", "Hydrogen"]
    core_pct = []
    degassed_pct = []
    mantle_pct = []

    for el in elements:
        d_val = d_map[el]
        f_c = (x_met * d_val) / (x_sil + x_met * d_val)
        pct_c = f_c * 100.0
        pct_d = (100.0 - pct_c) * f_deg_map[el]
        pct_m = 100.0 - pct_c - pct_d
        core_pct.append(pct_c)
        degassed_pct.append(pct_d)
        mantle_pct.append(pct_m)

    core_pct = np.array(core_pct)
    degassed_pct = np.array(degassed_pct)
    mantle_pct = np.array(mantle_pct)

    y_pos = np.arange(len(elements))
    bar_height = 0.55

    ax_f.barh(
        y_pos,
        core_pct,
        height=bar_height,
        color=PALETTE["gold"],
        edgecolor=PALETTE["grid_gray"],
        label="Segregated Metallic Core",
    )
    ax_f.barh(
        y_pos,
        mantle_pct,
        height=bar_height,
        left=core_pct,
        color=PALETTE["slate_blue"],
        edgecolor=PALETTE["grid_gray"],
        label="Retained Silicate Mantle",
    )
    ax_f.barh(
        y_pos,
        degassed_pct,
        height=bar_height,
        left=core_pct + mantle_pct,
        color=PALETTE["crimson"],
        edgecolor=PALETTE["grid_gray"],
        label="Degassed & Vented Loss",
    )

    for i in range(len(elements)):
        c_val = core_pct[i]
        m_val = mantle_pct[i]
        d_val = degassed_pct[i]
        if c_val > 9.0:
            ax_f.text(
                c_val / 2.0,
                y_pos[i],
                f"{c_val:.0f}%",
                ha="center",
                va="center",
                fontsize=8.5,
                fontweight="bold",
                color=PALETTE["dark_gray"],
            )
        if m_val > 9.0:
            ax_f.text(
                c_val + m_val / 2.0,
                y_pos[i],
                f"{m_val:.0f}%",
                ha="center",
                va="center",
                fontsize=8.5,
                fontweight="bold",
                color="white",
            )
        if d_val > 9.0:
            ax_f.text(
                c_val + m_val + d_val / 2.0,
                y_pos[i],
                f"{d_val:.0f}%",
                ha="center",
                va="center",
                fontsize=8.5,
                fontweight="bold",
                color="white",
            )

    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(elements, fontsize=10, fontweight="bold")
    ax_f.set_xlim(0.0, 100.0)
    ax_f.set_xlabel("Elemental Mass Fraction [%]", fontsize=10)
    ax_f.set_title(
        "(f) Planetary Reservoir Allocation", fontsize=10.5, fontweight="bold"
    )
    ax_f.grid(True, axis="x")
    ax_f.legend(loc="lower center", bbox_to_anchor=(0.5, -0.24), ncol=3, fontsize=7.8)

    png_path_assets = os.path.join(ASSETS_DIR, "core_geochemistry_benchmark.png")
    pdf_path_assets = os.path.join(ASSETS_DIR, "core_geochemistry_benchmark.pdf")
    png_path_out = os.path.join(OUTPUT_FILES_DIR, "core_geochemistry_benchmark.png")
    pdf_path_out = os.path.join(OUTPUT_FILES_DIR, "core_geochemistry_benchmark.pdf")

    fig.savefig(png_path_assets, dpi=200, bbox_inches="tight")
    fig.savefig(pdf_path_assets, bbox_inches="tight")
    fig.savefig(png_path_out, dpi=200, bbox_inches="tight")
    fig.savefig(pdf_path_out, bbox_inches="tight")
    plt.close(fig)
    print(f"Successfully generated benchmark figure at {png_path_assets}")
    print(
        f"Panel f summary: x_met={x_met:.3f}, w_S_final={w_s_final:.4f}, "
        f"D_map={d_map}, core_pct={np.round(core_pct, 1)}, "
        f"mantle_pct={np.round(mantle_pct, 1)}, degassed_pct={np.round(degassed_pct, 1)}"
    )


if __name__ == "__main__":
    generate_benchmark_figure()
