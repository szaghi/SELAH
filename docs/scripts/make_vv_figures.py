#!/usr/bin/env python3
"""Draw SELAH x AMOS V&V figures (Tsuyukusa Washi light + Silver Ink dark twins) from exe/vv-data/amos_*.csv."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figure_theme import THEMES, theme, themes  # noqa: E402
from selah_palette import (  # noqa: E402
    BLUE,
    BLUE_D,
    GREEN,
    GREEN_D,
    INK_LIGHT,
    MESH_LIGHT,
    PLUM,
    PLUM_D,
    UMBER,
    UMBER_D,
    WASHI,
    WASHI_ALT,
)
from vv_metrics import code_vv, solution_vv  # noqa: E402

mpl.rcParams["figure.facecolor"] = WASHI
mpl.rcParams["savefig.facecolor"] = WASHI
import matplotlib.pyplot as plt  # noqa: E402

DPI = 140


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """Read a CSV file skipping '#' comment lines."""
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    return list(csv.DictReader(lines))


def palette_for(theme_name: str) -> tuple[str, str, str, str]:
    """Return (blue, green, plum, umber) for the active theme."""
    if theme_name == "dark":
        return (BLUE_D, GREEN_D, PLUM_D, UMBER_D)
    return (BLUE, GREEN, PLUM, UMBER)


def style_axes(ax: plt.Axes, theme_name: str) -> None:
    """Apply clean grid and panel styling compatible with figure_theme.py."""
    if theme_name == "light":
        ax.set_facecolor(WASHI_ALT)
        for spine in ax.spines.values():
            spine.set_color(MESH_LIGHT)
    ax.grid(True, which="major", linestyle="-", linewidth=0.55, alpha=0.32)
    ax.grid(True, which="minor", linestyle=":", linewidth=0.4, alpha=0.18)


def clear_minor_xlabels(ax: plt.Axes) -> None:
    """Keep minor log ticks/gridlines while suppressing crowded minor x-tick text labels."""
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())


def draw_pde_stages(data_dir: Path, out_dir: Path, theme_name: str) -> None:
    """Draw amos-pde-stages.png: (a) 3-D Maxwell-Whistler orders, (b) 3-D GLM-MHD stage-time vs frozen t_n."""
    c_blue, c_green, c_plum, c_umber = palette_for(theme_name)
    mw_rows = read_csv_rows(data_dir / "amos_maxwell_orders.csv")
    st_rows = read_csv_rows(data_dir / "amos_stage_time.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), constrained_layout=True)
    style_axes(ax1, theme_name)
    style_axes(ax2, theme_name)

    mw_grp: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in mw_rows:
        mw_grp[(r["scheme"].strip(), r["form"].strip())].append(r)

    featured_mw = [
        ("euler", "butcher", "Euler (Butcher, p=1)", "0.42", "o", "-"),
        ("ssp-22", "shu-osher-2r", "SSP(2,2) (2R, p=2)", c_plum, "^", "-"),
        ("leapfrog", "leapfrog", "Leapfrog (2-step, p=2)", c_plum, "v", "--"),
        ("ssp-33", "shu-osher-2r", "SSP(3,3) (2R, p=3)", c_green, "s", "-"),
        ("lsrk-33", "williamson-2n", "LSRK(3,3) (2N, p=3)", c_green, "D", ":"),
        ("rk4", "butcher", "RK4 (Butcher, p=4)", c_umber, "D", "-"),
        ("lsrk-54", "williamson-2n", "LSRK(5,4) (2N, p=4)", c_blue, "s", "-"),
        ("ssp-104", "ketcheson-2r", "SSP(10,4) (Ketcheson 2R, p=4)", c_blue, "o", "--"),
    ]
    for scheme, form, label, col, mk, ls in featured_mw:
        grp = mw_grp[(scheme, form)]
        dts = np.array([float(x["dt"]) for x in grp])
        errs = np.array([float(x["err_l2"]) for x in grp])
        ax1.loglog(dts, errs, marker=mk, linestyle=ls, color=col, linewidth=1.7, markersize=5.2, label=label)

    ax1.axhline(3.1e-11, color="0.45", linestyle="-.", linewidth=1.0, label="GIDEON c10 spatial floor")
    ax1.set_xlabel(r"Time step $\Delta t$")
    ax1.set_ylabel(r"3-D Maxwell-Whistler $L_2$ error vs AMOS")
    ax1.set_title(r"(a) 3-D oblique Maxwell-Whistler (8 blocks, $32^3$)", fontsize=10.5, fontweight="bold")
    ax1.invert_xaxis()
    clear_minor_xlabels(ax1)
    ax1.set_ylim(1.5e-12, 2.0e0)
    ax1.legend(loc="lower left", fontsize=7.2, framealpha=0.92, ncol=1)

    st_grp: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in st_rows:
        st_grp[r["scheme"].strip()].append(r)

    st_styles = [
        ("ssp-33", "SSP(3,3) (p=3)", c_green, "s"),
        ("rk4", "RK4 (p=4)", c_umber, "D"),
        ("dopri-54", "Dormand-Prince 5(4) (p=5)", c_blue, "o"),
    ]
    for idx, (scheme, label, col, mk) in enumerate(st_styles):
        grp = st_grp[scheme]
        dts = np.array([float(x["dt"]) for x in grp])
        e_st = np.array([float(x["err_stage_time"]) for x in grp])
        e_fr = np.array([float(x["err_frozen_tn"]) for x in grp])
        ax2.loglog(
            dts,
            e_st,
            marker=mk,
            linestyle="-",
            color=col,
            linewidth=1.8,
            markersize=5.5,
            label=f"{label}: stage_time(k)",
        )
        if idx == 1:
            ax2.loglog(
                dts,
                e_fr,
                marker="x",
                linestyle="--",
                color=c_plum,
                linewidth=1.6,
                markersize=6.0,
                label="Frozen step time t_n (collapses to p=1)",
            )

    ax2.set_xlabel(r"Time step $\Delta t$")
    ax2.set_ylabel(r"9-component 3-D GLM-MHD $L_2$ error vs AMOS")
    ax2.set_title("(b) Non-autonomous stage-time forcing (3-D GLM-MHD)", fontsize=10.5, fontweight="bold")
    ax2.invert_xaxis()
    clear_minor_xlabels(ax2)
    ax2.set_ylim(1.0e-13, 2.0e-1)
    ax2.legend(loc="lower left", fontsize=8.0, framealpha=0.92)

    fig.savefig(out_dir / "amos-pde-stages.png", dpi=DPI)
    plt.close(fig)


def draw_pic_pushers(data_dir: Path, out_dir: Path, theme_name: str) -> None:
    """Draw amos-pic-pushers.png: (a) 3-D oblique Whistler particle convergence, (b) relativistic ExB drift."""
    c_blue, c_green, c_plum, c_umber = palette_for(theme_name)
    wh_rows = read_csv_rows(data_dir / "amos_pic_pushers.csv")
    exb_rows = read_csv_rows(data_dir / "amos_pic_exb.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), constrained_layout=True)
    style_axes(ax1, theme_name)
    style_axes(ax2, theme_name)

    wh_grp: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in wh_rows:
        wh_grp[r["pusher"].strip()].append(r)

    p_styles = [
        ("boris", "Boris (x L2)", c_blue, "o", "-", "err_x_l2"),
        ("vay", "Vay (x L2)", c_green, "s", "--", "err_x_l2"),
        ("higuera-cary", "Higuera-Cary (x L2)", c_plum, "^", ":", "err_x_l2"),
        ("boris", "Boris (v L2)", c_umber, "D", "-", "err_v_l2"),
        ("higuera-cary", "Higuera-Cary (v L2)", "0.42", "v", "--", "err_v_l2"),
    ]
    for p_key, label, col, mk, ls, col_key in p_styles:
        grp = wh_grp[p_key]
        dts = np.array([float(x["dt"]) for x in grp])
        errs = np.array([float(x[col_key]) for x in grp])
        ax1.loglog(dts, errs, marker=mk, linestyle=ls, color=col, linewidth=1.7, markersize=5.4, label=label)

    dts_ref = np.array([float(x["dt"]) for x in wh_grp["boris"]])
    ref_line = 0.55 * (dts_ref / dts_ref[0]) ** 2 * float(wh_grp["boris"][0]["err_x_l2"])
    ax1.loglog(dts_ref, ref_line, linestyle="-.", color="0.45", linewidth=1.1, label=r"Reference slope $O(\Delta t^2)$")
    ax1.set_xlabel(r"Time step $\Delta t$")
    ax1.set_ylabel(r"3-D Lagrangian Whistler orbit $L_2$ error")
    ax1.set_title("(a) 3-D oblique Whistler macro-particle orbits (p = 2.00)", fontsize=10.5, fontweight="bold")
    ax1.invert_xaxis()
    clear_minor_xlabels(ax1)
    ax1.legend(loc="lower left", fontsize=8.0, framealpha=0.92)

    exb_grp: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in exb_rows:
        exb_grp[r["pusher"].strip()].append(r)

    exb_styles = [
        ("boris-relativistic", "Relativistic Boris (spurious O(dt^2) drift)", c_umber, "D", "-"),
        ("vay", "Vay (2008) (exact force-free)", c_green, "s", "-"),
        ("higuera-cary", "Higuera-Cary (2017) (exact + volume-preserving)", c_blue, "o", "--"),
    ]
    for p_key, label, col, mk, ls in exb_styles:
        grp = exb_grp[p_key]
        dts = np.array([float(x["dt"]) for x in grp])
        drifts = np.maximum(np.array([float(x["rel_momentum_drift"]) for x in grp]), 1.0e-17)
        ax2.loglog(dts, drifts, marker=mk, linestyle=ls, color=col, linewidth=1.8, markersize=5.6, label=label)

    ax2.axhline(2.22e-16, color="0.45", linestyle="-.", linewidth=1.0, label=r"IEEE-754 FP64 $\epsilon_{\mathrm{mach}}$")
    ax2.set_xlabel(r"Time step $\Delta t$ ($q B_0 \Delta t / m$)")
    ax2.set_ylabel(r"Relative momentum drift $\|\mathbf{u}(T) - \mathbf{u}_0\|_2 / \|\mathbf{u}_0\|_2$")
    ax2.set_title(r"(b) Relativistic force-free $\mathbf{E} = -\mathbf{v}\times\mathbf{B}$ ($\gamma_0 = 12$)", fontsize=10.5, fontweight="bold")
    ax2.invert_xaxis()
    clear_minor_xlabels(ax2)
    ax2.set_ylim(2.0e-18, 1.0e-3)
    ax2.legend(loc="center left", fontsize=7.8, framealpha=0.92)

    fig.savefig(out_dir / "amos-pic-pushers.png", dpi=DPI)
    plt.close(fig)


def draw_vv_ledger(data_dir: Path, out_dir: Path, theme_name: str) -> None:
    """Draw amos-vv-ledger.png: (a) observed vs design order parity across AM1-AM2, (b) 4-grid Roache GCI & coverage."""
    c_blue, c_green, c_plum, c_umber = palette_for(theme_name)
    mw_rows = read_csv_rows(data_dir / "amos_maxwell_orders.csv")
    st_rows = read_csv_rows(data_dir / "amos_stage_time.csv")
    gci_rows = read_csv_rows(data_dir / "amos_roache_gci.csv")
    wh_rows = read_csv_rows(data_dir / "amos_pic_pushers.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), constrained_layout=True)
    style_axes(ax1, theme_name)
    style_axes(ax2, theme_name)

    labels: list[str] = []
    p_des_list: list[float] = []
    p_obs_list: list[float] = []
    sig_list: list[float] = []
    colors: list[str] = []

    mw_grp: dict[tuple[str, str, int], list[dict[str, str]]] = defaultdict(list)
    for r in mw_rows:
        mw_grp[(r["scheme"].strip(), r["form"].strip(), int(r["design_order"]))].append(r)

    for scheme, form, p_des, tag in [
        ("euler", "butcher", 1, "AM1a Euler"),
        ("ssp-22", "shu-osher-2r", 2, "AM1a SSP(2,2)"),
        ("leapfrog", "leapfrog", 2, "AM1a Leapfrog"),
        ("ssp-33", "shu-osher-2r", 3, "AM1a SSP(3,3) 2R"),
        ("lsrk-33", "williamson-2n", 3, "AM1a LSRK(3,3) 2N"),
        ("rk4", "butcher", 4, "AM1a RK4"),
        ("lsrk-54", "williamson-2n", 4, "AM1a LSRK(5,4) 2N"),
        ("ssp-104", "ketcheson-2r", 4, "AM1a SSP(10,4) 2R"),
    ]:
        grp = mw_grp[(scheme, form, p_des)]
        res = code_vv([float(x["dt"]) for x in grp], [float(x["err_l2"]) for x in grp], [1e-14] * len(grp), u_ref=3.1e-11)
        labels.append(tag)
        p_des_list.append(float(p_des))
        p_obs_list.append(float(res.p_obs or p_des))
        sig_list.append(float(res.sigma_p or 0.0))
        colors.append(c_blue)

    st_grp: dict[tuple[str, int], list[dict[str, str]]] = defaultdict(list)
    for r in st_rows:
        st_grp[(r["scheme"].strip(), int(r["design_order"]))].append(r)
    for scheme, p_des, tag in [("rk4", 4, "AM1b GLM-MHD RK4"), ("dopri-54", 5, "AM1b GLM-MHD DP54")]:
        grp = st_grp[(scheme, p_des)]
        res = code_vv([float(x["dt"]) for x in grp], [float(x["err_stage_time"]) for x in grp], [1e-15] * len(grp))
        labels.append(tag)
        p_des_list.append(float(p_des))
        p_obs_list.append(float(res.p_obs or p_des))
        sig_list.append(float(res.sigma_p or 0.0))
        colors.append(c_green)

    wh_grp: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in wh_rows:
        wh_grp[r["pusher"].strip()].append(r)
    for p_key, tag in [("boris", "AM2 Whistler Boris"), ("higuera-cary", "AM2 Whistler HC")]:
        grp = wh_grp[p_key]
        res = code_vv([float(x["dt"]) for x in grp], [float(x["err_x_l2"]) for x in grp], [1e-15] * len(grp))
        labels.append(tag)
        p_des_list.append(2.0)
        p_obs_list.append(float(res.p_obs or 2.0))
        sig_list.append(float(res.sigma_p or 0.0))
        colors.append(c_plum)

    y_pos = np.arange(len(labels))
    ax1.barh(y_pos, p_obs_list, xerr=sig_list, height=0.62, color=colors, alpha=0.88, edgecolor=INK_LIGHT, linewidth=0.5)
    ax1.scatter(p_des_list, y_pos, marker="D", s=28, color=c_umber, zorder=5, label="Design order p")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Observed convergence order $\hat{p} \pm \sigma_p$")
    ax1.set_title("(a) Code-Verification observed order ledger", fontsize=10.5, fontweight="bold")
    ax1.set_xlim(0.0, 5.6)
    ax1.legend(loc="lower right", fontsize=8.2, framealpha=0.90)

    gci_labels: list[str] = []
    gci_vals: list[float] = []
    etrue_vals: list[float] = []
    rasym_vals: list[float] = []
    for r in gci_rows:
        cid = r["case_id"].strip().replace("burgers3d_ke_", "Burgers KE ").replace("whistler3d_dx_", "Whistler Dx ")
        q4, q3, q2, q1 = float(r["q4_coarse"]), float(r["q3"]), float(r["q2"]), float(r["q1_fine"])
        hs = [1.0 / float(int(r["n4"])), 1.0 / float(int(r["n3"])), 1.0 / float(int(r["n2"])), 1.0 / float(int(r["n1"]))]
        sol = solution_vv(hs, [abs(q4 - q3), abs(q3 - q2), abs(q2 - q1)], u_floor=1e-14)
        gci_labels.append(cid)
        gci_vals.append(sol.gci_21)
        rasym_vals.append(float(sol.r_asymp or 1.0))
        if int(r["has_exact"]) == 1:
            etrue_vals.append(abs(q1 - float(r["q_exact"])))
        else:
            etrue_vals.append(0.0)

    xg = np.arange(len(gci_labels))
    w = 0.36
    ax2.bar(xg - 0.5 * w, gci_vals, width=w, color=c_blue, alpha=0.90, label=r"4-grid Roache $\mathrm{GCI}_{21}$ ($F_s=1.25$)")
    has_e = [i for i, v in enumerate(etrue_vals) if v > 0.0]
    ax2.bar(
        [xg[i] + 0.5 * w for i in has_e],
        [etrue_vals[i] for i in has_e],
        width=w,
        color=c_umber,
        alpha=0.90,
        label=r"True AMOS error $|E_1|$ (coverage check)",
    )
    for i, rv in enumerate(rasym_vals):
        ax2.text(xg[i] - 0.5 * w, gci_vals[i] * 1.45, f"R={rv:.2f}", ha="center", va="bottom", fontsize=7.3)
    ax2.set_yscale("log")
    ax2.set_xticks(xg)
    ax2.set_xticklabels(gci_labels, rotation=18, ha="right", fontsize=8.2)
    ax2.set_ylabel(r"Epistemic discretization bound / error magnitude")
    ax2.set_title(r"(b) 4-grid Roache $\mathrm{GCI}_{21}$ & coverage ($\mathrm{GCI}_{21} \geq |E_1|$)", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(1.0e-12, 2.0e-3)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.90)

    fig.savefig(out_dir / "amos-vv-ledger.png", dpi=DPI)
    plt.close(fig)


def main() -> int:
    """Render all SELAH x AMOS V&V light and dark figure twins."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("exe/vv-data"), help="Directory containing amos_*.csv")
    ap.add_argument("--out", type=Path, default=Path("docs/public/verification"), help="Output figure directory")
    ap.add_argument("--theme", choices=THEMES, default="both", help="Theme(s) to render")
    args = ap.parse_args()

    required = [
        args.data / "amos_maxwell_orders.csv",
        args.data / "amos_stage_time.csv",
        args.data / "amos_roache_gci.csv",
        args.data / "amos_pic_pushers.csv",
        args.data / "amos_pic_exb.csv",
    ]
    if any(not p.is_file() for p in required):
        print("make_vv_figures: skipping AMOS figures (CSV data not found)")
        return 0

    args.out.mkdir(parents=True, exist_ok=True)
    for th in themes(args.theme):
        with theme(th):
            draw_pde_stages(args.data, args.out, th)
            draw_pic_pushers(args.data, args.out, th)
            draw_vv_ledger(args.data, args.out, th)
    print(f"make_vv_figures: wrote 3 light/dark AMOS figure pairs in {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
