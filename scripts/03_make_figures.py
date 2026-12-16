#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03_make_figures.py
生成论文全部 4 幅高清矢量图（PDF + PNG 预览）、表 1 精选观测对比个例及自动化复现核验报告：
- 图 1 (fig1_mechanism.pdf): 湿空气绝热抬升 T-z 热力学过程机理图（干绝热、露点线、LCL、湿绝热潜热增温与准静态浮力平衡高度 EL）
- 图 2 (fig2_lcl_sensitivity.pdf): T0-RH0 对云底高度 LCL 的影响等值线及 Espy 线性经验公式误差场（叠加成京实测均值）
- 图 3 (fig3_station_validation.pdf): 成都温江与北京南郊精选观测对比廓线、WR95 云层/METAR 云底与全样本分季节 LCL 箱线（含离群值）
- 图 4 (fig4_cloud_top_el.pdf): 环境温度递减率 Gamma_e 与地表湿度对准静态浮力平衡云顶高度 EL 的敏感性及对流层顶盖帽效应
"""

import csv
import hashlib
import importlib.util
import json
import os
import platform
import sys
import numpy as np
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(BASE_DIR, "data", "raw")
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")
FIG_DIR = os.path.join(BASE_DIR, "figures")
LATEX_DIR = os.path.join(BASE_DIR, "latex")

# 动态加载 01_fetch_data.py (复用低空逆温层厚梯度识别函数) 与 02_thermo_model.py
spec_fd = importlib.util.spec_from_file_location(
    "fetch_data", os.path.join(BASE_DIR, "scripts", "01_fetch_data.py")
)
fd = importlib.util.module_from_spec(spec_fd)
spec_fd.loader.exec_module(fd)

spec = importlib.util.spec_from_file_location(
    "thermo_model", os.path.join(BASE_DIR, "scripts", "02_thermo_model.py")
)
tm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tm)

# 全局学术出版级绘图样式设置（跨 Windows/Linux/macOS 中文字体回退链 + 内置 DejaVu/STIX 数学字体渲染度符号）
plt.rcParams.update({
    "font.sans-serif": [
        "Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Source Han Sans SC",
        "PingFang SC", "WenQuanYi Micro Hei", "SimSun", "DejaVu Sans"
    ],
    "mathtext.fontset": "stix",
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "axes.titlesize": 9.0,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.3,
    "axes.linewidth": 0.8,
    "grid.linewidth": 0.45,
    "grid.alpha": 0.45,
})


def save_both(fig, stem: str):
    os.makedirs(FIG_DIR, exist_ok=True)
    pdf_path = os.path.join(FIG_DIR, f"{stem}.pdf")
    png_path = os.path.join(FIG_DIR, f"{stem}.png")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png_path, dpi=240, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"Saved figure: {pdf_path} & {png_path}")


def make_fig1_mechanism():
    """图 1：一维湿空气绝热抬升热力学过程 T-z 机理图（严格静力自洽 + 虚温浮力判据）"""
    p0 = 100000.0
    t_env0_k = 27.5 + 273.15
    t_par0_k = 28.2 + 273.15
    rh0 = 0.66
    z_trop = 11500.0
    gamma_e = 6.7  # K/km

    res = tm.integrate_two_layer_parcel(
        p0_pa=p0,
        temp0_k=t_env0_k,
        rh0_frac=rh0,
        gamma_e_k_km=gamma_e,
        z_trop_m=z_trop,
        gamma_strat_k_km=-2.2,
        env_rh_frac=0.50,
        z_max_m=14200.0,
        dz_m=5.0,
        t_parcel0_k=t_par0_k,
    )
    z_km = res["z_m"] / 1000.0
    t_env = res["t_env_c"]
    t_par = res["t_parcel_c"]
    td_par = res["td_parcel_c"]
    tv_env = res["tv_env_c"]
    tv_par = res["tv_parcel_c"]

    z_lcl_km = res["z_lcl_m"] / 1000.0
    t_lcl_c = res["t_lcl_c"]
    z_el_km = res["z_el_m"] / 1000.0
    t_el_c = float(np.interp(z_el_km, z_km, t_par))

    # 纯干绝热外推线（按湿空气实际干绝热递减率 g/c_pm 外推对照）
    _, _, _, _, c_pm0, _ = tm.moist_air_properties(p0, t_par0_k, rh0)
    gamma_d_actual = (tm.G_0 / c_pm0) * 1000.0  # K/km
    t_dry_ext = (t_par0_k - 273.15) - gamma_d_actual * z_km

    fig, ax = plt.subplots(figsize=(4.2, 3.45))

    # 正浮力云体发展区阴影 (严格按虚温正浮力判据 T_vp > T_ve)
    mask_pos = (z_km >= z_lcl_km) & (z_km <= z_el_km) & (tv_par >= tv_env)
    ax.fill_betweenx(
        z_km, t_env, t_par, where=mask_pos,
        color="#fca5a5", alpha=0.32, label="正浮力云体发展区 ($T_{vp} > T_{ve}$)"
    )

    # 曲线绘制
    ax.plot(t_env, z_km, color="#1f2937", lw=1.5, label=r"两段式环境廓线 $T_e(z)$ ($\Gamma_e=6.7\ \mathrm{K/km}$)")
    mask_sub = z_km <= z_lcl_km
    mask_sup = z_km >= z_lcl_km
    ax.plot(t_par[mask_sub], z_km[mask_sub], color="#ea580c", lw=1.8, label=f"干绝热抬升段 ($\\Gamma_d={gamma_d_actual:.2f}\\ \\mathrm{{K/km}}$)")
    ax.plot(td_par[mask_sub], z_km[mask_sub], color="#2563eb", lw=1.4, ls="-.", label=r"气块露点线 $T_{dp}(z)$ ($\Gamma_{Td} \approx 1.8\ \mathrm{K/km}$)")
    ax.plot(t_par[mask_sup], z_km[mask_sup], color="#b91c1c", lw=1.9, label=r"湿绝热凝结段 ($\Gamma_m < \Gamma_d$，潜热释放)")
    ax.plot(t_dry_ext[mask_sup], z_km[mask_sup], color="#ea580c", lw=1.0, ls=":", alpha=0.8, label="无相变干绝热外推线")

    # 关键特征高度水平辅助线与标注
    ax.axhline(z_lcl_km, color="#2563eb", lw=0.8, ls="--", alpha=0.75)
    ax.axhline(z_trop / 1000.0, color="#6b7280", lw=0.8, ls="--", alpha=0.7)
    ax.axhline(z_el_km, color="#b91c1c", lw=0.8, ls="--", alpha=0.75)

    ax.scatter([t_lcl_c], [z_lcl_km], color="#1d4ed8", zorder=6, s=28)
    ax.annotate(
        f"云底 LCL\n($z_{{\\mathrm{{LCL}}}}={res['z_lcl_m']:.0f}\\ \\mathrm{{m}}$)",
        xy=(t_lcl_c, z_lcl_km), xytext=(11.2, 3.25),
        fontsize=7.3, color="#1e3a8a",
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=0.85),
    )

    ax.scatter([t_el_c], [z_el_km], color="#991b1b", zorder=6, s=28)
    ax.annotate(
        f"浮力平衡云顶 EL ($z_{{\\mathrm{{EL}}}}={z_el_km:.2f}\\ \\mathrm{{km}}$)",
        xy=(t_el_c, z_el_km), xytext=(t_el_c + 10, z_el_km + 0.85),
        fontsize=7.2, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.85),
    )

    # 标注潜热增温箭头
    z_arrow = 7.0
    t_wet_70 = float(np.interp(z_arrow, z_km, t_par))
    t_dry_70 = float(np.interp(z_arrow, z_km, t_dry_ext))
    ax.annotate(
        "", xy=(t_wet_70, z_arrow), xytext=(t_dry_70, z_arrow),
        arrowprops=dict(arrowstyle="<->", color="#b45309", lw=1.0),
    )
    ax.text(
        0.5 * (t_wet_70 + t_dry_70), z_arrow + 0.25,
        "汽化潜热增温", ha="center", va="bottom", fontsize=7.1, color="#92400e",
        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.84),
    )
    ax.text(-72.0, z_trop / 1000.0 - 0.65, "对流层顶 (11.5 km)", fontsize=6.9, color="#4b5563")

    ax.set_xlim(-80, 38)
    ax.set_ylim(0, 14.0)
    ax.set_xlabel("温度 $T$ ($^\\circ\\mathrm{C}$)")
    ax.set_ylabel("离地高度 $z$ (km)")
    ax.grid(True, linestyle=":")
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.85, borderpad=0.32, labelspacing=0.25)

    print(
        f"[Fig 1 Diagnostics] z_LCL={res['z_lcl_m']:.2f} m, T_LCL={t_lcl_c:.2f} C, "
        f"gamma_d={gamma_d_actual:.2f} K/km, z_EL(virtual)={z_el_km:.2f} km, "
        f"Latent warming at 7km = {t_wet_70 - t_dry_70:.1f} C"
    )
    save_both(fig, "fig1_mechanism")


def make_fig2_lcl_sensitivity(modeled_rows: list):
    """图 2：T0-RH0 对 LCL 的影响等值线及 Espy 近似相对 Romps (2017) 精确解的误差分布"""
    t_vec = np.linspace(-15.0, 38.0, 107)
    rh_vec = np.linspace(15.0, 96.0, 82)
    TT, RR = np.meshgrid(t_vec, rh_vec)
    ZZ_exact = np.zeros_like(TT)
    ZZ_err = np.zeros_like(TT)

    p0 = 100000.0
    for i in range(TT.shape[0]):
        for j in range(TT.shape[1]):
            tc = float(TT[i, j])
            tk = tc + 273.15
            rh_f = float(RR[i, j]) / 100.0
            z_ex, _, _ = tm.lcl_romps2017_exact(p0, tk, rh_f)
            _, _, _, _, _, td0_k = tm.moist_air_properties(p0, tk, rh_f)
            z_espy = tm.lcl_espy_approx(tc, td0_k - 273.15)
            ZZ_exact[i, j] = z_ex
            ZZ_err[i, j] = z_espy - z_ex

    # 提取成都温江与北京南郊冬夏实测均值坐标点
    pts = []
    for stn, m_set, lbl, marker, col in [
        ("CHM00056187", (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), "成都观测期均值", "*", "#fef08a"),
        ("CHM00054511", (6, 7, 8), "北京夏季均值", "o", "#bbf7d0"),
        ("CHM00054511", (12, 1, 2), "北京冬季均值", "^", "#fecaca"),
    ]:
        sub = [r for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
        mt = np.mean([float(r["t0_c"]) for r in sub])
        mrh = np.mean([float(r["rh0_pct"]) for r in sub])
        pts.append((mt, mrh, lbl, marker, col))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4.2, 4.75), sharex=True)
    plt.subplots_adjust(hspace=0.16)

    # 子图 (a): 精确 LCL 等值线
    cf1 = ax1.contourf(TT, RR, ZZ_exact, levels=np.linspace(0, 3200, 17), cmap="viridis_r", extend="max")
    cs1 = ax1.contour(TT, RR, ZZ_exact, levels=[200, 500, 1000, 1500, 2000, 2500], colors="white", linewidths=0.75)
    manual_locs = [(30, 90), (2.0, 75), (28, 63), (18, 46), (25, 34), (22, 23)]
    ax1.clabel(cs1, fmt="%d m", fontsize=7.0, inline=True, manual=manual_locs)
    cb1 = fig.colorbar(cf1, ax=ax1, pad=0.02)
    cb1.set_label("精确 $z_{\\mathrm{LCL}}$ (m)", fontsize=7.8)

    for mt, mrh, lbl, mk, col in pts:
        ax1.scatter([mt], [mrh], marker=mk, s=55 if mk == "*" else 38, facecolor=col, edgecolor="black", lw=0.8, zorder=6, label=lbl)
    ax1.set_ylabel("地表相对湿度 $\\mathrm{RH}_0$ (%)")
    ax1.set_title("(a) 精确热力学解云底高度 $z_{\\mathrm{LCL}}(T_0, \\mathrm{RH}_0)$ 及双站气候均值点", fontsize=8.5, pad=4)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.9, fontsize=7.0)

    # 子图 (b): Espy 线性公式误差场
    err_levels = np.linspace(-60, 120, 19)
    cf2 = ax2.contourf(TT, RR, ZZ_err, levels=err_levels, cmap="RdBu_r", extend="both")
    cs2 = ax2.contour(TT, RR, ZZ_err, levels=[-40, -20, 0, 20, 50, 80, 100], colors="#1f2937", linewidths=0.7)
    ax2.clabel(cs2, fmt="%+d m", fontsize=7.0, inline=True)
    cb2 = fig.colorbar(cf2, ax=ax2, pad=0.02)
    cb2.set_label("偏差 $z_{\\mathrm{Espy}}-z_{\\mathrm{exact}}$ (m)", fontsize=7.8)

    ax2.set_xlabel("地表干球温度 $T_0$ ($^\\circ\\mathrm{C}$)")
    ax2.set_ylabel("地表相对湿度 $\\mathrm{RH}_0$ (%)")
    ax2.set_title("(b) 经典 Espy 经验公式 $125(T_0-T_{d0})$ 相对于精确解的系统误差", fontsize=8.5, pad=4)

    save_both(fig, "fig2_lcl_sensitivity")


def compute_capping_inversion_info(levels: list, z_top_m: float):
    """
    直接从实测探空廓线计算云顶 z_top_m 附近 [z_top-100 m, z_top+500 m] 的封顶逆温层参数：
    返回 (累计温跃 cap_dt_c, 逆温底高度 z_inv_bot_m, 逆温顶高度 z_inv_top_m)。
    """
    near_top = [lv for lv in levels if z_top_m - 100.0 <= lv["z_agl"] <= z_top_m + 60.0]
    if not near_top:
        return 0.0, None, None
    lv_min = min(near_top, key=lambda x: x["t_c"])
    above_min = [lv for lv in levels if lv_min["z_agl"] < lv["z_agl"] <= z_top_m + 500.0]
    if not above_min:
        return 0.0, None, None
    lv_max = max(above_min, key=lambda x: x["t_c"])
    cap_dt = max(0.0, lv_max["t_c"] - lv_min["t_c"])
    return cap_dt, lv_min["z_agl"], lv_max["z_agl"]


def select_representative_cases(modeled_rows: list, all_profiles: dict):
    """
    按探空 WR95 与机场 METAR 观测条件提取精选观测对比案例（非随机抽样，用于不同层结与湿度类型下的机理对比；
    筛选过程不读取任何模型 LCL 计算值，全样本统计规律由图 3c 的 1337 次探空分布与配对误差指标独立给出）：
    1. 对有云对比案例，要求探空相对湿度云底 (WR95) 与邻近机场 METAR 实测云底 (SCT/BKN/OVC) 同时存在，
       按两套独立观测仪器的云底一致性 |WR95 - METAR| 排序以降低异地采样异云层的干扰；
    2. 分别提取成都盆地层积低云、成都夏季对流云、北京夏季季风中低云、北京干冷季低湿高云底（RH0 <= 60%）、
       北京云顶逆温封顶低云（显式要求云顶存在 >= 2.0 °C 封顶逆温层且云底下方无贴地逆温阻断）及冬季强逆温晴空对照共 6 个精选时次。
    """
    def filter_by_observations(
        stn,
        month_set,
        min_metar,
        max_metar,
        max_rh0=100.0,
        allow_inv=False,
        min_cap_inv_c=0.0,
        allowed_cov=("BKN", "OVC", "SCT"),
        min_cloud_thick_m=0.0,
    ):
        cands = []
        for r in modeled_rows:
            if r["station_id"] != stn or int(r["month"]) not in month_set:
                continue
            if r["wr95_base_m"] in (None, "", "None") or r["metar_lowest_m"] in (None, "", "None"):
                continue
            if r.get("wr95_boundary_flag") != "normal":
                continue
            if r["metar_lowest_cov"] not in allowed_cov:
                continue
            if float(r["rh0_pct"]) > max_rh0:
                continue
            m_val = float(r["metar_lowest_m"])
            w_val = float(r["wr95_base_m"])
            w_top = float(r["wr95_top_m"])
            if (w_top - w_val) < min_cloud_thick_m:
                continue
            if not (min_metar <= m_val <= max_metar):
                continue
            prof = all_profiles[stn][r["datetime_utc"]]
            if len(prof) < 25:
                continue
            if min_cap_inv_c > 0.0:
                # 显式检验云顶封顶逆温强度 >= min_cap_inv_c，且云底下方无连续阻断性逆温层（复用层厚-梯度联合判据）且云层顶 <= 2500 m
                if w_top > 2500.0:
                    continue
                sub_inv, _ = fd.detect_low_level_inversion(prof, z_limit_m=w_val)
                if sub_inv:
                    continue
                cap_dt, _, _ = compute_capping_inversion_info(prof, w_top)
                if cap_dt < min_cap_inv_c:
                    continue
            elif (not allow_inv) and int(r["has_low_inv"]) == 1:
                continue
            # 排序准则仅使用两套独立观测手段的云底差值 |WR95 - METAR|，完全不含模型预测值
            obs_diff = abs(w_val - m_val)
            cands.append((obs_diff, r))
        cands.sort(key=lambda x: x[0])
        return [x[1] for x in cands]

    cd_spring_autumn = filter_by_observations(
        "CHM00056187", (3, 4, 5, 9, 10, 11), 250.0, 950.0, max_rh0=89.0, allowed_cov=("BKN", "OVC")
    )
    cd_summer = filter_by_observations("CHM00056187", (6, 7, 8), 250.0, 1200.0)
    bj_summer = filter_by_observations("CHM00054511", (6, 7, 8), 600.0, 2200.0)
    bj_high_base = filter_by_observations("CHM00054511", (1, 2, 3, 4, 10, 11, 12), 900.0, 3500.0, max_rh0=60.0, allow_inv=True)
    bj_inv_cloud = filter_by_observations(
        "CHM00054511", (1, 2, 11, 12), 900.0, 2000.0, allow_inv=True, min_cap_inv_c=2.0, min_cloud_thick_m=200.0
    )

    inv_cands = [
        r for r in modeled_rows
        if r["station_id"] == "CHM00054511"
        and int(r["has_low_inv"]) == 1
        and float(r["inv_strength_c"]) >= 2.0
        and r["metar_lowest_cov"] == "CAVOK"
        and float(r["rh0_pct"]) >= 55.0
    ]
    inv_case = inv_cands[0] if inv_cands else None

    case_cd = cd_spring_autumn[0] if cd_spring_autumn else cd_summer[0]
    case_bj = bj_high_base[0] if bj_high_base else bj_summer[0]

    table_cases = []
    for tag, short_tag, item in [
        ("成都温江-盆地层积低云(图3a)", "成都温江-盆地层积低云", case_cd),
        ("成都温江-夏季湿润对流云", "成都温江-夏季对流云", cd_summer[0] if cd_summer else case_cd),
        ("北京南郊-夏季季风中低云", "北京南郊-夏季季风低云", bj_summer[0] if bj_summer else case_bj),
        ("北京南郊-干季高云底(图3b)", "北京南郊-干冷季高云底", case_bj),
        ("北京南郊-冬季逆温层顶盖帽低云", "北京南郊-逆温盖帽低云", bj_inv_cloud[0] if bj_inv_cloud else None),
        ("北京南郊-冬季强逆温抑制晴空", "北京南郊-强逆温晴空", inv_case),
    ]:
        if item is not None:
            cp = dict(item)
            cp["case_label"] = tag
            cp["table_label"] = short_tag
            table_cases.append(cp)

    return case_cd, case_bj, table_cases


def plot_single_sounding_panel(ax, case_row: dict, levels: list, panel_title: str):
    """在子图上绘制 0~4.2 km 真实探空 T_e, T_de, 气块绝热 T_p, WR95 三判据云层阴影, 模型 LCL 与机场 METAR 云底（图例置于图外，零遮挡）"""
    z_agl_km = np.array([lv["z_agl"] / 1000.0 for lv in levels])
    t_e = np.array([lv["t_c"] for lv in levels])
    td_e = np.array([lv["td_c"] for lv in levels])
    rh_e = np.array([lv["rh_pct"] for lv in levels])
    p_pa = np.array([lv["p_pa"] for lv in levels])

    mask = z_agl_km <= 4.6
    z_sub = z_agl_km[mask]
    t_sub = t_e[mask]
    td_sub = td_e[mask]

    t0_k = t_e[0] + 273.15
    rh0_f = rh_e[0] / 100.0
    z_lcl_m = float(case_row["z_lcl_romps_m"])
    z_lcl_km = z_lcl_m / 1000.0

    # 直接调用 02_thermo_model.py 唯一统一积分器（亚步长 LCL 插值 + 含 1+r_s/eps 因子的 RK2 湿绝热积分）
    zg_km = np.linspace(0.0, 4.5, 226)
    ln_pg = np.interp(zg_km, z_agl_km, np.log(p_pa))
    pg = np.exp(ln_pg)
    par_res = tm.integrate_parcel_profile(zg_km * 1000.0, pg, t0_k, rh0_f, compute_dewpoint=False)
    tp_c = par_res["t_parcel_k"] - 273.15

    # 严格按完整 Wang & Rossow (1995) 三判据识别出的云层区间绘制阴影，确保图、表与算法完全一致
    wr_layers_str = (case_row.get("wr95_layers") or "").strip()
    if wr_layers_str:
        for seg_str in wr_layers_str.split(";"):
            seg_clean = seg_str.strip().rstrip("m")
            if "-" in seg_clean:
                b_str, t_str = seg_clean.split("-", 1)
                z_bot = float(b_str) / 1000.0
                z_top = float(t_str) / 1000.0
                if z_bot <= 4.2 and z_top >= 0.0:
                    ax.axhspan(max(0.0, z_bot), min(4.2, max(z_top, z_bot + 0.05)), color="#93c5fd", alpha=0.30, zorder=1)

    l1, = ax.plot(t_sub, z_sub, color="#111827", lw=1.55, label="实测气温 $T_e$")
    l2, = ax.plot(td_sub, z_sub, color="#0284c7", lw=1.35, ls="--", label="实测露点 $T_{de}$")
    l3, = ax.plot(tp_c, zg_km, color="#dc2626", lw=1.45, ls="-.", label="气块绝热轨迹 $T_p$")
    l4 = ax.axhline(z_lcl_km, color="#dc2626", lw=1.25, ls="-", alpha=0.9, label="模型计算 LCL")

    t_min = min(np.min(td_sub), np.min(tp_c)) - 3.2
    t_max = max(np.max(t_sub), np.max(tp_c)) + 2.8

    l5 = None
    m_km = None
    if case_row["metar_lowest_m"] not in (None, "", "None"):
        m_val = float(case_row["metar_lowest_m"])
        m_km = m_val / 1000.0
        cov = case_row["metar_lowest_cov"]
        l5 = ax.axhline(m_km, color="#059669", lw=1.3, ls=":", alpha=0.95, label="机场 METAR 云底")

    l6 = ax.fill_between([], [], [], color="#93c5fd", alpha=0.35, label="探空云层 (WR95 判据)")

    # 在左侧低空完全无曲线空白区直接标注精确高度数值，避免框式图例遮挡高空廓线
    x_txt = t_min + 0.9
    if m_km is not None and abs(m_km - z_lcl_km) < 0.24:
        if m_km >= z_lcl_km:
            y_metar, va_metar = m_km + 0.07, "bottom"
            y_lcl, va_lcl = max(0.04, z_lcl_km - 0.06), "top"
        else:
            y_lcl, va_lcl = z_lcl_km + 0.07, "bottom"
            y_metar, va_metar = max(0.04, m_km - 0.06), "top"
    else:
        y_lcl, va_lcl = z_lcl_km + 0.06, "bottom"
        y_metar, va_metar = (m_km + 0.06 if m_km is not None else 0.0), "bottom"

    ax.text(
        x_txt, y_lcl, f"LCL: {z_lcl_m:.0f} m",
        color="#b91c1c", fontsize=6.8, va=va_lcl, ha="left",
        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.80),
    )
    if m_km is not None:
        ax.text(
            x_txt, y_metar, f"METAR ({cov}): {m_val:.0f} m",
            color="#065f46", fontsize=6.8, va=va_metar, ha="left",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.80),
        )

    ax.set_ylim(0, 4.2)
    ax.set_xlim(t_min, t_max)
    ax.xaxis.set_major_locator(MultipleLocator(10.0))
    ax.set_xlabel("温度 ($^\\circ\\mathrm{C}$)")
    ax.set_title(panel_title, fontsize=8.1, pad=4)
    ax.grid(True, linestyle=":")
    return [l1, l2, l3, l4, l5, l6]


def make_fig3_station_validation(modeled_rows: list, all_profiles: dict, case_cd: dict, case_bj: dict):
    """图 3（双栏通栏）：成都温江 vs 北京南郊典型实测探空廓线对比与 2026 观测期分季节 LCL 箱线分布"""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.35, 3.42), gridspec_kw={"width_ratios": [1.04, 1.04, 1.16]})
    plt.subplots_adjust(wspace=0.33, top=0.765)

    lv_cd = all_profiles["CHM00056187"][case_cd["datetime_utc"]]
    lv_bj = all_profiles["CHM00054511"][case_bj["datetime_utc"]]

    handles = plot_single_sounding_panel(
        ax1, case_cd, lv_cd,
        f"(a) 成都温江 {case_cd['datetime_utc']}\n($T_0={case_cd['t0_c']}^\\circ\\mathrm{{C}},\\ \\mathrm{{RH}}_0={case_cd['rh0_pct']}\\%$)"
    )
    ax1.set_ylabel("离地高度 $z_{\\mathrm{AGL}}$ (km)")

    plot_single_sounding_panel(
        ax2, case_bj, lv_bj,
        f"(b) 北京南郊 {case_bj['datetime_utc']}\n($T_0={case_bj['t0_c']}^\\circ\\mathrm{{C}},\\ \\mathrm{{RH}}_0={case_bj['rh0_pct']}\\%$)"
    )

    valid_handles = [h for h in handles if h is not None]
    fig.legend(
        valid_handles,
        [h.get_label() for h in valid_handles],
        loc="upper center",
        bbox_to_anchor=(0.355, 0.995),
        ncol=3,
        frameon=True,
        framealpha=0.95,
        fontsize=6.95,
        columnspacing=1.1,
        handlelength=1.9,
        borderpad=0.30,
    )

    # 子图 (c): 2026 年观测期（01-01 至 12-12）分季节（春 3-5、夏 6-8、秋 9-11、冬 12-2）成京两站 LCL 箱线图对比
    seasons = [
        ("春季", (3, 4, 5)),
        ("夏季", (6, 7, 8)),
        ("秋季", (9, 10, 11)),
        ("冬季", (12, 1, 2)),
    ]
    pos_cd = np.arange(len(seasons)) * 2.4 - 0.38
    pos_bj = np.arange(len(seasons)) * 2.4 + 0.38

    data_cd = [
        [float(r["z_lcl_romps_m"]) / 1000.0 for r in modeled_rows if r["station_id"] == "CHM00056187" and int(r["month"]) in m_set]
        for _, m_set in seasons
    ]
    data_bj = [
        [float(r["z_lcl_romps_m"]) / 1000.0 for r in modeled_rows if r["station_id"] == "CHM00054511" and int(r["month"]) in m_set]
        for _, m_set in seasons
    ]

    bp1 = ax3.boxplot(
        data_cd, positions=pos_cd, widths=0.62, patch_artist=True, showfliers=True,
        flierprops=dict(marker="o", markersize=2.0, markerfacecolor="none", markeredgecolor="#1d4ed8", markeredgewidth=0.55, alpha=0.55),
        medianprops=dict(color="#1e3a8a", lw=1.4),
        boxprops=dict(facecolor="#93c5fd", edgecolor="#1d4ed8", lw=0.85, alpha=0.88),
        whiskerprops=dict(color="#1d4ed8", lw=0.85),
        capprops=dict(color="#1d4ed8", lw=0.85),
    )
    bp2 = ax3.boxplot(
        data_bj, positions=pos_bj, widths=0.62, patch_artist=True, showfliers=True,
        flierprops=dict(marker="o", markersize=2.0, markerfacecolor="none", markeredgecolor="#c2410c", markeredgewidth=0.55, alpha=0.55),
        medianprops=dict(color="#7c2d12", lw=1.4),
        boxprops=dict(facecolor="#fdba74", edgecolor="#c2410c", lw=0.85, alpha=0.88),
        whiskerprops=dict(color="#c2410c", lw=0.85),
        capprops=dict(color="#c2410c", lw=0.85),
    )

    ax3.set_xticks(np.arange(len(seasons)) * 2.4)
    ax3.set_xticklabels([s[0] for s in seasons])
    ax3.set_ylim(0, 4.75)
    ax3.set_ylabel("理论云底高度 $z_{\\mathrm{LCL}}$ (km)")
    ax3.set_title("(c) 2026 观测期双站分季节 LCL 分布\n(箱体: IQR，圆点: 离群值)", fontsize=8.1, pad=4)
    ax3.grid(True, axis="y", linestyle=":")
    ax3.legend(
        [bp1["boxes"][0], bp2["boxes"][0]],
        ["成都温江 ($N=671$)", "北京南郊 ($N=666$)"],
        loc="upper right", frameon=True, framealpha=0.92, fontsize=6.85,
    )

    save_both(fig, "fig3_station_validation")


def make_fig4_cloud_top_el():
    """图 4：环境温度递减率 Gamma_e 与地表湿度对理论对流云顶高度 EL 的敏感性（严格静力自洽 + 虚温浮力判据 + 动态 r_v0）"""
    gamma_vec = np.linspace(4.2, 9.2, 151)
    p0 = 100000.0
    t_env0_k = 28.0 + 273.15
    # 赋予典型午后边界层热泡 +0.5 K 初始热微扰 (T_0 = 28.5 °C)
    t_par0_k = 28.5 + 273.15
    z_trop_m = 12000.0

    rh_specs = [
        (0.45, "#64748b", "--"),
        (0.60, "#0284c7", "-."),
        (0.75, "#ea580c", "-"),
        (0.88, "#b91c1c", "-"),
    ]

    fig, ax = plt.subplots(figsize=(4.2, 3.3))

    ax.axhline(z_trop_m / 1000.0, color="#374151", lw=1.0, ls=":", label="预设对流层顶高度 $z_{\\mathrm{trop}}=12.0\\ \\mathrm{km}$")

    total_fig4_censored = 0
    for rh_val, col, ls in rh_specs:
        rv0_g_kg = tm.moist_air_properties(p0, t_par0_k, rh_val)[1] * 1000.0
        label = f"地表 $\\mathrm{{RH}}_0 = {int(round(rh_val*100))}\\%$ ($r_{{v0}}={rv0_g_kg:.1f}\\ \\mathrm{{g/kg}}$)"
        el_km = []
        n_cens_curve = 0
        for ge in gamma_vec:
            res = tm.integrate_two_layer_parcel(
                p0_pa=p0,
                temp0_k=t_env0_k,
                rh0_frac=rh_val,
                gamma_e_k_km=float(ge),
                z_trop_m=z_trop_m,
                gamma_strat_k_km=-2.5,
                env_rh_frac=0.50,
                z_max_m=16000.0,
                dz_m=15.0,
                t_parcel0_k=t_par0_k,
            )
            if res["el_status"] == "top_censored":
                n_cens_curve += 1
            el_km.append(res["z_el_m"] / 1000.0 if res["z_el_m"] is not None else np.nan)

        total_fig4_censored += n_cens_curve
        el_arr = np.array(el_km, dtype=float)
        el_at_65 = float(np.interp(6.5, gamma_vec, el_arr))
        print(f"[Fig 4 Diagnostics] RH0={rh_val*100:.0f}% -> r_v0={rv0_g_kg:.2f} g/kg, z_EL(Gamma_e=6.5)={el_at_65:.2f} km, top_censored={n_cens_curve}")
        ax.plot(gamma_vec, el_arr, color=col, ls=ls, lw=1.65, label=label)

    # 分区阴影与无遮挡、无贴边文字标注
    ax.axvspan(4.2, 5.25, color="#e5e7eb", alpha=0.45)
    ax.text(4.74, 4.1, "中低湿层结\n对流抑制区", ha="center", va="center", fontsize=6.7, color="#374151")
    ax.text(
        5.82, 5.25, "潜热释放驱动\n对流云顶跃升区", ha="center", va="center",
        fontsize=7.1, color="#9a3412",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.82)
    )
    ax.text(
        6.08, 13.98, "对流层顶上方稳定层结与浮力消耗区", ha="center", va="center",
        fontsize=6.85, color="#1f2937",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.84)
    )

    ax.set_xlim(4.2, 9.2)
    ax.set_ylim(0, 14.7)
    ax.set_xlabel("对流层环境温度递减率 $\\Gamma_e$ ($\\mathrm{K/km}$)")
    ax.set_ylabel("浮力平衡云顶高度 $z_{\\mathrm{EL}}$ (km)")
    ax.grid(True, linestyle=":")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.8, borderpad=0.3)

    save_both(fig, "fig4_cloud_top_el")
    return total_fig4_censored


def export_table1_latex_and_report(table_cases: list, modeled_rows: list, all_profiles: dict, fig4_top_censored: int = 0):
    """
    自动导出表 1 的 LaTeX 行文件 (latex/table1_rows.tex) 与全流程校验摘要 (data/processed/verification_report.json)，
    消除手工转录误差并记录运行环境与原始数据 SHA-256 核验结果。
    """
    os.makedirs(LATEX_DIR, exist_ok=True)
    tex_lines = []
    for c in table_cases:
        dt_short = f"{c['datetime_utc'][5:10]} {c['datetime_utc'][11:14]}"
        t0_val = float(c["t0_c"])
        td0_val = float(c["td0_c"])
        t0_str = f"{t0_val:.1f}" if t0_val >= 0 else f"$-${abs(t0_val):.1f}"
        td0_str = f"{td0_val:.1f}" if td0_val >= 0 else f"$-${abs(td0_val):.1f}"
        if c["wr95_base_m"] not in (None, "", "None") and c["wr95_top_m"] not in (None, "", "None"):
            wr_str = f"${float(c['wr95_base_m']):.0f} \\sim {float(c['wr95_top_m']):.0f}$"
        else:
            wr_str = "无云层检出"

        # 格式化 METAR 实测云底与层结特征列
        mlayers = (c.get("metar_layers") or "").strip()
        if mlayers:
            parts = []
            for item in mlayers.split(";"):
                if ":" in item:
                    cov, hm = item.split(":", 1)
                    parts.append(f"\\texttt{{{cov}}} {hm.rstrip('m')} m")
            metar_base_tex = "; ".join(parts)
        else:
            metar_base_tex = f"\\texttt{{{c.get('metar_lowest_cov') or 'CAVOK'}}}"

        lbl = c["table_label"]
        if "盆地层积低云" in lbl:
            note = f"{metar_base_tex}（图 3a，实测云底高于 LCL）"
        elif "夏季对流云" in lbl and c.get("z_el_obs_m") not in (None, "", "None"):
            note = f"{metar_base_tex}（平衡 EL {float(c['z_el_obs_m'])/1000.0:.1f} km）"
        elif "夏季季风低云" in lbl and c.get("z_el_obs_m") not in (None, "", "None"):
            note = f"{metar_base_tex}（多层云，EL {float(c['z_el_obs_m'])/1000.0:.1f} km）"
        elif "干冷季高云底" in lbl:
            ldl_str = f"，冰面 LDL {float(c['z_ldl_ice_m']):.0f} m" if c.get("z_ldl_ice_m") not in (None, "", "None") else ""
            note = f"{metar_base_tex}（图 3b{ldl_str}）"
        elif "逆温盖帽低云" in lbl:
            prof_lv = all_profiles[c["station_id"]][c["datetime_utc"]]
            cap_dt, zb_inv, zt_inv = compute_capping_inversion_info(prof_lv, float(c["wr95_top_m"]))
            note = f"{metar_base_tex}（${zb_inv/1000.0:.2f}\\text{{--}}{zt_inv/1000.0:.2f}\\ \\mathrm{{km}}$ $+{cap_dt:.1f}\\,^\\circ\\mathrm{{C}}$ 逆温）"
        else:
            note = f"{metar_base_tex}（贴地辐射逆温抑制抬升）"

        row_tex = (
            f"    {lbl} & {dt_short} & {float(c['p0_hpa']):.1f} & {t0_str} & {td0_str} & "
            f"{float(c['rh0_pct']):.1f} & {float(c['z_lcl_romps_m']):.1f} & {float(c['z_lcl_espy_m']):.1f} & "
            f"{wr_str} & {note} \\\\"
        )
        tex_lines.append(row_tex)

    header_tex = [
        r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}llcccccccc@{}}",
        r"  \toprule",
        r"  \multirow{2}{*}{测站与天气类型} & 2026 时次 & $p_0$ & $T_0$ & $T_{d0}$ & $\mathrm{RH}_0$ & 精确 $z_{\mathrm{LCL}}$ & Espy $z_{\mathrm{LCL}}$ & WR95 云层 & \multirow{2}{*}{邻近机场 METAR 报告云底与层结特征} \\",
        r"   & (UTC) & (hPa) & ($^\circ\mathrm{C}$) & ($^\circ\mathrm{C}$) & (\%) & (m) & (m) & (m) &  \\",
        r"  \midrule",
    ]
    footer_tex = [
        r"  \bottomrule",
        r"\end{tabular*}",
    ]
    table1_tex_path = os.path.join(LATEX_DIR, "table1_rows.tex")
    with open(table1_tex_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(header_tex + tex_lines + footer_tex) + "\n")
    print(f"Saved auto-generated LaTeX Table 1 -> {table1_tex_path}")

    # 校验 data/raw/manifest.json 中全部原始文件 SHA-256
    manifest_path = os.path.join(RAW_DIR, "manifest.json")
    raw_checks = []
    all_ok = True
    if os.path.exists(manifest_path):
        with open(manifest_path, "r", encoding="utf-8") as mf:
            manifest = json.load(mf)
        for src in manifest.get("sources", []):
            fp = os.path.join(RAW_DIR, src["filename"])
            if os.path.exists(fp):
                h = hashlib.sha256()
                with open(fp, "rb") as rf:
                    for chunk in iter(lambda: rf.read(65536), b""):
                        h.update(chunk)
                actual_sha = h.hexdigest()
                ok = (actual_sha == src["sha256"]) and (os.path.getsize(fp) == src["size_bytes"])
            else:
                actual_sha = None
                ok = False
            all_ok = all_ok and ok
            raw_checks.append({
                "filename": src["filename"],
                "size_bytes": src["size_bytes"],
                "sha256_match": ok,
            })

    # 汇总双站 METAR 配对时间差核验（区分名义标准整点时次差值与气球实际施放时刻 RELTIME 采样差值）及 WR95 边界标记审计
    metar_time_audit = {}
    wr95_boundary_audit = {}
    for stn_id, airport_code in [("CHM00056187", "ZUUU"), ("CHM00054511", "ZBAA")]:
        sub = [r for r in modeled_rows if r["station_id"] == stn_id]
        nom_dts = [float(r["metar_dt_min"]) for r in sub if r.get("metar_dt_min") not in (None, "", "None")]
        rel_dts = [float(r["metar_reltime_dt_min"]) for r in sub if r.get("metar_reltime_dt_min") not in (None, "", "None")]
        metar_time_audit[f"{stn_id}_{airport_code}"] = {
            "total_soundings": len(sub),
            "paired_synoptic_metar_count": len(nom_dts),
            "nominal_synoptic_dt_min": {
                "exact_0min_count": sum(1 for v in nom_dts if abs(v) < 1e-6),
                "min": round(float(np.min(nom_dts)), 1) if nom_dts else None,
                "median": round(float(np.median(nom_dts)), 1) if nom_dts else None,
                "max": round(float(np.max(nom_dts)), 1) if nom_dts else None,
            },
            "actual_balloon_release_dt_min_metar_minus_reltime": {
                "valid_reltime_count": len(rel_dts),
                "min": round(float(np.min(rel_dts)), 1) if rel_dts else None,
                "p05": round(float(np.percentile(rel_dts, 5)), 1) if rel_dts else None,
                "median": round(float(np.median(rel_dts)), 1) if rel_dts else None,
                "p95": round(float(np.percentile(rel_dts, 95)), 1) if rel_dts else None,
                "max": round(float(np.max(rel_dts)), 1) if rel_dts else None,
                "note": "WMO standard operational radiosondes launch ~45 min prior to nominal 00Z/12Z synoptic hours (23:15/11:15 UTC)",
            },
        }

        tot_layers = sum(int(r.get("wr95_n_layers", 0)) for r in sub)
        tot_normal = sum(int(r.get("wr95_n_normal", 0)) for r in sub)
        tot_sfc_conn = sum(int(r.get("wr95_n_sfc_conn", 0)) for r in sub)
        tot_sfc_sat = sum(int(r.get("wr95_n_sfc_sat", 0)) for r in sub)
        tot_top_trunc = sum(int(r.get("wr95_n_top_trunc", 0)) for r in sub)
        low_flag_counts = {}
        for r in sub:
            fg = r.get("wr95_boundary_flag", "none") or "none"
            low_flag_counts[fg] = low_flag_counts.get(fg, 0) + 1
        n_low_any = sum(1 for r in sub if r.get("wr95_base_m") not in (None, "", "None"))
        n_low_norm = sum(1 for r in sub if r.get("wr95_base_m") not in (None, "", "None") and r.get("wr95_boundary_flag") == "normal")
        n_any_alt = sum(1 for r in sub if int(r.get("wr95_n_layers", 0)) > 0)
        n_norm_alt = sum(1 for r in sub if int(r.get("wr95_n_normal", 0)) > 0)
        wr95_boundary_audit[stn_id] = {
            "total_detected_cloud_layers_all_altitudes": tot_layers,
            "normal_complete_boundary_layers_all_altitudes": tot_normal,
            "surface_connected_84_to_95pct_layers_all_altitudes": tot_sfc_conn,
            "surface_saturated_ge_95pct_layers_all_altitudes": tot_sfc_sat,
            "profile_top_truncated_layers_all_altitudes": tot_top_trunc,
            "soundings_with_low_mid_6km_any": {
                "count": n_low_any,
                "pct": round(100.0 * n_low_any / max(1, len(sub)), 1),
            },
            "soundings_with_low_mid_6km_normal_only": {
                "count": n_low_norm,
                "pct": round(100.0 * n_low_norm / max(1, len(sub)), 1),
            },
            "soundings_with_cloud_all_altitudes_any": {
                "count": n_any_alt,
                "pct": round(100.0 * n_any_alt / max(1, len(sub)), 1),
            },
            "soundings_with_cloud_all_altitudes_normal_only": {
                "count": n_norm_alt,
                "pct": round(100.0 * n_norm_alt / max(1, len(sub)), 1),
            },
            "lowest_6km_cloud_boundary_flags": low_flag_counts,
        }

    # IGRA v2.2 常规探空垂直分辨率与 WR95 已验证云底/云顶相邻层间距 Delta_z 统计
    def _quantiles_dict(vals: list) -> dict:
        if not vals:
            return {"count": 0, "min": None, "p25": None, "median": None, "p75": None, "max": None}
        arr = np.array(vals, dtype=float)
        return {
            "count": int(len(arr)),
            "min": round(float(np.min(arr)), 1),
            "p25": round(float(np.percentile(arr, 25)), 1),
            "median": round(float(np.median(arr)), 1),
            "p75": round(float(np.percentile(arr, 75)), 1),
            "max": round(float(np.max(arr)), 1),
        }

    igra_resolution_audit = {}
    for stn_id in ("CHM00056187", "CHM00054511"):
        nlevs = []
        dz_0_6km = []
        base_dz_all = []
        top_dz_all = []
        for _, prof in sorted(all_profiles[stn_id].items()):
            nlevs.append(len(prof))
            zs6 = [lv["z_agl"] for lv in prof if lv["z_agl"] <= 6000.0]
            if len(zs6) > 1:
                dz_0_6km.extend(np.diff(zs6).tolist())
            _, b_dzs, t_dzs = fd.detect_wr95_cloud_layers(prof, return_spacings=True)
            base_dz_all.extend(b_dzs)
            top_dz_all.extend(t_dzs)
        igra_resolution_audit[stn_id] = {
            "archive_type": "NOAA IGRA v2.2 conventional radiosonde profiles (standard pressure + thermodynamic significant levels)",
            "levels_per_sounding": _quantiles_dict(nlevs),
            "adjacent_level_dz_0_to_6km_m": _quantiles_dict(dz_0_6km),
            "wr95_verified_cloud_base_boundary_dz_m": _quantiles_dict(base_dz_all),
            "wr95_verified_cloud_top_boundary_dz_m": _quantiles_dict(top_dz_all),
        }

    subzero_count = sum(1 for r in modeled_rows if float(r.get("t_lcl_romps_c", 0.0)) < 0.0)
    el_status_audit = {
        "fig4_sensitivity_curves_top_censored_points": int(fig4_top_censored),
        "default_min_offset_m": 150.0,
        "default_min_cape_j_kg": 1.0,
    }
    for stn_id in ("CHM00056187", "CHM00054511"):
        sub = [r for r in modeled_rows if r["station_id"] == stn_id]
        st_counts = {}
        for r in sub:
            st = r.get("el_status", "unknown") or "unknown"
            st_counts[st] = st_counts.get(st, 0) + 1
        resolved_els = [float(r["z_el_obs_m"]) for r in sub if r.get("el_status") == "resolved" and r.get("z_el_obs_m") not in (None, "", "None")]
        el_status_audit[stn_id] = {
            "status_counts": st_counts,
            "resolved_mean_el_m": round(float(np.mean(resolved_els)), 1) if resolved_els else None,
            "resolved_max_el_m": round(float(np.max(resolved_els)), 1) if resolved_els else None,
        }

    # EL 搜索偏移量 min_offset_m (0, 50, 100, 150, 200 m) 敏感性核验
    offset_candidates = [0.0, 50.0, 100.0, 150.0, 200.0]
    offset_buckets = {off: {"CHM00056187": [], "CHM00054511": []} for off in offset_candidates}
    for r in modeled_rows:
        stn_id = r["station_id"]
        prof = all_profiles[stn_id][r["datetime_utc"]]
        z_obs = np.array([lv["z_agl"] for lv in prof], dtype=float)
        z_top = min(22000.0, float(z_obs[-1]))
        if z_top < 3000.0:
            continue
        p_obs = np.array([lv["p_pa"] for lv in prof], dtype=float)
        t_obs = np.array([lv["t_c"] + 273.15 for lv in prof], dtype=float)
        rh_obs = np.array([lv["rh_pct"] / 100.0 for lv in prof], dtype=float)
        dz_g = 20.0
        z_g = np.arange(0.0, z_top, dz_g)
        t_e = np.interp(z_g, z_obs, t_obs)
        p_e = np.exp(np.interp(z_g, z_obs, np.log(p_obs)))
        rh_e = np.interp(z_g, z_obs, rh_obs)
        tv_e = np.array([
            tm.virtual_temperature(t_e[k], p_e[k], rh_e[k] * float(tm.saturation_vapor_pressure(t_e[k])))
            for k in range(len(z_g))
        ])
        par = tm.integrate_parcel_profile(z_g, p_e, prof[0]["t_c"] + 273.15, prof[0]["rh_pct"] / 100.0, compute_dewpoint=False)
        buoy = par["tv_parcel_k"] - tv_e
        z_lcl_val = float(r["z_lcl_romps_m"])
        for off in offset_candidates:
            _, zel_off, _, st_off = tm.diagnose_convective_buoyancy(
                z_g, buoy, tv_e, z_lcl_val, dz_g, min_offset_m=off, min_cape_j_kg=1.0
            )
            if st_off == "resolved" and zel_off is not None:
                offset_buckets[off][stn_id].append(zel_off)
    el_status_audit["min_offset_m_sensitivity"] = {
        f"{int(off)}m": {
            stn_id: {
                "resolved_count": len(offset_buckets[off][stn_id]),
                "resolved_mean_el_m": round(float(np.mean(offset_buckets[off][stn_id])), 1) if offset_buckets[off][stn_id] else None,
            }
            for stn_id in ("CHM00056187", "CHM00054511")
        }
        for off in offset_candidates
    }

    # 操作性低空逆温判据参数及 7 组阈值微扰敏感性核验
    inv_sens_specs = [
        ("baseline_dz40_dT0.5_grad2.5", 40.0, 0.5, 2.5),
        ("dz30_dT0.5_grad2.5", 30.0, 0.5, 2.5),
        ("dz50_dT0.5_grad2.5", 50.0, 0.5, 2.5),
        ("dz40_dT0.4_grad2.5", 40.0, 0.4, 2.5),
        ("dz40_dT0.6_grad2.5", 40.0, 0.6, 2.5),
        ("dz40_dT0.5_grad2.0", 40.0, 0.5, 2.0),
        ("dz40_dT0.5_grad3.0", 40.0, 0.5, 3.0),
    ]
    inv_sens_results = {}
    for tag_s, dz_th, dt_th, gr_th in inv_sens_specs:
        inv_sens_results[tag_s] = {}
        for stn_id in ("CHM00056187", "CHM00054511"):
            difs = []
            for r in modeled_rows:
                if r["station_id"] != stn_id:
                    continue
                if r["metar_lowest_m"] in (None, "", "None") or r["metar_lowest_cov"] not in ("SCT", "BKN", "OVC"):
                    continue
                if float(r["metar_lowest_m"]) > 3500.0:
                    continue
                has_i, _ = fd.detect_low_level_inversion(
                    all_profiles[stn_id][r["datetime_utc"]],
                    z_limit_m=1500.0,
                    min_dz_m=dz_th,
                    min_dt_c=dt_th,
                    min_grad_k_km=gr_th,
                    tol_c=0.15,
                )
                if not has_i:
                    difs.append(float(r["z_lcl_romps_m"]) - float(r["metar_lowest_m"]))
            arr_d = np.array(difs, dtype=float)
            inv_sens_results[tag_s][stn_id] = {
                "no_inversion_paired_n": int(len(arr_d)),
                "mean_bias_m": round(float(np.mean(arr_d)), 1) if len(arr_d) else None,
                "rmse_m": round(float(np.sqrt(np.mean(arr_d ** 2))), 1) if len(arr_d) else None,
            }
    low_inv_audit = {
        "operational_parameters": {
            "z_limit_m": 1500.0,
            "min_dz_m": 40.0,
            "min_dt_c": 0.5,
            "min_grad_k_km": 2.5,
            "quantization_tol_c": 0.15,
        },
        "threshold_perturbation_sensitivity": inv_sens_results,
    }

    report = {
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "raw_data_sha256_all_verified": all_ok,
        "raw_files": raw_checks,
        "total_soundings": len(modeled_rows),
        "water_lcl_below_0c_soundings": {
            "count": subzero_count,
            "percentage": round(100.0 * subzero_count / max(1, len(modeled_rows)), 1),
            "note": "Share of soundings with water-saturation T_LCL < 0 C (where theoretical ice LDL is also evaluated), not actual ice-cloud occurrence frequency",
        },
        "igra_vertical_resolution_and_boundary_dz_audit": igra_resolution_audit,
        "el_resolution_audit": el_status_audit,
        "low_level_inversion_operational_audit": low_inv_audit,
        "metar_time_offset_audit": metar_time_audit,
        "wr95_boundary_audit": wr95_boundary_audit,
        "table1_curated_cases": [
            {
                "label": c["table_label"],
                "datetime_utc": c["datetime_utc"],
                "reltime_utc": c.get("reltime_utc", ""),
                "z_lcl_exact_m": float(c["z_lcl_romps_m"]),
                "t_lcl_exact_c": float(c.get("t_lcl_romps_c", 0.0)),
                "z_ldl_ice_m": float(c["z_ldl_ice_m"]) if c.get("z_ldl_ice_m") not in (None, "", "None") else None,
                "z_el_obs_m": float(c["z_el_obs_m"]) if c.get("z_el_obs_m") not in (None, "", "None") else None,
                "el_status": c.get("el_status", ""),
                "wr95_base_m": float(c["wr95_base_m"]) if c["wr95_base_m"] not in (None, "", "None") else None,
                "wr95_top_m": float(c["wr95_top_m"]) if c["wr95_top_m"] not in (None, "", "None") else None,
                "wr95_boundary_flag": c.get("wr95_boundary_flag", "none"),
                "metar_lowest_m": float(c["metar_lowest_m"]) if c["metar_lowest_m"] not in (None, "", "None") else None,
            }
            for c in table_cases
        ],
    }
    report_path = os.path.join(PROC_DIR, "verification_report.json")
    with open(report_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
        f.write("\n")
    print(f"Saved pipeline verification report -> {report_path} (SHA-256 all verified: {all_ok})")


def main():
    modeled_csv = os.path.join(PROC_DIR, "soundings_2026_modeled.csv")
    profiles_json = os.path.join(PROC_DIR, "profiles_2026.json")
    with open(modeled_csv, "r", encoding="utf-8") as f:
        modeled_rows = list(csv.DictReader(f))
    with open(profiles_json, "r", encoding="utf-8") as f:
        all_profiles = json.load(f)

    make_fig1_mechanism()
    make_fig2_lcl_sensitivity(modeled_rows)

    case_cd, case_bj, table_cases = select_representative_cases(modeled_rows, all_profiles)
    make_fig3_station_validation(modeled_rows, all_profiles, case_cd, case_bj)
    fig4_cens = make_fig4_cloud_top_el()

    # 保存表 1 代表性真实个例及图 3 双站廓线 CSV（统一使用 LF 换行符，保证跨平台复现零伪 diff）
    table_csv = os.path.join(PROC_DIR, "table1_representative_cases.csv")
    if table_cases:
        with open(table_csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table_cases[0].keys()), lineterminator="\n")
            writer.writeheader()
            writer.writerows(table_cases)

    # 保存图 3(a)(b) 所用两条完整廓线 CSV 到 data/processed/
    fig3_prof_csv = os.path.join(PROC_DIR, "fig3_selected_profiles.csv")
    with open(fig3_prof_csv, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["station_id", "datetime_utc", "p_hpa", "z_msl_m", "z_agl_m", "t_c", "td_c", "rh_pct", "rh_eff_pct"])
        for stn, c_row in [("CHM00056187", case_cd), ("CHM00054511", case_bj)]:
            for lv in all_profiles[stn][c_row["datetime_utc"]]:
                writer.writerow([
                    stn, c_row["datetime_utc"],
                    round(lv["p_hpa"], 1), round(lv["z_msl"], 1), round(lv["z_agl"], 1),
                    round(lv["t_c"], 2), round(lv["td_c"], 2), round(lv["rh_pct"], 1),
                    round(lv.get("rh_eff_pct", lv["rh_pct"]), 1),
                ])

    export_table1_latex_and_report(table_cases, modeled_rows, all_profiles, fig4_top_censored=fig4_cens)

    print("\n=== 表 1 代表性真实探空与机场 METAR 对比个例 ===")
    for c in table_cases:
        print(
            f"  [{c['case_label']}] {c['station_id']} {c['datetime_utc']} | "
            f"p0={c['p0_hpa']} hPa, T0={c['t0_c']} °C, Td0={c['td0_c']} °C, RH0={c['rh0_pct']}% | "
            f"LCL(Exact)={c['z_lcl_romps_m']} m, LCL(Espy)={c['z_lcl_espy_m']} m | "
            f"WR95={c['wr95_base_m']}~{c['wr95_top_m']} m | "
            f"METAR={c['metar_lowest_cov']}:{c['metar_lowest_m']} m (layers={c['metar_layers']}) | "
            f"EL={c['z_el_obs_m']} m"
        )

    # 输出分季节精确统计数供论文正文引用
    print("\n=== 2026 观测期(01-01..12-12)双站分季节 LCL 中位数与均值 [m] ===")
    for stn, name in [("CHM00056187", "成都温江"), ("CHM00054511", "北京南郊")]:
        for s_name, m_set in [("春(3-5)", (3,4,5)), ("夏(6-8)", (6,7,8)), ("秋(9-11)", (9,10,11)), ("冬(12-2)", (12,1,2)), ("观测期全集", tuple(range(1,13)))]:
            vals = [float(r["z_lcl_romps_m"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            rh_vals = [float(r["rh0_pct"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            t_vals = [float(r["t0_c"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            print(
                f"  {name} {s_name}: N={len(vals)}, T0均值={np.mean(t_vals):.1f}°C, RH0均值={np.mean(rh_vals):.1f}%, "
                f"LCL均值={np.mean(vals):.0f} m, 中位数={np.median(vals):.0f} m (P25={np.percentile(vals,25):.0f}, P75={np.percentile(vals,75):.0f})"
            )


if __name__ == "__main__":
    main()
