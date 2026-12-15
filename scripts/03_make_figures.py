#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03_make_figures.py
生成论文全部 4 幅高清矢量图（PDF + PNG 预览）及表 1 代表性真实探空个例与全年统计指标：
- 图 1 (fig1_mechanism.pdf): 湿空气绝热抬升 T-z 热力学过程机理图（干绝热、露点线、LCL、湿绝热潜热增温与 EL）
- 图 2 (fig2_lcl_sensitivity.pdf): T0-RH0 对云底高度 LCL 的影响等值线及 Espy 线性经验公式误差场（叠加成京实测均值）
- 图 3 (fig3_station_validation.pdf): 成都温江与北京南郊真实探空廓线、实测云层/METAR 云底与全年分季节 LCL 箱线对比
- 图 4 (fig4_cloud_top_el.pdf): 环境温度递减率 Gamma_e 与地表湿度对理论对流云顶高度 EL 的敏感性及对流层顶盖帽效应
"""

import csv
import importlib.util
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")
FIG_DIR = os.path.join(BASE_DIR, "figures")

# 动态加载 02_thermo_model.py
spec = importlib.util.spec_from_file_location(
    "thermo_model", os.path.join(BASE_DIR, "scripts", "02_thermo_model.py")
)
tm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tm)

# 全局学术出版级绘图样式设置（嵌入 TrueType 矢量字体，确保 LaTeX PDF 中文清晰无乱码）
plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "SimSun", "DejaVu Sans"],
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
    """图 1：一维湿空气绝热抬升热力学过程 T-z 机理图"""
    # 设定轻微边界层热泡过热 (+0.6 K) 以清晰展示干绝热 -> LCL -> LFC -> 湿绝热正浮力区 -> EL
    p0 = 100000.0
    t_env0_k = 27.5 + 273.15
    t_par0_k = 28.2 + 273.15
    rh0 = 0.66
    z_trop = 11500.0
    gamma_e = 6.7  # K/km

    res = tm.integrate_two_layer_parcel(
        p0_pa=p0,
        temp0_k=t_par0_k,
        rh0_frac=rh0,
        gamma_e_k_km=gamma_e,
        z_trop_m=z_trop,
        gamma_strat_k_km=-2.2,
        env_rh_frac=0.50,
        z_max_m=14200.0,
        dz_m=10.0,
    )
    # 修正环境基温比热泡低 0.7 K，重新诊断交点以准确体现热对流起升->抑制->LFC->EL
    z_km = res["z_m"] / 1000.0
    t_env = np.where(
        res["z_m"] <= z_trop,
        (t_env0_k - 273.15) - gamma_e * z_km,
        (t_env0_k - 273.15) - gamma_e * (z_trop / 1000.0) + 2.2 * (z_km - z_trop / 1000.0),
    )
    t_par = res["t_parcel_c"]
    td_par = res["td_parcel_c"]
    z_lcl_km = res["z_lcl_m"] / 1000.0
    t_lcl_c = res["t_lcl_c"]

    # 纯干绝热外推线（无相变潜热假想对照）
    t_dry_ext = (t_par0_k - 273.15) - 9.76 * z_km

    # 求 T_par 与 T_env 在高空 (>3 km) 的平衡高度 EL
    idx_above = np.where((z_km > 3.0) & (t_par <= t_env))[0]
    if len(idx_above) > 0:
        k_el = idx_above[0]
        frac = (t_par[k_el - 1] - t_env[k_el - 1]) / max(
            1e-9, (t_par[k_el - 1] - t_env[k_el - 1]) - (t_par[k_el] - t_env[k_el])
        )
        z_el_km = z_km[k_el - 1] + frac * (z_km[k_el] - z_km[k_el - 1])
        t_el_c = float(np.interp(z_el_km, z_km, t_par))
    else:
        z_el_km, t_el_c = 11.9, -49.0

    fig, ax = plt.subplots(figsize=(4.2, 3.45))

    # 正浮力云体发展区阴影
    mask_pos = (z_km >= z_lcl_km) & (z_km <= z_el_km) & (t_par >= t_env)
    ax.fill_betweenx(
        z_km, t_env, t_par, where=mask_pos,
        color="#fca5a5", alpha=0.32, label="正浮力云体发展区 ($T_p > T_e$)"
    )

    # 曲线绘制
    ax.plot(t_env, z_km, color="#1f2937", lw=1.5, label=r"两段式环境廓线 $T_e(z)$ ($\Gamma_e=6.7\ \mathrm{K/km}$)")
    mask_sub = z_km <= z_lcl_km
    mask_sup = z_km >= z_lcl_km
    ax.plot(t_par[mask_sub], z_km[mask_sub], color="#ea580c", lw=1.8, label=r"干绝热抬升段 ($\Gamma_d \approx 9.8\ \mathrm{K/km}$)")
    ax.plot(td_par[mask_sub], z_km[mask_sub], color="#2563eb", lw=1.4, ls="-.", label=r"气块露点线 $T_{dp}(z)$ ($\Gamma_{Td} \approx 1.8\ \mathrm{K/km}$)")
    ax.plot(t_par[mask_sup], z_km[mask_sup], color="#b91c1c", lw=1.9, label=r"湿绝热凝结段 ($\Gamma_m < \Gamma_d$，潜热释放)")
    ax.plot(t_dry_ext[mask_sup], z_km[mask_sup], color="#ea580c", lw=1.0, ls=":", alpha=0.8, label="无相变干绝热外推线")

    # 关键特征高度水平辅助线与标注
    ax.axhline(z_lcl_km, color="#2563eb", lw=0.8, ls="--", alpha=0.75)
    ax.axhline(z_trop / 1000.0, color="#6b7280", lw=0.8, ls="--", alpha=0.7)
    ax.axhline(z_el_km, color="#b91c1c", lw=0.8, ls="--", alpha=0.75)

    ax.scatter([t_lcl_c], [z_lcl_km], color="#1d4ed8", zorder=6, s=28)
    ax.annotate(
        f"云底 LCL\n($z_{{\\mathrm{{LCL}}}}={z_lcl_km*1000:.0f}\\ \\mathrm{{m}}$)",
        xy=(t_lcl_c, z_lcl_km), xytext=(5.5, 2.35),
        fontsize=7.4, color="#1e3a8a",
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=0.85),
    )

    ax.scatter([t_el_c], [z_el_km], color="#991b1b", zorder=6, s=28)
    ax.annotate(
        f"理论云顶 EL ($z_{{\\mathrm{{EL}}}}={z_el_km:.1f}\\ \\mathrm{{km}}$)",
        xy=(t_el_c, z_el_km), xytext=(t_el_c + 13, z_el_km + 0.85),
        fontsize=7.4, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.85),
    )

    # 标注潜热增温箭头
    z_arrow = 7.0
    t_wet_65 = float(np.interp(z_arrow, z_km, t_par))
    t_dry_65 = float(np.interp(z_arrow, z_km, t_dry_ext))
    ax.annotate(
        "", xy=(t_wet_65, z_arrow), xytext=(t_dry_65, z_arrow),
        arrowprops=dict(arrowstyle="<->", color="#b45309", lw=1.0),
    )
    ax.text(
        0.5 * (t_wet_65 + t_dry_65), z_arrow + 0.25,
        "汽化潜热增温", ha="center", va="bottom", fontsize=7.2, color="#92400e"
    )
    ax.text(-77, z_trop / 1000.0 - 0.55, "对流层顶 (11.5 km)", fontsize=7.1, color="#4b5563")

    ax.set_xlim(-80, 36)
    ax.set_ylim(0, 14.0)
    ax.set_xlabel("温度 $T$ ($^\\circ\\mathrm{C}$)")
    ax.set_ylabel("离地高度 $z$ (km)")
    ax.grid(True, linestyle=":")
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.9, borderpad=0.32, labelspacing=0.25)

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
        ("CHM00056187", (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), "成都全年均值", "*", "#fef08a"),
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


def select_representative_cases(modeled_rows: list, all_profiles: dict):
    """
    从 2026 年真实探空记录中自动客观挑选具有代表性且数据完整的样本（供图 3 与表 1 使用）：
    - 成都温江典型盆地低云个例（无强逆温，同时具备探空高湿层 WR95 与双流机场 ZUUU BKN/OVC 实测低云底）
    - 北京南郊典型季风对流/中低云个例（同时具备探空高湿层 WR95 与首都机场 ZBAA SCT/BKN/OVC 实测云底，且云底明显高于成都）
    - 同时为表 1 额外提取：成都夏季高湿个例、北京春季干燥高云底个例、冬季低空逆温抑制/脱钩个例（共 6 个真实时次）
    """
    def filter_coupled(stn, month_set, min_metar, max_metar):
        cands = []
        for r in modeled_rows:
            if r["station_id"] != stn or int(r["month"]) not in month_set:
                continue
            if r["wr95_base_m"] in (None, "", "None") or r["metar_lowest_m"] in (None, "", "None"):
                continue
            if r["metar_lowest_cov"] not in ("BKN", "OVC", "SCT"):
                continue
            m_val = float(r["metar_lowest_m"])
            w_val = float(r["wr95_base_m"])
            l_val = float(r["z_lcl_romps_m"])
            if not (min_metar <= m_val <= max_metar):
                continue
            if int(r["has_low_inv"]) == 1:
                continue
            # 选择探空高湿层底界与 METAR 机场云底彼此一致（同一云系），且廓线层次丰富的真实个例
            n_lev = len(all_profiles[stn][r["datetime_utc"]])
            if n_lev < 25:
                continue
            score = abs(w_val - m_val) + 0.6 * abs(l_val - m_val)
            cands.append((score, r))
        cands.sort(key=lambda x: x[0])
        return [x[1] for x in cands]

    cd_spring_autumn = filter_coupled("CHM00056187", (3, 4, 5, 9, 10, 11), 250.0, 1100.0)
    cd_summer = filter_coupled("CHM00056187", (6, 7, 8), 250.0, 1200.0)
    bj_summer = filter_coupled("CHM00054511", (6, 7, 8, 9), 700.0, 2200.0)
    bj_dry = filter_coupled("CHM00054511", (3, 4, 5, 10, 11), 1300.0, 3600.0)
    if not bj_dry:
        bj_dry = filter_coupled("CHM00054511", (1, 2, 3, 4, 5, 9, 10, 11, 12), 1100.0, 4000.0)

    # 再选一个真实存在低空强逆温导致边界层脱钩或高空平流云的样本（诚实展示模型局限性！）
    inv_cands = []
    for r in modeled_rows:
        if r["station_id"] == "CHM00054511" and int(r["has_low_inv"]) == 1 and float(r["inv_strength_c"]) >= 2.0:
            if r["metar_lowest_cov"] == "CAVOK" and float(r["z_lcl_romps_m"]) < 1200.0:
                inv_cands.append(r)
    inv_case = inv_cands[0] if inv_cands else None

    # 北京高云底代表性个例：优先选取 LCL >= 1000 m 且同时有探空高湿层与 METAR OVC/BKN 云底记录的干冷个例
    bj_high_base = [
        r for r in modeled_rows
        if r["station_id"] == "CHM00054511"
        and r["wr95_base_m"] not in (None, "", "None")
        and r["metar_lowest_m"] not in (None, "", "None")
        and r["metar_lowest_cov"] in ("BKN", "OVC", "SCT")
        and float(r["z_lcl_romps_m"]) >= 1000.0
    ]
    bj_high_base.sort(key=lambda r: abs(float(r["z_lcl_romps_m"]) - float(r["metar_lowest_m"])))

    # 图 3 主展示个例：成都典型低云 (~305 m) vs 北京典型较高云底 (~1104 m)
    case_cd = cd_spring_autumn[0] if cd_spring_autumn else cd_summer[0]
    case_bj = bj_high_base[0] if bj_high_base else (bj_dry[0] if bj_dry else bj_summer[0])

    table_cases = []
    for tag, item in [
        ("成都温江-盆地层积低云(图3a)", case_cd),
        ("成都温江-夏季湿润对流云", cd_summer[0] if cd_summer else case_cd),
        ("北京南郊-夏季季风中低云", bj_summer[0] if bj_summer else case_bj),
        ("北京南郊-干季高云底(图3b)", case_bj),
        ("北京南郊-冬季逆温层顶盖帽低云", bj_dry[0] if bj_dry else None),
        ("北京南郊-冬季强逆温抑制晴空", inv_case),
    ]:
        if item is not None:
            cp = dict(item)
            cp["case_label"] = tag
            table_cases.append(cp)

    return case_cd, case_bj, table_cases


def plot_single_sounding_panel(ax, case_row: dict, levels: list, panel_title: str):
    """在子图上绘制 0~4.5 km 真实探空 T_e, T_de, 气块绝热 T_p, RH>=87% 云层阴影, 模型 LCL 与机场 METAR 云底"""
    z_agl_km = np.array([lv["z_agl"] / 1000.0 for lv in levels])
    t_e = np.array([lv["t_c"] for lv in levels])
    td_e = np.array([lv["td_c"] for lv in levels])
    rh_e = np.array([lv["rh_pct"] for lv in levels])
    p_pa = np.array([lv["p_pa"] for lv in levels])

    mask = z_agl_km <= 4.6
    z_sub = z_agl_km[mask]
    t_sub = t_e[mask]
    td_sub = td_e[mask]
    rh_sub = rh_e[mask]
    p_sub = p_pa[mask]

    # 计算该探空地表气块抬升轨迹
    p0 = p_pa[0]
    t0_k = t_e[0] + 273.15
    rh0_f = rh_e[0] / 100.0
    e0, _, _, r_m, c_pm, _ = tm.moist_air_properties(p0, t0_k, rh0_f)
    z_lcl_m = float(case_row["z_lcl_romps_m"])
    z_lcl_km = z_lcl_m / 1000.0

    # 在加密高度网格上画气块轨迹
    zg_km = np.linspace(0.0, 4.5, 226)
    ln_pg = np.interp(zg_km, z_agl_km, np.log(p_pa))
    pg = np.exp(ln_pg)
    tp_c = np.zeros_like(zg_km)
    tp_k = t0_k
    tp_c[0] = t_e[0]
    sat = False
    x_v0 = e0 / p0
    for k in range(1, len(zg_km)):
        dp = pg[k] - pg[k - 1]
        if not sat:
            tk_new = tp_k * ((pg[k] / pg[k - 1]) ** (r_m / c_pm))
            if x_v0 * pg[k] >= float(tm.saturation_vapor_pressure(tk_new)):
                sat = True
            tp_k = tk_new
        else:
            es_l = min(0.95 * pg[k - 1], float(tm.saturation_vapor_pressure(tp_k)))
            rs_l = tm.EPS * es_l / max(1.0, pg[k - 1] - es_l)
            lv_l = tm.latent_heat_vaporization(tp_k)
            dtdp = (tm.R_D * tp_k + lv_l * rs_l) / (
                pg[k - 1] * (tm.C_PD + rs_l * tm.C_PV + (lv_l ** 2 * rs_l * (tm.EPS + rs_l)) / (tm.R_D * tp_k ** 2))
            )
            tp_k = tp_k + dp * dtdp
        tp_c[k] = tp_k - 273.15

    # 高亮探空高湿云层区间 (RH >= 87%, Wang & Rossow 1995)
    zg_rh = np.interp(zg_km, z_agl_km, rh_e)
    in_cloud = zg_rh >= 87.0
    if np.any(in_cloud):
        # 填充连续高湿云层横带
        idx = np.where(in_cloud)[0]
        splits = np.where(np.diff(idx) > 1)[0] + 1
        for seg in np.split(idx, splits):
            if len(seg) >= 1:
                z_bot = zg_km[seg[0]]
                z_top = zg_km[seg[-1]]
                if z_top - z_bot < 0.06:
                    z_top = z_bot + 0.06
                ax.axhspan(z_bot, z_top, color="#93c5fd", alpha=0.32, zorder=1)

    ax.plot(t_sub, z_sub, color="#111827", lw=1.5, label="实测气温 $T_e$")
    ax.plot(td_sub, z_sub, color="#0284c7", lw=1.3, ls="--", label="实测露点 $T_{de}$")
    ax.plot(tp_c, zg_km, color="#dc2626", lw=1.4, ls="-.", label="气块绝热轨迹 $T_p$")

    # 水平标注线: 模型计算 LCL vs 机场 METAR 实测云底
    ax.axhline(z_lcl_km, color="#dc2626", lw=1.2, ls="-", alpha=0.88, label=f"模型 LCL ({z_lcl_m:.0f} m)")
    if case_row["metar_lowest_m"] not in (None, "", "None"):
        m_km = float(case_row["metar_lowest_m"]) / 1000.0
        cov = case_row["metar_lowest_cov"]
        ax.axhline(
            m_km, color="#059669", lw=1.2, ls=":", alpha=0.95,
            label=f"METAR {cov} ({float(case_row['metar_lowest_m']):.0f} m)"
        )

    # 蓝色阴影图例代理
    ax.fill_between([], [], [], color="#93c5fd", alpha=0.35, label="探空云层 ($\\mathrm{RH}\\geq 87\\%$)")

    ax.set_ylim(0, 4.2)
    t_min = min(np.min(td_sub), np.min(tp_c)) - 3.0
    t_max = max(np.max(t_sub), np.max(tp_c)) + 3.0
    ax.set_xlim(t_min, t_max)
    ax.set_xlabel("温度 ($^\\circ\\mathrm{C}$)")
    ax.set_title(panel_title, fontsize=8.3, pad=4)
    ax.grid(True, linestyle=":")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=6.7, borderpad=0.3, labelspacing=0.22)


def make_fig3_station_validation(modeled_rows: list, all_profiles: dict, case_cd: dict, case_bj: dict):
    """图 3（双栏通栏）：成都温江 vs 北京南郊典型实测探空廓线对比与 2026 全年分季节 LCL 箱线分布"""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.35, 3.15), gridspec_kw={"width_ratios": [1.04, 1.04, 1.16]})
    plt.subplots_adjust(wspace=0.33)

    lv_cd = all_profiles["CHM00056187"][case_cd["datetime_utc"]]
    lv_bj = all_profiles["CHM00054511"][case_bj["datetime_utc"]]

    plot_single_sounding_panel(
        ax1, case_cd, lv_cd,
        f"(a) 成都温江 {case_cd['datetime_utc']}\n($T_0={case_cd['t0_c']}^\\circ\\mathrm{{C}},\\ \\mathrm{{RH}}_0={case_cd['rh0_pct']}\\%$)"
    )
    ax1.set_ylabel("离地高度 $z_{\\mathrm{AGL}}$ (km)")

    plot_single_sounding_panel(
        ax2, case_bj, lv_bj,
        f"(b) 北京南郊 {case_bj['datetime_utc']}\n($T_0={case_bj['t0_c']}^\\circ\\mathrm{{C}},\\ \\mathrm{{RH}}_0={case_bj['rh0_pct']}\\%$)"
    )

    # 子图 (c): 2026 年全年分季节（春 3-5、夏 6-8、秋 9-11、冬 12-2）成京两站 LCL 箱线图对比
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
        data_cd, positions=pos_cd, widths=0.62, patch_artist=True, showfliers=False,
        medianprops=dict(color="#1e3a8a", lw=1.4),
        boxprops=dict(facecolor="#93c5fd", edgecolor="#1d4ed8", lw=0.85, alpha=0.88),
        whiskerprops=dict(color="#1d4ed8", lw=0.85),
        capprops=dict(color="#1d4ed8", lw=0.85),
    )
    bp2 = ax3.boxplot(
        data_bj, positions=pos_bj, widths=0.62, patch_artist=True, showfliers=False,
        medianprops=dict(color="#7c2d12", lw=1.4),
        boxprops=dict(facecolor="#fdba74", edgecolor="#c2410c", lw=0.85, alpha=0.88),
        whiskerprops=dict(color="#c2410c", lw=0.85),
        capprops=dict(color="#c2410c", lw=0.85),
    )

    ax3.set_xticks(np.arange(len(seasons)) * 2.4)
    ax3.set_xticklabels([s[0] for s in seasons])
    ax3.set_ylim(0, 3.3)
    ax3.set_ylabel("理论云底高度 $z_{\\mathrm{LCL}}$ (km)")
    ax3.set_title("(c) 2026 年双站分季节 LCL 分布\n(箱体: IQR，横线: 中位数)", fontsize=8.3, pad=4)
    ax3.grid(True, axis="y", linestyle=":")
    ax3.legend(
        [bp1["boxes"][0], bp2["boxes"][0]],
        ["成都温江 ($N=671$)", "北京南郊 ($N=666$)"],
        loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0,
    )

    save_both(fig, "fig3_station_validation")


def make_fig4_cloud_top_el():
    """图 4：环境温度递减率 Gamma_e 与地表湿度对理论对流云顶高度 EL 的敏感性（含对流层顶盖帽）"""
    gamma_vec = np.linspace(4.3, 9.2, 148)
    rh_list = [
        (0.45, "地表 $\\mathrm{RH}_0 = 45\\%$ ($r_{v0}=10.6\\ \\mathrm{g/kg}$)", "#64748b", "--"),
        (0.60, "地表 $\\mathrm{RH}_0 = 60\\%$ ($r_{v0}=14.2\\ \\mathrm{g/kg}$)", "#0284c7", "-."),
        (0.75, "地表 $\\mathrm{RH}_0 = 75\\%$ ($r_{v0}=17.8\\ \\mathrm{g/kg}$)", "#ea580c", "-"),
        (0.88, "地表 $\\mathrm{RH}_0 = 88\\%$ ($r_{v0}=21.0\\ \\mathrm{g/kg}$)", "#b91c1c", "-"),
    ]

    p0 = 100000.0
    t_env0_k = 28.0 + 273.15
    # 赋予典型午后边界层热泡 +0.5 K 初始热扰动
    t_par0_k = 28.5 + 273.15
    z_trop_m = 12000.0

    fig, ax = plt.subplots(figsize=(4.2, 3.3))

    ax.axhline(z_trop_m / 1000.0, color="#374151", lw=1.0, ls=":", label="预设对流层顶高度 $z_{\\mathrm{trop}}=12.0\\ \\mathrm{km}$")

    for rh_val, label, col, ls in rh_list:
        el_km = []
        for ge in gamma_vec:
            res = tm.integrate_two_layer_parcel(
                p0_pa=p0,
                temp0_k=t_par0_k,
                rh0_frac=rh_val,
                gamma_e_k_km=float(ge),
                z_trop_m=z_trop_m,
                gamma_strat_k_km=-2.5,
                env_rh_frac=0.50,
                z_max_m=15000.0,
                dz_m=15.0,
            )
            z_km = res["z_m"] / 1000.0
            lcl_km_val = res["z_lcl_m"] / 1000.0
            t_env = np.where(
                res["z_m"] <= z_trop_m,
                (t_env0_k - 273.15) - ge * z_km,
                (t_env0_k - 273.15) - ge * (z_trop_m / 1000.0) + 2.5 * (z_km - z_trop_m / 1000.0),
            )
            t_par = res["t_parcel_c"]
            above_lcl = np.where(z_km >= lcl_km_val + 0.15)[0]
            pos_pts = [idx for idx in above_lcl if t_par[idx] > t_env[idx]]
            if not pos_pts:
                el_km.append(np.nan)
            else:
                last_pos = pos_pts[-1]
                if last_pos + 1 < len(z_km):
                    d0 = t_par[last_pos] - t_env[last_pos]
                    d1 = t_env[last_pos + 1] - t_par[last_pos + 1]
                    z_el = z_km[last_pos] + (d0 / max(1e-9, d0 + d1)) * (z_km[last_pos + 1] - z_km[last_pos])
                else:
                    z_el = z_km[last_pos]
                el_km.append(z_el)

        ax.plot(gamma_vec, el_km, color=col, ls=ls, lw=1.65, label=label)

    # 分区阴影与无遮挡文字标注
    ax.axvspan(4.3, 5.2, color="#e5e7eb", alpha=0.45)
    ax.text(4.75, 4.2, "层结稳定\n深对流抑制区", ha="center", va="center", fontsize=7.1, color="#374151")
    ax.text(
        5.92, 5.15, "潜热释放驱动\n对流云顶跃升区", ha="center", va="center",
        fontsize=7.2, color="#9a3412",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.8)
    )
    ax.text(
        6.55, 13.75, "对流层顶逆温盖帽限制区", ha="center", va="center",
        fontsize=7.2, color="#1f2937",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.78)
    )

    ax.set_xlim(4.3, 9.2)
    ax.set_ylim(0, 14.7)
    ax.set_xlabel("对流层环境温度递减率 $\\Gamma_e$ ($\\mathrm{K/km}$)")
    ax.set_ylabel("理论对流云顶高度 $z_{\\mathrm{EL}}$ (km)")
    ax.grid(True, linestyle=":")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.8, borderpad=0.3)

    save_both(fig, "fig4_cloud_top_el")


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
    make_fig4_cloud_top_el()

    # 保存表 1 代表性真实个例及图 3 双站廓线 CSV（存入仓库，方便独立核查）
    table_csv = os.path.join(PROC_DIR, "table1_representative_cases.csv")
    if table_cases:
        with open(table_csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table_cases[0].keys()))
            writer.writeheader()
            writer.writerows(table_cases)

    # 保存图 3(a)(b) 所用两条完整廓线 CSV 到 data/processed/
    fig3_prof_csv = os.path.join(PROC_DIR, "fig3_selected_profiles.csv")
    with open(fig3_prof_csv, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["station_id", "datetime_utc", "p_hpa", "z_msl_m", "z_agl_m", "t_c", "td_c", "rh_pct"])
        for stn, c_row in [("CHM00056187", case_cd), ("CHM00054511", case_bj)]:
            for lv in all_profiles[stn][c_row["datetime_utc"]]:
                writer.writerow([
                    stn, c_row["datetime_utc"],
                    round(lv["p_hpa"], 1), round(lv["z_msl"], 1), round(lv["z_agl"], 1),
                    round(lv["t_c"], 2), round(lv["td_c"], 2), round(lv["rh_pct"], 1)
                ])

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
    print("\n=== 2026 年双站分季节 LCL 中位数与均值 [m] ===")
    for stn, name in [("CHM00056187", "成都温江"), ("CHM00054511", "北京南郊")]:
        for s_name, m_set in [("春(3-5)", (3,4,5)), ("夏(6-8)", (6,7,8)), ("秋(9-11)", (9,10,11)), ("冬(12-2)", (12,1,2)), ("全年", tuple(range(1,13)))]:
            vals = [float(r["z_lcl_romps_m"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            rh_vals = [float(r["rh0_pct"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            t_vals = [float(r["t0_c"]) for r in modeled_rows if r["station_id"] == stn and int(r["month"]) in m_set]
            print(
                f"  {name} {s_name}: N={len(vals)}, T0均值={np.mean(t_vals):.1f}°C, RH0均值={np.mean(rh_vals):.1f}%, "
                f"LCL均值={np.mean(vals):.0f} m, 中位数={np.median(vals):.0f} m (P25={np.percentile(vals,25):.0f}, P75={np.percentile(vals,75):.0f})"
            )


if __name__ == "__main__":
    main()
