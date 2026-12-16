#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
02_thermo_model.py
一维准静态湿空气绝热抬升热力学模型（1D Moist-Air Adiabatic Parcel Model）

核心物理基础（《热工基础》/《工程热力学》第一性原理）：
1. 未饱和湿空气视为干空气与水蒸气的理想气体混合物（道尔顿分压定律 p = p_d + e）；
2. 未凝结抬升阶段满足绝热膨胀方程与含湿量（水汽混合比 r_v、摩尔分数 x_v）守恒，
   水蒸气分压随总压成比例下降 e(p) = x_v * p = e_0 * (p / p_0)；
3. 计入水蒸气与液态水定压比热容差引起的汽化潜热温度依赖性（Rankine-Kirchhoff 方程）：
   L_v(T) = L_v0 + (c_pv - c_l) * (T - T_ref)，积分 Clausius-Clapeyron 方程求饱和水蒸气压 e_s(T)；
4. 同时实现数值积分求解器、Romps (2017) Lambert W 精确解析解、Bolton (1980) 经验解与 Espy 线性公式；
5. 越过抬升凝结高度（LCL，理论对流云底）后计入相变潜热释放源项 -L_v dr_s，沿湿绝热线积分，
   并在两段式环境大气（对流层 + 对流层顶稳定层）或实测探空廓线中求解未稀释气块虚温浮力归零的准静态浮力平衡高度（EL）。
"""

import csv
import json
import math
import os
import numpy as np
from scipy.special import lambertw

# ==================== 国际标准热物性常数 ====================
R_D = 287.05        # 干空气比气体常数 [J/(kg·K)]
R_V = 461.52        # 水蒸气比气体常数 [J/(kg·K)]
EPS = R_D / R_V     # 分子量之比 M_v / M_d ≈ 0.62197
C_PD = 1005.0       # 干空气定压比热容 [J/(kg·K)]
C_PV = 1870.0       # 水蒸气定压比热容 [J/(kg·K)]
C_L = 4190.0        # 液态水比热容 [J/(kg·K)]
C_I = 2106.0        # 冰定压比热容 [J/(kg·K)]
T_REF = 273.16      # 水三相点参考温度 [K]
E_REF = 611.657     # 三相点饱和水蒸气压 [Pa]
L_V0 = 2.501e6      # T_REF 处汽化潜热 [J/kg]
L_S0 = 2.834e6      # T_REF 处升华潜热 [J/kg]
G_0 = 9.80665       # 标准重力加速度 [m/s^2]

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")


def latent_heat_vaporization(temp_k: float) -> float:
    """汽化潜热随温度的线性关系 L_v(T) = L_v0 + (c_pv - c_l)(T - T_ref) [J/kg]"""
    return L_V0 + (C_PV - C_L) * (temp_k - T_REF)


def saturation_vapor_pressure(temp_k):
    """
    变潜热 Clausius-Clapeyron 方程精确积分（Rankine-Kirchhoff 方程）[Pa]
    支持标量或 numpy 数组。
    """
    e0v = L_V0 - (C_PV - C_L) * T_REF  # 等效 0 K 外推内能项 > 0
    alpha = e0v / R_V
    beta = (C_PV - C_L) / R_V
    return E_REF * np.power(temp_k / T_REF, beta) * np.exp(alpha * (1.0 / T_REF - 1.0 / temp_k))


def dewpoint_from_vapor_pressure(e_pa: float, t_guess_k: float = 285.0) -> float:
    """由水蒸气分压 e [Pa] 牛顿迭代精确反求露点温度 T_d [K]"""
    e_pa = max(1e-3, float(e_pa))
    td = float(t_guess_k)
    for _ in range(12):
        es = float(saturation_vapor_pressure(td))
        lv = latent_heat_vaporization(td)
        f_val = es - e_pa
        if abs(f_val) < 1e-5:
            break
        df_val = es * lv / (R_V * td * td)
        td -= f_val / df_val
    return td


def moist_air_properties(p_pa: float, temp_k: float, rh_frac: float):
    """
    计算湿空气初始状态参数：
    返回 (e_0 [Pa], r_v [kg/kg 含湿量/混合比], q [kg/kg 比湿], R_m [J/(kg·K)], c_pm [J/(kg·K)], T_d0 [K])
    """
    rh_clamped = min(1.0, max(1e-4, float(rh_frac)))
    es0 = float(saturation_vapor_pressure(temp_k))
    e0 = rh_clamped * es0
    # 含湿量 d (气象称水汽混合比 r_v): 每 kg 干空气所含水蒸气质量
    r_v = EPS * e0 / max(1.0, p_pa - e0)
    # 比湿 q: 每 kg 湿空气所含水蒸气质量
    q = r_v / (1.0 + r_v)
    r_m = (1.0 - q) * R_D + q * R_V
    c_pm = (1.0 - q) * C_PD + q * C_PV
    td0 = dewpoint_from_vapor_pressure(e0, temp_k)
    return e0, r_v, q, r_m, c_pm, td0


def lcl_romps2017_exact(p0_pa: float, temp0_k: float, rh0_frac: float):
    """
    Romps (2017, JAS) 基于 Lambert W_{-1} 分支的抬升凝结高度精确解析解。
    返回: (z_lcl_m, t_lcl_k, p_lcl_pa)
    """
    rh = min(1.0, max(1e-4, float(rh0_frac)))
    if rh >= 0.999999:
        return 0.0, float(temp0_k), float(p0_pa)

    _, _, _, r_m, c_pm, _ = moist_air_properties(p0_pa, temp0_k, rh)
    a = c_pm / r_m + (C_L - C_PV) / R_V
    b = -(L_V0 + (C_L - C_PV) * T_REF) / (R_V * temp0_k)
    c = b / a

    arg = (rh ** (1.0 / a)) * c * math.exp(c)
    # W_{-1}(x) 定义域为 [-1/e, 0)，用 max 防止极端浮点舍入低于 -1/e
    arg = min(-1e-15, max(arg, -1.0 / math.e + 1e-15))
    w_val = float(np.real(lambertw(arg, k=-1)))

    t_lcl = (c / w_val) * temp0_k
    p_lcl = p0_pa * ((t_lcl / temp0_k) ** (c_pm / r_m))
    z_lcl = (c_pm / G_0) * (temp0_k - t_lcl)
    return z_lcl, t_lcl, p_lcl


def lcl_numerical_first_law(p0_pa: float, temp0_k: float, rh0_frac: float, dz_m: float = 1.0):
    """
    直接基于《热工基础》第一性原理步进积分求解 LCL：
    - 热力学第一定律绝热膨胀 + 静力平衡: dT/dz = -g / c_pm, dp/p = (c_pm / R_m) dT / T
    - 含湿量守恒 -> 水蒸气摩尔分数 x_v = e_0 / p_0 守恒 -> e(z) = x_v * p(z)
    - 判据: e(z) >= e_s(T(z))，并在交点处做线性插值精确到亚米级。
    """
    rh = min(1.0, max(1e-4, float(rh0_frac)))
    if rh >= 0.999999:
        return 0.0, float(temp0_k), float(p0_pa)

    e0, _, _, r_m, c_pm, _ = moist_air_properties(p0_pa, temp0_k, rh)
    x_v = e0 / p0_pa
    gamma_d = G_0 / c_pm  # [K/m]

    z_prev = 0.0
    t_prev = float(temp0_k)
    p_prev = float(p0_pa)
    diff_prev = x_v * p_prev - float(saturation_vapor_pressure(t_prev))  # < 0

    z = 0.0
    while z < 15000.0:
        z += dz_m
        t_cur = temp0_k - gamma_d * z
        if t_cur <= 150.0:
            break
        p_cur = p0_pa * ((t_cur / temp0_k) ** (c_pm / r_m))
        e_cur = x_v * p_cur
        es_cur = float(saturation_vapor_pressure(t_cur))
        diff_cur = e_cur - es_cur
        if diff_cur >= 0.0:
            frac = -diff_prev / max(1e-12, diff_cur - diff_prev)
            z_lcl = z_prev + frac * (z - z_prev)
            t_lcl = temp0_k - gamma_d * z_lcl
            p_lcl = p0_pa * ((t_lcl / temp0_k) ** (c_pm / r_m))
            return z_lcl, t_lcl, p_lcl
        z_prev, t_prev, p_prev, diff_prev = z, t_cur, p_cur, diff_cur

    return z, t_prev, p_prev


def lcl_espy_approx(temp0_c: float, td0_c: float) -> float:
    """经典 Espy 工程经验公式: z_LCL ≈ 125 * (T_0 - T_d0) [m]"""
    return max(0.0, 125.0 * (temp0_c - td0_c))


def lcl_bolton1980(p0_pa: float, temp0_k: float, rh0_frac: float) -> float:
    """Bolton (1980, MWR) 气象业务经验公式"""
    rh = min(100.0, max(0.1, float(rh0_frac) * 100.0))
    t_lcl = 1.0 / (1.0 / (temp0_k - 55.0) - math.log(rh / 100.0) / 2840.0) + 55.0
    _, _, _, _, c_pm, _ = moist_air_properties(p0_pa, temp0_k, rh0_frac)
    return max(0.0, (c_pm / G_0) * (temp0_k - t_lcl))


def ldl_ice_romps_exact(p0_pa: float, temp0_k: float, rh0_water_frac: float):
    """
    相对冰面饱和的理论抬升凝华高度解析解（Lifting Deposition Level, LDL；Romps 2017, JAS, Eq. 23）。
    仅当液态水抬升凝结温度 T_LCL < 0 °C (273.15 K) 时具有热力学相变对照意义；
    输入 rh0_water_frac 为常规相对液态水饱和的初始相对湿度。
    返回: (z_ldl_ice_m, t_ldl_ice_k, p_ldl_ice_pa)
    """
    e0, _, _, r_m, c_pm, _ = moist_air_properties(p0_pa, temp0_k, rh0_water_frac)
    alpha_i = (L_S0 - (C_PV - C_I) * T_REF) / R_V
    beta_i = (C_PV - C_I) / R_V
    esi0 = E_REF * ((temp0_k / T_REF) ** beta_i) * math.exp(alpha_i * (1.0 / T_REF - 1.0 / temp0_k))
    rhi0 = min(1.0, max(1e-4, e0 / max(1e-6, esi0)))
    if rhi0 >= 0.999999:
        return 0.0, float(temp0_k), float(p0_pa)

    a_i = c_pm / r_m + (C_I - C_PV) / R_V
    b_i = -(L_S0 + (C_I - C_PV) * T_REF) / (R_V * temp0_k)
    c_i = b_i / a_i
    arg = (rhi0 ** (1.0 / a_i)) * c_i * math.exp(c_i)
    arg = min(-1e-15, max(arg, -1.0 / math.e + 1e-15))
    w_val = float(np.real(lambertw(arg, k=-1)))

    t_ldl_i = (c_i / w_val) * temp0_k
    p_ldl_i = p0_pa * ((t_ldl_i / temp0_k) ** (c_pm / r_m))
    z_ldl_i = (c_pm / G_0) * (temp0_k - t_ldl_i)
    return z_ldl_i, t_ldl_i, p_ldl_i


def dtdp_moist_pseudoadiabatic(temp_k: float, p_pa: float) -> float:
    """
    气压坐标下精确假绝热温度斜率 (dT/dp)_m [K/Pa]：
    由式 (8) (c_pd + r_s c_pv) dT - (1 + r_s) v_m dp + L_v(T) dr_s = 0 严格导出，
    其中 (1 + r_s) v_m = (1 + r_s / eps) * R_d * T / p，
    (dr_s / dp)_T = -r_s * (1 + r_s / eps) / p，分子保留完整 (1 + r_s / eps) 精确因子。
    """
    es_loc = min(0.95 * p_pa, float(saturation_vapor_pressure(temp_k)))
    rs_loc = EPS * es_loc / max(1.0, p_pa - es_loc)
    lv_loc = latent_heat_vaporization(temp_k)
    num_loc = (1.0 + rs_loc / EPS) * (R_D * temp_k + lv_loc * rs_loc)
    den_loc = p_pa * (
        C_PD + rs_loc * C_PV + (lv_loc * lv_loc * rs_loc * (EPS + rs_loc)) / (R_D * temp_k * temp_k)
    )
    return num_loc / den_loc


def moist_adiabatic_lapse_rate(temp_k: float, p_pa: float) -> float:
    """
    高度坐标下饱和湿空气假绝热温度递减率 Gamma_m = -dT/dz [K/m]
    由式 (8) 结合饱和气柱静力平衡 dp = -rho_m g dz 导出（保留分子 (1 + r_s) 因子）。
    """
    es = min(0.95 * p_pa, float(saturation_vapor_pressure(temp_k)))
    r_s = EPS * es / max(1.0, p_pa - es)
    lv = latent_heat_vaporization(temp_k)
    num = (1.0 + r_s) * (1.0 + (lv * r_s) / (R_D * temp_k))
    den = C_PD + r_s * C_PV + (lv * lv * r_s * (EPS + r_s)) / (R_D * temp_k * temp_k)
    return G_0 * num / den


def virtual_temperature(temp_k: float, p_pa: float, e_pa: float) -> float:
    """虚温 T_v [K]，用于精确计入水蒸气分子量小于干空气引起的密度浮力修正"""
    return temp_k / max(0.2, 1.0 - (e_pa / max(1.0, p_pa)) * (1.0 - EPS))


def diagnose_convective_buoyancy(
    z_grid: np.ndarray,
    buoy_dt: np.ndarray,
    tv_env: np.ndarray,
    z_lcl: float,
    dz_m: float,
    min_offset_m: float = 150.0,
    min_cape_j_kg: float = 1.0,
):
    """
    准静态无动量假设下的首个连续正浮力层与真实零浮力平衡高度（EL）诊断：
    1. 从云底上方 (z_lcl + min_offset_m) 出发定位第一个连续正浮力层段 segments[0]；
       严禁跨越中间负浮力阻隔层去寻找更高层的后续正浮力区段：
       若首个正浮力层段 segments[0] 的 CAPE < min_cape_j_kg (1 J/kg)，直接终止并置 z_el = None、
       标记 el_status = "subthreshold_positive_buoyancy"；
    2. 严格区分真实零浮力交点与计算域上界截断：
       - 仅当 last_pos + 1 < n 且 buoy_dt[last_pos + 1] <= 0.0 时线性插值求得真实 z_el，标记 el_status = "resolved"；
       - 若到达积分上界仍保持正浮力，则置 z_el = None，标记 el_status = "top_censored"，绝不把网格上界当作 EL。
    返回: (z_lfc, z_el, seg_cape, el_status)
    """
    if z_lcl is None:
        return None, None, 0.0, "no_lcl"
    n = len(z_grid)
    start_idx = max(1, int((z_lcl + min_offset_m) // dz_m))
    pos_idx = np.where(buoy_dt[start_idx:] > 0.0)[0] + start_idx
    if len(pos_idx) == 0:
        return None, None, 0.0, "no_positive_buoyancy"

    splits = np.where(np.diff(pos_idx) > 1)[0] + 1
    segments = np.split(pos_idx, splits)

    first_seg = segments[0]
    first_cape = float(np.sum(G_0 * (buoy_dt[first_seg] / tv_env[first_seg]) * dz_m))
    first_pos = int(first_seg[0])
    last_pos = int(first_seg[-1])

    if first_pos > 0 and buoy_dt[first_pos - 1] <= 0.0:
        frac0 = -buoy_dt[first_pos - 1] / max(1e-9, buoy_dt[first_pos] - buoy_dt[first_pos - 1])
        z_lfc = float(z_grid[first_pos - 1] + max(0.0, min(1.0, frac0)) * dz_m)
    else:
        z_lfc = float(z_lcl)

    if first_cape < min_cape_j_kg:
        return z_lfc, None, first_cape, "subthreshold_positive_buoyancy"

    if last_pos + 1 < n and buoy_dt[last_pos + 1] <= 0.0:
        frac1 = buoy_dt[last_pos] / max(1e-9, buoy_dt[last_pos] - buoy_dt[last_pos + 1])
        z_el = float(z_grid[last_pos] + max(0.0, min(1.0, frac1)) * dz_m)
        return z_lfc, z_el, first_cape, "resolved"

    return z_lfc, None, first_cape, "top_censored"


def integrate_parcel_profile(
    z_grid: np.ndarray,
    p_env: np.ndarray,
    t_parcel0_k: float,
    rh0_frac: float,
    compute_dewpoint: bool = True,
):
    """
    在给定环境气压廓线 (z_grid, p_env) 上统一积分气块绝热抬升轨迹（全库唯一气块积分内核）：
    - 饱和前：Poisson 干绝热降温 + 摩尔分数守恒 e(p) = x_v0 * p；
    - 穿越 LCL 步：采用亚步长线性插值定位 LCL (z_lcl, t_lcl, p_lcl)，剩余亚步长转入二阶 Runge-Kutta 湿绝热积分；
    - 饱和后：采用含完整 (1 + r_s/eps) 因子的 dtdp_moist_pseudoadiabatic 二阶 Runge-Kutta 积分。
    """
    n = len(z_grid)
    p0_pa = float(p_env[0])
    e0, r_v0, _, r_m, c_pm, td0_k = moist_air_properties(p0_pa, t_parcel0_k, rh0_frac)
    x_v0 = e0 / p0_pa

    t_parcel = np.zeros(n)
    td_parcel = np.zeros(n) if compute_dewpoint else None
    tv_parcel = np.zeros(n)

    t_parcel[0] = t_parcel0_k
    if compute_dewpoint:
        td_parcel[0] = td0_k
    tv_parcel[0] = virtual_temperature(t_parcel0_k, p0_pa, e0)

    saturated = (rh0_frac >= 0.9999)
    z_lcl = float(z_grid[0]) if saturated else None
    t_lcl = float(t_parcel0_k) if saturated else None

    for i in range(1, n):
        p_prev, p_cur = float(p_env[i - 1]), float(p_env[i])
        dp = p_cur - p_prev
        tp_prev = float(t_parcel[i - 1])

        if not saturated:
            tp_dry = tp_prev * ((p_cur / p_prev) ** (r_m / c_pm))
            e_cur = x_v0 * p_cur
            es_cur = float(saturation_vapor_pressure(tp_dry))
            if e_cur >= es_cur:
                e_prev = x_v0 * p_prev
                es_prev = float(saturation_vapor_pressure(tp_prev))
                d0 = e_prev - es_prev
                d1 = e_cur - es_cur
                frac = max(0.0, min(1.0, -d0 / max(1e-12, d1 - d0)))
                z_lcl = float(z_grid[i - 1] + frac * (z_grid[i] - z_grid[i - 1]))
                t_lcl = float(tp_prev + frac * (tp_dry - tp_prev))
                p_lcl = float(p_prev + frac * dp)
                dp_rem = p_cur - p_lcl
                k1 = dtdp_moist_pseudoadiabatic(t_lcl, p_lcl)
                k2 = dtdp_moist_pseudoadiabatic(t_lcl + 0.5 * dp_rem * k1, 0.5 * (p_lcl + p_cur))
                tp_cur = t_lcl + dp_rem * k2
                saturated = True
                es_sat = min(0.95 * p_cur, float(saturation_vapor_pressure(tp_cur)))
                if compute_dewpoint:
                    td_parcel[i] = tp_cur
                tv_parcel[i] = virtual_temperature(tp_cur, p_cur, es_sat)
            else:
                tp_cur = tp_dry
                if compute_dewpoint:
                    td_parcel[i] = dewpoint_from_vapor_pressure(e_cur, td_parcel[i - 1])
                tv_parcel[i] = virtual_temperature(tp_cur, p_cur, e_cur)
            t_parcel[i] = tp_cur
        else:
            k1 = dtdp_moist_pseudoadiabatic(tp_prev, p_prev)
            k2 = dtdp_moist_pseudoadiabatic(tp_prev + 0.5 * dp * k1, 0.5 * (p_prev + p_cur))
            tp_cur = tp_prev + dp * k2
            es_sat = min(0.95 * p_cur, float(saturation_vapor_pressure(tp_cur)))
            t_parcel[i] = tp_cur
            if compute_dewpoint:
                td_parcel[i] = tp_cur
            tv_parcel[i] = virtual_temperature(tp_cur, p_cur, es_sat)

    return {
        "t_parcel_k": t_parcel,
        "td_parcel_k": td_parcel,
        "tv_parcel_k": tv_parcel,
        "z_lcl_m": z_lcl,
        "t_lcl_k": t_lcl,
        "r_v0": r_v0,
    }


def integrate_two_layer_parcel(
    p0_pa: float,
    temp0_k: float,
    rh0_frac: float,
    gamma_e_k_km: float = 6.5,
    z_trop_m: float = 11500.0,
    gamma_strat_k_km: float = -2.0,
    env_rh_frac: float = 0.50,
    z_max_m: float = 15500.0,
    dz_m: float = 10.0,
    t_parcel0_k: float = None,
):
    """
    在两段式静力自洽环境大气（地表环境基温 temp0_k，0 ~ z_trop 线性递减率 Gamma_e，
    z_trop 以上平流层逆温 Gamma_strat）中，调用统一积分器 integrate_parcel_profile 求解气块
    从干绝热抬升 -> LCL（云底） -> 湿绝热潜热释放 -> EL（虚温浮力平衡云顶）全过程。
    """
    if t_parcel0_k is None:
        t_parcel0_k = temp0_k

    z_grid = np.arange(0.0, z_max_m + dz_m, dz_m)
    n = len(z_grid)

    t_env = np.zeros(n)
    p_env = np.zeros(n)
    tv_env = np.zeros(n)

    # 1. 构建严格基于环境基温 temp0_k 与环境虚温 tv_env 的静力平衡气压场
    t_env[0] = temp0_k
    p_env[0] = p0_pa
    e_env0 = env_rh_frac * float(saturation_vapor_pressure(t_env[0]))
    tv_env[0] = virtual_temperature(t_env[0], p_env[0], e_env0)

    gamma_e = gamma_e_k_km / 1000.0
    gamma_s = gamma_strat_k_km / 1000.0
    t_trop = temp0_k - gamma_e * z_trop_m

    for i in range(1, n):
        z = z_grid[i]
        if z <= z_trop_m:
            t_env[i] = temp0_k - gamma_e * z
        else:
            t_env[i] = t_trop - gamma_s * (z - z_trop_m)
        e_ei = env_rh_frac * float(saturation_vapor_pressure(t_env[i]))
        tv_guess = virtual_temperature(t_env[i], p_env[i - 1], e_ei)
        tv_bar = 0.5 * (tv_env[i - 1] + tv_guess)
        p_env[i] = p_env[i - 1] * math.exp(-G_0 * dz_m / (R_D * tv_bar))
        tv_env[i] = virtual_temperature(t_env[i], p_env[i], e_ei)

    # 2. 调用统一气块轨迹积分器
    par = integrate_parcel_profile(z_grid, p_env, t_parcel0_k, rh0_frac, compute_dewpoint=True)
    t_parcel = par["t_parcel_k"]
    td_parcel = par["td_parcel_k"]
    tv_parcel = par["tv_parcel_k"]
    z_lcl = par["z_lcl_m"]
    t_lcl = par["t_lcl_k"]
    r_v0 = par["r_v0"]

    # 3. 严格依据虚温差 B_T = T_vp - T_ve 诊断首个连续可达正浮力区 [LFC, EL] 及解析状态
    buoy_dt = tv_parcel - tv_env
    z_lfc, z_el, cape, el_status = diagnose_convective_buoyancy(
        z_grid, buoy_dt, tv_env, z_lcl, dz_m, min_offset_m=150.0, min_cape_j_kg=1.0
    )

    return {
        "z_m": z_grid,
        "p_hpa": p_env / 100.0,
        "t_env_c": t_env - 273.15,
        "t_parcel_c": t_parcel - 273.15,
        "td_parcel_c": td_parcel - 273.15,
        "tv_env_c": tv_env - 273.15,
        "tv_parcel_c": tv_parcel - 273.15,
        "r_v0_g_kg": r_v0 * 1000.0,
        "z_lcl_m": z_lcl,
        "t_lcl_c": (t_lcl - 273.15) if t_lcl is not None else None,
        "z_lfc_m": z_lfc,
        "z_el_m": z_el,
        "el_status": el_status,
        "cape_j_kg": cape,
    }


def diagnose_sounding_parcel(levels: list):
    """在真实 IGRA 探空廓线上调用统一积分器积分地表气块湿绝热抬升，返回 LCL（及零下冰面 LDL 对照）、可达 EL 与状态标记"""
    sfc = levels[0]
    p0_pa = sfc["p_pa"]
    t0_k = sfc["t_c"] + 273.15
    rh0_frac = sfc["rh_pct"] / 100.0

    z_lcl_romps, t_lcl_k, _ = lcl_romps2017_exact(p0_pa, t0_k, rh0_frac)
    if t_lcl_k < 273.15:
        z_ldl_ice, _, _ = ldl_ice_romps_exact(p0_pa, t0_k, rh0_frac)
        z_ldl_ice_out = round(z_ldl_ice, 1)
    else:
        z_ldl_ice_out = None
    z_lcl_num, _, _ = lcl_numerical_first_law(p0_pa, t0_k, rh0_frac, dz_m=1.0)
    z_lcl_espy = lcl_espy_approx(sfc["t_c"], sfc["td_c"])
    z_lcl_bolton = lcl_bolton1980(p0_pa, t0_k, rh0_frac)

    # 在真实探空气压网格上积分湿绝热气块（积分上限取 min(22 km, 探空最高点)，覆盖盛夏副热带对流层顶，且绝不将上界充作 EL）
    z_obs = np.array([lv["z_agl"] for lv in levels], dtype=float)
    p_obs = np.array([lv["p_pa"] for lv in levels], dtype=float)
    t_obs = np.array([lv["t_c"] + 273.15 for lv in levels], dtype=float)
    rh_obs = np.array([lv["rh_pct"] / 100.0 for lv in levels], dtype=float)

    z_top = min(22000.0, float(z_obs[-1]))
    if z_top < 3000.0:
        return {
            "z_lcl_romps_m": round(z_lcl_romps, 1),
            "t_lcl_romps_c": round(t_lcl_k - 273.15, 2),
            "z_ldl_ice_m": z_ldl_ice_out,
            "z_lcl_num_m": round(z_lcl_num, 1),
            "z_lcl_espy_m": round(z_lcl_espy, 1),
            "z_lcl_bolton_m": round(z_lcl_bolton, 1),
            "z_lfc_obs_m": None,
            "z_el_obs_m": None,
            "el_status": "short_profile",
            "cape_obs_j_kg": 0.0,
            "cin_obs_j_kg": 0.0,
        }

    dz = 20.0
    z_g = np.arange(0.0, z_top, dz)
    t_e = np.interp(z_g, z_obs, t_obs)
    ln_p = np.interp(z_g, z_obs, np.log(p_obs))
    p_e = np.exp(ln_p)
    rh_e = np.interp(z_g, z_obs, rh_obs)

    tv_e = np.array([
        virtual_temperature(t_e[k], p_e[k], rh_e[k] * float(saturation_vapor_pressure(t_e[k])))
        for k in range(len(z_g))
    ])

    par = integrate_parcel_profile(z_g, p_e, t0_k, rh0_frac, compute_dewpoint=False)
    buoy = par["tv_parcel_k"] - tv_e
    z_lfc_obs, z_el_obs, cape_obs, el_status = diagnose_convective_buoyancy(
        z_g, buoy, tv_e, z_lcl_romps, dz, min_offset_m=150.0, min_cape_j_kg=1.0
    )
    cin_obs = 0.0
    if z_lfc_obs is not None:
        mask_cin = (z_g <= z_lfc_obs) & (buoy < 0.0)
        cin_obs = float(-np.sum(G_0 * (buoy[mask_cin] / tv_e[mask_cin]) * dz))

    return {
        "z_lcl_romps_m": round(z_lcl_romps, 1),
        "t_lcl_romps_c": round(t_lcl_k - 273.15, 2),
        "z_ldl_ice_m": z_ldl_ice_out,
        "z_lcl_num_m": round(z_lcl_num, 1),
        "z_lcl_espy_m": round(z_lcl_espy, 1),
        "z_lcl_bolton_m": round(z_lcl_bolton, 1),
        "z_lfc_obs_m": round(z_lfc_obs, 1) if z_lfc_obs is not None else None,
        "z_el_obs_m": round(z_el_obs, 1) if z_el_obs is not None else None,
        "el_status": el_status,
        "cape_obs_j_kg": round(cape_obs, 1),
        "cin_obs_j_kg": round(cin_obs, 1),
    }


def verify_numerical_vs_romps():
    """网格交叉检验：数值一阶步进解 vs Romps (2017) Lambert W 精确解析解"""
    diffs = []
    espy_diffs = []
    for t_c in np.linspace(-15.0, 38.0, 12):
        for rh_pct in np.linspace(15.0, 95.0, 17):
            p0 = 100000.0
            tk = t_c + 273.15
            rh = rh_pct / 100.0
            z_romps, _, _ = lcl_romps2017_exact(p0, tk, rh)
            z_num, _, _ = lcl_numerical_first_law(p0, tk, rh, dz_m=0.5)
            _, _, _, _, _, td0_k = moist_air_properties(p0, tk, rh)
            z_espy = lcl_espy_approx(t_c, td0_k - 273.15)
            diffs.append(abs(z_num - z_romps))
            espy_diffs.append(z_espy - z_romps)

    print("=== 数值求解器与解析解一致性检验 (204 组温湿度工况, p0=1000 hPa, T0 in [-15, 38] °C, RH0 in [15%, 95%]) ===")
    print(
        f"  第一性原理步进数值解 vs Romps (2017) Lambert W 解析解: "
        f"最大绝对偏差 = {max(diffs):.2e} m, 平均绝对偏差 = {np.mean(diffs):.2e} m"
    )
    print(f"  Espy 线性经验公式 vs Romps (2017) 精确解析解: 偏差范围 = [{min(espy_diffs):.1f} m, +{max(espy_diffs):.1f} m]")


def run_batch_on_soundings():
    summary_csv = os.path.join(PROC_DIR, "soundings_2026_summary.csv")
    profiles_json = os.path.join(PROC_DIR, "profiles_2026.json")
    if not (os.path.exists(summary_csv) and os.path.exists(profiles_json)):
        print("Processed sounding files not found yet. Run `python scripts/01_fetch_data.py` first.")
        return

    with open(profiles_json, "r", encoding="utf-8") as f:
        all_profiles = json.load(f)

    rows = []
    with open(summary_csv, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            stn = row["station_id"]
            dt_key = row["datetime_utc"]
            levels = all_profiles[stn][dt_key]
            diag = diagnose_sounding_parcel(levels)
            row.update(diag)
            rows.append(row)

    out_csv = os.path.join(PROC_DIR, "soundings_2026_modeled.csv")
    fieldnames = list(rows[0].keys())
    with open(out_csv, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    espy_all_err = np.array([float(r["z_lcl_espy_m"]) - float(r["z_lcl_romps_m"]) for r in rows])
    bolt_all_err = np.array([float(r["z_lcl_bolton_m"]) - float(r["z_lcl_romps_m"]) for r in rows])
    print(f"\n=== 2026 年实测探空模型计算汇总 ({len(rows)} 条探空记录) ===")
    print(
        f"  全样本经验公式误差 vs Romps(2017): Espy 范围=[{espy_all_err.min():.1f}, +{espy_all_err.max():.1f}] m (MAE={np.mean(np.abs(espy_all_err)):.1f} m) | "
        f"Bolton(1980) 范围=[{bolt_all_err.min():.1f}, +{bolt_all_err.max():.1f}] m (MAE={np.mean(np.abs(bolt_all_err)):.1f} m)"
    )
    for stn, label in [("CHM00056187", "成都温江"), ("CHM00054511", "北京南郊")]:
        sub = [r for r in rows if r["station_id"] == stn]
        lcls = np.array([float(r["z_lcl_romps_m"]) for r in sub])
        winter = np.array([float(r["z_lcl_romps_m"]) for r in sub if int(r["month"]) in (12, 1, 2)])
        summer = np.array([float(r["z_lcl_romps_m"]) for r in sub if int(r["month"]) in (6, 7, 8)])
        els = np.array([float(r["z_el_obs_m"]) for r in sub if r["el_status"] == "resolved" and r["z_el_obs_m"] not in (None, "", "None")])
        n_cens = sum(1 for r in sub if r["el_status"] == "top_censored")
        print(
            f"  [{stn} {label}] 观测期(01-01..12-12) LCL: 均值={np.mean(lcls):.0f} m, 中位数={np.median(lcls):.0f} m (IQR: {np.percentile(lcls,25):.0f}~{np.percentile(lcls,75):.0f} m) | "
            f"冬季中位数={np.median(winter):.0f} m, 夏季中位数={np.median(summer):.0f} m | "
            f"真实解析可达 EL 样本={len(els)} 次 (平均可达 EL={np.mean(els) if len(els) else 0:.0f} m, 探空顶截断未归零={n_cens} 次)"
        )

        # 对存在低中层云 (METAR 报告最低云底 <= 3500 m 且为 SCT/BKN/OVC) 的配对误差统计 (含全部样本与无低空逆温子集)
        for tag_sub, require_no_inv in [("全部中低云(SCT/BKN/OVC<=3.5km)", False), ("无低空逆温中低云(SCT/BKN/OVC<=3.5km)", True)]:
            low_cloud_metar = [
                (float(r["z_lcl_romps_m"]), float(r["metar_lowest_m"]))
                for r in sub
                if r["metar_lowest_m"] not in (None, "")
                and r["metar_lowest_cov"] in ("SCT", "BKN", "OVC")
                and float(r["metar_lowest_m"]) <= 3500.0
                and ((not require_no_inv) or int(r["has_low_inv"]) == 0)
            ]
            if low_cloud_metar:
                arr_m = np.array(low_cloud_metar)
                dif = arr_m[:, 0] - arr_m[:, 1]
                bias = float(np.mean(dif))
                sd = float(np.std(dif, ddof=1)) if len(dif) > 1 else 0.0
                mae = float(np.mean(np.abs(dif)))
                rmse = float(np.sqrt(np.mean(dif ** 2)))
                corr = float(np.corrcoef(arr_m[:, 0], arr_m[:, 1])[0, 1]) if len(arr_m) > 2 else float("nan")
                print(
                    f"    -> {tag_sub} (N={len(arr_m)}): r={corr:.3f}, "
                    f"Mean Bias={bias:+.0f}±{sd:.0f} m, MAE={mae:.0f} m, RMSE={rmse:.0f} m"
                )


if __name__ == "__main__":
    verify_numerical_vs_romps()
    run_batch_on_soundings()
