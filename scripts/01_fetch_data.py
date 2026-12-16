#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01_fetch_data.py
从公开权威数据库下载原始观测数据（或校验本地缓存）并生成 SHA-256 校验清单与预处理数据集：
1. NOAA NCEI Integrated Global Radiosonde Archive (IGRA v2.2, 2026-01-01 至 2026-12-12 常规探空廓线，含标准气压层与温湿显著层)：
   - CHM00056187: 成都温江站 (WMO 56187, 30.7500°N, 103.8667°E, 地面海拔 549.0 m；
     据 NOAA ISD / CMA 台站元数据 548~549 m 及 WMO 1991-2020 标准气候值档案气压表高度 555.0 m 核定)
   - CHM00054511: 北京南郊观象台 (WMO 54511, 39.9333°N, 116.2833°E, 地面海拔 34.0 m；
     直接由 IGRA v2.2 原始探空档案中 527 条 LVLTYP2=1 地表层实测位势高度 GPH=34 m 及 NOAA ISD 元数据核定)
2. Iowa Environmental Mesonet (IEM) 全球机场 ASOS/METAR 地面测云归档 (严格对齐 2026-01-01 00Z 至 2026-12-12 12Z 共 692 个标准时次)：
   - ZUUU: 成都双流国际机场 (距温江探空站约 18 km)
   - ZBAA: 北京首都国际机场 (距南郊观象台约 30 km)
"""

import csv
import hashlib
import io
import json
import math
import os
import shutil
import urllib.request
import zipfile
from datetime import datetime, timedelta, timezone

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(BASE_DIR, "data", "raw")
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")

# 物理常数 (用于缺测层位势高度静力学插补与温露差->相对湿度换算)
R_D = 287.05       # 干空气比气体常数 [J/(kg·K)]
R_V = 461.52       # 水蒸气比气体常数 [J/(kg·K)]
C_PV = 1870.0      # 水蒸气定压比热容 [J/(kg·K)]
C_L = 4190.0       # 液态水比热容 [J/(kg·K)]
C_I = 2106.0       # 冰定压比热容 [J/(kg·K)]
L_V0 = 2.501e6     # 273.16 K 时汽化潜热 [J/kg]
L_S0 = 2.834e6     # 273.16 K 时升华潜热 [J/kg]
T_REF = 273.16     # 三相点温度 [K]
E_REF = 611.657    # 三相点饱和水蒸气压 [Pa]
G_0 = 9.80665      # 标准重力加速度 [m/s^2]

# 严格对齐 IGRA v2.2 原始探空时间窗：2026-01-01 00:00 UTC 至 2026-12-12 12:00 UTC (共 692 个标准时次)
SYNOPTIC_START_KEY = (2026, 1, 1, 0)
SYNOPTIC_END_KEY = (2026, 12, 12, 12)

STATIONS = {
    "CHM00056187": {
        "name_zh": "成都温江",
        "name_en": "Chengdu Wenjiang",
        "lat": 30.7500,
        "lon": 103.8667,
        "elev_m": 549.0,
        "elev_source": "NOAA ISD / CMA WMO-56187 ground elevation (548-549 m; WMO 1991-2020 Normals barometer 555.0 m)",
        "airport": "ZUUU",
        "igra_url": "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-y2d/CHM00056187-data-beg2026.txt.zip",
    },
    "CHM00054511": {
        "name_zh": "北京南郊",
        "name_en": "Beijing Nanjiao",
        "lat": 39.9333,
        "lon": 116.2833,
        "elev_m": 34.0,
        "elev_source": "IGRA v2.2 GTS/BUFR LVLTYP2=1 reported surface GPH (34.0 m in 527/528 records) & NOAA ISD WMO-54511",
        "airport": "ZBAA",
        "igra_url": "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-y2d/CHM00054511-data-beg2026.txt.zip",
    },
}

FORMAT_URL = "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/doc/igra2-data-format.txt"


def saturation_vapor_pressure_pa(temp_k: float) -> float:
    """液面 Rankine-Kirchhoff 变潜热 Clausius-Clapeyron 精确饱和水蒸气压公式 (Romps, 2017)"""
    alpha = (L_V0 - (C_PV - C_L) * T_REF) / R_V
    beta = (C_PV - C_L) / R_V
    return E_REF * ((temp_k / T_REF) ** beta) * math.exp(alpha * (1.0 / T_REF - 1.0 / temp_k))


def saturation_vapor_pressure_ice_pa(temp_k: float) -> float:
    """冰面 Rankine-Kirchhoff 变升华潜热饱和水蒸气压公式 (用于 T < 0 °C 时 WR95 冰面相对湿度折算)"""
    alpha_i = (L_S0 - (C_PV - C_I) * T_REF) / R_V
    beta_i = (C_PV - C_I) / R_V
    return E_REF * ((temp_k / T_REF) ** beta_i) * math.exp(alpha_i * (1.0 / T_REF - 1.0 / temp_k))


def effective_wr95_rh_pct(t_c: float, rh_water_pct: float) -> float:
    """
    Wang & Rossow (1995) 有效相对湿度：
    T >= 0 °C 时采用相对液态水饱和蒸气压的 RH_w；
    T <  0 °C 时折算为相对冰面饱和蒸气压的 RH_i = RH_w * e_sw(T) / e_si(T)。
    """
    if t_c >= 0.0:
        return rh_water_pct
    tk = t_c + 273.15
    es_w = saturation_vapor_pressure_pa(tk)
    es_i = saturation_vapor_pressure_ice_pa(tk)
    return rh_water_pct * (es_w / max(1e-6, es_i))


def detect_wr95_cloud_layers(levels: list, return_spacings: bool = False):
    """
    严格按 Wang & Rossow (1995) 与 Zhang et al. (2010) 完整三判据及真正相邻层边界跃变识别探空云层：
    1. 有效相对湿度 RH_eff (T >= 0 °C 对液水，T < 0 °C 对冰面) 在连续湿层 [i..j] 内处处满足 RH_eff >= 84%（至少含 2 个观测层 j > i）；
    2. 严格检验湿层边界相邻观测层的单步跃变（禁止用湿层内部多步累计差值替代边界跃变）：
       - 当 i > 0 时，云底第 1 层须相对紧邻下伏干层满足 rhe[i] - rhe[i - 1] > 3.0%；
       - 当 j < n - 1 时，云顶最末层须相对紧邻上覆干层满足 rhe[j] - rhe[j + 1] > 3.0%；
    3. 云层内部峰值满足 max(RH_eff[i..j]) >= 87%；
    4. 参照 Zhang et al. (2010) 排除贴地浅薄辐射雾/轻雾层（云底 < 120 m 且厚度 < 400 m，或云顶 < 80 m）；
    5. 显式分离完整满足上下边界跃变的普通云层 (normal) 与三类边界受限湿层：
       - surface_connected: 湿层自最低探空有效层起算 (i == 0, 84% <= RH_eff,0 < 95%)，无下伏观测层可检验底界 3% 跃变；
       - sfc_saturated: 地面达到近饱和 (i == 0, RH_eff,0 >= 95%) 的深厚接地云雾层（surface_connected 的近饱和子类）；
       - top_truncated: 湿层延伸至探空廓线最顶层 (j == n - 1)，气球终止时尚未穿出云顶。
    返回按高度递增的云层列表: [(z_base_m, z_top_m, max_rh_eff_pct, boundary_flag), ...]
    若 return_spacings=True，额外返回已检验边界相邻层高差元组 (base_dz_list, top_dz_list)。
    """
    n = len(levels)
    zs = [lv["z_agl"] for lv in levels]
    rhe = [lv["rh_eff_pct"] for lv in levels]

    cloud_layers = []
    base_dzs = []
    top_dzs = []
    i = 0
    while i < n:
        if rhe[i] >= 84.0:
            j = i
            while j + 1 < n and rhe[j + 1] >= 84.0:
                j += 1

            if j > i:
                if i == 0:
                    base_ok = True
                    b_flag = "sfc_saturated" if rhe[0] >= 95.0 else "surface_connected"
                else:
                    base_ok = (rhe[i] - rhe[i - 1]) > 3.0
                    b_flag = "normal"

                if j == n - 1:
                    top_ok = True
                    is_top_trunc = True
                else:
                    top_ok = (rhe[j] - rhe[j + 1]) > 3.0
                    is_top_trunc = False

                if base_ok and top_ok:
                    peak_rh = max(rhe[i:j + 1])
                    if peak_rh >= 87.0:
                        zb, zt = zs[i], zs[j]
                        if not (zb < 120.0 and (zt - zb) < 400.0) and zt >= 80.0:
                            if is_top_trunc and b_flag != "normal":
                                bflag = f"{b_flag}+top_truncated"
                            elif is_top_trunc:
                                bflag = "top_truncated"
                            else:
                                bflag = b_flag
                            cloud_layers.append((round(zb, 1), round(zt, 1), round(peak_rh, 1), bflag))
                            if i > 0:
                                base_dzs.append(round(zs[i] - zs[i - 1], 1))
                            if j < n - 1:
                                top_dzs.append(round(zs[j + 1] - zs[j], 1))
            i = j + 1
        else:
            i += 1
    if return_spacings:
        return cloud_layers, base_dzs, top_dzs
    return cloud_layers


def detect_low_level_inversion(
    levels: list,
    z_limit_m: float = 1500.0,
    min_dz_m: float = 40.0,
    min_dt_c: float = 0.5,
    min_grad_k_km: float = 2.5,
    tol_c: float = 0.15,
):
    """
    计入层厚、温度梯度与 0.15 °C 量化容差的操作性低空逆温层识别 (0 ~ z_limit_m AGL)：
    从局部温度极小点向上追踪连续逆温段（tol_c = 0.15 °C，用于容纳探空 0.1 °C 温度量化舍入微抖动），
    仅当逆温层厚度 Δz >= 40 m、累计温升 ΔT >= 0.5 °C 且平均逆温梯度 ΔT/Δz >= 2.5 K/km
    时判定存在低空连续逆温层，避免将薄层单步微扰误判为逆温层。
    """
    sub = [lv for lv in levels if lv["z_agl"] <= z_limit_m]
    if len(sub) < 2:
        return False, 0.0
    has_inv = False
    max_dt = 0.0
    n = len(sub)
    i = 0
    while i < n - 1:
        if sub[i + 1]["t_c"] > sub[i]["t_c"]:
            z0, t0 = sub[i]["z_agl"], sub[i]["t_c"]
            peak_idx = i + 1
            peak_t = sub[i + 1]["t_c"]
            j = i + 1
            while j + 1 < n:
                if sub[j + 1]["t_c"] >= peak_t:
                    peak_t = sub[j + 1]["t_c"]
                    peak_idx = j + 1
                    j += 1
                elif peak_t - sub[j + 1]["t_c"] <= tol_c:
                    j += 1
                else:
                    break
            dz = sub[peak_idx]["z_agl"] - z0
            dt = peak_t - t0
            grad_k_km = (dt / (dz / 1000.0)) if dz > 1e-3 else 0.0
            if dz >= min_dz_m and dt >= min_dt_c and grad_k_km >= min_grad_k_km:
                has_inv = True
                max_dt = max(max_dt, dt)
            i = peak_idx
        else:
            i += 1
    return has_inv, max_dt


def sha256_of_file(filepath: str) -> str:
    h = hashlib.sha256()
    with open(filepath, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest_path: str, prev_timestamps: dict = None) -> dict:
    fname = os.path.basename(dest_path)
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 1000:
        digest = sha256_of_file(dest_path)
        size_bytes = os.path.getsize(dest_path)
        ts = (prev_timestamps or {}).get((fname, digest)) or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        print(f"Using cached: {fname} ({size_bytes:,} bytes, sha256={digest[:16]}...)")
        return {
            "filename": fname,
            "url": url,
            "size_bytes": size_bytes,
            "sha256": digest,
            "downloaded_utc": ts,
        }
    print(f"Downloading: {url}")
    try:
        import ssl
        try:
            import certifi
            ctx = ssl.create_default_context(cafile=certifi.where())
        except ImportError:
            ctx = ssl.create_default_context()
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (ThermodynamicsResearch/1.0)"})
        with urllib.request.urlopen(req, timeout=90, context=ctx) as resp:
            content = resp.read()
        with open(dest_path, "wb") as f:
            f.write(content)
    except Exception as e:
        curl_bin = shutil.which("curl") or shutil.which("curl.exe") or "curl"
        print(f"  urllib SSL fallback to system {curl_bin} ({e})...")
        import subprocess
        subprocess.run(
            [curl_bin, "-fsSL", "--retry", "3", "--max-time", "120", "-o", dest_path, url],
            check=True,
        )
    digest = sha256_of_file(dest_path)
    size_bytes = os.path.getsize(dest_path)
    print(f"  -> Saved {os.path.basename(dest_path)} ({size_bytes:,} bytes, sha256={digest[:16]}...)")
    return {
        "filename": os.path.basename(dest_path),
        "url": url,
        "size_bytes": size_bytes,
        "sha256": digest,
        "downloaded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }


def build_iem_url(icao: str) -> str:
    return (
        "https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py?"
        f"station={icao}"
        "&data=tmpc&data=dwpc&data=relh"
        "&data=skyc1&data=skyc2&data=skyc3&data=skyc4"
        "&data=skyl1&data=skyl2&data=skyl3&data=skyl4"
        "&data=metar"
        "&year1=2026&month1=1&day1=1&year2=2026&month2=12&day2=15"
        "&tz=Etc%2FUTC&format=onlycomma&latlon=no&elev=no"
        "&missing=M&trace=T&direct=no&report_type=3"
    )


def parse_metar_csv(csv_path: str) -> dict:
    """
    解析 IEM METAR CSV，按 (YYYY, MM, DD, HH) 索引最接近整点 (00 UTC / 12 UTC) 的实测云底高度 (m AGL)。
    包括最低云层高度 (FEW/SCT/BKN/OVC) 与主云幂高度 Ceiling (BKN/OVC/VV)。
    """
    records_by_hour = {}
    FT_TO_M = 0.3048
    with open(csv_path, "r", encoding="utf-8", errors="replace") as f:
        reader = csv.DictReader(f)
        for row in reader:
            valid_str = row.get("valid", "").strip()
            if len(valid_str) < 16:
                continue
            try:
                dt = datetime.strptime(valid_str[:16], "%Y-%m-%d %H:%M")
            except ValueError:
                continue
            # 找最接近 00:00 UTC 或 12:00 UTC (±45 分钟窗口)
            for target_hr in (0, 12):
                target_dt = dt.replace(hour=target_hr, minute=0)
                diff_min = abs((dt - target_dt).total_seconds()) / 60.0
                # 也考虑 23:30 接近次日 00:00 的情况，此处简化优先取同日 00:00 / 12:00 整点报告
                if diff_min <= 45.0:
                    layers = []
                    ceilings = []
                    for idx in ("1", "2", "3", "4"):
                        cov = row.get(f"skyc{idx}", "M").strip()
                        alt = row.get(f"skyl{idx}", "M").strip()
                        if cov not in ("", "M", "CLR", "NSC", "SKC", "CAVOK") and alt not in ("", "M"):
                            try:
                                h_m = float(alt) * FT_TO_M
                                layers.append((h_m, cov))
                                if cov in ("BKN", "OVC", "VV"):
                                    ceilings.append((h_m, cov))
                            except ValueError:
                                pass
                    metar_raw = row.get("metar", "").strip()
                    is_cavok = ("CAVOK" in metar_raw) or (row.get("skyc1", "").strip() in ("CLR", "NSC", "SKC", "CAVOK"))
                    key = (target_dt.year, target_dt.month, target_dt.day, target_hr)
                    if not (SYNOPTIC_START_KEY <= key <= SYNOPTIC_END_KEY):
                        continue
                    prev = records_by_hour.get(key)
                    if prev is None or diff_min < prev["diff_min"]:
                        layers.sort(key=lambda x: x[0])
                        ceilings.sort(key=lambda x: x[0])
                        records_by_hour[key] = {
                            "diff_min": diff_min,
                            "valid_utc": valid_str,
                            "lowest_cloud_m": round(layers[0][0], 1) if layers else None,
                            "lowest_cloud_cov": layers[0][1] if layers else ("CAVOK" if is_cavok else "NONE"),
                            "ceiling_m": round(ceilings[0][0], 1) if ceilings else None,
                            "ceiling_cov": ceilings[0][1] if ceilings else None,
                            "all_layers_str": ";".join(f"{cov}:{h:.0f}m" for h, cov in layers),
                            "metar": metar_raw,
                        }
    return records_by_hour


def parse_igra_int(s: str) -> int:
    s = s.strip()
    if not s:
        return -9999
    try:
        return int(s)
    except ValueError:
        return -9999


def parse_igra_zip(zip_path: str, station_id: str, elev_m: float, metar_lookup: dict):
    """
    严格按 NOAA IGRA v2.2 官方固定列宽格式解析探空廓线：
    - 统一利用压高方程插补显著层缺测的位势高度 GPH，并换算为离地高度 z_AGL = z_MSL - elev_m
    - 由 TEMP 与 RH/DPDP 计算每层相对湿度 RH(%) 与露点温度 Td(°C)
    - 按完整 Wang & Rossow (1995) 三判据（含 T < 0 °C 冰面相对湿度折算、层内 RH_eff >= 84%、峰值 >= 87% 及 > 3% 边界跃变）识别探空云层底界与顶界
    """
    summaries = []
    selected_profiles = {}

    with zipfile.ZipFile(zip_path, "r") as zf:
        txt_names = [n for n in zf.namelist() if n.endswith(".txt")]
        if not txt_names:
            raise RuntimeError(f"No .txt found in {zip_path}")
        with zf.open(txt_names[0], "r") as raw_f:
            text_stream = io.TextIOWrapper(raw_f, encoding="utf-8", errors="replace")
            while True:
                header = text_stream.readline()
                if not header:
                    break
                if not header.startswith("#"):
                    continue
                year = parse_igra_int(header[13:17])
                month = parse_igra_int(header[18:20])
                day = parse_igra_int(header[21:23])
                hour = parse_igra_int(header[24:26])
                reltime_raw = header[27:31].strip()
                numlev = parse_igra_int(header[32:36])

                raw_levels = []
                for _ in range(max(0, numlev)):
                    line = text_stream.readline()
                    if not line:
                        break
                    lvl1 = parse_igra_int(line[0:1])
                    lvl2 = parse_igra_int(line[1:2])
                    press_pa = parse_igra_int(line[9:15])
                    gph_m = parse_igra_int(line[16:21])
                    temp_01c = parse_igra_int(line[22:27])
                    rh_01pct = parse_igra_int(line[28:33])
                    dpdp_01c = parse_igra_int(line[34:39])

                    if press_pa <= 0 or temp_01c in (-9999, -8888):
                        continue
                    t_c = temp_01c / 10.0
                    t_k = t_c + 273.15

                    rh_pct = None
                    td_c = None
                    if dpdp_01c not in (-9999, -8888) and dpdp_01c >= 0:
                        td_c = t_c - dpdp_01c / 10.0
                    if rh_01pct not in (-9999, -8888) and 0 < rh_01pct <= 1050:
                        rh_pct = min(100.0, rh_01pct / 10.0)
                    if rh_pct is None and td_c is not None:
                        es_t = saturation_vapor_pressure_pa(t_k)
                        es_td = saturation_vapor_pressure_pa(td_c + 273.15)
                        rh_pct = max(1.0, min(100.0, 100.0 * es_td / es_t))
                    if td_c is None and rh_pct is not None:
                        # 近似反求露点
                        es_t = saturation_vapor_pressure_pa(t_k)
                        e_val = max(1.0, (rh_pct / 100.0) * es_t)
                        # 牛顿迭代反解 Td
                        td_k = t_k
                        for _it in range(8):
                            f_val = saturation_vapor_pressure_pa(td_k) - e_val
                            l_v = L_V0 + (C_PV - C_L) * (td_k - T_REF)
                            df_val = saturation_vapor_pressure_pa(td_k) * l_v / (R_V * td_k * td_k)
                            td_k -= f_val / df_val
                        td_c = td_k - 273.15

                    if rh_pct is None or td_c is None:
                        continue

                    z_msl = float(gph_m) if gph_m not in (-9999, -8888) and gph_m > -500 else None
                    if lvl2 == 1 and z_msl is None:
                        z_msl = elev_m

                    raw_levels.append({
                        "lvl1": lvl1,
                        "lvl2": lvl2,
                        "p_pa": float(press_pa),
                        "p_hpa": press_pa / 100.0,
                        "z_msl": z_msl,
                        "t_c": t_c,
                        "td_c": td_c,
                        "rh_pct": rh_pct,
                        "rh_eff_pct": round(effective_wr95_rh_pct(t_c, rh_pct), 2),
                    })

                if len(raw_levels) < 8:
                    continue

                # 按气压从大到小排序（从地面向上）并去重同气压层
                raw_levels.sort(key=lambda x: -x["p_pa"])
                levels = []
                for lv in raw_levels:
                    if levels and abs(lv["p_pa"] - levels[-1]["p_pa"]) < 5.0:
                        if levels[-1]["z_msl"] is None and lv["z_msl"] is not None:
                            levels[-1]["z_msl"] = lv["z_msl"]
                        continue
                    levels.append(lv)

                # 确保底层为地表层 (lvl2 == 1 或最低高度在测站海拔附近)
                sfc = levels[0]
                if sfc["z_msl"] is None:
                    sfc["z_msl"] = elev_m
                if abs(sfc["z_msl"] - elev_m) > 120.0 and sfc["lvl2"] != 1:
                    continue

                # 利用静力学压高方程插补缺测 z_msl
                cur_z = sfc["z_msl"]
                for i in range(1, len(levels)):
                    if levels[i]["z_msl"] is None:
                        p1, p2 = levels[i - 1]["p_pa"], levels[i]["p_pa"]
                        t1 = levels[i - 1]["t_c"] + 273.15
                        t2 = levels[i]["t_c"] + 273.15
                        e1 = (levels[i - 1]["rh_pct"] / 100.0) * saturation_vapor_pressure_pa(t1)
                        e2 = (levels[i]["rh_pct"] / 100.0) * saturation_vapor_pressure_pa(t2)
                        tv1 = t1 / (1.0 - (e1 / p1) * (1.0 - R_D / R_V))
                        tv2 = t2 / (1.0 - (e2 / p2) * (1.0 - R_D / R_V))
                        dz = (R_D * 0.5 * (tv1 + tv2) / G_0) * math.log(p1 / p2)
                        cur_z = cur_z + dz
                        levels[i]["z_msl"] = cur_z
                    else:
                        cur_z = levels[i]["z_msl"]

                for lv in levels:
                    lv["z_agl"] = max(0.0, lv["z_msl"] - elev_m)

                # 按完整 Wang & Rossow (1995) 三判据（含 T < 0 °C 冰面折算、严格相邻层 > 3% 边界跃变与边界受限层分离标记）识别探空云层
                wr95_all_layers = detect_wr95_cloud_layers(levels)
                wr95_low_mid = [ly for ly in wr95_all_layers if ly[0] <= 6000.0]
                wr95_base_m = wr95_low_mid[0][0] if wr95_low_mid else None
                wr95_top_m = wr95_low_mid[0][1] if wr95_low_mid else None
                wr95_boundary_flag = wr95_low_mid[0][3] if wr95_low_mid else "none"
                wr95_n_layers = len(wr95_all_layers)
                wr95_n_normal = sum(1 for ly in wr95_all_layers if ly[3] == "normal")
                wr95_n_sfc_conn = sum(1 for ly in wr95_all_layers if "surface_connected" in ly[3])
                wr95_n_sfc_sat = sum(1 for ly in wr95_all_layers if "sfc_saturated" in ly[3])
                wr95_n_top_trunc = sum(1 for ly in wr95_all_layers if "top_truncated" in ly[3])
                wr95_layers_str = ";".join(f"{b:.0f}-{t:.0f}m" for b, t, _, _ in wr95_all_layers)
                max_rh_low5km = max((lv["rh_eff_pct"] for lv in levels if 50.0 <= lv["z_agl"] <= 5000.0), default=0.0)

                # 操作性低空逆温检测 (0 ~ 1500 m AGL：连续层厚 >= 40 m、累计温升 >= 0.5 °C、平均梯度 >= 2.5 K/km，容差 0.15 °C)
                has_low_inversion, inv_strength_c = detect_low_level_inversion(levels, z_limit_m=1500.0)

                # 对流层 0 ~ 5 km 平均环境温度递减率 Gamma_e [K/km]
                lv_5k = min(levels, key=lambda x: abs(x["z_agl"] - 5000.0))
                gamma_e_0_5km = None
                if lv_5k["z_agl"] > 2500.0:
                    gamma_e_0_5km = round((sfc["t_c"] - lv_5k["t_c"]) / (lv_5k["z_agl"] / 1000.0), 3)

                metar_info = metar_lookup.get((year, month, day, hour), {})
                date_key = f"{year:04d}-{month:02d}-{day:02d}T{hour:02d}Z"

                # 解析探空气球实际施放时间 RELTIME (HHMM UTC)，计算与整点 METAR 报文的实际采样时间差 (METAR - RELTIME, min)
                reltime_str = ""
                metar_reltime_dt_min = None
                if len(reltime_raw) == 4 and reltime_raw.isdigit() and reltime_raw != "9999":
                    r_hr, r_mn = int(reltime_raw[:2]), int(reltime_raw[2:])
                    if 0 <= r_hr <= 23 and 0 <= r_mn <= 59:
                        reltime_str = f"{r_hr:02d}:{r_mn:02d}"
                        nom_dt = datetime(year, month, day, hour, 0)
                        rel_dt = datetime(year, month, day, r_hr, r_mn)
                        if (rel_dt - nom_dt).total_seconds() > 12 * 3600:
                            rel_dt -= timedelta(days=1)
                        elif (nom_dt - rel_dt).total_seconds() > 12 * 3600:
                            rel_dt += timedelta(days=1)
                        if "valid_utc" in metar_info:
                            m_dt = datetime.strptime(metar_info["valid_utc"][:16], "%Y-%m-%d %H:%M")
                            metar_reltime_dt_min = round((m_dt - rel_dt).total_seconds() / 60.0, 1)

                rec = {
                    "station_id": station_id,
                    "datetime_utc": date_key,
                    "reltime_utc": reltime_str,
                    "year": year,
                    "month": month,
                    "day": day,
                    "hour": hour,
                    "p0_hpa": round(sfc["p_hpa"], 1),
                    "t0_c": round(sfc["t_c"], 2),
                    "td0_c": round(sfc["td_c"], 2),
                    "dpd0_c": round(sfc["t_c"] - sfc["td_c"], 2),
                    "rh0_pct": round(sfc["rh_pct"], 1),
                    "gamma_e_k_km": gamma_e_0_5km,
                    "has_low_inv": int(has_low_inversion),
                    "inv_strength_c": round(inv_strength_c, 2),
                    "max_rh_low5km": round(max_rh_low5km, 1),
                    "wr95_base_m": wr95_base_m,
                    "wr95_top_m": wr95_top_m,
                    "wr95_boundary_flag": wr95_boundary_flag,
                    "wr95_n_layers": wr95_n_layers,
                    "wr95_n_normal": wr95_n_normal,
                    "wr95_n_sfc_conn": wr95_n_sfc_conn,
                    "wr95_n_sfc_sat": wr95_n_sfc_sat,
                    "wr95_n_top_trunc": wr95_n_top_trunc,
                    "wr95_layers": wr95_layers_str,
                    "metar_dt_min": round(metar_info["diff_min"], 1) if "diff_min" in metar_info else None,
                    "metar_reltime_dt_min": metar_reltime_dt_min,
                    "metar_lowest_m": metar_info.get("lowest_cloud_m"),
                    "metar_lowest_cov": metar_info.get("lowest_cloud_cov"),
                    "metar_ceiling_m": metar_info.get("ceiling_m"),
                    "metar_ceiling_cov": metar_info.get("ceiling_cov"),
                    "metar_layers": metar_info.get("all_layers_str", ""),
                }
                summaries.append(rec)
                selected_profiles[date_key] = levels

    return summaries, selected_profiles


def main():
    os.makedirs(RAW_DIR, exist_ok=True)
    os.makedirs(PROC_DIR, exist_ok=True)

    manifest_path = os.path.join(RAW_DIR, "manifest.json")
    prev_ts = {}
    if os.path.exists(manifest_path):
        try:
            with open(manifest_path, "r", encoding="utf-8") as mf:
                old_m = json.load(mf)
            for item in old_m.get("sources", []):
                prev_ts[(item.get("filename"), item.get("sha256"))] = item.get("downloaded_utc")
        except Exception:
            pass

    manifest = {"sources": []}

    # 1. 下载 IGRA v2.2 官方格式文档
    fmt_dest = os.path.join(RAW_DIR, "igra2-data-format.txt")
    manifest["sources"].append(download_file(FORMAT_URL, fmt_dest, prev_ts))

    all_summaries = []
    all_profiles = {}

    for stn_id, meta in STATIONS.items():
        # 2. 下载 IGRA v2.2 2026 探空压缩包
        zip_name = os.path.basename(meta["igra_url"])
        zip_dest = os.path.join(RAW_DIR, zip_name)
        manifest["sources"].append(download_file(meta["igra_url"], zip_dest, prev_ts))

        # 3. 下载对应国际机场 IEM METAR 2026 测云报文
        icao = meta["airport"]
        iem_url = build_iem_url(icao)
        iem_dest = os.path.join(RAW_DIR, f"{icao}_metar_2026.csv")
        manifest["sources"].append(download_file(iem_url, iem_dest, prev_ts))

        metar_lookup = parse_metar_csv(iem_dest)
        print(f"  Parsed {len(metar_lookup)} synoptic-hour (00Z/12Z, 2026-01-01..12-12) METAR reports for {icao}")

        summaries, profiles = parse_igra_zip(zip_dest, stn_id, meta["elev_m"], metar_lookup)
        paired_cnt = sum(1 for r in summaries if r["metar_dt_min"] is not None)
        exact_0min = sum(1 for r in summaries if r["metar_dt_min"] == 0.0)
        print(
            f"  Parsed {len(summaries)} valid 2026 soundings for {stn_id} ({meta['name_zh']}, elev={meta['elev_m']} m) | "
            f"METAR paired={paired_cnt}/{len(summaries)} (exact dt=0 min: {exact_0min})"
        )
        all_summaries.extend(summaries)
        all_profiles[stn_id] = profiles

    # 保存原始数据 SHA-256 校验清单
    with open(manifest_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
        f.write("\n")

    # 保存全部探空摘要表
    summary_csv = os.path.join(PROC_DIR, "soundings_2026_summary.csv")
    fieldnames = [
        "station_id", "datetime_utc", "reltime_utc", "year", "month", "day", "hour",
        "p0_hpa", "t0_c", "td0_c", "dpd0_c", "rh0_pct",
        "gamma_e_k_km", "has_low_inv", "inv_strength_c", "max_rh_low5km",
        "wr95_base_m", "wr95_top_m", "wr95_boundary_flag", "wr95_n_layers",
        "wr95_n_normal", "wr95_n_sfc_conn", "wr95_n_sfc_sat", "wr95_n_top_trunc", "wr95_layers",
        "metar_dt_min", "metar_reltime_dt_min",
        "metar_lowest_m", "metar_lowest_cov", "metar_ceiling_m", "metar_ceiling_cov", "metar_layers"
    ]
    with open(summary_csv, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_summaries)

    # 保存完整廓线 JSON 供热力学模型和绘图脚本直接读取
    profiles_json = os.path.join(PROC_DIR, "profiles_2026.json")
    with open(profiles_json, "w", encoding="utf-8") as f:
        json.dump(all_profiles, f, ensure_ascii=False)

    print(f"\nSaved {len(all_summaries)} total sounding summaries -> {summary_csv}")
    for stn_id, meta in STATIONS.items():
        sub = [r for r in all_summaries if r["station_id"] == stn_id]
        with_wr_low = [r for r in sub if r["wr95_base_m"] is not None]
        with_wr_low_norm = [r for r in sub if r["wr95_base_m"] is not None and r["wr95_boundary_flag"] == "normal"]
        with_wr_any = [r for r in sub if r["wr95_n_layers"] > 0]
        with_wr_any_norm = [r for r in sub if r["wr95_n_normal"] > 0]
        with_metar = [r for r in sub if r["metar_lowest_m"] is not None]
        cavok_metar = [r for r in sub if r["metar_lowest_cov"] == "CAVOK"]
        both = [r for r in sub if r["wr95_base_m"] is not None and r["metar_lowest_m"] is not None]
        mean_rh = sum(r["rh0_pct"] for r in sub) / max(1, len(sub))
        mean_dpd = sum(r["dpd0_c"] for r in sub) / max(1, len(sub))
        print(
            f"  [{stn_id} {meta['name_zh']}] N={len(sub)}, "
            f"Mean RH0={mean_rh:.1f}%, Mean (T0-Td0)={mean_dpd:.2f} K, "
            f"WR95(base<=6km)={len(with_wr_low)} ({100*len(with_wr_low)/len(sub):.1f}%, normal={len(with_wr_low_norm)} [{100*len(with_wr_low_norm)/len(sub):.1f}%]), "
            f"WR95(all)={len(with_wr_any)} ({100*len(with_wr_any)/len(sub):.1f}%, normal={len(with_wr_any_norm)} [{100*len(with_wr_any_norm)/len(sub):.1f}%]), "
            f"METAR cloud={len(with_metar)} (CAVOK/NSC={len(cavok_metar)}), Overlap={len(both)}"
        )


if __name__ == "__main__":
    main()
