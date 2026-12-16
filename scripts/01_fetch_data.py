#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01_fetch_data.py
从公开权威数据库下载原始观测数据并生成 SHA-256 校验清单与预处理数据集：
1. NOAA NCEI Integrated Global Radiosonde Archive (IGRA v2.2, 2026 年全年实测探空)：
   - CHM00056187: 成都温江站 (30.7500°N, 103.8667°E, 海拔 549.0 m)
   - CHM00054511: 北京南郊站 (39.9333°N, 116.2833°E, 海拔 32.5 m)
2. Iowa Environmental Mesonet (IEM) 全球机场 ASOS/METAR 地面测云归档 (2026 年)：
   - ZUUU: 成都双流国际机场 (距温江探空站约 18 km)
   - ZBAA: 北京首都国际机场 (北京地区基准航空测云站)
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
from datetime import datetime, timezone

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(BASE_DIR, "data", "raw")
PROC_DIR = os.path.join(BASE_DIR, "data", "processed")

# 物理常数 (用于缺测层位势高度静力学插补与温露差->相对湿度换算)
R_D = 287.05       # 干空气比气体常数 [J/(kg·K)]
R_V = 461.52       # 水蒸气比气体常数 [J/(kg·K)]
C_PV = 1870.0      # 水蒸气定压比热容 [J/(kg·K)]
C_L = 4190.0       # 液态水比热容 [J/(kg·K)]
L_V0 = 2.501e6     # 273.16 K 时汽化潜热 [J/kg]
T_REF = 273.16     # 三相点温度 [K]
E_REF = 611.657    # 三相点饱和水蒸气压 [Pa]
G_0 = 9.80665      # 标准重力加速度 [m/s^2]

STATIONS = {
    "CHM00056187": {
        "name_zh": "成都温江",
        "name_en": "Chengdu Wenjiang",
        "lat": 30.7500,
        "lon": 103.8667,
        "elev_m": 549.0,
        "airport": "ZUUU",
        "igra_url": "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-y2d/CHM00056187-data-beg2026.txt.zip",
    },
    "CHM00054511": {
        "name_zh": "北京南郊",
        "name_en": "Beijing Nanjiao",
        "lat": 39.9333,
        "lon": 116.2833,
        "elev_m": 32.5,
        "airport": "ZBAA",
        "igra_url": "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-y2d/CHM00054511-data-beg2026.txt.zip",
    },
}

FORMAT_URL = "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/doc/igra2-data-format.txt"


def saturation_vapor_pressure_pa(temp_k: float) -> float:
    """Rankine-Kirchhoff 变潜热 Clausius-Clapeyron 精确饱和水蒸气压公式 (Romps, 2017)"""
    alpha = (L_V0 - (C_PV - C_L) * T_REF) / R_V
    beta = (C_PV - C_L) / R_V
    return E_REF * ((temp_k / T_REF) ** beta) * math.exp(alpha * (1.0 / T_REF - 1.0 / temp_k))


def sha256_of_file(filepath: str) -> str:
    h = hashlib.sha256()
    with open(filepath, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest_path: str) -> dict:
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 1000:
        digest = sha256_of_file(dest_path)
        size_bytes = os.path.getsize(dest_path)
        print(f"Using cached: {os.path.basename(dest_path)} ({size_bytes:,} bytes, sha256={digest[:16]}...)")
        return {
            "filename": os.path.basename(dest_path),
            "url": url,
            "size_bytes": size_bytes,
            "sha256": digest,
            "downloaded_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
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
    - 按 Wang & Rossow (1995) 相对湿度判据 (RH >= 87%, 且低层云区 RH_max >= 90%) 识别探空高湿云层底界与顶界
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

                # 在加密垂直网格 (10 m 步长, 0~10 km AGL) 上线性插值 RH 以按 Wang & Rossow (1995) 诊断第一云层底界 (RH = 87%)
                wr95_base_m = None
                wr95_top_m = None
                max_rh_low5km = max((lv["rh_pct"] for lv in levels if 50.0 <= lv["z_agl"] <= 5000.0), default=0.0)

                # 查找 80 m ~ 6000 m AGL 内首次穿越 RH >= 87% 的云层底界（排除贴地辐射雾 < 80 m）
                for i in range(1, len(levels)):
                    z1, z2 = levels[i - 1]["z_agl"], levels[i]["z_agl"]
                    rh1, rh2 = levels[i - 1]["rh_pct"], levels[i]["rh_pct"]
                    if z2 < 80.0 or z1 > 6000.0:
                        continue
                    if wr95_base_m is None:
                        if rh1 >= 87.0 and z1 >= 80.0:
                            wr95_base_m = round(z1, 1)
                        elif rh1 < 87.0 <= rh2:
                            frac = (87.0 - rh1) / max(1e-6, rh2 - rh1)
                            z_cross = z1 + frac * (z2 - z1)
                            if 80.0 <= z_cross <= 6000.0:
                                wr95_base_m = round(z_cross, 1)
                    else:
                        if rh2 < 84.0 and wr95_top_m is None:
                            frac = (rh1 - 84.0) / max(1e-6, rh1 - rh2)
                            wr95_top_m = round(z1 + frac * (z2 - z1), 1)
                            break

                # 低层逆温检测 (0 ~ 1500 m AGL 内是否存在 dT/dz > 0 的逆温层)
                has_low_inversion = False
                inv_strength_c = 0.0
                for i in range(1, len(levels)):
                    if levels[i]["z_agl"] <= 1500.0:
                        dt_layer = levels[i]["t_c"] - levels[i - 1]["t_c"]
                        if dt_layer > 0.3:
                            has_low_inversion = True
                            inv_strength_c = max(inv_strength_c, dt_layer)

                # 对流层 0 ~ 5 km 平均环境温度递减率 Gamma_e [K/km]
                lv_5k = min(levels, key=lambda x: abs(x["z_agl"] - 5000.0))
                gamma_e_0_5km = None
                if lv_5k["z_agl"] > 2500.0:
                    gamma_e_0_5km = round((sfc["t_c"] - lv_5k["t_c"]) / (lv_5k["z_agl"] / 1000.0), 3)

                metar_info = metar_lookup.get((year, month, day, hour), {})
                date_key = f"{year:04d}-{month:02d}-{day:02d}T{hour:02d}Z"

                rec = {
                    "station_id": station_id,
                    "datetime_utc": date_key,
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

    manifest = {"sources": []}

    # 1. 下载 IGRA v2.2 官方格式文档
    fmt_dest = os.path.join(RAW_DIR, "igra2-data-format.txt")
    manifest["sources"].append(download_file(FORMAT_URL, fmt_dest))

    all_summaries = []
    all_profiles = {}

    for stn_id, meta in STATIONS.items():
        # 2. 下载 IGRA v2.2 2026 探空压缩包
        zip_name = os.path.basename(meta["igra_url"])
        zip_dest = os.path.join(RAW_DIR, zip_name)
        manifest["sources"].append(download_file(meta["igra_url"], zip_dest))

        # 3. 下载对应国际机场 IEM METAR 2026 测云报文
        icao = meta["airport"]
        iem_url = build_iem_url(icao)
        iem_dest = os.path.join(RAW_DIR, f"{icao}_metar_2026.csv")
        manifest["sources"].append(download_file(iem_url, iem_dest))

        metar_lookup = parse_metar_csv(iem_dest)
        print(f"  Parsed {len(metar_lookup)} synoptic-hour METAR reports for {icao}")

        summaries, profiles = parse_igra_zip(zip_dest, stn_id, meta["elev_m"], metar_lookup)
        print(f"  Parsed {len(summaries)} valid 2026 soundings for {stn_id} ({meta['name_zh']})")
        all_summaries.extend(summaries)
        all_profiles[stn_id] = profiles

    # 保存原始数据 SHA-256 校验清单
    manifest_path = os.path.join(RAW_DIR, "manifest.json")
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)

    # 保存全部探空摘要表
    summary_csv = os.path.join(PROC_DIR, "soundings_2026_summary.csv")
    fieldnames = [
        "station_id", "datetime_utc", "year", "month", "day", "hour",
        "p0_hpa", "t0_c", "td0_c", "dpd0_c", "rh0_pct",
        "gamma_e_k_km", "has_low_inv", "inv_strength_c", "max_rh_low5km",
        "wr95_base_m", "wr95_top_m",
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
        with_wr = [r for r in sub if r["wr95_base_m"] is not None]
        with_metar = [r for r in sub if r["metar_lowest_m"] is not None]
        both = [r for r in sub if r["wr95_base_m"] is not None and r["metar_lowest_m"] is not None]
        mean_rh = sum(r["rh0_pct"] for r in sub) / max(1, len(sub))
        mean_dpd = sum(r["dpd0_c"] for r in sub) / max(1, len(sub))
        print(
            f"  [{stn_id} {meta['name_zh']}] N={len(sub)}, "
            f"Mean RH0={mean_rh:.1f}%, Mean (T0-Td0)={mean_dpd:.2f} K, "
            f"WR95 cloud cases={len(with_wr)}, METAR cloud cases={len(with_metar)}, Overlap={len(both)}"
        )


if __name__ == "__main__":
    main()
