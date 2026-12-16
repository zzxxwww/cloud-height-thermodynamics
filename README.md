# 基于湿空气热力学的云层高度影响因素分析与一维绝热抬升建模

> **《热工基础》课程论文完整复现仓库**（含公开权威探空/地面测云原始数据、一维湿空气热力学求解器、4 幅矢量图表生成代码及双栏中文 LaTeX 论文源码与 PDF）

---

## 一、研究概述

本项目从《热工基础》（工程热力学）第一性原理出发，将大气气块抬升成云过程抽象为**“未饱和湿空气绝热膨胀降温达露点凝结，随后释放汽化潜热维持正浮力继续膨胀”**的准静态热力过程，系统回答**“云层高度（云底离地高度与对流云顶高度）与哪些因素有关”**：

1. **基于热力学控制方程的模型及显式给定的环境参数**：
   - 未凝结阶段遵循理想气体混合物定律、热力学第一定律（$\mathrm{d}h_m = v_m\,\mathrm{d}p$）与**含湿量（水汽混合比 $r_v$）守恒**，水蒸气分压随总压成比例下降 $e(p) = e_0(p/p_0)$（主模型相变按液态水饱和蒸气压计算，对应中低层暖云底凝结；对水面凝结温度 $T_{\mathrm{LCL}}<0\,^\circ\mathrm{C}$ 的低温样本另给出理论冰面抬升凝华高度 LDL 对照）；
   - 计入水蒸气与液态水比热容差引起的变潜热关系 $L_v(T) = L_{v0} + (c_{pv}-c_l)(T-T_{\mathrm{ref}})$，精确积分 Rankine–Kirchhoff（Clausius–Clapeyron）饱和蒸气压方程；
   - 在 204 组标准气压温湿度工况网格下，第一性原理步进数值解与 **Romps (2017, *JAS*)** 基于 Lambert $W_{-1}$ 分支的精确解析解一致性检验最大偏差仅为 **$3.06\times 10^{-5}\ \mathrm{m}$**；
   - 越过抬升凝结高度（LCL，理论对流云底）后耦合相变潜热源项积分湿绝热递减率 $\Gamma_m$，并在显式给定环境参数（环境基温、递减率 $\Gamma_e$、环境相对湿度 $\mathrm{RH}_e=50\%$、对流层顶高度 $z_{\mathrm{trop}}$ 与平流层逆温率）的两段式静力自洽大气中，基于虚温浮力判据沿首个可达连续正浮力段闭合求解未稀释气块的真实零浮力平衡云顶高度（EL，积分顶界仍具正浮力的探空单独标记为 `top_censored` 不混入已解统计；EL 属理想气块理论模拟结果，未经独立卫星或测云雷达云顶实测验证）。
2. **双站权威实测对比验证（2026-01-01 至 2026-12-12 共 1,337 次常规探空廓线 + 双站各 692 个整点时次 METAR 配对）**：
   - **成都温江探空站（`CHM00056187`）**：亚热带湿润四川盆地，海拔 $549.0\ \mathrm{m}$（据 NOAA ISD 台站元数据核定），有效常规探空 $N=671$ 次（标准气压层与温湿显著层，$0\text{--}6\ \mathrm{km}$ 相邻层高差中位数 $93.0\ \mathrm{m}$），按 `00Z/12Z` 名义标准时次与成都双流国际机场（`ZUUU`，距站约 $18\ \mathrm{km}$）整点 METAR 报文一一配对（探空气球按 WMO 业务规范通常提前约 $45\ \mathrm{min}$ 施放，中位数 $45.0\ \mathrm{min}$）；
   - **北京南郊探空站（`CHM00054511`）**：温带半干旱季风平原，海拔 $34.0\ \mathrm{m}$（由 IGRA v2.2 原始地表层 `LVLTYP2=1` 实测位势高度核定），有效常规探空 $N=666$ 次（$0\text{--}6\ \mathrm{km}$ 相邻层高差中位数 $83.0\ \mathrm{m}$），按 `00Z/12Z` 名义标准时次与北京首都国际机场（`ZBAA`，距站约 $30\ \mathrm{km}$）整点 METAR 报文一一配对（放球时间差中位数 $45.0\ \mathrm{min}$）。

---

## 二、核心定量结论速览

| 对比维度 | 成都温江（`CHM00056187`） | 北京南郊（`CHM00054511`） | 热力学物理机制解释 |
| :--- | :---: | :---: | :--- |
| 2026 年观测期有效探空样本数（01-01 至 12-12） | 671 | 666 | 每日 00 UTC / 12 UTC 常规高空探测 |
| 观测期地表平均相对湿度 $\overline{\mathrm{RH}}_0$ | **78.1%** | **59.4%** | 盆地地形锁水高湿 vs 半干旱季风平原 |
| 观测期平均地表温露差 $\overline{T_0 - T_{d0}}$ | **4.30 K** | **8.89 K** | 温露差直接决定气块达饱和所需绝热降温量 |
| 观测期理论云底 $z_{\mathrm{LCL}}$ 中位数（均值） | **369 m**（545 m） | **938 m**（1106 m） | 北京观测期理论云底中位数约为成都的 **2.54 倍** |
| 冬季 / 夏季 $z_{\mathrm{LCL}}$ 中位数 | **376 m / 374 m** | **1281 m / 674 m** | 成都四季恒定低云；北京冬干高云底、夏湿云底骤降 |
| 探空 WR95 三判据检出中低云比例（全高度） | **82.9%**（87.9%；完整边界普通层 69.7%） | **45.5%**（60.4%；完整边界普通层 39.8%） | 严格相邻层 $>3\%$ 边界跃变，分离接地与顶截断层 |
| 全量中低云配对绝热 LCL 平均偏差（RMSE） | **-636 m**（783 m，$N=141$；无逆温 $N=100$ 为 -498 m） | **-366 m**（469 m，$N=41$；无逆温 $N=13$ 为 -382 m） | 与边界层干空气夹卷稀释、低空逆温及站场时空差异相一致 |

---

## 三、仓库目录结构

```text
cloud-height-thermodynamics/
├── README.md                                  # 项目说明与复现指南
├── docs/
│   ├── outline.md                             # 经审校确认的论文详细大纲
│   └── writing_log.md                         # 物理纠错、数据校验、建模验证与排版调试记录
├── data/
│   ├── raw/                                   # 原始权威观测数据及 SHA-256 校验清单 (manifest.json)
│   │   ├── igra2-data-format.txt              # NOAA IGRA v2.2 官方数据格式说明
│   │   ├── CHM00056187-data-beg2026.txt.zip   # NOAA IGRA v2.2 成都温江 2026 原始探空档案
│   │   ├── CHM00054511-data-beg2026.txt.zip   # NOAA IGRA v2.2 北京南郊 2026 原始探空档案
│   │   ├── ZUUU_metar_2026.csv                # IEM 成都双流机场 2026 原始 METAR 测云报文
│   │   └── ZBAA_metar_2026.csv                # IEM 北京首都机场 2026 原始 METAR 测云报文
│   └── processed/                             # 清洗并统一为离地高度 AGL 的结构化数据表
│       ├── soundings_2026_summary.csv         # 1337 次探空地面参数、层厚梯度逆温、WR95 边界标记与 METAR 时间差汇总
│       ├── soundings_2026_modeled.csv         # 叠加精确解、低温样本冰面 LDL、Espy/Bolton 解及可达 EL 状态 (el_status)
│       ├── table1_representative_cases.csv    # 论文表 1 的 6 个精选观测对比案例数据
│       ├── fig3_selected_profiles.csv         # 论文图 3(a)(b) 所用两条完整实测垂直廓线（含冰面有效 RH）
│       └── verification_report.json           # 自动导出的环境版本、SHA-256、EL 截断审计、METAR 时间差与 WR95 边界报告
├── scripts/
│   ├── 01_fetch_data.py                       # 原始数据校验、层厚梯度低空逆温识别、完整 WR95 三判据与 METAR 时间差解析
│   ├── 02_thermo_model.py                     # 湿空气绝热抬升求解器、低温冰面 LDL、可达零点 EL 诊断与配对误差统计
│   └── 03_make_figures.py                     # 生成全部 4 幅矢量 PDF 图、自动导出表 1 LaTeX 源码与核验报告
├── figures/                                   # 模型数值模拟与实测数据绘制的 4 幅高清矢量图
│   ├── fig1_mechanism.pdf / .png              # 图 1: T-z 热力学相变抬升机理图
│   ├── fig2_lcl_sensitivity.pdf / .png        # 图 2: T0-RH0 对 LCL 的影响与 Espy 公式误差场
│   ├── fig3_station_validation.pdf / .png     # 图 3: 成京双站精选观测对比廓线与全样本分季节箱线(含离群值)
│   └── fig4_cloud_top_el.pdf / .png           # 图 4: 环境递减率与地表湿度对浮力平衡云顶 EL 的敏感性
└── latex/
    ├── main.tex                               # 中文双栏 LaTeX 论文主源码 (ctexart + gbt7714)
    ├── table1_rows.tex                        # 由 03_make_figures.py 自动生成的表 1 通栏三线表源码
    ├── references.bib                         # 经核实的 14 篇权威参考文献 BibTeX 数据库（含全部官方 DOI）
    └── main.pdf                               # 编译生成的最终课程论文 PDF（严格 5 页双栏铺满）
```

---

## 四、定稿版本锁定与一键复现指南

### 1. 定稿固定版本与环境依赖
- **定稿验收 Git 标签（Tag）**：`v1.0-final`（可通过 `git checkout v1.0-final` 精确还原与终稿 `latex/main.pdf` 一一对应的代码、数据表与图表版本）
- **验证运行环境**（详见自动生成的 `data/processed/verification_report.json`）：
  - `Python 3.9.0`、`numpy 2.0.2`、`scipy 1.13.1`、`matplotlib 3.9.4`
  - LaTeX 编译引擎：`Tectonic 0.15+ / XeTeX`（兼容 TeX Live / MiKTeX `xelatex + bibtex`）

```bash
pip install numpy scipy matplotlib
```

### 2. 原始数据文件完整性清单（`data/raw/manifest.json`）

| 原始文件名 | 字节数（Bytes） | SHA-256 校验值 |
| :--- | ---: | :--- |
| `igra2-data-format.txt` | `13,740` | `dfd7b4d2dd18a255477455a7caefd12cb21c30549a1e70cbc3a51db9f41c1dfe` |
| `CHM00056187-data-beg2026.txt.zip` | `2,303,256` | `934e51390c465b3850bb58781517e9095f165e6d6792f98937941e312f757577` |
| `ZUUU_metar_2026.csv` | `976,293` | `50b63c00e997e217eec7f9e1645c2295ed7bfb42371f84d6f70dd15a79a1246d` |
| `CHM00054511-data-beg2026.txt.zip` | `2,698,235` | `447379e632e482b870c479892aee20a8f691ef2231377bfa5a5dde91ac6cdb90` |
| `ZBAA_metar_2026.csv` | `921,360` | `935e94e0574f3731e4535e0c352447994d37f765414c0d4596d6e150c576d954` |

### 3. 重新解析原始数据、运行热力学模型并生成全部图表、表格与核验报告
（`data/raw/` 中已完整保存上述 5 份原始文件，按顺序执行以下 3 个入口脚本即可确定性地重生成 `data/processed/*.csv`、`data/processed/verification_report.json`、`figures/fig1..4.pdf` 及 `latex/table1_rows.tex`）：
```bash
python scripts/01_fetch_data.py
python scripts/02_thermo_model.py
python scripts/03_make_figures.py
```

### 4. 编译 LaTeX 论文 PDF
使用 `tectonic` 或 `xelatex` + `bibtex` 在 `latex/` 目录下编译生成 5 页终稿 `latex/main.pdf`：
```bash
cd latex
tectonic main.tex
# 或使用传统 TeX Live 工具链：
# xelatex main.tex && bibtex main && xelatex main.tex && xelatex main.tex
```

---

## 五、权威数据来源声明
1. **高空探测数据**：NOAA National Centers for Environmental Information (NCEI), *Integrated Global Radiosonde Archive (IGRA) Version 2.2*, DOI: [`10.7289/V5X63K0Q`](https://doi.org/10.7289/V5X63K0Q).
2. **机场地面测云数据**：Iowa State University, *Iowa Environmental Mesonet (IEM) Global ASOS/METAR Archive* (`https://mesonet.agron.iastate.edu/request/download.phtml`).
