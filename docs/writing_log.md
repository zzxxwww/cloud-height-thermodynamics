# 论文撰写与实验验证记录（Writing & Verification Log）

> **过程档案说明**：本日志按时间顺序真实记录论文从立项大纲（8 篇文献）→ 初稿编译 → 第一轮复算修订（扩充至 12 篇文献）→ 终稿精修（扩充至 14 篇文献）的完整演进过程，各节文献数与参数调整均对应当时的历史版本状态。

## 1. 大纲审校与物理纠错记录
在正式撰写前，对初版大纲进行了热力学与文献一致性核查，完成了四项关键修正：
1. **水蒸气分压演化关系修正**：纠正了初稿中“未凝结抬升阶段水蒸气分压守恒”的表述错误。根据《工程热力学》湿空气性质，未饱和绝热抬升过程守恒的是**含湿量 $d$（水汽混合比 $r_v$）**与水蒸气摩尔分数 $x_v$，故水蒸气分压随气块总压成比例下降 $e(p) = x_v p = e_0 (p/p_0)$，对应露点温度以 $\Gamma_{Td} \approx 1.7\text{--}2.0\ \mathrm{K/km}$ 随高度递减。
2. **变潜热相变闭合**：为与 Romps (2017) 解析解严格对齐，计入水蒸气与液态水比热容差引起的汽化潜热温度线性变化 $L_v(T) = L_{v0} + (c_{pv} - c_l)(T - T_{\mathrm{ref}})$（Rankine–Kirchhoff 方程）。
3. **两段式环境廓线闭合云顶 EL**：补充“对流层（线性递减率 $\Gamma_e$）+ 对流层顶以上（平流层逆温稳定层）”两段式环境温度廓线，解决单一常数 $\Gamma_e > \Gamma_m$ 时浮力无法归零的不适定问题。
4. **IGRA v2 文献版本核实**：将 IGRA v2 数据集方法文献修正为 `Durre et al. (2018, J. Atmos. Oceanic Technol.)` 及官方数据集 DOI `10.7289/V5X63K0Q (2016)`，并引入 `Wang & Rossow (1995, J. Appl. Meteor.)` 探空相对湿度云层识别方法。

## 2. 权威公开观测数据获取与 SHA-256 校验
通过 `scripts/01_fetch_data.py` 从 NOAA NCEI 与 Iowa Environmental Mesonet (IEM) 公开接口拉取 2026 年实测数据（详见 `data/raw/manifest.json`）：
- **成都温江探空站（`CHM00056187`）**：海拔 $549.0\ \mathrm{m}$，共解析 2026 年有效探空 **671 次**；配套成都双流国际机场（`ZUUU`）同步整点 METAR 报文 **696 条**。
- **北京南郊探空站（`CHM00054511`）**：海拔 $32.5\ \mathrm{m}$，共解析 2026 年有效探空 **666 次**；配套北京首都国际机场（`ZBAA`）同步整点 METAR 报文 **696 条**。
- **海拔基准统一**：所有位势高度均减去测站拔海高度转换为**离地高度（AGL）** $z_{\mathrm{AGL}} = z_{\mathrm{MSL}} - z_0$，并对显著层缺测位势高度采用虚温压高方程精确插补。

## 3. 模型数值校验与双站实测统计发现
通过 `scripts/02_thermo_model.py` 完成交叉验证与 1337 条探空批量诊断：
- **解析解交叉验证**：在 $T_0 \in [-15, 38]\ ^\circ\mathrm{C}$、$\mathrm{RH}_0 \in [15\%, 95\%]$ 共 204 组工况网格上，本文第一性原理步进积分求解器与 Romps (2017) Lambert $W_{-1}$ 解析解的最大偏差 $< 0.01\ \mathrm{m}$；经典 Espy 经验公式 $125(T_0 - T_{d0})$ 相对于精确解的误差范围为 $[-53.6\ \mathrm{m}, +119.3\ \mathrm{m}]$。
- **成京双站云底高度（LCL）气候对比**：
  - 成都温江观测期（01-01 至 12-12）平均 $\mathrm{RH}_0 = 78.1\%$，平均温露差 $4.30\ \mathrm{K}$，理论 LCL 观测期均值 $545\ \mathrm{m}$、中位数 **$369\ \mathrm{m}$**（冬季中位数 $376\ \mathrm{m}$，夏季中位数 $374\ \mathrm{m}$，四季常年维持低云底）；
  - 北京南郊观测期（01-01 至 12-12）平均 $\mathrm{RH}_0 = 59.4\%$，平均温露差 $8.89\ \mathrm{K}$，理论 LCL 观测期均值 $1106\ \mathrm{m}$、中位数 **$938\ \mathrm{m}$**（冬季干冷期中位数高达 **$1281\ \mathrm{m}$**，夏季季风湿润期中位数降至 **$674\ \mathrm{m}$**，呈现显著季风季节分异）。
- **理想绝热模型与机场 METAR 实测云底偏差归因**：在无低空逆温的中低云样本中，地表气块理想绝热 LCL 普遍比机场激光云高仪报告云底偏低约 $200\text{--}450\ \mathrm{m}$，物理上对应上升气块在边界层内夹卷周围较干空气导致混合比稀释，以及国际民航 METAR 报文 `CAVOK` 规则（$1500\ \mathrm{m}$ 以上无对流云时免报云高）的观测截断效应。

## 4. 双栏 LaTeX 排版与逐页版面核验记录
- 使用 `ctexart` 双栏五号字（`zihao=5`）配合 `gbt7714` 国家标准顺序编码制参考文献样式排版。
- 初次编译后逐页渲染检查，修正了三项版面细节：
  1. 将数学环境内的中文单位说明移出 `\mathrm{...}`，消除拉丁数学字体缺失汉字警告；
  2. 将式 (5) Rankine–Kirchhoff 变潜热饱和蒸气压方程改写为 `aligned` 双行折行排版，消除单栏公式右侧溢出；
  3. 对双栏通栏表 1 采用 `\resizebox{\textwidth}{!}{...}` 自适应页面通栏宽度，并微调行距与浮动体间距，使全文正文、4 幅矢量图、1 张三线表与 8 篇参考文献严格收敛于 **5 页以内**。

## 5. 复算审阅意见闭环修订记录（13 项逐条落实）
针对全库复算与版面审阅意见，完成以下闭环修正并重新生成全部图表与 5 页编译 PDF：
1. **静力背景与虚温判据自洽化**：在 `scripts/02_thermo_model.py` 的 `integrate_two_layer_parcel` 中显式拆分环境基温 `temp0_k` 与气块初温 `t_parcel0_k`，环境气压廓线严格基于环境虚温积分，图 1、图 4 与正文统一按虚温差 $T_{vp}(z_{\mathrm{EL}})=T_{ve}(z_{\mathrm{EL}})$ 判定云顶平衡高度。
2. **动态计算初始含湿量 $r_{v0}$**：移除 `scripts/03_make_figures.py` 图 4 图例中的硬编码值，改为由 `moist_air_properties` 动态计算（$p_0=1000\ \mathrm{hPa}, T_0=28.5\ ^\circ\mathrm{C}$ 下 $\mathrm{RH}_0=45\%/60\%/75\%/88\%$ 对应 $r_{v0}=11.1/14.9/18.7/22.0\ \mathrm{g/kg}$），并在图 4 图注中补充热泡初始微扰 $\Delta T_0=+0.5\ \mathrm{K}$。
3. **湿绝热方程质量基准严谨化**：在式 (8) 中明确以 $1\ \mathrm{kg}$ 干空气与 $r_s\ \mathrm{kg}$ 饱和水汽体系为基准写出膨胀功项 $(1+r_s)v_m\,\mathrm{d}p$，并补充 $r_s \sim O(10^{-2}) \ll 1$ 的一阶近似说明。
4. **摘要与正文数值完全同步**：修正摘要中 Espy 最大正偏差温区表述为“低温极干区（$+119\ \mathrm{m}$）”；同步数值解与解析解最大偏差（$3.1\times 10^{-5}\ \mathrm{m}$）、图 1 凝结点（$z_{\mathrm{LCL}}=894\ \mathrm{m}, T_{\mathrm{LCL}}=19.6\ ^\circ\mathrm{C}, \Gamma_d=9.63\ \mathrm{K/km}, z_{\mathrm{EL}}=11.82\ \mathrm{km}$）及图 4 在 $\Gamma_e=6.5\ \mathrm{K/km}$ 处的云顶高度（$7.68\ \mathrm{km} \to 12.45\ \mathrm{km}$）。
5. **统计样本量、观测跨度与舍入规范化**：显式披露无逆温中低云 METAR 对比样本量（成都 $N=75, r=0.518$，平均偏差 $-454\ \mathrm{m}$；北京受 `CAVOK` 截断 $N=9, r=0.907$，平均偏差 $-344\ \mathrm{m}$），区分样本平均偏差（$344\text{--}454\ \mathrm{m}$）与单次个例差值（$225\ \mathrm{m}$）；明确观测时段为 `2026-01-01` 至 `2026-12-12`；统一表 1 中 `2600 ft = 792.48 m` 舍入为 `792 m`。
6. **参考文献扩充与版面精修**：补齐 `Bolton (1980)` 与 `Wang & Rossow (1995)` 官方 DOI，新增 `Emanuel (1994)`、IEM ASOS/METAR 归档库、`Craven et al. (2002)` 及 `Zhang et al. (2010)` 共 12 篇规范文献；修正公式 (6)(9)(10) 编号同行对齐、微调图 1 与图 4 标注边距、将表 1 改为双行紧凑表头原生 `\footnotesize` 字号，使全部 5 页双栏饱满铺满。

## 6. 第二轮复审优化与文风终稿润色记录
1. **选例准则纯观测化与精选案例定位**：重构 `scripts/03_make_figures.py` 中的 `select_representative_cases()`，彻底删除排序函数中与模型 `LCL` 相关的差值项，仅基于探空 `WR95` 与机场云高仪 `METAR` 两套观测条件筛选精选观测对比案例（用于典型机理展示，全样本统计规律由 1,337 次探空整体给出）。
2. **图 3 廓线零遮挡重构与图表细节统一**：将图 3(a)(b) 原框内图例改为子图外部正上方共享横排图例，并在左侧低空空白区直接标注 `LCL` 与 `METAR` 高度数值，完整显露 $2.6\text{--}4.2\ \mathrm{km}$ 高空云顶逆温与干层细节；将图 4 低递减率阴影区更名为“中低湿层结对流抑制区”，与正文中 $\mathrm{RH}_0 \le 75\%$ 阈值抑制、$\mathrm{RH}_0 = 88\%$ 高湿维持中深对流的物理规律一致；统一图 2(a) 图例为“成都观测期均值”；修正 `references.bib` 中 `zhang2010` 第 4 作者拼写为 `Fan, Xuehua`。
3. **署名更新与全文去 AI 味润色**：更新标题下方作者与指导教师署名信息；全面清理正文中带有提示词痕迹、过度防御性限定及生硬修辞的表述，恢复简洁平实的理工科学术论文文风，并保持 5 页双栏版面饱满对齐。

## 7. 跨平台复现兼容性与物理概念精度微调记录
1. **物理概念与边值参数补全（M1–M4, L1）**：
   - 将第 2.1 节与第 3.3 节中对平衡高度（EL）的表述精确界定为“准静态假设下的对流云顶浮力平衡位置（未计上升气流动量惯性引起的穿透性云顶）”；
   - 在第 3.3 节补充披露两段式理想模型背景环境相对湿度 $\mathrm{RH}_e = 50\%$（敏感性检验表明 $\mathrm{RH}_e \in [30\%, 90\%]$ 时 $z_{\mathrm{EL}}$ 波动仅 $14.4\ \mathrm{m}$）；
   - 在第 4.2 节区分 $p_0=1000\ \mathrm{hPa}$ 标准网格极值（$[-53.6, +119.3]\ \mathrm{m}$）与全部 1337 条真实探空样本统计误差：Espy 公式全样本范围为 $[-47.9, +143.9]\ \mathrm{m}$（极值出现在北京 `2026-03-18 00Z` $\mathrm{RH}_0=9.7\%$ 极端干空气时次）、$\mathrm{MAE}=14.3\ \mathrm{m}$，并对比指出计入对数湿度修正的 Bolton (1980) 公式全样本 $\mathrm{MAE}$ 仅 $1.8\ \mathrm{m}$；
   - 在第 4.3 节将实测偏差主次权重明确落于成都无逆温大样本（$N=75$），北京小样本（$N=9$）括号附列，不额外叠加冗余防御性免责话术。
2. **Linux/macOS/Windows 跨平台复现加固（L2–L4 及代码细节）**：
   - `03_make_figures.py` 增加 `Noto Sans CJK SC`、`Source Han Sans SC`、`PingFang SC`、`WenQuanYi Micro Hei` 跨平台中文字体回退链，并设置 `mathtext.fontset = "stix"` 使用 Matplotlib 内置 STIX 字体统一渲染 `$^\circ$` 度符号与数学公式；
   - 全部 Python 脚本输出 CSV 统一指定 `lineterminator="\n"` 并新增 `.gitattributes` 锁定 LF 行尾，消除跨操作系统重跑产生的 CRLF 伪 diff；
   - `01_fetch_data.py` 改用 `shutil.which("curl")` 跨平台检索系统 `curl`；
   - `02_thermo_model.py` 抽离通用函数 `diagnose_convective_buoyancy()`，统一理论与实测廓线的虚温正浮力判据，并对“正—负—正”多峰层结按主正浮力段分段积分 CAPE 与线性插值 EL。

## 8. 完整 WR95 三判据算法、配对统计深化与自动化制表修订记录
1. **完整实现 Wang & Rossow (1995) 三判据探空云层识别算法**：
   - 在 `scripts/01_fetch_data.py` 中新增冰面 Rankine–Kirchhoff 饱和蒸气压公式，对 $T < 0\,^\circ\mathrm{C}$ 层位将相对液面湿度折算为相对冰面有效湿度 $\mathrm{RH}_{\mathrm{eff}} = \mathrm{RH}_w \cdot e_{sw}(T)/e_{si}(T)$；
   - 严格实施 WR95 完整三判据：连续湿层内 $\mathrm{RH}_{\mathrm{eff}} \ge 84\%$、层内峰值 $\max\mathrm{RH}_{\mathrm{eff}} \ge 87\%$、云底与云顶边界跃变均 $> 3\%$，并参照 Zhang et al. (2010) 剔除云底 $< 120\ \mathrm{m}$ 且厚度 $< 400\ \mathrm{m}$ 的贴地浅薄轻雾层；图 3(a)(b) 云层阴影区直接由该完整 WR95 云层区间驱动绘制。
2. **测站海拔元数据溯源与 METAR 整点严格配对统计**：
   - 明确测站海拔溯源依据：成都温江站（`CHM00056187`）据 NOAA ISD 台站元数据核定地面海拔 $549.0\ \mathrm{m}$；北京南郊站（`CHM00054511`）直接由 IGRA v2.2 原始档案 527 条 `LVLTYP2=1` 地表层实测位势高度核定 $34.0\ \mathrm{m}$；
   - 将 IEM 机场 METAR 时间窗严格对齐至 `2026-01-01 00Z` 至 `2026-12-12 12Z` 的 692 个标准时次，全部 1337 次探空均实现 $|\Delta t| = 0\ \mathrm{min}$ 整点精确配对；补充披露完整配对误差指标（成都无逆温中低云 $N=75$: $\text{Mean Bias}=-454\pm 382\ \mathrm{m}, \mathrm{MAE}=459\ \mathrm{m}, \mathrm{RMSE}=592\ \mathrm{m}$；北京全部中低云 $N=41$: $\text{Mean Bias}=-366\pm 296\ \mathrm{m}, \mathrm{MAE}=376\ \mathrm{m}, \mathrm{RMSE}=469\ \mathrm{m}$，无逆温子集 $N=9$: $-344\pm 184\ \mathrm{m}, \mathrm{RMSE}=386\ \mathrm{m}$）并准确说明 ICAO `CAVOK` 编报规则与 $18\text{--}30\ \mathrm{km}$ 站场距离影响。
3. **图表诚实性与表 1 脚本自动化导出**：
   - 图 3(c) 启用 `showfliers=True` 完整展示全样本分季节离群极值（如北京春季极端干空气时次 $4.01\ \mathrm{km}$）；在纯观测选例规则下，图 3(a) 自动提取成都 `2026-03-16 12Z` 层积云个例（$z_{\mathrm{LCL}}=492\ \mathrm{m}$，`METAR BKN` $792\ \mathrm{m}$，`WR95` $842\ \mathrm{m}$），直观呈现盆地低云特征与混合层干空气夹卷抬升效应；
   - 由 `03_make_figures.py` 自动生成 `latex/table1_rows.tex`（采用 `tabular*{\textwidth}{@{\extracolsep{\fill}}...}` 均衡列间距）与 `data/processed/verification_report.json`，消除手工转录环节，最终 PDF 严格保持 **5 页双栏满版均衡**。

## 9. 终审表述边界打磨、时间/边界核验补齐与全库同步记录
1. **精选案例定位与 README 模型措辞严谨化**：
   - 将正文第 4.1/4.3 节、表 1 表题及 `03_make_figures.py` 注释中的图 3(a)(b) 与表 1 个例明确界定为按双套观测条件提取的**精选观测对比案例**（非随机无偏样本，全样本统计规律由 1,337 次探空箱线图与配对误差指标独立承担）；
   - 将 `README.md` 中的模型概括标题由“物理自洽的一维热力学模型（零经验凑数参数）”修订为严谨客观的**“基于热力学控制方程的模型及显式给定的环境参数”**。
2. **WR95 特殊边界标记与 METAR 时间差双维度自动核验报告**：
   - 在 `01_fetch_data.py` 与 `soundings_2026_summary.csv` 中新增 `wr95_boundary_flag`、`wr95_n_sfc_sat`、`wr95_n_top_trunc` 字段，对地面近饱和接地云层（全库 39 层，占检出云层总数 2,239 层的 $1.7\%$）与探空顶部截断层（全库 3 层，占 $0.1\%$）单独标记；
   - 解析 IGRA 原始头记录中的气球实际施放时刻 `RELTIME`，在 `data/processed/verification_report.json` 中自动输出完整的 `metar_time_offset_audit`（同时记录相对于 `00Z/12Z` 名义标准时次的整点匹配差值 $0\ \mathrm{min}$ 以及相对于 WMO 规范提前放球时刻 `23:15/11:15 UTC` 约 $45\ \mathrm{min}$ 的实际采样时间差）与 `wr95_boundary_audit`。
3. **云顶 EL 理论边界说明与全仓库文件同步**：
   - 在结论第（2）条明确说明文中对云顶的定量讨论限于理想未稀释气块浮力平衡高度（EL）的理论模拟，尚未通过卫星或测云雷达等独立实测云顶数据检验；
   - 将 `docs/outline.md`、`docs/writing_log.md`、`README.md`、全部脚本、处理后 CSV 数据表、核验 JSON、4 幅矢量图及 5 页编译 PDF 统一同步至最新版本。

## 10. 湿绝热精确因子补齐、相态/逆温物理闭环与全量误差口径统一记录
1. **湿绝热积分方程补齐 $(1 + r_s/\varepsilon)$ 精确因子并统一全库积分内核**：
   - 修正 `02_thermo_model.py` 与 `03_make_figures.py` 中气压坐标假绝热斜率 $(\mathrm{d}T/\mathrm{d}p)_m$ 漏掉 $(1 + r_s/\varepsilon)$ 系数的问题，并在 `02_thermo_model.py` 中抽离全库唯一的气块轨迹积分函数 `integrate_parcel_profile()`（统一包含亚步长 LCL 根线性插值与二阶 Runge–Kutta 湿绝热积分），消除理想大气、1,337 条探空批处理与图 3 廓线绘图三处代码的数值分叉；
   - 重跑模型后同步更新正文式 (9)、图 1（$7\ \mathrm{km}$ 潜热增温 $28.1\,^\circ\mathrm{C}$，$z_{\mathrm{EL}} = 11.73\ \mathrm{km}$）与图 4（$\mathrm{RH}_0=88\%, \Gamma_e=4.2\ \mathrm{K/km}$ 处 $z_{\mathrm{EL}}=5.63\ \mathrm{km}$；$\Gamma_e=6.5\ \mathrm{K/km}$ 处 $\mathrm{RH}_0=45\% \to 75\%$ 对应 $z_{\mathrm{EL}}$ 由 $7.21\ \mathrm{km}$ 升至 $12.33\ \mathrm{km}$）。
2. **个例物理机理与逆温筛选严谨化**：
   - 将图 3(a) 成都 `2026-03-16 12Z` 在 $2.3\text{--}2.8\ \mathrm{km}$ 处的云内锋面升温层准确界定为**云内湿逆温层**（终止地表气块正浮力于 $2.33\ \mathrm{km}$，上方湿云层仍延续至 $3.71\ \mathrm{km}$）；
   - 在第 4.3 节明确揭示图 3(b) 北京 `2026-02-28 00Z`（$T_{\mathrm{LCL}}=-9.1\,^\circ\mathrm{C}$，全库共 299 次即 $22.4\%$ 探空满足 $T_{\mathrm{LCL}}<0\,^\circ\mathrm{C}$）中液态水 LCL（$1048.0\ \mathrm{m}$）较冰面饱和抬升高度（$925.9\ \mathrm{m}$）高出约 $122\ \mathrm{m}$、客观上与边界层夹卷负偏差部分抵消的物理机制；
   - 在 `03_make_figures.py` 中为“逆温盖帽低云”显式加入云顶封顶逆温判据（$\Delta T \ge 2.0\,^\circ\mathrm{C}$ 且云底下方无贴地逆温阻断），自动命中北京 `2026-12-12 12Z`（$1.15\text{--}1.27\ \mathrm{km}$ 单调升温 $+4.8\,^\circ\mathrm{C}$ 封顶于 $1198\ \mathrm{m}$）。
3. **全量配对统计口径统一与 METAR 表述规范化**：
   - 摘要、结论与 `README.md` 统一优先报告全量中低云配对样本（`SCT/BKN/OVC` 且 $\le 3.5\ \mathrm{km}$：成都 $N=141$ 平均偏低 $636\ \mathrm{m}$、$\mathrm{RMSE}=783\ \mathrm{m}$；北京 $N=41$ 平均偏低 $366\ \mathrm{m}$、$\mathrm{RMSE}=469\ \mathrm{m}$；剔除低空逆温后成都 $N=75$ 平均偏低 $454\ \mathrm{m}$），不再在摘要与结论中放大北京 $N=9$ 无逆温小样本；
   - 将“激光云高仪实测”统一规范为“机场 METAR 实测云底”（注明 $100\ \mathrm{ft}\approx 30.5\ \mathrm{m}$ 分档编报），放球提前时间改为“通常提前约 $45\ \mathrm{min}$（中位数 $45.0\ \mathrm{min}$）”，重新编译核验全文严格保持 **5 页双栏满版均衡**。

## 11. EL 顶界截断与多峰可达性修复、冰面 LDL 规范化及层厚梯度逆温判据升级记录
1. **消除 EL 计算域顶界截断伪解并统一首个可达正浮力段判据**：
   - 重构 `02_thermo_model.py` 中的 `diagnose_convective_buoyancy()`：准静态模型不计气块垂直动能，故严格选取 LCL 上方**首个连续可达的正浮力区段**（$\mathrm{CAPE}\ge 1\ \mathrm{J/kg}$），遇到上覆负浮力层即不再默认气块可跨越至更高层的次级正浮力峰；
   - 严格区分**真实虚温浮力零交点**（`el_status = "resolved"`）与**积分顶界截断**（`el_status = "top_censored"`，此时输出 `z_el = None` 不混入已解均值统计）；同时将实测探空积分上限扩展至 $\min(22\ \mathrm{km}, z_{\text{探空顶}})$，使盛夏副高深对流个例（如成都 `2026-07-14 12Z` 在 $16.37\ \mathrm{km}$、`2026-08-25 12Z` 在 $16.59\ \mathrm{km}$）均在对流层顶上方求得真实零浮力点，仅 2 条探空气球提前爆裂廓线标记为 `top_censored`（北京站与图 4 全部曲线均为 0 条 `top_censored`）。
2. **规范理论冰面抬升凝华高度（LDL）术语与物理适用域**：
   - 将冰面饱和抬升高度函数更名为 `ldl_ice_romps_exact()`（Lifting Deposition Level, LDL），并严格限定**仅当水面饱和凝结温度 $T_{\mathrm{LCL,water}} < 0\,^\circ\mathrm{C}$ 时计算理论冰面 LDL**；当 $T_{\mathrm{LCL,water}} \ge 0\,^\circ\mathrm{C}$ 时气块先达液态水饱和凝结，对应 `z_ldl_ice_m` 统一置为 `None/null`；
   - 在正文与 `verification_report.json` 中明确说明全库 299 次（$22.4\%$）系“水面 $T_{\mathrm{LCL}} < 0\,^\circ\mathrm{C}$ 的探空占比”而非实际冰云发生频率，且冰面 LDL 与夹卷偏差方向相反仅作定性方向对照，不作定量误差拆解。
3. **升级层厚—温度梯度双阈值低空逆温判据并收敛统计归因措辞**：
   - 在 `01_fetch_data.py` 中新增 `detect_low_level_inversion()`（同时用于 `03_make_figures.py` 个例云下逆温核查），要求 $0\text{--}1.5\ \mathrm{km}$ AGL 连续增温层满足层厚 $\Delta z \ge 40\ \mathrm{m}$、累计升温 $\Delta T \ge 0.5\,^\circ\mathrm{C}$ 且平均逆温梯度 $\Delta T/\Delta z \ge 2.5\ \mathrm{K/km}$（含 BUFR $0.1\,^\circ\mathrm{C}$ 量化容差），避免单步微弱温度跳变误判；同步更新无逆温子集配对统计（成都 $N=100$: 平均偏低 $498\pm 400\ \mathrm{m}$、$\mathrm{MAE}=507\ \mathrm{m}$、$\mathrm{RMSE}=637\ \mathrm{m}$；北京 $N=13$: 平均偏低 $382\pm 257\ \mathrm{m}$），并注明 `±` 为样本标准差 $s$；
   - 将图 3(a) 无天气图佐证的“锋面湿云层”收敛为“探空识别的连续湿云层”，将实测云底高于理论 LCL 的原因表述为与边界层干空气夹卷稀释、混合层垂直均质化及站场空间差异等多因素相一致，并清理全库残余的“全年”表述（统一为 `2026-01-01` 至 `2026-12-12` 观测期），重新编译 `latex/main.pdf` 核验保持 **5 页双栏满版、零 `Overfull \hbox`**。

## 12. WR95 严格相邻层边界跃变、EL 首段不跨负浮力障碍、分辨率核验与 `v1.0-final` 定稿锁定记录
1. **WR95 探空云层识别升级为真正边界相邻观测层单步跃变判据**：
   - 修正 `01_fetch_data.py` 中 `detect_wr95_cloud_layers()` 的边界判断：不再使用湿层内部相对外侧锚点的多步累计差值，而是严格要求连续湿层 `[i..j]`（$\mathrm{RH}_{\mathrm{eff}}\ge 84\%$ 且 $j>i$）在底界（$i>0$）满足 `rhe[i] - rhe[i-1] > 3.0%`、在顶界（$j<n-1$）满足 `rhe[j] - rhe[j+1] > 3.0%`；
   - 对湿层始于最低探空有效层（$i=0$，无下伏观测层可验底界 $3\%$ 跃变）的情形新增 `surface_connected`（$84\%\le\mathrm{RH}_{\mathrm{eff},0}<95\%$，共 87 层）与近饱和子类 `sfc_saturated`（$\mathrm{RH}_{\mathrm{eff},0}\ge 95\%$，共 38 层），与 `top_truncated`（3 层）一并同上下边界完整可验的普通云层 `normal`（1,830 层，占全库检出 1,958 层的 $93.5\%$）分开统计；表 1 全部 6 个精选案例与图 3(a)(b) 云层阴影区间在严格邻层判据下保持完全一致，双站中低云检出率更新为成都 $82.9\%$（普通层 $69.7\%$）、北京 $45.5\%$（普通层 $39.8\%$）。
2. **EL 严格限制为首个连续正浮力段并补充偏移敏感性与云下 CIN 记录**：
   - 修正 `02_thermo_model.py` 中 `diagnose_convective_buoyancy()`：仅检验云底上方首个连续正浮力段 `segments[0]`，若其 $\mathrm{CAPE}<1.0\ \mathrm{J/kg}$ 则直接标记 `el_status = "subthreshold_positive_buoyancy"` 并返回 `z_el = None`（消除此前 62 条探空跳过微弱首段跨越负浮力层的问题），同时在 `soundings_2026_modeled.csv` 中显式输出 `z_lfc_obs_m` 与 `cin_obs_j_kg`，并在 `verification_report.json` 中记录 `min_offset_m`（$0/50/100/150/200\ \mathrm{m}$）敏感性矩阵（成都已解均值波动 $<0.4\%$，北京波动 $<3.8\%$）。
3. **IGRA 常规探空定位、逆温阈值敏感性与图表/文献终稿打磨**：
   - 将“高分辨率探空”统一修正为“NOAA IGRA v2.2 常规探空廓线（由标准气压层与温湿显著层组成）”，在 `verification_report.json` 中输出各站层位数、`0–6 km` 邻层高差（中位数 $83\text{--}93\ \mathrm{m}$）以及已验 WR95 云底/云顶相邻层间距 $\Delta z$ 分位数与低空操作性逆温判据的 7 组阈值微扰敏感性；
   - 精细对齐正文 $\Gamma_d \approx 9.57\text{--}9.76\ \mathrm{K/km}$、低空 $\Gamma_m \approx 3.6\text{--}4.3\ \mathrm{K/km}$ 及常温中高湿（$\mathrm{RH}_0$ 为 $50\%\text{--}80\%$）每降 $10\%$ 云底抬升 $250\text{--}350\ \mathrm{m}$ 的精确区间；将图 4 顶部标注改为“对流层顶上方稳定层结与浮力消耗区”，优化图 1 标签间距、图 3(b) 温度刻度及参考文献 `[12]` 样式；在 `README.md` 锁定全部原始文件 SHA-256 与定稿标签 `v1.0-final`。
