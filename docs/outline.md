# 论文大纲（立项确认存档版）

> **过程档案说明**：本文件保留开题立项阶段经审校确认的初始大纲快照（初始规划 8 篇核心参考文献）；后续在两轮同行复算与排版精调中逐步扩充至终稿的 14 篇权威文献，完整演进记录见 [`docs/writing_log.md`](writing_log.md)。

## 一、论文基本信息与排版规划

- **论文题目**：基于湿空气热力学的云层高度影响因素分析与一维绝热抬升建模——以成都温江与北京南郊探空对比为例
- **课程定位**：《热工基础》课程论文（紧扣理想气体混合物、湿空气状态参数、含湿量与露点、热力学第一定律绝热膨胀、变潜热 Clausius–Clapeyron 相变方程及潜热释放等核心概念）
- **排版格式**：中文 LaTeX 双栏排版（`ctexart` + `twocolumn` + `gbt7714` 国家标准参考文献格式）
- **篇幅与图表**：正文 + 图表 + 参考文献共 **4–5 页**（主次权重：云底高度 LCL 占 70%，云顶高度 EL 与非绝热偏差讨论占 30%），含 **4 幅**基于真实公开探空数据与热力学数值模型绘制的矢量图（PDF）及 **1 张**对比三线表。

---

## 二、章节结构

### 标题、摘要与关键词（约 0.35 页）
- **摘要**：阐明云层高度（云底离地高度与对流云顶高度）的湿空气热力学机理；建立满足含湿量守恒与变潜热相变的一维准静态绝热气块抬升模型；结合 NOAA IGRA v2.2 公开探空数据集中成都温江站（`CHM00056187`）与北京南郊站（`CHM00054511`）实测廓线及邻近国际机场公开 METAR 实测云底记录进行对比验证，定量揭示地表温湿状态与大气垂直层结对云高的控制规律。
- **关键词**：云层高度；抬升凝结高度（LCL）；湿空气热力学；含湿量守恒；绝热抬升模型；探空廓线

### 1. 引言（约 0.45 页）
- 云层高度在辐射能量收支、航空气象及局地水循环中的基础作用。
- 从《热工基础》“未饱和湿空气绝热膨胀降温达露点凝结，继而释放汽化潜热继续膨胀”视角切入，拆解“何处起云（云底）”与“能长多高（云顶）”两个子问题。
- 简述本文建模与双站实测验证路线。

### 2. 云层高度的热力学界定与影响因素梳理（约 0.65 页）
- **2.1 云底高度与云顶高度的热力学界定**：抬升凝结高度（LCL，离地相对高度 AGL）与浮力平衡高度（EL）。
- **2.2 核心影响因素分级归纳**：
  1. 地表湿空气状态参数（相对湿度 $\mathrm{RH}_0$、干球温度 $T_0$、温露差 $T_0 - T_{d0}$ 及测站气压 $p_0$）；
  2. 大气垂直层结稳定度（环境温度递减率 $\Gamma_e$、逆温层抑制、对流层顶高度）与地表比湿（潜热能源）；
  3. 下垫面地形与昼夜边界层通量特征（盆地水汽汇聚 vs 半干旱季风平原）。

### 3. 一维湿空气绝热抬升热力学模型（约 1.15 页）
- **3.1 基本假设与控制方程**：理想气体混合物、静力平衡 $\mathrm{d}p = -\rho_e g\,\mathrm{d}z$ 与准静态无夹卷绝热过程。
- **3.2 云底高度（LCL）推导与求解**：
  - 热力学第一定律导出干绝热膨胀 Poisson 关系与干绝热递减率 $\Gamma_d = g/c_{pm}$；
  - 未凝结阶段含湿量（水汽混合比 $r_v$）守恒，水蒸气分压随总压成比例下降 $e(p) = e_0(p/p_0)$；
  - 计入比热容差引起的变潜热关系 $L_v(T) = L_{v0} + (c_{pv}-c_l)(T-T_{\mathrm{ref}})$，积分 Clausius–Clapeyron 方程得到 $e_s(T)$ 并数值求解 $z_{\mathrm{LCL}}$；
  - 与 Romps (2017) Lambert $W$ 精确解析解及 Espy 线性经验公式对比。
- **3.3 凝结后湿绝热过程与云顶高度（EL）估算**：
  - 计入相变潜热源项导出湿绝热递减率 $\Gamma_m < \Gamma_d$；
  - 引入“对流层线性递减 + 对流层顶等温/逆温稳定层”两段式环境温度廓线 $T_e(z)$，由正浮力区上界 $T_p(z_{\mathrm{EL}}) = T_e(z_{\mathrm{EL}})$ 闭合求解云顶高度 EL。

### 4. 模型数值模拟与成京双站真实探空验证（约 1.50 页）
- **4.1 权威公开数据与处理规范**：NOAA NCEI IGRA v2.2 成都温江站（`CHM00056187`，$z_0 = 549.0\,\mathrm{m}$）与北京南郊站（`CHM00054511`，$z_0 = 32.5\,\mathrm{m}$）探空记录（统一换算为离地高度 $z_{\mathrm{AGL}} = z_{\mathrm{MSL}} - z_0$）；结合 Wang & Rossow (1995) 探空相对湿度判据（$\mathrm{RH} \ge 87\%$）与邻近机场（成都双流 `ZUUU`、北京首都 `ZBAA`）公开 METAR 实测云底报文交叉验证。
- **4.2 热力学参数敏感性分析**：气块热力相变轨迹（图 1）、$T_0\text{-}\mathrm{RH}_0$ 对 LCL 控制规律与 Espy 误差场（图 2）、$\Gamma_e$ 与地表湿度对云顶 EL 的敏感性（图 4）。
- **4.3 成都温江 vs 北京南郊实测对比与偏差讨论**：典型个例垂直廓线与多时次统计分布对比（图 3、表 1）；讨论边界层夹卷、低空逆温抑制及高空外源平流成云导致的模型偏差机理。

### 5. 结论（约 0.35 页）
- 总结云底与云顶高度的主控热力学因子及模型适用边界。

### 参考文献（约 0.30 页，GB/T 7714 规范，共 8 篇）
1. 沈维道, 童钧耕. 工程热力学[M]. 5版. 北京: 高等教育出版社, 2016.
2. Romps D M. Exact expression for the lifting condensation level[J]. *Journal of the Atmospheric Sciences*, 2017, 74(12): 3891-3900.
3. Lawrence M G. The relationship between relative humidity and the dewpoint temperature in moist air: A simple conversion and applications[J]. *Bulletin of the American Meteorological Society*, 2005, 86(2): 225-233.
4. Bolton D. The computation of equivalent potential temperature[J]. *Monthly Weather Review*, 1980, 108(7): 1046-1053.
5. Durre I, Yin X, Vose R S, et al. Enhancing the data coverage in the Integrated Global Radiosonde Archive[J]. *Journal of Atmospheric and Oceanic Technology*, 2018, 35(9): 1753-1770.
6. Durre I, Yin X, Vose R S, et al. Integrated Global Radiosonde Archive (IGRA), Version 2[DS/OL]. NOAA National Centers for Environmental Information, 2016. DOI: 10.7289/V5X63K0Q.
7. Wang J, Rossow W B. Determination of cloud vertical structure from upper-air observations[J]. *Journal of Applied Meteorology*, 1995, 34(10): 2243-2258.
8. Wallace J M, Hobbs P V. Atmospheric science: An introductory survey[M]. 2nd ed. Amsterdam: Academic Press, 2006.
