# SWAT → SWAT+ → Fortran 源码 → AI 耦合优化｜分块学习指南

> **文档定位**：面向零基础学习者的系统化分块学习手册（按知识依赖顺序组织，不含固定时间安排）。全面打通 **基础版 SWAT2012 机理 → 最新版 SWAT+（v61.0+）架构 → Fortran 源码调试 → AI 耦合优化五条路线**，并与本仓库 SRTP 课题“陆海连续体无机氮（DIN）输移”紧密衔接。  
> **课题关联文档**：[SRTP 主线 README](../../README.md) · [技术路线阅读入口](../00_阅读入口.md) · [模型方法沉淀](模型方法沉淀.md)

---

## 目录（分块直达）

- [学习路线与模块依赖总图](#mod0)
- [模块一｜基础版 SWAT（SWAT2012）物理机理与数学内核](#mod1)
- [模块二｜最新版 SWAT+（v61.0+）架构升级与建模实战](#mod2)
- [模块三｜Fortran 源码解剖与调试指南](#mod3)
- [模块四｜SWAT + AI 耦合优化五条路线与避坑指南](#mod4)
- [模块五｜全阶段文献索引与 DOI 速查表](#mod5)

---

<a id="mod0"></a>
## 学习路线与模块依赖总图

```text
[模块一：基础版 SWAT2012]
  吃透两级空间离散、水量平衡与 5 大氮库方程
          │
          ▼
[模块二：最新版 SWAT+ (v61.0+)]
  掌握对象连接(*.con)、景观单元(LSU)、决策表(*.dtl)、gwflow 与 QSWAT+ 实战
          │
          ▼
[模块三：Fortran 源码解剖]
  掌握极简 Fortran 语法 → Debug 编译 → 主干调用链 → 核心结构体 → 改行验证
          │
          ▼
[模块四：SWAT + AI 耦合优化]
  路线1(代理率定) → 路线2(LSTM残差+SHAP) → 路线3(FTorch源码内嵌) / 路线4(可微水文) / 路线5(遥感同化)
```

### 为什么按此顺序学，以及如何衔接本项目
1. **先基础版、再最新版**：过去二十年绝大多数文献、参数经验范围和理论手册都以 SWAT2009/2012 为基准；先吃透 HRU 水量平衡和 5 大氮库公式，再看 SWAT+ 才不会迷失在数据结构里。
2. **新研究与源码改造首选 SWAT+（v61.0+）**：SWAT2012 是老式过程化 Fortran（全局大数组、硬编码拓扑、无坡面—河漫滩连通）；SWAT+ 采用现代 Fortran 模块化与衍生类型（`derived type`），通过 `*.con` 定义任意对象拓扑、通过决策表（`*.dtl`）刻画复杂水库与农事规则、通过 `gwflow` 显式模拟分布式地下水与硝酸盐滞后，是接入 AI 的理想现代骨架。
3. **与 SRTP DIN 陆海连续体的直接对应**：在 [模型方法沉淀](模型方法沉淀.md) 中，SWAT / SWAT–MODFLOW 被列为流域水量与氮素输送的过程框架候选；SWAT+ 的 **LSU 河漫滩反硝化截留**、**`gwflow` 地下水硝酸盐跨年滞后**与**决策表水库/治污调度**，能够补足静态清单模型（NEWS2 / MARINA）难以刻画水文脉冲与跨年遗留氮的短板。

---

<a id="mod1"></a>
## 模块一｜基础版 SWAT（SWAT2012）物理机理与数学内核

### 1. 空间离散体系：两级划分与经典局限
SWAT2012 采用自上而下的固定树状结构：**流域（Basin） → 子流域（Subbasin） → 水文响应单元（HRU）**。

1. **子流域（Subbasin）**：基于 DEM 提取河网与分水岭划分，**具有明确空间位置与上下游拓扑关系**，每个子流域对应一条主河道（Reach）。
2. **水文响应单元（HRU, Hydrologic Response Unit）**：在子流域内部，将**相同土地利用 × 相同土壤类型 × 相同坡度分级**的像元合并为一个均质计算单元。
   - **关键认知（也是旧版核心局限）**：SWAT2012 中 HRU **没有空间位置和相互邻接关系**。同一子流域内的高地农田 HRU 和河岸林地 HRU 之间无法互相汇流——每个 HRU 独立计算水、沙、养分后，按面积加权汇总直接进入所属子流域的主河道。这一缺陷正是后来 SWAT+ 引入景观单元（LSU）和对象连接文件（`*.con`）的根本原因。

### 2. 两大计算阶段（Land Phase & Routing Phase）

#### 阶段 A：陆面阶段（Land Phase）——在每个 HRU 上逐日计算
- **土壤水量平衡主方程**：
  $$SW_t = SW_0 + \sum_{i=1}^{t}\left(R_{\text{day}} - Q_{\text{surf}} - E_a - w_{\text{seep}} - Q_{\text{gw}}\right)$$
  - $SW_t$：第 $t$ 天末土壤剖面含水量（mm）；$SW_0$：初始含水量（mm）；
  - $R_{\text{day}}$：第 $i$ 天降水量（mm，含降雨与融雪）；
  - $Q_{\text{surf}}$：地表径流（mm），日尺度常用 **SCS-CN 曲线数法**（随土壤前期含水量动态调整 `CN2`），亚日尺度可选 **Green-Ampt** 下渗法；
  - $E_a$：实际蒸散发（mm），先算潜在蒸散发 PET（Penman-Monteith / Priestley-Taylor / Hargreaves），再扣除冠层截留，按土壤蒸发补偿系数 `ESCO` 分配土壤蒸发与植物蒸腾；
  - $w_{\text{seep}}$：离开土壤剖面底部的总渗漏量（mm），补给浅层含水层或深层不可逆渗漏（`RCHRG_DP`）；
  - $Q_{\text{gw}}$：浅层含水层排向河道的回归流/基流（mm），受地下水滞后参数 `GW_DELAY` 与退水系数 `ALPHA_BF` 控制。
- **土壤侵蚀**：采用修正通用土壤流失方程（**MUSLE**），用“地表径流量 × 洪峰流量”的径流能量因子取代降雨动能因子，实现按次降雨事件估算输沙。
- **作物生长与农事管理**：基于 **潜在热量单位（PHU，积温）** 驱动叶面积指数（LAI）、根深、生物量积累与养分吸收；管理文件（`.mgt`）按固定日期或 PHU 比例触发种植、施肥、耕作、灌溉与收割。
- **土壤氮循环：5 大氮库与转化路径（重点衔接 DIN）**：
  SWAT 将每一层土壤中的氮划分成 **3 个有机氮库 + 2 个无机氮库**：

```text
           [施肥 / 固氮 / 降雨(RCN) / 作物残茬]
                         │
        ┌────────────────┼────────────────┐
        ▼                ▼                ▼
  [新鲜有机氮] ──► [活跃有机氮] ◄──► [稳定有机氮]
        │                │
        └───────┬────────┘   (矿化 ↔ 固持: nminrl)
                ▼
         [铵态氮 NH4+] ──► (氨挥发 NH3↑)
                │
                │  (硝化作用: nitvol)
                ▼
         [硝态氮 NO3-] ──┬──► 反硝化损失 (N2 / N2O↑, 湿润厌氧触发 SDNCO / CDN)
                          ├──► 作物根系吸收 (生物量积累)
                          ├──► 地表径流 + 侧向壤中流迁移 (受 NPERCO 调节)
                          └──► 垂直淋溶进入浅层地下水 (nlch) ──► 跨年滞后进入河道 (HLIFE_NGW)
```

  - $\text{NO}_3^-$ 不易被土壤负电荷胶体吸附，**极易随地表径流、壤中流及渗漏进入地下水**；$\text{NH}_4^+$ 易被胶体吸附，主要通过硝化转为 $\text{NO}_3^-$ 或随泥沙颗粒/强径流流失，并受温度和水分控制发生氨挥发。
  - 未被当季作物吸收的氮既可进入有机氮库缓慢矿化，也可随 $w_{\text{seep}}$ 淋溶进入浅层含水层，受 `GW_DELAY` 与 `HLIFE_NGW`（地下水硝酸盐半衰期）调控**跨年滞后释放到河道**，对应农业遗留氮（Legacy N）机制。

#### 阶段 B：河道演进阶段（Routing Phase）——在河网与水库中向下游推演
1. **河道水量演进**：可选 **变蓄量法（Variable Storage）** 或 **马斯京根法（Muskingum）**，同时扣除河道蒸发与河床渗漏损失。
2. **河道泥沙演进**：对比水流输沙能力与当前含沙量，判定冲刷或淤积。
3. **河道内水质转化（QUAL2E 骨架）**：模拟河道内藻类吸收、有机氮水解 $\to \text{NH}_4^+$、$\text{NH}_4^+ \to \text{NO}_2^- \to \text{NO}_3^-$ 两步硝化及底泥释放；水库、池塘与湿地则按水力停留时间和沉降速率产生截留。

### 3. 核心敏感参数速查表

| 模块 | 参数名 | 所属文件 | 物理含义 | 调参影响方向（数值增大时） |
|---|---|---|---|---|
| **产流** | `CN2` | `.mgt` | II 类前期湿润条件曲线数 | 地表径流 $\uparrow$、下渗与基流 $\downarrow$ |
| **蒸散发** | `ESCO` | `.hru` | 土壤蒸发补偿系数（0–1） | 从深层土壤抽取蒸发能力 $\downarrow$，实际 ET $\downarrow$ |
| **土壤水** | `SOL_AWC` | `.sol` | 土壤有效持水能力 | 土壤蓄水能力 $\uparrow$、产流与淋溶 $\downarrow$ |
| **基流** | `ALPHA_BF` | `.gw` | 基流退水系数（1/天） | 地下水对补给响应变快、洪峰退水变陡 |
| **基流** | `GW_DELAY` | `.gw` | 渗漏到达浅层含水层延迟天数 | 基流峰值推迟且过程更平缓 |
| **基流** | `GWQMN` | `.gw` | 产生回归流的浅层含水层阈值水深 | 阈值越高越不容易产生基流 |
| **基流** | `RCHRG_DP` | `.gw` | 深层含水层不可逆渗漏比例 | 离开流域系统（不回河道）水量损失 $\uparrow$ |
| **氮输移** | `NPERCO` | `.bsn` | 硝酸盐表面径流分配系数（0–1） | 进入地表径流的 $\text{NO}_3^-$ 比例 $\uparrow$，垂直淋溶比例相对 $\downarrow$ |
| **氮矿化** | `CMN` | `.bsn` | 活跃有机氮腐殖质矿化速率常数 | 有机氮转化为无机氮速率 $\uparrow$ |
| **反硝化** | `CDN` | `.bsn` | 反硝化速率常数 | 湿润厌氧条件下 $\text{NO}_3^-$ 脱氮损失 $\uparrow$ |
| **反硝化** | `SDNCO` | `.bsn` | 触发反硝化的土壤含水量阈值 | 阈值越低越容易触发反硝化脱氮 |
| **地下水氮** | `HLIFE_NGW` | `.gw` | 浅层含水层中 $\text{NO}_3^-$ 半衰期（天） | 地下水硝酸盐衰减变慢，基流输氮 $\uparrow$ |
| **大气沉降** | `RCN` | `.bsn` | 降雨中无机氮平均浓度（mg N/L） | 湿沉降直接输入地表的无机氮 $\uparrow$ |
| **农田残茬** | `RSDCO` | `.bsn` | 植物残茬分解速率系数 | 新鲜有机氮释放速率 $\uparrow$ |
| **河道硝化** | `BC1` / `BC2` | `.swq` | 河道 $\text{NH}_4^+ \to \text{NO}_2^-$ 与 $\text{NO}_2^- \to \text{NO}_3^-$ 速率 | 河道内无机氮形态向硝态氮转化加快 |

### 4. 模块一验收与必读文献（可点击 DOI）
- [ ] 通读 Arnold (1998) 与 Gassman (2007)，建立流域模型整体框架认知
- [ ] 精读 Neitsch (2011) 理论手册 Section 1、Section 2（水文）、Section 3（氮循环）、Section 7（河道演进）
- [ ] 掌握 Arnold (2012) 率定规范与 Moriasi (2007 / 2015) 模型评价阈值（NSE、PBIAS、RSR、$R^2$）
- [ ] 手绘 1 张 **HRU 水量平衡 + 5 大氮库转化有向框图**

| 编号 | 作者与年份 | 论文题目 | 期刊 / 报告 | 阅读定位 | DOI / 官方链接 |
|---|---|---|---|---|---|
| **#1** | Arnold et al., 1998 | *Large area hydrologic modeling and assessment part I: Model development* | JAWRA | 奠基原典（快速建立全局直觉） | [10.1111/j.1752-1688.1998.tb05961.x](https://doi.org/10.1111/j.1752-1688.1998.tb05961.x) |
| **#2** | Gassman et al., 2007 | *The Soil and Water Assessment Tool: Historical development, applications, and future research directions* | Transactions of the ASABE | 经典综述（理清模块边界与演进） | [10.13031/2013.23637](https://doi.org/10.13031/2013.23637) |
| **#3** | Moriasi et al., 2007 | *Model evaluation guidelines for systematic quantification of accuracy in watershed simulations* | Transactions of the ASABE | 率定评价基准（NSE/PBIAS/RSR 阈值） | [10.13031/2013.23153](https://doi.org/10.13031/2013.23153) |
| **#4** | Neitsch et al., 2011 | *Soil and Water Assessment Tool Theoretical Documentation Version 2009* | TWRI Tech. Report No. 406 | 数学方程“圣经”（按需查水/氮/河道章） | [SWAT Official Docs](https://swat.tamu.edu/docs/) |
| **#5** | Arnold et al., 2012 | *SWAT: Model use, calibration, and validation* | Transactions of the ASABE | 规范实操指南（敏感性与验证流程） | [10.13031/2013.42256](https://doi.org/10.13031/2013.42256) |
| **#6** | Moriasi et al., 2015 | *Hydrologic and water quality models: Performance measures and evaluation criteria* | Transactions of the ASABE | 水质与多时间尺度细化评价标准 | [10.13031/trans.58.10715](https://doi.org/10.13031/trans.58.10715) |
| **#7** | Abbaspour et al., 2015 | *A continental-scale hydrology and water quality model for Europe: Calibration and uncertainty of a high-resolution large-scale SWAT model* | Journal of Hydrology | 大尺度水文+硝酸盐率定与 SUFI-2 标杆 | [10.1016/j.jhydrol.2015.03.027](https://doi.org/10.1016/j.jhydrol.2015.03.027) |

---

<a id="mod2"></a>
## 模块二｜最新版 SWAT+（v61.0+）架构升级与建模实战

### 1. SWAT2012 vs SWAT+ 核心对比

| 对比维度 | SWAT2012（基础版） | SWAT+（最新重构版 v61.0+） |
|---|---|---|
| **空间拓扑连接** | 固定写死：`HRU → Subbasin → Reach` | **对象化自由连接（`*.con`）**：HRU、LSU、Routing Unit、Channel、Reservoir、Aquifer、Recall（点源）皆为独立对象，可**任意定义有向连接与分流比例** |
| **坡面与河岸带** | 子流域内无坡位概念，高地与河漫滩不能交互 | 引入 **景观单元（LSU, Landscape Unit）**：把高地（Upland）与河漫滩（Floodplain）拆开连接，显式模拟河岸缓冲带截留与反硝化 |
| **管理与水库调度** | 僵硬的日期表或 PHU 积温表，难以表达复杂规则 | **决策表（Decision Tables, `*.dtl`）**：通过“条件（Conditions）→ 备选组合（Alternatives）→ 动作（Actions）”模拟动态水库泄流、自动灌溉、条件施肥 |
| **地下水模块** | 简单一维线性水库，无法刻画水头与跨边界流 | 支持内嵌物理分布式 **`gwflow`** 模块：二维网格有限差分求解地下水位、河道—地下水双向交换与 $\text{NO}_3^-$ 溶质运移 |
| **输入输出与工具链** | 碎片化固定格式文本；ArcSWAT + SWAT-CUP | 关系型文本表 + SQLite 工程库；全套免费开源链：**QGIS + QSWAT+ + SWAT+ Editor + SWAT+ Toolbox** |
| **源码工程质量** | 老式 Fortran 77/90 过程式巨型全局数组 | 现代 Fortran 90/95/2008 模块化、`derived type` 结构体封装、**CMake 构建**、GitHub 开源测试集维护 |

### 2. 五大架构升级要点
1. **对象化空间连接（`*.con`）**：在 `hru.con`、`rout_unit.con`、`channel.con`、`reservoir.con`、`aquifer.con`、`recall.con` 中显式指定上游对象算完后将哪类通量（`tot` 总量、`sur` 地表径流、`lat` 侧向流、`til` 暗管排水、`aqu` 含水层补给）按多少比例送往哪个下游对象，实现跨子流域调水、分汊与回用。
2. **景观单元（LSU）与河岸带脱氮**：支持构建 **高地农田 LSU → 河漫滩 LSU → 河道（Channel）** 链路，让高硝酸盐坡面径流在河漫滩重新入渗并经历更强反硝化，显著改善氮负荷高估问题（Bieger et al., 2019）。
3. **决策表引擎（Decision Tables, `*.dtl`）**：类似条件规则表，把水库防洪/兴利泄流、按土壤水分亏缺触发自动灌溉、按物候或气象条件精准施肥/治污写成透明的 `Conditions → Alternatives → Actions` 矩阵（Arnold et al., 2018）。
4. **分布式地下水模块（`gwflow`）**：在二维网格上用有限差分显式求解含水层水头、河道—地下水双向补排及 $\text{NO}_3^-$ 溶质运移，解决传统一维线性水库难以模拟平原高潜水位区和地下水多年滞后的问题（Bailey et al., 2020）。
5. **全开源建模链与核心输出表**：
   ```text
   [DEM + 土地利用 + 土壤 + 气象]
           │
           ▼
     QGIS + QSWAT+          ──► 划分子流域、LSU、HRU、河网与对象连接，生成 SQLite 工程
           │
           ▼
     SWAT+ Editor           ──► 配置气象、土壤/作物库、点源(recall)、决策表(*.dtl)，写出 TxtInOut 并运行
           │
           ▼
     SWAT+ Toolbox          ──► 敏感性分析（Sobol/Fourier）+ 自动率定（DDS/PSO/NSGA-II）+ 评估
   ```
   运行后位于 `TxtInOut/` 的关键日尺度输出文件：
   - `channel_sd_day.txt`：各河段逐日出流（`flo_out`）、泥沙与各形态氮磷（`orgn_out`、`no3_out`、`nh3_out`、`no2_out`）；
   - `hru_wb_day.txt` / `hru_nb_day.txt`：单个 HRU 的逐日水量平衡与氮平衡分量；
   - `basin_wb_day.txt` / `basin_nb_day.txt`：全流域水与氮质量收支汇总（用于核验闭合性）。

### 3. 模块二验收与必读文献（可点击 DOI）
- [ ] 完成 `QGIS + QSWAT+ + SWAT+ Editor + SWAT+ Toolbox` 本地安装
- [ ] 使用官方教学算例走通流域划分 → 生成 `TxtInOut` → 运行模型全流程
- [ ] 用 Python 解析 `channel_sd_day.txt` 与 `hru_nb_day.txt`，绘制出口日径流与 $\text{NO}_3^-$ 负荷过程线
- [ ] 在 `SWAT+ Toolbox` 中选 5–8 个核心水文/氮参数跑通敏感性分析与初步率定

| 编号 | 作者与年份 | 论文题目 / 资源名称 | 期刊 / 平台 | 阅读定位 | DOI / 官方链接 |
|---|---|---|---|---|---|
| **#8** | Bieger et al., 2017 | *Introduction to SWAT+, a Completely Restructured Version of the Soil and Water Assessment Tool* | JAWRA | **必精读**：SWAT+ 架构奠基论文 | [10.1111/1752-1688.12482](https://doi.org/10.1111/1752-1688.12482) |
| **#9** | Arnold et al., 2018 | *Use of Decision Tables to Simulate Management in SWAT* | Water | **必精读**：理解 `*.dtl` 规则表引擎 | [10.3390/w10060713](https://doi.org/10.3390/w10060713) |
| **#10** | Bieger et al., 2019 | *Representing the connectivity of upland areas to floodplains and streams in SWAT+* | JAWRA | 重点精读：LSU 高地—河漫滩连通与氮截留 | [10.1111/1752-1688.12744](https://doi.org/10.1111/1752-1688.12744) |
| **#11** | Bailey et al., 2020 | *A new physically-based spatially-distributed groundwater flow module for SWAT+* | Hydrology | 重点精读：`gwflow` 分布式地下水与河网交互 | [10.3390/hydrology7040075](https://doi.org/10.3390/hydrology7040075) |
| **#12** | Xiang et al., 2025 | *Coupling SWAT with ECOMSED + WASP5 for seasonal and annual nitrogen budget in the Hanjiang River–estuary continuum* | Ocean & Coastal Management | 华南流域—河口氮收支耦合案例（最贴近本项目） | [10.1016/j.ocecoaman.2025.107932](https://doi.org/10.1016/j.ocecoaman.2025.107932) |
| **Doc-1** | SWAT+ 官方文档 | *SWAT+ Inputs & Outputs Documentation* | GitBook | 查询 `*.con`、`*.dtl` 与输出字段含义的权威手册 | [SWAT+ I/O Docs](https://swatplus.gitbook.io/io-docs) |
| **Repo-1** | USDA-ARS / TAMU | *swat-model/swatplus* | GitHub | SWAT+ 最新开源 Fortran 仓库（关注 `61.0` Release） | [swat-model/swatplus](https://github.com/swat-model/swatplus) |

---

<a id="mod3"></a>
## 模块三｜Fortran 源码解剖与调试指南

### 1. 极简 Fortran 语法包（读懂源码的最小子集）
无需通读整本 Fortran 教材，只需掌握以下 6 个核心语法：
1. **`module ... end module` 与 `use xxx`**：对应 Python 的包与 `import`，SWAT+ 用模块封装全局结构体数组和子程序。
2. **`type :: xxx ... end type` 与 `%` 运算符**：对应 C 的 `struct` / Python 对象属性。如 `hru(ihru)%area_ha`、`soil1(ihru)%mn(ly)%no3`。
3. **数组下标从 1 开始**：声明 `real :: a(10)` 下标为 `1..10`；多维数组列优先存储；支持切片与整体赋值（如 `arr(:) = 0.0`）。
4. **`subroutine` vs `function`**：`subroutine` 无返回值，通过 `call foo(x, y)` 修改参数；`function` 返回单个计算值。
5. **`intent(in)` / `intent(out)` / `intent(inout)`**：指明参数是只读输入、纯输出还是读写兼有，读子程序接口时优先看它。
6. **`allocatable` 与 `allocate(...)`**：运行时按实际流域的 HRU/河道数量动态分配内存。

### 2. Windows 编译与 Debug 环境搭建（以 SWAT+ 61.0 为例）
- **编译器与构建工具**（二选一）：
  - 方案 A（原生 Windows + MSYS2 UCRT64）：安装 `mingw-w64-ucrt-x86_64-gcc-fortran`、`mingw-w64-ucrt-x86_64-cmake`、`mingw-w64-ucrt-x86_64-ninja`；
  - 方案 B（WSL2 Ubuntu）：`sudo apt install gfortran cmake build-essential git`。
- **IDE**：VS Code + `Modern Fortran` + `C/C++` 扩展（配置 `fortls` 支持跨文件定义跳转与断点调试）。
- **克隆并编译 `swatplus 61.0`**：
  ```powershell
  git clone https://github.com/swat-model/swatplus.git
  cd swatplus
  git checkout 61.0

  mkdir build
  cd build
  cmake .. -DCMAKE_BUILD_TYPE=Debug
  cmake --build . -j 4
  ```
  编译完成后进入仓库自带的 `data/Ames_sub1` 测试算例运行生成的程序，确认能够无报错输出文件。

### 3. 新旧版本源码主干调用树对照

#### （1）经典 SWAT2012 调用树（用于对照早期文献与旧改造代码）
```text
main.f                    # 程序入口：读入 file.cio、初始化流域/子流域/HRU 全局公共数组
 └── simulate.f           # 主时间循环（年循环 → 日循环），驱动气象输入与路由指令
      ├── subbasin.f      # 陆面阶段：遍历子流域内所有 HRU
      │    ├── surq_daycn.f / surq_greenampt.f   # 地表径流（SCS-CN / Green-Ampt）
      │    ├── etpot.f / etact.f                 # 潜在与实际蒸散发
      │    ├── percmain.f / latqgen.f / gwmod.f  # 土壤渗漏、壤中流、浅/深层地下水
      │    ├── grow.f                            # 作物生长与养分吸收
      │    ├── nminrl.f                          # 氮矿化与固持
      │    ├── nitvol.f                          # 硝化与氨挥发
      │    └── nlch.f                            # 硝态氮淋溶与径流/侧向流迁移
      └── route.f         # 河道演进阶段
           ├── rtmusk.f / rthmusk.f              # 河道水量演进（马斯京根/变蓄量）
           └── watqual.f / watqual2.f            # QUAL2E 河道内氮磷/溶解氧水质转化
```

#### （2）最新版 SWAT+（`swat-model/swatplus/src/`）主干调用树（重点精读）
```text
main.f90                  # 程序总入口：初始化时钟、读取数据库与对象连接表，进入时间主控
 ├── proc_* / *_read*.f90 # 读入气候、土壤、作物、连接表(*.con)、决策表(*.dtl)并分配内存
 └── time_control.f90     # 【时间总控】年/月/日/亚日循环推进、季节/年度重置、统计输出
      └── command.f90     # 【SWAT+ 灵魂】按上游→下游拓扑顺序逐个派发空间对象计算：
           │
           ├── case("hru")  ──► hru_control.f90        # 单个 HRU 陆面水-沙-碳-氮-作物全过程
           │    ├── hyd_*                              # 截留、产流(CN/GA)、入渗、ET、侧向流
           │    ├── pl_*                               # 作物物候、LAI、生物量与养分吸收
           │    ├── mgt_* / dtbl_*                     # 决策表条件判定与施肥/灌溉/耕作触发
           │    └── nut_*                              # 氮磷核心模块：
           │         ├── nut_nminrl.f90                #   有机氮矿化与固持
           │         ├── nut_nitvol.f90                #   铵态氮硝化与氨挥发
           │         ├── nut_denit.f90                 #   厌氧反硝化脱氮
           │         └── nut_nlch.f90                  #   硝态氮随径流/侧向流/下渗淋溶
           │
           ├── case("ru")   ──► ru_control.f90         # 汇流单元 / 景观单元(LSU)汇总与传递
           ├── case("sdc")  ──► sd_channel_control.f90 # 河道水流、泥沙冲淤与河内水质转化
           ├── case("res")  ──► res_control.f90        # 水库/湿地水量与水质平衡 + 决策表泄流
           ├── case("aqu")  ──► aqu_1d_control.f90     # 含水层演算（启用分布式模块时由 gwflow_* 接管）
           │
           └── hyd_connect_out.f90                     # 按 *.con 比例把当前对象的输出通量包传给下游对象
```

### 4. SWAT+ 核心数据结构字典（看懂结构即看懂一半代码）

| 变量/结构体名 | 物理角色 | 里面装着什么（重点字段） |
|---|---|---|
| **`ob(:)`** | **全流域空间对象总表** | 每个对象的类型（HRU/LSU/Channel/Reservoir/Aquifer）、面积、下游出流去向索引与分流比例（对应 `*.con`） |
| **`hru(:)`** | **HRU 静态属性与水文状态** | 坡度、CN2、土壤编号、各层含水量、产流量、融雪量与对应管理方案索引 |
| **`soil(:)`** | **土壤物理参数数组** | 土层数 `nly`、各层深度、容重 `bd`、饱和导水率 `k`、田间持水量、有效持水量 |
| **`soil1(:)`** | **土壤生物地球化学库（重点）** | 各土层 5 个氮库（`no3`、`nh4`、新鲜/活跃/稳定有机氮）、碳库与磷库状态 |
| **`ht1` / `hd(:)`** | **水文与物质通量包（`hyd_output`）** | 对象间传递的通用“快递箱”：水量 `flo`、泥沙 `sed`、有机氮 `orgn`、硝态氮 `no3`、氨氮 `nh3`、亚硝态氮 `no2` |

### 5. 高效读源码 4 步实操法与验收打卡
1. **先编译跑通，再看源码**：保证 `Debug` 可执行文件能改能编。
2. **先建结构体字典**：集中阅读 `*module.f90` 中的结构体定义，理清 `ob`、`hru`、`soil1`、`hd` 之间的索引关系。
3. **单主线切片追踪（以氮素为例）**：顺着“**降雨入 HRU（`hru_control.f90`） → 产流/入渗（`hyd_*`） → 氮矿化/硝化/反硝化/淋溶（`nut_nminrl` → `nut_nitvol` → `nut_denit` → `nut_nlch`） → 通量传递（`hyd_connect_out.f90` / `command.f90`） → 河道输出（`sd_channel_control.f90`）**”追踪跳转。
4. **“改一行再跑”微实验**：例如在 `nut_nlch.f90` 打印 1 号 HRU 每日 $\text{NO}_3^-$ 淋溶量核对 `hru_nb_day.txt`，或在 `nut_denit.f90` 中手动将反硝化速率放大 2 倍后重编运行 `Ames_sub1`，对比前后出口 `no3_out`。

- [ ] 掌握极简 Fortran 语法并能读懂 `derived type` 与 `subroutine` 接口
- [ ] 在本地以 `Debug` 模式编译 `swatplus 61.0` 并跑通 `Ames_sub1`
- [ ] 完成一份自己的 SWAT+ 主调度流与 `ob`/`hru`/`soil1`/`hd` 字段笔记
- [ ] 完成至少 1 次“源码加打印日志 + 修改反硝化/产流参数一行并重编验证”微实验

---

<a id="mod4"></a>
## 模块四｜SWAT + AI 耦合优化五条路线与避坑指南

### 1. 为什么传统 SWAT 需要引入 AI？
1. **高维参数与异参同效**：水文+泥沙+氮磷常有 20–40 个敏感参数，单次全流域运行计算成本高，传统率定易陷入局部最优。
2. **未观测人类活动缺失**：点源偷排、水库经验调度、动态农事与治污工程难以完整写进静态输入表和规则。
3. **经验方程近似粗糙**：如固定 CN 产流、简化土壤反硝化触发阈值、空间均一化的河道 QUAL2E 动力学参数。
4. **误差沿河网与时间累积**：上游误差向下游传递放大，极端暴雨或低流量期尤为明显。

### 2. SWAT + AI 耦合优化的五条核心路线（由浅入深）

#### 路线 1：AI 代理模型加速参数率定与敏感性分析（入门最快，工程最稳）
- **做法**：把 SWAT+ 视为昂贵黑箱函数 $y = f(\theta)$。用 **拉丁超立方抽样（LHS）** 生成 200–500 组参数跑 SWAT+，训练轻量代理模型（**XGBoost / Random Forest / GPR / MLP**）拟合 $\theta \mapsto \text{KGE/NSE/PBIAS}$；在毫秒级代理模型上跑 **贝叶斯优化（BO）、NSGA-II 多目标优化（同时权衡径流、$\text{NO}_3^-$、$\text{NH}_4^+$）或 Sobol 全局敏感性分析**，最后代回真实 SWAT+ 闭环验证。
- **定位**：不改物理方程、严格保持质量守恒，但无法消除模型本身的结构性公式误差。

#### 路线 2：串联混合建模——物理特征增强 + 残差学习（科研性价比最高、提精度最明显）
- **做法**（**SWAT-LSTM / SWAT-TCN / SWAT-GNN**）：
  - **特征增强**：将气象强迫 + SWAT+ 模拟出的**中间物理状态**（地表径流、基流、土壤含水量、ET、土壤 $\text{NO}_3^-$ 库、淋溶量等）输入 LSTM / Transformer / 沿河网拓扑构建的图神经网络（GNN），直接预测断面实测流量或 DIN 浓度/负荷。
  - **残差学习（Residual Learning）**：
    $$\hat{y}_t = y_t^{\text{SWAT+}} + \Delta y_t^{\text{NN}}\big(X_t,\; S_t^{\text{SWAT+}}\big)$$
    让神经网络专攻 SWAT+ 漏掉的非线性滞后、人工调度偏差与河道内部转化残差，再结合 **SHAP** 解释各物理特征对误差修正的贡献。

#### 路线 3：源码级原位内嵌 AI——替换薄弱物理子模块（发挥“读懂源码”最大价值）
- **做法**：保留 SWAT+ 整体的质量守恒架构、对象连接（`*.con`）与决策表骨架，仅把最薄弱或高度经验化的**局部子过程**（如动态 CN 产流修正、水库出流调度、土壤反硝化速率、河道内 $\text{NH}_4^+ \leftrightarrow \text{NO}_3^-$ 转化）替换为 PyTorch 神经网络，在 Fortran 时间步循环内**原位（In-Situ）调用**。
- **两大工程桥梁**（彻底告别慢速文本文件 I/O 耦合）：
  - **FTorch（剑桥大学 ICCS 开源，Atkinson et al., 2025）**：基于 PyTorch C++ 后端 **LibTorch**，在 SWAT+ Fortran 源码中直接加载 `.pt`（TorchScript）模型并在 CPU/GPU 上推理，**运行时零 Python 依赖**。
  - **SmartSim（HPE 开源）**：通过内存数据库（Redis/RedisAI）在 Fortran 仿真进程与 Python AI 服务间异步交换状态张量，适合集群级集合模拟与在线数据同化。

#### 路线 4：物理引导 / 可微水文建模（PINN & Differentiable Hydrology，顶刊前沿）
- **做法**（Shen et al., 2023；Feng et al., 2022）：
  - **软约束（PINN / PGML）**：在损失函数中加入水量平衡残差、氮质量守恒、非负性与单调性惩罚：
    $$\mathcal{L} = \mathcal{L}_{\text{obs}} + \lambda\,\mathcal{L}_{\text{mass\_balance}}$$
  - **硬约束（可微过程模型 $\delta$-model）**：用 PyTorch/JAX 重写 SWAT 核心水文/氮循环状态转移方程（保持微分/差分方程可求导），用神经网络从流域属性和气象序列预测动态物理参数 $\theta(x, t) = g_\phi(X)$，端到端反向传播训练。既拥有接近纯深度学习的精度，又在**数学结构上 100% 满足质量守恒**，还能输出物理意义明确的中间通量，具备更强的外推能力。

#### 路线 5：多源遥感约束与数据同化（破解水质站点稀疏痛点）
- **做法**：针对氮素断面观测稀疏的难点，将遥感蒸散发（MODIS / PML-V2）、表层土壤水分（SMAP）、卫星反演水质/浊度引入作为多目标协同约束（防止水文误差补偿进水质参数，参考 Jeong et al., 2024），或结合 **集合卡尔曼滤波（EnKF）** 在实测可用时同化更新土壤与河道状态。

### 3. AI 改造 SWAT 的 4 个“必踩坑”避雷指南
1. **严禁随机打乱划分数据集**：水文与遗留氮有强时间自相关和滞后效应，随机划分会导致数据泄露。必须按**连续年份切分**（如前段训练、中段验证、末段独立测试），或按**未参与训练的子流域**做空间泛化检验。
2. **警惕分布外情景外推崩塌（OOD Failure）**：用于“减排 30%”“极端暴雨”“新建水库”等管理/气候情景时，无约束的纯残差模型（路线 2）可能预测出负浓度或反物理趋势；情景预测优先采用**路线 3（质量守恒骨架内嵌局部子模块）或路线 4（可微质量守恒模型）**。
3. **水质稀疏采样与口径偏差（直接关联 SRTP 课题）**：如 [SRTP README](../../README.md) 中已识别的“浓度峰与负荷峰错开、洪水加密采样与常规月测差异”，训练 AI 水质模型时**严禁对稀疏月测做线性插值当真值**；应使用 **掩码损失（Masked Loss）** 仅在真实采样日计算梯度，并同步核验流量加权负荷（$Q \times C$）。
4. **物理基线未对齐就硬套 AI**：若 SWAT 输入的施肥强度、耕地分布、点源位置本身存在量级错误，AI 只会强行拟合虚假相关性，丧失可解释性。

### 4. 模块四实战验收与必读文献（可点击 DOI）
- [ ] 编写 Python 自动化脚本：批量修改 SWAT+ 参数、调用 `swatplus` 并解析 `channel_sd_day.txt`
- [ ] **落地路线 1**：基于 LHS + XGBoost/贝叶斯优化完成至少 6 个水文+氮参数的代理率定
- [ ] **落地路线 2**：实现 `SWAT+ 中间物理状态 → LSTM 残差修正`（连续年份切分 + 稀疏水质 Masked Loss）并用 SHAP 归因
- [ ] **进阶二选一（路线 3 或 4）**：用 **FTorch** 在 SWAT+ Fortran 源码内嵌入一个 PyTorch `.pt` 校正网络，**或**用 PyTorch 实现可微 HRU 产流-氮淋溶原型对比实验

| 编号 | 作者与年份 | 论文题目 / 工具 | 期刊 / 平台 | 阅读定位 | DOI / 官方链接 |
|---|---|---|---|---|---|
| **#13** | Kratzert et al., 2018 | *Rainfall–runoff modelling using Long Short-Term Memory (LSTM) networks* | HESS | 深度学习水文开山经典（理解流域记忆） | [10.5194/hess-22-6005-2018](https://doi.org/10.5194/hess-22-6005-2018) |
| **#14** | Konapala et al., 2020 | *Machine learning assisted hybrid models can improve streamflow simulation in diverse catchments across the conterminous US* | Environmental Research Letters | 物理模型+LSTM 残差混合建模标杆 | [10.1088/1748-9326/aba927](https://doi.org/10.1088/1748-9326/aba927) |
| **#15** | Noori et al., 2020 | *Water quality prediction using SWAT-ANN coupled approach* | Journal of Hydrology | SWAT 耦合神经网络预测硝酸盐经典实证 | [10.1016/j.jhydrol.2020.125220](https://doi.org/10.1016/j.jhydrol.2020.125220) |
| **#16** | Zhi et al., 2021 | *From Hydrometeorology to River Water Quality: Can a Deep Learning Model Predict Dissolved Oxygen at the Continental Scale?* | ES&T | 水质深度学习稀疏采样与跨流域泛化必读 | [10.1021/acs.est.0c06783](https://doi.org/10.1021/acs.est.0c06783) |
| **#17** | Feng et al., 2022 | *Differentiable, learnable, regionalized process-based models with multiphysical outputs can approach state-of-the-art hydrologic prediction accuracy* | Water Resources Research | 可微水文 $\delta$-model 实操范式 | [10.1029/2022WR032404](https://doi.org/10.1029/2022WR032404) |
| **#18** | Lee et al., 2023 | *Estimation of base and surface flow using deep neural networks and a hydrologic model in two watersheds of the Chesapeake Bay* | Journal of Hydrology | 农业海湾流域基流/地表径流 SWAT+DNN 耦合案例 | [10.1016/j.jhydrol.2022.128916](https://doi.org/10.1016/j.jhydrol.2022.128916) |
| **#19** | Shen et al., 2023 | *Differentiable modelling to unify machine learning and physical models for geosciences* | Nature Reviews Earth & Environment | **必精读顶刊综述**：可微物理-AI 统一框架 | [10.1038/s43017-023-00450-9](https://doi.org/10.1038/s43017-023-00450-9) |
| **#20** | Jeong et al., 2024 | *Improving estimation capacity of a hybrid model of LSTM and SWAT by reducing parameter uncertainty* | Journal of Hydrology | 用遥感 ET 约束压低 SWAT-LSTM 不确定性 | [10.1016/j.jhydrol.2024.130942](https://doi.org/10.1016/j.jhydrol.2024.130942) |
| **#21** | Atkinson et al., 2025 | *FTorch: a library for coupling PyTorch models to Fortran* | JOSS | **路线 3 核心工具**：Fortran 原位调用 PyTorch | [10.21105/joss.07602](https://doi.org/10.21105/joss.07602) |
| **#22** | Islam & Chen, 2026 | *Integrating Machine Learning with the SWAT Model Across Watershed Environmental Processes: A Comprehensive Review* | Environments | **最新全景综述**：160+ 篇 SWAT-ML 与硝酸盐难点 | [10.3390/environments13110623](https://doi.org/10.3390/environments13110623) |
| **Repo-2** | Cambridge ICCS | *Cambridge-ICCS/FTorch* | GitHub | FTorch 官方源码与 CMake/Fortran 示例仓库 | [Cambridge-ICCS/FTorch](https://github.com/Cambridge-ICCS/FTorch) |

---

<a id="mod5"></a>
## 模块五｜全阶段文献索引与 DOI 速查表

> **说明**：全表共收录 22 篇核验文献（含 21 个可直接点击跳转的 `doi.org` 链接与 1 份官方技术报告入口）及 4 个官方开源文档/代码仓库。

### 1. 文献总表（按学习模块排序）

| 打卡 | 编号 | 作者与年份 | 文献题目 | 期刊 / 出版源 | 优先级 | 一句话核心收获 | DOI / 原文跳转 |
|---|---|---|---|---|---|---|---|
| - [ ] | **#1** | Arnold et al., 1998 | *Large area hydrologic modeling and assessment part I: Model development* | JAWRA | 必精读 | 确立 SWAT 两级空间离散与连续模拟初衷 | [10.1111/j.1752-1688.1998.tb05961.x](https://doi.org/10.1111/j.1752-1688.1998.tb05961.x) |
| - [ ] | **#2** | Gassman et al., 2007 | *The Soil and Water Assessment Tool: Historical development, applications, and future research directions* | Transactions of the ASABE | 方法参考 | 梳理 SWAT 历史演进、应用版图与早期局限 | [10.13031/2013.23637](https://doi.org/10.13031/2013.23637) |
| - [ ] | **#3** | Moriasi et al., 2007 | *Model evaluation guidelines for systematic quantification of accuracy in watershed simulations* | Transactions of the ASABE | 必精读 | 确立 NSE / PBIAS / RSR 流域评价基准阈值 | [10.13031/2013.23153](https://doi.org/10.13031/2013.23153) |
| - [ ] | **#4** | Neitsch et al., 2011 | *Soil and Water Assessment Tool Theoretical Documentation Version 2009* | TWRI Report No. 406 | 必精读 | 全部物理与 5 大氮库数学公式权威手册 | [SWAT Official Docs](https://swat.tamu.edu/docs/) |
| - [ ] | **#5** | Arnold et al., 2012 | *SWAT: Model use, calibration, and validation* | Transactions of the ASABE | 重点精读 | 规范敏感性分析、率定与时空验证标准流程 | [10.13031/2013.42256](https://doi.org/10.13031/2013.42256) |
| - [ ] | **#6** | Moriasi et al., 2015 | *Hydrologic and water quality models: Performance measures and evaluation criteria* | Transactions of the ASABE | 方法参考 | 细化径流、泥沙、氮磷及多时间步长评价标准 | [10.13031/trans.58.10715](https://doi.org/10.13031/trans.58.10715) |
| - [ ] | **#7** | Abbaspour et al., 2015 | *A continental-scale hydrology and water quality model for Europe: Calibration and uncertainty of a high-resolution large-scale SWAT model* | Journal of Hydrology | 重点精读 | 大尺度 SWAT 径流+硝酸盐率定与 SUFI-2 经验 | [10.1016/j.jhydrol.2015.03.027](https://doi.org/10.1016/j.jhydrol.2015.03.027) |
| - [ ] | **#8** | Bieger et al., 2017 | *Introduction to SWAT+, a Completely Restructured Version of the Soil and Water Assessment Tool* | JAWRA | 必精读 | 讲透 SWAT+ 对象连接（`*.con`）与架构重构 | [10.1111/1752-1688.12482](https://doi.org/10.1111/1752-1688.12482) |
| - [ ] | **#9** | Arnold et al., 2018 | *Use of Decision Tables to Simulate Management in SWAT* | Water | 必精读 | 掌握决策表（`*.dtl`）如何动态调度农事与水库 | [10.3390/w10060713](https://doi.org/10.3390/w10060713) |
| - [ ] | **#10** | Bieger et al., 2019 | *Representing the connectivity of upland areas to floodplains and streams in SWAT+* | JAWRA | 重点精读 | LSU 高地→河漫滩连通对氮截留的改进机制 | [10.1111/1752-1688.12744](https://doi.org/10.1111/1752-1688.12744) |
| - [ ] | **#11** | Bailey et al., 2020 | *A new physically-based spatially-distributed groundwater flow module for SWAT+* | Hydrology | 重点精读 | `gwflow` 二维分布式地下水交互与溶质滞后 | [10.3390/hydrology7040075](https://doi.org/10.3390/hydrology7040075) |
| - [ ] | **#12** | Xiang et al., 2025 | *Coupling SWAT with ECOMSED + WASP5 for seasonal and annual nitrogen budget in the Hanjiang River–estuary continuum* | Ocean & Coastal Management | 方法参考 | 广东韩江 SWAT 接入河口水动力—水质氮收支案例 | [10.1016/j.ocecoaman.2025.107932](https://doi.org/10.1016/j.ocecoaman.2025.107932) |
| - [ ] | **#13** | Kratzert et al., 2018 | *Rainfall–runoff modelling using Long Short-Term Memory (LSTM) networks* | HESS | 必精读 | 深度学习水文开山之作，理解 LSTM 蓄泄记忆 | [10.5194/hess-22-6005-2018](https://doi.org/10.5194/hess-22-6005-2018) |
| - [ ] | **#14** | Konapala et al., 2020 | *Machine learning assisted hybrid models can improve streamflow simulation in diverse catchments across the conterminous US* | Environmental Research Letters | 必精读 | 物理模型+LSTM 残差混合建模与误差修正标杆 | [10.1088/1748-9326/aba927](https://doi.org/10.1088/1748-9326/aba927) |
| - [ ] | **#15** | Noori et al., 2020 | *Water quality prediction using SWAT-ANN coupled approach* | Journal of Hydrology | 方法参考 | SWAT 耦合神经网络提升硝酸盐等水质预测实证 | [10.1016/j.jhydrol.2020.125220](https://doi.org/10.1016/j.jhydrol.2020.125220) |
| - [ ] | **#16** | Zhi et al., 2021 | *From Hydrometeorology to River Water Quality: Can a Deep Learning Model Predict Dissolved Oxygen at the Continental Scale?* | ES&T | 重点精读 | 河流水质深度学习稀疏采样与跨流域泛化策略 | [10.1021/acs.est.0c06783](https://doi.org/10.1021/acs.est.0c06783) |
| - [ ] | **#17** | Feng et al., 2022 | *Differentiable, learnable, regionalized process-based models with multiphysical outputs can approach state-of-the-art hydrologic prediction accuracy* | Water Resources Research | 重点精读 | 可微水文（$\delta$-model）实现及多物理通量校验 | [10.1029/2022WR032404](https://doi.org/10.1029/2022WR032404) |
| - [ ] | **#18** | Lee et al., 2023 | *Estimation of base and surface flow using deep neural networks and a hydrologic model in two watersheds of the Chesapeake Bay* | Journal of Hydrology | 方法参考 | 农业海湾负荷管理中的 SWAT+DNN 分流耦合案例 | [10.1016/j.jhydrol.2022.128916](https://doi.org/10.1016/j.jhydrol.2022.128916) |
| - [ ] | **#19** | Shen et al., 2023 | *Differentiable modelling to unify machine learning and physical models for geosciences* | Nature Reviews Earth & Environment | 必精读 | 统领“可微物理 + 神经网络”地学前沿的总纲综述 | [10.1038/s43017-023-00450-9](https://doi.org/10.1038/s43017-023-00450-9) |
| - [ ] | **#20** | Jeong et al., 2024 | *Improving estimation capacity of a hybrid model of LSTM and SWAT by reducing parameter uncertainty* | Journal of Hydrology | 重点精读 | 借助遥感 ET 等物理约束降低混合参数不确定性 | [10.1016/j.jhydrol.2024.130942](https://doi.org/10.1016/j.jhydrol.2024.130942) |
| - [ ] | **#21** | Atkinson et al., 2025 | *FTorch: a library for coupling PyTorch models to Fortran* | JOSS | 重点精读 | 在 SWAT+ Fortran 源码内原位调用 PyTorch 模型 | [10.21105/joss.07602](https://doi.org/10.21105/joss.07602) |
| - [ ] | **#22** | Islam & Chen, 2026 | *Integrating Machine Learning with the SWAT Model Across Watershed Environmental Processes: A Comprehensive Review* | Environments | 必精读 | 最新 SWAT+ML 全景综述（涵盖代理、残差与硝酸盐难点） | [10.3390/environments13110623](https://doi.org/10.3390/environments13110623) |

### 2. 官方文档与代码仓库直达

| 资源名称 | 用途说明 | 链接 |
|---|---|---|
| **SWAT 官网文档中心** | 获取 SWAT2009/2012 理论手册（Neitsch 2011）、输入输出手册与安装包 | [swat.tamu.edu/docs/](https://swat.tamu.edu/docs/) |
| **SWAT+ I/O 官方文档** | 查阅 SWAT+ 所有输入表（`*.con`、`*.dtl`）与日/月输出表字段定义 | [swatplus.gitbook.io/io-docs](https://swatplus.gitbook.io/io-docs) |
| **SWAT+ 官方源码仓库** | 拉取 `61.0` 稳定版 Fortran 源码、CMake 构建脚本与 `Ames_sub1` 测试集 | [github.com/swat-model/swatplus](https://github.com/swat-model/swatplus) |
| **FTorch 官方仓库** | 将 PyTorch `.pt` 模型直接嵌入 Fortran 源码（支持 LibTorch CPU/GPU 推理） | [github.com/Cambridge-ICCS/FTorch](https://github.com/Cambridge-ICCS/FTorch) |
