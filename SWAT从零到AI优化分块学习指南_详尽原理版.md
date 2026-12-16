# SWAT → SWAT+ → Fortran 源码 → AI 耦合优化｜分块学习指南（详尽原理与架构升级版）

> **文档定位**：本文件为 [SWAT从零到AI优化分块学习指南.md](../SWAT从零到AI优化分块学习指南.md) 的**详尽原理扩展副本**（按知识依赖顺序组织，不含固定时间安排）。重点将 **SWAT2012 完整物理公式、参数产生方式、原始元数据来源、陆面与河道两大阶段** 以及 **SWAT+（v61.0+）八大整体结构优化** 彻底展开，并与本仓库 SRTP 课题“陆海连续体无机氮（DIN）输移”紧密衔接。  
> **配套代码直达（同文件夹内，不含数据集）**：[00_代码包导航.md](00_代码包导航.md) · [SWAT2012 核心源码(17个)](swat2012_核心源码/) · [SWAT+ 61.0 核心源码(13个)](swatplus_61_核心源码/) · [配套 Python 脚本(3个)](配套Python脚本/)  
> **课题关联文档**：[SRTP 主线 README](../../../README.md) · [技术路线阅读入口](../../00_阅读入口.md) · [模型方法沉淀](../模型方法沉淀.md)

---

## 目录（分块直达）

- [学习路线与模块依赖总图](#mod0)
- [模块一｜基础版 SWAT（SWAT2012）完整物理原理、参数公式与元数据全景](#mod1)
- [模块二｜最新版 SWAT+（v61.0+）整体架构八大优化与建模实战](#mod2)
- [模块三｜Fortran 源码解剖与调试指南](#mod3)
- [模块四｜SWAT + AI 耦合优化五条路线与避坑指南](#mod4)
- [模块五｜全阶段文献索引与 DOI 速查表](#mod5)

---

<a id="mod0"></a>
## 学习路线与模块依赖总图

```text
[模块一：基础版 SWAT2012 完整物理与参数体系]
  元数据预处理 → 两级空间离散 → 陆面阶段(产流/ET/下渗/基流/产沙/作物/5大氮库) → 河道阶段(演进/QUAL2E/水库)
          │
          ▼
[模块二：最新版 SWAT+ (v61.0+) 八大结构优化]
  空间对象网络(*.con) + 景观单元(LSU) + 决策表(*.dtl) + 人工调水(WRO) + gwflow + 开源工具链
          │
          ▼
[模块三：Fortran 源码解剖]
  极简 Fortran 语法 → Debug 编译 → 主干调用链 → 核心结构体 → 改行验证
          │
          ▼
[模块四：SWAT + AI 耦合优化]
  路线1(代理率定) → 路线2(LSTM残差+SHAP) → 路线3(FTorch源码内嵌) / 路线4(可微水文) / 路线5(遥感同化)
```

### 为什么按此顺序学，以及如何衔接本项目
1. **先基础版、再最新版**：过去二十年绝大多数文献、参数经验范围和理论手册都以 SWAT2009/2012 为基准；先吃透全部原始元数据、陆面与河道数学方程及参数物理来源，再看 SWAT+ 才不会迷失在对象网络与数据结构里。
2. **新研究与源码改造首选 SWAT+（v61.0+）**：SWAT2012 是老式过程化 Fortran（全局大数组、硬编码拓扑、无坡面—河漫滩连通）；SWAT+ 采用现代 Fortran 模块化与衍生类型（`derived type`），通过 `*.con` 定义任意对象拓扑、通过决策表（`*.dtl`）刻画复杂水库与农事规则、通过 `gwflow` 显式模拟分布式地下水与硝酸盐滞后，是接入 AI 的理想现代骨架。
3. **与 SRTP DIN 陆海连续体的直接对应**：在 [模型方法沉淀](../模型方法沉淀.md) 中，SWAT / SWAT–MODFLOW 被列为流域水量与氮素输送的过程框架候选；SWAT+ 的 **LSU 河漫滩反硝化截留**、**`gwflow` 地下水硝酸盐跨年滞后**与**决策表水库/治污调度**，能够补足静态清单模型（NEWS2 / MARINA）难以刻画水文脉冲与跨年遗留氮的短板。

---

<a id="mod1"></a>
## 模块一｜基础版 SWAT（SWAT2012）完整物理原理、参数公式与元数据全景

### 1.1 建模原始元数据（Raw Input Metadata）与参数产生机制
在点击运行 SWAT 之前，必须先理解**模型里的参数是从哪里“长”出来的**。SWAT 的参数并非全部由人工拍脑袋设定，而是按来源分成四类：**GIS 地形自动提取**、**遥感/调查属性查表映射**、**土壤转换函数（PTF）推算**以及**率定敏感调参**。

| 元数据大类 | 常用公开数据源 | 空间/时间格式与投影要求 | 在预处理阶段直接产生的 SWAT 参数与文件 |
|---|---|---|---|
| **1. 数字高程模型（DEM）** | SRTM 30 m、Copernicus DEM 30 m、ALOS 12.5 m | 栅格（GeoTIFF）；**必须转为等面积或 UTM 米制投影**（否则坡长和面积失真） | 子流域边界与面积 `SUB_KM`、汇流阈值河网、子流域平均坡度、主河道长度 `CH_L2`、主河道坡降 `CH_S2`、坡面坡长 `SLSUBBSN` 与 `HRU_SLP`（写入 `.sub` / `.hru` / `.rte`） |
| **2. 土地利用/覆被（LULC）** | CLCD（30 m 逐年）、CNLUCC、ESA WorldCover 10 m、MODIS | 分类栅格；与 DEM 统一分辨率和投影，通过查找表映射为 SWAT 4 字母代码（如 `AGRL`、`FRST`、`URBN`） | 决定植物生长参数（`BIO_E`、`BLAI`、`PHU`、`HVSTI` 来自 `crop.dat`）、城镇不透水率 `FIMP`/`FCIMP`（`urban.dat`）、初始曲线数 `CN2`（与土壤 HSG 组合查表生成）与糙率 `OV_N`（写入 `.mgt` / `.hru`） |
| **3. 土壤空间分布与理化库** | HWSD v2.0（世界土壤库）、SoilGrids 250 m、中国 1:100 万土壤库 | 土壤类型编码栅格 + 属性表（砂粒/粉粒/粘粒百分比、有机碳 `OC`、容重、分层厚度） | 先由质地与渗透性判定**水文土壤组 HSG（A/B/C/D）**；再经 **SPAW / Saxton-Rawls 土壤转换函数**推算出各层容重 `SOL_BD`、凋萎点、有效持水能力 `SOL_AWC`、饱和导水率 `SOL_K`、碳含量 `SOL_CBN`、可蚀性因子 `USLE_K`（写入 `.sol`） |
| **4. 逐日气象强迫** | 中国地面气象台站、CMADS、CN05.1、ERA5-Land、GLDAS | 站点/格网逐日时间序列：$P$（mm）、$T_{\max}/T_{\min}$（°C）、太阳辐射 $R_s$（$\text{MJ/m}^2/\text{d}$）、风速 $u$（m/s）、相对湿度 $RH$（%） | 写入 `.pcp` / `.tmp` / `.slr` / `.wnd` / `.hmd`；同时统计各月均值、标准差、干湿日转移概率 $P(W|D)$、$P(W|W)$ 写入**天气发生器（`.wgn`）**用于缺测插补 |
| **5. 人类管理与外源清单** | 农业统计年鉴/IFA 施肥、水库调度规程、污水厂排放口、大气沉降格网 | 表格/时序：播种/施肥/收割日期与氮肥量、点源日/月/年排放、大气湿/干沉降浓度 | 农事操作表（`.mgt`）、点源入流（`recday`/`recmon`/`recyear`）、水库库容与溢流（`.res`）、降雨氮浓度 `RCN` 与大气沉降表（`.bsn` / `atmodep.dat`） |
| **6. 率定与验证观测数据** | 水文站逐日/逐月实测流量 $Q$、断面水质实测 $\text{NO}_3^-$ / $\text{NH}_4^+$ / TN | 与出口或子流域出口匹配的时间序列（注意浓度采样频率与流量匹配） | 不直接作为模型驱动输入，而是作为 **SWAT-CUP / 优化器** 的目标真值，用于反演难测物理与生化参数（`ALPHA_BF`, `GW_DELAY`, `NPERCO`, `CDN`, `HLIFE_NGW` 等） |

---

### 1.2 空间两级离散与“半分布式”计算骨架
SWAT2012 采用自顶向下的固定树状结构：**流域（Basin） → 子流域（Subbasin） → 水文响应单元（HRU）**。

1. **子流域（Subbasin）**：基于 DEM 集水面积阈值划分，拥有明确地理拓扑顺序（记录在流域拓扑指令文件 `fig.fig` 中），每个子流域对应一条主河道（Reach）。

填洼算流向算汇流累积量设阈值提取河网

1. **水文响应单元（HRU）**：在每个子流域内部，将**土地利用 × 土壤类型 × 坡度分级**三张栅格叠加交集，把属性组合相同的像元合并成一个计算单元（通常会设置面积占比阈值，如 5%–10%，过滤碎斑并按比例重分配面积）。
   - **关键结构限制**：在 SWAT2012 中，**HRU 没有空间坐标，同一子流域内不同 HRU 之间相互独立、互不汇流**。==所有 HRU 各自算完产水、产沙与产氮后，在 `subbasin.f` 末尾通过面积加权直接汇总进所属子流域主河道。==

#### 输入文件扩展名家族速览
- **总控与全局层**：`file.cio`（总目录与模拟起止年、预热年数 `NYSKIP`）、`.bsn`（全流域共用参数，如氮矿化/反硝化/淋溶系数）、`.wwq`（河道藻类与水质全局常数）、`fig.fig`（路由拓扑指令序列）。
- **子流域与 HRU 层**：`.sub`（子流域气象与地形汇总）、`.hru`（蒸发补偿 `ESCO`/`EPCO`、坡面长度）、`.mgt`（`CN2` 与耕作施肥灌溉日程）、`.sol`（多层土壤物性）、`.gw`（浅层/深层含水层与基流参数）、`.chm`（初始土壤 $\text{NO}_3^-$、有机氮磷库）。
- **河道与水体层**：`.rte`（河道几何、曼宁糙率 `CH_N2`、河床渗漏 `CH_K2`）、`.swq`（河段 QUAL2E 反应常数 `BC1`–`BC4`, `RS1`–`RS5`）、`.res`/`.pnd`（水库/池塘参数）。

---

### 1.3 第一阶段详讲：陆面阶段（Land Phase）——逐过程数学公式与参数含义

陆面阶段在每个 HRU 上按日步长（$\Delta t = 1\text{ d}$）依次执行以下 9 个计算环节：

#### （1）土壤水量平衡总方程
$$SW_t = SW_0 + \sum_{i=1}^{t}\left(R_{\text{day}} - Q_{\text{surf}} - E_a - w_{\text{seep}} - Q_{\text{gw}}\right)$$
- $SW_t$：第 $t$ 天末土壤剖面含水量（mm）；$SW_0$：初始含水量（mm）；
- $R_{\text{day}}$：第 $i$ 天液态降水+融雪量（mm）；$Q_{\text{surf}}$：地表径流（mm）；$E_a$：实际蒸散发（mm）；==$w_{\text{seep}}$：离开土壤底部的总渗漏量（mm）====；$Q_{\text{gw}}$：浅层基流（mm）==。（若存在侧向壤中流 $Q_{\text{lat}}$ 与暗管排水 $Q_{\text{tile}}$，则一并计入总产水深 $Q_{\text{yield}} = Q_{\text{surf}} + Q_{\text{lat}} + Q_{\text{gw}} + Q_{\text{tile}}$。）

#### （2）积雪累积与度日融雪  Rday 降水量+融雪量
- **雪雨判定**：当日均温 $T_{\text{av}} \le \text{SFTMP}$（降雪临界气温，°C）时，降水存入雪包 `SNO`；
- **雪包温度更新**：受滞后系数 `TIMP` 控制平滑前一日雪包温度与当日气温：$T_{\text{snow},i} = T_{\text{snow},i-1}(1 - \text{TIMP}) + T_{\text{av}}\cdot \text{TIMP}$；

<u>timp：**经验默认值 + 后期率定反演**的参数 春季融雪洪峰反推</u>

- **度日融雪**：当 $T_{\text{snow}} > \text{SMTMP}$（融雪临界气温）时，日融雪量与融雪因子 $b_{\text{mlt}}$（在夏季最大值 `SMFMX` 与冬季最小值 `SMFMN` 间呈正弦变化）及积雪覆盖率 `sno_cov` 成正比，融雪水合并入 `precipday`。降水量参数

![image-20261216140249140](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216140249140.png)

![image-20261216140258533](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216140258533.png)

81春分

![image-20261216140424134](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216140424134.png)

#### （3）冠层截留与地表产流（SCS-CN 完整动态公式）
1. **冠层截留**：由植物最大叶面积指数 $\text{BLAI}$ 和最大冠层截留能力 `CANMX`（mm）按当前 $\text{LAI}$ 缩放：
   $$can_{\text{day}} = \text{CANMX} \cdot \frac{\text{LAI}}{\text{BLAI}}$$
   降水优先填满冠层缺水量，剩余液态水才参与地面产流。

   canmx **PML-V2** 蒸散发产品的“冠层截留分量”反推，**用遥感 $\text{LAI}$ 经验公式直接推算**

2. **SCS-CN 基准转换（AMC I / II / III）**：由 LULC × HSG 查表得到中等湿润状态曲线数 $\text{CN}_2$（**美国水土保持局径流曲线数**），并由此推算干燥状态 $\text{CN}_1$（AMC I）和湿润状态 $\text{CN}_3$（AMC III）：
   $$\text{CN}_1 = \text{CN}_2 - \frac{20\cdot(100 - \text{CN}_2)}{100 - \text{CN}_2 + \exp\big[2.533 - 0.0636(100 - \text{CN}_2)\big]}$$
   $$\text{CN}_3 = \text{CN}_2 \cdot \exp\big[0.00673\cdot(100 - \text{CN}_2)\big]$$
   （坡度大于 5% 时，SWAT 还会根据坡度 `HRU_SLP` 自动对 $\text{CN}_2$ 做地形修正。）

![image-20261216141008216](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216141008216.png)

**地表盖了什么（LULC）**：城市水泥地 > 农田 > 草地 > 森林；

**下雨前土壤有多湿（AMC，前期湿润条件）**：    

- **久旱干透（AMC I $\to \text{CN}_1 < \text{CN}_2$）**：干海绵极能吸水，产流少；
- **正常湿度（AMC II $\to \text{CN}_2$）**：基准值；
- **刚下完大雨泡透了（AMC III $\to \text{CN}_3 > \text{CN}_2$）**：湿海绵吸不动了，再下雨几乎全流走，产流猛。

**土质渗水快慢（HSG，水文土壤组 A/B/C/D）**

1. **每日滞留参数 $S$ 的动态更新**（土壤越湿，$S$ 越小，产流越猛）：

   - 依据 $\text{CN}_1$ 和 $\text{CN}_3$ 对应的最大滞留量 $S_{\max} = 25.4(1000/\text{CN}_1 - 10)$ 与 $S_3 = 25.4(1000/\text{CN}_3 - 10)$，确定曲线形状系数 $w_1, w_2$；
   - 每日按当前土壤剖面含水量 $SW$（扣除凋萎点，对应田间持水量 $FC$ 与饱和含水量 $SAT$）更新当日滞留量 $S$：
     $$S = S_{\max}\cdot\left[1 - \frac{SW}{SW + \exp(w_1 - w_2 \cdot SW)}\right], \qquad \text{CN}_{\text{day}} = \frac{25400}{S + 254}$$
   - （*注：若流域选项 `ICN = 1/2`，SWAT 改用与潜在蒸散发/水分亏缺联动的植物 ET 滞留系数 `sci` 更新 $S$，对长期干旱/湿润过渡更平滑。*）

   `ICN` 是 `.bsn`（流域参数文件）里的一个**开关选项**，用来决定 SWAT 每天到底用什么办法动态更新 SCS-CN 里的最大滞留量 $S$（也就是决定“今天地面这海绵有多干、还能吸多少水”）。

   

   **`ICN = 0`（默认：土壤含水量法）**：
     每天拿当前土壤含水量 $SW$ 去套你刚才看到的 $w_1, w_2$ 那条 S 型曲线算出 $S$。
     **缺点**：非常依赖土壤层厚度和持水参数（`SOL_AWC`）。在浅薄土层、或者长期干旱后转湿润的过渡期，$SW$ 的变化有时太急，容易导致产流偏高或旱涝衔接发飘。

   **`ICN = 1`（植物 ET 滞留系数法）**：
     **彻底不用 $w_1, w_2$ 那条曲线了！** 而是把滞留量 $S$（源码 subbasin.f 里叫 `sci`）直接当成一个**每天做加减法递推的状态量**。

   

   **锚点 1（田间持水量 $SW = FC$）**：土壤达到田间持水量时，滞留量恰好等于湿润曲线数 $\text{CN}_3$ 对应的 $S_3$（即 $S(FC) = S_3$）；

   **锚点 2（完全饱和 $SW = SAT$）**：土壤彻底灌满水时，曲线数应接近 $99$，对应极小滞留量 $S = 25.4(1000/99 - 10) \approx 2.54\text{ mm}$（即 $S(SAT) = 2.54\text{ mm}$）。

   

2. **地表径流深度计算**（`surq_daycn.f`）：
   $$Q_{\text{surf}} = \begin{cases} \dfrac{(R_{\text{day}} - 0.2S)^2}{R_{\text{day}} + 0.8S}, & R_{\text{day}} > 0.2S \\ 0, & R_{\text{day}} \le 0.2S \end{cases}$$
   ==其中 $0.2S$ 为初损（Initial Abstraction）。若 HRU 含有城镇建设用地，不透水区单独用 $\text{CN}_{\text{imp}} = 98$ 算产流，并按直接连通不透水率 `FCIMP` 与透水区加权。==
   ==（*亚日降雨输入时，SWAT 改用 **Green-Ampt & Mein-Larson** 下渗模型基于湿润锋吸力 `WF` 与 $K_{\text{sat}}$ 逐时段积算下渗与超渗径流。*==）

3. **地表汇流滞后（`SURLAG`）**：大流域当日产生的 $Q_{\text{surf}}$ 不会当天全部到达河道，而是根据子流域汇流时间 $t_{\text{conc}}$ 与滞后系数 `SURLAG` 逐日释放：
   $$Q_{\text{surf,day}} = (Q_{\text{surf}}' + Q_{\text{stor},i-1})\cdot\left[1 - \exp\left(\frac{-\text{SURLAG}}{t_{\text{conc}}}\right)\right]$$

#### （4）潜在蒸散发（PET）与实际蒸散发（$E_a$）
1. **三套 PET 算法**：
   - **Penman-Monteith**（`IPET = 1`）：最物理完整，联合净辐射 $H_{\text{net}}$、饱和水汽压差 $(e_z^o - e_z)$、空气动力学阻力与冠层阻力；
   - **Priestley-Taylor**（`IPET = 0`）：仅依赖净辐射与气温，以经验系数 $\alpha_{\text{pet}} \approx 1.28$ 估算湿润条件蒸发；
   - **Hargreaves**（`IPET = 2`）：经验温度法，仅需天文辐射 $H_0$ 与日均温/日较差 $(T_{\max} - T_{\min})^{0.5}$。
2. **实际蒸散发三级扣减与补偿系数**：
   
   - 第一级：先蒸发冠层截留水 $E_{\text{can}}$；
   
   给定当日潜在蒸散发总量 $E_o$（`pet_day`）与树冠上当前兜着的水量 $R_{\text{INT}}$（`canstor`）：
   
   - 若 $E_o < R_{\text{INT}}$（大气蒸发能力还不够把树叶晒干）： $E_{\text{can}} = E_o, \qquad R_{\text{INT}}^{\text{new}} = R_{\text{INT}} - E_o, \qquad E_o' = 0$
   - 若 $E_o \ge R_{\text{INT}}$（树叶全晒干，还有剩余蒸发需求 $E_o'$ 留给下面的植物和土壤）： $E_{\text{can}} = R_{\text{INT}}, \qquad R_{\text{INT}}^{\text{new}} = 0, \qquad E_o' = E_o - R_{\text{INT}}$
   
   - 第二级：剩余蒸发需求按当前 $\text{LAI}$ 拆成**潜在植物蒸腾** $E_t^\circ$（$\text{LAI} \le 3$ 时线性增长）与**潜在土壤蒸发** $E_s^\circ$（随地面植被和残茬覆盖指数衰减）；
   
   ###### **1. 潜在植物蒸腾 $E_t^\circ$（`ep_max`）**
   
   （对于 Priestley-Taylor 和 Hargreaves 方法；Penman-Monteith 已在 `etpot.f` 里直接算好）： $E_t^\circ = \begin{cases} \dfrac{\text{LAI}}{3.0}\cdot E_o', & 0 \le \text{LAI} \le 3.0 \\[6pt] E_o', & \text{LAI} > 3.0 \end{cases}$ 物理直觉：当叶面积指数 $\text{LAI}$ 超过 $3.0$ 时，树冠基本把天空遮严，植物潜在蒸腾需求达到上限 $E_o'$。
   
   ###### **2. 潜在土壤蒸发 $E_s^\circ$（`es_max`）**
   
   地表活植被生物量与残茬干重 `sol_cov`（kg/ha）会遮挡阳光，按指数衰减计算土壤覆盖系数 $\text{cov}_{\text{sol}}$（若积雪 $\ge 0.5\text{ mm}$ 则直接取 $0.5$）： $\text{cov}_{\text{sol}} = \exp\Big(-5.0\times 10^{-5}\cdot(\text{sol\_cov} + 0.1)\Big), \qquad E_s = E_o' \cdot \text{cov}_{\text{sol}}$ 为了保证“潜在土壤蒸发 + 潜在植物蒸腾”不会超过大气总剩余蒸发能力 $E_o'$，再做一次能量封顶缩放： $E_s^\circ = \min\left(E_s,\; \frac{E_s \cdot E_o'}{E_s + E_t^\circ}\right)$ （若地表有积雪，优先从雪包里扣除升华量 `snoev`，剩下的才作为真正作用于土壤剖面的潜在蒸发需求 $E_s''$。）
   
   - 第三级：
     - **土壤蒸发深度分配（`ESCO`）**：土壤越深越难蒸发，第 $\text{ly}$ 层允许蒸发能力按深度权重抽取；其中 **土壤蒸发补偿系数 `ESCO` $\in [0, 1]$** 控制从下层补偿蒸发的比例：**`ESCO` 越小，越允许从深层土壤往上抽水蒸发，总 $E_a$ 越大、产流越少**；
     - **植物蒸腾吸收（`EPCO`）**：当根区上层土壤缺水时，**植物吸收补偿系数 `EPCO` $\in [0, 1]$** 控制根系向湿润下层土壤补足蒸腾的能力：**`EPCO` 越大，植物在表层干旱时越能从深层吸水维持蒸腾**。
   
   **累计深度蒸发曲线 $E_{\text{soil},z}$**（深度 $z$ 单位为 mm）： $E_{\text{soil},z} = E_s'' \cdot \frac{z}{z + \exp(2.374 - 0.00713\,z)}$ 代入两个深度感受一下它的分布：
   
   - $z = 10\text{ mm}$（最表层 1 cm）：$\approx 50\%$ 的土壤蒸发需求集中在最上面 1 cm；
   - $z = 100\text{ mm}$（前 10 cm）：累计已占 $\approx 95\%$。
   
   **第 $\text{ly}$ 层分到的蒸发需求（`ESCO` 登场！）**： $E_{\text{soil,ly}} = E_{\text{soil},z_{\text{lower}}} - \text{ESCO}\cdot E_{\text{soil},z_{\text{upper}}}$ **看这个减号就能一眼明白 `ESCO` 为什么越小蒸发越大**：
   
   - 当 **`ESCO = 1.0`**：第 $\text{ly}$ 层只能拿“本层底累计值 $-$ 上层底累计值”的差额（哪怕第 1 层已经干透蒸不出水，第 2 层也绝不替它分担）；
   - 当 **`ESCO = 0.0`（或调小）**：减号后面趋近于 $0$，第 $\text{ly}$ 层几乎可以拿满整条累计曲线的配额去替表层把没蒸够的指标补上（总和仍受 `esleft` 封顶），所以 **`ESCO` 越小 $\implies$ 深层向上补偿越强 $\implies$ 实际土壤蒸发越大、产流越少**。



#### （5）土壤分层下渗与侧向壤中流（`percmain.f`）
SWAT 将土壤剖面划分为 $\text{ly} = 1\dots n_{\text{ly}}$ 层，在代码内部土壤水分状态 `sol_st` 与田间持水量 `sol_fc` 均已扣除凋萎点含水量。
1. **可排水重力水**：只有当某层含水量大于田间持水量时才发生重力排水：
   $$SW_{\text{ly,excess}} = \max\big(0,\; SW_{\text{ly}} - FC_{\text{ly}}\big)$$
2. **垂向蓄水演算下渗**：
   $$w_{\text{perc,ly}} = SW_{\text{ly,excess}} \cdot \left[1 - \exp\left(\frac{-\Delta t}{TT_{\text{perc,ly}}}\right)\right], \qquad TT_{\text{perc,ly}} = \frac{SAT_{\text{ly}} - FC_{\text{ly}}}{K_{\text{sat,ly}}}$$ 最大偷税速度所需的渗水时间
   其中 $\Delta t = 24\text{ h}$，$K_{\text{sat,ly}}$（即 `.sol` 中的 `SOL_K`）为饱和导水率（mm/h）。最底层土壤渗出的水量累计为进入包气带的 $w_{\text{seep}}$（`sepbtm`）。 解一个微分方程
3. **侧向壤中流（运动蓄水模型）**：在坡度较陡（`HRU_SLP`）或坡长 `SLSOIL` 较短的坡面，重力水还会沿相对不透水土层界面横向流出进入河道：
   $$Q_{\text{lat,ly}} = 0.024 \cdot \frac{2\cdot SW_{\text{ly,excess}} \cdot K_{\text{sat,ly}} \cdot \text{slp}}{\phi_d \cdot L_{\text{hill}}}$$
   并受侧向流汇流滞后时间 `LAT_TTIME` 平滑。

- $\phi_d$ 是**可排水孔隙度**（总孔隙率 $-$ 田间持水量孔隙率，无量纲），表示土里真正能装重力水的空隙比例。同样 $1\text{ mm}$ 水放进土里，水位高度会放大成 $1/\phi_d$；
- 又因为饱和带是**三角形**，坡脚最大厚度 $H_o$ 正好是全坡平均厚度的 **2 倍**： $H_o = \frac{2 \cdot SW_{\text{ly,excess}}}{\phi_d} \quad (\text{mm})$

**达西定律算顺坡横流速度 $v_{\text{lat}}$**：

- 水顺着斜坡横着渗出的流速等于饱和导水率乘以坡度： $v_{\text{lat}} = K_{\text{sat,ly}} \cdot \text{slp} \quad (\text{mm/h})$

**为什么最前面乘 `0.024`？**（纯粹的单位换算！）

- 坡脚出口截面高度是 $H_o$（mm），以速度 $v_{\text{lat}}$（mm/h）流一整天（**24 h**），流出的总水量再平摊到整个坡长 $L_{\text{hill}}$（单位 **m = 1000 mm**）上，折算成坡面平均产水深（mm/day）： $Q_{\text{lat,ly}} = \underbrace{\frac{24\text{ h/day}}{1000\text{ mm/m}}}_{\mathbf{0.024}} \cdot \frac{H_o \cdot v_{\text{lat}}}{L_{\text{hill}}} = 0.024 \cdot \frac{2\cdot SW_{\text{ly,excess}} \cdot K_{\text{sat,ly}} \cdot \text{slp}}{\phi_d \cdot L_{\text{hill}}}$

#### （6）浅层与深层地下水（`gwmod.f`）
SWAT2012 把每个 HRU 土壤剖面下方抽象为**包气带延迟 → 浅层（无压）含水层 + 深层（承压）含水层**：
1. **包气带指数滞后（`GW_DELAY` = $\delta_{\text{gw}}$，单位：天）**：
   $$w_{\text{rchrg},i} = \left(1 - e^{-1/\delta_{\text{gw}}}\right) w_{\text{seep},i} + e^{-1/\delta_{\text{gw}}} w_{\text{rchrg},i-1}$$
   `GW_DELAY` 越大，雨季下渗水到达地下水位的时间越晚、峰值越平缓。

最终到达潜水面的水量叫**地下水补给量** $w_{\text{rchrg},i}$；

1. **深层含水层漏失（`RCHRG_DP`）**：
   $$w_{\text{deep},i} = \text{RCHRG\_DP} \cdot w_{\text{rchrg},i}, \qquad w_{\text{rchrg,sh},i} = w_{\text{rchrg},i} - w_{\text{deep},i}$$
   漏入深层含水层的水量通常视为离开当前流域水循环系统（系统水量净损失）。

2. **毛管蒸散（`GW_REVAP` & `REVAPMN`）**：当浅层蓄水深 $aq_{\text{sh}} \ge \text{REVAPMN}$ 时，浅层地下水可按 $w_{\text{revap}} = \text{GW\_REVAP} \cdot E_o$ 向上毛管补给根区或被深根蒸腾消耗。

   

   **`REVAPMN`（阈值水深，mm，默认 750 mm）**：**触发门槛**。只有浅层含水层蓄水深 $aq_{\text{sh}} \ge \text{REVAPMN}$ 时（说明水位够高、离根区够近），才允许发生 `revap`；低于这个水位，毛管吸不上来，直接停止。实际抽水量也不会把 $aq_{\text{sh}}$ 抽穿到 `REVAPMN` 以下。

   **`GW_REVAP`（毛管蒸散系数，默认 0.02，范围 0.02～0.20）**：控制向上抽水能力占当日潜在蒸散发 $E_o$ 的比例。值越大，干旱期浅层地下水被“往上抽干”得越厉害，**枯水期基流就会明显变小**。

   

3. **线性水库基流退水（`ALPHA_BF` = $\alpha_{\text{gw}}$ & `GWQMN`）**：只有当 $aq_{\text{sh}} > \text{GWQMN}$（产流阈值水深，mm）时才向主河道排泄基流：
   $$Q_{\text{gw},i} = Q_{\text{gw},i-1} e^{-\alpha_{\text{gw}}} + w_{\text{rchrg,sh},i}\left(1 - e^{-\alpha_{\text{gw}}}\right)$$
   其中退水常数 $\alpha_{\text{gw}} \in (0, 1]$（1/天）越大，代表含水层响应越敏捷、退水曲线越陡峭。

退税常数产生由下游水文站反算 枯水期实测流量的对数 $\ln Q$ 对时间 $t$（天）画散点图，**下降直线的斜率绝对值就是 $\alpha_{\text{gw}}$**。

![img](https://bkimg.cdn.bcebos.com/pic/b219ebc4b74543a95d98d44c1a178a82b80114aa)

#### （7）坡面产沙（MUSLE）与颗粒氮富集（`ysed.f` / `orgn.f`）
$$\text{sed} = 11.8 \cdot \left(Q_{\text{surf}} \cdot q_{\text{peak}} \cdot 1000 \cdot \text{area}_{\text{hru}}\right)^{0.56} \cdot K_{\text{USLE}} \cdot C_{\text{USLE}} \cdot P_{\text{USLE}} \cdot LS_{\text{USLE}} \cdot CFRG$$
- $q_{\text{peak}}$ 为按修正有理式计算的洪峰流量（$\text{m}^3/\text{s}$），$\text{area}_{\text{hru}}$ 为 HRU 面积（ha）；
- 泥沙优先带走细颗粒粘粒与表层有机质，因此泥沙中有机氮含量与表层土壤有机氮浓度的比值（**富集比** $\varepsilon_{\text{N:sed}}$）随泥沙浓度减小而呈幂律增大，计算公式 $\text{orgN}_{\text{surf}} = 0.001 \cdot \text{conc}_{\text{orgN}} \cdot \frac{\text{sed}}{\text{area}_{\text{hru}}} \cdot \varepsilon_{\text{N:sed}}$。

![image-20261216144702816](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216144702816.png)

**KUSLE（土壤可蚀性因子，`.sol` 中的 `USLE_K`）**： 衡量“土本身松不松散、容不容易被冲散”。粉粒/细砂含量高的土（如黄土）最易被冲，$K$ 大；黏粒团聚结实、有机质丰富的土抗冲性强，$K$ 小。

**$LS_{\text{USLE}}$（坡长坡度地形因子）**： 由 HRU 的坡度（`HRU_SLP`）和坡长（`SLSUBBSN`）决定。**坡越陡**，水流重力加速越猛；**坡越长**，水流越往下汇集越深越快，产沙越严重。

**CUSLE（植被覆盖与管理因子）**： 地面作物冠层、草皮和枯枝落叶挡住了多少水流冲刷。裸地接近 $1$，密林/浓密草地可低至 $0.001 \sim 0.01$。在 SWAT 里它**每天动态变化**——随着作物长叶和地表残茬增减实时更新。

**$P_{\text{USLE}}$（水土保持措施因子，`.mgt` 中的 `USLE_P`）**： 反映人类采取的工程或耕作保土措施给产沙“打几折”。顺坡裸耕没有任何措施时 $P = 1$；修水平梯田、等高耕作或植物篱时，可降到 $0.1 \sim 0.5$。

**$CFRG$（表层碎石覆盖因子）**： 计算公式为 $CFRG = \exp(-0.053 \cdot \text{rock})$（`rock` 为表层土中砾石的质量百分比）。地表碎石就像给土壤铺了一层“石铠甲”，能保护底下的细土不被冲走：无碎石时 $CFRG = 1$，碎石越多 $CFRG$ 越小。

#### （8）作物生长（PHU 积温模型）与农事管理（`.mgt`）
- 每日热量单位增量 $\Delta HU = \max(0, T_{\text{av}} - T_{\text{base}})$，累计比值 $\text{fr}_{\text{PHU}} = \sum \Delta HU / \text{PHU}$ 驱动冠层叶面积指数 $\text{LAI}$、根系深度、潜在生物量积累 $\Delta bio = \text{BIO\_E} \cdot H_{\text{phosyn}}$（`BIO_E` 为辐射利用效率）；
- 实际生物量受水分、温度、氮素和磷素四重胁迫因子的最小值限制；
- `.mgt` 支持按固定日历日期或按 $\text{fr}_{\text{PHU}}$ 触发种植、施肥（拆分为 $\text{NH}_4^+$、$\text{NO}_3^-$、有机氮）、耕作混合（重新均化表层残茬与养分）、灌溉（可触发自动补灌）与收割移出。

#### （9）土壤 5 大氮库与完整氮循环数学公式（`nminrl.f` / `nitvol.f` / `nlch.f`）
SWAT 在每层土壤中追踪 5 个氮库：**新鲜有机氮 $\text{orgN}_{\text{fr}}$**、**活跃有机氮 $\text{orgN}_{\text{act}}$**、**稳定有机氮 $\text{orgN}_{\text{sta}}$**、**铵态氮 $\text{NH}_4^+$**、**硝态氮 $\text{NO}_3^-$**。

```text
           [施肥 / 豆科固氮 / 降雨湿沉降(RCN) / 作物残茬]
                         │
        ┌────────────────┼────────────────┐
        ▼                ▼                ▼
  [新鲜有机氮] ──► [活跃有机氮] ◄──► [稳定有机氮]
   (sol_fon)        (sol_aorgn)       (sol_orgn)
        │ (80%→NO3,      │ (CMN矿化: hmn)
        │  20%→活跃)     │
        └───────┬────────┘
                ▼
         [铵态氮 NH4+] ──► (氨挥发 NH3↑: rvol, 受深度因子dpf控制)
                │
                │  (硝化作用: rnit, 受温度tf与水分swf控制)
                ▼
         [硝态氮 NO3-] ──┬──► 厌氧反硝化 (N2/N2O↑: sut >= SDNCO 时触发 CDN 指数衰减)
                          ├──► 作物根系吸收 (按需求与层内 NO3 供需分配)
                          ├──► 地表径流迁移 (NPERCO * co * Q_surf)
                          ├──► 侧向壤中流迁移 (co * Q_lat, 含距河道衰减)
                          └──► 垂直淋溶进入浅层地下水 (percn) ──► 半衰期衰减(HLIFE_NGW)后随基流入河
```

1. <u>**温湿度公共调节因子**（`nminrl.f`）：</u>
   <u>$$\gamma_{\text{sw,ly}} = 0.1 + 0.9\sqrt{\frac{SW_{\text{ly}}}{FC_{\text{ly}}}} \;(\ge 0.05), \qquad \gamma_{\text{tmp,ly}} = 0.9\frac{T_{\text{soil}}}{T_{\text{soil}} + \exp(9.93 - 0.312\,T_{\text{soil}})} + 0.1$$</u>
   <u>合成因子 $\text{csf} = \sqrt{\gamma_{\text{tmp,ly}} \cdot \gamma_{\text{sw,ly}}}$（仅当 $T_{\text{soil}} > 0^\circ\text{C}$ 时发生生物转化）。</u>
2. <u>**活跃 $\leftrightarrow$ 稳定腐殖质慢平衡与矿化**：</u>
   <u>$$N_{\text{trns,ly}} = 10^{-5}\left[\text{orgN}_{\text{act,ly}}\left(\frac{1}{\text{NACTFR}} - 1\right) - \text{orgN}_{\text{sta,ly}}\right], \qquad N_{\text{mina,ly}} = \text{CMN}\cdot \text{csf} \cdot \text{orgN}_{\text{act,ly}}$$</u>
   <u>其中 `NACTFR` 默认 0.02，`CMN` 为腐殖质矿化速率常数。</u>
3. <u>**表层新鲜残茬分解**（仅前两层 `k <= 2`）：分解速率受碳氮比限制因子 $\text{cnrf} = \exp[-0.693(\text{C:N}-25)/25]$、碳磷比限制因子及植物残茬系数 `RSDCO` 控制；分解出的氮 **80% 直接进入 $\text{NO}_3^-$ 库，20% 并入活跃有机氮库**。</u>
4. <u>**硝化与氨挥发竞争**（`nitvol.f`，要求 $T_{\text{soil}} > 5^\circ\text{C}$）：</u>
   - <u>温度因子 $tf = 0.41(T_{\text{soil}} - 5)/10$；水分因子 $swf$（在凋萎点与 $0.25 FC$ 间线性增长至 1）；深度因子 $dpf = 1 - z_{\text{mid}} / [z_{\text{mid}} + \exp(4.706 - 0.0305\,z_{\text{mid}})]$；</u>
   - <u>硝化潜势 $\eta_{\text{nit}} = tf\cdot swf$，挥发潜势 $\eta_{\text{vol}} = tf\cdot dpf \cdot 0.15$；</u>
   - <u>先算总转化量 $N_{\text{nv}} = \text{NH}_4 \cdot [1 - \exp(-\eta_{\text{nit}} - \eta_{\text{vol}})]$，再按 $1 - e^{-\eta_{\text{nit}}}$ 与 $1 - e^{-\eta_{\text{vol}}}$ 比例劈分给硝化（入 `sol_no3`）和氨挥发（离开系统）。</u>
5. <u>**厌氧反硝化脱氮**（`nminrl.f` / `ndenit.f`）：</u>
   <u>当水分因子 $\gamma_{\text{sw,ly}} \ge \text{SDNCO}$（反硝化触发阈值，通常在 $0.90\text{–}1.10$ 附近）时进入厌氧态，按指数损失 $\text{NO}_3^-$：</u>
   <u>$$N_{\text{denit,ly}} = \text{NO}_{3,\text{ly}} \cdot \left[1 - \exp\left(-\text{CDN}\cdot \gamma_{\text{tmp,ly}} \cdot \text{orgC}_{\text{ly}}\right)\right]$$</u>
6. <u>**硝态氮随水流迁移与淋溶**（`nlch.f`）：</u>
   <u>记离开第 $\text{ly}$ 土层的总移动水量为 $w_{\text{mobile}} = Q_{\text{surf}} + Q_{\text{lat,ly}} + w_{\text{perc,ly}}$（仅第一层包含 $Q_{\text{surf}}$）。考虑土壤负电荷胶体对阴离子的排斥孔隙率 $\theta_e$（`ANION_EXCL`，默认约 0.5），移动水体中的 $\text{NO}_3^-$ 平均浓度 `co` 为：</u>
   <u>$$\text{conc}_{\text{NO3,mobile}} = \frac{\text{NO}_{3,\text{ly}} \cdot \left[1 - \exp\left(\dfrac{-w_{\text{mobile}}}{(1 - \theta_e)\cdot SAT_{\text{ly}}}\right)\right]}{w_{\text{mobile}}}$$</u>
   - <u>**地表径流输出**：$\text{NO}_{3,\text{surf}} = \text{NPERCO} \cdot \text{conc}_{\text{NO3,mobile}} \cdot Q_{\text{surf}}$（`NPERCO` $\in [0, 1]$ 刻画表层径流与土壤水混合不完全程度）；</u>
   - <u>**侧向壤中流输出**：表层按 $\text{NPERCO}\cdot \text{conc}_{\text{NO3,mobile}}\cdot Q_{\text{lat,1}}$，下层直接用 $\text{conc}_{\text{NO3,mobile}}\cdot Q_{\text{lat,ly}}$（源码还会按到河道距离 `DIS_STREAM` 扣减沿程截留）；</u>
   - <u>**垂直淋溶输出**：$\text{NO}_{3,\text{perc,ly}} = \text{conc}_{\text{NO3,mobile}} \cdot w_{\text{perc,ly}}$，最底层输出 `percn` 进入浅层地下水库。</u>
7. <u>**浅层地下水硝酸盐衰减（`HLIFE_NGW`）与湿沉降（`RCN`）**：</u>
   - <u>降雨直接按降雨中无机氮浓度 `RCN`（mg N/L）向表层输入湿沉降氮；</u>
   - <u>进入浅层含水层的硝态氮按一阶半衰期 $t_{1/2,\text{gw}}$（`HLIFE_NGW`，天）衰减，剩余部分按当日基流 $Q_{\text{gw}}$ 占浅层含水层总水量比例排入河道。</u>

---

### 1.4 第二阶段详讲：河道演进阶段（Routing Phase）——水力学、泥沙与 QUAL2E 水质

#### （1）河道水力学几何与曼宁流速
SWAT2012 默认将河道断面简化为**==梯形主槽（边坡 $1:2$）+ 漫滩泛洪梯形槽==（边坡 $1:4$）**，输入主槽顶宽 `CH_W2`、槽深 `CH_D`、河长 `CH_L2`、纵坡 `CH_S2` 与曼宁糙率 `CH_N2`。给定蓄水体积可反算水深 $d$、过水断面面积 $A_{\text{ch}}$ 与湿周 $P_{\text{ch}}$，由**曼宁公式**求得平均流速与河段传播时间 $TT$：
$$v_c = \frac{R_{\text{ch}}^{2/3}\cdot \text{CH\_S2}^{1/2}}{\text{CH\_N2}}, \qquad q_{\text{ch}} = A_{\text{ch}} \cdot v_c, \qquad TT = \frac{V_{\text{stored}}}{q_{\text{ch}}}$$

#### （2）河道水量演进两大算法（`route.f`）
1. **变蓄量法（Variable Storage, `irte = 0`，`rtday.f`）**：
   $$SC = \min\left(1,\; \frac{2\Delta t}{2TT + \Delta t}\right), \qquad V_{\text{out}} = SC \cdot \left(V_{\text{in}} + V_{\text{stored}}\right)$$
   蓄水系数 $SC$ 控制洪峰坦化与延时；物理意义清晰、无条件稳定。

   ![image-20261216145545041](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216145545041.png)

   - **把河段看成一只“进水—存水—出水”的水桶**：    
     - $V_{\text{in}}$ 是本时段从上游和本子流域汇进河段的水量，$V_{\text{stored}}$ 是上一时段河段里还留着的存水；两者相加 $(V_{\text{in}} + V_{\text{stored}})$ 就是此刻河段里**总共可支配的水**。
     - **演进时间 $TT$**：水流走完这段河（长 $L_{\text{ch}}$）需要的时间，等于河长除以当前流速 $v_c$（由**曼宁公式**算出）。
     - **为什么叫“变”蓄量法**：洪水涨落时水深在变 $\rightarrow$ 曼宁流速 $v_c$ 在变 $\rightarrow$ 演进时间 $TT$ 和蓄水系数 $SC$ **每一步都在动态变化**。
   - **蓄水系数 $SC \in (0, 1]$ 的直觉**：它就是“本时段能把河道里几成的水放出去”：    
     - 河短水急（$TT \ll \Delta t$）$\Rightarrow SC \to 1$：水几乎当场全流出去，几乎不滞后；
     - 河长坡缓（$TT \gg \Delta t$）$\Rightarrow SC$ 很小：大部分水暂时憋在河段里慢慢放，洪峰被显著削平和推迟。
   - **为什么说它“无条件稳定”**：因为 $SC$ 被 $\min(1, \dots)$ 死死卡在 $(0, 1]$ 之间，流出水量 $V_{\text{out}}$ 永远不会超过河道总水量，也绝不会算出负流量或数值爆炸。

2. **马斯京根法（Muskingum, `irte = 1`，`rtmusk.f`）**：
   $$V_{\text{out},2} = C_1 V_{\text{in},2} + C_2 V_{\text{in},1} + C_3 V_{\text{out},1}$$
   其中楔形权重 $X$（`MSK_X`，通常 $0\text{–}0.3$）与蓄泄时间 $K$（由正常流与洪峰流传播时间按 `MSK_CO1`/`MSK_CO2` 加权）共同决定系数 $C_1 + C_2 + C_3 = 1$。

![image-20261216151046959](C:\Users\ThinkBook 16\AppData\Roaming\Typora\typora-user-images\image-20261216151046959.png)

#### （3）河道水量损益与河岸蓄水交互
- **河床渗漏损失**：根据湿周、传播时间与河床有效导水率 `CH_K2`（mm/h）计算渗漏损失 `rttlc`，按比例 `TRNSRCH` 漏入深层含水层，其余补给河岸蓄水 `bankst`；
- **河岸蓄水回归流与蒸发**：河道蒸发受 `EVRCH` 调节；河岸蓄水通过 `CH_REVAP` 发生蒸发消耗，并按退水系数 `ALPHA_BNK` 缓慢回补河道。

#### （4）河道泥沙演进（简化 Bagnold 法）
SWAT 计算河段最大输沙浓度 $\text{conc}_{\text{sed,ch,mx}} = \text{SPCON}\cdot v_{\text{pk}}^{\text{SPEXP}}$（`SPCON` 与 `SPEXP` 为经验系数与指数，通常 `SPEXP` $\approx 1.0\text{–}2.0$）：
- 若入流含沙浓度高于最大输沙能力，发生**淤积**；
- 若低于最大输沙能力，则按河床/河岸侵蚀因子 `CH_COV1`、`CH_COV2` 发生**冲刷再悬浮**。

#### （5）河道内 QUAL2E 四形态氮耦合动力学（`watqual.f`）
1. <u>**水温与温度校正**：水温由经验线性关系估算（或采用平衡水温模块 `temparms`），所有生化速率均按 Arrhenius 方程随水温 $T_w$（°C）校正：</u>
   <u>$$\Theta(k, \theta, T_w) = k_{20}\cdot \theta^{T_w - 20}$$</u>
2. <u>**低氧抑制修正**：当河道溶解氧 $O_2$ 偏低时，硝化作用受阻（`cordo` = $1 - \exp(-0.6\,O_2)$）：</u>
   <u>$$BC_{1,\text{mod}} = BC_1 \cdot \text{cordo}, \qquad BC_{2,\text{mod}} = BC_2 \cdot \text{cordo}$$</u>
3. <u>**藻类与四形态氮联动更新**（在有效停留比例 $t_{\text{day}} = \min(\text{rttime}/24, 1)$ 内）：</u>
   - <u>**有机氮 `organicn`**：$\Delta \text{OrgN} = \big(\alpha_1 \Theta(\rho_{\text{alg}}, T_w)\text{Alg} - \Theta(BC_3, T_w)\text{OrgN} - \Theta(RS_4, T_w)\text{OrgN}\big)\cdot t_{\text{day}}$</u>
   - <u>**氨氮 `ammonian`**：$\Delta \text{NH}_4 = \left(\Theta(BC_3, T_w)\text{OrgN} - \Theta(BC_{1,\text{mod}}, T_w)\text{NH}_4 + \dfrac{\Theta(RS_3, T_w)}{1000\,d} - f_1 \alpha_1 \Theta(\mu_{\text{alg}}, T_w)\text{Alg}\right)\cdot t_{\text{day}}$</u>
     <u>其中 $f_1 = \dfrac{P_N\cdot \text{NH}_4}{P_N\cdot \text{NH}_4 + (1 - P_N)\cdot \text{NO}_3}$ 为藻类对氨氮的优先摄取比例（`P_N` 为偏好因子）。</u>
   - <u>**亚硝态氮 `nitriten`**：$\Delta \text{NO}_2 = \big(\Theta(BC_{1,\text{mod}}, T_w)\text{NH}_4 - \Theta(BC_{2,\text{mod}}, T_w)\text{NO}_2\big)\cdot t_{\text{day}}$</u>
   - <u>**硝态氮 `nitraten`**：$\Delta \text{NO}_3 = \big(\Theta(BC_{2,\text{mod}}, T_w)\text{NO}_2 - (1 - f_1)\alpha_1 \Theta(\mu_{\text{alg}}, T_w)\text{Alg}\big)\cdot t_{\text{day}}$</u>

#### （6）水库、池塘与湿地截留（`.res` / `.pnd`）
水库采用水量平衡更新库容（入流 + 库面降水 $-$ 库面蒸发 $-$ 库底渗漏 `RES_K` $-$ 下泄量），而营养盐（包括 TN/DIN）的库内净化采用**一级表观沉降速率模型**（受季节性氮沉降速率 `NSETLR1` / `NSETLR2` 与水力停留时间控制），是大型流域拦截陆源氮入海的关键“削峰器”。

---

### 1.5 全模型核心参数百科速查表（含义 + 公式角色 + 产生来源）

| 参数名与所属文件 | 物理含义 | 作用机制与公式角色 | 参数产生方式（元数据 / 公式 / 率定） | 典型范围与率定方式 | 数值增大后的影响 |
|---|---|---|---|---|---|
| `CN2` (`.mgt`) | II 类湿润条件径流曲线数 | 决定 $S_{\max}$ 与 $Q_{\text{surf}}$ | **元数据查表**：由 LULC ×土壤 HSG 查表生成 | `35–98`；`r__` 相对调参（$\pm 20\%$） | 地表径流 $\uparrow$、下渗与基流 $\downarrow$ |
| `SURLAG` (`.bsn`) | 地表径流滞后系数 | 控制大流域当日 $Q_{\text{surf}}$ 入河比例 | **经验默认 / 率定**：默认 4.0 | `0.05–24`；`v__` | 日洪峰变尖、向后拖尾减弱 |
| `ESCO` (`.hru`) | 土壤蒸发补偿系数 | 决定深层土壤向蒸发需求的补足能力 | **默认 / 率定**：默认 0.95 | `0.01–1.0`；`v__` | 深层抽水蒸发 $\downarrow$、实际 ET $\downarrow$、产水 $\uparrow$ |
| `EPCO` (`.hru`) | 植物蒸腾补偿系数 | 决定根系能否从下层湿土补足蒸腾 | **默认 / 率定**：默认 1.0 | `0.01–1.0`；`v__` | 干旱期蒸腾 $\uparrow$、总产水 $\downarrow$ |
| `SOL_AWC` (`.sol`) | 土壤有效持水能力 | 即 $(FC - WP)/z$，决定土壤蓄水库容 | **元数据 + PTF**：由砂/粉/粘粒+OC 经 SPAW 推算 | `0.05–0.35` mm/mm；`r__` | 土壤储水 $\uparrow$、产流与淋溶 $\downarrow$ |
| `SOL_K` (`.sol`) | 土壤饱和导水率 | 决定下渗时间 $TT_{\text{perc}}$ 与侧向流 | **元数据 + PTF**：由质地与容重推算 | `0.1–200` mm/h；`r__` | 下渗与壤中流变快、地表产流 $\downarrow$ |
| `SLSOIL`/`LAT_TTIME` (`.hru`) | 坡长 / 侧向流滞后时间 | 控制壤中流 $Q_{\text{lat}}$ 出流速度与延时 | **DEM 提取 / 率定** | `LAT_TTIME`: `0–180` d；`v__` | 增大滞后时间使壤中流退水更平缓 |
| `GW_DELAY` (`.gw`) | 地下水补给滞后天数 | 包气带指数滤波器常数 $\delta_{\text{gw}}$ | **经验默认 / 率定**：默认 31 d | `1–400` d；`v__` | 基流与地下水氮峰延迟出现、变平缓 |
| `ALPHA_BF` (`.gw`) | 基流退水系数（1/天） | 浅层含水层线性水库指数退水 $\alpha_{\text{gw}}$ | **水文站退水段分析 / 率定** | `0.005–1.0`；`v__` | 基流对降雨响应更快、枯水退水更陡 |
| `GWQMN` (`.gw`) | 产生基流的浅层阈值水深 | $aq_{\text{sh}} > \text{GWQMN}$ 才释放 $Q_{\text{gw}}$ | **率定确定**（默认 1000 mm） | `0–5000` mm；`v__` | 阈值越高，越少产生基流（枯水偏干） |
| `GW_REVAP` (`.gw`) | 地下水毛管蒸散系数 | 控制从浅层含水层向上毛管蒸发量 | **默认 / 率定**：默认 0.02 | `0.02–0.20`；`v__` | 地下水向大气损耗 $\uparrow$、基流 $\downarrow$ |
| `RCHRG_DP` (`.gw`) | 深层含水层渗漏比例 | 分配深层不可逆漏失 $w_{\text{deep}}$ | **默认 / 率定**：默认 0.05 | `0–0.50`；`v__` | 流出流域总水量损失 $\uparrow$、总出流 $\downarrow$ |
| `USLE_K` (`.sol`) | 土壤可蚀性因子 | MUSLE 产沙方程乘数 | **元数据 + 公式**：由土壤粒径与 OC 计算 | `0.01–0.65`；`r__` | 坡面输沙与颗粒有机氮 $\uparrow$ |
| `CH_K2` (`.rte`) | 主河道河床有效导水率 | 控制河段水体渗漏损失 `rttlc` | **地质先验 / 率定**：常年河默认 0 | `0–150` mm/h；`v__` | 河道沿程水量损失 $\uparrow$ |
| `CH_N2` (`.rte`) | 主河道曼宁糙率系数 | 影响曼宁流速 $v_c$ 与传播时间 $TT$ | **河道地貌查表 / 率定** | `0.01–0.15`；`v__` | 流速 $\downarrow$、洪峰推迟且更坦化 |
| `SPCON`/`SPEXP` (`.bsn`) | Bagnold 泥沙输移系数与指数 | 决定河道最大输沙能力与冲淤平衡 | **经验默认 / 泥沙率定** | `SPCON`: `0.0001–0.01`; `SPEXP`: `1–2` | 河道挟沙能力 $\uparrow$、冲刷增强 |
| `CMN` (`.bsn`) | 腐殖质活跃有机氮矿化系数 | 控制 `sol_aorgn` $\to$ `sol_no3` 速率 | **默认 / 氮素率定**：默认 0.0003 | `0.0001–0.003`；`v__` | 土壤无机氮供给 $\uparrow$、淋溶潜势 $\uparrow$ |
| `NACTFR` (`.bsn`) | 活跃有机氮占比目标 | 调控活跃库 $\leftrightarrow$ 稳定库慢平衡 | **经验常数**（默认 0.02） | `0.01–0.10` | 可矿化氮库相对比例 $\uparrow$ |
| `RSDCO` (`.bsn`) | 植物残茬分解系数 | 调控 `sol_fon` 释放 80% $\text{NO}_3^-$ 速率 | **默认 / 作物库**：默认 0.05 | `0.02–0.10` | 残茬矿化释氮加快 |
| `CDN` (`.bsn`) | 反硝化速率常数 | 厌氧条件下 $\text{NO}_3^-$ 指数损失速率 | **率定核心参数**：默认 1.4 | `0–3.0`；`v__` | 土壤脱氮气态损失 $\uparrow$、入河氮 $\downarrow$ |
| `SDNCO` (`.bsn`) | 反硝化触发水分阈值 | $\gamma_{\text{sw}} \ge \text{SDNCO}$ 时触发反硝化 | **率定核心参数**：默认 1.1 | `0.7–1.1`；`v__` | 阈值越大越难触发反硝化、氮流失 $\uparrow$ |
| `NPERCO` (`.bsn`) | 硝态氮地表径流分配系数 | 调节地表径流与淋溶中的 $\text{NO}_3^-$ 分配 | **率定核心参数**：默认 0.2 | `0.01–1.0`；`v__` | 地表径流携带 $\text{NO}_3^-$ 浓度 $\uparrow$ |
| `ANION_EXCL` (`.sol`) | 阴离子排斥孔隙率 | 减小有效孔隙，加速 $\text{NO}_3^-$ 随水迁移 | **土壤质地经验**：默认 0.5 | `0.1–0.7`；`v__` | 移动水体 $\text{NO}_3^-$ 浓度与淋溶速度 $\uparrow$ |
| `HLIFE_NGW` (`.gw`) | 浅层地下水 $\text{NO}_3^-$ 半衰期 | 控制含水层内硝酸盐衰减速率 | **水文地球化学 / 率定** | `10–365` d；`v__` | 半衰期越长，基流输氮与遗留效应 $\uparrow$ |
| `RCN` (`.bsn`) | 降雨中无机氮浓度 | 计算湿沉降输入 `nrain` | **大气监测元数据** | `0.2–3.0` mg N/L；`v__` | 降水直接输入地表的无机氮 $\uparrow$ |
| `BC1`/`BC2`/`BC3` (`.swq`) | 河道 $\text{NH}_4\to\text{NO}_2\to\text{NO}_3$ 及 $\text{OrgN}$ 水解速率 | QUAL2E 河内氮形态相互转化快慢 | **经验默认 / 水质率定** | `BC1/3`: `0.02–1.0`; `BC2`: `0.1–2.0` (1/d) | 河道内有机氮/氨氮更快转为 $\text{NO}_3^-$ |
| `RS3`/`RS4` (`.swq`) | 河道底泥释氨 / 有机氮沉降速率 | 河道底泥与水体氮交换源汇项 | **水质率定** | `RS3`: `0–5`; `RS4`: `0.001–0.1` | `RS3` 增氨氮源，`RS4` 增有机氮沉降汇 |
| `NSETLR1`/`NSETLR2` (`.res`) | 水库氮表观沉降速率 | 决定水库对入库总氮/DIN 的截留率 | **水库实测对比 / 率定** | `1–20` m/yr；`v__` | 水库拦截脱氮能力 $\uparrow$、出库负荷 $\downarrow$ |

---

### 1.6 模块一验收与必读文献（可点击 DOI）
- [ ] 通读 Arnold (1998) 与 Gassman (2007)，建立流域模型整体框架认知
- [ ] 精读 Neitsch (2011) 理论手册 Section 1、Section 2（水文）、Section 3（氮循环）、Section 7（河道演进）
- [ ] 掌握 Arnold (2012) 率定规范与 Moriasi (2007 / 2015) 模型评价阈值（NSE、PBIAS、RSR、$R^2$）
- [ ] 对照上表梳理出自己研究区的 **6 类元数据清单**，并手绘 1 张 **HRU 水量平衡 + 5 大氮库转化 + 河道 QUAL2E 有向框图**
- [ ] 运行配套演示脚本 [01_mini_swat2012_原理与氮收支演示.py](配套Python脚本/01_mini_swat2012_原理与氮收支演示.py)，对照同目录 [swat2012_核心源码](swat2012_核心源码/) 理解水量闭合与韩江风格氮收支账本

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
## 模块二｜最新版 SWAT+（v61.0+）整体架构八大优化与建模实战

### 2.1 为什么要推倒重写？——SWAT2012 的 6 大结构瓶颈诊断
SWAT+（Bieger et al., 2017，DOI: [10.1111/1752-1688.12482](https://doi.org/10.1111/1752-1688.12482)）并非修补几个公式，而是因为 SWAT2012 在整体架构上已经走到了瓶颈：
1. **拓扑硬编码死板**：`HRU → Subbasin → Reach` 树状关系写死在流程里，无法直观表达跨子流域分水、灌溉回流或同级对象分流；
2. **子流域内 HRU 彼此孤立**：高地农田径流不能先流经河漫滩缓冲带，导致面源氮磷截留难以机制化刻画；
3. **农事与水库规则过于僵化**：只能靠固定日期或积温比例触发，现实中“水库看蓄水量防洪泄流”“看干旱度动态配水”“避雨施肥”极难实现；
4. **地下水空间失明**：每个 HRU 挂一个孤立一维线性水库，无地下水位水头、无网格连通、不能算河道与含水层双向动态交换；
5. **自然水网与人工水网混杂**：抽水泵站、水厂供水、多水源联合灌溉和跨流域调水逻辑硬塞在子流域脚本里；
6. **老式过程化 Fortran 工程负债沉重**：上千个小文本文件 + 巨型公共区数组（`modparm.f`），极其不利于多人协作、自动化优化及与现代 AI（PyTorch）耦合。

---

### 2.2 SWAT2012 vs SWAT+（v61.0+）十维度全景对照表

| 对比维度 | SWAT2012（基础版） | SWAT+（最新重构版 v61.0+） |
|---|---|---|
| **1. 核心计算哲学** | 自顶向下树状流水线（Subbasin 统管 HRU） | **对象网络图（Spatial Object Network）**：所有空间要素平权为节点，按有向边传递通量 |
| **2. 空间拓扑连接** | 固定写死在 `fig.fig` 命令中 | **显式连接表（`*.con`）**：支持一对多、多对一、分通量类型按任意比例路由 |
| **3. 坡面汇流路径** | HRU 各自独立直接入河，无缓冲过滤 | **景观单元（LSU）**：支持 `Upland → Floodplain → Channel` 多级坡面汇流与河岸反硝化 |
| **4. 管理与调度逻辑** | 日期表 / PHU 积温比例 | **决策表（Decision Tables, `*.dtl`）**：四象限规则引擎，支持动态改水库/灌溉/甚至动态拓扑 |
| **5. 工程调水与配水** | 散落在 `.mgt` 与 `.wus` 中，功能受限 | **独立水资源调配子系统（`water_allocation.wro`）**：管网、泵站、水厂、跨区供水与回用 |
| **6. 地下水模拟能力** | 孤立一维线性水库 | 支持 **全耦合二维分布式 `gwflow`** 模块：求解空间水头、河—地双向补排与 $\text{NO}_3^-$ 运移 |
| **7. 河道水力学与地貌** | 单一 `route` 骨架，下切与崩塌耦合较简 | **`chandeg`（退化/动态河道模块）**：细化洪泛区漫滩、岸坡崩塌与河床下切分离 |
| **8. 生态与植被群落** | 每个 HRU 单一作物轮作状态 | 支持 **多植物群落（Plant Communities）**：同一 HRU 内林草灌木混交竞争光水肥 |
| **9. 输入输出与工具链** | 数千个固定列宽小文件；ArcSWAT / SWAT-CUP | 统一空格分隔关系型表 + SQLite；全开源：**QGIS + QSWAT+ + SWAT+ Editor + SWAT+ Toolbox** |
| **10. 代码工程与 AI 兼容** | Fortran 77/90 固定格式、全局大数组 | 现代 Fortran 90/95/2008、`derived type`、**CMake 构建**；极易接外层优化与 **FTorch** 内嵌 AI |

---

### 2.3 当代 SWAT+ 整体结构的八大核心优化详讲

```text
   SWAT2012 刚性树状结构                 SWAT+ 对象网络 + 人类调水 + 分布式地下水架构
  ┌─────────────────────┐              ┌────────────────────────────────────────────┐
  │ HRU1  HRU2   HRU3   │              │  [高地 HRU] ──(*.con)──► [河漫滩 LSU]       │
  │  │     │      │     │              │                             │ (再入渗/反硝化)│
  │  ▼     ▼      ▼     │              │                             ▼              │
  │ [Subbasin 面积加权] │              │  [Recall 点源] ──► [Channel 河道] ◄──► [gwflow 2D地下水]
  │          │          │              │                        │   ▲               │
  │          ▼          │              │               (决策表 *.dtl) │ (水资源调配 WRO)│
  │      [Reach]        │              │                        ▼   │               │
  └─────────────────────┘              │                   [Reservoir 水库 / WTP水厂]│
                                       └────────────────────────────────────────────┘
```

#### 优化 1：空间对象网络（Spatial Object Network）与显式连接表（`*.con`）
- **结构变革**：SWAT+ 把流域中的所有空间元素全部抽象为平权的“空间对象（Object）”，统一在 `hyd_connect` 中建图：
  - `hru.con`（水文响应单元）、`rout_unit.con`（汇流单元）、`chandeg.con`（河道）、`reservoir.con`（水库）、`aquifer.con`（含水层）、`recall.con`（实测点源或边界入流）。
- **细粒度通量拆分（Hydrograph Splitting）**：每个对象算完一日状态后，输出包含多组分的水文通量包 `hd`；`*.con` 可以指定把 **`tot`（总出流）、`sur`（地表径流）、`lat`（侧向壤中流）、`til`（暗管排水）或 `aqu`（含水层补给）** 按不同比例分流送给多个下游对象！例如：某 HRU 的地表径流和壤中流送去河漫滩缓冲带，而它的深层渗漏送去指定含水层对象。

##### **地下水模块升级：从“独立小水缸”到分布式 `gwflow`**

- **SWAT2012 的痛点**：每个 HRU 下面各挂一个彼此隔离的 `.gw` 水箱，地块之间没有地下水横向流动，也算不出真实地下水位分布。
- **SWAT+ 的升级**：    
  1. **独立含水层对象（`aquifer.aqu`）**：多个 HRU 可以共享同一个浅层/深层含水层，并自由指定向哪段河道或哪个下游含水层排泄。
  2. **原生集成分布式地下水模块 `gwflow`**：直接把类似精简版 MODFLOW 的**二维有限差分网格**编译进 SWAT+，能够显式模拟：    
     - 区域地下水位水头空间分布与网格间达西侧向潜流；
     - 农田机井抽水引起的地下水位降落漏斗；
     - **河道—含水层双向补排**（枯水期地下水补河，洪水期河水倒灌补给地下水）。

#### ==优化 2：景观单元（LSU）与高地—河漫滩二级坡面汇流（Bieger et al., 2019）==
- ==**痛点解决**：在 SWAT2012 中，农田产出的高浓度 $\text{NO}_3^-$ 直接入河，无法体现河岸林草缓冲带的净化作用。==
- ==**SWAT+ 机制**：QSWAT+ 可将子流域按地形指数或距河距离自动划分为**高地景观单元（Upland LSU）**和**河漫滩景观单元（Floodplain LSU）**。高地 HRU 产出的水沙氮先汇入河漫滩 HRU 的表面，允许**再次入渗**进入湿润厌氧的河漫滩土壤并触发强反硝化脱氮与泥沙沉降，显著纠正流域出口氮负荷系统性高估。==

#### 优化 3：决策表引擎（Decision Tables, `*.dtl`）（Arnold et al., 2018）
- **结构设计**：彻底取代了写死日期和热量的操作逻辑，采用紧凑的**四象限逻辑矩阵**：
  1. **Conditions（条件行）**：读取任意对象状态（如水库水位/库容比、土壤有效水分亏缺、作物生长阶段、上游河道流量、日历月/日）；
  2. **Alternatives（备选列矩阵）**：用 `y`（满足）、`n`（不满足）、`-`（不关心）组合成不同情景触发条件；
  3. **Actions（动作行）**：条件命中后立即执行（如按比例泄洪、按亏缺量补灌、施用指定氮肥、甚至**动态修改分水阀门和连接权重**）。
- **意义**：真正把“水库防洪兴利调度规则”和“精准农业/治污管控规则”透明地参数化、矩阵化。

#### 优化 4：独立的人工水资源调配子系统（Water Allocation, `water_allocation.wro`）
- **结构变革**：自然界重力流由 `*.con` 负责，而人类通过水泵、管道、渠系驱动的“逆地形”调水则由独立的 **`water_allocation` 子系统**统筹。
- 它显式建立“**水源（`cha` 河道、`res` 水库、`aqu` 含水层、`osrc` 流域外调水）→ 输水工程（泵站/管道）→ 用水户（`hru` 农田灌溉、`wtp` 市政/工业水厂、`stor` 蓄水塔）**”的需水优先级与供水分配网络，完美解决人类强干扰流域中“河道被抽干、回归水跨区排放”的模拟失真。

#### 优化 5：物理分布式地下水与溶质运移模块（`gwflow`）（Bailey et al., 2020）
- **结构变革**：允许用二维规则网格有限差分法替换传统的集总浅层水库：
  - 显式求解每个地下水网格的水位水头 $h(x,y,t)$ 与跨子流域侧向地下水流；
  - 根据河道水位与含水层水头差计算**河道与地下水的双向动态补排**（涨水期河水补给地下水、枯水期地下水排泄补给河道）；
  - 耦合三维/准三维 $\text{NO}_3^-$ 溶质平流—弥散—反应运移，直接追踪地下水路径中的农业遗留氮（Legacy N）滞后，并与陆海连续体中的淡水海底地下水排泄（SGD）自然衔接。

#### 优化 6：河道地貌演化（`chandeg`）与多植物群落生态模块
- **河道模块 `chandeg`（`sd_channel_control`）**：分离了河床下切、河岸崩塌和洪泛区漫滩沉降过程，增强了极端暴雨期泥沙与颗粒态有机氮模拟的物理合理性。
- **多植物群落（Plant Communities）**：允许在同一个 HRU 中共存多个物种（如农林复合、林下草被），按高度和光能截获竞争太阳辐射与土壤氮水吸收，不再受限于“一个 HRU 只能长一种作物”。

#### ~~优化 7：关系型文本/SQLite 存储与全免费开源软件生态~~
~~SWAT+ 抛弃了依赖商业 ArcGIS 的老路，全面拥抱开源 GIS 与关系型数据规范（`TxtInOut` 中为结构清晰的空格分隔关系表，工程主库为标准 SQLite）：~~
```text
[DEM + 土地利用 + 土壤 + 气象]
        │
        ▼
  QGIS + QSWAT+          ──► 划分子流域、高地/河漫滩 LSU、HRU、河道与 *.con 对象连接，生成 SQLite 工程
        │
        ▼
  SWAT+ Editor           ──► 配置气象、土壤/作物库、点源(recall)、决策表(*.dtl)、调水(wro)，写出 TxtInOut 并运行
        │
        ▼
  SWAT+ Toolbox          ──► 全局敏感性分析（Sobol/Fourier）+ 自动率定（DDS/PSO/NSGA-II）+ 统计出图
```
~~重点检查的日尺度核心输出文件（位于 `TxtInOut/`）：~~
- ~~`channel_sd_day.txt`：各河段逐日出流（`flo_out`）、泥沙与各形态氮磷（`orgn_out`、`no3_out`、`nh3_out`、`no2_out`）；~~
- ~~`lsunit_wb_day.txt` / `lsunit_nb_day.txt`：高地与河漫滩 LSU 的水量与氮收支（用于诊断河岸带截留贡献）；~~
- ~~`hru_wb_day.txt` / `hru_nb_day.txt`：单个 HRU 的逐日水量平衡与氮平衡分量；~~
- ~~`basin_wb_day.txt` / `basin_nb_day.txt`：全流域水与氮质量收支汇总（用于校验全局守恒闭合性）。~~

#### ~~优化 8：现代 Fortran 工程化架构与原生优化/AI 友好性~~
- ~~源码采用 Fortran 90/95/2008 模块化与 `derived type` 结构体（如 `ob(:)`、`hru(:)`、`soil1(:)`、`hd(:)`），配合 **CMake** 跨平台构建与 GitHub 测试集（`Ames_sub1`）；~~
- ~~**对优化与 AI 耦合的天然优势**：~~
  1. ~~**外层无需改源码**：进化算法或强化学习只需改写 `*.con` 索引或 `*.dtl` 决策表数值，就能实现“BMP 空间布设优化”或“水库智能调度优化”；~~
  2. ~~**内层易于原位嵌入 AI**：模块化子程序（如 `hru_control.f90`、`nut_*`）接口清晰，可直接通过 **FTorch**（LibTorch）把训练好的 PyTorch 神经网络替换或修正局部经验子过程。~~



#### **模块级替换（Hybrid Process Replacement）**

- **做法**：只把 SWAT 中**经验性最强、误差最大的子过程**换成机器学习模块，其余物理框架保留。可选的模块有：    
  - **SCS-CN 产流** → 用 ML 预测 `CN` 的动态变化或直接预测 $Q_{\text{surf}}$；
  - **融雪度日因子**（`SMFMX`/`SMFMN`）→ 由辐射、温度动态学出；
  - **氮循环**里的反硝化、矿化速率 → 用 ML 根据土壤温湿度学习；
  - **河道氮滞留（QUAL2E）** → 用数据驱动的衰减系数。

#### **参数区域化 / 参数学习（Parameter Learning）**

- **痛点**：SWAT 参数通常按子流域人工分组率定，无资料流域没法率定。
- **做法**：用神经网络学一个映射：**流域属性（土壤、坡度、LULC、气候）→ SWAT 参数（`CN2`、`ALPHA_BF`、`GW_DELAY`、`ESCO` 等）**，在多个有资料流域上联合训练，再迁移到无资料流域。
- **背景**：思路来自水文领域的“可微参数学习”（dPL，Tsai、Shen 等人的工作），原本是在 HBV 等简单模型上做的，**用到 SWAT 上还很少**（SWAT 是 Fortran 写的、不可微，需要靠代理模型或可微化重写来绕开）。

FNO

**思路**：普通神经网络学“向量 → 向量”，神经算子学“**函数 → 函数**”，比如“降雨场 + 参数场 → 径流场”。傅里叶神经算子（FNO）本质就是**在频域里做可学习的全局卷积**。

**和 SWAT 的结合**：    

- 把子流域/HRU 栅格化，参数（`CN2`、`SOL_K`、坡度……）变成多通道“图像”，降雨是随时间变化的输入图像；
- FNO 学习“参数场 + 气象场 → 出口流量 / 空间氮负荷图”的映射，可以作为**分辨率无关的超快代理模型**——同一个模型在 1 km 和 250 m 网格上都能用，也就对应你说的“按精度分级”。

**NeRF 的思想**：用一个神经网络 $F(x, y, z) \to (\text{颜色}, \text{密度})$ 连续地表示整个 3D 场景，再通过沿光线积分“渲染”出图像。

**对应到流域**：用一个网络 $F(\text{经度}, \text{纬度}, \text{深度}) \to \theta$（土壤导水率、田间持水量、`CN2`……），**连续地表示整个流域的参数场**；再沿“水流路径”积分（坡面 → 河网），“渲染”出出口流量。

**好处**：    

1. 参数不再按 HRU 离散成一块块，而是平滑的连续场，可以任意精度查询（解决 HRU 划分的“块状”误差）；
2. 只有出口流量是观测值，网络通过**反向渲染**倒推出空间参数分布，这和 NeRF 用 2D 照片倒推 3D 场景是同一个数学问题。

进一步可以借鉴 **3D Gaussian Splatting**：用一堆可学习的“高斯团”表示参数场，重点区域自动分配更多高斯（自适应精度）。

---

### 2.4 模块二实战验收与必读文献（可点击 DOI）
- [ ] 完成 `QGIS + QSWAT+ + SWAT+ Editor + SWAT+ Toolbox` 本地安装
- [ ] 使用官方教学算例走通流域划分（尝试勾选 Landscape Units 生成高地/河漫滩）→ 生成 `TxtInOut` → 运行模型全流程
- [ ] 打开 `TxtInOut/` 检查 `hru.con`、`rout_unit.con` 与 `*.dtl` 文件结构，理解对象编号与通量分流逻辑
- [ ] 用 Python 解析 `channel_sd_day.txt` 与 `lsunit_nb_day.txt`，绘制出口日径流与 $\text{NO}_3^-$ 负荷过程线并对比高地/河漫滩氮收支差异
- [ ] 运行配套诊断脚本 [02_swatplus_输出解析与LSU氮收支诊断.py](配套Python脚本/02_swatplus_输出解析与LSU氮收支诊断.py)（`--demo` 或 `--txtinout <路径>`），并对照同目录 [swatplus_61_核心源码](swatplus_61_核心源码/) 中的 `command.f90` / `ru_control.f90`

| 编号 | 作者与年份 | 论文题目 / 资源名称 | 期刊 / 平台 | 阅读定位 | DOI / 官方链接 |
|---|---|---|---|---|---|
| **#8** | Bieger et al., 2017 | *Introduction to SWAT+, a Completely Restructured Version of the Soil and Water Assessment Tool* | JAWRA | **必精读**：SWAT+ 架构奠基论文 | [10.1111/1752-1688.12482](https://doi.org/10.1111/1752-1688.12482) |
| **#9** | Arnold et al., 2018 | *Use of Decision Tables to Simulate Management in SWAT* | Water | **必精读**：理解 `*.dtl` 规则表引擎 | [10.3390/w10060713](https://doi.org/10.3390/w10060713) |
| **#10** | Bieger et al., 2019 | *Representing the connectivity of upland areas to floodplains and streams in SWAT+* | JAWRA | 重点精读：LSU 高地—河漫滩连通与氮截留 | [10.1111/1752-1688.12744](https://doi.org/10.1111/1752-1688.12744) |
| **#11** | Bailey et al., 2020 | *A new physically-based spatially-distributed groundwater flow module for SWAT+* | Hydrology | 重点精读：`gwflow` 分布式地下水与河网交互 | [10.3390/hydrology7040075](https://doi.org/10.3390/hydrology7040075) |
| **#12** | Xiang et al., 2025 | *Nitrogen budget in a watershed-coastal ocean consortium near the Taiwan Strait: A model study in Han River watershed and its coastal water* | Ocean & Coastal Management | 华南流域—河口氮收支耦合案例（最贴近本项目） | [10.1016/j.ocecoaman.2025.107932](https://doi.org/10.1016/j.ocecoaman.2025.107932) |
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

### 3. 新旧版本源码主干调用树对照（含本文件夹已下载批注源码直达）

> 全部 30 个官方 Fortran 文件（17 个 SWAT2012 + 13 个 SWAT+ 61.0）均已下载至同目录并加注中文导读，完整目录见 [00_代码包导航.md](00_代码包导航.md)。

#### （1）经典 SWAT2012 调用树（点击文件名直接打开批注源码）
```text
main.f                    # 程序入口：读入 file.cio、初始化流域/子流域/HRU 全局公共数组
 └── simulate.f           # 主时间循环（年循环 → 日循环），驱动气象输入与路由指令
      ├── subbasin.f      # 陆面阶段：遍历子流域内所有 HRU
      │    ├── surq_daycn.f / surq_greenampt.f   # 地表径流（SCS-CN / Green-Ampt）
      │    ├── etpot.f / etact.f                 # 潜在与实际蒸散发
      │    ├── percmain.f / gwmod.f              # 土壤渗漏与壤中流、浅/深层地下水
      │    ├── ysed.f / plantmod.f               # MUSLE 坡面产沙与作物生长
      │    ├── nminrl.f / ndenit.f               # 氮矿化固持与反硝化
      │    ├── nitvol.f                          # 硝化与氨挥发
      │    └── nlch.f                            # 硝态氮淋溶与径流/侧向流迁移
      └── route.f         # 河道演进阶段
           ├── rtday.f / rtmusk.f                # 河道水量演进（变蓄量 / 马斯京根）
           └── watqual.f / watqual2.f            # QUAL2E 河道内氮磷/溶解氧水质转化
```
- **SWAT2012 源码直达**：[main.f](swat2012_核心源码/main.f) · [simulate.f](swat2012_核心源码/simulate.f) · [subbasin.f](swat2012_核心源码/subbasin.f) · [surq_daycn.f](swat2012_核心源码/surq_daycn.f) · [etpot.f](swat2012_核心源码/etpot.f) · [etact.f](swat2012_核心源码/etact.f) · [percmain.f](swat2012_核心源码/percmain.f) · [gwmod.f](swat2012_核心源码/gwmod.f) · [ysed.f](swat2012_核心源码/ysed.f) · [nminrl.f](swat2012_核心源码/nminrl.f) · [ndenit.f](swat2012_核心源码/ndenit.f) · [nitvol.f](swat2012_核心源码/nitvol.f) · [nlch.f](swat2012_核心源码/nlch.f) · [route.f](swat2012_核心源码/route.f) · [rtday.f](swat2012_核心源码/rtday.f) · [rtmusk.f](swat2012_核心源码/rtmusk.f) · [watqual.f](swat2012_核心源码/watqual.f)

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
           └── hyd_connect_out.f90                     # 对象连接网络诊断输出（pco%hydcon="y" 时写出）
```
- **SWAT+ 61.0 源码直达**：[main.f90](swatplus_61_核心源码/main.f90) · [time_control.f90](swatplus_61_核心源码/time_control.f90) · [command.f90](swatplus_61_核心源码/command.f90) · [hru_control.f90](swatplus_61_核心源码/hru_control.f90) · [ru_control.f90](swatplus_61_核心源码/ru_control.f90) · [sd_channel_control.f90](swatplus_61_核心源码/sd_channel_control.f90) · [res_control.f90](swatplus_61_核心源码/res_control.f90) · [aqu_1d_control.f90](swatplus_61_核心源码/aqu_1d_control.f90) · [hyd_connect_out.f90](swatplus_61_核心源码/hyd_connect_out.f90) · [nut_nminrl.f90](swatplus_61_核心源码/nut_nminrl.f90) · [nut_nitvol.f90](swatplus_61_核心源码/nut_nitvol.f90) · [nut_denit.f90](swatplus_61_核心源码/nut_denit.f90) · [nut_nlch.f90](swatplus_61_核心源码/nut_nlch.f90)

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
3. **水质稀疏采样与口径偏差（直接关联 SRTP 课题）**：如 [SRTP README](../../../README.md) 中已识别的“浓度峰与负荷峰错开、洪水加密采样与常规月测差异”，训练 AI 水质模型时**严禁对稀疏月测做线性插值当真值**；应使用 **掩码损失（Masked Loss）** 仅在真实采样日计算梯度，并同步核验流量加权负荷（$Q \times C$）。
4. **物理基线未对齐就硬套 AI**：若 SWAT 输入的施肥强度、耕地分布、点源位置本身存在量级错误，AI 只会强行拟合虚假相关性，丧失可解释性。

### 4. 模块四实战验收与必读文献（可点击 DOI）
- [ ] 运行并读懂配套原型脚本 [03_swat_ai_残差学习与代理率定原型.py](配套Python脚本/03_swat_ai_残差学习与代理率定原型.py)，对比未率定 SWAT、代理率定 SWAT 与残差混合模型在独立测试年的 KGE/NSE 差异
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
| - [ ] | **#12** | Xiang et al., 2025 | *Nitrogen budget in a watershed-coastal ocean consortium near the Taiwan Strait: A model study in Han River watershed and its coastal water* | Ocean & Coastal Management | 方法参考 | 广东韩江 SWAT 接入河口水动力—水质氮收支案例 | [10.1016/j.ocecoaman.2025.107932](https://doi.org/10.1016/j.ocecoaman.2025.107932) |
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
