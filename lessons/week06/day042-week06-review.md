# Day 042 · 第 6 周复盘：迁移、群体结构与近交

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 6 周 ｜ **发布日期** 2026-12-14 ｜ **建议用时** 约 90 分钟
> **本周讲次** Day 036 至 Day 041
> **精读文献** Novembre 等（2008）

## 1 本周知识结构

```mermaid
flowchart TD
  W5["第 5 周：遗传漂变与有效群体大小"] --> A["基因流：岛屿模型与迁移–漂变平衡<br/>Day 036"]
  A --> B["F 统计量<br/>Day 037"]
  A --> C["距离隔离、PCA 与祖先成分推断<br/>Day 038"]
  B --> C
  B --> D["近交与亲缘：IBD、亲缘系数与 ROH<br/>Day 039"]
  D --> E["近交衰退与杂种优势<br/>Day 040"]
  W4["第 4 周：确定性的选择模型"] --> E
  W4 --> F["迁移–选择平衡与局部适应<br/>Day 041"]
  A --> F
  E --> F
  C --> G["第 7 周：溯祖理论"]
  D --> G
```

本周把群体结构引入群体遗传学，内容可以分为三层。第一层是**群体之间**：基因流把各亚群体的频率拉向共同的平均值，漂变使它们分化，中性位点上的平衡由 $Nm$ 决定；F 统计量与 $d_{XY}$ 度量预先划分的亚群体之间的分化，距离隔离回归、主成分分析与混合模型则在连续分布或不预设群体的情况下描述结构。第二层是**个体之间与个体内部**：亲缘系数、近交系数与纯合片段度量同源相同，近交使隐性有害等位基因暴露而造成近交衰退，杂交则带来杂种优势。第三层是**基因流与选择**：分歧选择足够强时，局部适应可以抵挡基因流。贯穿全周的是同一个概念：这些度量都是相对于某个参照的同源相同概率，或溯祖时间之间的比较。第 7 周将系统地发展溯祖的视角；复习时可重读 Coop 讲义第 3 章（Coop, n.d.）。

---

## 2 核心结论

1. 在岛屿模型中，亚群体内的同源相同概率平衡于 $\hat F \approx 1/(1 + 4Nm)$：分化取决于有效迁移者数目 $Nm$，而不是迁移率本身；趋向平衡的速率约为 $2m + 1/2N$，大群体、低迁移的物种可能远未达到平衡（Wright 1931）。从溯祖的角度看，亚群体内的平均溯祖时间 $2Nn$ 与迁移率无关（Strobeck 1987），群体结构增加的变异全部表现为亚群体之间的差异。由 $F_{ST}$ 换算 $Nm$ 依赖许多很少满足的假设，$F_{ST}$ 更适合用于相对比较（Whitlock & McCauley 1999；Bohonak 1999）（Day 036）。
2. F 统计量把个体相对于总体的杂合子缺失分解为亚群体内的非随机交配与亚群体之间的分化（Wright 1951）。高多样性标记的 $G_{ST}$ 受 $1 - H_S$ 的上限约束，$G'_{ST}$ 与 $D$ 回答的是等位基因组成差异的问题（Hedrick 2005；Jost 2008；Whitlock 2011）。估计时要明确参照总体并校正抽样误差（Weir & Cockerham 1984；Bhatia et al. 2013）。$F_{ST}$ 是相对指标，亚群体内多样性降低时会升高（Charlesworth 1998；Cruickshank & Hahn 2014）；同一个数值可以来自迁移–漂变平衡，也可以来自完全的隔离（Day 037）。
3. 扩散距离有限时，分化随距离增加；在二维生境中，$F_{ST}/(1 - F_{ST})$ 近似随距离的对数线性增加，斜率约为 $1/(4\pi D\sigma^{2})$，因此只能估计 $D\sigma^{2}$（Wright 1943；Rousset 1997）。主成分分析不需要进化模型，能检测到约 $1/\sqrt{nm}$ 以上的分化（Patterson et al. 2006）；投影由样本之间的平均溯祖时间决定（McVean 2009），因而受取样影响，在距离隔离下呈现梯度与正弦波（Novembre & Stephens 2008）。STRUCTURE 与 ADMIXTURE 的祖先成分是模型的拟合，$K$ 是参数，同一张柱状图可以来自不同的历史（Pritchard et al. 2000；Lawson et al. 2018）；距离隔离较强时，聚类方法倾向于高估离散类群的数目（Bradburd et al. 2018）（Day 038）。
4. 同源相同只有相对于参照才有意义（Malécot 1948）。个体的近交系数等于双亲的亲缘系数，路径法由系谱计算 $F$（Wright 1922）。系谱只给出期望，实际的 IBD 比例因分离与重组而变化（Visscher et al. 2006）；基因组亲缘矩阵与纯合片段直接度量实际的亲缘与近交，标记足够密时比系谱更精确（Kardos et al. 2015；Kardos et al. 2018）。IBD 片段的平均长度约为 $100/(2g)$ cM，片段越长，共同祖先越近（Day 039）。
5. 近交使群体均值随 $F$ 线性下降，近交衰退需要方向性显性；对存活率而言，$\ln S$ 随 $F$ 线性下降，斜率为致死当量数 $B$（Morton et al. 1956）。主流观点认为，近交衰退主要来自许多部分隐性的有害突变，少数位点上的超显性可能也有贡献（Charlesworth & Willis 2009）。近交能清除强有害的隐性等位基因，却难以清除轻度有害的等位基因，小群体还会积累漂变负荷（Husband & Schemske 1996；Grossen et al. 2020）。杂种优势是近交衰退的另一面，F2 中减半；遗传拯救利用了这一点（Johnson et al. 2010）（Day 040）。
6. 分歧选择与基因流相互对抗。在单倍体的大陆–岛屿模型中，迁入等位基因的平衡频率为 $m/s$，$m \ge s$ 时本地等位基因被淹没；迁移负荷约为 $m$，与 $s$ 无关。中性位点的分化取决于 $Nm$，受分歧选择的位点则取决于 $m/s$，这是 $F_{ST}$ 离群位点扫描的依据。空间连续时形成渐变群，宽度与特征长度 $\sigma/\sqrt{s}$ 成正比（Haldane 1948；Slatkin 1973）。局部适应应以本地–外来判据检验（Kawecki & Ebert 2004）；植物中的局部适应不如通常认为的那样普遍，在小群体中尤其少见（Leimu & Fischer 2008）（Day 041）。
7. 本周的度量可以放在同一个框架中：$F_{ST}$、$F_{IS}$、亲缘系数、基因组亲缘矩阵与 $F_{\mathrm{ROH}}$ 都是相对于不同参照的同源相同概率，参照不同，数值就不同（Day 037、Day 039；练习 8）；同一组平均统计量可以对应不同的历史，区分它们需要溯祖时间的分布或片段长度（练习 2）。基因流既可能带回变异、实现遗传拯救，也可能淹没局部适应、造成远交衰退，取决于迁入等位基因在本地的效应以及 $m$ 与 $s$ 的相对大小（Day 036、Day 040、Day 041）。

---

## 3 公式与模型速查

**表 1** 本周的公式与模型

| 模型或公式 | 表达式 | 主要假设 | 出处 |
|---|---|---|---|
| 大陆–岛屿模型 | $p_t - p_c = (1 - m)^{t}(p_0 - p_c)$ | 单向迁移，无漂变与选择 | Day 036 |
| 岛屿频率的平稳分布 | Beta 分布，均值 $p_c$，方差 $p_c(1 - p_c)/(1 + 4Nm)$ | 扩散近似 | Day 036 |
| 岛屿模型的平衡 | $F_{ST} \approx 1/(1 + 4Nm)$；有突变时 $1/[1 + 4N(m + \mu)]$ | 无限岛屿，$m$ 与 $1/N$ 小 | Day 036 |
| 趋向平衡的速率 | 每代约 $2m + 1/2N$ | 同上 | Day 036 |
| 有限岛屿模型 | $E[T_W] = 2Nn$，$E[T_B] \approx 2Nn + (n - 1)/2m$；$F_{ST} \approx 1/(1 + 4Nm[n/(n - 1)]^{2})$ | $n$ 个亚群体，连续时间近似 | Day 036 |
| F 统计量的分解 | $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$ | 两个层次，各亚群体权重相等 | Day 037 |
| 频率方差之比 | $F_{ST} = \sigma_p^{2}/[\bar p(1 - \bar p)]$ | 两等位基因 | Day 037 |
| 基因分化系数 | $G_{ST} = (H_T - H_S)/H_T \le 1 - H_S$ | 以被抽样的亚群体为总体 | Day 037 |
| Jost 的 D | $D = [(H_T - H_S)/(1 - H_S)] \cdot k/(k - 1)$ | $k$ 个亚群体 | Day 037 |
| Weir–Cockerham 估计量 | $\hat\theta = a/(a + b + c)$ | 以共同祖先群体为参照 | Day 037 |
| 序列数据的分化 | $F_{ST} = 1 - \pi_W/\pi_B$，$\pi_B = d_{XY}$ | 两个群体，突变率低 | Day 037 |
| 邻域大小 | $N_b = 4\pi D\sigma^{2}$ | 二维连续分布 | Day 038 |
| 距离隔离回归 | $F_{ST}/(1 - F_{ST}) \approx A_0 + \ln r/(4\pi D\sigma^{2})$ | 二维，距离适中，迁移–漂变平衡 | Day 038 |
| 主成分的检测阈值 | $F_{ST} \approx 1/\sqrt{nm}$ | 两个大小相同的群体 | Day 038 |
| 混合模型 | $\pi_{il} = \sum_k q_{ik} f_{kl}$ | 各群体内 Hardy–Weinberg 平衡与连锁平衡 | Day 038 |
| 近交与亲缘 | $F_X = \varphi_{MP}$，$\varphi_{XX} = (1 + F_X)/2$，$\varphi = k_1/4 + k_2/2$ | 相对于参照群体 | Day 039 |
| 路径法 | $F_X = \sum (1/2)^{n}(1 + F_A)$ | 系谱奠基者之间无亲缘 | Day 039 |
| 全同胞交配 | $F_{t+1} = (1 + 2F_t + F_{t-1})/4$ | 连续全同胞交配 | Day 039 |
| IBD 片段长度 | 平均约 $100/(2g)$ cM | 共同祖先在 $g$ 代以前 | Day 039 |
| 近交衰退 | $M_F = M_0 - 2F\sum_i p_i q_i d_i$；$\ln S = -(A + BF)$ | 无上位；效应相乘 | Day 040 |
| 近交负荷 | $B \approx u(1 - 2h)/h$；$h = 0$ 时 $B \approx \sqrt{us}$ | 突变–选择平衡 | Day 040 |
| 杂种优势 | $H_{F_1} = dy^{2}$，$H_{F_2} = dy^{2}/2$ | 单位点，无上位 | Day 040 |
| 迁移–选择平衡 | 单倍体 $\hat q = m/s$；二倍体 $m/(hs)$，完全隐性 $\sqrt{m/s}$ | 大陆–岛屿模型，$m < s$ | Day 041 |
| 迁移负荷 | 单倍体 $L = m$ | 平衡时 | Day 041 |
| 渐变群 | $\ell = \sigma/\sqrt{s}$，$w = \sqrt{3}\,\ell$ | 单倍体或加性，选择方向在边界处突变 | Day 041 |

表 2 按回答的问题比较本周的群体结构分析方法。频率方差、空间格局、祖先成分与片段长度携带不同时间尺度的信息，结论应当相互印证（Day 038 第 4 节）。

**表 2** 群体结构分析方法比较

| 方法 | 回答的问题 | 主要假设与常见误读 | 出处 |
|---|---|---|---|
| $F_{ST}$（$\hat\theta$ 或基于成对差异的估计量） | 预先划分的亚群体之间，频率方差占多大比例 | 相对指标，受亚群体内多样性影响；同一数值可来自不同的历史；估计量与参照总体不同时不可直接比较 | Day 037 |
| 由 $F_{ST}$ 换算 $Nm$ | 长期平均的有效迁移者数目 | 依赖岛屿模型的全部假设与平衡；只宜作相对比较 | Day 036 |
| $G'_{ST}$ 与 Jost 的 $D$ | 等位基因组成的差异有多大 | 依赖突变率，是位点特异的，难以联系人口历史 | Day 037 |
| $d_{XY}$ | 两个群体之间的绝对分化 | 包含祖先群体的多态；需要序列数据 | Day 037 |
| 距离隔离回归 | 邻域大小，即 $D\sigma^{2}$ | 只给出乘积；只在一定的距离范围内成立；忽视距离隔离会使层次检验与选择扫描出现假阳性 | Day 038 |
| 主成分分析 | 样本之间的主要变异轴 | 不需要模型，但投影随取样而变；梯度与波纹可由距离隔离产生，不能单独证明迁徙事件 | Day 038 |
| STRUCTURE 与 ADMIXTURE | 个体的祖先成分 | 各群体内平衡、位点独立；$K$ 是参数；近亲与连锁会产生额外成分；柱状图不是历史 | Day 038 |
| conStruct | 连续与离散结构各占多少 | 每层内的亲缘随距离衰减 | Day 038 |
| 亲缘矩阵、IBD 片段与纯合片段 | 个体之间与个体内部的实际同源相同 | 取决于参照频率与长度阈值；短片段可能只是状态相同 | Day 039 |
| 相互移植实验与渐变群分析 | 分化是否由分歧选择维持 | 需要测定整个生活史的适合度；由宽度推算选择需要独立估计 $\sigma$ | Day 041 |

---

## 4 综合练习

1. **（计算）** 四个亚群体各取 100 个个体，某位点 $AA$、$Aa$、$aa$ 的计数依次为：亚群体 1 为 36、48、16；亚群体 2 为 49、42、9；亚群体 3 为 15、40、45；亚群体 4 为 10、30、60。(a) 求各亚群体的 $p_i$、观察杂合度与期望杂合度，以及 $H_I$、$H_S$、$H_T$、$F_{IS}$、$F_{ST}$ 与 $F_{IT}$，并验证三者之间的关系。(b) $F_{IS} > 0$ 可能有哪些原因？如何区分？(c) 用代码求 Weir–Cockerham 估计量 $\hat\theta$。分别把这 4 个亚群体看作物种的全部（有限岛屿模型）与众多亚群体中的 4 个（无限岛屿模型），估计 $Nm$，并与直接把 $F_{ST}$ 代入 $1/(1 + 4Nm)$ 的结果比较。(d) 列出至少三个使这些 $Nm$ 估计不可靠的原因。
2. **（推导与计算）** 两个亚群体的序列数据给出 $\pi_W = 4 \times 10^{-5}$ 与 $F_{ST} = 1 - \pi_W/\pi_B = 0.2$，设每代每个位点的突变率 $\mu = 10^{-8}$。(a) 每个亚群体有 $N$ 个二倍体个体，每条谱系以速率 $m$ 迁到另一个亚群体，同一亚群体中的两条谱系以速率 $1/(2N)$ 合并。用首步分析证明 $E[T_W] = 4N$，$E[T_B] = 4N + 1/(2m)$。(b) 情景甲为 (a) 的迁移–漂变平衡；情景乙为两个大小均为 $N'$ 的群体在 $t$ 代以前由一个大小同为 $N'$ 的祖先群体分开，此后没有基因流。分别由 $\pi_W$ 与 $\pi_B$ 求两种情景的参数。(c) 按 Day 036 第 4 节以全物种为参照的定义，情景甲的 $F_{ST}$ 是多少？(d) 用代码计算：在情景甲中，分别来自两个亚群体的两条谱系在最近 50 代内合并的概率是多少？在情景乙中呢？结合 Day 039 的片段长度公式，说明什么数据可以区分两种情景。
3. **（计算与模拟）** 把 Day 038 练习 2 的二维踏脚石模型放到有边界的 $8 \times 5$ 格子上：每个亚群体有 $N = 100$ 个二倍体个体，每条谱系以速率 $m/4$ 迁到每个相邻的亚群体（越出边界的迁移不发生），$m = 0.05$；同一亚群体中的两条谱系以速率 $1/(2N)$ 合并。(a) 以两条谱系所在亚群体的无序对为状态，列出平均溯祖时间 $T_{ij}$ 满足的线性方程组并求解。各亚群体内的 $T_{ii}$ 相差多少？它们的平均值是多少？(b) 每个亚群体取一个单倍体样本，基因型记为 0 或 1。不对位点做标准化时，两个样本不同的位点数等于二者基因型向量之差的平方长度，其期望与 $T_{ij}$ 成正比；因此，期望的主成分投影可以由 $B = -\tfrac{1}{2}JDJ$ 的特征向量求出，其中 $D$ 的元素为样本两两之间的 $T_{ij}$（对角线为 0），$J$ 为中心化矩阵（McVean 2009）。求前三个主成分，并与格子的坐标比较。(c) 把格子改为 $12 \times 3$，前两个主成分的散点图是什么形状？与格子的 $y$ 坐标相关的主成分排在第几？(d) 回到 $8 \times 5$ 的格子，若 $x = 0$ 一列的 5 个亚群体各取 30 个样本，其余各取 1 个，主成分会怎样变化？(e) 这些结果对解读 Novembre 等（2008）的图 1 有什么启示？
4. **（计算）** 个体 X 的双亲是半同胞，二者共同的亲本 Z 本身由全同胞交配所生（$F_Z = 1/4$），系谱中没有其他共同祖先。(a) 用路径法求 $F_X$。(b) X 的两个拷贝经由 Z 同源相同时，二者之间相隔几次减数分裂？相应的 IBD 片段平均约长多少？分两种情形讨论。(c) 设幼体存活率满足 $\ln S = -(A + BF)$，$B = 2$（假设值）。X 相对于非近交个体的存活率之比是多少？全同胞交配与堂（表）兄妹婚配所生的个体呢？(d) 对 X 做全基因组测序，以 5 cM 为阈值得到 $F_{\mathrm{ROH}} = 0.21$。它为什么可能高于 (a) 的结果？预测 X 的存活时应当用哪一个数值？
5. **（计算与论述）** 一个孤立的小群体（$N = 50$）在 10 个不连锁的位点上各固定了一个隐性有害等位基因，每个使纯合子的适合度降低 $s = 0.05$，各位点的效应相乘；一个大型来源群体在这些位点上不携带有害等位基因。(a) 以不携带有害等位基因的个体为 1，求本地个体、F1、F2 以及 F1 与本地个体回交所生后代的期望适合度。(b) 为什么在本地群体内部几乎测不到这些位点造成的近交衰退，杂交时却有很大的杂种优势？(c) 来源群体适应于不同的环境：在另一个位点上，迁入的等位基因在本地的选择劣势为 $s = 0.1$（按单倍体近似）。若每代迁入 1 个个体（$m = 0.02$），迁入等位基因的平衡频率与迁移负荷各是多少？每代迁入 5 个个体呢？(d) 综合 (a)–(c) 与每代一个迁移者规则（Day 036），讨论引入个体的数目与来源应当如何选择。
6. **（计算）** 某种植物在二维生境中连续分布，有效密度为每平方千米 40 株。中性位点上成对取样点的 $F_{ST}/(1 - F_{ST})$ 对距离（km）的对数做回归，斜率为 0.02。某花色位点沿一条土壤边界形成渐变群，宽度（最大斜率的倒数）为 2 km。(a) 估计邻域大小、$D\sigma^{2}$ 与 $\sigma$。(b) 按 Day 041 的模型（单倍体或加性选择，选择方向在边界处突变）估计 $s$ 与特征长度 $\ell$。(c) 若这一位点是中性的，两种花色在 $t$ 代以前于边界处接触，此后只有扩散，渐变群的宽度约为 $\sigma\sqrt{2\pi t}$。多少代以后宽度就会超过 2 km？这说明了什么？(d) 若每平方千米 40 株是普查密度，真实的有效密度只有一半，(a)–(c) 的结论如何变化？还有哪些因素会影响由宽度推算的 $s$？
7. **（研究设计）** 某种两栖动物分布在约 300 km × 200 km 的区域内，你获得了 40 个地点、每个地点 8 个个体、约 5 万个 SNP 的数据。(a) 参考表 2 设计分析群体结构的流程，说明每一步回答什么问题、依赖什么假设。(b) 样本中有若干全同胞，应当怎样处理？不处理会对主成分分析与 ADMIXTURE 有什么影响？(c) ADMIXTURE 在 $K = 3$ 时给出三个在地理上分开的类群，交界处的个体显示为"混合"。至少列出两种可能的历史，以及区分它们的证据。(d) 管理部门要求划定保护单元，你会如何报告结果的不确定性？
8. **（概念与计算）** (a) $F_{IS}$、$F_{ST}$、亲缘系数、基因组亲缘矩阵的对角元素减 1 与 $F_{\mathrm{ROH}}$ 各以什么为参照？哪些可以取负值？负值是什么意思？(b) 某个体的双亲是堂（表）兄妹，相对于系谱奠基者 $F = 1/16$；它所在的群体相对于参照群体 R 的 $F_{ST} = 0.05$。若以 R 的等位基因频率为参照，这一个体近交系数的期望约为多少？(c) 对这一个体分别以 1 cM 与 10 cM 为阈值计算 $F_{\mathrm{ROH}}$，哪一个更接近 1/16？为什么？
9. **（论述）** 基因流对一个群体是助力还是阻力？(a) 结合 Day 036、Day 040 与 Day 041，说明在什么条件下增加基因流有利于一个小而孤立的群体，在什么条件下有害。(b) 为什么每代一个迁移者在中性位点上足以防止亚群体之间固定不同的等位基因，却不足以防止稀有等位基因在亚群体中频繁缺失，同时又可能足以淹没较弱的局部适应？(c) 如何用本周的方法评估管理措施的效果？

<details>
<summary>答案要点</summary>

1. (a) $p_i$ 依次为 0.6、0.7、0.35、0.25；观察杂合度为 0.48、0.42、0.40、0.30，期望杂合度为 0.48、0.42、0.455、0.375。$H_I = 0.400$，$H_S = 0.4325$，$\bar p = 0.475$，$H_T \approx 0.499$；$F_{IS} \approx 0.075$，$F_{ST} \approx 0.133$，$F_{IT} \approx 0.198$，$(1 - 0.075)(1 - 0.133) \approx 0.802 = 1 - F_{IT}$；频率方差之比也是 0.133（代码验算）。(b) 杂合子缺失只出现在亚群体 3 与 4。可能的原因有：亚群体内的近亲交配或自交（Day 039）；取样单位内部还有未识别的结构，即亚群体内的 Wahlund 效应（Day 037）；个别位点的分型问题。近交作用于全基因组，并在个体中留下长的纯合片段；Wahlund 效应伴随不连锁位点之间的连锁不平衡（Day 024），按更细的单位分析后减弱；分型问题只影响少数位点。(c) $\hat\theta \approx 0.165$（代码验算），高于 0.133，原因与 Day 037 第 3.2 节相同：$\hat\theta$ 以共同祖先群体为参照。若 4 个亚群体就是全部，以它们为总体的 $F_{ST}$ 对应有限岛屿模型，$Nm \approx (1/0.133 - 1)/[4(4/3)^{2}] \approx 0.92$；若它们只是众多亚群体中的 4 个，把 $\hat\theta$ 代入无限岛屿公式得 $Nm \approx 1.26$；直接把 0.133 代入无限岛屿公式则得 1.63（代码验算）。模型与参照不同，估计相差近一倍。(d) 偏离迁移–漂变平衡（近期破碎化或奠基事件）；亚群体大小与迁移率不等，或存在距离隔离；突变与选择；$F_{ST}$ 较小时误差被非线性放大；单个位点的抽样方差很大（Whitlock & McCauley 1999；Day 036 第 5 节）。
2. (a) 两条谱系在不同亚群体时各以速率 $m$ 迁移，进入同一亚群体的总速率为 $2m$，故 $E[T_B] = 1/(2m) + E[T_W]$。在同一亚群体时，以速率 $1/(2N)$ 合并、以速率 $2m$ 分开，故 $E[T_W] = 1/(1/2N + 2m) + [2m/(1/2N + 2m)]\,E[T_B]$。联立得 $E[T_W] = 4N$，$E[T_B] = 4N + 1/(2m)$，即 Day 036 第 4 节的公式在 $n = 2$ 时的形式。(b) $\pi_B = \pi_W/(1 - F_{ST}) = 5 \times 10^{-5}$，故 $E[T_W] = \pi_W/2\mu = 2000$，$E[T_B] = 2500$。情景甲：$N = 500$，$1/(2m) = 500$，$m = 0.001$，$Nm = 0.5$。情景乙：$E[T_W] = 2N' = 2000$，$N' = 1000$；$E[T_B] = t + 2N'$，$t = 500$ 代（代码验算）。两种历史给出完全相同的 $\pi_W$、$\pi_B$ 与 $F_{ST}$（Day 037 第 4 节）。(c) $\bar T = (2000 + 2500)/2 = 2250$，$F_{ST} = (\bar T - E[T_W])/\bar T \approx 0.111$，即有限岛屿公式的 $1/(1 + 4Nm \cdot 2^{2}) = 1/9$。同一组参数在两种定义下相差近一倍，报告 $F_{ST}$ 时必须注明定义（Day 037）。(d) 情景甲中约为 0.0023（连续时间马尔可夫链的计算；离散世代的模拟给出 0.0024），最近 500 代内约为 0.12；情景乙中二者都恰为 0，因为分开之后两个群体的谱系不可能合并（代码验算）。最近 50 代内合并的谱系共享平均约 1 cM 或更长的 IBD 片段，500 代以前的合并只留下平均约 0.1 cM 的片段（Day 039）。因此，不同群体的个体之间是否共享长 IBD 片段、成对溯祖时间的分布（第 7 周），可以区分持续的基因流与古老的分离；只看平均值的统计量则不能。
3. (a) 共有 $40 \times 41/2 = 820$ 个状态。对状态 $(i, j)$，$T_{ij}$ 乘以离开该状态的总速率（每条谱系的每个存在的相邻亚群体贡献 $m/4$，$i = j$ 时再加上 $1/(2N)$），等于 1 加上各迁移去向的 $T$ 乘以 $m/4$ 之和。$T_{ii}$ 从角上的约 7400 到中部的约 8370 不等，平均值恰为 $2N \times 40 = 8000$（代码验算），与 Day 036 第 4 节的结论相呼应：在有边界的格子上，亚群体内的溯祖时间与迁移率无关这一结论只对各亚群体的平均成立。(b) PC1 与 $\cos[\pi(x + 0.5)/8]$ 的相关系数约为 0.999，与 $x$ 坐标约为 0.99；PC2 与 $y$ 方向上对应的余弦约为 0.99，与 $y$ 坐标约为 0.985；用 PC1 与 PC2 线性预测 $x$ 与 $y$ 的 $R^{2}$ 分别为 0.98 与 0.97，前两个主成分的散点图再现了格子的"地图"。PC3 是 $x$ 方向频率加倍的余弦波（相关约 0.99）。改为 $N = 20$、$m = 0.2$，结果几乎不变（代码验算）。模型中没有任何迁徙或扩张事件，地图状的格局完全来自距离隔离（Novembre & Stephens 2008；McVean 2009）。(c) PC1 仍是 $x$ 方向的梯度（与 $\cos[\pi(x + 0.5)/12]$ 的相关约为 1.00），PC2 却是 $x$ 方向频率加倍的波（相关约 0.995），散点图呈马蹄形；PC3 是频率三倍的波，与 $y$ 坐标相关的主成分到 PC4 才出现（相关约 0.82），用 PC1 与 PC2 预测 $y$ 的 $R^{2}$ 为 0（代码验算）。主成分的次序由空间波的波长决定，沿长轴的高频波可以排在短轴方向的第一个波之前。(d) PC1 变为这一列 5 个亚群体之间沿 $y$ 方向的差异（各亚群体平均得分与 $y$ 的相关约为 0.67），东西方向的梯度退居 PC2（与 $x$ 的相关约为 0.98）；若这一列每个亚群体只取 10 个样本，PC1 仍是东西梯度，但 PC2 主要描述这一列内部的差异（代码验算）。取样多的区域会主导前几个主成分（Day 038 第 2.3 节）。(e) 图 1 与欧洲地图相似，说明欧洲人群的遗传结构接近二维的距离隔离，并不需要特定的迁徙事件来解释；前两个主成分之所以对应两个地理方向，还有赖于分布区的形状与较均衡的取样。主成分的方向、次序乃至是否像地图，都取决于取样设计与分布区的形状，解读时应同时检查取样的分布。
4. (a) 路径 $P_1 \to Z \to P_2$ 上有 3 个个体，$F_X = (1/2)^{3}(1 + 1/4) = 5/32 \approx 0.156$。(b) 若 X 的两个拷贝来自 Z 的同一个拷贝（贡献 $1/8$），从 Z 经双亲到 X 共 4 次减数分裂，片段平均约 $100/4 = 25$ cM；若来自 Z 的两个不同拷贝，而这两个拷贝经 Z 的双亲同源相同（贡献 $1/32$），共 6 次减数分裂，平均约 17 cM（Day 039 第 3.2 节）。(c) 存活率之比为 $e^{-BF}$：X 约为 0.73，全同胞交配所生（$F = 1/4$）约为 0.61，堂（表）兄妹婚配所生（$F = 1/16$）约为 0.88（代码验算）。(d) 系谱只给出期望，实际的 IBD 比例因分离与重组而变化（Visscher et al. 2006）；系谱奠基者之间可能有亲缘关系，更早的共同祖先也会留下纯合片段（Ceballos et al. 2018）；阈值与标记密度也会影响 $F_{\mathrm{ROH}}$。实际近交更能反映个体的状况（Kardos et al. 2015），按 0.21 计算，存活率之比约为 0.66（代码验算）；但若 $B$ 是用系谱 $F$ 估计的，改用基因组度量时参照不同，$B$ 也应在同一参照下重新估计。
5. (a) 本地个体为 $0.95^{10} \approx 0.599$；F1 在 10 个位点上都是杂合子，有害等位基因全被掩盖，适合度为 1，约为本地个体的 1.67 倍；F2 在每个位点上有 1/4 的概率为纯合子，期望为 $(1 - 0.05/4)^{10} \approx 0.882$；回交后代在每个位点上有 1/2 的概率为纯合子，期望为 $(1 - 0.05/2)^{10} \approx 0.776$（代码验算）。(b) 这些等位基因已经固定，所有本地个体都是纯合子，近交不再改变这些位点的基因型频率；它们构成漂变负荷，而不是群体内的近交衰退（Day 040 第 3.2 节）。杂交时它们被来源群体的等位基因掩盖，表现为杂种优势，F2 与回交后代中有一部分优势随分离而丧失（Day 040 第 4.1 节）。(c) $m = 1/50 = 0.02 < s$，迁入等位基因的平衡频率为 $m/s = 0.2$，迁移负荷约为 $m = 0.02$；每代迁入 5 个个体时 $m = 0.1 = s$，本地等位基因被淹没，负荷为 $s = 0.1$（Day 041）。(d) 少量而持续的引入可以缓解近交与漂变负荷，同时把迁移负荷控制在 $m$ 的量级；Mills 与 Allendorf（1996）建议以每代 1–10 个迁移者作为一般的经验法则，引入的数目还应使 $m$ 明显小于本地分歧选择的强度。来源群体应尽量来自相似的环境，以降低远交衰退与淹没的风险；佛罗里达美洲狮的遗传拯救只引入了 8 只雌性（Johnson et al. 2010）。引入后可用纯合片段与亲缘监测近交（Day 039），用共同园或相互移植实验检查局部适应是否受损（Day 041）。
6. (a) 斜率等于 $1/(4\pi D\sigma^{2})$，故邻域大小 $N_b = 1/0.02 = 50$，$D\sigma^{2} = 50/(4\pi) \approx 3.98$，$\sigma^{2} \approx 0.0995$ km²，$\sigma \approx 0.32$ km（Day 038）。(b) 由 $w = \sqrt{3}\,\sigma/\sqrt{s}$ 得 $s = 3\sigma^{2}/w^{2} \approx 0.075$，$\ell = w/\sqrt{3} \approx 1.15$ km（代码验算）。(c) 由 $\sigma\sqrt{2\pi t} = 2$ 得 $t \approx 6.4$ 代。除非两种花色在几代以前才刚接触，扩散早已把中性的渐变群拉宽；2 km 的宽度需要选择或阻碍基因流的屏障来维持。宽度公式来自 Day 041 的扩散方程在 $s = 0$ 时的解：初始的阶跃按方差 $\sigma^{2}t$ 扩散，最大斜率为 $1/(\sigma\sqrt{2\pi t})$。(d) $\sigma^{2}$ 加倍为约 0.199 km²（$\sigma \approx 0.45$ km），$s$ 也加倍为约 0.15，中性渐变群只需约 3.2 代就会超过 2 km（代码验算）。用普查密度代替有效密度会低估 $\sigma$ 与 $s$（Day 031、Day 038）。此外，存在显性、选择在一段距离内逐渐变化、渐变群由杂种劣势维持（张力带，Day 083）或尚未达到平衡，都会改变宽度与 $s$ 之间的关系（Day 041）。
7. (a) 一个合理的流程是：质量控制之后，用亲缘矩阵或 IBD 片段识别近亲（Day 039），并按连锁不平衡筛选位点（Day 038 第 3.1 节）；检验遗传距离是否随地理距离增加，并估计 $D\sigma^{2}$（Rousset 1997；Meirmans 2012）；做主成分分析，并检查取样是否均衡（McVean 2009）；在多个 $K$ 下运行 ADMIXTURE，与考虑空间的模型比较（Bradburd et al. 2018），并检查模型的残差（Lawson et al. 2018）；用 $\hat\theta$ 或基于成对差异的估计量描述成对的分化并给出置信区间，不把它换算为 $Nm$（Day 036–037）；用 $F_{\mathrm{ROH}}$ 比较各地点的近交程度（Day 039）；若要寻找受选择的位点，应在考虑距离隔离的零模型下比较各位点的分化（Day 041）。(b) 每个家系只保留一个个体，或在分析中明确考虑亲缘；否则主成分与混合成分可能描述的是家系而不是群体结构（Liu et al. 2020）。(c) 第一种可能是连续的距离隔离：聚类方法把梯度切成了三段，"混合"个体只是位于梯度的中部。第二种是确实存在三个分化的类群，在交界处发生了次级接触与混合。第三种是交界处存在阻碍基因流的地理屏障。可以比较类群内与类群间遗传距离随地理距离的变化，用 conStruct 比较连续与离散的模型，检查交界处个体的祖先片段长度（近期混合会留下长片段，Day 024、Day 039），并沿穿越交界的样带加密取样（Day 038 第 4 节）。(d) 把类群的数目与边界作为需要检验的假说报告：说明取样的空白区域，列出不同方法与不同 $K$ 下的结果是否一致，并区分有证据支持的分化与可能由方法造成的类群（Frantz et al. 2009）。
8. (a) $F_{IS}$ 以所在亚群体的 Hardy–Weinberg 期望为参照，负值表示杂合子过多。$F_{ST}$ 以总体或共同祖先群体为参照；作为方差之比的参数不为负，但估计量 $\hat\theta$ 可以为负，表示观察到的差异小于抽样误差的期望（Day 037）。亲缘系数以系谱奠基者或参照群体为参照；以样本自身频率计算的亲缘矩阵中，亲缘低于样本平均水平的个体对为负值。对角元素减 1 以参照频率下的 Hardy–Weinberg 期望为参照，杂合度高于期望的个体（例如两个分化群体的杂交后代）为负值。$F_{\mathrm{ROH}}$ 是长度的比例，不会为负，其参照由长度阈值隐含地设定（Day 039）。(b) 仿照 $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$，$1 - F \approx (1 - 1/16)(1 - 0.05)$，$F \approx 0.109$（代码验算）。(c) 共同祖先在 3 代以前，片段平均约 17 cM（Day 039）。按指数分布近似，长于 10 cM 的片段约占这部分 IBD 总长度的 88%，长于 1 cM 的几乎占全部（代码验算）；但 1 cM 的阈值还会计入大量来自更久远祖先的短片段，其参照更接近 R。因此，以 10 cM 为阈值的 $F_{\mathrm{ROH}}$（约 0.055 加上少量背景）更接近系谱的 1/16，以 1 cM 为阈值的结果则可能明显高于 1/16（Ceballos et al. 2018）。
9. (a) 有利的条件：群体小而孤立，近交衰退或漂变负荷严重；迁入者来自环境相似的群体，带来的等位基因在本地是中性或有利的（Day 040 第 5 节）。有害的条件：本地群体存在局部适应而选择弱于迁移，$m \ge s$ 时本地等位基因被淹没（Day 041）；来源群体分化很大，杂交后代出现远交衰退（Day 040）；大量引入还会淹没本地群体的遗传特征。(b) $Nm = 1$ 时中性位点的平衡 $F_{ST}$ 约为 0.2，频率为 0.5 的等位基因在岛屿上呈单峰分布，很少丢失；但频率为 $p_c$ 的等位基因只有在 $4Nm\,p_c > 1$ 时才不会频繁缺失，$p_c = 0.1$ 时需要 $Nm > 2.5$（Day 036 第 2.2 节）。对选择而言，关键是 $m$ 与 $s$ 之比而不是 $Nm$：$N = 50$ 时，每代一个迁移者意味着 $m = 0.02$，足以淹没 $s < 0.02$ 的局部适应（Day 041）。此外，若 $N_e/N$ 约为 0.1，一个按普查计数的迁入者只相当于约 0.1 个有效迁移者（Day 036 第 5 节）。(c) 用 $F_{\mathrm{ROH}}$ 与杂合度监测近交（Day 039）；用成对的 $F_{ST}$ 与主成分分析监测分化，并注意 $F_{ST}$ 趋向新的平衡需要约 $1/(2m + 1/2N)$ 代（Day 036）；用祖先成分与片段长度追踪迁入者后代的贡献（Day 038）；用存活与繁殖等适合度组分，以及共同园或相互移植实验，检查遗传拯救的效果与局部适应是否受损（Day 040、Day 041）。

</details>

---

## 5 文献精读：Novembre 等（2008）

**出处与背景.** 本文发表于 *Nature* 第 456 卷。Menozzi 等（1978）把群体频率的主成分插值为合成地图，把欧洲的梯度解释为农业随人群扩散而传播的证据。与本文同年发表的 Novembre 与 Stephens（2008）指出，遗传相似性随距离衰减时，主成分会呈现正弦波形，这类梯度不能单独作为特定迁徙事件的证据。Patterson 等（2006）则说明，基因组规模的数据能检测极弱的分化（Day 038）。

**研究问题.** 在平均分化很低的欧洲人群中，个体的基因组变异与其地理来源在多大程度上对应？能否由基因型推断个体的来源，精度如何？

**方法.** 样本来自 POPRES 项目中的 3,192 名欧洲人，每人在 50 多万个位点上分型。作者设定了严格的筛选标准，例如排除祖父母来源与本人所报来源国不一致的个体，按来源国标记个体；图 1 的主成分分析使用了其中 1,387 人。作者把个体投影到前两个主成分构成的平面上，与地理位置比较；再用多元回归方法预测个体的地理位置，统计预测位置与报告来源之间的距离（Novembre et al. 2008）。

**主要结果.**
- 尽管欧洲人之间平均的遗传分化很低，遗传距离与地理距离之间却有密切的对应：前两个主成分构成的平面与欧洲地图惊人地相似，伊比利亚半岛、意大利半岛与东南欧等地理特征都可以辨认（Novembre et al. 2008）。
- 结构在较小的尺度上也能检测到：瑞士讲法语、德语与意大利语的群体之间存在可区分的结构（Novembre et al. 2008）。
- 在样本数多于 6 人的群体中，50% 的个体被定位在所报来源 310 km 以内，90% 在 700 km 以内；计入所有群体时，两个数字分别为 540 km 与 840 km（Novembre et al. 2008）。
- 作者指出两点含义：疾病关联研究若不考虑这种结构，可能出现假关联；基于基因组的祖先推断能以出人意料的精度确定个体的来源，常常在几百公里以内（Novembre et al. 2008）。

**评价.**
- *贡献*：第一，它直观地显示，单个位点上很弱的分化在大量位点上累积，足以把个体定位到几百公里以内，这是 Day 037 第 5 节"单位点的分化不等于多位点的可区分性"的大规模例证；按 Patterson 等（2006）的阈值，1,387 个个体在 10 万个位点上可检测的分化约为 $10^{-4}$（位点数只是示意）。第二，格局与二维距离隔离的预期一致：在没有任何迁徙事件的踏脚石模型中，前两个主成分同样再现取样地点的"地图"（练习 3）。第三，它为关联研究中的分层校正（Price et al. 2006）与个体的祖先推断提供了直观的依据。
- *局限*：第一，个体按自报来源与祖父母信息标记，一些国家只有很少的样本，图上的部分例外被作者归因于样本量小、来源标记有误或近期迁移（Novembre et al. 2008）。第二，主成分概括的是样本的谱系结构，其方向与次序取决于取样与分布区的形状（McVean 2009；练习 3）；地图状的格局既可以来自长期的局部基因流，也可以有古代扩张的贡献，单凭这一分析无法区分（Novembre & Stephens 2008；练习 2）。第三，分析只利用各位点的频率，不利用位点在染色体上的排列（单倍型）。
- *后续*：Leslie 等（2015）对 People of the British Isles 项目中 2,039 名英国农村居民使用基于单倍型的 fineSTRUCTURE 方法，在不参考地理位置的情况下聚类，得到的类群与地理高度对应；他们与欧洲大陆的 6,209 个样本比较，估计盎格鲁–撒克逊人的迁入对英格兰东南部的遗传贡献不到一半。

**讨论题.**
1. 欧洲人之间平均的 $F_{ST}$ 很低，为什么仍能把个体定位到几百公里以内？这与 Lewontin（1972）和 Edwards（2003）的争论有什么关系？
2. 若样本集中在西欧，东欧只有少数个体，主成分图会怎样变化？结合练习 3 (d) 说明。
3. 本文的格局能否区分新石器时代的人群扩张与长期的局部基因流？还需要什么数据？
4. 一项全基因组关联研究的病例主要来自北欧，对照主要来自南欧。会出现什么问题？应当如何处理（Price et al. 2006）？

---

## 6 自测清单

- [ ] 我能推导岛屿模型的平衡 $F$，解释分化为什么取决于 $Nm$，并说明由 $F_{ST}$ 换算 $Nm$ 的局限。
- [ ] 我能由基因型计数计算 $F_{IS}$、$F_{ST}$ 与 $F_{IT}$，区分 $G_{ST}$、$\hat\theta$、$D$ 与 $d_{XY}$ 的含义，并指出 $F_{ST}$ 的解释陷阱。
- [ ] 我能用溯祖时间表述亚群体内与亚群体间的多样性，并说明同一个 $F_{ST}$ 为什么可以来自不同的历史。
- [ ] 我能说明距离隔离回归、主成分分析与混合模型各回答什么问题、依赖什么假设，以及取样如何影响结果。
- [ ] 我能用路径法计算近交系数，区分系谱期望与实际 IBD，并由片段长度推断共同祖先的年代。
- [ ] 我能推导近交衰退与杂种优势的单位点公式，并解释清除、漂变负荷与遗传拯救。
- [ ] 我能计算迁移–选择平衡与迁移负荷，由扩散参数与渐变群宽度估计选择强度，并设计检验局部适应的实验。
- [ ] 我能读懂 Novembre 等（2008）的主成分图，并说明它能支持与不能支持哪些结论。

---

## 参考文献

- Bhatia, G., Patterson, N., Sankararaman, S., & Price, A. L. (2013). Estimating and interpreting *F*<sub>ST</sub>: The impact of rare variants. *Genome Research, 23*(9), 1514–1521. https://doi.org/10.1101/gr.154831.113 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3759727/)］
- Bohonak, A. J. (1999). Dispersal, gene flow, and population structure. *The Quarterly Review of Biology, 74*(1), 21–45. https://doi.org/10.1086/392950
- Bradburd, G. S., Coop, G. M., & Ralph, P. L. (2018). Inferring continuous and discrete population genetic structure across space. *Genetics, 210*(1), 33–52. https://doi.org/10.1534/genetics.118.301333 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6116973)］
- Ceballos, F. C., Joshi, P. K., Clark, D. W., Ramsay, M., & Wilson, J. F. (2018). Runs of homozygosity: Windows into population history and trait architecture. *Nature Reviews Genetics, 19*, 220–234. https://doi.org/10.1038/nrg.2017.109
- Charlesworth, B. (1998). Measures of divergence between populations and the effect of forces that reduce variability. *Molecular Biology and Evolution, 15*(5), 538–543. https://doi.org/10.1093/oxfordjournals.molbev.a025953
- Charlesworth, D., & Willis, J. H. (2009). The genetics of inbreeding depression. *Nature Reviews Genetics, 10*(11), 783–796. https://doi.org/10.1038/nrg2664
- Cruickshank, T. E., & Hahn, M. W. (2014). Reanalysis suggests that genomic islands of speciation are due to reduced diversity, not reduced gene flow. *Molecular Ecology, 23*(13), 3133–3157. https://doi.org/10.1111/mec.12796
- Edwards, A. W. F. (2003). Human genetic diversity: Lewontin's fallacy. *BioEssays, 25*(8), 798–801. https://doi.org/10.1002/bies.10315
- Frantz, A. C., Cellina, S., Krier, A., Schley, L., & Burke, T. (2009). Using spatial Bayesian methods to determine the genetic structure of a continuously distributed population: Clusters or isolation by distance? *Journal of Applied Ecology, 46*(2), 493–505. https://doi.org/10.1111/j.1365-2664.2008.01606.x
- Grossen, C., Guillaume, F., Keller, L. F., & Croll, D. (2020). Purging of highly deleterious mutations through severe bottlenecks in Alpine ibex. *Nature Communications, 11*, 1001. https://doi.org/10.1038/s41467-020-14803-1 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035315)］
- Haldane, J. B. S. (1948). The theory of a cline. *Journal of Genetics, 48*, 277–284. https://doi.org/10.1007/BF02986626
- Hedrick, P. W. (2005). A standardized genetic differentiation measure. *Evolution, 59*(8), 1633–1638. https://doi.org/10.1554/05-076.1
- Husband, B. C., & Schemske, D. W. (1996). Evolution of the magnitude and timing of inbreeding depression in plants. *Evolution, 50*(1), 54–70. https://doi.org/10.1111/j.1558-5646.1996.tb04472.x
- Johnson, W. E., Onorato, D. P., Roelke, M. E., Land, E. D., Cunningham, M., Belden, R. C., McBride, R., Jansen, D., Lotz, M., Shindle, D., Howard, J., Wildt, D. E., Penfold, L. M., Hostetler, J. A., Oli, M. K., & O'Brien, S. J. (2010). Genetic restoration of the Florida panther. *Science, 329*(5999), 1641–1645. https://doi.org/10.1126/science.1192891 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6993177)］
- Jost, L. (2008). *G*<sub>ST</sub> and its relatives do not measure differentiation. *Molecular Ecology, 17*(18), 4015–4026. https://doi.org/10.1111/j.1365-294X.2008.03887.x
- Kardos, M., Åkesson, M., Fountain, T., Flagstad, Ø., Liberg, O., Olason, P., Sand, H., Wabakken, P., Wikenros, C., & Ellegren, H. (2018). Genomic consequences of intensive inbreeding in an isolated wolf population. *Nature Ecology & Evolution, 2*(1), 124–131. https://doi.org/10.1038/s41559-017-0375-4
- Kardos, M., Luikart, G., & Allendorf, F. W. (2015). Measuring individual inbreeding in the age of genomics: Marker-based measures are better than pedigrees. *Heredity, 115*(1), 63–72. https://doi.org/10.1038/hdy.2015.17 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4815495)］
- Kawecki, T. J., & Ebert, D. (2004). Conceptual issues in local adaptation. *Ecology Letters, 7*(12), 1225–1241. https://doi.org/10.1111/j.1461-0248.2004.00684.x ［[机构库全文](https://folia.unifr.ch/unifr/documents/299842)］
- Lawson, D. J., van Dorp, L., & Falush, D. (2018). A tutorial on how not to over-interpret STRUCTURE and ADMIXTURE bar plots. *Nature Communications, 9*, 3258. https://doi.org/10.1038/s41467-018-05257-7 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6092366)］
- Leimu, R., & Fischer, M. (2008). A meta-analysis of local adaptation in plants. *PLoS ONE, 3*(12), e4010. https://doi.org/10.1371/journal.pone.0004010 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2602971)］
- Leslie, S., Winney, B., Hellenthal, G., Davison, D., Boumertit, A., Day, T., Hutnik, K., Royrvik, E. C., Cunliffe, B., Wellcome Trust Case Control Consortium 2, International Multiple Sclerosis Genetics Consortium, Lawson, D. J., Falush, D., Freeman, C., Pirinen, M., Myers, S., Robinson, M., Donnelly, P., & Bodmer, W. (2015). The fine-scale genetic structure of the British population. *Nature, 519*(7543), 309–314. https://doi.org/10.1038/nature14230 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4632200)］
- Lewontin, R. C. (1972). The apportionment of human diversity. *Evolutionary Biology, 6*, 381–398. https://doi.org/10.1007/978-1-4684-9063-3_14
- Liu, C.-C., Shringarpure, S., Lange, K., & Novembre, J. (2020). Exploring population structure with admixture models and principal component analysis. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 67–86). Humana. https://doi.org/10.1007/978-1-0716-0199-0_4 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8722024)］
- Malécot, G. (1948). *Les mathématiques de l'hérédité*. Masson & Cie.
- McVean, G. (2009). A genealogical interpretation of principal components analysis. *PLoS Genetics, 5*(10), e1000686. https://doi.org/10.1371/journal.pgen.1000686 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2757795)］
- Meirmans, P. G. (2012). The trouble with isolation by distance. *Molecular Ecology, 21*(12), 2839–2846. https://doi.org/10.1111/j.1365-294X.2012.05578.x
- Menozzi, P., Piazza, A., & Cavalli-Sforza, L. (1978). Synthetic maps of human gene frequencies in Europeans. *Science, 201*(4358), 786–792. https://doi.org/10.1126/science.356262
- Mills, L. S., & Allendorf, F. W. (1996). The one-migrant-per-generation rule in conservation and management. *Conservation Biology, 10*(6), 1509–1518. https://doi.org/10.1046/j.1523-1739.1996.10061509.x
- Morton, N. E., Crow, J. F., & Muller, H. J. (1956). An estimate of the mutational damage in man from data on consanguineous marriages. *Proceedings of the National Academy of Sciences of the United States of America, 42*(11), 855–863. https://doi.org/10.1073/pnas.42.11.855 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528351)］
- Novembre, J., Johnson, T., Bryc, K., Kutalik, Z., Boyko, A. R., Auton, A., Indap, A., King, K. S., Bergmann, S., Nelson, M. R., Stephens, M., & Bustamante, C. D. (2008). Genes mirror geography within Europe. *Nature, 456*(7218), 98–101. https://doi.org/10.1038/nature07331 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2735096)］
- Novembre, J., & Stephens, M. (2008). Interpreting principal component analyses of spatial population genetic variation. *Nature Genetics, 40*(5), 646–649. https://doi.org/10.1038/ng.139 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3989108)］
- Patterson, N., Price, A. L., & Reich, D. (2006). Population structure and eigenanalysis. *PLoS Genetics, 2*(12), e190. https://doi.org/10.1371/journal.pgen.0020190 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1713260)］
- Price, A. L., Patterson, N. J., Plenge, R. M., Weinblatt, M. E., Shadick, N. A., & Reich, D. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nature Genetics, 38*(8), 904–909. https://doi.org/10.1038/ng1847
- Pritchard, J. K., Stephens, M., & Donnelly, P. (2000). Inference of population structure using multilocus genotype data. *Genetics, 155*(2), 945–959. https://doi.org/10.1093/genetics/155.2.945 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461096)］
- Rousset, F. (1997). Genetic differentiation and estimation of gene flow from *F*-statistics under isolation by distance. *Genetics, 145*(4), 1219–1228. https://doi.org/10.1093/genetics/145.4.1219 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207888)］
- Slatkin, M. (1973). Gene flow and selection in a cline. *Genetics, 75*(4), 733–756. https://doi.org/10.1093/genetics/75.4.733 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213045)］
- Strobeck, C. (1987). Average number of nucleotide differences in a sample from a single subpopulation: A test for population subdivision. *Genetics, 117*(1), 149–153. https://doi.org/10.1093/genetics/117.1.149 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203183)］
- Visscher, P. M., Medland, S. E., Ferreira, M. A. R., Morley, K. I., Zhu, G., Cornes, B. K., Montgomery, G. W., & Martin, N. G. (2006). Assumption-free estimation of heritability from genome-wide identity-by-descent sharing between full siblings. *PLoS Genetics, 2*(3), e41. https://doi.org/10.1371/journal.pgen.0020041 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1413498)］
- Weir, B. S., & Cockerham, C. C. (1984). Estimating *F*-statistics for the analysis of population structure. *Evolution, 38*(6), 1358–1370. https://doi.org/10.1111/j.1558-5646.1984.tb05657.x
- Whitlock, M. C. (2011). *G*′<sub>ST</sub> and *D* do not replace *F*<sub>ST</sub>. *Molecular Ecology, 20*(6), 1083–1091. https://doi.org/10.1111/j.1365-294X.2010.04996.x
- Whitlock, M. C., & McCauley, D. E. (1999). Indirect measures of gene flow and migration: *F*<sub>ST</sub> ≠ 1/(4*Nm* + 1). *Heredity, 82*(2), 117–125. https://doi.org/10.1038/sj.hdy.6884960
- Wright, S. (1922). Coefficients of inbreeding and relationship. *The American Naturalist, 56*(645), 330–338. https://doi.org/10.1086/279872
- Wright, S. (1931). Evolution in Mendelian populations. *Genetics, 16*(2), 97–159. https://doi.org/10.1093/genetics/16.2.97 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1201091/)］
- Wright, S. (1943). Isolation by distance. *Genetics, 28*(2), 114–138. https://doi.org/10.1093/genetics/28.2.114 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1209196)］
- Wright, S. (1951). The genetical structure of populations. *Annals of Eugenics, 15*, 323–354. https://doi.org/10.1111/j.1469-1809.1949.tb02451.x

**网络资源**（访问日期 2026-12-14）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 3 Population structure and correlations among loci. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/03%3A_Population_Structure_and_Correlations_Among_Loci

本周其余文献见 Day 036–041 各讲的参考文献，汇总于 [references.bib](../../references.bib)。

---

**下周预告** 第 7 周 · 溯祖理论（[Day 043：溯祖 I：Kingman 溯祖](../week07/day043-kingman-coalescent.md)）
