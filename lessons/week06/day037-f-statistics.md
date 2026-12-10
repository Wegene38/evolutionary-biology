# Day 037 · F 统计量

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 6 周 迁移、群体结构与近交 ｜ **发布日期** 2026-12-09 ｜ **建议用时** 约 110 分钟（讲义 45′ · 主读 35′ · 练习 30′）
> **主读** Holsinger 讲义 *Analyzing the genetic structure of populations: the Wahlund effect and F-statistics*（Wright 的 F 统计量部分）；Coop 讲义第 3 章 *Population Structure and Correlations Among Loci*（F 统计量部分）
> **关键词** F-statistics · hierarchical population structure · F_IS · F_ST · F_IT · gene diversity · G_ST · standardized G_ST · Jost's D · Weir–Cockerham estimator · ratio of averages · relative and absolute divergence · apportionment of genetic diversity

## 学习目标

完成本讲后，应能够：

1. 用三个层次的杂合度定义 $F_{IS}$、$F_{ST}$ 与 $F_{IT}$，证明 $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$，并由基因型计数计算三者；
2. 说明 F 统计量作为杂合度的相对缺失、频率方差之比与同源相同概率的三种读法，以及它们与 Day 023、Day 030、Day 036 的联系；
3. 写出 Nei 的 $G_{ST}$，解释它为什么受亚群体内多样性的限制，并评述 $G'_{ST}$、Jost 的 $D$ 与 $F_{ST}$ 之争；
4. 区分作为参数的 $F_{ST}$ 与由样本计算的估计值，说明 Weir–Cockerham 估计量校正了什么，以及合并多个位点时"平均的比值"与"比值的平均"的差别；
5. 列举 $F_{ST}$ 的主要解释陷阱，并用 Lewontin（1972）与 Edwards（2003）的争论说明，单位点上的分化程度与多位点上的可区分性是两个不同的问题。

---

## 1 层次化的群体结构

### 1.1 三个层次与三个 F 统计量

Day 023 用参数 $F$ 描述单个群体中杂合子的缺失，并看到把频率不同的亚群体合在一起也会产生表观的缺失（Wahlund 效应）；Day 036 得到了岛屿模型中亚群体间分化的平衡值。Wright（1951）把这些量放进同一个框架：把群体看作个体（I）、亚群体（S）与总体（T）三个层次，用三个 **F 统计量**（F-statistics）描述不同层次上基因之间的相关，即个体相对于亚群体的 $F_{IS}$、个体相对于总体的 $F_{IT}$，以及亚群体相对于总体的 $F_{ST}$。

用杂合度表述最直观。考虑一个两等位基因位点，记第 $i$ 个亚群体中 $A$ 的频率为 $p_i$，各亚群体权重相等。$H_I$ 为各亚群体观察杂合度的平均；$H_S$ 为各亚群体按自身频率计算的 Hardy–Weinberg 期望杂合度 $2p_i(1 - p_i)$ 的平均；$H_T$ 为按平均频率 $\bar p$ 计算的期望杂合度 $2\bar p(1 - \bar p)$。定义

$$F_{IS} = 1 - \frac{H_I}{H_S}, \qquad F_{ST} = 1 - \frac{H_S}{H_T}, \qquad F_{IT} = 1 - \frac{H_I}{H_T}.$$

由于 $H_I/H_T = (H_I/H_S)(H_S/H_T)$，三者满足

$$(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST}).$$

个体相对于总体的杂合子缺失（**总近交系数** $F_{IT}$）被分解为两部分：亚群体内部的非随机交配（**亚群体内近交系数** $F_{IS}$）与亚群体之间的分化（$F_{ST}$）。表 1 是一个算例。

**表 1** 三个亚群体的基因型计数（各 100 个个体）

| 亚群体 | $AA$ | $Aa$ | $aa$ | $p_i$ | 观察杂合度 | 期望杂合度 |
|---|---|---|---|---|---|---|
| 1 | 30 | 40 | 30 | 0.5 | 0.40 | 0.50 |
| 2 | 64 | 32 | 4 | 0.8 | 0.32 | 0.32 |
| 3 | 10 | 20 | 70 | 0.2 | 0.20 | 0.32 |

由表 1，$H_I \approx 0.307$，$H_S = 0.38$，$\bar p = 0.5$，$H_T = 0.5$，于是 $F_{IS} \approx 0.193$，$F_{ST} = 0.24$，$F_{IT} \approx 0.387$。亚群体 2 符合 Hardy–Weinberg 比例，亚群体 1 与 3 有杂合子缺失。若把三个大小相同的样本合并，按 Day 023 的方法当作一个群体计算，得到的 $F$ 正是 $F_{IT}$；其中 $F_{ST}$ 对应的部分来自 Wahlund 效应，其余来自亚群体内部。

### 1.2 同一组量的三种读法

第一种读法如上，是各层次杂合度的相对缺失。第二种是频率方差之比：两等位基因时 $H_T - H_S = 2\sigma_p^{2}$，其中 $\sigma_p^{2}$ 为 $p_i$ 在亚群体之间的方差，所以

$$F_{ST} = \frac{\sigma_p^{2}}{\bar p(1 - \bar p)},$$

这正是 Day 023 的 Wahlund 公式。表 1 中 $\sigma_p^{2} = 0.06$，$0.06/0.25 = 0.24$。第三种是同源相同：以总体为参照，$F_{ST}$ 是同一亚群体中随机抽取的两个基因拷贝同源相同的概率。Day 030 中重复群体之间的分化与 Day 036 岛屿模型中的 $F$ 都是这一意义上的 $F_{ST}$；用溯祖时间表示时，它等于同一亚群体中两条谱系的平均溯祖时间相对于随机抽取的两条谱系缩短的比例（Day 036 第 4 节）。$F_{IS}$ 可以为负，表示杂合子过多（Day 023）；作为方差之比的 $F_{ST}$ 则不会为负。

---

## 2 多等位基因与 G_ST

### 2.1 基因多样度的分解

Nei（1973）把这一分解推广到任意多个等位基因。定义**基因多样度**（gene diversity）为随机抽取的两个基因拷贝不相同的概率 $H = 1 - \sum_k p_k^{2}$，其中 $p_k$ 为第 $k$ 个等位基因的频率；它就是 Day 030 的期望杂合度，只依赖于等位基因频率，不要求 Hardy–Weinberg 平衡。总体的基因多样度 $H_T$ 分解为亚群体内的平均 $H_S$ 与亚群体间的部分 $D_{ST} = H_T - H_S$，**基因分化系数**（coefficient of gene differentiation）定义为

$$G_{ST} = \frac{D_{ST}}{H_T} = \frac{H_T - H_S}{H_T}.$$

两等位基因时 $G_{ST}$ 与第 1 节的 $F_{ST}$ 相同。多等位基因时，它等于各等位基因频率在亚群体间的方差之和除以 $\sum_k \bar p_k(1 - \bar p_k)$，即以 $\bar p_k(1 - \bar p_k)$ 为权重，对各等位基因的 $F_{ST}$ 求加权平均（练习 2）。

### 2.2 G_ST 的上限与 D 之争

$G_{ST}$ 有一个重要性质：由于 $H_T \le 1$，它不能超过 $1 - H_S$。若 $k$ 个大小相同的亚群体之间不共享任何等位基因，可以算出 $G_{ST}$ 的最大值为 $(k - 1)(1 - H_S)/(k - 1 + H_S)$（练习 2）。两个亚群体各有 10 个频率相同的等位基因且互不共享时，$H_S = 0.9$，$G_{ST}$ 只有约 0.053：亚群体已经完全分化，$G_{ST}$ 却接近 0。多样性高的标记（如突变率高的微卫星）尤其受此影响。这与 Day 036 第 3.3 节的结论一致：突变与迁移一样降低亚群体内的同源相同概率，从而压低 $F_{ST}$。

为此出现了两类修正。Hedrick（2005）把 $G_{ST}$ 除以给定 $H_S$ 时的最大值，得到在各种多样性水平下取值范围都是 0 到 1 的**标准化的基因分化系数**（standardized $G_{ST}$，记作 $G'_{ST}$）。Jost（2008）的批评更根本：他认为 $G_{ST}$ 及其同类指标并不度量分化，因为多样性高时它们必然趋近于 0，而且不随分化程度单调变化；他以有效等位基因数为基础，把多样性乘法分解，提出了指标

$$D = \frac{H_T - H_S}{1 - H_S} \cdot \frac{k}{k - 1},$$

亚群体之间不共享任何等位基因时 $D = 1$。Whitlock（2011）则认为 $G'_{ST}$ 与 $D$ 不能取代 $F_{ST}$：$D$ 依赖于位点的突变率，是位点特异的，难以据此推断群体的人口历史；对突变率很高的标记，更好的做法是使用明确考虑突变过程的指标，例如 $R_{ST}$。从本讲的推导看，两类指标回答的是不同的问题：$F_{ST}$ 与 $G_{ST}$ 度量频率方差相对于其最大可能值的比例，与漂变、迁移等过程的模型直接相联（Day 030、Day 036）；$D$ 与 $G'_{ST}$ 描述亚群体之间等位基因组成的差异程度。实际研究中可以同时报告两类指标，并分别说明它们的含义。

---

## 3 参数与估计量

### 3.1 两个问题：抽样误差与"总体"的含义

前两节把频率当作已知量。实际数据来自从每个亚群体抽取的有限样本，这带来两个问题。

第一是抽样误差。从一个亚群体抽取 $n$ 个二倍体个体，样本频率 $\hat p_i$ 的方差约为 $p_i(1 - p_i)/2n$，因此即使各亚群体的真实频率完全相同，样本频率之间也会有差异。把样本频率直接代入 $G_{ST}$，在真实分化为 0 时，期望约为 $(r - 1)/(2nr)$，其中 $r$ 为亚群体数：$r = 5$、$n = 10$ 时约为 0.04（练习 3）。

第二是"总体"指什么。Nei 的 $G_{ST}$ 把被抽样的这几个亚群体合起来作为总体；Weir 与 Cockerham（1984）的框架则把各亚群体看作从共同祖先群体出发的若干次独立进化，参照的总体是它们最近的共同祖先群体（Bhatia et al. 2013）。在后一种意义上，若每个亚群体相对于祖先的同源相同概率为 $F$，按亚群体平均频率计算的 $G_{ST}$ 的期望约为 $[(r - 1)/r]\,F/(1 - F/r)$；只有两个亚群体时，它约为 $F$ 的一半（练习 3）。亚群体越少，两种定义的差别越大。

### 3.2 Weir–Cockerham 估计量

**Weir–Cockerham 估计量**（Weir–Cockerham estimator）采用后一种定义。它借用方差分析的方法，把每个位点的变异分解为亚群体之间、亚群体内个体之间与个体之内三个方差分量 $a$、$b$、$c$，用

$$\hat\theta = \frac{a}{a + b + c}, \qquad \hat f = \frac{b}{b + c}, \qquad \hat F = \frac{a + b}{a + b + c}$$

分别估计 $F_{ST}$、$F_{IS}$ 与 $F_{IT}$；分量的计算显式地考虑了各亚群体的样本量与亚群体的数目。在模拟中，代入法的 $G_{ST}$ 同时受上述两种方向相反的偏差影响，而 $\hat\theta$ 在练习 3 的各种样本量与亚群体数下都接近真实的 $F$。表 1 的数据给出 $\hat\theta \approx 0.317$，明显大于第 1 节的 0.24，主要原因是二者的参照总体不同。

单个位点的 $\hat\theta$ 可以为负，这只表示观察到的亚群体间差异小于抽样误差的期望，不应把负值截为 0 后再平均。合并多个位点时，应先分别对各位点的分子与分母求和再相除，即**平均的比值**（ratio of averages），而不是对各位点的比值求平均（Bhatia et al. 2013）：后者给多态性低、估计极不稳定的位点以同样的权重。

### 3.3 估计方法的实际影响

Bhatia 等（2013）显示，对同样的人类群体，$F_{ST}$ 的估计值可以因估计量、多位点合并方式与位点的选取相差一倍以上。1000 基因组计划用序列数据报告的欧洲与东亚、欧洲与西非群体之间的 $F_{ST}$ 分别为 0.052 与 0.071，不到由 HapMap3 芯片数据发表的估计值 0.111 与 0.156 的一半；按他们建议的方法重新估计后，结果为 0.106 与 0.139，接近 HapMap3 的数值。他们认为，较低的估计值是所用估计方法造成的，并不反映人类的人口历史。他们推荐依据 Hudson 等（1992）的方法构造的估计量，并指出，当两个群体的真实分化程度不同时，Weir–Cockerham 估计量所估计的量会依赖于两个样本的大小之比。

---

## 4 F_ST 的解释陷阱

- **相对指标.** $F_{ST} = 1 - H_S/H_T$ 以总多样性为分母。亚群体内的多样性降低时，即使亚群体之间的差异不变，$F_{ST}$ 也会升高。对序列数据，两群体比较常写作 $F_{ST} = 1 - \pi_W/\pi_B$，其中 $\pi_W$ 为亚群体内的平均成对差异，$\pi_B$ 为两个亚群体之间的平均成对差异，后者又记作 $d_{XY}$，是**绝对分化**（absolute divergence）的度量。两个基因组区域的 $d_{XY}$ 都是 0.005，若连锁选择（Day 052、Day 053）把其中一个区域的 $\pi_W$ 从 0.004 降到 0.001，$F_{ST}$ 就从 0.2 升到 0.8（练习 4）。Charlesworth（1998）据此指出，比较受不同强度的多样性降低作用影响的位点或物种时，应优先使用绝对分化的度量。Cruickshank 与 Hahn（2014）重新分析了物种形成研究中的"分化岛"，发现这些区域普遍多样性偏低，相对分化因而异常地高，而在五对有完整序列数据的物种中，岛内的 $d_{XY}$ 并不升高；数据因此不支持"岛屿是抵抗基因流的区域"这一解释（Day 085）。
- **过程不可识别.** 同一个 $F_{ST}$ 可以来自不同的历史。设 $N = 1000$、$F_{ST} = 0.2$：它可以是无限岛屿模型中 $Nm = 1$ 的迁移–漂变平衡（Day 036），也可以是两个完全隔离、各自漂变约 446 代的群体（Day 030；练习 4）。奠基事件与选择同样会改变 $F_{ST}$（Day 036 第 5 节）。单凭 $F_{ST}$ 无法区分这些历史。
- **估计量与标记不可混用.** 代入法的 $G_{ST}$、$\hat\theta$ 与基于成对差异的估计量对同一数据给出系统不同的数值（第 3 节）；高多样性标记的 $G_{ST}$ 受上限约束（第 2 节）。只有在估计方法、标记类型与取样设计相近时，不同研究的 $F_{ST}$ 才能直接比较。
- **单位点的分化不等于多位点的可区分性.** 见第 5 节。

---

## 5 案例研究：人类遗传多样性的分配

**问题** Lewontin（1972）提出：人类的遗传多样性中，有多大比例存在于传统上划分的"人种"之间？

**方法** 他使用当时已有全球数据的 17 个多态位点（血型与酶等蛋白质位点），把各群体归入 7 个"人种"，用基于 Shannon 信息量的多样性指标，把物种的总多样性分解为群体内、同一"人种"内的群体之间与"人种"之间三个层次。这是一种**遗传多样性的分配**（apportionment of genetic diversity）分析，思路与第 1 节的层次分解相同，只是多了一个层次，度量多样性的指标也不同。

**结果** 平均每个位点上，85.4% 的多样性存在于群体内部，8.3% 存在于同一"人种"内的群体之间，6.3% 存在于"人种"之间。Lewontin 据此认为，人类的种族分类几乎没有遗传学或分类学意义（Lewontin 1972）。此后使用更多标记的研究得到了相近的分配比例（Novembre 2022）。

**争议** Edwards（2003）称这一推理为"Lewontin 谬误"。他认为，单位点的分配比例本身并没有错，但把个体归入群体时可以同时利用许多位点：即使用单个位点归类的误判概率很高，只要位点足够多，误判概率就会趋近于 0，因为使稳定归类成为可能的信息蕴含在位点之间的相关之中。Novembre（2022）等则认为，Edwards 讨论的是分类问题的另一个方面，与 Lewontin 针对的问题不同。

**意义** 第一，两种说法可以同时成立。在练习 5 的模拟中，两个群体之间平均每个位点的 $G_{ST}$ 约为 0.05，即约 95% 的多样性存在于群体内部；用 1 个位点给个体归类，误判率约 40%，用 30 个位点约 4%，用 100 个位点已不到 0.1%。$F_{ST}$ 描述的是"平均位点"上方差的分配，而归类的准确度取决于许多位点上微小差异的累积，二者回答的是不同的问题。第二，两种结果都不直接回答社会意义上的"人种"类别是否有生物学依据；Day 038 将讨论基于多位点的聚类方法所依赖的模型假设及其常见误读。第三，这一争论再次说明，解读 $F_{ST}$ 时首先要弄清它回答的是什么问题。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Holsinger：[Analyzing the genetic structure of populations: the Wahlund effect and F-statistics](https://darwin.eeb.uconn.edu/eeb348-resources/lecture.php?rl_id=95) | EEB 348 讲次页面，提供讲义的 HTML 与 PDF 版本；本讲只需 Wright 的 F 统计量部分，约 20 分钟 |
| 必读 | Coop，*Population and Quantitative Genetics*：[第 3 章 Population Structure and Correlations Among Loci](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/03%3A_Population_Structure_and_Correlations_Among_Loci) | 用 $H_S$ 与 $H_T$ 定义 $F_{ST}$，以及不同层次上的近交，约 15 分钟 |
| 精读 | Holsinger & Weir（2009）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4687486) | $F_{ST}$ 的定义、估计与解释，以及它与 $G_{ST}$ 等相关统计量的区别 |
| 选读 | Nei（1973）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC427228) | 基因多样度的分解与 $G_{ST}$ 的原始论述 |
| 选读 | Bhatia et al.（2013）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3759727/) | 估计量、多位点合并方式与位点选取对 $F_{ST}$ 估计的影响 |
| 选读 | Novembre（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9014184) | Lewontin（1972）的背景、后续检验及围绕它的争论 |

---

## 思考与练习

1. **（计算）** 两个亚群体各抽取 100 个个体，基因型计数为：亚群体 1，$AA$ 49、$Aa$ 42、$aa$ 9；亚群体 2，$AA$ 20、$Aa$ 20、$aa$ 60。(a) 计算 $p_i$、$H_I$、$H_S$、$H_T$ 与三个 F 统计量，并验证 $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$。(b) 若把两个样本合并为一个群体，按 Day 023 的方法计算的 $F$ 等于哪一个 F 统计量？总的杂合子缺失中，多少来自 Wahlund 效应？(c) 亚群体 2 的杂合子缺失可能有哪些原因？如何区分？(d) 用 Weir–Cockerham 估计量计算 $\hat\theta$，并解释它为什么明显大于 (a) 中的 $F_{ST}$。
2. **（推导）** (a) 证明 $(1 - F_{IT}) = (1 - F_{IS})(1 - F_{ST})$，并证明两等位基因时 $H_T - H_S = 2\sigma_p^{2}$。(b) 证明多等位基因时 $G_{ST} = \sum_k \sigma_k^{2} / \sum_k \bar p_k(1 - \bar p_k)$，其中 $\sigma_k^{2}$ 为第 $k$ 个等位基因的频率在亚群体间的方差。(c) 设 $k$ 个大小相同的亚群体之间不共享任何等位基因，证明 $H_T = 1 - (1 - H_S)/k$，由此得到 $G_{ST}$ 的最大值 $(k - 1)(1 - H_S)/(k - 1 + H_S)$，并计算 $k = 2$ 时 $H_S$ 为 0.2、0.5、0.9 的最大值。(d) 两个亚群体各有 10 个频率均为 0.1 的等位基因。若二者互不共享等位基因，或恰好共享其中 5 个，分别计算 $G_{ST}$、$G'_{ST}$ 与 Jost 的 $D$。
3. **（推导与模拟）** 设 $r$ 个亚群体从同一祖先群体独立分化，每个位点上亚群体频率的均值为祖先频率 $p_a$，方差为 $F p_a(1 - p_a)$。(a) 证明按亚群体平均频率计算的 $G_{ST}$ 的期望（分子与分母分别取期望）约为 $[(r - 1)/r]\,F/(1 - F/r)$，并计算 $F = 0.2$ 时 $r$ 为 2、5、10 的值。(b) 每个亚群体抽取 $n$ 个二倍体个体。若 $F = 0$，把样本频率直接代入 $G_{ST}$ 的期望约为多少？计算 $r$ 为 2、5 与 $n$ 为 10、50 的情形。(c) 用 Day 036 的 Beta 分布模拟大量位点（$p_a$ 在 0.1 到 0.9 之间均匀分布），取 $F$ 接近 0、0.05、0.2，$r$ 为 2、5，$n = 10$，比较代入法的 $G_{ST}$ 与 Weir–Cockerham 的 $\hat\theta$（两者都先对各位点的分子与分母求和再相除）。(d) 让祖先频率包含大量稀有变异（例如次要等位基因的祖先频率在 0.0025 到 0.5 之间按正比于 $1/p$ 的密度抽取），取 $r = 2$、$n = 20$、$F = 0.05$，只保留样本中有多态的位点，比较"平均的比值"与"比值的平均"，以及只用样本中次要等位基因频率低于 0.05 的位点时的估计值。
4. **（计算与概念）** (a) 设 $N = 1000$、$F_{ST} = 0.2$。若处于无限岛屿模型的迁移–漂变平衡，$Nm$ 是多少？若只有两个亚群体（Day 036 第 4 节）呢？若两个群体分离后完全隔离、只受漂变作用，需要经过多少代？(b) 两个基因组区域的 $d_{XY}$ 都是 0.005，区域 A 的 $\pi_W$ 为 0.004，区域 B 因连锁选择降为 0.001。分别计算 $F_{ST} = 1 - \pi_W/d_{XY}$，并说明为什么不能据此认为区域 B 的基因流更少。(c) 除 $F_{ST}$ 之外，还有哪些信息有助于区分 (a) 中的几种历史？
5. **（模拟）** 两个群体从同一祖先分化，每个群体相对于祖先的 $F = 0.1$（频率服从 Day 036 的 Beta 分布，$p_a$ 在 0.05 到 0.95 之间均匀分布），各位点相互独立。(a) 计算两群体间平均每个位点的 $G_{ST}$ 与 $1 - \pi_W/\pi_B$，以及群体内部的多样性所占的比例。(b) 已知两群体的等位基因频率，用似然比把一个来自群体 1 的个体归类，模拟使用 1、10、30、100、300 个位点时的误判率。(c) 结合第 5 节，说明这一结果与 Lewontin–Edwards 之争的关系。
6. **（文献评论）** (a) Jost（2008）与 Whitlock（2011）的分歧在哪里？各举一个研究问题，说明在什么情况下各自偏好的指标更合适。(b) 为什么不能直接比较一项研究中微卫星的 $F_{ST}$ 与另一项研究中 SNP 的 $F_{ST}$？(c) Lewontin（1972）与 Edwards（2003）分别回答了什么问题？为什么 Novembre（2022）认为二者讨论的是分类问题的不同方面？(d) 根据 Bhatia 等（2013），一篇报告 $F_{ST}$ 的论文应当说明哪些方法细节？

<details>
<summary>答案要点</summary>

1. (a) $p_1 = 0.7$，$p_2 = 0.3$；观察杂合度为 0.42 与 0.20，期望杂合度均为 0.42；$H_I = 0.31$，$H_S = 0.42$，$H_T = 0.50$；$F_{IS} \approx 0.262$，$F_{ST} = 0.16$，$F_{IT} = 0.38$；$(1 - 0.262)(1 - 0.16) \approx 0.62 = 1 - 0.38$（代码验算）。(b) 两个样本大小相同，合并后观察杂合度为 0.31，频率为 0.5，$F = 1 - 0.31/0.5 = 0.38 = F_{IT}$。总缺失 $H_T - H_I = 0.19$，其中 $H_T - H_S = 2\sigma_p^{2} = 0.08$ 来自 Wahlund 效应，$H_S - H_I = 0.11$ 来自亚群体 2 内部。(c) 亚群体 2 内部的近交或自交、零等位基因或基因型判读错误、亚群体 2 内部更细一级的结构（更小尺度上的 Wahlund 效应）。区分的线索是偏离在位点间的分布：近交影响所有位点，零等位基因只影响个别位点，隐藏的结构主要影响频率差异大的位点（Day 023）。(d) $\hat\theta \approx 0.271$，$\hat f \approx 0.267$，$\hat F \approx 0.466$（代码验算）。$\hat\theta$ 以两个亚群体的共同祖先群体为参照，并把两个亚群体看作两次独立的进化；样本量很大时它趋于 $2G_{ST}/(1 + G_{ST}) \approx 0.276$，与 0.16 的差别主要来自参照总体的不同，而不是抽样误差。
2. (a) $H_I/H_T = (H_I/H_S)(H_S/H_T)$，两边用 1 减去各比值即得。$H_S = \overline{2p_i(1 - p_i)} = 2(\bar p - \overline{p_i^{2}}) = 2(\bar p - \bar p^{2} - \sigma_p^{2})$，故 $H_S = H_T - 2\sigma_p^{2}$。(b) $H_T - H_S = \sum_k(\overline{p_{k}^{2}} - \bar p_k^{2}) = \sum_k \sigma_k^{2}$；由 $\sum_k \bar p_k = 1$，$H_T = 1 - \sum_k \bar p_k^{2} = \sum_k \bar p_k(1 - \bar p_k)$。(c) 每个等位基因只出现在一个亚群体中，其平均频率为该亚群体内频率的 $1/k$，故 $\sum \bar p^{2} = (1/k^{2})\sum_i(1 - H_i) = (1 - H_S)/k$。代入 $G_{ST} = (H_T - H_S)/H_T$ 即得最大值。$k = 2$ 时依次为 0.667、0.333、0.053（代码验算）。(d) 不共享时 $H_S = 0.9$，$H_T = 0.95$，$G_{ST} \approx 0.053$，$G'_{ST} = 1$，$D = 1$；共享 5 个时 $H_T = 0.925$，$G_{ST} \approx 0.027$，$G'_{ST} \approx 0.51$，$D = 0.5$（代码验算）。$G_{ST}$ 在两种情形下都很小，标准化指标与 $D$ 则区分了"完全不共享"与"共享一半"。
3. (a) 亚群体间方差的期望为 $[(r - 1)/r]F p_a(1 - p_a)$；平均频率的方差为 $F p_a(1 - p_a)/r$，故 $\bar p(1 - \bar p)$ 的期望为 $p_a(1 - p_a)(1 - F/r)$，二者相除即得。$F = 0.2$ 时，$r$ 为 2、5、10 的值依次约为 0.111、0.167、0.184。(b) 抽样使每个样本频率增加约 $p(1 - p)/2n$ 的方差，期望约为 $(r - 1)/(2nr)$：$r = 2$ 时为 0.025（$n = 10$）与 0.005（$n = 50$），$r = 5$ 时为 0.040 与 0.008（模拟验证）。(c) 4 万个位点的模拟中（$F$ 接近 0 时取 0.0001），$\hat\theta$ 依次约为 0.000、0.049–0.050、0.200–0.201，接近真实值；代入法的 $G_{ST}$：$F$ 接近 0 时约为 0.026（$r = 2$）与 0.040（$r = 5$），$F = 0.05$ 时约为 0.051 与 0.080，$F = 0.2$ 时约为 0.137 与 0.202。代入法同时受抽样误差（偏高）与参照总体（偏低）两种偏差影响，$r = 5$、$F = 0.2$ 时的"吻合"只是二者恰好抵消（代码验算）。(d) 一次模拟中约 27 万个样本多态位点：平均的比值约为 0.050，接近真实值；比值的平均约为 0.034；约 31% 的单位点 $\hat\theta$ 为负。只用样本次要等位基因频率低于 0.05 的位点（约占三分之一）时，即使采用平均的比值，估计值也只有约 0.014。这说明合并方式与位点选取都会改变估计值，与 Bhatia 等（2013）指出的问题一致（代码验算）。
4. (a) 无限岛屿模型 $Nm = (1/0.2 - 1)/4 = 1$；两个亚群体时由 $1/[1 + 4Nm \cdot 2^{2}] = 0.2$ 得 $Nm = 0.25$；完全隔离时 $1 - (1 - 1/2000)^{t} = 0.2$，$t \approx 446$ 代（约为 $-2N\ln 0.8$，代码验算）。(b) 区域 A 为 $1 - 0.004/0.005 = 0.2$，区域 B 为 $1 - 0.001/0.005 = 0.8$。两个区域的 $d_{XY}$ 相同，即群体间的绝对差异相同；区域 B 的高 $F_{ST}$ 来自群体内多样性的降低（Charlesworth 1998）。还应注意，若连锁选择在祖先群体中也起作用，$d_{XY}$ 本身也会降低，因此应同时比较 $\pi_W$、$d_{XY}$ 与重组率。(c) 例如：固定差异与共享多态的数目、私有等位基因；不同时间的样本；连锁信息与共享单倍型片段的长度（Day 039）；考虑迁移的溯祖模型推断（Day 046）；以及标记重捕等直接的扩散数据（Day 036）。
5. (a) 一次 40 万个位点的模拟中，$G_{ST} \approx 0.053$，即约 95% 的多样性在群体内部；$1 - \pi_W/\pi_B \approx 0.10$，接近 $F$（代码验算）。(b) 误判率依次约为 40%、16%、4%、0.06%，300 个位点时在 4 万次重复中没有出现误判（代码验算）。(c) 单位点的分配比例很小与多位点归类准确并不矛盾：前者描述平均一个位点上方差的分配，后者利用许多位点上同向差异的累积；Edwards（2003）的论点正是后者，而 Lewontin（1972）的数字描述的是前者。
6. (a) Jost 认为 $G_{ST}$ 类指标受多样性限制、不度量分化，主张用 $D$；Whitlock 认为 $D$ 依赖于突变率、难以用于推断人口过程，$F_{ST}$ 与进化过程的关系明确。研究迁移–漂变平衡或比较多物种的基因流时，$F_{ST}$ 更合适；描述亚群体之间等位基因组成的差异时，$D$ 或 $G'_{ST}$ 更直观。(b) 微卫星多样性高，$G_{ST}$ 受 $1 - H_S$ 的上限约束；突变率不同也会影响分化程度；两项研究的估计量与取样设计也可能不同。(c) Lewontin 回答多样性在各层次之间如何分配，并据此评价种族分类的意义；Edwards 回答能否用多位点数据把个体归入群体。Novembre 认为 Edwards 的批评针对的是分类问题的另一个方面，因此并不直接否定 Lewontin 的数字。(d) 所用估计量、多位点的合并方式（平均的比值或比值的平均）、位点的筛选标准（如次要等位基因频率阈值与位点的发现方式）以及各群体的样本量。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| F 统计量 | F-statistics | Wright 提出的一组描述层次化群体结构的参数，包括 F_IS、F_ST 与 F_IT，可解释为不同层次上基因之间的相关或杂合度的相对缺失 |
| 亚群体内近交系数 | within-subpopulation inbreeding coefficient (F_IS) | 个体相对于其所在亚群体的杂合子缺失，1 − H_I/H_S，反映亚群体内部的非随机交配；可以为负 |
| 总近交系数 | total inbreeding coefficient (F_IT) | 个体相对于整个群体的杂合子缺失，1 − H_I/H_T；满足 1 − F_IT = (1 − F_IS)(1 − F_ST) |
| 基因多样度 | gene diversity | 随机抽取的两个基因拷贝不相同的概率，1 − Σp_k²；不要求 Hardy–Weinberg 平衡 |
| 基因分化系数 | coefficient of gene differentiation (G_ST) | Nei 定义的亚群体间基因多样度占总基因多样度的比例 (H_T − H_S)/H_T；适用于多等位基因，其上限受亚群体内多样度限制 |
| 标准化 G_ST | standardized G_ST (G'_ST) | G_ST 除以给定亚群体内多样度时的最大可能值，在各种多样性水平下取值范围都是 0 到 1 |
| Jost 的 D | Jost's D | 以有效等位基因数为基础、对多样性作乘法分解得到的等位基因分化指标；亚群体间不共享任何等位基因时为 1 |
| Weir–Cockerham 估计量 | Weir–Cockerham estimator (θ) | 基于方差分量的 F 统计量矩估计量，考虑各亚群体的样本量与亚群体数，以共同祖先群体为参照 |
| 平均的比值 | ratio of averages | 合并多个位点的 F_ST 时，先对各位点的分子与分母分别求和再相除的做法；比对各位点的比值求平均更稳健 |
| 绝对分化 | absolute divergence (d_XY) | 来自两个群体的两条序列之间平均每个位点的差异数；不像 F_ST 那样直接受群体内多样性降低的影响 |
| 遗传多样性的分配 | apportionment of genetic diversity | 把物种的总遗传多样性分解为群体内、群体间等层次所占比例的分析 |

---

## 参考文献

- Bhatia, G., Patterson, N., Sankararaman, S., & Price, A. L. (2013). Estimating and interpreting *F*<sub>ST</sub>: The impact of rare variants. *Genome Research, 23*(9), 1514–1521. https://doi.org/10.1101/gr.154831.113 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3759727/)］
- Charlesworth, B. (1998). Measures of divergence between populations and the effect of forces that reduce variability. *Molecular Biology and Evolution, 15*(5), 538–543. https://doi.org/10.1093/oxfordjournals.molbev.a025953
- Cruickshank, T. E., & Hahn, M. W. (2014). Reanalysis suggests that genomic islands of speciation are due to reduced diversity, not reduced gene flow. *Molecular Ecology, 23*(13), 3133–3157. https://doi.org/10.1111/mec.12796
- Edwards, A. W. F. (2003). Human genetic diversity: Lewontin's fallacy. *BioEssays, 25*(8), 798–801. https://doi.org/10.1002/bies.10315
- Hedrick, P. W. (2005). A standardized genetic differentiation measure. *Evolution, 59*(8), 1633–1638. https://doi.org/10.1554/05-076.1
- Holsinger, K. E., & Weir, B. S. (2009). Genetics in geographically structured populations: Defining, estimating and interpreting *F*<sub>ST</sub>. *Nature Reviews Genetics, 10*(9), 639–650. https://doi.org/10.1038/nrg2611 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4687486)］
- Hudson, R. R., Slatkin, M., & Maddison, W. P. (1992). Estimation of levels of gene flow from DNA sequence data. *Genetics, 132*(2), 583–589. https://doi.org/10.1093/genetics/132.2.583 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205159)］
- Jost, L. (2008). *G*<sub>ST</sub> and its relatives do not measure differentiation. *Molecular Ecology, 17*(18), 4015–4026. https://doi.org/10.1111/j.1365-294X.2008.03887.x
- Lewontin, R. C. (1972). The apportionment of human diversity. *Evolutionary Biology, 6*, 381–398. https://doi.org/10.1007/978-1-4684-9063-3_14
- Nei, M. (1973). Analysis of gene diversity in subdivided populations. *Proceedings of the National Academy of Sciences of the United States of America, 70*(12), 3321–3323. https://doi.org/10.1073/pnas.70.12.3321 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC427228)］
- Novembre, J. (2022). The background and legacy of Lewontin's apportionment of human genetic diversity. *Philosophical Transactions of the Royal Society B: Biological Sciences, 377*(1852), 20200406. https://doi.org/10.1098/rstb.2020.0406 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9014184)］
- Weir, B. S., & Cockerham, C. C. (1984). Estimating *F*-statistics for the analysis of population structure. *Evolution, 38*(6), 1358–1370. https://doi.org/10.1111/j.1558-5646.1984.tb05657.x
- Whitlock, M. C. (2011). *G*′<sub>ST</sub> and *D* do not replace *F*<sub>ST</sub>. *Molecular Ecology, 20*(6), 1083–1091. https://doi.org/10.1111/j.1365-294X.2010.04996.x
- Wright, S. (1951). The genetical structure of populations. *Annals of Eugenics, 15*, 323–354. https://doi.org/10.1111/j.1469-1809.1949.tb02451.x

**网络资源**（访问日期 2026-12-09）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 3 Population structure and correlations among loci. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/03%3A_Population_Structure_and_Correlations_Among_Loci
- Holsinger, K. E. (n.d.). *Analyzing the genetic structure of populations: The Wahlund effect and F-statistics* [Lecture, EEB 348]. University of Connecticut. https://darwin.eeb.uconn.edu/eeb348-resources/lecture.php?rl_id=95

---

**上一讲** [Day 036 · 基因流：岛屿模型与迁移–漂变平衡](day036-gene-flow-island-model.md) ｜ **下一讲** [Day 038 · 距离隔离、PCA 与祖先成分推断](day038-isolation-by-distance-pca-admixture.md)
