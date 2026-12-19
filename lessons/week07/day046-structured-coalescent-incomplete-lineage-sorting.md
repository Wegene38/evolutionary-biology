# Day 046 · 溯祖 IV：结构化溯祖与不完全谱系分选

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-18 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 6 章 *Neutral Diversity and Population Structure*（群体分裂模型与不完全谱系分选部分）；PGE 第 3.3 章 Rannala, Edwards, Leaché & Yang（2020）*The Multi-species Coalescent Model and Species Tree Inference*
> **关键词** structured coalescent · island model · backward migration rate · scattering phase · collecting phase · sampling scheme · inverse instantaneous coalescence rate (IICR) · isolation model · isolation with migration (IM) · ancestral polymorphism · net nucleotide divergence · incomplete lineage sorting (ILS) · gene tree discordance · multispecies coalescent (MSC) · anomalous gene tree · reciprocal monophyly · coalescent hidden Markov model (CoalHMM)

## 学习目标

完成本讲后，应能够：

1. 写出结构化溯祖的事件速率，说明亚群体很多时"散布期—收集期"的结构，并据此解释取样方案如何影响基因树、位点频谱与 IICR；
2. 用隔离模型与隔离–迁移模型描述群体分化，区分基因的分化时间与群体的分化时间，由 $d_{XY}$ 与群体内多样性计算净分化；
3. 推导三个物种时基因树与物种树一致的概率，说明不完全谱系分选的决定因素，以及单系、并系与多系随分化时间的变化；
4. 说明推断物种树为什么需要多个独立位点、多数票方法在何时失效，并解读人、黑猩猩与大猩猩基因组中的不完全谱系分选。

---

## 1 结构化溯祖

### 1.1 从两条谱系到一般过程

Day 036 用两条谱系讨论了岛屿模型：$D$ 个亚群体（Day 036 记为 $n$），每个亚群体有 $N$ 个二倍体个体，每条谱系每代以概率 $m$ 来自另一亚群体。以 $2N$ 代为时间单位并记 $M = 4Nm$，同一亚群体中两条谱系的平均溯祖时间为 $\mathrm{E}[T_W] = D$，与迁移率无关（Strobeck 1987）；不同亚群体中为 $\mathrm{E}[T_B] = D + (D-1)/M$。本讲把这一做法推广到任意多条谱系，再转向群体与物种的分化。

Notohara（1990）把 Kingman 溯祖推广到由若干亚群体组成、亚群体之间存在迁移的群体，得到一个连续时间马尔可夫过程，并证明它是踏脚石模型扩散过程的对偶，这一过程称为**结构化溯祖**（structured coalescent）。设样本谱系在各亚群体中的数目为 $k_1, \ldots, k_D$，亚群体 $i$ 的大小为 $c_i N$。以 $2N$ 代为单位，过程中只有两类事件：

- 亚群体 $i$ 中的谱系两两以速率 $1/c_i$ 合并，合并的总速率为 $\binom{k_i}{2}/c_i$；不同亚群体中的谱系不能直接合并。
- 亚群体 $i$ 中的每条谱系以速率 $2Nm_{ij}$ 移到亚群体 $j$，其中 $m_{ij}$ 为**反向迁移率**（backward migration rate），即亚群体 $i$ 中的基因拷贝上一代来自亚群体 $j$ 的比例。

岛屿模型中 $m_{ij} = m/(D-1)$，每条谱系离开所在亚群体的总速率为 $M/2$。与 Kingman 溯祖相比有两点不同。第一，下一事件的速率取决于谱系在各亚群体中的分布，而不只取决于谱系数；同一亚群体中的两条谱系比不同亚群体中的更可能先合并，样本因而不再是可交换的。第二，谱系按反向迁移率移动；亚群体大小不等或迁移不对称时（例如源–汇结构），反向迁移率与通常所说的正向迁移率可以相差很大。

### 1.2 散布期与收集期

亚群体数目远大于样本数时，结构化溯祖可以分为两个阶段（Wakeley 1999）。第一阶段为**散布期**（scattering phase）：取自同一亚群体的谱系或者在本地合并，或者迁出；亚群体很多，迁出的谱系几乎不会再遇到样本中的其他谱系。某亚群体中有 $k$ 条谱系时，下一事件为合并的概率是

$$\frac{\binom{k}{2}}{\binom{k}{2} + kM/2} = \frac{k-1}{k-1+M} .$$

由此可以推出，取自同一亚群体的 $n$ 条谱系在散布期结束时剩下的谱系数的期望为 $\sum_{j=0}^{n-1} M/(M+j)$（练习 1），形式上与 Day 033 中 Ewens 抽样公式的等位基因数期望相同，只是以 $M$ 代替了 $\theta$。$n = 10$、$M = 1$ 时，平均只剩约 2.9 条谱系。

第二阶段为**收集期**（collecting phase）：各谱系分处不同亚群体，偶尔迁入同一亚群体，并在其中一条迁出之前以概率 $1/(1+M)$ 合并。两条谱系相遇的速率为 $M/(D-1)$，因此每对谱系的合并速率约为 $M/[(D-1)(1+M)]$，与谱系数的关系同 Kingman 溯祖一样。$D$ 很大时，收集期近似为有效大小

$$N_e \approx ND\left(1 + \frac{1}{M}\right) \approx \frac{ND}{1 - F_{ST}}$$

的 Kingman 溯祖，其中 $F_{ST} \approx 1/(1+M)$ 为 Day 036 的无限岛屿近似。群体结构使整个物种的有效大小超过个体总数 $ND$，与 Day 036 中"结构使物种保存更多中性变异"的结论一致。Wakeley（1999）还指出，在这一模型中，亚群体大小、亚群体数目或迁移率的变化，在样本谱系上表现为祖先有效大小的变化，二者无法区分。

### 1.3 取样方案的影响

同一个结构化群体，可以因取样方案不同而呈现不同的"人口史"。

- 每个亚群体只取一条谱系时，散布期几乎不发生，样本谱系近似为收集期的 Kingman 溯祖，位点频谱的期望仍为 $\theta_e/i$，其中 $\theta_e = 4N_e\mu$ 反映的是整个物种，而不是任何一个亚群体。
- 样本合并自少数几个分化明显的亚群体时，基因树由各亚群体内部的簇和连接它们的长枝组成，长枝上的突变表现为中频变异。模拟表明，2 个亚群体、$M = 0.5$、各取 5 条序列时，$\mathrm{E}[\hat\theta_\pi]/\mathrm{E}[\hat\theta_W] \approx 1.10$，频率为 5 与 1 的位点数之比约为 0.55，而随机交配群体中为 0.2。这与 Day 045 的群体衰退相似，Tajima's D 趋于正值（Day 074）。
- 只从一个亚群体取样时，样本的逆瞬时溯祖速率（IICR，Day 045 第 4.2 节）不再恒定。10 个亚群体、$M = 1$ 时，同一亚群体中两条谱系的 IICR 由近期的 1 升至远古的约 18.5（以 $N$ 为单位，练习 2）。PSMC 会把这条曲线读作群体在近期缩小为远古的约 1/18，而模型中各亚群体的大小与迁移率始终不变（Mazet et al. 2016）。

---

## 2 群体分化：隔离与迁移

### 2.1 隔离模型

最简单的分化模型是**隔离模型**（isolation model）：大小为 $N_A$ 的祖先群体在 $\tau$ 代前分裂为群体 X 与 Y，此后不再交换基因。分别取自 X 与 Y 的两条谱系在分裂之前不能合并，进入祖先群体后平均还需 $2N_A$ 代，因此

$$\mathrm{E}[T_B] = \tau + 2N_A, \qquad d_{XY} = 2\mu(\tau + 2N_A),$$

其中 $d_{XY}$ 为两群体间每个位点的平均核苷酸差异。基因的分化时间因而系统地早于群体的分化时间，差值来自分化之前已存在的**祖先多态性**（ancestral polymorphism）。用 $d_{XY}/2\mu$ 估计群体分化时间会高估约 $2N_A$ 代；对 $N_A$ 较大的近缘群体，这一偏差可以超过分化时间本身（练习 3）。Nei 与 Li（1979）用群体内多样性校正这一偏差，提出**净核苷酸差异**（net nucleotide divergence）

$$d_a = d_{XY} - \frac{\pi_X + \pi_Y}{2},$$

祖先群体与现存群体的多样性相等时，$d_a = 2\mu\tau$。Takahata 与 Nei（1985）分析了这一估计量的方差，指出单个位点的随机性很大，要减小方差必须使用许多不连锁的位点。

按 Day 037 第 4 节的定义 $F_{ST} = 1 - \pi_W/\pi_B$，三个群体大小都为 $N$ 时，隔离模型给出 $F_{ST} = \tau/(\tau + 2N)$，分化程度取决于以 $2N$ 代计的分化时间。然而，同一个 $F_{ST}$ 也可以由迁移–漂变平衡产生：两个亚群体的岛屿模型中 $F_{ST} = 1/(1 + 2M)$。单凭 $F_{ST}$ 无法区分"不久前分开、此后隔离"与"长期分开、持续交流"这两种历史。

### 2.2 隔离–迁移模型

**隔离–迁移模型**（isolation with migration, IM）在分裂之后加入两个方向的迁移，参数包括两个现存群体与祖先群体的大小、分裂时间和迁移率。两种历史的差别体现在溯祖时间的分布上：严格隔离时，群体间谱系的合并都早于分裂时间；有迁移时，部分群体间的合并可以很晚。Nielsen 与 Wakeley（2001）用马尔可夫链蒙特卡罗方法在似然或贝叶斯框架下联合估计这些参数，并表明即使一个不重组的位点也可能提供检验持续迁移的统计效力。这类方法通常假定位点内无重组、位点之间相互独立、中性，且不存在未取样的其他群体；这些假定不成立时，迁移率与分裂时间的估计可能有偏，结果应结合模型检验与其他证据解读。

---

## 3 不完全谱系分选

### 3.1 三个物种

把群体换成物种，同样的逻辑解释了系统发育中**基因树**（gene tree，即某一位点的基因谱系）与**物种树**（species tree）的不一致。设物种树为 ((A, B), C)，A 与 B 在 $t_1$ 代前分化，三者的共同祖先在 $t_2$ 代前分化，A 与 B 的祖先物种大小为 $N$，内部枝长以溯祖单位计为 $T = (t_2 - t_1)/2N$。从三个物种各取一条谱系 a、b、c：a 与 b 在 $t_1$ 之前不能合并，在 A–B 祖先中合并的概率为 $1 - e^{-T}$，此时基因树与物种树一致；否则三条谱系一同进入三者的祖先，先合并的一对在三对中等概率地选取。于是

$$P_{\mathrm{con}} = 1 - \frac{2}{3}e^{-T}, \qquad P_{\mathrm{dis}} = \frac{1}{3}e^{-T},$$

其中 $P_{\mathrm{con}}$ 为基因树与物种树一致的概率，$P_{\mathrm{dis}}$ 为两种不一致拓扑各自的概率（Hudson 1983；Tajima 1983）。祖先群体中的谱系在相继的物种形成之间没有完成合并而造成的这种不一致，称为**不完全谱系分选**（incomplete lineage sorting, ILS）。

**表 1** 三个物种时基因树与物种树不一致的概率（$T$ 为以 $2N$ 代计的内部枝长）

| $T$ | 0.1 | 0.5 | 1 | 2 | 3 |
|---|---|---|---|---|---|
| 不一致的概率 | 0.603 | 0.404 | 0.245 | 0.090 | 0.033 |

由此可得三点。第一，ILS 取决于间隔与祖先有效大小之比，而不是间隔本身：同样相隔 10 万代，祖先大小为 1 万时 $T = 5$，不一致的概率不到 0.5%；为 10 万时 $T = 0.5$，概率达 40%。第二，$T \to 0$ 时三种拓扑趋于等概率；而且基因树与物种树不一致时，不一致的那一对谱系在三者的祖先中合并，溯祖时间早于 $t_2$。第三，只有 ILS 时，两种不一致拓扑的频率相等；系统性的不对称提示存在基因流等其他过程，这是 Day 086 中 ABBA–BABA 检验的出发点。

Pamilo 与 Nei（1988）把这一分析推广到四个与五个物种，指出物种树上只要有一段很短的内部枝，基因树就很可能与物种树不同，与树的其余部分无关；他们还认为，合并多个独立位点的信息比在一个位点上增加样本更有效。原因与 Day 044 相同：一个位点只有一棵谱系，增加样本只能更精确地确定这一棵树，不能消除它的随机性。若取出现最多的拓扑作为物种树，$T = 0.1$ 时需要约 290 个独立位点才能以 95% 的概率选对，$T = 0.5$ 时需要 19 个（练习 5）。物种更多时，多数票本身也可能失效：Degnan 与 Rosenberg（2006）证明，对于不对称的四物种树和所有五个及以上物种的物种树，存在一些枝长组合，使最可能出现的基因树与物种树不同，即出现**异常基因树**（anomalous gene tree）；此时位点越多，多数票越确定地选错。以物种树为参数、在其各分支上分别进行溯祖的**多物种溯祖**（multispecies coalescent, MSC）模型直接处理这类不一致（Rannala et al. 2020），Day 120–121 将详细讨论。

### 3.2 单系、并系与多系

每个物种取多条谱系时，可以按样本谱系的形状分类：两个物种的谱系各自构成单系群时称为**相互单系**（reciprocal monophyly）；只有一个物种为单系时为并系；两者都不是单系时为多系（定义见 Day 012）。分化刚发生时，各物种的谱系尚未在本物种内合并，样本谱系多为多系，随后依次变为并系与相互单系。Rosenberg（2003）计算了两个大小相同的物种中各种形状的概率：就两个物种的全部谱系而言，分化后多系最可能，约 1.30 个溯祖单位后并系最可能，约 1.665 个溯祖单位后相互单系才最可能（原文以单倍体群体大小 $N$ 表示，为约 $1.300N$ 与 $1.665N$ 代）。小样本更早呈现相互单系：每个物种取 2 条谱系时，0.59 个溯祖单位后相互单系即为最可能的形状（练习 6）。

因此，分化后的数个溯祖单位内，近缘物种在许多位点上并不相互单系，某一位点上相互单系与否不能单独作为物种地位的证据。线粒体 DNA 的有效大小只有常染色体的约 1/4（Day 031 第 3.5 节），谱系分选相应地快得多；同一对物种中，线粒体谱系可能已经相互单系，而多数核基因位点仍为并系或多系。

---

## 4 案例研究：人、黑猩猩与大猩猩基因组中的不完全谱系分选

**问题** 人与黑猩猩互为最近的现存亲属，大猩猩是二者之外最近的类群。两次物种形成相隔不远而祖先群体较大时，基因组中会有多大比例的位点呈现与物种树不同的谱系？这一比例又能告诉我们哪些关于祖先群体的信息？

**方法** Hobolth 等（2007）提出了**溯祖隐马尔可夫模型**（coalescent hidden Markov model, CoalHMM）。与 Day 045 的 PSMC 一样，它利用重组使局部谱系沿基因组变化这一事实，把每个位置的谱系作为隐状态：人与黑猩猩在二者的共同祖先中合并；拓扑与物种树相同，但合并发生在三者的共同祖先中；以及两种不一致的拓扑。由人、黑猩猩、大猩猩与猩猩的多序列比对，可以同时估计各状态的比例、物种形成时间与祖先有效大小。他们分析了 4 段共约 1.9 Mb 的常染色体比对，估计人–黑猩猩祖先的有效大小约为 65000（± 30000），三者祖先约为 45000（± 10000），并发现约一半人类基因组与黑猩猩的合并发生在与大猩猩的物种形成之后。Scally 等（2012）测定了西部低地大猩猩的基因组，比较了现存各大猿属的全基因组，并用 CoalHMM 推断每个位置的谱系。

**结果** 在约 30% 的基因组中，大猩猩与人或黑猩猩中的一方更接近，而不是人与黑猩猩彼此最接近；这种情况在编码基因附近较少，作者认为这表明选择在大猿演化中普遍存在。结合遗传与化石证据，作者把人–黑猩猩与人–黑猩猩–大猩猩的物种形成分别置于约 600 万年前与约 1000 万年前；考虑到突变率可能随时间变化，数据与 550 万–700 万年前和 850 万–1200 万年前的范围相容。

**意义** 第一，物种形成间隔较短而祖先群体较大时，ILS 是常态而不是例外：在这三个物种之间，约三成基因组的谱系与物种树不同，任何单个位点的基因树都可能给出错误的物种关系。第二，ILS 的比例本身携带信息。把 30% 全部归因于 ILS，由第 3.1 节得 $T \approx 0.80$；Hobolth 等的结果对应 $T = \ln 2 \approx 0.69$，预期的不一致比例约为 1/3，两者相近。$T$ 只约束间隔与祖先有效大小之比，换算为年份与个体数仍需突变率与世代时间（练习 4；Day 045 第 4.1 节）。第三，基因附近 ILS 较少，说明 ILS 的比例沿基因组变化。由第 3.1 节，ILS 的概率随局部有效大小减小而减小，而选择清除与背景选择会降低与之连锁的区域的有效大小（Day 052–053），这为作者关于选择的推断提供了一种机制上的解释。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 6 章 Neutral Diversity and Population Structure](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/06%3A_Neutral_Diversity_and_Population_Structure) | 重点读群体分裂模型下 $F_{ST}$ 随分化时间的变化、不完全谱系分选及其与基因流的区分，约 20 分钟 |
| 必读 | PGE 第 3.3 章，Rannala et al.（2020）：[The Multi-species Coalescent Model and Species Tree Inference](https://hal.archives-ouvertes.fr/hal-02535070/file/book_hyperef_v2_ISBN.pdf)（全书 PDF，CC BY-NC-ND 4.0） | 多物种溯祖模型的定义及其对祖先多态性与深度合并的处理，约 20 分钟 |
| 精读 | Scally et al.（2012）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3303130) | 大猩猩基因组；重点读不完全谱系分选与物种形成时间的部分 |
| 选读 | Hobolth et al.（2007）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1802818) | CoalHMM 的提出及其对人、黑猩猩与大猩猩的分析 |
| 选读 | Degnan & Rosenberg（2006）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1464820) | 异常基因树与多数票方法的不一致性 |
| 选读 | Nielsen & Wakeley（2001）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461674) | 隔离–迁移模型的马尔可夫链蒙特卡罗推断 |

---

## 思考与练习

1. **（推导与计算）** 散布期与收集期。(a) 某亚群体中有 $k$ 条样本谱系，设亚群体数目很大，迁出的谱系不会再遇到样本中的其他谱系。证明下一事件为合并的概率为 $(k-1)/(k-1+M)$，并证明取自同一亚群体的 $n$ 条谱系在散布期结束时剩下的谱系数的期望为 $\sum_{j=0}^{n-1} M/(M+j)$。(b) 求 $n = 10$，$M$ 为 0.1、1、10 时的数值，并解释。(c) 设 $N = 50$、$D = 100$、$m = 0.005$，求 $M$、以代计的 $\mathrm{E}[T_W]$ 与 $\mathrm{E}[T_B]$、$F_{ST} = 1 - \mathrm{E}[T_W]/\mathrm{E}[T_B]$，以及收集期的有效大小，并与个体总数比较。
2. **（计算）** 群体结构造成的"人口史"。从同一亚群体取两条谱系，状态分为"同一亚群体"与"不同亚群体"。(a) 写出两个状态之间的转移速率与合并速率，并验证 $\mathrm{E}[T_W] = D$。(b) IICR 定义为 $\Pr(T > t)/f(t)$，$f$ 为 $T$ 的密度。说明 IICR 在 $t = 0$ 时为 1，$t \to \infty$ 时趋于 $1/\lambda$，其中 $\lambda$ 为方程 $\lambda^{2} - [1 + M + M/(D-1)]\lambda + M/(D-1) = 0$ 的较小根。(c) $D = 10$ 时，求 $M$ 为 0.1、1、10 时 IICR 的远古极限，以及 $M = 1$ 时 $t$ 为 0.5、1、2、5 时的 IICR。若用 PSMC 的方式解读这些曲线，会得到什么结论？
3. **（计算）** 隔离模型与净分化。两个群体的核苷酸多样性为 $\pi_X = 0.0010$、$\pi_Y = 0.0008$，群体间平均差异 $d_{XY} = 0.0015$，每代每位点突变率 $\mu = 1.25 \times 10^{-8}$。设两群体分裂后完全隔离，祖先群体的多样性等于两现存群体多样性的均值。(a) 计算 $d_a$ 与分裂时间 $\tau$。(b) 计算平均的基因分化时间与 $N_A$，并与 $\tau$ 比较。(c) 计算 $F_{ST} = 1 - \bar\pi_W/d_{XY}$，$\bar\pi_W$ 为两群体内多样性的均值。(d) 两个亚群体的岛屿模型需要多大的 $Nm$ 才能产生同样的 $F_{ST}$？什么样的数据可以区分这两种历史？
4. **（推导与计算）** 三个物种的不完全谱系分选。(a) 推导 $P_{\mathrm{con}} = 1 - \tfrac{2}{3}e^{-T}$。(b) 若大猩猩与人或黑猩猩更接近的位点比例为 30%，且全部来自 ILS，求 $T$。(c) 设两次物种形成相隔 400 万年（600 万与 1000 万年前）、世代时间 25 年，估计人–黑猩猩祖先的有效大小；若按第 4 节所述的两个区间，间隔取 150 万年或 650 万年，估计值如何变化？(d) Hobolth 等（2007）发现约一半基因组中人与黑猩猩在二者的共同祖先中合并。这对应多大的 $T$ 与不一致比例？取其人–黑猩猩祖先有效大小 65000、世代时间 25 年，两次物种形成约相隔多少年？
5. **（计算）** 多个位点与多数票。三个物种，每个位点每个物种取一条谱系，各位点的谱系相互独立。(a) 分别求 $T$ 为 0.1、0.5、1 时一致拓扑与每种不一致拓扑的概率。(b) 以"一致拓扑的出现次数严格多于另两种"为选对，求以至少 95% 的概率选对所需的最少位点数。(c) 为什么在一个位点上增加每个物种的样本数不能代替增加位点？(d) 物种更多时，为什么增加位点也不能保证多数票选对？
6. **（推导与讨论）** 单系、并系与多系。两个物种大小相同，在 $T$ 个溯祖单位前分化，每个物种取 2 条谱系。(a) 记 $p = e^{-T}$、$q = 1 - p$，证明相互单系、并系与多系的概率分别为 $q^{2} + \tfrac{2}{3}qp + \tfrac{1}{9}p^{2}$、$\tfrac{4}{3}qp + \tfrac{2}{9}p^{2}$ 与 $\tfrac{2}{3}p^{2}$。(b) 计算 $T$ 为 0、0.5、1、2 时的数值，以及并系超过多系、相互单系超过并系的时刻。(c) 与 Rosenberg（2003）关于全部谱系的结果比较，解释差别；为什么不能把某一位点上相互单系与否单独作为物种地位的证据？

<details>
<summary>答案要点</summary>

1. (a) 合并速率为 $\binom{k}{2} = k(k-1)/2$，迁出速率为 $kM/2$，相除即得。记 $S_k$ 为从 $k$ 条谱系出发、散布期结束时剩下的谱系数的期望，$S_1 = 1$。下一事件为合并时，亚群体中剩 $k - 1$ 条；为迁出时，一条谱系离开，其余 $k - 1$ 条留下。故 $S_k = S_{k-1} + M/(k-1+M)$，递推得 $S_n = \sum_{j=0}^{n-1} M/(M+j)$。(b) 依次为 1.27、2.93、7.19：迁移弱时样本几乎全部在本地合并为一条谱系，迁移强时多数谱系在合并之前就已散开。(c) $M = 4 \times 50 \times 0.005 = 1$；$\mathrm{E}[T_W] = 2ND = 10000$ 代，$\mathrm{E}[T_B] = 10000 + 99/(2 \times 0.005) = 19900$ 代，$F_{ST} = 0.497$（无限岛屿近似为 0.5）。收集期中每对谱系的合并速率为 $M/[(D-1)(1+M)]$，平均需 $(D-1)(1+M)/M = 198$ 个单位，即 19800 代，相当于 $N_e = 9900$，接近 $ND/(1 - F_{ST}) = 10000$，约为个体总数 5000 的 2 倍。
2. (a) 同一亚群体时以速率 1 合并、以速率 $M$ 分开；不同亚群体时以速率 $M/(D-1)$ 回到同一亚群体。由 $\mathrm{E}[T_S](1 + M) = 1 + M\,\mathrm{E}[T_D]$ 与 $\mathrm{E}[T_D] = (D-1)/M + \mathrm{E}[T_S]$ 得 $\mathrm{E}[T_S] = D$（Day 036 练习 4）。(b) $t = 0$ 时两条谱系必在同一亚群体，瞬时合并速率为 1，故 IICR 为 1。$t$ 很大时，尚未合并的谱系对的状态分布趋于稳定，未合并概率按速率矩阵中较慢的特征速率衰减，条件合并速率也趋于这一速率；它满足所给的特征方程。(c) 远古极限：$M = 0.1$ 时约 99.1，$M = 1$ 时约 18.5，$M = 10$ 时约 10.8（以 $N$ 为单位）；$M = 1$ 时，IICR 在 $t$ 为 0.5、1、2、5 时依次约为 1.8、3.7、11.6、18.5（代码计算）。按 PSMC 的方式解读，$M = 1$ 的曲线表示群体在近期从约 $18.5N$ 缩小到 $N$。实际上各亚群体的大小与迁移率都不变：远古的平台反映整个结构化群体的合并速率，近期的低值反映本地亚群体的大小。迁移越强，平台越接近个体总数 $10N$，曲线也越早进入平台。
3. (a) $d_a = 0.0015 - 0.0009 = 0.0006$，$\tau = d_a/2\mu = 24000$ 代。(b) $d_{XY}/2\mu = 60000$ 代，$2N_A = 60000 - 24000 = 36000$，$N_A = 18000$；若直接用 $d_{XY}$ 估计分裂时间，会把 24000 代高估为 60000 代。(c) $F_{ST} = 1 - 0.0009/0.0015 = 0.4$。(d) 两个亚群体时 $F_{ST} = 1/(1 + 2M)$，$F_{ST} = 0.4$ 对应 $M = 0.75$，即 $Nm \approx 0.19$。两种历史的差别在于溯祖时间的分布：严格隔离时，任何位点上群体间谱系的合并都早于 $\tau$，持续迁移则会产生晚近的群体间合并。比较许多独立位点上溯祖时间的分布，或用 IM 模型做似然推断（Nielsen & Wakeley 2001），都利用了这一差别。
4. (a) a 与 b 在长为 $T$ 的内部枝上合并的概率为 $1 - e^{-T}$；未合并时三条谱系进入三者的祖先，三对之一先合并的概率各为 1/3，其中只有 a–b 先合并的情形与物种树一致。故 $P_{\mathrm{con}} = 1 - e^{-T} + e^{-T}/3 = 1 - \tfrac{2}{3}e^{-T}$。(b) $\tfrac{2}{3}e^{-T} = 0.3$，$T = -\ln 0.45 \approx 0.80$。(c) 400 万年为 16 万代，$N = 160000/(2 \times 0.80) \approx 1.0 \times 10^{5}$；间隔为 150 万年与 650 万年时分别约为 $3.8 \times 10^{4}$ 与 $1.6 \times 10^{5}$。(d) $1 - e^{-T} = 0.5$，$T = \ln 2 \approx 0.69$，不一致比例为 $\tfrac{2}{3} \times 0.5 = 1/3$；间隔约为 $2 \times 65000 \times 0.69 \approx 9.0 \times 10^{4}$ 代，约 225 万年。两项研究的数据与标定不同，但都说明 ILS 的比例只约束间隔与祖先有效大小之比，换算为年份与个体数的不确定性主要来自突变率与世代时间。
5. (a) $T = 0.1$：0.397 与 0.302；$T = 0.5$：0.596 与 0.202；$T = 1$：0.755 与 0.123。(b) 按三项分布精确计算，最少需要 291、19 与 7 个位点（对应概率 0.950、0.952、0.954），蒙特卡罗模拟结果一致；$T = 0.1$ 时 10 个位点只有 0.42 的概率选对，50 个位点也只有 0.64。(c) 一个位点只有一棵谱系；更多样本只能更精确地确定这一棵树，不能消除它在祖先群体中的随机性。独立位点提供独立的谱系，这与 Day 044 关于"多测位点"的结论相同（Pamilo & Nei 1988）。(d) 对于四个及以上物种的某些物种树与枝长，最可能的基因树并不是与物种树一致的那一棵（Degnan & Rosenberg 2006）；位点越多，多数票越确定地收敛到这棵异常基因树。需要在多物种溯祖模型中综合各位点的信息（Day 121）。
6. (a) 每个物种的谱系对在分化前合并的概率为 $q$。两对都已合并（$q^{2}$）：相互单系。只有一对合并（$2qp$）：祖先中有三条谱系，未合并的一对先合并（1/3）为相互单系，否则（2/3）为并系。两对都未合并（$p^{2}$）：四条谱系中先合并的是同种一对的概率为 1/3，此后剩下的同种一对在三条谱系中先合并的概率为 1/3，故相互单系为 1/9、并系为 2/9；先合并的是异种一对（2/3）则为多系。(b) $T = 0$：0.111、0.222、0.667；$T = 0.5$：0.355、0.400、0.245；$T = 1$：0.570、0.340、0.090；$T = 2$：0.828、0.160、0.012。并系在 $T = \ln(4/3) \approx 0.29$ 后超过多系，相互单系在 $T = \ln[(4 + \sqrt{2})/3] \approx 0.59$ 后超过并系。(c) 样本越大，越可能包含尚未在本物种内合并的谱系，达到相互单系所需的时间越长。数值计算表明，每个物种取 10 条谱系时两个时刻约为 1.10 与 1.46，取 40 条时约为 1.25 与 1.62，逐渐接近 Rosenberg（2003）对全部谱系给出的 1.30 与 1.665。分化后数个溯祖单位内，单个位点的形状高度随机：小样本可能显示相互单系而整个物种并非如此；反之，未达到相互单系也不说明两者不是不同的物种。可靠的推断需要许多独立位点，并以多物种溯祖模型为框架（Day 121）。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 结构化溯祖 | structured coalescent | 样本谱系在亚群体之间迁移、只在同一亚群体内合并的溯祖过程，是 Kingman 溯祖在有群体结构时的推广 |
| 反向迁移率 | backward migration rate | 某亚群体当前的基因拷贝中上一代来自另一亚群体的比例；决定结构化溯祖中谱系的移动 |
| 散布期 | scattering phase | 亚群体很多时，取自同一亚群体的谱系在本地合并或迁出、直到剩余谱系分处不同亚群体的短暂阶段 |
| 收集期 | collecting phase | 散布期之后，分处不同亚群体的谱系逐渐相遇并合并的漫长阶段，近似为有效大小较大的 Kingman 溯祖 |
| 隔离模型 | isolation model | 祖先群体在某一时刻分裂为此后不再交换基因的群体的模型 |
| 隔离–迁移模型 | isolation with migration (IM) model | 群体分裂后仍持续交换迁移者的模型，参数包括现存与祖先群体的大小、分裂时间与迁移率 |
| 祖先多态性 | ancestral polymorphism | 群体或物种分化之前已存在于祖先群体中的多态性；使基因的分化时间早于群体的分化时间 |
| 净核苷酸差异 | net nucleotide divergence | 群体间平均核苷酸差异减去两群体内多样性的均值，用于估计分化以来积累的差异 |
| 物种树 | species tree | 物种分化的顺序与时间；各位点的基因树在其内部演化 |
| 不完全谱系分选 | incomplete lineage sorting (ILS) | 祖先群体中的谱系在相继的物种形成之间未能合并，使基因树与物种树拓扑不同的现象 |
| 多物种溯祖 | multispecies coalescent (MSC) | 以物种树为参数、在其各分支上分别进行溯祖，描述基因树在物种树内的分布的模型 |
| 异常基因树 | anomalous gene tree | 出现概率高于与物种树一致的拓扑的基因树；在不对称的四物种树及所有五个以上物种的物种树中，部分枝长组合下出现 |
| 相互单系 | reciprocal monophyly | 两个物种的样本谱系各自构成单系群 |
| 溯祖隐马尔可夫模型 | coalescent hidden Markov model (CoalHMM) | 把沿基因组比对变化的局部谱系作为隐状态，估计物种形成时间与祖先有效大小的方法 |

---

## 参考文献

- Degnan, J. H., & Rosenberg, N. A. (2006). Discordance of species trees with their most likely gene trees. *PLoS Genetics, 2*(5), e68. https://doi.org/10.1371/journal.pgen.0020068 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1464820)］
- Hobolth, A., Christensen, O. F., Mailund, T., & Schierup, M. H. (2007). Genomic relationships and speciation times of human, chimpanzee, and gorilla inferred from a coalescent hidden Markov model. *PLoS Genetics, 3*(2), e7. https://doi.org/10.1371/journal.pgen.0030007 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1802818)］
- Hudson, R. R. (1983). Testing the constant-rate neutral allele model with protein sequence data. *Evolution, 37*(1), 203–217. https://doi.org/10.1111/j.1558-5646.1983.tb05528.x
- Mazet, O., Rodríguez, W., Grusea, S., Boitard, S., & Chikhi, L. (2016). On the importance of being structured: Instantaneous coalescence rates and human evolution—lessons for ancestral population size inference? *Heredity, 116*(4), 362–371. https://doi.org/10.1038/hdy.2015.104 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4806692)］
- Nei, M., & Li, W.-H. (1979). Mathematical model for studying genetic variation in terms of restriction endonucleases. *Proceedings of the National Academy of Sciences of the United States of America, 76*(10), 5269–5273. https://doi.org/10.1073/pnas.76.10.5269 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC413122)］
- Nielsen, R., & Wakeley, J. (2001). Distinguishing migration from isolation: A Markov chain Monte Carlo approach. *Genetics, 158*(2), 885–896. https://doi.org/10.1093/genetics/158.2.885 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461674)］
- Notohara, M. (1990). The coalescent and the genealogical process in geographically structured population. *Journal of Mathematical Biology, 29*(1), 59–75. https://doi.org/10.1007/BF00173909
- Pamilo, P., & Nei, M. (1988). Relationships between gene trees and species trees. *Molecular Biology and Evolution, 5*(5), 568–583. https://doi.org/10.1093/oxfordjournals.molbev.a040517
- Rannala, B., Edwards, S. V., Leaché, A., & Yang, Z. (2020). The multi-species coalescent model and species tree inference. In C. Scornavacca, F. Delsuc, & N. Galtier (Eds.), *Phylogenetics in the genomic era* (pp. 3.3:1–3.3:21). No commercial publisher, Authors open access book. https://hal.archives-ouvertes.fr/hal-02535070/file/book_hyperef_v2_ISBN.pdf
- Rosenberg, N. A. (2003). The shapes of neutral gene genealogies in two species: Probabilities of monophyly, paraphyly, and polyphyly in a coalescent model. *Evolution, 57*(7), 1465–1477. https://doi.org/10.1554/03-012
- Scally, A., Dutheil, J. Y., Hillier, L. W., Jordan, G. E., Goodhead, I., Herrero, J., Hobolth, A., Lappalainen, T., Mailund, T., Marques-Bonet, T., McCarthy, S., Montgomery, S. H., Schwalie, P. C., Tang, Y. A., Ward, M. C., Xue, Y., Yngvadottir, B., Alkan, C., Andersen, L. N., … Durbin, R. (2012). Insights into hominid evolution from the gorilla genome sequence. *Nature, 483*(7388), 169–175. https://doi.org/10.1038/nature10842 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3303130)］
- Strobeck, C. (1987). Average number of nucleotide differences in a sample from a single subpopulation: A test for population subdivision. *Genetics, 117*(1), 149–153. https://doi.org/10.1093/genetics/117.1.149 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203183)］
- Tajima, F. (1983). Evolutionary relationship of DNA sequences in finite populations. *Genetics, 105*(2), 437–460. https://doi.org/10.1093/genetics/105.2.437 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202167)］
- Takahata, N., & Nei, M. (1985). Gene genealogy and variance of interpopulational nucleotide differences. *Genetics, 110*(2), 325–344. https://doi.org/10.1093/genetics/110.2.325 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202567)］
- Wakeley, J. (1999). Nonequilibrium migration in human history. *Genetics, 153*(4), 1863–1871. https://doi.org/10.1093/genetics/153.4.1863

**网络资源**（访问日期 2026-12-18）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 6 Neutral diversity and population structure. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/06%3A_Neutral_Diversity_and_Population_Structure

---

**上一讲** [Day 045 · 溯祖 III：人口历史与位点频谱（SFS）](day045-demography-site-frequency-spectrum.md) ｜ **下一讲** [Day 047 · 带重组的溯祖：ARG 与树序列](day047-coalescent-recombination-arg-tree-sequences.md)
