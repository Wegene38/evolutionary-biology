# Day 033 · 突变–漂变平衡与中性多样性

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 5 周 遗传漂变与有效群体大小 ｜ **发布日期** 2026-12-05 ｜ **建议用时** 约 110 分钟（讲义 45′ · 主读 35′ · 练习 30′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*（中性多样性部分）；Holsinger 讲义 *Mutation, Migration, and Genetic Drift*
> **关键词** mutation–drift equilibrium · infinite alleles model · identity in state · population mutation rate · expected heterozygosity · effective number of alleles · Ewens sampling formula · sufficient statistic · Ewens–Watterson test · infinite sites model · nucleotide diversity · stepwise mutation model

## 学习目标

完成本讲后，应能够：

1. 写出无限等位基因模型下状态相同概率的递推式，推导平衡杂合度 $\theta/(1 + \theta)$ 与有效等位基因数 $1 + \theta$；
2. 估算群体趋向平衡所需的时间，解释瓶颈之后多样性为何恢复缓慢；
3. 说明 Ewens 抽样公式的含义、样本中等位基因数的期望，以及"等位基因数是 $\theta$ 的充分统计量"的推论；
4. 由两条谱系的溯祖论证推导无限位点模型下核苷酸多样性的期望，并据此由多样性估计 $N_e$；
5. 比较无限等位基因模型与逐步突变模型，并用 Ewens–Watterson 检验的思路解读 HLA 位点的等位基因频率分布。

---

## 1 两种相反的力量

Day 030 表明，没有新变异输入时，杂合度每代按 $1/2N_e$ 的比例丢失，所有变异终将消失。突变则不断引入新的变异。二者相互抵消时，群体达到**突变–漂变平衡**（mutation–drift equilibrium）：中性多样性围绕一个稳定的期望值波动。本讲将看到，这个期望值只取决于一个复合参数，即**群体突变率**（population mutation rate）

$$\theta = 4N_e\mu,$$

其中 $\mu$ 为每个基因拷贝每代的中性突变率，可以按整个位点计，也可以按单个核苷酸位点计。在中性条件下，观察到的多样性因而同时反映了 $N_e$ 与 $\mu$。实际多样性与中性期望之间的偏离，是此后检测选择与人口历史的出发点（Day 044–045、Day 052–054、Day 074）。

平衡多样性的具体形式还取决于突变如何改变等位基因的状态，而这又取决于数据类型：等位酶以电泳迁移率区分等位基因，微卫星以重复次数区分，DNA 序列则以核苷酸区分。下面依次讨论三种突变模型。

---

## 2 无限等位基因模型

### 2.1 模型与递推

Kimura 与 Crow（1964）提出的**无限等位基因模型**（infinite alleles model, IAM）假定：每次突变都产生一个群体中从未出现过的新等位基因。于是，两个基因拷贝属于同一等位基因，当且仅当自它们的共同祖先以来，两条谱系上都没有发生突变。

这里需要区分两种"相同"。Day 030 的同源相同（IBD）指两个拷贝来自同一个祖先拷贝；本讲关心的是**状态相同**（identity in state），即两个拷贝属于同一等位基因。记 $F_t$ 为第 $t$ 代随机抽取的两个不同拷贝状态相同的概率（纯合度）。沿用 Day 030 的"挑选亲本"论证，两个拷贝以 $1/2N_e$ 的概率来自上一代的同一拷贝，否则以 $F_t$ 的概率状态相同；此外还要求这一代中两个拷贝都没有突变：

$$F_{t+1} = \left[\frac{1}{2N_e} + \left(1 - \frac{1}{2N_e}\right)F_t\right](1 - \mu)^{2}.$$

### 2.2 平衡杂合度与有效等位基因数

令 $F_{t+1} = F_t = \hat F$，解得

$$\hat F = \frac{(1 - \mu)^{2}}{2N_e - (2N_e - 1)(1 - \mu)^{2}} \approx \frac{1}{1 + 4N_e\mu} = \frac{1}{1 + \theta}, \qquad \hat H = 1 - \hat F \approx \frac{\theta}{1 + \theta}.$$

这一近似相当于在递推式中略去 $\mu^{2}$ 与 $\mu/N_e$ 量级的项。$\theta$ 为 0.1、1 与 10 时，平衡杂合度分别约为 0.091、0.5 与 0.909。$\theta$ 很小时 $\hat H \approx \theta$，杂合度与 $N_e$ 成正比；$\theta$ 较大时杂合度趋于饱和。例如，设某位点的突变率为 $10^{-5}$，$N_e = 5000$ 时 $\theta = 0.2$，$\hat H \approx 0.167$；$N_e = 5 \times 10^{5}$ 时 $\theta = 20$，$\hat H \approx 0.952$。$N_e$ 相差 100 倍，杂合度只相差约 5.7 倍（练习 1）。多样性与群体大小之间的定量关系，Day 054 还将专门讨论。

Kimura 与 Crow（1964）用**有效等位基因数**（effective number of alleles）表述这一结果：$n_e = 1/\hat F \approx 1 + \theta$，即能产生同样纯合度的、频率相等的等位基因的数目。群体中实际的等位基因数通常远多于 $n_e$，因为其中许多等位基因很稀有，对纯合度几乎没有贡献（第 3.1 节）。

### 2.3 趋向平衡的速度

由递推式，$F_t$ 与平衡值之差每代乘以 $(1 - 1/2N_e)(1 - \mu)^{2}$，即以约 $1/2N_e + 2\mu$ 的速率衰减。$N_e = 10^{4}$、$\mu = 10^{-5}$ 时，这一速率为 $7 \times 10^{-5}$ 每代，半衰期约 9900 代。设一次瓶颈使杂合度从平衡值 0.286 降至 0.1，即使群体随后恢复到原来的大小，杂合度回升到 0.25 也需要约 23,600 代（代码验算）。相比之下，Day 031 的瓶颈只用几代就造成了损失。多样性丢失得快、恢复得慢，过去的瓶颈因而会在多样性中留下长期的印记。按单个核苷酸位点计，$\mu$ 约在 $10^{-8}$ 的量级（人类约为 $1.2 \times 10^{-8}$，Day 016），衰减速率几乎完全由 $1/2N_e$ 决定，趋向平衡的时间尺度约为 $2N_e$ 代。真实群体未必处于平衡，以平衡公式解释多样性时需要注意这一点（Day 045）。

---

## 3 Ewens 抽样公式

### 3.1 样本中的等位基因数

实际数据是样本。设从处于平衡的无限等位基因群体中随机抽取 $n$ 个基因，记 $K_n$ 为样本中不同等位基因的数目。Ewens（1972）给出了样本中等位基因构成的完整概率分布。它有一个等价的逐个抽样描述：依次考察样本中的基因，第 $i + 1$ 个基因属于前 $i$ 个基因中未出现过的新等位基因的概率为 $\theta/(\theta + i)$；否则，它属于已出现的某一等位基因，概率与该等位基因已有的拷贝数成正比。由此得到

$$E[K_n] = \sum_{i=0}^{n-1}\frac{\theta}{\theta + i}.$$

$n$ 较大时，$E[K_n]$ 近似为 $\theta\ln n$，只随样本量的对数增长。$n = 100$ 时，$\theta$ 为 0.5、1、5、10 对应的 $E[K_n]$ 依次约为 3.3、5.2、15.7 与 24.4；$\theta = 1$ 时，把样本量增加到 1000，期望也只增加到约 7.5（练习 3）。对照第 2.2 节，$\theta = 1$ 时有效等位基因数只有 2，而 100 个基因的样本中平均有 5.2 个等位基因：多出来的主要是稀有等位基因。

### 3.2 抽样公式与充分统计量

记 $a_j$ 为样本中恰好出现 $j$ 次的等位基因的数目，于是 $\sum_j j\,a_j = n$，$\sum_j a_j = K_n$。**Ewens 抽样公式**（Ewens sampling formula）为

$$P(a_1, \dots, a_n) = \frac{n!}{\theta(\theta + 1)\cdots(\theta + n - 1)}\prod_{j=1}^{n}\frac{(\theta/j)^{a_j}}{a_j!}.$$

$\theta$ 在式中只以 $\theta^{K_n}$ 与分母的形式出现。因此，在给定 $K_n$ 的条件下，等位基因构成的分布与 $\theta$ 无关。换言之，$K_n$ 是 $\theta$ 的**充分统计量**（sufficient statistic）：关于 $\theta$ 的信息全部包含在等位基因的数目中，各等位基因的频率不再提供额外信息。$\theta$ 的最大似然估计就是使 $E[K_n]$ 等于观察值的解，例如 $n = 50$、$K_n = 8$ 时，$\hat\theta \approx 2.44$。

这一性质还给出了一个中性检验。既然在给定 $n$ 与 $K_n$ 时频率构成的分布与 $\theta$ 无关，就可以把观察到的构成与这一条件分布比较，而不必知道 $\theta$。Watterson（1978）以样本纯合度 $\hat F = \sum_i \hat p_i^{2}$ 为统计量，给出了中性零假设下的显著性界值；这一检验通常称为 **Ewens–Watterson 检验**（Ewens–Watterson test）。若频率分布比中性预期更均匀（$\hat F$ 偏低），提示平衡选择；若更偏斜，即一个常见等位基因加上许多稀有等位基因（$\hat F$ 偏高），则可能反映群体扩张或对弱有害等位基因的净化选择。人口历史也会产生类似的信号：瓶颈优先清除稀有等位基因（Day 031），会使频率分布显得更均匀。

---

## 4 无限位点模型与核苷酸多样性

### 4.1 模型

对 DNA 序列，自然的单位是核苷酸位点。每个位点的突变率很低，在一段序列中，两次突变落在同一位点上的情况很少见。**无限位点模型**（infinite sites model）因而假定，每次新突变都发生在当时不处于多态的位点上。于是每个多态位点只有两种状态，两条序列之间的每一处差异都记录了一次突变。

### 4.2 核苷酸多样性的期望

**核苷酸多样性**（nucleotide diversity）$\pi$ 是随机抽取的两条序列之间每个位点的平均差异数。它的期望可以由溯祖论证得到。向过去追溯，两条序列的谱系每代以 $1/2N_e$ 的概率合并（Day 030），平均经过 $2N_e$ 代到达共同祖先；在这段时间里，两条分支上的每个位点各以每代 $\mu$ 的速率积累突变，于是

$$E[\pi] = 2\mu \times 2N_e = 4N_e\mu = \theta,$$

此处 $\theta$ 按单个位点计。与第 2 节比较：若把单个位点按无限等位基因模型处理，其杂合度为 $\theta/(1 + \theta)$，在 $\theta \ll 1$ 时与 $\theta$ 几乎相同；无限位点模型正是以每个位点的 $\theta$ 很小为前提的。若把一段不重组的 $L$ 个位点的序列整体看作一个"等位基因"，它就服从 $\theta_L = 4N_e\mu L$ 的无限等位基因模型。设每个位点的 $\theta = 0.001$、$L = 1000$，则 $\theta_L = 1$，单倍型杂合度约为 0.5，而每个位点的杂合度只有约 0.001。"多样性"的大小因而取决于所用的单位。

由 $\pi$ 与 $\mu$ 可以估计 $N_e$：$\hat N_e = \pi/4\mu$。设 $\pi = 0.001$、$\mu = 1.25 \times 10^{-8}$（均为假设值），则 $\hat N_e = 20{,}000$。这一估计的含义需要谨慎理解：它是溯祖时间尺度上的长期平均（Day 031），依赖于突变率估计的准确性（Day 016），还会受到连锁选择的影响（Day 052–053）。由多态位点数估计 $\theta$ 的 Watterson 估计量，以及两类估计量的比较，将在 Day 044 与 Day 074 讨论。

---

## 5 逐步突变模型

Ohta 与 Kimura（1973）为电泳可检测的等位基因提出了另一种突变模型：等位基因的状态以整数表示，每次突变使状态向上或向下改变一步。这一模型称为**逐步突变模型**（stepwise mutation model, SMM），现在常用于微卫星：微卫星的等位基因以重复次数区分，突变通常使重复数增加或减少少数几个单位。与无限等位基因模型不同，逐步突变可以重新产生群体中已有的状态，两个状态相同的拷贝未必来自同一祖先拷贝。因此，在同样的 $\theta$ 下，逐步突变模型的平衡杂合度较低：其有效等位基因数为 $\sqrt{1 + 2\theta}$，即 $\sqrt{1 + 8N_e\mu}$，而不是 $1 + \theta$（Ohta & Kimura 1973）。

$\theta$ 较小时，两种模型的差别不大：$\theta = 0.4$ 时，平衡杂合度分别为 0.286 与 0.255。$\theta$ 较大时差别明显：$\theta = 5$ 时分别为 0.833 与 0.698，Wright–Fisher 模拟分别得到 0.835 与 0.692（代码验算）。若对微卫星数据套用无限等位基因模型，由杂合度反推的 $\theta$ 与 $N_e$ 会明显偏低（练习 5）。由杂合度估计 $\theta$，必须说明所用的突变模型。

---

## 6 案例研究：HLA 位点的 Ewens–Watterson 检验

**问题** Day 027 指出，主要组织相容性复合体（MHC）高度多态，常被认为受到病原体介导的平衡选择。人类的 MHC 称为 HLA。HLA 位点的等位基因频率分布，与中性突变–漂变平衡的预期是否一致？

**方法** Hedrick 与 Thomson（1983）分析了 22 个人群中 HLA-A 与 HLA-B 两个位点的等位基因频率数据，共 44 个"位点–人群"组合。他们以 Ewens 抽样理论为零模型，在给定样本量与等位基因数的条件下，比较观察到的纯合度与中性预期（第 3.2 节）。

**结果** 在 44 个组合中，有 25 个的纯合度显著低于中性预期，即等位基因频率比中性预期更均匀。作者考察了可能影响纯合度的若干因素，认为只有对称的平衡选择与这些数据相符（Hedrick & Thomson 1983）。

**意义** 第一，这项研究展示了 Ewens 抽样理论作为零模型的用法：以等位基因数为条件，检验不再依赖于未知的 $\theta$。第二，结果与 Day 027 关于 MHC 平衡选择的讨论一致；杂合子优势与负频率依赖选择都会使频率分布更均匀，仅凭频率分布难以区分二者。第三，检验的零模型假定群体处于平衡、随机交配，突变符合无限等位基因模型。近期的瓶颈会清除稀有等位基因，人群混合也可能改变频率分布，二者都可能在没有选择的情况下降低纯合度；等位基因的分型分辨率则会影响等位基因数本身。由于人口历史作用于全基因组，而选择只作用于特定位点，把 HLA 与同一人群中的其他位点作比较，是区分这两类解释的基本思路。此外，同一人群的两个位点、共享历史的不同人群，都不是相互独立的检验。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 中性多样性的部分，可与本讲第 2 节与第 4 节对照，约 20 分钟 |
| 必读 | Holsinger，[*Mutation, Migration, and Genetic Drift*](https://darwin.eeb.uconn.edu/eeb348-notes/mutation-drift.html)（UConn EEB 348 讲义） | 突变与漂变共同作用的部分，约 15 分钟 |
| 精读 | Kimura & Crow（1964）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210609) | 无限等位基因模型与有效等位基因数 |
| 选读 | Hedrick & Thomson（1983）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202087) | 案例研究原文 |

---

## 思考与练习

1. **（计算）** 设某位点每代的中性突变率为 $\mu = 10^{-5}$。(a) 分别计算 $N_e = 5000$ 与 $N_e = 5 \times 10^{5}$ 时的 $\theta$、平衡杂合度与有效等位基因数，并用精确式验证近似式。(b) $N_e$ 相差 100 倍时，杂合度相差多少倍？(c) 解释杂合度为什么会饱和。
2. **（推导与计算）** (a) 由递推式推导平衡纯合度的精确式与近似式。(b) 证明 $F_t$ 与平衡值之差按 $(1 - 1/2N_e)(1 - \mu)^{2}$ 的比例逐代缩小。(c) 对 $N_e = 10^{4}$、$\mu = 10^{-5}$，计算半衰期；若一次瓶颈使杂合度降至 0.1，群体恢复原有大小后，杂合度回升到 0.25 需要多少代？(d) 若 $\mu = 10^{-8}$，半衰期是多少？由此说明按位点计的多样性趋向平衡的时间尺度。
3. **（计算）** (a) 计算 $n = 100$ 时 $\theta = 0.5$、1、5、10 的 $E[K_n]$，以及 $n = 1000$、$\theta = 1$ 时的 $E[K_n]$。(b) 求 $n = 50$、$K_n = 8$ 时 $\theta$ 的最大似然估计。(c) 用第 3.1 节的逐个抽样描述模拟 $n = 100$、$K_n = 5$ 条件下纯合度的零分布，并评价两组观察计数：(30, 25, 20, 15, 10) 与 (90, 4, 3, 2, 1)。(d) 哪些过程可能产生这两种模式？
4. **（推导与计算）** (a) 用两条谱系的溯祖论证推导 $E[\pi] = 4N_e\mu$。(b) 设 $\pi = 0.001$、$\mu = 1.25 \times 10^{-8}$，估计 $N_e$；两条长 10 kb 的序列之间平均有多少处差异？(c) 对一段 1 kb、不重组的序列，计算 $\theta_L$ 与单倍型杂合度，并与每个位点的杂合度比较。(d) 列出由 $\pi$ 估计的 $N_e$ 与普查大小或时间法估计的 $N_e$（Day 031）不一致的可能原因。
5. **（计算）** (a) $\theta = 5$ 时，分别按无限等位基因模型与逐步突变模型计算平衡杂合度。(b) 若某微卫星位点的观察杂合度为 0.698，按无限等位基因模型反推的 $\theta$ 是多少？与逐步突变模型下的 $\theta$ 相比偏差多大？(c) $\theta = 0.4$ 时两种模型的差别有多大？
6. **（文献评论）** 关于 Hedrick 与 Thomson（1983）：(a) 为什么要以样本量与等位基因数为条件进行检验？(b) 为什么频率分布"过于均匀"提示平衡选择？它能否区分杂合子优势与负频率依赖选择？(c) 有哪些非选择的解释？如何区分？(d) 为什么 44 个组合不能当作 44 个独立的检验？

<details>
<summary>答案要点</summary>

1. (a) $N_e = 5000$：$\theta = 0.2$，$\hat H \approx 0.167$，$n_e \approx 1.2$；$N_e = 5 \times 10^{5}$：$\theta = 20$，$\hat H \approx 0.952$，$n_e \approx 21$；精确式在给出的精度内与近似式相同（代码验算）。(b) 约 5.7 倍。(c) 杂合度是两个拷贝不同的概率，上限为 1；$\theta$ 很大时，几乎任意两个拷贝都属于不同的等位基因，再增加 $N_e$ 也只能使杂合度略有提高。
2. (a) 令 $F_{t+1} = F_t = \hat F$，整理得 $\hat F[1 - (1 - 1/2N_e)(1 - \mu)^{2}] = (1 - \mu)^{2}/2N_e$，即正文的精确式；略去 $\mu^{2}$ 与 $\mu/N_e$ 量级的项，得 $\hat F \approx (1/2N_e)/(1/2N_e + 2\mu) = 1/(1 + 4N_e\mu)$。(b) 递推式两边减去平衡式即得。(c) 衰减速率约为 $7 \times 10^{-5}$ 每代，半衰期约 9900 代；平衡杂合度为 0.286，杂合度从 0.1 回升到 0.25 约需 23,600 代。(d) 半衰期约 13,900 代，约为 $1.39N_e$；趋向平衡的时间尺度由 $2N_e$ 决定（代码验算）。
3. (a) 约 3.28、5.19、15.72、24.44；$n = 1000$、$\theta = 1$ 时约为 7.49，而 $\theta\ln n \approx 6.91$。(b) $\hat\theta \approx 2.44$。(c) 以 $K_n = 5$ 为条件，取对应的 $\hat\theta \approx 0.95$ 模拟（条件分布与 $\theta$ 无关），纯合度零分布的中位数约 0.45，95% 区间约为 0.27–0.85。第一组 $\hat F = 0.225$，零分布中不大于它的概率约为 0.002，频率显著过于均匀；第二组 $\hat F = 0.813$，不小于它的概率约为 0.05，处于偏斜一侧的边缘（代码验算）。(d) 过于均匀：平衡选择、近期瓶颈、分化人群的混合；过于偏斜：群体扩张、对弱有害等位基因的净化选择、近期的选择清除。
4. (a) 两条谱系合并时间的期望为 $2N_e$ 代，两条分支的总长度为 $4N_e$ 代，每个位点的突变数期望为 $4N_e\mu$。随机模拟两条谱系的合并时间与突变数，得到的均值与 $4N_e\mu$ 一致（代码验算）。(b) $\hat N_e = 0.001/(4 \times 1.25 \times 10^{-8}) = 20{,}000$；10 kb 中平均约 10 处差异。(c) $\theta_L = 1$，单倍型杂合度约 0.5；每个位点的杂合度约 0.001。(d) $\pi$ 反映溯祖时间尺度上的长期调和平均，受过去瓶颈的影响；突变率估计存在误差；连锁选择降低局部多样性；群体结构与基因流会改变溯祖时间；群体未必处于平衡。而时间法反映的是取样间隔内的漂变。
5. (a) 无限等位基因模型：$5/6 \approx 0.833$；逐步突变模型：$1 - 1/\sqrt{11} \approx 0.698$。(b) 按无限等位基因模型，$\hat\theta = H/(1 - H) \approx 2.32$；按逐步突变模型，$\hat\theta = [1/(1 - H)^{2} - 1]/2 \approx 5.0$，前者约低估 54%。(c) 0.286 与 0.255，相差约 0.03；Wright–Fisher 模拟分别得到 0.279 与 0.241（代码验算；单次模拟，含随机误差）。
6. (a) 在给定 $n$ 与 $K_n$ 时，频率构成的分布与 $\theta$ 无关，检验无需估计 $\theta$，也就避免了 $\theta$ 估计误差带来的影响。(b) 平衡选择使稀有等位基因的频率上升、常见等位基因的频率下降，分布因而更均匀。杂合子优势与负频率依赖选择都有这一效果，仅凭频率分布难以区分（Day 027）。(c) 近期瓶颈清除稀有等位基因；分化人群的混合使频率分布更均匀；分型分辨率影响等位基因的划分。区分的基本思路是与同一人群的其他位点比较：人口历史作用于全基因组，选择只作用于特定位点。(d) 同一人群的两个位点共享同一段人口历史，不同人群之间也有共同的祖先与基因流，各组合的结果相互关联，显著组合的数目不能按独立检验来解释。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 突变–漂变平衡 | mutation–drift equilibrium | 突变引入变异与漂变消除变异相互抵消时，中性多样性围绕稳定期望值波动的状态 |
| 无限等位基因模型 | infinite alleles model | 假定每次突变都产生群体中从未出现过的新等位基因的突变模型 |
| 状态相同 | identity in state | 两个基因拷贝属于同一等位基因，不论它们是否来自同一祖先拷贝 |
| 群体突变率 | population mutation rate | 有效群体大小与突变率之积的 4 倍，常记作 θ；决定中性多样性的平衡水平 |
| 有效等位基因数 | effective number of alleles | 能产生与实际群体相同纯合度的、频率相等的等位基因的数目，即纯合度的倒数 |
| Ewens 抽样公式 | Ewens sampling formula | 在无限等位基因模型的中性平衡下，样本中等位基因构成的概率分布 |
| 充分统计量 | sufficient statistic | 包含样本中关于某一参数全部信息的统计量；在 Ewens 抽样公式下，等位基因数是 θ 的充分统计量 |
| Ewens–Watterson 检验 | Ewens–Watterson test | 以样本量与等位基因数为条件，比较观察纯合度与中性预期的检验 |
| 无限位点模型 | infinite sites model | 假定每次新突变都发生在当时不处于多态的核苷酸位点上的突变模型 |
| 核苷酸多样性 | nucleotide diversity | 随机抽取的两条序列之间每个位点的平均差异数，常记作 π |
| 逐步突变模型 | stepwise mutation model | 等位基因状态以整数表示、每次突变使状态增减一步的突变模型，常用于微卫星 |

---

## 参考文献

- Ewens, W. J. (1972). The sampling theory of selectively neutral alleles. *Theoretical Population Biology, 3*(1), 87–112. https://doi.org/10.1016/0040-5809(72)90035-4
- Hedrick, P. W., & Thomson, G. (1983). Evidence for balancing selection at HLA. *Genetics, 104*(3), 449–456. https://doi.org/10.1093/genetics/104.3.449 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202087)］
- Kimura, M., & Crow, J. F. (1964). The number of alleles that can be maintained in a finite population. *Genetics, 49*(4), 725–738. https://doi.org/10.1093/genetics/49.4.725 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210609)］
- Ohta, T., & Kimura, M. (1973). A model of mutation appropriate to estimate the number of electrophoretically detectable alleles in a finite population. *Genetical Research, 22*(2), 201–204. https://doi.org/10.1017/S0016672300012994
- Watterson, G. A. (1978). The homozygosity test of neutrality. *Genetics, 88*(2), 405–417. https://doi.org/10.1093/genetics/88.2.405 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213809)］

**网络资源**（访问日期 2026-12-05）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Holsinger, K. E. (n.d.). *Mutation, migration, and genetic drift* [Lecture notes, EEB 348]. University of Connecticut. https://darwin.eeb.uconn.edu/eeb348-notes/mutation-drift.html

---

**上一讲** [Day 032 · 漂变与选择的相互作用](day032-drift-selection-interaction.md) ｜ **下一讲** [Day 034 · 突变–选择平衡与遗传负荷](day034-mutation-selection-balance-genetic-load.md)
