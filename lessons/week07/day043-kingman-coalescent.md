# Day 043 · 溯祖 I：Kingman 溯祖

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-15 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*（溯祖部分）；Pritchard《An Owner's Guide to the Human Genome》第 2.2 章 *More on genetic drift: The coalescent*
> **关键词** coalescent theory · gene genealogy · lineage · coalescence event · most recent common ancestor (MRCA) · pairwise coalescence time · exponential distribution · Kingman coalescent · coalescent time scale · coalescence probability · Cannings model · ranked labelled history · infinite-sites model · multiple-merger coalescent · mitochondrial Eve

## 学习目标

完成本讲后，应能够：

1. 说明溯祖理论"由样本向过去追溯谱系"的思路，以及在中性条件下谱系与突变可以分开处理的理由；
2. 从 Wright–Fisher 模型推导两条谱系的溯祖时间在大群体极限下服从指数分布，并求出它的均值、方差与分位数；
3. 推导 $k$ 条谱系的合并速率 $k(k-1)/2$，说明 Kingman 溯祖的结构（相互独立的指数等待时间与随机配对），以及它适用于一大类群体模型的条件与失效的情形；
4. 在两条谱系的溯祖上叠加突变，得出成对差异数的几何分布，并据此评价"线粒体夏娃"一类结论的含义与局限。

---

## 1 向过去看：基因谱系

### 1.1 从频率到谱系

第 5、6 周的模型大多沿时间向前推进：给定当前的等位基因频率，求下一代频率的分布（Day 029），再借助扩散近似得到固定概率、杂合度的衰减与平衡分布。这种做法描述的是整个群体，而实际数据只是从群体中抽出的少数基因拷贝。溯祖理论（coalescent theory）换了一个方向：从样本出发，沿亲本—后代关系向过去追溯每个拷贝的祖先。若两个拷贝的祖先在某一代落到同一个亲本拷贝上，它们的**谱系**（lineage）就合并为一条，这称为一次**溯祖事件**（coalescence event）。谱系不断合并，最终汇聚到样本的**最近共同祖先**（MRCA），由此得到的树称为**基因谱系**（gene genealogy）。

这一做法依赖中性假设。若等位基因不影响适合度，个体留下多少后代就与它携带哪种等位基因无关，谱系完全由繁殖过程决定；突变只改变拷贝的状态，不改变谱系的形状。因此可以分两步建模：先生成样本的谱系，再沿各枝独立地放置突变（Hudson 1990）。这样只需追踪 $n$ 条谱系，而不必模拟整个群体，计算量大为减少，许多期望值也可以直接写出。

### 1.2 前几讲中的谱系论证

溯祖的思想在前几讲中已经出现过。Day 030 用"两个拷贝在上一代来自同一亲本"的概率推导了杂合度的衰减；Day 031 用两条谱系的平均合并时间定义了溯祖有效大小；Day 033 由两条谱系之间的突变数得到 $\mathrm{E}[\pi] = 4N_e\mu$；Day 036 计算了结构化群体中的合并时间。本周把谱系本身作为研究对象：本讲建立基本模型，Day 044 由它推导多样性统计量的期望，Day 045–047 再依次加入人口历史、群体结构与重组。

溯祖的严格数学表述由 Kingman（1982a, 1982b）给出，这一过程因此称为 Kingman 溯祖。Kingman（2000）回顾了这一理论在 1974–1982 年间的形成过程；Hudson（1990）的综述系统介绍了基因谱系方法及其模拟算法，是这一领域的经典文献。

---

## 2 两条谱系：从 Wright–Fisher 模型到指数分布

### 2.1 离散时间：几何分布

考虑由 $N$ 个二倍体个体组成的 Wright–Fisher 群体，共有 $2N$ 个基因拷贝。向前看，下一代的每个拷贝都从当前的 $2N$ 个拷贝中独立、等概率地选取一个作为亲本（Day 029）。向后看，任取两个拷贝，它们在上一代选中同一亲本拷贝的概率为 $1/2N$；否则两条谱系仍然分开，同样的情形在更早一代重复出现。各代相互独立，因此两条谱系合并所需的代数 $T$ 服从几何分布：

$$\Pr(T = t) = \Bigl(1 - \frac{1}{2N}\Bigr)^{t-1}\frac{1}{2N}, \qquad t = 1, 2, \ldots$$

其均值为 $\mathrm{E}[T] = 2N$，方差为 $(2N)^{2}(1 - 1/2N) \approx (2N)^{2}$。均值与 Day 031 中溯祖有效大小的定义一致；标准差几乎等于均值，说明合并时间的随机性极大。

### 2.2 连续时间极限

由于每代合并的概率 $1/2N$ 很小，可以改用 $2N$ 代作为时间单位，令 $\tau = T/2N$。对任意 $x > 0$，

$$\Pr(\tau > x) = \Bigl(1 - \frac{1}{2N}\Bigr)^{2Nx} \longrightarrow e^{-x}, \qquad N \to \infty .$$

因此在大群体极限下，以 $2N$ 代为单位的**成对溯祖时间**服从均值为 1 的指数分布，其均值与方差都是 1，中位数为 $\ln 2 \approx 0.69$。指数分布没有记忆：两条谱系已经分开了多久，不影响它们此后合并的速率。

以 $2N = 20000$ 为例，成对溯祖时间的均值为 20000 代，中位数约为 13863 代；约 9.5% 的拷贝对在 2000 代之内合并，约 5% 的拷贝对过了 60000 代仍未合并。中间 95% 的区间约为 506 代至 73778 代，上下限相差两个数量级以上（练习 1）。同一群体中不同位点的溯祖时间可以相差很大，这是溯祖理论中反复出现的主题：谱系本身的随机性使遗传多样性在位点之间差异很大，测序再准确也不能消除这种差异。

---

## 3 k 条谱系：Kingman 溯祖

### 3.1 合并速率与随机配对

现在同时追溯 $k$ 条谱系。在上一代中，没有任何两条谱系选中同一亲本、谱系数保持为 $k$ 的概率为

$$\prod_{i=1}^{k-1}\Bigl(1 - \frac{i}{2N}\Bigr) = 1 - \binom{k}{2}\frac{1}{2N} + O\Bigl(\frac{1}{N^{2}}\Bigr).$$

恰有一对谱系合并的概率约为 $\binom{k}{2}/2N$；三条谱系合并于同一亲本、或两对谱系在同一代各自合并的概率，量级都是 $1/N^{2}$。只要 $k^{2}$ 远小于 $2N$，这些复杂事件与单次两两合并相比都可以忽略（练习 2）。于是，以 $2N$ 代为时间单位，$k$ 条谱系的等待时间 $T_k$ 服从速率为 $\binom{k}{2}$ 的指数分布：

$$T_k \sim \mathrm{Exp}\Bigl(\binom{k}{2}\Bigr), \qquad \mathrm{E}[T_k] = \frac{2}{k(k-1)} .$$

等待结束时，$\binom{k}{2}$ 对谱系中的每一对以相同的概率合并，谱系数由 $k$ 降为 $k - 1$。从样本大小 $n$ 开始重复这一过程，直到只剩一条谱系，就得到 **Kingman 溯祖**：一个由 $n$ 递减到 1 的连续时间马尔可夫链，各阶段的等待时间相互独立。

```mermaid
flowchart LR
  A["n 条谱系"] -->|"速率 n(n-1)/2，随机一对合并"| B["n-1 条谱系"]
  B -->|"……"| C["3 条谱系"]
  C -->|"速率 3"| D["2 条谱系"]
  D -->|"速率 1"| E["最近共同祖先"]
```

这一结构有两个直接推论。其一，合并速率随谱系数的平方增长，样本较大时，最初的多次合并很快完成，谱系的深度主要由最后几条谱系决定。以 $2N = 20000$ 为例，10 条谱系的平均等待时间只有约 444 代，最后两条谱系则平均要等 20000 代。各阶段等待时间之和，即 TMRCA 与总枝长的分布，留到 Day 044 讨论。其二，谱系的拓扑与等待时间相互独立，拓扑只由逐次的随机配对决定。带标签的树拓扑连同各内部节点的先后次序称为**排序标记历史**（ranked labelled history）。$n$ 个样本共有 $\prod_{k=2}^{n}\binom{k}{2} = n!\,(n-1)!/2^{n-1}$ 种排序标记历史，在 Kingman 溯祖下它们的概率都相同。$n = 4$ 时共有 18 种，其中 6 种对应两两成对的平衡树，因此平衡树的概率为 1/3（练习 5）。

### 3.2 稳健性：时间尺度与有效群体大小

Kingman 溯祖并不局限于 Wright–Fisher 模型。设群体由 $M$ 个基因拷贝组成，各拷贝的后代数 $\nu_1, \ldots, \nu_M$ 之和为 $M$，且它们的联合分布在任意重新编号后保持不变，这类中性繁殖模型称为可交换模型（Cannings 模型）。随机抽取的两个不同拷贝来自同一亲本的概率称为**合并概率**（coalescence probability），可以证明

$$c_M = \frac{\mathrm{E}[\nu_1(\nu_1 - 1)]}{M - 1} = \frac{\sigma^{2}}{M - 1},$$

其中 $\sigma^{2}$ 为单个拷贝后代数的方差（练习 4）。Wright–Fisher 模型中 $c_M = 1/M$。Kingman（1982b）证明，在一大类可交换模型中，按适当的时间尺度重新计时后，样本谱系都收敛到同一个过程；Möhle（1998）进一步给出了以合并概率为核心、适用范围更广的收敛定理。直观地说，条件是 $c_M$ 很小，并且三条谱系同时合并的概率相对于 $c_M$ 可以忽略；此时时间单位为 $1/c_M$ 代。

由此可以看清溯祖有效大小的含义（Day 031）：不同的繁殖方式只改变谱系时钟走得多快，不改变以溯祖时间计量的谱系形状。Moran 模型每代的合并概率约为 $2/M$，时间单位约为 $M/2$ 代，这正是 Day 029 所说"Moran 群体的漂变相当于大小减半的 Wright–Fisher 群体"在谱系上的解释。后代数方差为 10 的群体，时间单位约为 $M/10$ 代，有效大小只有普查数的十分之一左右。另一方面，数据只记录了谱系上的突变，在 Kingman 溯祖的框架内，单凭中性多样性只能估计 $\theta = 4N_e\mu$ 这样的乘积，而无法把 $N_e$ 与 $\mu$ 分开。

### 3.3 Kingman 溯祖何时失效

推导中有两处近似，分别对应一类失效的情形。

第一，样本很大。上述推导要求 $k^{2}$ 远小于 $2N$。若样本大小与有效群体大小相当甚至更大，最近的几代中会同时发生多次合并（练习 2）。Wakeley 与 Takahashi（2003）分析了样本超过有效大小时的谱系，发现主要的影响是单例多态（突变型在样本中只出现一次）所占比例升高；他们以太平洋牡蛎的数据为例，并指出这样的大样本反而使分别估计突变率与有效大小成为可能。Bhaskar、Clark 与 Song（2014）对离散时间 Wright–Fisher 模型做了精确计算，发现样本很大时，它与溯祖对稀有变异数目的预测有明显差异。对于动辄数十万人的人类遗传学样本，这一问题有实际意义。

第二，后代数的分布极度偏斜。许多海洋生物产卵量巨大、幼体死亡率极高，少数个体可能偶然留下下一代中相当大的一部分，即所谓"彩票式繁殖"（sweepstakes reproduction）。此时三条以上谱系同时合并的概率不再可以忽略，谱系的极限变为**多重合并溯祖**（multiple-merger coalescent）。Eldon 与 Wakeley（2006）指出，这类过程与 Kingman 溯祖有根本的区别：谱系中出现多分叉，$\theta$ 随群体大小的增长慢于线性，通常意义上的有效群体大小也不再存在。这类模型预测样本中有大量单例变异，但群体扩张同样会产生过量的单例变异（Day 045），因此仅凭位点频谱难以区分两种解释，还需要其他证据。

此外，选择、群体大小的变化、群体结构与重组都会改变谱系，将在 Day 045–047 讨论。在这些情形下，Kingman 溯祖仍然是比较的基准，即中性零模型。

---

## 4 在谱系上放置突变

### 4.1 泊松撒点

设每个拷贝每代的中性突变率为 $\mu$，并采用无限位点模型（Day 033），即每次突变都产生一个新的分离位点。以 $2N$ 代为时间单位，每条谱系上的突变以速率 $2N\mu = \theta/2$ 发生，其中 $\theta = 4N\mu$。由于突变不影响谱系，给定谱系的总枝长 $L$，分离位点数服从均值为 $\theta L/2$ 的泊松分布。模拟中性样本的标准算法正是如此（Hudson 1990）：先按第 3.1 节逐次抽取等待时间与合并的谱系对，再在各枝上按泊松过程放置突变。计算量只与样本大小有关，而与群体大小无关。Day 048 将用 msprime 实践这一算法。

### 4.2 成对差异的分布

两个序列之间的总枝长为 $2\tau$，所以 $S \mid \tau \sim \mathrm{Poisson}(\theta\tau)$。对 $\tau \sim \mathrm{Exp}(1)$ 积分，得

$$\Pr(S = j) = \int_0^\infty e^{-\tau}\,e^{-\theta\tau}\frac{(\theta\tau)^{j}}{j!}\,d\tau = \frac{1}{1 + \theta}\Bigl(\frac{\theta}{1 + \theta}\Bigr)^{j}, \qquad j = 0, 1, 2, \ldots$$

这一结果也可以用"相互竞争的指数时钟"理解：向过去追溯时，两条谱系上发生突变的总速率为 $\theta$，合并的速率为 1，所以下一个事件是突变的概率为 $\theta/(1 + \theta)$，是合并的概率为 $1/(1 + \theta)$；由于指数分布没有记忆，每次突变之后的情形都与开始时相同，合并之前积累的突变数因而服从几何分布。由此立即得到三个结果。

第一，$\Pr(S = 0) = 1/(1 + \theta)$，即两个拷贝状态相同的概率。它与 Day 033 由无限等位基因模型的递推式得到的纯合度相同，这里只用了一行推导。第二，$\mathrm{E}[S] = \theta$，与 Day 033 的 $\mathrm{E}[\pi] = \theta$ 一致。第三，$\mathrm{Var}(S) = \theta + \theta^{2}$，其中 $\theta$ 来自突变的泊松随机性，$\theta^{2}$ 来自谱系本身的随机性。对于一段不发生重组的区段，增加序列长度会使 $\theta$ 增大，但 $\theta^{2}$ 项增长得更快，变异系数趋于 1 而不是 0。要减小这部分方差，只能合并许多相互独立的位点（练习 3）。这正是线粒体 DNA、Y 染色体等单个非重组位点在推断群体历史时的根本局限。

---

## 5 案例研究：线粒体夏娃

**问题** 现代人线粒体 DNA（mtDNA）的共同祖先生活在何时、何地？mtDNA 经母系遗传，基本不发生重组，整个分子相当于一个位点，其谱系就是一棵基因树。

**方法** Cann、Stoneking 与 Wilson（1987）用限制性酶切图谱分析了来自五个地理群体（非洲、亚洲、澳大利亚、欧洲与新几内亚）的 147 人的 mtDNA，构建了这些 mtDNA 之间的关系树，并根据 mtDNA 的分歧速率推算共同祖先的年代。

**结果** 作者推断，所有这些 mtDNA 都源于一位大约生活在 20 万年前、很可能位于非洲的女性，年代范围约为 14 万至 29 万年前。除非洲群体外，其他群体都有多个起源，意味着每个地区都曾被反复移居。这位祖先后来被通俗地称为"线粒体夏娃"。

**意义** 用溯祖理论解读这一结果，需要区分哪些是数学上的必然，哪些是经验上的发现。第一，任何样本的谱系都必然汇聚到一个最近共同祖先，"夏娃"的存在本身并不说明什么：她不是当时唯一的女性，也不意味着群体经历过瓶颈；与她同时代的许多人通过核基因组的其他位点为今人留下了遗传物质。第二，mtDNA 只是一个位点，它的 TMRCA 只是溯祖过程的一次实现。按 Kingman 溯祖模拟 147 个样本，即使突变率完全已知，TMRCA 的 95% 区间上下限仍相差约 7 倍（练习 6），分子钟校准的不确定性还要叠加在上面。第三，mtDNA 只经母系传递，有效大小约为常染色体的 1/4，预期的 TMRCA 也短得多；不同位点的最近共同祖先生活在不同的时间与地点，任何一个位点的 TMRCA 都不能直接等同于"人类起源"的年代。支持非洲起源的证据来自树的形状与树根的位置，而不是共同祖先的存在本身。这一推断依赖于从数据中可靠地重建基因树并为它定根，而当时的建树方法能否做到这一点、数据对非洲树根的支持有多强，都受到过质疑（Hedges et al. 1992）。后来，Ingman 等（2000）测定了 53 人的线粒体全基因组，结果支持现代人的近期非洲起源，估计的共同祖先年代约为 17 万年前。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 溯祖与中性多样性的部分，与第 2–4 节对照，约 20 分钟 |
| 必读 | Pritchard，*An Owner's Guide to the Human Genome*：[第 2.2 章 More on genetic drift: The coalescent](https://web.stanford.edu/group/pritchardlab/HGbook/Release-2023-09/HGBook-2023-09-chapters/HGBook-2023-09-23-ch2.2.pdf)（CC BY 4.0） | 从人类家系出发引入溯祖，约 20 分钟 |
| 精读 | Kingman（2000）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461350) | 溯祖的提出者对 1974–1982 年这段历史的回顾 |
| 选读 | Kingman（1982a）：[Elsevier 开放存档全文](https://doi.org/10.1016/0304-4149%2882%2990011-4) | 溯祖的原始数学论文，适合有概率论基础的读者 |
| 选读 | SPG 第 1 章，Barroso, Moutinho & Dutheil（2020）：[A population genomics lexicon](https://link.springer.com/protocol/10.1007/978-1-0716-0199-0_1) | 群体基因组学术语汇编，其中 Wright–Fisher 模型、有效群体大小与溯祖等条目可与本讲对照 |
| 选读 | Eldon & Wakeley（2006）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456405) | 后代数分布极度偏斜时的多重合并溯祖 |

---

## 思考与练习

1. **（计算）** 成对溯祖时间。设二倍体 Wright–Fisher 群体的 $N = 10000$。(a) 写出两条谱系经过 $t$ 代仍未合并的精确概率，分别求 $t$ 为 2000、20000、40000、60000 时的数值，并与指数近似比较。(b) 以代为单位，求成对溯祖时间的均值、标准差与中位数。(c) 求成对溯祖时间中间 95% 的区间。这说明了什么？
2. **（推导与计算）** 何时可以忽略复杂的合并事件。(a) 证明 $k$ 条谱系在上一代恰有一对合并的概率为 $\binom{k}{2}\frac{1}{2N}\prod_{i=1}^{k-2}\bigl(1 - \frac{i}{2N}\bigr)$。(b) 对 $(2N, k)$ 为 (1000, 10)、(100, 10)、(20000, 100) 的情形，分别计算没有合并、恰有一对合并与发生更复杂事件的概率，并与近似值 $\binom{k}{2}/2N$ 比较。(c) $2N = 20000$、$k = 1000$ 时，一代之后预期还剩多少条谱系？这与 Kingman 溯祖"每次只合并一对"的假定有何冲突？
3. **（推导与模拟）** 成对差异的分布。(a) 由 $S \mid \tau \sim \mathrm{Poisson}(\theta\tau)$ 与 $\tau \sim \mathrm{Exp}(1)$ 推导 $\Pr(S = j)$，并求 $\mathrm{E}[S]$ 与 $\mathrm{Var}(S)$。(b) 一段不重组的区段 $\theta = 10$，求 $\Pr(S = 0)$、$\Pr(S \ge 20)$ 与 $\Pr(S \le 2)$，并与均值同为 10 的泊松分布比较。(c) 若改为 20 个相互独立、各自 $\theta = 0.5$ 的位点，总差异数的均值与方差各是多少？用模拟验证，并解释与 (b) 的差别。
4. **（推导）** 可交换模型的合并概率。(a) 群体由 $M$ 个拷贝组成，后代数 $\nu_1, \ldots, \nu_M$ 可交换且和为 $M$。证明随机抽取的两个不同拷贝来自同一亲本的概率为 $c_M = \mathrm{E}[\nu_1(\nu_1 - 1)]/(M - 1) = \sigma^{2}/(M - 1)$。(b) 由此验证 Wright–Fisher 模型的 $c_M = 1/M$。(c) 在 Day 029 的 Moran 模型中（繁殖者与死亡者独立、等概率地选取），求一步之内两条指定谱系合并的概率，换算为每代的概率，并说明溯祖时间单位约为 $M/2$ 代。(d) 若某物种后代数的方差为 10，其溯祖时间单位约为多少代？在什么情况下这种换算不再成立？
5. **（推导与模拟）** 基因树的拓扑。(a) 证明在 Kingman 溯祖下每种排序标记历史的概率都是 $\prod_{k=2}^{n}\binom{k}{2}^{-1}$，并求 $n$ 为 4、5、10 时排序标记历史的数目。(b) $n = 4$ 时，平衡树（形如 ((a,b),(c,d))）与梳状树（形如 (((a,b),c),d)）的概率各是多少？写一段模拟程序验证。(c) 若在某个位点的基因树中观察到很不平衡的形状，能否据此断定存在选择？
6. **（分析与讨论）** 线粒体夏娃。(a) 设雌性个体数为 $N_f$，写出两条 mtDNA 谱系每代合并的概率；雌雄各半时，与常染色体相比如何？(b) 两个拷贝的成对溯祖时间落在其期望值 ±50% 以内的概率是多少？对 $n = 147$ 的样本按第 3.1 节的过程模拟 TMRCA，回答同样的问题，并求其中间 95% 区间的上下限之比。(c) 判断下列说法是否正确并说明理由：① 线粒体夏娃是当时唯一的女性；② 存在线粒体共同祖先，说明人类祖先曾经历严重的瓶颈；③ Y 染色体的最近共同祖先应当与线粒体夏娃生活在同一时代；④ "非洲以外各群体都有多个起源"这一结论依赖于基因树的拓扑与树根的位置。

<details>
<summary>答案要点</summary>

1. (a) 精确概率为 $(1 - 1/20000)^{t}$。$t = 2000$：0.904835（指数近似 $e^{-0.1} = 0.904837$）；$t = 20000$：0.367870（$e^{-1} = 0.367879$）；$t = 40000$：0.135329（0.135335）；$t = 60000$：0.049783（0.049787）。两者在小数点后第五位才出现差别。(b) 均值 20000 代；标准差 $\sqrt{1 - p}/p \approx 19999.5$ 代，其中 $p = 1/20000$；中位数约为 $2N\ln 2 \approx 13863$ 代。(c) 以 $2N$ 代为单位，2.5% 与 97.5% 分位数为 $-\ln 0.975 \approx 0.0253$ 与 $-\ln 0.025 \approx 3.689$，即约 506 代至 73778 代，上下限相差约 146 倍。即使没有突变带来的误差，由单个位点推断的溯祖时间也极不确定。
2. (a) $k$ 条谱系各自独立地从 $2N$ 个亲本中选取，共 $(2N)^{k}$ 种等可能的结果。恰有一对合并，相当于先从 $\binom{k}{2}$ 对中选出共享亲本的一对，再给 $k - 1$ 个"组"分配互不相同的亲本，共 $\prod_{i=0}^{k-2}(2N - i)$ 种；除以 $(2N)^{k}$ 即得。(b) (1000, 10)：0.95586、0.04340、0.00074，近似值 0.045，复杂事件约为单对合并的 1.7%。(100, 10)：0.62816、0.31063、0.06122，近似值 0.45 明显偏大（实际发生合并的概率为 0.372），复杂事件约为单对合并的 20%。(20000, 100)：0.78043、0.19412、0.02545，近似值 0.2475，复杂事件约为单对合并的 13%；此时 $k^{2} = 10000$ 已与 $2N$ 同一量级。(c) 一代之后不同亲本数的期望为 $2N[1 - (1 - 1/2N)^{k}] \approx 975.4$，即约 24.6 条谱系在一代之内消失；"速率" $\binom{k}{2}/2N \approx 25$ 已大于 1，不能再解释为一代内合并的概率。样本与群体大小相当时，最近几代会同时发生多次合并，这正是 Wakeley 与 Takahashi（2003）、Bhaskar 等（2014）研究的情形。
3. (a) 见第 4.2 节。由几何分布得 $\mathrm{E}[S] = \theta$，$\mathrm{Var}(S) = \theta(1 + \theta)$。(b) $\Pr(S = 0) = 1/11 \approx 0.091$；$\Pr(S \ge 20) = (10/11)^{20} \approx 0.149$；$\Pr(S \le 2) = 1 - (10/11)^{3} \approx 0.249$；标准差约 10.49。同均值的泊松分布标准差约 3.16，$\Pr(S \ge 20) \approx 0.0035$，$\Pr(S \le 2) \approx 0.0028$。模拟（50 万次）得均值 10.00、方差 109.8、$\Pr(S = 0) \approx 0.091$、$\Pr(S \ge 20) \approx 0.149$。(c) 均值 $20 \times 0.5 = 10$，方差 $20 \times (0.5 + 0.25) = 15$，标准差约 3.87；模拟方差约 15.07。期望的总差异数相同，但 20 个位点的谱系相互独立，谱系方差只按位点数累加（$20 \times 0.5^{2} = 5$），而单个 $\theta = 10$ 的区段的谱系方差为 $\theta^{2} = 100$；总方差因此从 110 降到 15，接近泊松分布。推断群体参数需要许多不连锁的位点。
4. (a) 子代中有序的不同拷贝对共 $M(M - 1)$ 个，其中来自亲本 $i$ 的有 $\nu_i(\nu_i - 1)$ 个。由可交换性，所求概率为 $\sum_i \mathrm{E}[\nu_i(\nu_i - 1)]/[M(M - 1)] = \mathrm{E}[\nu_1(\nu_1 - 1)]/(M - 1)$。因为 $\sum_i \nu_i = M$，$\mathrm{E}[\nu_1] = 1$，所以 $\mathrm{E}[\nu_1(\nu_1 - 1)] = \mathrm{E}[\nu_1^{2}] - 1 = \sigma^{2}$。(b) $\nu_1 \sim \mathrm{Bin}(M, 1/M)$，$\sigma^{2} = 1 - 1/M$，故 $c_M = (1 - 1/M)/(M - 1) = 1/M$。(c) 两条谱系中有一条恰好位于新生个体的位置（概率 $2/M$），且新生个体的亲本恰好是另一条（概率 $1/M$），故每步的合并概率为 $2/M^{2}$；也可由 (a) 得到，因为一步之内 $\mathrm{E}[\nu_1(\nu_1 - 1)] = 2(1/M)(1 - 1/M)$。一代有 $M$ 步，每代合并概率约为 $2/M$，时间单位约为 $M/2$ 代。$M = 50$ 时每代的精确值为 $1 - (1 - 2/M^{2})^{M} \approx 0.0392$；模拟 2 万对谱系，平均合并时间为 25.03 代，理论值 25 代。这与 Day 029 中 Moran 群体漂变快一倍的结论一致。(d) $c_M \approx 10/M$，时间单位约为 $M/10$ 代，溯祖有效大小约为拷贝数的十分之一，中性多样性也相应降低。只要三条谱系同时合并的概率相对于 $c_M$ 仍可忽略，谱系的形状不变，只是时钟变快；若方差主要来自极少数个体偶然留下巨量后代，这一条件不再成立，谱系变为多重合并溯祖（Eldon & Wakeley 2006）。
5. (a) 每次合并都从当前的 $\binom{k}{2}$ 对中等概率地选取一对，且与等待时间独立，所以每种排序标记历史的概率都是各阶段概率之积 $\prod_{k=2}^{n}\binom{k}{2}^{-1}$，数目为 $n!\,(n-1)!/2^{n-1}$：$n = 4$ 时为 18，$n = 5$ 时为 180，$n = 10$ 时为 2571912000。(b) 第一次合并可以是任意一对；剩下三条谱系时，只有不含已合并谱系的那一对先合并才形成平衡树，概率为 1/3，梳状树的概率为 2/3。用计数验证：平衡树有 3 种带标签拓扑，每种有 2 种合并次序，共 6 种；梳状树有 12 种带标签拓扑，每种只有 1 种次序；$6/18 = 1/3$。模拟 20 万次得平衡树的比例约为 0.333。(c) 不能。即使在中性条件下，梳状树也比平衡树更常见，单个位点的树形随机性很大；要检验选择，需要把许多位点的树形或位点频谱与中性分布比较，还要排除人口历史与群体结构的影响（Day 045、Day 046），而且基因树本身也是由数据估计出来的，带有误差。
6. (a) 每个 mtDNA 拷贝都来自从 $N_f$ 个雌性中随机选取的母亲，两条谱系每代合并的概率为 $1/N_f$，平均溯祖时间为 $N_f$ 代。雌雄各半时 $N_f = N/2$，平均溯祖时间为 $N/2$ 代，是常染色体（$2N$ 代）的 1/4。(b) 成对溯祖时间：$\Pr(0.5 < \tau < 1.5) = e^{-0.5} - e^{-1.5} \approx 0.383$。$n = 147$ 时，模拟 40 万次得 TMRCA 的均值约为 1.99 个溯祖时间单位（对 mtDNA 每单位为 $N_f$ 代），变异系数约 0.54，落在均值 ±50% 以内的概率约 0.72，中间 95% 区间约为 0.68–4.78，上下限之比约为 7。样本 TMRCA 比单个成对溯祖时间稳定，但仍有很大的随机性。(c) ① 错误：同时代还有许多女性，只是她们的 mtDNA 谱系没有延续到今天的样本中，她们仍可能通过核基因组的其他位点留下后代。② 错误：任何有限群体的谱系都必然合并，恒定大小的群体也是如此；判断是否经历过瓶颈需要分析树的形状或位点频谱。③ 错误：两个位点的谱系相互独立，有效大小与雌雄繁殖方差也可能不同，没有理由要求两者的 TMRCA 相同。④ 正确：多起源的推断来自树的拓扑与树根的位置，因此受到建树与定根不确定性的影响（Hedges et al. 1992）。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 溯祖理论 | coalescent theory | 从样本出发、向过去追溯基因拷贝谱系的群体遗传学理论框架；中性条件下可以先生成谱系、再在谱系上放置突变 |
| Kingman 溯祖 | Kingman coalescent | k 条谱系以速率 k(k−1)/2 两两随机合并、直至最近共同祖先的连续时间马尔可夫过程；是一大类中性群体模型在大群体极限下的共同谱系 |
| 基因谱系 | gene genealogy | 样本中各基因拷贝沿亲本—后代关系向过去追溯形成的树；在不发生重组的位点上为一棵二叉树 |
| 谱系 | lineage | 在溯祖理论中指一个样本拷贝向过去追溯时依次经过的祖先拷贝；两条谱系落到同一亲本拷贝上即合并为一条 |
| 溯祖事件 | coalescence event | 两条或多条谱系在过去某一代追溯到同一个亲本拷贝而合并的事件 |
| 最近共同祖先 | most recent common ancestor (MRCA) | 样本全部谱系最终合并到的那个祖先拷贝；到达它所需的时间记为 TMRCA |
| 成对溯祖时间 | pairwise coalescence time | 两个基因拷贝的谱系合并所需的时间；理想二倍体群体中以 2N 代为单位近似服从均值为 1 的指数分布 |
| 溯祖时间尺度 | coalescent time scale | 以每代合并概率的倒数为单位计时（理想二倍体群体为 2N 代），使不同群体模型的谱系服从同一个过程 |
| 合并概率 | coalescence probability | 随机抽取的两个不同拷贝在上一代来自同一亲本的概率；可交换模型中等于后代数方差除以拷贝数减 1 |
| 可交换群体模型 | exchangeable population model (Cannings model) | 各拷贝后代数的联合分布在重新编号后保持不变的中性繁殖模型；Wright–Fisher 模型与 Moran 模型都是其特例 |
| 排序标记历史 | ranked labelled history | 带标签的树拓扑连同各内部节点合并的先后次序；Kingman 溯祖下 n 个样本的每种排序标记历史概率相同 |
| 多重合并溯祖 | multiple-merger coalescent | 允许三条及以上谱系同时合并的溯祖过程；在后代数分布极度偏斜的群体中取代 Kingman 溯祖 |
| 线粒体夏娃 | mitochondrial Eve | 现代人线粒体 DNA 的最近共同祖先；她的存在是溯祖过程的必然结果，并不意味着当时只有一位女性或群体经历过瓶颈 |

---

## 参考文献

- Barroso, G. V., Moutinho, A. F., & Dutheil, J. Y. (2020). A population genomics lexicon. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 3–17). Humana. https://doi.org/10.1007/978-1-0716-0199-0_1
- Bhaskar, A., Clark, A. G., & Song, Y. S. (2014). Distortion of genealogical properties when the sample is very large. *Proceedings of the National Academy of Sciences of the United States of America, 111*(6), 2385–2390. https://doi.org/10.1073/pnas.1322709111 ［[机构库全文](https://escholarship.org/uc/item/6gp3d1qn)］
- Cann, R. L., Stoneking, M., & Wilson, A. C. (1987). Mitochondrial DNA and human evolution. *Nature, 325*(6099), 31–36. https://doi.org/10.1038/325031a0
- Eldon, B., & Wakeley, J. (2006). Coalescent processes when the distribution of offspring number among individuals is highly skewed. *Genetics, 172*(4), 2621–2633. https://doi.org/10.1534/genetics.105.052175 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1456405)］
- Hedges, S. B., Kumar, S., Tamura, K., & Stoneking, M. (1992). Human origins and analysis of mitochondrial DNA sequences. *Science, 255*(5045), 737–739. https://doi.org/10.1126/science.1738849
- Hudson, R. R. (1990). Gene genealogies and the coalescent process. In D. J. Futuyma & J. Antonovics (Eds.), *Oxford surveys in evolutionary biology* (Vol. 7, pp. 1–44). Oxford University Press.
- Ingman, M., Kaessmann, H., Pääbo, S., & Gyllensten, U. (2000). Mitochondrial genome variation and the origin of modern humans. *Nature, 408*(6813), 708–713. https://doi.org/10.1038/35047064
- Kingman, J. F. C. (1982a). The coalescent. *Stochastic Processes and their Applications, 13*(3), 235–248. https://doi.org/10.1016/0304-4149(82)90011-4 ［[Elsevier 开放存档全文](https://doi.org/10.1016/0304-4149%2882%2990011-4)］
- Kingman, J. F. C. (1982b). On the genealogy of large populations. *Journal of Applied Probability, 19A*, 27–43. https://doi.org/10.1017/S0021900200034446
- Kingman, J. F. C. (2000). Origins of the coalescent: 1974–1982. *Genetics, 156*(4), 1461–1463. https://doi.org/10.1093/genetics/156.4.1461 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461350)］
- Möhle, M. (1998). Robustness results for the coalescent. *Journal of Applied Probability, 35*(2), 438–447. https://doi.org/10.1239/jap/1032192859
- Wakeley, J., & Takahashi, T. (2003). Gene genealogies when the sample size exceeds the effective size of the population. *Molecular Biology and Evolution, 20*(2), 208–213.（DOI 未核实）

**网络资源**（访问日期 2026-12-15）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Pritchard, J. K. (2023). *An owner's guide to the human genome*, Chapter 2.2 More on genetic drift: The coalescent (Release 2023-09). Stanford University. https://web.stanford.edu/group/pritchardlab/HGbook/Release-2023-09/HGBook-2023-09-chapters/HGBook-2023-09-23-ch2.2.pdf

---

**上一讲** [Day 042 · 第 6 周复盘：迁移、群体结构与近交](../week06/day042-week06-review.md) ｜ **下一讲** [Day 044 · 溯祖 II：基因树、TMRCA 与 θ 的估计量](day044-gene-trees-tmrca-theta-estimators.md)
