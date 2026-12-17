# Day 044 · 溯祖 II：基因树、TMRCA 与 θ 的估计量

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-16 ｜ **建议用时** 约 120 分钟（讲义 45′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*（溯祖与中性多样性部分）；Holsinger 讲义 *The Coalescent*
> **关键词** time to the most recent common ancestor (TMRCA) · total branch length · harmonic number · nested subsample · segregating site · infinite-sites model · Watterson's estimator · pairwise differences · Tajima's estimator · unbiased estimator · genealogical variance · singleton · sequencing error · ascertainment bias

## 学习目标

完成本讲后，应能够：

1. 由 Kingman 溯祖推导样本 TMRCA 的均值与方差，并解释为什么增加样本几乎不改变 TMRCA 的分布；
2. 推导基因树总枝长与分离位点数的期望和方差，写出 Watterson 估计量，并把它的方差分解为突变部分与谱系部分；
3. 由成对差异得到 Tajima 估计量，比较两种估计量在不同样本大小与位点数下的精度，说明"多测样本"与"多测位点"的区别；
4. 分析测序错误与确认偏倚对两种估计量的不同影响，并用 Kreitman（1983）的 *Adh* 数据估计 θ 及其不确定性。

---

## 1 从等待时间到整棵树

Day 043 建立了 Kingman 溯祖：以 $2N$ 代为时间单位，$k$ 条谱系的等待时间 $T_k$ 服从速率为 $\binom{k}{2}$ 的指数分布，各阶段相互独立，每次合并的谱系对随机选取。基因树的各种性质都是这些等待时间与配对方式的函数。本讲讨论其中两个：树的高度，即样本的 TMRCA；树的总枝长，它决定树上积累的中性突变数，因而决定数据中能看到多少多样性。在此基础上，本讲比较由同一份序列数据估计 $\theta = 4N\mu$ 的两种经典方法。

下文反复用到两个级数：

$$a_n = \sum_{i=1}^{n-1}\frac{1}{i}, \qquad b_n = \sum_{i=1}^{n-1}\frac{1}{i^{2}} .$$

$a_n$ 即第 $n-1$ 个调和数，随 $n$ 缓慢增长，近似为 $\ln(n-1) + 0.577$（0.577 为 Euler 常数），例如 $a_{10} = 2.829$，$a_{100} = 5.177$，$a_{1000} = 7.484$；$b_n$ 则收敛到 $\pi^{2}/6 \approx 1.645$。前者刻画总枝长如何随样本增长，后者刻画谱系的随机性为什么不随样本增大而消失。

---

## 2 样本的最近共同祖先

### 2.1 TMRCA 的均值与方差

样本的 TMRCA 是各阶段等待时间之和，$T_{\mathrm{MRCA}} = \sum_{k=2}^{n} T_k$。由于 $\mathrm{E}[T_k] = 2/[k(k-1)] = 2[1/(k-1) - 1/k]$，求和时中间各项相消：

$$\mathrm{E}[T_{\mathrm{MRCA}}] = 2\Bigl(1 - \frac{1}{n}\Bigr).$$

各阶段相互独立，方差直接相加，$\mathrm{Var}(T_{\mathrm{MRCA}}) = \sum_{k=2}^{n} 4/[k^{2}(k-1)^{2}]$，$n \to \infty$ 时趋于 $4\pi^{2}/3 - 12 \approx 1.16$（练习 1）。

这两个结果有三点值得注意。第一，TMRCA 的期望从 $n = 2$ 时的 1 增加到 $n \to \infty$ 时的 2：即使样本扩大到整个群体，树高的期望也只是成对溯祖时间期望的两倍。以 $2N = 20000$ 为例，2 个拷贝的 TMRCA 平均为 20000 代，10 个拷贝为 36000 代，100 个拷贝为 39600 代，整个群体为 40000 代。第二，树高主要来自最后一次合并：$n = 10$ 时，最后两条谱系的等待时间 $T_2$ 占 TMRCA 期望的 56%、方差的 86%。第三，增加样本几乎不能减小这种随机性，TMRCA 的标准差在 $n = 10$ 时为 1.076，在 $n \to \infty$ 时为 1.077。对一个不重组的位点而言，TMRCA 的随机性属于群体谱系本身，而不是抽样造成的。

### 2.2 样本的 MRCA 何时就是群体的 MRCA

上述结果有一个直观的解释。把整个群体看作一个极大的样本，它的谱系在根部分为两支，两支的后代分别占群体的比例 $U$ 与 $1 - U$。在 Kingman 溯祖下，$U$ 服从 $(0, 1)$ 上的均匀分布：从根部向现在看，每次分支都等概率地发生在当前任一谱系上，两支的谱系数因而构成一个 Pólya 坛子过程（练习 2）。随机抽取的 $n$ 个拷贝只要同时含有两支的后代，样本的 MRCA 就是群体的 MRCA，其概率为

$$1 - \mathrm{E}\bigl[U^{n} + (1 - U)^{n}\bigr] = 1 - \frac{2}{n + 1} = \frac{n - 1}{n + 1}.$$

Saunders、Tavaré 与 Watterson（1984）研究了单倍体群体（Moran 模型）中嵌套子样本的谱系，群体很大时，他们的结果即为上式。$n = 2$ 时这一概率为 1/3，$n = 10$ 时已达 0.82，$n = 50$ 时为 0.96。十来个随机样本通常已经覆盖了群体谱系的根部，新增的样本大多只是以较短的末端枝接入已有的树。这正是 TMRCA 的期望几乎不随 $n$ 增长的原因。

---

## 3 总枝长

突变沿树的各枝随机发生，因此决定多样性的是树的总枝长 $L_n$，而不是树高。在 $k$ 条谱系并存的阶段，每条谱系都贡献长度 $T_k$，所以

$$L_n = \sum_{k=2}^{n} k\,T_k .$$

$kT_k$ 服从速率为 $(k-1)/2$ 的指数分布，均值为 $2/(k-1)$，方差为 $4/(k-1)^{2}$，于是

$$\mathrm{E}[L_n] = 2a_n, \qquad \mathrm{Var}(L_n) = 4b_n .$$

总枝长的期望只随 $n$ 对数增长。$n$ 为 10、100、1000 时，$\mathrm{E}[L_n]$ 依次为 5.66、10.35、14.97 个溯祖时间单位；要使它比 $n = 10$ 时增加一倍，样本须增加到 162（练习 3）。总枝长的方差有上界 $4\pi^{2}/6 \approx 6.58$，标准差始终约为 2.5。原因与上一节相同：树的深层部分在小样本中已经确定，新增的样本几乎都以很短的末端枝接到树上。

---

## 4 分离位点与 Watterson 估计量

### 4.1 分离位点数的期望与方差

在无限位点模型下（Day 033），每次突变都产生一个新的**分离位点**（segregating site），即样本中存在两种状态的位点，因此样本的分离位点数 $S$ 就是树上的突变总数。设 $\theta = 4N\mu$ 为整个区段的群体突变率，给定总枝长时 $S \mid L_n \sim \mathrm{Poisson}(\theta L_n/2)$（Day 043）。由全期望公式与全方差公式，

$$\mathrm{E}[S] = \theta a_n, \qquad \mathrm{Var}(S) = \theta a_n + \theta^{2} b_n .$$

方差的第一项来自突变的泊松随机性，第二项来自谱系的随机性。由此得到 θ 的矩估计量

$$\hat\theta_W = \frac{S}{a_n}, \qquad \mathrm{E}[\hat\theta_W] = \theta, \qquad \mathrm{Var}(\hat\theta_W) = \frac{\theta}{a_n} + \frac{\theta^{2} b_n}{a_n^{2}} .$$

这就是 **Watterson 估计量**。Watterson（1975）在不重组的条件下推导了样本分离位点数的分布，时间早于溯祖理论的严格表述（Day 043）。他指出这些结果近似适用于 Wright 模型、Moran 模型等多种群体模型，并讨论了两个特例：整个群体中的分离位点数，以及单个二倍体个体的杂合位点数。后者相当于 $n = 2$，此时 $a_2 = b_2 = 1$，$\mathrm{Var}(S) = \theta + \theta^{2}$，与 Day 043 的成对差异分布一致：一个人基因组中某个区段的杂合位点数，反映的正是该区段两个拷贝谱系的一次实现。

### 4.2 多测样本，还是多测位点

$\hat\theta_W$ 方差中的突变部分 $\theta/a_n$ 与谱系部分 $\theta^{2}b_n/a_n^{2}$ 都随 $a_n$ 增大而减小，但 $a_n$ 只按 $\ln n$ 增长，下降极慢。表 1 列出 $\theta = 10$ 的单个不重组区段在不同样本大小下的结果（右侧两列的 $\hat\theta_\pi$ 见第 5 节）。

**表 1** 单个不重组区段（$\theta = 10$）上两种估计量的标准差与变异系数

| 样本大小 $n$ | $a_n$ | $\hat\theta_W$ 标准差 | $\hat\theta_W$ 变异系数 | $\hat\theta_\pi$ 标准差 | $\hat\theta_\pi$ 变异系数 |
|---|---|---|---|---|---|
| 2 | 1.000 | 10.49 | 1.05 | 10.49 | 1.05 |
| 10 | 2.829 | 4.77 | 0.48 | 5.65 | 0.57 |
| 50 | 4.479 | 3.21 | 0.32 | 5.16 | 0.52 |
| 100 | 5.177 | 2.83 | 0.28 | 5.11 | 0.51 |
| 1000 | 7.484 | 2.07 | 0.21 | 5.06 | 0.51 |

样本从 10 增加到 1000，测序量增加了 100 倍，$\hat\theta_W$ 的变异系数只从 0.48 降到 0.21。同样的工作量用于多个不连锁的位点，效果要好得多。若把 $\theta = 10$ 分散到 20 个相互独立、各自 $\theta = 0.5$ 的位点上，每个位点只测 10 个样本，以各位点 $\hat\theta_W$ 之和估计总的 θ，标准差为 2.12，与单个位点测 1000 个样本相当（练习 4）。各位点的谱系相互独立，谱系方差在位点之间被平均掉；单个不重组区段上的谱系方差则很难靠增加样本降低，也不会因加长序列而减小，因为变异系数中的谱系部分 $\sqrt{b_n}/a_n$ 与 θ 无关。

Pluzhnikov 与 Donnelly（1996）研究了在给定测序总量下如何分配样本数与序列长度。他们发现，区段内的重组会使估计量的方差随序列长度迅速下降，效果接近于测定相互独立的区域；在他们考察的情形中，最优的设计是测定较少（3–10 条）但较长的序列，不过这一结论对瓶颈、选择性清除与群体亚结构相当敏感。Felsenstein（2006）比较了溯祖似然估计在增加位点、增加样本与增加序列长度时的精度，结果明显支持增加位点数。重组不改变 $S$ 的期望，因为每个位点的边缘谱系仍是 Kingman 溯祖，但它会降低方差；Day 047 将讨论沿基因组变化的局部谱系。

---

## 5 成对差异与 Tajima 估计量

### 5.1 无偏性与方差

另一种估计量来自成对差异。记 $d_{ij}$ 为序列 $i$ 与 $j$ 之间的差异数，样本的平均成对差异数为

$$\hat\theta_\pi = \binom{n}{2}^{-1}\sum_{i<j} d_{ij} .$$

每一对序列都是一个 $n = 2$ 的样本，$\mathrm{E}[d_{ij}] = \theta$（Day 043），所以无论各对之间如何相关，$\hat\theta_\pi$ 都是 θ 的**无偏估计量**。它就是 Day 033 的核苷酸多样性，只是这里按整个区段而不是按位点计算。Tajima（1983）在无选择、无重组的有限群体中推导了它的方差：

$$\mathrm{Var}(\hat\theta_\pi) = \frac{(n + 1)\,\theta}{3(n - 1)} + \frac{2(n^{2} + n + 3)\,\theta^{2}}{9n(n - 1)} .$$

Nielsen（2016）回顾了这篇论文在现代群体遗传学中的地位。$n \to \infty$ 时上式趋于 $\theta/3 + 2\theta^{2}/9$ 而不是 0，因此表 1 中 $\hat\theta_\pi$ 的标准差在 $n = 50$ 以后几乎不再下降。原因在于所有序列对共享同一棵树：根部两支之间的差异在大量序列对中被反复计数，深层枝长的随机性不会因样本增多而平均掉。$n = 2$ 与 $n = 3$ 时两个估计量恒等；$n \ge 4$ 时，在标准中性模型下 $\hat\theta_W$ 的方差总是较小，且样本越大差距越大（练习 4）。

### 5.2 两种估计量如何为突变加权

两者的差别可以从它们对不同频率的突变如何加权看出。若某个分离位点上的突变型在 $n$ 个拷贝中出现 $i$ 次，它在 $i(n-i)$ 个序列对之间造成差异，对 $\hat\theta_\pi$ 的贡献为 $i(n-i)/\binom{n}{2}$；而在 $\hat\theta_W$ 中，每个分离位点的贡献都是 $1/a_n$。**单例变异**（$i = 1$）对 $\hat\theta_\pi$ 的贡献只有 $2/n$，中频变异（$i = n/2$）的贡献约为 1/2。$\hat\theta_W$ 对所有分离位点一视同仁，$\hat\theta_\pi$ 则主要由中频变异决定。

在标准中性模型下两者的期望都等于 θ；一旦位点频谱偏离中性期望，两者就会系统地分开。群体扩张或负选择使稀有变异过多时，$\hat\theta_W$ 大于 $\hat\theta_\pi$；群体收缩或平衡选择使中频变异过多时，情形相反。Tajima（1989）把两者之差标准化，构造了检验中性假说的统计量 $D$，并用它分析了黑腹果蝇的五个 DNA 区域。位点频谱的期望将在 Day 045 推导，中性检验则在 Day 074 系统讨论。

两种估计量都只利用了数据的一个汇总统计量。Felsenstein（1992）用模拟表明，对于较长的序列，基于成对差异或分离位点数的估计远不如利用整棵基因树的估计有效。一个理想情形可以说明其中的道理：若基因树连同各阶段的等待时间都已知（以期望突变数计量），θ 的信息来自 $n - 1$ 个相互独立的指数等待时间，最大似然估计的方差为 $\theta^{2}/(n-1)$，随 $n$ 按 $1/n$ 下降，远快于 $\hat\theta_W$。当然，只有当序列足够长、树上的突变足以准确确定各段枝长时，实际估计才能接近这一界限。

---

## 6 实际数据中的几个问题

**区段与位点。** 上文的 θ 指整个区段；除以区段长度即得每个位点的 θ，也就是 Day 033 按位点计算的核苷酸多样性。无限位点模型要求每个位点的 θ 很小。若同一位点在不同谱系上发生过多次突变，$S$ 与成对差异都会少计突变，两种估计量都会偏低，需要改用有限位点的突变模型校正。

**测序错误。** 只出现在单条序列中的测序错误，在数据中表现为单例变异：它使 $S$ 增加 1、$\hat\theta_W$ 增加 $1/a_n$，而只使 $\hat\theta_\pi$ 增加 $2/n$。错误总数与序列条数成正比，$a_n$ 却只按对数增长，因此 $\hat\theta_W$ 的偏差随样本增大而增大，$\hat\theta_\pi$ 的偏差则与 $n$ 无关。设真实的 $\theta = 10$，每条序列平均有 0.1 个错误：$n = 50$ 时 $\hat\theta_W$ 偏高约 11%，$\hat\theta_\pi$ 偏高 2%；$n = 500$ 时 $\hat\theta_W$ 偏高约 74%，$\hat\theta_\pi$ 仍只偏高 2%（练习 6）。中性条件下，样本中真实单例位点数的期望恰为 θ，与 $n$ 无关（Day 045 推导）；$n = 500$ 时，错误造成的单例已是真实单例的 5 倍。大样本测序研究因此需要严格过滤低频变异，或者使用对单例不敏感的统计量。

**确认偏倚。** SNP 芯片只收录在一组发现样本（discovery panel）中呈多态的位点。若发现样本含 $d$ 条序列，群体频率为 $x$ 的变异被收录的概率为 $1 - x^{d} - (1-x)^{d}$，稀有变异因而被系统地漏掉（练习 6）。用芯片数据计算的 $S$ 主要反映芯片的设计，而不是研究样本的谱系，$\hat\theta_W$ 因而失去意义，频率分布也偏向中频变异。这种**确认偏倚**（ascertainment bias）在比较不同群体时尤其麻烦：若发现样本主要来自某一群体，芯片收录的位点就会偏向在该群体中常见的变异，其他群体特有的变异则多被漏掉。

---

## 7 案例研究：*Adh* 位点的核苷酸多态性

**问题** Lewontin 与 Hubby（1966）用蛋白质电泳在拟暗果蝇（*Drosophila pseudoobscura*）中发现了大量多态（Day 028），但电泳只能检出改变蛋白质迁移率的氨基酸替换，DNA 层次的变异仍然不可见。基因序列中究竟有多少多态？它们位于何处？

**方法** Kreitman（1983）测定了来自五个自然群体的 11 个黑腹果蝇乙醇脱氢酶基因（*Adh*）克隆的序列，并逐一比较了它们之间的差异。

**结果** 11 条序列中共有 43 处多态，其中只有一处改变氨基酸，它正是几乎所有自然群体中都存在的快（F）、慢（S）两种电泳变异的成因。作者认为，*Adh* 上的大多数氨基酸改变都会受到有害的选择。

**意义** 这组数据是本讲估计量的一个好例子。$n = 11$ 时 $a_{11} = 2.929$，$\hat\theta_W = 43/2.929 \approx 14.7$（以整个测序区段计）。若只考虑突变的泊松随机性，$\hat\theta_W$ 的标准差约为 2.2；把谱系的随机性也算进去（假定区段内不重组），标准差约为 6.6，变异系数约 0.45。用检验反演法求 θ 的 95% 置信区间，前者约为 10.6–19.8，后者约为 6.7–38.9，上下限相差近 6 倍（练习 5）。43 个分离位点看似不少，但它们都来自同一棵基因树，关于 θ 的信息相当有限。这一区间还依赖几个假定。第一，区段内的重组会使不同片段的谱系部分独立，真实的不确定性应介于上述两个区间之间。第二，样本来自五个群体，群体结构会改变谱系的形状（Day 046）。第三，中性假定本身需要检验，比较同义与非同义多态、比较多态与种间分歧的方法将在 Day 073–074 介绍。尽管如此，Kreitman 的工作是最早在 DNA 序列层次上系统调查自然群体多态性的研究之一，使中性与选择之争得以在核苷酸水平上展开（Day 004）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 溯祖与中性多样性的部分，与第 2–5 节对照，约 20 分钟 |
| 必读 | Holsinger，[*The Coalescent*](https://darwin.eeb.uconn.edu/eeb348-notes/coalescent.html)（UConn EEB 348 讲义） | 共同祖先的时间、它与有效群体大小的关系以及 Kingman 溯祖，约 20 分钟 |
| 精读 | Tajima（1983）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202167) | 在无选择、无重组的有限群体中研究 DNA 序列间的进化关系；重点读成对差异数的期望与方差 |
| 选读 | Pluzhnikov & Donnelly（1996）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207616) | 给定测序总量时如何分配样本数与序列长度 |
| 选读 | Felsenstein（2006）：[作者主页全文](https://felsenst.github.io/papers/coalpower/coalpower.pdf) | 增加位点、样本还是序列长度：溯祖似然估计的精度比较 |
| 选读 | Nielsen（2016）：[机构库全文](https://escholarship.org/content/qt5vb5293r/qt5vb5293r.pdf) | 回顾 Tajima（1983）及其对现代群体遗传学的影响 |

---

## 思考与练习

1. **（推导与计算）** TMRCA 的分布。(a) 证明 $\mathrm{E}[T_{\mathrm{MRCA}}] = 2(1 - 1/n)$，并利用 $1/[k(k-1)] = 1/(k-1) - 1/k$ 把 $\mathrm{Var}(T_{\mathrm{MRCA}})$ 写成几个平方和的组合，求其 $n \to \infty$ 的极限。(b) 设 $2N = 20000$，以代为单位，求 $n$ 为 2、10、100 时 TMRCA 的均值，以及 $n = 10$ 与 $n \to \infty$ 时的标准差。(c) $n = 10$ 时，$T_2$ 占 TMRCA 期望与方差的比例各是多少？多测样本能否更准确地确定一个位点的 TMRCA？
2. **（推导与模拟）** 样本与群体的 MRCA。(a) 设群体谱系根部两支的后代所占比例为 $U$ 与 $1 - U$，$U \sim \mathrm{Uniform}(0, 1)$。证明随机样本的 MRCA 即群体 MRCA 的概率为 $(n-1)/(n+1)$，并求 $n$ 为 2、5、10、20、50 时的数值。(b) 从根部向现在看，若每次分支都等概率地发生在当前任一谱系上，证明谱系数为 $t$ 时，左支的谱系数在 $1, 2, \ldots, t-1$ 上均匀分布。(c) 写一段程序，对 $M = 20$ 条谱系按 Kingman 溯祖逐次随机合并，记录根部两支中较小一支的谱系数 $m$，估计 $\Pr(m = 1)$ 与 $\Pr(m = 10)$，并与理论值比较。(d) 结合 (a) 解释为什么 TMRCA 的期望几乎不随样本大小增长。
3. **（推导与计算）** 总枝长与分离位点数。(a) 证明 $kT_k$ 服从速率为 $(k-1)/2$ 的指数分布，由此得到 $\mathrm{E}[L_n] = 2a_n$ 与 $\mathrm{Var}(L_n) = 4b_n$。(b) 由 $S \mid L_n \sim \mathrm{Poisson}(\theta L_n/2)$ 与全方差公式推导 $\mathrm{E}[S]$ 与 $\mathrm{Var}(S)$。(c) 设 $\theta = 10$，求 $n$ 为 10、100、1000 时的 $\mathrm{E}[S]$ 与 $L_n$ 的标准差。要使 $\mathrm{E}[S]$ 比 $n = 10$ 时增加一倍，样本至少要多大？
4. **（计算与模拟）** 两种估计量的精度。(a) $\theta = 10$、$n = 10$ 时，分别计算 $\hat\theta_W$ 与 $\hat\theta_\pi$ 的方差与标准差。(b) 对 $n = 50$ 与 $n = 1000$ 重复 (a)；$n \to \infty$ 时 $\hat\theta_\pi$ 的方差趋于何值？说明为什么 $n = 3$ 时两个估计量恒等。(c) 若总的 $\theta = 10$ 分布在 20 个相互独立、各自 $\theta = 0.5$ 的位点上，每个位点测 10 个样本，以各位点估计值之和估计总的 θ，两种估计量的标准差各是多少？与 (b) 比较。(d) 写一段模拟程序（$n = 10$，$\theta = 10$，不重组）检验 (a) 的结果，并估计 $S$ 与 $\hat\theta_\pi$ 的相关系数。
5. **（计算与模拟）** Kreitman 的 *Adh* 数据。(a) $n = 11$、$S = 43$，求 $a_{11}$、$b_{11}$ 与 $\hat\theta_W$。(b) 以 $\hat\theta_W$ 代替 θ，分别求只考虑泊松随机性、以及同时考虑谱系随机性（不重组）时 $\hat\theta_W$ 的标准差。(c) 用检验反演法求 θ 的 95% 置信区间：对每个候选的 θ，由模拟得到的 $L_{11}$ 计算 $\Pr(S \ge 43 \mid \theta)$ 与 $\Pr(S \le 43 \mid \theta)$，取两者都大于 0.025 的 θ 的范围；再与只考虑泊松随机性的区间比较。(d) 区段内若有重组，(c) 的区间会怎样变化？这一估计还依赖哪些假定？
6. **（分析与计算）** 测序错误与确认偏倚。(a) 为什么只出现在一条序列中的测序错误会表现为单例变异？它使 $S$、$\hat\theta_W$ 与 $\hat\theta_\pi$ 各增加多少？(b) 设某区段真实的 $\theta = 10$，每条序列平均含 0.1 个错误，且各错误位于不同位点。求 $n = 50$ 与 $n = 500$ 时两种估计量的偏差及其占 θ 的百分比。已知中性条件下真实单例位点数的期望为 θ，$n = 500$ 时错误单例与真实单例的数目之比约为多少？(c) 某 SNP 芯片只收录在 $d = 4$ 条发现序列中呈多态的位点。求群体频率 $x$ 为 0.05 与 0.5 的变异被收录的概率，并说明用芯片数据计算 $\hat\theta_W$ 或比较群体间的多样性会遇到什么问题。

<details>
<summary>答案要点</summary>

1. (a) 期望见第 2.1 节。$\mathrm{Var}(T_k) = 4[1/(k-1) - 1/k]^{2} = 4[1/(k-1)^{2} + 1/k^{2} - 2/(k(k-1))]$，求和得 $\mathrm{Var}(T_{\mathrm{MRCA}}) = 4\bigl[\sum_{j=1}^{n-1} j^{-2} + \sum_{j=2}^{n} j^{-2} - 2(1 - 1/n)\bigr]$。$n = 2$ 时为 1，即 $\mathrm{Exp}(1)$ 的方差；$n \to \infty$ 时趋于 $4(\pi^{2}/6 + \pi^{2}/6 - 1 - 2) = 4\pi^{2}/3 - 12 \approx 1.1595$。(b) 均值分别为 20000、36000、39600 代。标准差在 $n = 10$ 时为 1.0762 个单位（约 21523 代），$n \to \infty$ 时为 1.0768 个单位（约 21536 代）。(c) 期望之比为 $1/1.8 \approx 0.556$，方差之比为 $1/1.1581 \approx 0.863$（$n \to \infty$ 时分别为 0.5 与 0.862）。TMRCA 主要由最后一次合并决定，而这次合并是群体谱系的属性，增加样本几乎不改变它的分布；要更准确地了解群体谱系的深度，只能依靠更多相互独立的位点。
2. (a) 样本的 MRCA 等于群体 MRCA，当且仅当样本同时含有根部两支的后代。给定 $U$，$n$ 个拷贝全部落在同一支的概率为 $U^{n} + (1-U)^{n}$，而 $\mathrm{E}[U^{n}] = \int_0^1 u^{n}\,du = 1/(n+1)$，故所求概率为 $1 - 2/(n+1) = (n-1)/(n+1)$，数值依次为 0.333、0.667、0.818、0.905、0.961。(b) 这是从两支各一条谱系出发的 Pólya 坛子：$t$ 条谱系中左支有 $l$ 条时，下一次分支落在左支的概率为 $l/t$。若 $\Pr_t(l) = 1/(t-1)$ 对 $l = 1, \ldots, t-1$ 成立，则 $\Pr_{t+1}(l) = \Pr_t(l-1)\,\frac{l-1}{t} + \Pr_t(l)\,\frac{t-l}{t} = \frac{1}{t-1}\cdot\frac{t-1}{t} = \frac{1}{t}$（两端的情形同理），由归纳法得证；$t \to \infty$ 时左支所占比例趋于 $(0, 1)$ 上的均匀分布。(c) 左支谱系数在 1–19 上均匀时，$\Pr(m = 1) = 2/19 \approx 0.105$，$\Pr(m = 10) = 1/19 \approx 0.053$。模拟 2 万次得 0.1046 与 0.0522。再对 $M = 1000$ 抽取 5000 次根部分割，按超几何分布计算 $n$ 个样本同时含两支后代的概率，得 0.3335、0.6676、0.8214、0.9097、0.9650，与 (a) 一致。(d) $n = 10$ 时样本已有 82% 的概率共享群体的 MRCA，此时样本的 TMRCA 就是群体的 TMRCA；新增的样本主要以较短的末端枝接入树中，只能使 TMRCA 的期望从 1.8 增加到至多 2。
3. (a) 若 $T_k \sim \mathrm{Exp}(\lambda)$，则 $kT_k \sim \mathrm{Exp}(\lambda/k)$；$\lambda = k(k-1)/2$ 时速率为 $(k-1)/2$，均值 $2/(k-1)$，方差 $4/(k-1)^{2}$。各项独立，对 $k = 2, \ldots, n$ 求和即得。(b) $\mathrm{E}[S] = \mathrm{E}[\theta L_n/2] = \theta a_n$；$\mathrm{Var}(S) = \mathrm{E}[\mathrm{Var}(S \mid L_n)] + \mathrm{Var}(\mathrm{E}[S \mid L_n]) = \theta a_n + (\theta/2)^{2} \cdot 4b_n = \theta a_n + \theta^{2} b_n$。(c) $\mathrm{E}[S]$ 依次为 28.29、51.77、74.84；$L_n$ 的标准差 $2\sqrt{b_n}$ 依次为 2.482、2.557、2.564，上界为 $2\pi/\sqrt{6} \approx 2.565$。要求 $a_n \ge 2a_{10} = 5.658$，而 $a_{161} = 5.656$，$a_{162} = 5.662$，故 $n$ 至少为 162。
4. (a) $\mathrm{Var}(\hat\theta_W) = 10/2.829 + 100 \times 1.5398/2.829^{2} = 3.535 + 19.240 = 22.775$，标准差 4.77；$\mathrm{Var}(\hat\theta_\pi) = 110/27 + 22600/810 = 4.074 + 27.901 = 31.975$，标准差 5.65。(b) $n = 50$ 时方差分别为 10.33 与 26.63（标准差 3.21 与 5.16）；$n = 1000$ 时为 4.27 与 25.61（标准差 2.07 与 5.06）。$\hat\theta_\pi$ 的方差趋于 $\theta/3 + 2\theta^{2}/9 = 25.56$（标准差 5.06）。$n = 3$ 时，无论突变落在哪一枝，它都把三条序列分为一条与两条，每个分离位点在 3 个序列对中造成 2 个差异，故 $\hat\theta_\pi = 2S/3 = S/a_3 = \hat\theta_W$。(c) $\hat\theta_W$ 之和的方差为 $20 \times (0.5/a_{10} + 0.25\,b_{10}/a_{10}^{2}) = 4.497$，标准差 2.12；成对差异之和的方差为 5.469，标准差 2.34。前者与单个位点测 1000 个样本相当，后者远小于单个位点上 $\hat\theta_\pi$ 在任何样本大小下的方差。(d) 模拟 40 万次，两个估计量的均值都约为 10，方差分别为 22.66 与 31.76（理论值 22.77 与 31.98），$S$ 与 $\hat\theta_\pi$ 的相关系数约为 0.92：两者来自同一棵树，误差高度相关。
5. (a) $a_{11} = 2.929$，$b_{11} = 1.550$，$\hat\theta_W = 14.68$。(b) 只考虑泊松随机性时标准差为 $\sqrt{\hat\theta_W/a_{11}} \approx 2.24$；同时考虑谱系随机性时为 $\sqrt{\hat\theta_W/a_{11} + \hat\theta_W^{2} b_{11}/a_{11}^{2}} \approx 6.63$，变异系数 0.45。相应地，$S$ 的标准差约为 19.4，而泊松部分只有约 6.6。(c) 用 40 万个模拟的 $L_{11}$ 计算，95% 区间约为 6.7–38.9；只考虑泊松随机性（$S \sim \mathrm{Poisson}(\theta a_{11})$）时约为 10.6–19.8。前者宽得多，且明显右偏。(d) 重组使区段内不同片段的谱系部分独立，谱系方差减小，区间会变窄，但不会窄于泊松区间。其他假定包括中性、群体大小恒定、样本来自单个随机交配群体（实际来自五个群体）以及无限位点模型；任何一条不成立，区间都可能偏离。
6. (a) 错误只发生在一条序列上，相当于在该序列的末端枝上加了一个"突变"：$S$ 增加 1，$\hat\theta_W$ 增加 $1/a_n$；该位点在 $n - 1$ 个序列对中造成差异，$\hat\theta_\pi$ 增加 $(n-1)/\binom{n}{2} = 2/n$。(b) $n = 50$ 时共约 5 个错误，$\hat\theta_W$ 偏高 $5/4.479 \approx 1.12$（11%），$\hat\theta_\pi$ 偏高 $5 \times 2/50 = 0.20$（2%）。$n = 500$ 时共约 50 个错误，$\hat\theta_W$ 偏高 $50/6.791 \approx 7.36$（74%），$\hat\theta_\pi$ 仍偏高 0.20（2%）。错误单例与真实单例之比约为 50 : 10，即 5 倍。(c) 收录概率为 $1 - x^{4} - (1-x)^{4}$：$x = 0.05$ 时约为 0.185，$x = 0.5$ 时为 0.875。芯片上的位点数主要由发现样本的大小与组成决定，与研究样本的谱系无关，$\hat\theta_W$ 因而没有意义；频率分布偏向中频变异，会使 Tajima's D 一类统计量偏正。若发现样本主要来自某一群体，在该群体中常见的变异更容易被收录，其他群体特有的变异多被漏掉，比较群体间的多样性时会产生系统偏差。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 最近共同祖先时间 | time to the most recent common ancestor (TMRCA) | 样本全部谱系合并为一条所需的时间；Kingman 溯祖下期望为 2(1−1/n) 个溯祖时间单位，主要由最后一次合并决定 |
| 总枝长 | total branch length | 基因树所有枝长之和，决定树上积累的中性突变数；Kingman 溯祖下期望为调和数的 2 倍，只随样本大小对数增长 |
| 调和数 | harmonic number | 此处指 1 + 1/2 + … + 1/(n−1)，约为 ln(n−1) + 0.577；分离位点数期望与 Watterson 估计量中的系数 |
| 分离位点 | segregating site | 样本中存在两种或以上状态的核苷酸位点；无限位点模型下每个分离位点对应基因树上的一次突变 |
| Watterson 估计量 | Watterson's estimator | 以分离位点数除以调和数估计 θ；标准中性模型下无偏，样本较大时方差小于 Tajima 估计量，但对测序错误敏感 |
| Tajima 估计量 | Tajima's estimator | 以样本中序列两两差异数的平均值估计 θ；标准中性模型下无偏，对中频变异赋予较大权重，方差随样本增大趋于一个不为零的下限 |
| 无偏估计量 | unbiased estimator | 期望等于被估参数的估计量；无偏并不意味着精确，单个位点上的 θ 估计量方差可以很大 |
| 谱系方差 | genealogical variance | 估计量方差中由基因树形状与枝长的随机性引起的部分；不能靠加长不重组的序列消除，增加样本收效甚微，主要靠增加相互独立的位点降低 |
| 单例变异 | singleton | 在样本中只出现在一条序列上的变异；测序错误多表现为单例变异 |
| 确认偏倚 | ascertainment bias | 变异位点在特定发现样本中筛选得到，所得位点集合的频率分布因而系统地偏离总体；SNP 芯片数据低估稀有变异 |

---

## 参考文献

- Felsenstein, J. (1992). Estimating effective population size from samples of sequences: Inefficiency of pairwise and segregating sites as compared to phylogenetic estimates. *Genetical Research, 59*(2), 139–147. https://doi.org/10.1017/S0016672300030354 ［[作者主页全文](https://felsenst.github.io/papers/ne/ne.pdf)］
- Felsenstein, J. (2006). Accuracy of coalescent likelihood estimates: Do we need more sites, more sequences, or more loci? *Molecular Biology and Evolution, 23*(3), 691–700. https://doi.org/10.1093/molbev/msj079 ［[作者主页全文](https://felsenst.github.io/papers/coalpower/coalpower.pdf)］
- Kreitman, M. (1983). Nucleotide polymorphism at the alcohol dehydrogenase locus of *Drosophila melanogaster*. *Nature, 304*(5925), 412–417. https://doi.org/10.1038/304412a0
- Lewontin, R. C., & Hubby, J. L. (1966). A molecular approach to the study of genic heterozygosity in natural populations. II. Amount of variation and degree of heterozygosity in natural populations of *Drosophila pseudoobscura*. *Genetics, 54*(2), 595–609. https://doi.org/10.1093/genetics/54.2.595 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1211186)］
- Nielsen, R. (2016). Fumio Tajima and the origin of modern population genetics. *Genetics, 204*(2), 389–390. https://doi.org/10.1534/genetics.116.195271 ［[机构库全文](https://escholarship.org/content/qt5vb5293r/qt5vb5293r.pdf)］
- Pluzhnikov, A., & Donnelly, P. (1996). Optimal sequencing strategies for surveying molecular genetic diversity. *Genetics, 144*(3), 1247–1262. https://doi.org/10.1093/genetics/144.3.1247 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1207616)］
- Saunders, I. W., Tavaré, S., & Watterson, G. A. (1984). On the genealogy of nested subsamples from a haploid population. *Advances in Applied Probability, 16*(3), 471–491. https://doi.org/10.2307/1427151
- Tajima, F. (1983). Evolutionary relationship of DNA sequences in finite populations. *Genetics, 105*(2), 437–460. https://doi.org/10.1093/genetics/105.2.437 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202167)］
- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics, 123*(3), 585–595. https://doi.org/10.1093/genetics/123.3.585 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203831)］
- Watterson, G. A. (1975). On the number of segregating sites in genetical models without recombination. *Theoretical Population Biology, 7*(2), 256–276. https://doi.org/10.1016/0040-5809(75)90020-9

**网络资源**（访问日期 2026-12-16）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Holsinger, K. E. (n.d.). *The coalescent* [Lecture notes, EEB 348]. University of Connecticut. https://darwin.eeb.uconn.edu/eeb348-notes/coalescent.html

---

**上一讲** [Day 043 · 溯祖 I：Kingman 溯祖](day043-kingman-coalescent.md) ｜ **下一讲** [Day 045 · 溯祖 III：人口历史与位点频谱（SFS）](day045-demography-site-frequency-spectrum.md)
