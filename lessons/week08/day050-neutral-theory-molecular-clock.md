# Day 050 · 中性理论与分子钟

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 中性理论、近中性理论与连锁选择 ｜ **发布日期** 2026-12-22 ｜ **建议用时** 约 110 分钟（讲义 35′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 5 章 *The Population Genetics of Divergence and Molecular Substitution*；Kimura & Ohta（1974）*On some principles governing molecular evolution*
> **关键词** neutral theory · neutral substitution rate · molecular clock · conditional fixation time · polymorphism as a phase of molecular evolution · gene divergence time · ancestral polymorphism · multiple hits · Poisson clock · index of dispersion · overdispersed molecular clock · episodic molecular clock · lineage effect · generation-time effect · overlapping generations · proportion of adaptive substitutions · neutralist–selectionist debate

## 学习目标

完成本讲后，应能够：

1. 从突变–固定与谱系两个角度推导中性替代速率等于突变率，说明它为什么与 $N_e$ 及其历史变化无关，并指出世代重叠、不对称空间结构等使这一结论失效的条件；
2. 区分基因的分化时间与物种的分化时间，用中性分化估计分歧时间，并估算多重替代、祖先多态性与世代时间造成的偏差；
3. 把群体内多态与种间替代看作同一过程的两个阶段，计算正在走向固定的中性突变数，并说明这一关系为什么是 HKA 与 MK 检验的基础；
4. 用离散指数刻画分子钟的随机性，推导谱系效应与祖先多态性造成的过度离散，并解释 Gillespie（1984）与 Bedford 等（2008）的发现；
5. 区分中性理论作为经验主张与作为零模型的两种角色，评价 Kern & Hahn（2018）、Jensen 等（2019）与 Galtier（2016）的论据。

---

## 1 中性理论的主张

### 1.1 原始论证与 Kimura–Ohta 原则

Day 004 介绍了中性理论的提出：Kimura（1968）由哺乳类的氨基酸替代速率推算出极高的全基因组替代速率，认为只有当大多数替代是中性时，它才能与选择的代价（Day 034）相容。King 与 Jukes（1969）独立提出了相近的观点，其论据包括：氨基酸替代速率在不同谱系之间大致恒定；蛋白质的氨基酸组成可以由核苷酸频率与遗传密码预测，正如随机替代所预期的那样。Kimura（1983）的专著对这些论证作了系统的总结。

Kimura 与 Ohta（1974）把分子进化的经验规律归纳为五条原则，其中三条与本讲直接相关：（1）对每一种蛋白质，只要其功能与三级结构基本不变，每个位点每年的替代速率大致恒定；（2）功能上较不重要的分子，或分子中较不重要的部分，进化得较快；（5）在进化中，明确有害突变的选择性清除与中性或极轻微有害突变的随机固定，远比明确有利突变的正选择频繁。

第（5）条值得逐字读。它既不否认有害突变占新突变的多数，也不否认正选择的存在，而是一个关于**频率**的主张：在被固定的分子变化中，由漂变固定的中性或近中性突变占多数。第（2）条是功能约束的预测：设新突变中中性者的比例为 $f_0$，则替代速率 $k = f_0\mu$（Day 004 第 2.3 节）。不受功能约束的序列应以接近突变率的速率进化。Li、Gojobori 与 Nei（1981）发现，当时新发现的三个假基因替代速率极高，并以此作为中性进化的范例。

### 1.2 经验主张与零模型

中性理论扮演两种角色。作为**经验主张**，它断言大多数分子替代与多态是中性的；这一断言可能对某些类群、某些类别的位点成立，对另一些则不成立。作为**零模型**，它只用少数参数（突变率、有效群体大小与时间）就给出关于多态与分化的定量预测（表 1）。即使中性理论作为经验主张在某个类群中被否定，这些预测仍是检验选择的基准。后文将看到，当代争论的相当一部分源于这两种角色的混淆。

**表 1** 严格中性模型的定量预测（每位点；$g$ 为世代时间，$\tau$ 为物种分化以来的代数，$N_A$ 为祖先群体大小）

| 量 | 中性期望 | 是否依赖 $N_e$ | 讨论 |
|---|---|---|---|
| 每代替代速率 | $f_0\mu$ | 否 | 第 2.1 节；Day 072 |
| 每年替代速率 | $f_0\mu/g$ | 否，但依赖世代时间 | 第 3.3 节；Day 094 |
| 一个谱系上的替代数 | 泊松分布，离散指数为 1 | 否 | 第 3.1 节 |
| 两物种之间的差异 | $2\mu(\tau + 2N_A)$ | 仅通过 $N_A$ | 第 2.2 节；Day 046 |
| 群体内多样性 | $4N_e\mu$ | 正比于 $N_e$ | Day 033；Day 054 |
| 多态与分化之比 | 在不同基因座、不同类别的位点之间相同 | 依赖，但与 $\mu$ 无关 | 第 2.3 节；Day 073–074 |

---

## 2 中性替代速率

### 2.1 正向推导：为什么与 $N_e$ 无关

Day 004 的推导是：每代产生 $2N\mu$ 个新的中性突变，每个以其初始频率 $1/(2N)$ 的概率固定（Day 030），故替代速率 $k = 2N\mu \cdot 1/(2N) = \mu$。群体越大，产生的突变越多，但每个突变固定的机会越小，两者恰好抵消。

这一抵消并不要求群体大小恒定。在 Wright–Fisher 模型中，无论各代的群体大小如何变化，中性等位基因的频率都满足 $\mathrm{E}[p_{t+1} \mid p_t] = p_t$。频率是一个有界鞅，终将被吸收于 0 或 1，因而固定概率等于初始频率。第 $t$ 代出现的突变初始频率为 $1/[2N(t)]$，该代产生的 $2N(t)\mu$ 个突变平均贡献 $\mu$ 个替代。因此，无论 $N(t)$ 怎样变化，长期替代速率都是每代 $\mu$。群体内多样性则不同，它取决于各代大小的调和平均（Day 031）：若群体交替经历 100 代 $N = 10^{3}$ 与 100 代 $N = 10^{5}$，长期 $N_e \approx 1980$，只有算术平均的约 1/25，而替代速率不变（练习 1）。

选择改变了这一图景。对加性选择，记 $S = 2N_e s$，替代速率为（Day 032 第 4.2 节）

$$k = \mu\,\frac{S}{1 - e^{-S}} .$$

有利突变（$S \gg 1$）的替代速率约为 $\mu S$，随 $N_e$ 增大；有害突变（$S \ll -1$）约为 $\mu|S|e^{-|S|}$，随 $N_e$ 增大而迅速减小。可见，"替代速率与 $N_e$ 无关"是严格中性的特征性预测；比较有效群体大小不同的物种，可以检验替代是否中性（第 5 节）。

### 2.2 谱系视角：分化与基因的分化时间

溯祖框架给出更直接的论证。中性突变不影响谱系（Day 043、Day 048），它们沿任何一条谱系都以每代每位点 $\mu$ 的速率独立地发生。两条序列之间的差异，就是它们到最近共同祖先的两条谱系上的突变。$N_e$ 只影响谱系有多长，不影响突变在谱系上积累的速率。

对分别取自两个物种的序列，**基因的分化时间** $T_g$ 等于物种分化时间 $\tau$ 加上两条谱系在祖先群体中的溯祖时间（Day 046）：

$$\mathrm{E}[T_g] = \tau + 2N_A, \qquad \mathrm{E}[d] = 2\mu(\tau + 2N_A) .$$

由此可得两点。第一，以 $d/(2\mu)$ 估计的是基因的分化时间，而不是物种的分化时间；后者还需扣除祖先多态性的贡献 $2N_A$。当 $\tau$ 与 $2N_A$ 处于同一量级时，这一偏差不可忽略：设 $\mu = 1.2 \times 10^{-8}$、$N_A = 5 \times 10^{4}$，由 1.5% 的中性差异得到的基因分化时间约 63 万代，其中约 16% 来自祖先多态性（练习 3）。第二，实际观测到的是差异位点的比例 $p$，而同一位点可能发生不止一次替代，即**多重替代**（multiple hits），因此需要用替代模型校正。例如在 JC69 模型下 $d = -\tfrac{3}{4}\ln(1 - \tfrac{4}{3}p)$（Day 093）。$p$ 较小时校正很小（$p = 0.015$ 时约 1%），分化很深时则很大。

### 2.3 多态与替代：同一过程的两个阶段

Kimura 与 Ohta（1971）提出，蛋白质多态是分子进化的一个阶段：群体内的中性多态，就是正在漂变、终将固定或丢失的突变。这一观点可以定量化。在一个中性位点上，终将固定的突变以每代 $\mu$ 的速率产生，每个在固定前平均分离约 $4N$ 代（条件固定时间；Kimura & Ohta 1969；Day 030）。在平衡态，任一时刻群体中"终将固定"的分离突变的期望数，等于产生速率乘以平均持续时间：

$$\mu \times 4N = \theta .$$

用位点频谱可以独立地验证这一结果。在整个群体中，派生等位基因有 $i$ 个拷贝的中性分离位点的期望数为 $\theta/i$（Day 045），每个以 $i/(2N)$ 的概率最终固定，求和得 $\theta(2N - 1)/(2N) \approx \theta$。分离位点总数约为 $\theta a_{2N}$，所以只有约 $1/a_{2N}$ 的分离位点终将成为替代，$N = 10^{4}$ 时约 9.5%（练习 2）。

这一关系的意义在于，群体内多样性（$4N_e\mu$）与种间分化（$2\mu(\tau + 2N_A)$）都正比于同一个 $\mu$。不同基因座的突变率可以相差很大，但在中性条件下，多态与分化之比不应随基因座系统地变化。HKA 检验比较不同基因座的这一比值（Day 074），MK 检验比较同一基因中同义与非同义位点的这一比值（Day 073）。中性理论之所以能成为零模型，正是因为它把两个时间尺度上的数据联系了起来。

### 2.4 成立的条件

$k = \mu$ 的推导依赖若干假设：每代突变率恒定；所考虑的位点上的突变严格中性；群体是世代不重叠的单一群体，或结构对称的群体。最后一条尤其值得推敲。Balloux 与 Lehmann（2012）指出，在世代重叠时，中性替代速率会随群体大小的波动而改变；他们认为群体波动与世代重叠在自然群体中是常态而非例外，因而可能是谱系内与谱系间速率差异的来源之一。Allen 等（2015）在空间结构固定的无性单倍体模型中证明，不对称的空间结构可以使中性替代速率 $K$ 高于或低于突变率 $u$：若各位置的死亡率相同，或每个位置的出生率等于其死亡率，则 $K = u$；若各位置的出生率相同，则 $K \le u$；一般情形下，$K$ 可以取 0 与 $Nu$ 之间的任何值。直观地说，新突变出现在各位置的速率与它们在各位置的固定概率都取决于空间结构，只有在特定的对称条件下，两者才恰好抵消。

---

## 3 分子钟作为随机过程

### 3.1 泊松钟与离散指数

若替代沿一个谱系以恒定速率独立地发生，一段时间内的替代数 $K$ 服从泊松分布，$\mathrm{Var}(K) = \mathrm{E}[K]$。因此**离散指数**（index of dispersion）

$$R = \frac{\mathrm{Var}(K)}{\mathrm{E}[K]}$$

等于 1；$R > 1$ 称为过度离散（overdispersion）。Langley 与 Fitch（1974）发展了在给定系统发育树上检验氨基酸替代是否符合泊松钟的方法。Gillespie（1984）用 $R$ 分析蛋白质的替代，发现分子钟是过度离散的。他据此认为，蛋白质进化是**阵发性**的，短暂的快速进化与漫长的缓慢进化交替出现；这一模式与中性等位基因理论不相容，分子钟的标准解释需要修正。

### 3.2 过度离散的非选择来源

然而，$R > 1$ 本身并不意味着选择。至少有两类中性机制可以产生过度离散。

**谱系效应**（lineage effect）。若不同谱系的速率不同，例如世代时间或每代突变率不同，$K$ 就是泊松分布的混合。设谱系的速率因子 $X$ 的均值为 1、变异系数为 $c$，给定 $X$ 时 $K \sim \mathrm{Poisson}(mX)$。由全方差公式，

$$R = 1 + c^{2}m .$$

$R$ 随期望替代数 $m$ 线性增长：$c = 0.2$ 时，$m = 10$ 给出 $R = 1.4$，$m = 1000$ 给出 $R = 41$。比较的替代越多，越小的速率差异就足以造成可观的过度离散。

**基因分化时间的随机性**。即使所有谱系的速率相同，两物种之间的差异数也不是单纯的泊松变量，因为基因的分化时间 $T_g = \tau + T_A$ 本身是随机的，其中 $T_A$ 是祖先群体中的溯祖时间，近似服从均值为 $2N_A$ 的指数分布。对长为 $L$ 的序列，

$$\mathrm{Var}(K) = 2\mu L(\tau + 2N_A) + (2\mu L)^{2}(2N_A)^{2}, \qquad R = 1 + \frac{2\mu L\,(2N_A)^{2}}{\tau + 2N_A} .$$

取 $\mu = 10^{-8}$、$N_A = 5 \times 10^{4}$、$\tau = 10^{6}$ 代，$L = 1$ kb 时 $R \approx 1.18$，$L = 10$ kb 时 $R \approx 2.82$。下面的程序用 msprime 模拟后一种情形：

```python
import msprime, numpy as np
dem = msprime.Demography()
for name, size in (("A", 10_000), ("B", 10_000), ("ANC", 50_000)):
    dem.add_population(name=name, initial_size=size)
dem.add_population_split(time=1_000_000, derived=["A", "B"], ancestral="ANC")
samples = [msprime.SampleSet(1, population=p, ploidy=1) for p in ("A", "B")]
L, reps = 10_000, 20_000
sims = msprime.sim_ancestry(samples, demography=dem, sequence_length=L,
                            num_replicates=reps, random_seed=72)
K = np.array([msprime.sim_mutations(ts, rate=1e-8, discrete_genome=False,
                                    random_seed=i + 1).num_sites
              for i, ts in enumerate(sims)])
print(K.mean(), K.var(ddof=1) / K.mean())   # 220.18 2.894
```

它给出 $\mathrm{E}[K] \approx 220.2$、$R \approx 2.89$。$R$ 的自助法标准误约 0.05，与理论值 2.82 之差约 1.6 个标准误。$L = 1$ kb、重复 10 万次时得到 $R = 1.186 \pm 0.006$，理论值为 1.182。

Bedford、Wapinski 与 Hartl（2008）计算了 4 种酵母、5 种果蝇与 5 种哺乳动物的蛋白质替代的离散指数。酵母的蛋白质几乎没有过度离散，哺乳动物则明显过度离散；在果蝇与哺乳动物中，有效群体较小的 X 连锁基因比常染色体基因更为离散；跨类群看，过度离散的程度与有效群体大小强烈负相关。按严格中性理论，若各谱系的每代突变率与世代时间相同，$R$ 应接近 1，且与 $N_e$ 无关。这一负相关提示，过度离散中有一部分来自强度随 $N_e$ 变化的过程；它可能是什么，留到下一讲讨论（练习 6）。

### 3.3 每代还是每年：世代时间效应

中性理论预测的是**每代**恒定的替代速率，前提是每代突变率恒定。若谱系的世代时间不同，每年的速率就不同：世代较短的谱系每年积累更多中性替代，即**世代时间效应**（generation-time effect）。Wu 与 Li（1985）比较了啮齿类与人类谱系自分化以来的替代数，发现啮齿类谱系的同义替代约为人类谱系的 2.0 倍，非同义替代约为 1.3 倍；同义位点的差别大于非同义位点，他们认为这一结果更符合中性论而非选择论的观点。每代突变率本身也随生殖细胞的分裂次数与父亲年龄而变（Day 016）。因此，以每年为单位校准的分子钟，只能在世代时间与生活史相近的谱系之间近似通用；Day 094 将讨论松弛钟与化石校准。非同义位点的差别为什么较小，留待下一讲讨论。

---

## 4 中性论–选择论之争：今天在争什么

Day 004 第 2.5 节概述了这场争论的历史。基因组数据没有终结争论，而是改变了问题的形式。Kern 与 Hahn（2018）认为，中性理论从一开始就建立在不可靠的理论与经验证据之上，而基因组规模的数据已足以否定其普遍性。他们强调适应性变异在物种内与物种间的普遍性，以及重组率与多样性之间的正相关，即连锁选择广泛地塑造了基因组的多样性（Day 052–054），并主张寻求一个更全面的分子进化理论。Jensen 等（2019）反驳说，Kern 与 Hahn 对中性理论的定义过窄：Kimura 从未主张所有分子变化都是中性的（参见第 1.1 节的第 5 条原则），而支持普遍适应性替代的证据被夸大了。

把争论拆成三个问题，分歧所在就清楚了。其一，中性突变是否存在、漂变是否重要？双方都承认中性突变的存在。其二，种间替代中有多大比例是适应性的？这是一个经验问题，答案因类群而异，并且与 $N_e$ 有关（第 5 节）。其三，群体内多样性主要由 $N_e\mu$ 决定，还是由连锁选择决定？这是本周后半部分的主题（Day 052–054）。

值得注意的是，用来估计适应性替代比例的 MK 类方法，本身以同义位点为中性参照，以中性的多态–分化关系为零假设（第 2.3 节）。因此，即使中性理论作为对分子进化主体的描述在某些类群中被否定，它作为零模型的地位并未因此动摇。

---

## 5 案例研究：动物的适应性蛋白质进化与有效群体大小

**问题** 若适应受限于有利突变的供给，大群体应当更快地积累适应性替代（第 2.1 节：$k \approx \mu S$）。严格中性理论则预期，氨基酸替代中适应性的比例较低。跨越动物各类群的数据支持哪一种图景？Galtier（2016）检验了这一"有效群体大小假说"。

**方法** 作者整理了 44 对动物物种（包括昆虫、软体动物、环节动物、棘皮动物、爬行类、鸟类与哺乳类）数千个基因的编码序列，结合群体内多态与种间分化，估计氨基酸替代中适应性的比例 $\alpha$，以及以中性替代速率为单位的适应性替代速率 $\omega_a$（$\omega_a = \alpha\,\omega$，$\omega$ 为非同义与同义替代速率之比，Day 072）。他在已有估计方法的基础上，显式地模拟了有利突变对非同义多态的影响，并比较群体多样性（反映 $N_e$）相差很大的物种。

**结果** 在多数物种中 $\alpha$ 超过 50%，适应性替代在大多数动物的蛋白质进化中占主导地位，人类与其他灵长类则是明显的例外。$\alpha$ 与有效群体大小正相关，但数据不支持"大群体中适应性替代积累得更快"：$\omega_a$ 与群体多样性没有明显的关系。

**意义** 记 $\omega_{na}$ 为非适应性替代速率，则 $\alpha = \omega_a/(\omega_a + \omega_{na})$。若 $\omega_a$ 不随 $N_e$ 变化，$\alpha$ 随 $N_e$ 升高就只能来自 $\omega_{na}$ 随 $N_e$ 下降，即大群体中的轻微有害替代较少。这正是近中性理论的预测（Ohta 1973；Day 032 第 4.2 节；Day 051）。因此，这项研究同时提供了不利于严格中性理论与有利于近中性理论的证据：一方面，在多数动物中适应性替代并不罕见，与 Kimura–Ohta 第 5 条原则对蛋白质进化的概括不符；另一方面，$N_e$ 对蛋白质进化最清楚的影响落在非适应性部分，即漂变起作用的部分。它也提醒我们，跨物种比较适应性进化的速率时应使用 $\omega_a$，而不是 $\alpha$。这些估计依赖 MK 类方法的若干假设，如同义位点中性与适合度效应分布的模型（Day 073）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 5 章 The Population Genetics of Divergence and Molecular Substitution](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/05%3A_The_Population_Genetics_of_Divergence_and_Molecular_Substitution) | 中性替代速率的推导及其检验思路，对照第 2 节，约 30 分钟 |
| 精读 | Kimura & Ohta（1974）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC388569) | 分子进化的五条原则；注意第 5 条的措辞，约 15 分钟 |
| 精读 | King & Jukes（1969）：[Caltech 分子进化文献档案](https://authors.library.caltech.edu/5456/1/hrst.mit.edu/hrs/evolution/public/papers/kingjukes1969/kingjukes1969.html) | 《非达尔文进化》；读替代速率恒定与氨基酸组成的论证 |
| 选读 | Gillespie（1984）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC392283) | 离散指数与阵发性分子钟；对照第 3.1 节 |
| 选读 | Bedford et al.（2008）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2429890) | 过度离散与有效群体大小；练习 6 |
| 选读 | Galtier（2016）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4709115) | 第 5 节的案例研究 |
| 选读 | Kern & Hahn（2018）：[作者主页 PDF](https://hahnlab.sitehost.iu.edu/Publications/KernHahn2018.pdf)；Jensen et al.（2019）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6496948) | 当代争论的两方，宜对照阅读 |
| 选读 | EG 第 12 章，Kosiol & Anisimova（2019）：[Selection Acting on Genomes](https://doi.org/10.1007/978-1-4939-9074-0_12)（开放获取） | 在基因组中检测选择的方法综述（密码子模型、保守与加速区域、选择–突变模型等）；作为第 11 周的预习 |

---

## 思考与练习

1. **（推导与计算）** 群体大小变化下的替代速率。(a) 设 Wright–Fisher 群体第 $t$ 代的大小为 $N(t)$。利用 $\mathrm{E}[p_{t+1} \mid p_t] = p_t$ 说明第 $t$ 代出现的中性突变的固定概率为 $1/[2N(t)]$，并由此证明长期替代速率为每代 $\mu$，与 $N(t)$ 的历史无关。(b) 群体交替经历 100 代 $N = 10^{3}$ 与 100 代 $N = 10^{5}$，$\mu = 10^{-8}$。分别求两个阶段每代每位点新产生的中性突变数、单个突变的固定概率与替代速率；求长期 $N_e$ 与 $\theta$，并与按算术平均计算的值比较。(c) 根据 Balloux 与 Lehmann（2012），在什么条件下中性替代速率会依赖群体大小的波动？这对分子钟意味着什么？
2. **（计算）** 两个阶段。$N = N_e = 10^{4}$，$\mu = 10^{-8}$，考虑一段 1 Mb 的中性区段（无限位点）。(a) 整个群体每代产生多少个新突变？期望有多少个终将固定？平均多少代发生一次替代？(b) 一个终将固定的突变平均分离多少代？由"产生速率乘以平均持续时间"估计任一时刻群体中终将固定的分离位点数。(c) 由整个群体的位点频谱 $\mathrm{E}[\xi_i] = \theta/i$（$i = 1, \ldots, 2N - 1$）重新计算这一数目，并求它占全部分离位点的比例。(d) 说明这一结果与 HKA 检验的逻辑有什么联系。
3. **（计算）** 分歧时间。两个物种在一段 2 Mb 的中性区段上的差异比例为 $p = 0.015$。(a) 用 JC69 校正求每位点的替代数 $d$。(b) 设 $\mu = 1.2 \times 10^{-8}$（每代每位点）、世代时间为 20 年，求基因的分化时间（以代与百万年计）。(c) 设祖先群体大小 $N_A = 5 \times 10^{4}$，物种分化时间是多少？祖先多态性占基因分化时间的比例是多少？(d) 若改用在另一类群中校准的每年每位点 $10^{-9}$ 的速率，基因分化时间是多少？两个结果的差别说明了什么？
4. **（推导与模拟）** 离散指数。(a) 说明替代以恒定速率独立发生时 $R = 1$。(b) 证明第 3.2 节谱系效应模型中 $R = 1 + c^{2}m$，并计算 $c = 0.2$、$m = 10$、100、1000 时的 $R$。(c) 由 $T_g = \tau + T_A$ 与全方差公式推导第 3.2 节的 $\mathrm{Var}(K)$ 与 $R$；取 $\mu = 10^{-8}$、$N_A = 5 \times 10^{4}$、$\tau = 10^{6}$ 代，计算 $L = 1$ kb 与 10 kb 时的 $\mathrm{E}[K]$ 与 $R$，并运行第 3.2 节的程序加以验证。(d) 由 (b) 与 (c) 说明，用 $R > 1$ 推断选择时需要注意什么。
5. **（计算与文献评论）** $\alpha$ 与 $\omega_a$。(a) 物种 A 的 $\omega_a = 0.03$、$\omega_{na} = 0.17$，物种 B 的 $\omega_a = 0.03$、$\omega_{na} = 0.03$。求两者的 $\omega$ 与 $\alpha$。(b) 设一类非同义突变的 $s = -5 \times 10^{-5}$，比较 $N_e = 10^{4}$ 与 $10^{5}$ 时的 $k/\mu$（Day 032 第 4.2 节）。(c) 结合 (a)、(b) 与 Galtier（2016）的结果，解释为什么 $\alpha$ 与 $N_e$ 正相关，而 $\omega_a$ 与 $N_e$ 无明显关系。(d) 评价"高 $\alpha$ 估计否定了中性理论"这一说法。
6. **（讨论）** 分子钟的过度离散与 $N_e$。(a) 为什么在严格中性、各谱系的每代突变率与世代时间相同的条件下，$R$ 应接近 1 且与 $N_e$ 无关？(b) Bedford 等（2008）比较了 X 连锁基因与常染色体基因。为什么这是有用的内部对照？（提示：Day 031。）(c) 提出至少两种可以使过度离散随 $N_e$ 减小而增强的机制，并设计区分它们的分析。

<details>
<summary>答案要点</summary>

1. (a) 中性等位基因的频率是有界鞅，终将被吸收于 0 或 1，故固定概率等于初始频率 $1/[2N(t)]$。第 $t$ 代产生 $2N(t)\mu$ 个突变，期望贡献 $\mu$ 个替代，与 $N(t)$ 无关；对所有世代平均，长期速率仍为 $\mu$。(b) 小群体阶段：每代每位点新突变 $2 \times 10^{-5}$ 个，固定概率 $5 \times 10^{-4}$；大群体阶段：$2 \times 10^{-3}$ 个与 $5 \times 10^{-6}$。两个阶段的替代速率都是每代 $10^{-8}$。长期 $N_e$ 为调和平均 $2/(10^{-3} + 10^{-5}) \approx 1980$，$\theta = 4N_e\mu \approx 7.9 \times 10^{-5}$；按算术平均 50500 计算则为 $2.02 \times 10^{-3}$，约为前者的 25 倍。逐代以 $1/[2N(t)]$ 的概率计算两条谱系的合并，得到期望溯祖时间：从小群体阶段开始时为 3911 代，从大群体阶段开始时为 4009 代，都接近 $2N_e \approx 3960$ 代（代码验算）。(c) 世代重叠与群体大小波动同时存在时。作者认为两者在自然群体中是常态，因此中性替代速率可以随人口史在谱系内与谱系之间变化；分子钟速率的差异未必都来自选择或每代突变率的不同。
2. (a) $2N\mu L = 200$ 个；其中期望 $200/(2N) = 0.01$ 个终将固定，即平均每 100 代发生一次替代。(b) 条件固定时间约为 $4N = 4 \times 10^{4}$ 代；$0.01 \times 4 \times 10^{4} = 400$ 个。(c) $\theta L = 4N\mu L = 400$，$\sum_i (\theta L/i)(i/2N) = \theta L(2N - 1)/(2N) \approx 399.98$。分离位点总数为 $\theta L\,a_{2N}$，其中 $a_{2N} = \sum_{i=1}^{19999} 1/i \approx 10.48$，约 4192 个；终将固定者约占 9.5%，即 $1/a_{2N}$。(d) 多态（分离位点数）与分化（替代数）都正比于 $\mu$，两者之比只取决于 $N_e$ 与时间。HKA 检验正是比较多个基因座上多态与分化之比是否一致：中性时，突变率的差异只同比例地改变两者（Day 074）。
3. (a) $d = -\tfrac{3}{4}\ln(1 - 0.02) \approx 0.015152$。(b) $T_g = d/(2\mu) \approx 631335$ 代，约 12.63 百万年；不作校正时为 625000 代、12.5 百万年。(c) $2N_A = 10^{5}$ 代，即 2.0 百万年；$\tau \approx 531335$ 代，约 10.63 百万年；祖先多态性约占 15.8%。(d) $T_g = d/(2 \times 10^{-9}) \approx 7.58$ 百万年，扣除祖先多态性后约 5.58 百万年。差别来自速率的单位：世代时间为 20 年时，每年 $10^{-9}$ 相当于每代 $2 \times 10^{-8}$，与本类群的每代突变率不符。以年为单位的速率只能在每代突变率与世代时间都相近的类群之间移用（第 3.3 节；Day 094）。
4. (a) 泊松分布的方差等于均值。(b) $\mathrm{E}[K] = m$，$\mathrm{Var}(K) = \mathrm{E}[\mathrm{Var}(K \mid X)] + \mathrm{Var}(\mathrm{E}[K \mid X]) = m + c^{2}m^{2}$，故 $R = 1 + c^{2}m$，三种情形分别为 1.4、5.0 与 41。以伽马分布抽取 $X$、各模拟 20 万次，得到 1.399、4.98 与 40.8。(c) $\mathrm{E}[K \mid T_g] = \mathrm{Var}(K \mid T_g) = 2\mu L T_g$，$\mathrm{Var}(T_g) = (2N_A)^{2}$，代入全方差公式即得。1 kb 时 $\mathrm{E}[K] = 22$，$\mathrm{Var}(K) = 26$，$R \approx 1.18$；10 kb 时 $\mathrm{E}[K] = 220$，$\mathrm{Var}(K) = 620$，$R \approx 2.82$。模拟结果见第 3.2 节；模拟中 $T_g$ 的均值与标准差约为 $1.10 \times 10^{6}$ 与 $1.0 \times 10^{5}$ 代，与理论值 $\tau + 2N_A$ 与 $2N_A$ 一致。(d) 在两种中性机制下，$R - 1$ 都随期望替代数增大：序列较长或比较的替代较多时，微小的速率差异或基因分化时间的随机性就足以使 $R$ 显著大于 1。因此，需要先估计并扣除谱系效应，或比较同一组谱系中不同类别位点（如同义位点与非同义位点）的 $R$，才能把过度离散归因于选择。
5. (a) A：$\omega = 0.20$，$\alpha = 0.15$；B：$\omega = 0.06$，$\alpha = 0.50$。(b) $N_e = 10^{4}$ 时 $S = -1$，$k/\mu \approx 0.582$；$N_e = 10^{5}$ 时 $S = -10$，$k/\mu \approx 4.5 \times 10^{-4}$，下降约 1280 倍。(c) $\alpha$ 是比值。$\omega_a$ 不变时，只要 $\omega_{na}$ 随 $N_e$ 增大而下降，$\alpha$ 就会升高；(a) 中 A 与 B 的差别完全来自分母。(b) 表明轻微有害的非同义突变的替代速率对 $N_e$ 极为敏感，近中性理论正预言了这一点。(d) 高 $\alpha$ 说明在许多动物中适应性替代并不罕见，这与严格中性理论（以及第 5 条原则）对蛋白质进化的概括相冲突。但 $\alpha$ 的估计本身以同义位点为中性参照、以中性的多态–分化关系为零假设，而且 $\alpha$ 对 $N_e$ 的依赖主要来自近中性的非适应性部分。它否定的是严格中性理论的普遍性，而不是漂变的作用或中性零模型的价值。
6. (a) 在给定谱系上，中性替代数服从泊松分布，其速率 $\mu$ 不含 $N_e$。$N_e$ 只通过祖先群体中的溯祖时间影响分化，而由练习 4(c)，$R - 1$ 随 $\tau$ 增大而减小，分化很深时这一影响很小。(b) X 连锁基因与常染色体基因位于同一基因组，经历相同的世代时间与生活史，只是有效群体大小不同（两性数目相等时，X 染色体约为常染色体的 3/4，Day 031），因此可以在大体控制谱系效应的条件下考察 $N_e$ 的作用。(c) 例如：其一，轻微有害突变的替代速率对 $N_e$ 十分敏感（练习 5b），若 $N_e$ 在谱系之间或随时间波动，小群体中的非同义替代速率会随之大幅变化（Day 051）；其二，世代时间、每代突变率等谱系效应本身与 $N_e$ 共变。区分的思路包括：比较同义位点与非同义位点的 $R$（谱系效应对两者都起作用，近中性机制主要作用于非同义位点）；在同一物种内比较 X 连锁基因与常染色体基因；利用多物种数据，把 $R$ 同时对 $N_e$ 与世代时间作回归。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 泊松钟 | Poisson clock | 替代以恒定速率独立发生、各谱系的替代数服从泊松分布的分子钟模型 |
| 离散指数 | index of dispersion | 计数的方差与均值之比；泊松过程下等于 1，用于检验分子钟是否过度离散 |
| 过度离散的分子钟 | overdispersed molecular clock | 各谱系替代数的方差大于泊松期望，即离散指数大于 1 的分子钟 |
| 阵发性分子钟 | episodic molecular clock | Gillespie 提出的观点：蛋白质进化由短暂的快速进化与漫长的缓慢进化交替组成，因而替代数过度离散 |
| 谱系效应 | lineage effect | 不同谱系之间替代速率的系统差异，例如世代时间或每代突变率不同造成的差异；会使替代数过度离散 |
| 世代时间效应 | generation-time effect | 世代较短的谱系每年积累更多中性替代的现象，源于中性替代速率按代而非按年恒定 |
| 基因分化时间 | gene divergence time | 分别取自两个物种的两条序列追溯到共同祖先的时间；等于物种分化时间加上祖先群体中的溯祖时间 |
| 多重替代 | multiple hits | 同一位点上发生不止一次的替代，使观测到的差异比例低于实际替代数，需要用替代模型校正 |
| 世代重叠 | overlapping generations | 不同年龄的个体同时存在并繁殖的生活史；与群体大小波动同时存在时，中性替代速率可以依赖群体大小 |
| 适应性替代比例 | proportion of adaptive substitutions | 种间非同义替代中由正选择固定者所占的比例，记为 α，常用 MK 类方法估计 |
| 适应性替代速率 | rate of adaptive substitution | 以中性替代速率为单位的适应性非同义替代速率，记为 ωa，等于 α 与 dN/dS 之积 |
| 中性论–选择论之争 | neutralist–selectionist debate | 关于分子水平的替代与多态主要由漂变还是由选择决定的长期争论 |

---

## 参考文献

- Allen, B., Sample, C., Dementieva, Y., Medeiros, R. C., Paoletti, C., & Nowak, M. A. (2015). The molecular clock of neutral evolution can be accelerated or slowed by asymmetric spatial structure. *PLoS Computational Biology, 11*(2), e1004108. https://doi.org/10.1371/journal.pcbi.1004108 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4342344)］
- Balloux, F., & Lehmann, L. (2012). Substitution rates at neutral genes depend on population size under fluctuating demography and overlapping generations. *Evolution, 66*(2), 605–611. https://doi.org/10.1111/j.1558-5646.2011.01458.x
- Bedford, T., Wapinski, I., & Hartl, D. L. (2008). Overdispersion of the molecular clock varies between yeast, *Drosophila* and mammals. *Genetics, 179*(2), 977–984. https://doi.org/10.1534/genetics.108.089185 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2429890)］
- Galtier, N. (2016). Adaptive protein evolution in animals and the effective population size hypothesis. *PLoS Genetics, 12*(1), e1005774. https://doi.org/10.1371/journal.pgen.1005774 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4709115)］
- Gillespie, J. H. (1984). The molecular clock may be an episodic clock. *Proceedings of the National Academy of Sciences of the United States of America, 81*(24), 8009–8013. https://doi.org/10.1073/pnas.81.24.8009 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC392283)］
- Jensen, J. D., Payseur, B. A., Stephan, W., Aquadro, C. F., Lynch, M., Charlesworth, D., & Charlesworth, B. (2019). The importance of the Neutral Theory in 1968 and 50 years on: A response to Kern and Hahn 2018. *Evolution, 73*(1), 111–114. https://doi.org/10.1111/evo.13650 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6496948)］
- Kern, A. D., & Hahn, M. W. (2018). The neutral theory in light of natural selection. *Molecular Biology and Evolution, 35*(6), 1366–1371. https://doi.org/10.1093/molbev/msy092 ［[作者主页 PDF](https://hahnlab.sitehost.iu.edu/Publications/KernHahn2018.pdf)］
- Kimura, M. (1968). Evolutionary rate at the molecular level. *Nature, 217*(5129), 624–626. https://doi.org/10.1038/217624a0
- Kimura, M. (1983). *The neutral theory of molecular evolution*. Cambridge University Press. https://doi.org/10.1017/CBO9780511623486
- Kimura, M., & Ohta, T. (1969). The average number of generations until fixation of a mutant gene in a finite population. *Genetics, 61*(3), 763–771. https://doi.org/10.1093/genetics/61.3.763 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1212239/)］
- Kimura, M., & Ohta, T. (1971). Protein polymorphism as a phase of molecular evolution. *Nature, 229*(5285), 467–469. https://doi.org/10.1038/229467a0
- Kimura, M., & Ohta, T. (1974). On some principles governing molecular evolution. *Proceedings of the National Academy of Sciences of the United States of America, 71*(7), 2848–2852. https://doi.org/10.1073/pnas.71.7.2848 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC388569)］
- King, J. L., & Jukes, T. H. (1969). Non-Darwinian evolution. *Science, 164*(3881), 788–798. https://doi.org/10.1126/science.164.3881.788
- Kosiol, C., & Anisimova, M. (2019). Selection acting on genomes. In M. Anisimova (Ed.), *Evolutionary genomics: Statistical and computational methods* (2nd ed., Methods in Molecular Biology, Vol. 1910, pp. 373–397). Humana. https://doi.org/10.1007/978-1-4939-9074-0_12
- Langley, C. H., & Fitch, W. M. (1974). An examination of the constancy of the rate of molecular evolution. *Journal of Molecular Evolution, 3*, 161–177. https://doi.org/10.1007/BF01797451
- Li, W.-H., Gojobori, T., & Nei, M. (1981). Pseudogenes as a paradigm of neutral evolution. *Nature, 292*(5820), 237–239. https://doi.org/10.1038/292237a0
- Ohta, T. (1973). Slightly deleterious mutant substitutions in evolution. *Nature, 246*(5428), 96–98. https://doi.org/10.1038/246096a0
- Wu, C.-I., & Li, W.-H. (1985). Evidence for higher rates of nucleotide substitution in rodents than in man. *Proceedings of the National Academy of Sciences of the United States of America, 82*(6), 1741–1745. https://doi.org/10.1073/pnas.82.6.1741 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC397348)］

**网络资源**（访问日期 2026-12-22）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 5 The population genetics of divergence and molecular substitution. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/05%3A_The_Population_Genetics_of_Divergence_and_Molecular_Substitution

---

**上一讲** [Day 049 · 第 7 周复盘：溯祖理论](../week07/day049-week07-review.md) ｜ **下一讲** [Day 051 · 近中性理论](day051-nearly-neutral-theory.md)
