# Day 048 · 计算实践：用 msprime 模拟溯祖

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 7 周 溯祖理论 ｜ **发布日期** 2026-12-20 ｜ **建议用时** 约 120 分钟（讲义 35′ · 主读 30′ · 练习 55′）
> **主读** msp 教程《Tskit for population genetics》；SPG 第 9 章 Kelleher & Lohse（2020）*Coalescent Simulation with msprime*
> **关键词** coalescent simulation · msprime · tskit · ancestry simulation · mutation simulation · ploidy · coalescent time scale · discrete genome · finite sites model · JC69 · span normalisation · Watterson's estimator · nucleotide diversity · Tajima's D · site frequency spectrum (SFS) · genealogical variance · branch statistic · site statistic · population bottleneck · null distribution · Monte Carlo error · forward simulation · recapitation

## 学习目标

完成本讲后，应能够：

1. 用 msprime 的 `sim_ancestry` 与 `sim_mutations` 分两步模拟中性样本，在个体数与单倍型数、代与溯祖时间单位、每碱基速率与 θ、ρ 之间正确换算，并识别默认设置带来的常见错误；
2. 由模拟的树序列计算 $\hat\theta_\pi$、$\hat\theta_W$、Tajima's D 与位点频谱，与 Day 044–045 的理论期望和方差对照，并判断差异是否超出蒙特卡罗误差；
3. 用枝统计量把估计量的方差分解为谱系部分与突变部分，说明重组为什么只降低前者；
4. 模拟瓶颈群体，说明人口史如何改变估计量、频谱与 Tajima's D 的零分布，以及瓶颈的时间如何决定 D 偏离的方向。

---

## 1 溯祖模拟的基本做法

### 1.1 为什么要模拟

Day 043–047 得到的多是期望与方差。检验统计量的完整分布，以及人口史与重组同时存在时估计量的性质，往往没有可用的解析式。Baumdicker 等（2022）指出，群体遗传学的模型常常无法解析处理，模拟通常是获得真实值、从而评估推断方法的唯一途径。本讲涉及模拟的三种用途：第一，在有解析结果的情形下核对模拟，同时核对自己对模型与程序的理解；第二，为检验统计量生成零分布；第三，生成谱系与参数都已知的数据，用于评估推断方法（Day 047 第 5 节）。

溯祖模拟沿时间向过去生成样本的谱系，只追踪样本的祖先。它的计算量取决于样本大小与群体重组率 ρ，群体大小本身只决定时间的尺度。Hudson（2002）的程序 ms 在无限位点模型下生成样本，可以包含重组、基因转换、亚群体之间的对称迁移与多种人口史。msprime 用树序列实现了 Hudson 的算法（Kelleher et al. 2016；Day 047），1.0 版又在此基础上整合了多种祖先模型与突变模型（Baumdicker et al. 2022；第 5 节）。本讲的代码在 msprime 1.4.5 与 tskit 1.0.4 下运行。

### 1.2 两步：先谱系，后突变

中性突变不影响谱系，因此可以先生成谱系，再在谱系上放置突变。msprime 1.0 把这两步分为两个函数：`sim_ancestry` 生成不含突变的树序列，`sim_mutations` 在其各条枝上按给定的突变率与突变模型加上突变（Baumdicker et al. 2022）。某一位置上长为 $t$ 代的枝，所带的突变数服从均值为 $\mu t$ 的泊松分布，$\mu$ 为每代每碱基的突变率；这正是 Day 044 中"给定总枝长时，分离位点数服从泊松分布"的模拟实现。

分为两步有三点好处。第一，同一组谱系可以配上不同的突变率或突变模型。第二，中性突变总可以事后加上，许多问题只需谱系本身：tskit 的统计量默认按变异位点计算（`mode="site"`），设 `mode="branch"` 即改按枝长计算（tskit 教程《Do you really need mutations?》），二者就是 Day 047 第 3.2 节的位点统计量与枝统计量（Ralph et al. 2020）。第三，比较这两种模式，可以把估计量的方差分为谱系部分与突变部分（第 2.3 节）。

主读的 SPG 第 9 章（Kelleher & Lohse 2020）以代码与结果交替的方式讲解溯祖模拟。它写于 msprime 1.0 发布之前，使用一步完成模拟的 `msprime.simulate()`：其中 `sample_size` 为单倍体基因组数，`Ne` 为有效大小。这个函数在 1.x 中仍然保留，但参数含义与本讲的接口不同，阅读时应加以区分。

### 1.3 单位与默认设置

模拟中最常见的错误往往不在算法，而在单位与默认值。以下各点都已在上述版本中用代码逐一核对。

- **样本与倍性。** `samples` 指个体数，默认倍性为 2，因此 `samples=10` 给出 20 个样本节点，即 20 条单倍型。倍性同时决定时间尺度：二倍体群体中两条谱系的平均溯祖时间为 $2N$ 代；若把整个模拟设为 `ploidy=1`，则变为 $N$ 代，期望的多样性随之减半（练习 1）。要从二倍体群体中抽取单倍体基因组，应使用 `msprime.SampleSet(20, ploidy=1)`。
- **群体大小与时间。** `population_size` 与 `Demography` 中的群体大小都以个体计，时间以代计，生成的树序列也把时间单位记为 generations。Day 043 的时间单位相当于 $2N$ 代，因此整个区段的 $\theta = 4N\mu L$、$\rho = 4NrL$，其中 $r$ 为每代每碱基的重组率，$L$ 为序列长度（bp）。未给出 `population_size` 时，它默认为 1，谱系几代之内即全部合并，几乎不产生突变。
- **基因组坐标与突变模型。** 1.0 版默认使用离散的基因组坐标与有限位点突变（Baumdicker et al. 2022），突变模型默认为 JC69，同一碱基可以多次突变。每碱基的 θ 为 $5 \times 10^{-4}$ 时，这几乎没有影响；达到 0.02 时，约 4% 的变异位点经历过不止一次突变（练习 1）。与无限位点理论比较时，可在 `sim_mutations` 中设 `discrete_genome=False`，使每次突变都落在新的位置上。
- **归一化与频谱的方向。** tskit 的统计量默认除以所统计区间的序列长度（tskit 教程《Analysing tree sequences》），`ts.diversity()` 给出的是每碱基的值；设 `span_normalise=False` 或乘以 $L$，才是 Day 044 中整个区段的 $\hat\theta_\pi$。`allele_frequency_spectrum()` 默认给出按长度归一化的折叠频谱；模拟中祖先状态已知，设 `polarised=True` 才得到 Day 045 的 $\xi_i$。
- **重复与随机数种子。** `num_replicates` 返回逐个生成树序列的迭代器；只有给定 `random_seed`，结果才能复现。

---

## 2 恒定群体：模拟与理论对照

### 2.1 程序

下面的程序取 $N = 10^{4}$、10 个二倍体个体（$n = 20$）、$L = 20$ kb、$\mu = 1.25 \times 10^{-8}$，整个区段的 $\theta = 10$，与 Day 044 表 1 所取的 θ 相同。程序模拟三种情景：恒定群体，恒定群体加上 $\rho = 10$ 的重组，以及 Day 045 表 1 中的瓶颈（第 3 节）。每种情景重复 10 万次，在普通计算机上共需数分钟；练习时可先把 `reps` 改为 1 万。

```python
import msprime
import numpy as np

N, L, mu = 10_000, 20_000, 1.25e-8    # 二倍体个体数；序列长度（bp）；每代每碱基突变率
n = 20                                 # 单倍型数，即 10 个二倍体个体
theta = 4 * N * mu * L                 # 整个区段的 θ = 10
a_n = np.sum(1 / np.arange(1, n))

def summarize(ts):
    S = ts.segregating_sites(span_normalise=False)
    pi = ts.diversity(span_normalise=False)
    pi_branch = ts.diversity(mode="branch", span_normalise=False) * mu
    S_branch = ts.segregating_sites(mode="branch", span_normalise=False) * mu
    sfs = ts.allele_frequency_spectrum(polarised=True, span_normalise=False)[1:n]
    return [pi, S / a_n, ts.Tajimas_D(), pi_branch, S_branch / a_n, *sfs]

def run(demography, r=0.0, reps=100_000, seed=1):
    sims = msprime.sim_ancestry(samples=n // 2, demography=demography,
                                sequence_length=L, recombination_rate=r,
                                num_replicates=reps, random_seed=seed)
    return np.array([summarize(msprime.sim_mutations(
        ts, rate=mu, discrete_genome=False, random_seed=10**6 * seed + i + 1))
        for i, ts in enumerate(sims)])

constant = msprime.Demography.isolated_model([N])
bottleneck = msprime.Demography.isolated_model([N])
bottleneck.add_population_parameters_change(time=1000, initial_size=200)
bottleneck.add_population_parameters_change(time=1200, initial_size=N)

for label, x in [("恒定，无重组", run(constant, seed=11)),
                 ("恒定，ρ = 10", run(constant, r=1.25e-8, seed=12)),
                 ("瓶颈，无重组", run(bottleneck, seed=13))]:
    pi, tw, D, pib, twb, sfs = x[:, 0], x[:, 1], x[:, 2], x[:, 3], x[:, 4], x[:, 5:]
    print(label, np.round([tw.mean() / theta, pi.mean() / theta, tw.var(), twb.var(),
          pi.var(), pib.var(), np.nanmean(D), np.nanstd(D),
          *np.nanquantile(D, [0.025, 0.975]), sfs[:, 0].sum() / sfs.sum()], 3))
```

`summarize` 对每个树序列计算 $\hat\theta_\pi$、$\hat\theta_W$、Tajima's D、枝形式的 $\hat\theta_\pi$ 与 $\hat\theta_W$，以及未折叠的频谱；枝形式乘以 $\mu$ 后，就是给定谱系时相应估计量的条件期望。`run` 先生成全部谱系，再逐个加上突变，每个重复使用不同的种子。Tajima's D 定义为

$$D = \frac{\hat\theta_\pi - \hat\theta_W}{\sqrt{e_1 S + e_2 S(S-1)}} ,$$

其中 $S$ 为分离位点数，$e_1$ 与 $e_2$ 只取决于 $n$，分母估计的是分子的标准差（练习 5）。Tajima（1989）构造这一统计量时，使其在标准中性模型下的均值与方差近似为 0 与 1，并给出了用计算机模拟求其分布的方法。$S = 0$ 时 D 无定义，tskit 返回 NaN，程序因此用 `nanmean` 与 `nanstd` 汇总。D 作为中性检验的性质留待 Day 074 讨论，这里只把它当作频谱的一个汇总量。

### 2.2 结果

**表 1** 恒定群体下各统计量的理论值与模拟值（$n = 20$，$\theta = 10$；无限位点；各模拟 10 万次）

| 统计量 | 理论值（无重组） | 模拟：无重组 | 模拟：$\rho = 10$ |
|---|---|---|---|
| $\mathrm{E}[\hat\theta_W]/\theta$ | 1 | 1.000 | 1.000 |
| $\mathrm{E}[\hat\theta_\pi]/\theta$ | 1 | 1.001 | 1.000 |
| $\mathrm{Var}(\hat\theta_W)$ | 15.48 | 15.43 | 7.63 |
| 其中的谱系部分 | 12.66 | 12.60 | 4.85 |
| $\mathrm{Var}(\hat\theta_\pi)$ | 28.42 | 28.67 | 12.34 |
| 其中的谱系部分 | 24.74 | 24.93 | 8.70 |
| 单例占分离位点的比例 | 0.282 | 0.282 | 0.282 |
| $D$ 的均值与标准差 | 约 0 与约 1 | −0.088 与 0.893 | −0.034 与 0.664 |
| $D$ 的 2.5% 与 97.5% 分位数 | — | −1.73 与 1.74 | −1.34 与 1.25 |

理论值由 Watterson（1975）与 Tajima（1983）的方差公式（Day 044）计算，谱系部分即公式中的 $\theta^{2}$ 项；模拟的谱系部分为枝形式统计量乘以 $\mu$ 后的方差。

两个估计量的均值与 θ 相差都不到 0.2%；频谱前六个分量的均值依次为 9.99、4.99、3.33、2.51、2.01、1.66，与 $\mathrm{E}[\xi_i] = \theta/i$ 一致（Fu 1995；Day 045）。方差也与理论相符，但判断"相符"需要知道蒙特卡罗误差：10 万次重复时，$\mathrm{Var}(\hat\theta_\pi)$ 估计值的标准误约为 0.23，模拟值与理论值相差约 1 个标准误；若只重复 1 万次，标准误约为 0.73，以种子 1 运行一次得到 29.9，比理论值高约 5%，约为 2 个标准误（练习 2）。方差估计值的相对误差远大于均值，因为这些估计量的分布右偏、尾部较厚。报告模拟与理论的比较时，应同时报告重复次数与蒙特卡罗误差。

D 的均值略小于 0，标准差小于 1，2.5% 与 97.5% 分位数约为 ±1.73，而不是标准正态分布的 ±1.96；在这一模型下，若以 ±1.96 为临界值，名义上 5% 的双侧检验只拒绝约 2.4% 的中性区段（练习 4）。可见 D 只是近似标准化的统计量，它的零分布需要在给定的模型下求得；下文将看到，重组与人口史都会改变这一分布。

### 2.3 谱系方差与突变方差

给定谱系 $G$ 时，$\hat\theta_\pi$ 的条件期望等于 $\mu$ 乘以枝形式的 $\hat\theta_\pi$。由全方差公式，

$$\mathrm{Var}(\hat\theta_\pi) = \mathrm{E}\big[\mathrm{Var}(\hat\theta_\pi \mid G)\big] + \mathrm{Var}\big(\mathrm{E}[\hat\theta_\pi \mid G]\big) ,$$

第一项来自突变的泊松随机性，第二项就是 Day 044 所说的谱系方差。后者可以由枝统计量的方差直接估计，不含突变的随机性（练习 3）。无重组时，谱系部分占 $\hat\theta_\pi$ 方差的 87%，占 $\hat\theta_W$ 方差的 82%，与理论公式中两项的比例一致。

加入 $\rho = 10$ 的重组后，均值不变，谱系方差分别降到无重组时的约 35%（$\hat\theta_\pi$）与 39%（$\hat\theta_W$）；突变部分（总方差减去谱系部分）约为 3.6 与 2.8，与无重组时的理论值 3.68 与 2.82 相同。重组使区段包含多棵部分独立的局部树（Day 047），平均掉的只是谱系的随机性；每个位置的局部树仍服从 Kingman 溯祖，对一段固定的序列，突变部分不受重组影响。Day 047 中两条序列的 $\bar T$ 在 $R = 10$ 时的方差约为无重组时的 39%，与这里的比例相近。

重组也改变了 D 的零分布：标准差由 0.89 降到 0.66。若对有重组的区段使用无重组模型的分位数作为临界值，名义上 5% 的双侧检验只拒绝约 0.7% 的中性区段：检验变得保守，检出真实偏离的能力也随之下降。

---

## 3 瓶颈群体与 Tajima's D

### 3.1 设定与结果

把 Day 045 表 1 的瓶颈换算为 msprime 的单位：参考大小 $N_A = 10^{4}$；距今 0.05 至 0.06 个 $2N_A$ 代，即 1000 至 1200 代前，群体大小为 $0.02N_A = 200$。程序中两次调用 `add_population_parameters_change`，分别在 1000 代与 1200 代前（向过去计）改变群体大小。建立模型后可调用 `bottleneck.debug()`，列出各时段的群体大小，核对模型是否与设想一致。

**表 2** 瓶颈群体中的统计量（$n = 20$，$\theta = 4N_A\mu L = 10$；无限位点；模拟 10 万次）

| 统计量 | 理论值 | 模拟值 |
|---|---|---|
| $\mathrm{E}[\hat\theta_W]/\theta$ | 0.572 | 0.575 |
| $\mathrm{E}[\hat\theta_\pi]/\theta$ | 0.633 | 0.637 |
| $\hat\theta_\pi$ 与 $\hat\theta_W$ 期望之比 | 1.107 | 1.109 |
| 单例占分离位点的比例 | 0.235 | 0.234 |
| $D$ 的均值与标准差 | — | 0.175 与 1.271 |
| 以表 1 恒定群体的分位数为临界值时的拒绝率（负侧与正侧） | 名义水平各 2.5% | 7.1% 与 12.3% |

理论值由 Day 045 第 1.2 节的公式计算（Day 045 表 1 将单例比例记为 0.24）；有 60 次重复（0.06%）没有分离位点，D 无定义。

期望值与理论相符。D 的分布则同时发生了两种变化：均值移向正值，标准差也由 0.89 增至 1.27。以恒定群体的分位数（−1.73 与 1.74）为临界值，名义上 5% 的检验在这一纯中性的瓶颈下拒绝约 19% 的区段，其中正侧约 12%，负侧约 7%。也就是说，即使没有任何选择，人口史也能使大量区段表现为"显著"，而且两个方向的偏离都会增多。从谱系的角度看，瓶颈使不同区段的谱系分化为两类：一些区段的谱系在瓶颈中几乎全部合并，另一些则有多条谱系逃过瓶颈，两类区段的频谱截然不同，D 的方差因此增大。

### 3.2 瓶颈的时间

D 偏离的方向取决于瓶颈距今多久。表 3 保持瓶颈的强度与持续时间不变，只改变它的时间。

**表 3** 瓶颈距今的时间与 Tajima's D（瓶颈持续 200 代、群体大小为 200，其余同表 2；期望之比与单例比例为理论值，其余为模拟值；1000 代一行取自表 2，其余各模拟 2 万次）

| 瓶颈开始于 | 以 $2N_A$ 代计 | $\hat\theta_\pi$ 与 $\hat\theta_W$ 期望之比 | 单例比例 | $D$ 的均值 | 拒绝率（负侧与正侧） |
|---|---|---|---|---|---|
| 200 代前 | 0.01 | 1.224 | 0.137 | 0.68 | 4.8% 与 25.1% |
| 1000 代前 | 0.05 | 1.107 | 0.235 | 0.17 | 7.1% 与 12.3% |
| 2000 代前 | 0.1 | 1.032 | 0.284 | −0.11 | 9.0% 与 6.9% |
| 5000 代前 | 0.25 | 0.956 | 0.319 | −0.35 | 7.6% 与 3.1% |
| 10000 代前 | 0.5 | 0.943 | 0.320 | −0.36 | 4.0% 与 2.0% |
| 40000 代前 | 2 | 0.987 | 0.291 | −0.12 | 2.3% 与 1.7% |
| 无瓶颈 | — | 1 | 0.282 | −0.09 | 2.5% 与 2.5% |

近期的瓶颈使样本的许多谱系在瓶颈中合并，剩下少数谱系进入祖先群体后缓慢合并，留下较长的深层枝，中频变异相对过多，D 偏正（Day 045）。瓶颈发生得较早时，谱系在到达瓶颈之前已按正常速率合并了一段时间，较短的末端枝与低层枝照常积累突变；到达瓶颈的少数谱系又在瓶颈中迅速合并，原本承载中频变异的深层长枝被压缩，于是稀有变异相对过多，D 偏负。瓶颈足够久远时，多数谱系在到达瓶颈之前就已合并，影响逐渐消失。

拒绝率的变化更值得注意。瓶颈在 1000 至 5000 代前时，两侧的拒绝率都超过名义水平；2000 代前的瓶颈使 D 的均值接近中性值，总拒绝率却仍约 16%。可见，人口史可以使 D 偏正，也可以使其偏负，还会使其分布变宽。检验某一区段的 D 是否异常时，零分布应在与该群体人口史相符的模型下模拟得到；而人口史本身也是估计值，这一做法只能部分地消除混杂（Day 071、Day 074）。

---

## 4 模拟结果的可信度

本讲的做法可以概括为：先在有解析结果的情形下核对模拟，再把模拟用于没有解析结果的情形。核对检验的不只是程序，也是使用者：单位换算、倍性、归一化与突变模型方面的错误，通常在与理论值比较时立刻暴露出来（第 1.3 节）。msprime 的各项功能经过测试与验证（Baumdicker et al. 2022），但这不能代替对自己模型设定的核对。

模拟的结论只在所设定的模型之内成立。较为一致的看法是，中性的溯祖模拟适合生成人口史与重组下的零分布，也适合评估推断方法；但它不包含选择，而连锁选择会系统地改变全基因组的多样性景观（第 8 周）。需要选择时，可以使用 SLiM 等正向模拟程序，它们同样可以直接输出树序列（tskit 教程《Tree sequences and simulation》）；msprime 1.0 还可以对正向模拟的结果做**回溯补全**（recapitation），用溯祖模拟补全正向模拟起点时尚未合并的谱系（Baumdicker et al. 2022），正向模拟因而只需覆盖较近的时段。

另有两类问题需要具体分析。其一，溯祖是 Wright–Fisher 模型在群体很大时的近似（Day 043）。msprime 1.0 也提供逐代追溯的离散时间 Wright–Fisher 模型（Baumdicker et al. 2022），可以用来检查这一近似在具体问题中的影响。其二，参数本身不确定：μ、r、N 与人口史的取值不同，零分布也就不同；表 3 显示，强度相同的瓶颈只因时间不同，就可以使 D 偏正或偏负。较稳妥的做法是在参数的合理范围内重复模拟，检验结论是否稳健。

---

## 5 案例研究：msprime 1.0

**问题** 群体遗传学的模型常常无法解析处理，模拟通常是获得真实值、从而评估推断方法的唯一途径。为此已出现大量专用的模拟程序，各自填补一个空缺，功能却大量重叠，开发工作也多有重复。能否在一个经过充分验证的框架中高效地提供这些功能？

**方法** Baumdicker 等（2022）发布了 msprime 1.0。它以树序列与 tskit 为基础，把祖先模拟与突变模拟分开（第 1.2 节）。祖先模拟方面，自 0.3.0 版以来，在 Hudson 的标准溯祖之外陆续加入了 SMC 与 SMC′（Day 047）、Beta 与 Dirac 多重合并溯祖、离散时间 Wright–Fisher 模型与选择性清除模型，以及瞬时瓶颈、基因转换、任意倍性与离散或连续的基因组坐标；突变模拟方面，支持 JC69、HKY、F84、GTR、BLOSUM62、PAM、无限等位基因与 SLiM 等模型以及一般的转移矩阵；并可与 SLiM、fwdpy11 等正向模拟程序衔接。软件以开源的社区协作方式开发，各项功能都经过测试与验证。

**结果** 作者报告，msprime 往往比专用的替代程序快许多倍、内存效率更高，在许多情形下相差几个数量级；但他们也说明，文中与其他程序的比较只是示例性的，并非系统、穷尽的评测。msprime 与 ms、msms、scrm 等程序的性能比较见 Kelleher 等（2016）。

**意义** 第一，一个统一且经过验证的平台减少了重复开发，也减少了各自实现中出错的机会。第二，作者指出，新接口默认使用离散坐标与有限位点突变，使默认设置更接近真实数据；这也意味着，与经典的无限位点理论比较时，使用者需要了解并调整这些默认值（第 1.3 节）。第三，模拟提供的"真实值"只在模型之内为真；用模拟评估推断方法时，模拟模型与真实数据之间的差距本身就是需要检验的对象（Day 047 第 5 节）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | tskit 官方教程：[Tskit for population genetics](https://tskit-dev.github.io/tutorials/popgen.html) | 由树序列计算多样性与等位基因频率谱，可与第 2.1 节的程序对照，约 15 分钟 |
| 必读 | SPG 第 9 章，Kelleher & Lohse（2020）：[Coalescent Simulation with msprime](https://link.springer.com/protocol/10.1007/978-1-0716-0199-0_9)（开放获取） | 以代码与结果交替的方式讲解溯祖模拟；该章使用 1.0 之前的 `msprime.simulate()` 接口，阅读时注意参数含义的差别，约 15 分钟 |
| 精读 | Baumdicker et al.（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9176297) | msprime 1.0；重点读祖先模拟与突变模拟的分离、默认设置与验证 |
| 选读 | tskit 官方教程：[Do you really need mutations?](https://tskit-dev.github.io/tutorials/no_mutations.html) | 何时可以用枝统计量代替突变；与第 2.3 节对照 |
| 选读 | tskit 官方教程：[Analysing tree sequences](https://tskit-dev.github.io/tutorials/analysing_tree_sequences.html) | 窗口统计量、按长度归一化与频谱的各种选项 |
| 选读 | Tajima（1989）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203831) | Tajima's D 的原始论文；Day 074 将详细讨论 |

---

## 思考与练习

1. **（计算）** 单位与默认设置。考虑 `ts = msprime.sim_ancestry(samples=10, population_size=10_000, sequence_length=20_000, random_seed=1)` 与 `mts = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=2)`。(a) 树序列中有多少个样本节点？节点时间的单位是什么？两条样本谱系的平均溯祖时间是多少代？整个区段的 θ、$\mathrm{E}[S]$ 以及 `mts.diversity()` 的期望各是多少？(b) 若在 `sim_ancestry` 中加上 `ploidy=1`，样本节点数与平均溯祖时间如何变化？若删去 `population_size` 呢？(c) `mts.allele_frequency_spectrum()` 默认返回什么？如何得到 Day 045 的 $\xi_1, \ldots, \xi_{19}$？(d) 这里的突变按有限位点模型产生。保持整个区段的 θ = 10，分别取每碱基的 θ 为 $5 \times 10^{-4}$ 与 0.02，用模拟估计经历过多次突变的变异位点所占比例，并说明它对 $\hat\theta_W$ 的影响。
2. **（模拟）** 恒定群体。(a) 运行第 2.1 节的程序（或先把 `reps` 改为 1 万），与表 1 及 Day 044 的公式比较。(b) 均值估计值的蒙特卡罗标准误为 $s/\sqrt{R}$，方差估计值的标准误约为 $\sqrt{(m_4 - s^{4})/R}$，其中 $R$ 为重复次数，$s^{2}$ 与 $m_4$ 为样本方差与四阶中心矩。估计 $R$ 为 1 万与 10 万时 $\hat\theta_\pi$ 与 $\hat\theta_W$ 的均值和方差的标准误，并判断表 1 中模拟值与理论值之差是否显著。(c) 比较频谱各分量的均值与 θ/i，以及单例比例与 $1/a_n$。
3. **（推导与模拟）** 谱系方差。考虑一段不重组的序列，谱系 $G$ 给定。设枝 $b$ 之下有 $i_b$ 个样本、长为 $t_b$ 代，其上的突变数为 $K_b$。(a) 证明 $\hat\theta_\pi = \sum_b w_b K_b$，其中 $w_b = i_b(n - i_b)/\binom{n}{2}$，并由此写出 $\mathrm{E}[\hat\theta_\pi \mid G]$ 与 $\mathrm{Var}(\hat\theta_\pi \mid G)$；说明前者为什么等于 $\mu$ 乘以按 `span_normalise=False` 计算的枝形式 $\hat\theta_\pi$。(b) 由全方差公式，把 Tajima（1983）方差公式的两项分别对应到 (a) 的两部分。(c) 由表 1 计算 $\rho = 0$ 与 $\rho = 10$ 时谱系部分所占的比例，以及两种情形下谱系方差之比，并与 Day 047 中 $R = 10$ 时 $\bar T$ 的方差比较。为什么重组不改变突变部分？
4. **（模拟）** D 的零分布与人口史。(a) 由恒定群体的模拟求 D 的 2.5% 与 97.5% 分位数；若以 ±1.96 为临界值，中性区段被拒绝的比例是多少？(b) 用 (a) 的分位数检验 $\rho = 10$ 的恒定群体与表 2 的瓶颈群体，求两侧的拒绝率。(c) 改变瓶颈的开始时间（表 3），说明 D 的均值与拒绝率如何变化，并给出谱系上的解释。(d) 对一个经历过瓶颈的物种做全基因组扫描，以 D 的极端值寻找受选择的区域。根据本题的结果，可能出现哪些问题？零分布应如何构造？
5. **（推导与计算）** Tajima's D 的分母。记 $v_1 = (n+1)/[3(n-1)]$，$v_2 = 2(n^{2}+n+3)/[9n(n-1)]$（即 Day 044 中 $\mathrm{Var}(\hat\theta_\pi)$ 两项的系数），$c_1 = v_1 - 1/a_n$，$c_2 = v_2 - (n+2)/(n a_n) + b_n/a_n^{2}$。Tajima（1989）给出 $\mathrm{Var}(\hat\theta_\pi - \hat\theta_W) = c_1\theta + c_2\theta^{2}$。(a) 利用 Day 044 的 $\mathrm{E}[S] = \theta a_n$ 与 $\mathrm{Var}(S) = \theta a_n + \theta^{2} b_n$，证明 $e_1 S + e_2 S(S-1)$ 是这一方差的无偏估计，其中 $e_1 = c_1/a_n$，$e_2 = c_2/(a_n^{2} + b_n)$。(b) 求 $n = 20$ 时的 $e_1$ 与 $e_2$。若某区段 $S = 30$、$\hat\theta_\pi = 12$，D 是多少？$\hat\theta_\pi = 6$ 呢？(c) 求 $\theta = 10$ 时 $\mathrm{Var}(\hat\theta_\pi - \hat\theta_W)$ 的理论值，与模拟比较，并说明为什么 D 的均值与方差只近似为 0 与 1。
6. **（讨论与文献评论）** (a) 根据 Baumdicker 等（2022），说明 msprime 1.0 为什么把祖先模拟与突变模拟分开；默认设置的哪些改变使模拟更接近真实数据，又给与经典理论的比较带来哪些需要注意之处？(b) 设计一项模拟研究，评估 Day 045 的 PSMC 或 Day 047 的 tsinfer：应模拟哪些人口史与参数，比较哪些量，改变哪些条件来检验方法的稳健性？(c) 哪些问题不宜只用中性的溯祖模拟回答？

<details>
<summary>答案要点</summary>

1. (a) 10 个二倍体个体给出 20 个样本节点；节点时间以代计；两条谱系的平均溯祖时间为 $2N = 2 \times 10^{4}$ 代。$\theta = 4 \times 10^{4} \times 1.25 \times 10^{-8} \times 2 \times 10^{4} = 10$，$\mathrm{E}[S] = \theta a_{20} \approx 35.5$；`diversity()` 默认按长度归一化，期望为每碱基 $4N\mu = 5 \times 10^{-4}$。(b) 加上 `ploidy=1` 后，10 个个体只给出 10 个样本节点，时间尺度也变为 $N$ 代：模拟 2 万次，两条谱系的平均溯祖时间约 9890 代，而默认设置下约 19780 代；期望的多样性相应减半。若要在二倍体群体中取 20 条单倍型，应写 `samples=[msprime.SampleSet(20, ploidy=1)]`，其平均溯祖时间与默认设置相同。删去 `population_size` 时群体大小取默认值 1，一次模拟中整棵树的高度不到 3 代，没有产生任何突变。(c) 默认返回按序列长度归一化的折叠频谱，共 $n + 1$ 项；`allele_frequency_spectrum(polarised=True, span_normalise=False)` 的第 1 至 19 项即 $\xi_1, \ldots, \xi_{19}$。(d) 各模拟 2 万次：每碱基 θ 为 $5 \times 10^{-4}$ 时，约 0.1% 的变异位点经历过多次突变，tskit 计算的分离位点数为突变数的 99.9%；每碱基 θ 为 0.02 时，这一比例约 3.9%，分离位点数只有突变数的约 97.8%，$\hat\theta_W$ 相应低估约 2%。重复突变使几次突变只表现为一个位点（或一个多等位位点），而无限位点理论假定每次突变都产生一个新的分离位点；每碱基的多样性越高，偏差越大。
2. (a) 见表 1。(b) 由 5 万次重复估计，$\hat\theta_\pi$ 的峰度（$m_4/s^{4}$）约 7.6，$\hat\theta_W$ 约 5.1。$R = 10^{4}$ 时，$\hat\theta_\pi$ 均值与方差的标准误约为 0.053 与 0.73，$\hat\theta_W$ 约为 0.039 与 0.31；$R = 10^{5}$ 时依次约为 0.017、0.23、0.012 与 0.098。表 1 中 $\mathrm{Var}(\hat\theta_\pi)$ 与理论值之差 0.25 约为 1.1 个标准误，$\mathrm{Var}(\hat\theta_W)$ 之差 0.05 约为 0.5 个标准误，都不显著；均值之差也都在约 1 个标准误之内。以种子 1 重复 1 万次得到 $\mathrm{Var}(\hat\theta_\pi) = 29.9$，比理论值高 1.5，约 2 个标准误。(c) 前六个分量的均值为 9.99、4.99、3.33、2.51、2.01、1.66，θ/i 为 10、5、3.33、2.5、2、1.67；单例比例的模拟值为 0.282，$1/a_{20} = 0.2819$。
3. (a) 一对序列在且仅在把它们分开的枝上的突变处不同，枝 $b$ 分开 $i_b(n - i_b)$ 对序列，故 $\hat\theta_\pi = \binom{n}{2}^{-1}\sum_{j<k} d_{jk} = \sum_b w_b K_b$。给定 $G$，各 $K_b$ 相互独立，$K_b \sim \mathrm{Poisson}(\mu L t_b)$，因此 $\mathrm{E}[\hat\theta_\pi \mid G] = \mu L\sum_b w_b t_b$，$\mathrm{Var}(\hat\theta_\pi \mid G) = \mu L\sum_b w_b^{2} t_b$。枝形式的 $\hat\theta_\pi$ 是各对样本之间连接枝长的平均，即 $\sum_b w_b t_b$；不按长度归一化时再乘以区段长度 $L$，乘以 $\mu$ 即得条件期望。(b) $\mathrm{E}[\mathrm{Var}(\hat\theta_\pi \mid G)] = \mu L\,\mathrm{E}[\sum_b w_b^{2} t_b]$ 只依赖于枝长的期望，与 θ 成正比，对应 $(n+1)\theta/[3(n-1)]$；$\mathrm{Var}(\mathrm{E}[\hat\theta_\pi \mid G])$ 来自枝长的随机性，与 $\theta^{2}$ 成正比，对应 $2(n^{2}+n+3)\theta^{2}/[9n(n-1)]$。(c) $\rho = 0$ 时谱系部分占 $\hat\theta_\pi$ 方差的 $24.93/28.67 \approx 0.87$，占 $\hat\theta_W$ 方差的 $12.60/15.43 \approx 0.82$；$\rho = 10$ 时依次为 $8.70/12.34 \approx 0.70$ 与 $4.85/7.63 \approx 0.64$。两种情形下谱系方差之比为 0.35（$\hat\theta_\pi$）与 0.39（$\hat\theta_W$），与 Day 047 中两条序列 $\bar T$ 的方差比 0.39 相近。突变部分等于 $\mu$ 乘以各位置上 $\mathrm{E}[\sum_b w_b^{2} t_b]$ 沿序列的积分；每个位置的局部树都服从 Kingman 溯祖，这一期望与重组无关。
4. (a) 10 万次模拟的分位数为 −1.73 与 1.74。另以 5 万次模拟计算，以 ±1.96 为临界值时，D 小于 −1.96 与大于 1.96 的比例约为 1.1% 与 1.3%，共约 2.4%，检验偏保守。(b) $\rho = 10$：负侧 0.42%、正侧 0.28%；瓶颈：负侧 7.1%、正侧 12.3%。(c) 见表 3 与第 3.2 节：瓶颈越近，D 越偏正；在约 0.1 至 0.5 个 $2N_A$ 代前转为偏负；更久远时趋于无影响。1000 至 5000 代前的瓶颈使两侧的拒绝率都升高，原因是 D 的方差增大。(d) 若以恒定群体的零分布为准，全基因组会出现大量假阳性，方向取决于瓶颈的时间，而且两个方向的极端值都会增多；真正受选择的区域可能淹没在这些假阳性之中。零分布应在由数据估计的人口史（并包含重组）下模拟得到；也常把各区段与全基因组的经验分布比较。两种做法都依赖于人口史估计的准确性，而选择本身也可能使人口史的估计产生偏差，这些问题在 Day 071 与 Day 074 中讨论。
5. (a) $\mathrm{E}[e_1 S] = e_1 \theta a_n = c_1\theta$；$\mathrm{E}[S(S-1)] = \mathrm{Var}(S) + \mathrm{E}[S]^{2} - \mathrm{E}[S] = \theta^{2}(a_n^{2} + b_n)$，故 $\mathrm{E}[e_2 S(S-1)] = c_2\theta^{2}$。(b) $a_{20} = 3.5477$，$b_{20} = 1.5937$，$e_1 = 0.024396$，$e_2 = 0.004508$。$S = 30$、$\hat\theta_\pi = 12$ 时，$\hat\theta_W = 8.456$，分子为 3.544，分母为 $\sqrt{4.654} = 2.157$，$D = 1.643$；$\hat\theta_\pi = 6$ 时 $D = -1.139$（代码验算；在 200 次模拟中，按此公式计算的 D 与 tskit 的 `Tajimas_D` 之差都在机器精度以内，最大约 $2 \times 10^{-16}$）。(c) $c_1 = 0.08655$，$c_2 = 0.06393$，理论值为 $0.8655 + 6.393 = 7.258$；5 万次模拟得 7.34，相差约 1%，在蒙特卡罗误差范围内。D 是分子与一个随机分母之比，分母由同一组数据估计，与分子相关，S 很小时尤其不稳定，因此 D 的均值与方差不严格等于 0 与 1，分布也不对称；表 1 中 D 的均值与标准差为 −0.088 与 0.893。
6. (a) 中性突变不影响谱系，分开后同一组谱系可以配上不同的突变率与突变模型，枝统计量也可以完全不用突变；默认改为离散坐标与有限位点突变（JC69），可以产生重复突变与多等位位点，更接近真实数据。与无限位点理论比较时，需设 `discrete_genome=False`，或核对重复突变的影响（练习 1）；此外还要注意 `samples` 的含义与倍性、时间单位以及统计量的归一化，它们与早期的 `msprime.simulate()` 不同。(b) 以 PSMC 为例：在若干已知人口史下（恒定、瓶颈、扩张，以及 Day 045 指出会造成混淆的群体结构）模拟二倍体基因组，μ 与 r 取实际物种的合理值，最好使用真实的重组图谱；比较推断的 $N(t)$ 与真实值，在多次重复中估计偏差与方差；改变序列长度与参数设定误差（如 μ 或 r 设错），必要时加入测序错误与缺失数据。评估 tsinfer 时，可比较推断的局部树与真实局部树的拓扑与断点，以及由它们计算的 TMRCA 或等位基因年龄，并改变样本大小、分相错误率与祖先状态的错误率。(c) 涉及选择的问题（选择性清除、背景选择、平衡选择）需要正向模拟或专门的模型；需要逐代追溯或样本相对于群体很大时，应检查溯祖近似（如改用离散时间 Wright–Fisher 模型）；连续空间中的群体、复杂的生活史与谱系结构等，通常也更适合用正向模拟处理。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 溯祖模拟 | coalescent simulation | 按溯祖过程向过去生成样本的谱系，再在谱系上随机放置中性突变，以得到给定模型下的样本数据 |
| 祖先模拟 | ancestry simulation | 只生成样本谱系（不含突变的树序列）的模拟步骤；msprime 中对应 sim_ancestry |
| 突变模拟 | mutation simulation | 在给定谱系的各条枝上按突变率与突变模型放置突变的模拟步骤；msprime 中对应 sim_mutations |
| 倍性 | ploidy | 每个个体所含的染色体组数目，即单倍体基因组的套数；msprime 中默认为 2，同时决定每个样本个体的样本节点数与溯祖的时间尺度 |
| 有限位点模型 | finite sites model | 允许同一位点发生多次突变的突变模型；msprime 1.0 默认在离散坐标上按 JC69 模型产生突变 |
| 按长度归一化 | span normalisation | tskit 统计量的默认处理：把结果除以所统计区间的序列长度，得到每单位长度的值 |
| 位点统计量 | site statistic | 由样本中的变异位点计算的统计量；无限位点模型下其期望等于突变率乘以相应的枝统计量 |
| Tajima's D | Tajima's D | 成对差异估计量与 Watterson 估计量之差除以该差值标准差的估计；标准中性模型下均值与方差近似为 0 与 1 |
| 零分布 | null distribution | 零假设成立时检验统计量的抽样分布；常需由模拟得到，并取决于样本大小、重组与人口史等模型设定 |
| 蒙特卡罗误差 | Monte Carlo error | 由有限次重复模拟造成的估计误差；均值估计的标准误随重复次数的平方根下降 |
| 正向模拟 | forward simulation | 从过去到现在逐代模拟群体中全部个体的方法，可以直接纳入选择，但计算量随群体大小与代数增长 |
| 回溯补全 | recapitation | 用溯祖模拟补全正向模拟起点时尚未合并的谱系，使正向模拟只需覆盖较近的时段 |

---

## 参考文献

- Baumdicker, F., Bisschop, G., Goldstein, D., Gower, G., Ragsdale, A. P., Tsambos, G., Zhu, S., Eldon, B., Ellerman, E. C., Galloway, J. G., Gladstein, A. L., Gorjanc, G., Guo, B., Jeffery, B., Kretzschmar, W. W., Lohse, K., Matschiner, M., Nelson, D., Pope, N. S., … Kelleher, J. (2022). Efficient ancestry and mutation simulation with msprime 1.0. *Genetics, 220*(3), iyab229. https://doi.org/10.1093/genetics/iyab229 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9176297)］
- Fu, Y.-X. (1995). Statistical properties of segregating sites. *Theoretical Population Biology, 48*(2), 172–197. https://doi.org/10.1006/tpbi.1995.1025
- Hudson, R. R. (2002). Generating samples under a Wright–Fisher neutral model of genetic variation. *Bioinformatics, 18*(2), 337–338. https://doi.org/10.1093/bioinformatics/18.2.337
- Kelleher, J., Etheridge, A. M., & McVean, G. (2016). Efficient coalescent simulation and genealogical analysis for large sample sizes. *PLoS Computational Biology, 12*(5), e1004842. https://doi.org/10.1371/journal.pcbi.1004842 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856371)］
- Kelleher, J., & Lohse, K. (2020). Coalescent simulation with msprime. In J. Y. Dutheil (Ed.), *Statistical population genomics* (Methods in Molecular Biology, Vol. 2090, pp. 191–230). Humana. https://doi.org/10.1007/978-1-0716-0199-0_9
- Ralph, P., Thornton, K., & Kelleher, J. (2020). Efficiently summarizing relationships in large samples: A general duality between statistics of genealogies and genomes. *Genetics, 215*(3), 779–797. https://doi.org/10.1534/genetics.120.303253 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337078)］
- Tajima, F. (1983). Evolutionary relationship of DNA sequences in finite populations. *Genetics, 105*(2), 437–460. https://doi.org/10.1093/genetics/105.2.437 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1202167)］
- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics, 123*(3), 585–595. https://doi.org/10.1093/genetics/123.3.585 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203831)］
- Watterson, G. A. (1975). On the number of segregating sites in genetical models without recombination. *Theoretical Population Biology, 7*(2), 256–276. https://doi.org/10.1016/0040-5809(75)90020-9

**网络资源**（访问日期 2026-12-20）

- tskit developers. (n.d.). *Tskit for population genetics*. tskit tutorials. https://tskit-dev.github.io/tutorials/popgen.html
- tskit developers. (n.d.). *Do you really need mutations?* tskit tutorials. https://tskit-dev.github.io/tutorials/no_mutations.html
- tskit developers. (n.d.). *Analysing tree sequences*. tskit tutorials. https://tskit-dev.github.io/tutorials/analysing_tree_sequences.html
- tskit developers. (n.d.). *Tree sequences and simulation*. tskit tutorials. https://tskit-dev.github.io/tutorials/simulation_overview.html

---

**上一讲** [Day 047 · 带重组的溯祖：ARG 与树序列](day047-coalescent-recombination-arg-tree-sequences.md) ｜ **下一讲** [Day 049 · 第 7 周复盘：溯祖理论](day049-week07-review.md)
