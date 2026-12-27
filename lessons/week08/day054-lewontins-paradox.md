# Day 054 · Lewontin 悖论

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 中性理论、近中性理论与连锁选择 ｜ **发布日期** 2026-12-26 ｜ **建议用时** 约 110 分钟（讲义 35′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 4 章 *Genetic Drift and Neutral Diversity*（中性多样性部分）与第 13 章 *The Effects of Linked Selection*；Buffalo（2021）*Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox*
> **关键词** Lewontin's paradox · paradox of variation · census population size · genetic draft · pseudohitchhiking model · background selection · non-equilibrium demography · relaxation time · harmonic mean · life-history strategy · drift-barrier hypothesis

## 学习目标

完成本讲后，应能够：

1. 陈述 Lewontin 悖论，把 $\pi = 4N_c(N_e/N_c)\mu$ 分解为各个因子，并说明一种解释必须满足什么条件；
2. 由循环清除模型导出遗传牵引下多样性随群体大小饱和乃至下降的条件，说明背景选择为什么在一阶近似下不能压缩多样性的种间范围；
3. 推导群体大小改变后多样性趋近新平衡的速度，解释普查大小极大的物种的多样性为何可能长期反映过去较小的群体，并用计算与模拟比较牵引、扩张与周期性瓶颈三种机制；
4. 说明生活史与突变率的种间差异如何作用于 $N_e/N_c$ 与 $\mu$；
5. 评价 Corbett-Detig 等（2015）、Coop（2016）与 Buffalo（2021）围绕连锁选择能否解释悖论的争论。

---

## 1 悖论

### 1.1 中性预期与观察

在突变–漂变平衡下，核苷酸多样性 $\pi = 4N_e\mu$（Day 033），其中 $N_e$ 为有效群体大小，$\mu$ 为每位点每代的中性突变率。若各物种的 $N_e$ 与**普查群体大小**（census population size）$N_c$ 成正比，$\mu$ 又相差不大，那么在对数坐标上，$\pi$ 应随 $N_c$ 以斜率 1 增长：普查大小相差几个数量级，多样性也应相差几个数量级。

数据并非如此。Lewontin（1974）在总结等位酶数据时已经注意到，群体大小相差悬殊的类群，其杂合度只在很窄的范围内变化；Buffalo（2021）指出，这一差异约为一个数量级。Day 004 第 1.2 节介绍过这批数据的背景；该讲练习 3 显示，取每位点 $\mu = 10^{-7}$，若 $N_e$ 从 $10^{4}$ 增至 $10^{8}$，无限等位基因模型下的杂合度应从约 0.004 升至约 0.98。这一矛盾称为 **Lewontin 悖论**（Lewontin's paradox），又称变异悖论（paradox of variation）。Leffler 等（2012）认为，测序成本的迅速下降使这一老问题可以重新研究，并汇总了已发表的核 DNA 序列多样性估计。他们强调这些数据还很初步，但多样性在同一门内的种间差异几乎与各门之间的差异一样大。Buffalo（2021）在摘要中概括道：后生动物的多样性只相差约两个数量级，而群体大小跨越了多个数量级。

### 1.2 一个分解

把多样性写成三个因子的乘积：

$$\pi = 4N_c \cdot \frac{N_e}{N_c} \cdot \mu .$$

取对数后，$\log\pi$ 对 $\log N_c$ 的斜率等于 1 加上 $\log(N_e/N_c)$ 与 $\log\mu$ 各自对 $\log N_c$ 的斜率。要使总斜率远小于 1，$N_e/N_c$ 或 $\mu$ 必须随 $N_c$ 系统地下降。一个对所有物种都相同的比值，例如 Frankham（1995）的全面估计中平均约 0.1 的 $N_e/N_c$（Day 031 第 5 节），只使直线平移，并不改变斜率。因此，任何解释都要回答：是什么使丰富物种的 $N_e/N_c$ 或 $\mu$ 特别低？Charlesworth 与 Jensen（2022）讨论的候选解释包括与突变有关的因素、群体细分与群体大小的变化，以及选择的直接与间接作用。本讲依次讨论连锁选择（第 2 节）、非平衡与群体大小的波动（第 3 节）、生活史与突变率（第 4 节），并在第 5 节回到普查大小本身的估计问题。

## 2 连锁选择

### 2.1 遗传牵引

Day 052 第 4 节导出，循环清除下两条谱系的溯祖速率为 $1/(2N) + \lambda$，其中 $N$ 为有效群体大小，$\lambda$ 为每代因清除而溯祖的概率，于是

$$\pi = \frac{4N\mu}{1 + 2N\lambda}.$$

这一结果有两种极限。第一，若 $\lambda$ 与 $N$ 无关，例如清除的频率由环境变化而不是突变供给决定，则 $2N\lambda \gg 1$ 时 $\pi \to 2\mu/\lambda$，多样性不再依赖 $N$；在 $N = 1/(2\lambda)$ 处，$\pi$ 恰为中性预期的一半。第二，若适应受有利突变供给的限制，清除速率约为 $2Nu_bs$，其中 $u_b$ 为每碱基每代的有利突变率，$s$ 为选择系数（Day 052 第 4 节），$\lambda$ 因而近似与 $N$ 成正比。记 $\lambda = kN$，则 $\pi = 4N\mu/(1 + 2kN^{2})$ 在 $N = (2k)^{-1/2}$ 处达到最大，此后随 $N$ 增大而下降（练习 2）。

这一思路由来已久。Maynard Smith 与 Haigh（1974）估计，在足够大的群体中，搭车对中性多态的总体效应会超过随机固定（Day 052 第 1.1 节）。Gillespie（2000）把选择替换在紧密连锁的中性位点上诱发的、类似漂变的随机变化称为**遗传牵引**（genetic draft），并用**伪搭车模型**（pseudohitchhiking model）近似它。这一模型的溯祖在每个节点上有随机数目的分支，是一种多重合并溯祖（Day 043），其位点频谱因而不同于中性平衡。Gillespie 认为，若牵引是比漂变更重要的随机力量，群体遗传学中的若干悖论便会消失。Gillespie（2001）进一步指出，牵引作用的方向与漂变相反：弱有利突变的替代速率随群体增大而降低，有害突变的替代速率则随之升高，而且这些速率对群体大小的依赖都很弱。Gillespie 据此提出，群体大小可能与物种的进化并不相干。

### 2.2 背景选择

Day 053 第 2.2 节表明，重组较多时，一段区域中部的 $B \approx e^{-U/R}$，其中 $U$ 为该区域每个二倍体每代的有害突变数，$R$ 为区域的图距。在一阶近似下，$B$ 与 $N$ 无关：背景选择使各物种的 $\log\pi$ 下降大致相同的量，并不改变斜率。只有当丰富物种的 $U/R$ 系统地更大时，背景选择才能压缩多样性的范围。Buffalo（2021）发现遗传图谱长度与普查大小负相关，即丰富物种的重组较少，这正是使连锁选择在丰富物种中更强的方向。由 Day 053 第 3.3 节还可以推断出另一个来源：经典理论的预测只适用于受到足够强选择的有害突变，而群体越大，选择"足够强"的突变所占的比例越高，有效的 $U$ 也随之增大。但这些效应都有上限，$B$ 不会低于由全部有害突变算出的 $e^{-U/R}$。要使多样性降低 $10^{4}$ 倍，需要 $U/R \approx 9.2$（练习 1）。

### 2.3 跨物种的估计

Corbett-Detig、Hartl 与 Sackton（2015）利用多样性与重组率的相关（Day 053）估计连锁选择的强度。他们在溯祖模型的框架下比较 40 个专性有性生殖的真核物种的全基因组多态数据与遗传图谱，估计自然选择使连锁中性多样性降低的程度，发现降低的幅度与以体型和分布范围为代理的普查大小正相关。这与第 2.1 节的预期方向一致，作者认为这有助于解释悖论。Coop（2016）重新分析了这些估计，认为支持很弱：按这些估计，去除连锁选择的影响之后，各物种的中性多样性仍然相差不大；要解释整个普查大小范围内的悖论，连锁选择造成的降低本身必须跨越几个数量级。换言之，连锁选择的方向是对的，问题在于量级。第 5 节将看到 Buffalo（2021）如何把这一论证定量化。

## 3 非平衡与群体大小的波动

### 3.1 趋近平衡的速度

$\pi = 4N_e\mu$ 是平衡值，而群体未必处于平衡。设群体在 $t$ 代以前由大小 $N_0$ 变为 $N_1$，此后保持不变。逆时间看，两条谱系在最近 $t$ 代内以速率 $1/(2N_1)$ 溯祖，更早时以 $1/(2N_0)$ 溯祖，于是

$$\pi(t) = 4\mu\Big[N_1\big(1 - e^{-t/(2N_1)}\big) + N_0\,e^{-t/(2N_1)}\Big].$$

$\pi$ 与新平衡值 $4N_1\mu$ 之差按 $e^{-t/(2N_1)}$ 衰减，**弛豫时间**（relaxation time）为 $2N_1$ 代。由此有两点推论。第一，扩张之后（$N_1 \gg N_0$，$t \ll 2N_1$），$\pi(t) \approx 4N_0\mu + 2\mu t$：多样性每代只增加 $2\mu$，与 $N_1$ 无关，升到原来的 10 倍约需 $18N_0$ 代（练习 3）。第二，弛豫时间由新的群体大小决定。下降之后，多样性很快反映新的小群体；扩张之后，它却长期停留在过去的水平。对 $N_1 = 10^{9}$ 的物种，弛豫时间为 $2 \times 10^{9}$ 代，即使每年 10 代，也相当于 $2 \times 10^{8}$ 年。Charlesworth 与 Jensen（2022）强调，许多物种与群体可能远未达到与其当前大小相应的较高平衡多样性。

### 3.2 波动与调和平均

Day 031 第 3.3 节说明，群体大小波动时，长期 $N_e$ 近似为各代大小的调和平均，由最小值主导。设群体在每个周期中有比例 $f$ 的时间处于瓶颈大小 $N_b$，其余时间为 $N$，则 $N_e \approx 1/[(1 - f)/N + f/N_b]$，$N \to \infty$ 时趋于 $N_b/f$。这一近似要求波动的周期远短于溯祖的时间尺度。于是，经历反复瓶颈的物种，不论当前多大，其多样性都受瓶颈的大小与持续时间限制。

### 3.3 三种机制的比较

下面的程序计算三种情形下由多样性推算的有效大小 $\pi/(4\mu) = \mathrm{E}[T_2]/2$。对分段恒定的群体大小历史，$\mathrm{E}[T_2]$ 可以逐段精确求和；程序再用 msprime（Day 048）模拟两条谱系的溯祖，检验这一计算。参数都是示例值，并有意使三者的上限都约为 $10^{5}$：牵引取 $\lambda = 5 \times 10^{-6}$；扩张指群体在 18 万代前由 $10^{4}$ 增至 $N$；周期性瓶颈指每 1 万代中有 1000 代处于 $10^{4}$。运行约需数秒。

```python
import numpy as np, msprime

def ET2(sizes, lengths):
    """Exact E[T2] in generations: sizes[i] holds for lengths[i] generations going back, the last size forever."""
    surv, total = 1.0, 0.0
    for N, L in zip(sizes[:-1], lengths):
        a = np.exp(-L / (2 * N))            # probability that the two lineages do not coalesce in this epoch
        total += surv * 2 * N * (1 - a)
        surv *= a
    return total + surv * 2 * sizes[-1]

def ET2_msprime(sizes, lengths, reps=20_000, seed=1):
    dem = msprime.Demography()
    dem.add_population(name="A", initial_size=sizes[0])
    for N, t in zip(sizes[1:], np.cumsum(lengths)):
        dem.add_population_parameters_change(time=t, initial_size=N, population="A")
    sims = msprime.sim_ancestry(samples=1, ploidy=2, demography=dem, num_replicates=reps, random_seed=seed)
    return np.mean([ts.first().tmrca(0, 1) for ts in sims])

lam = 5e-6                                  # draft: per-generation probability that a sweep merges two lineages
def expansion(N):                           # grew from 1e4 to N, 180,000 generations ago
    return [N, 1e4], [1.8e5]
def cycles(N, K=300):                       # 9,000 generations at N, then 1,000 generations at 1e4, repeated
    return [N, 1e4] * K + [1 / (0.9 / N + 0.1 / 1e4)], [9_000, 1_000] * K

print("N      equilibrium   draft  expansion  cycles")     # each entry: N_e implied by pi, = E[T2] / 2
for N in 10.0 ** np.arange(4, 11):
    print(f"{N:.0e} {N:11.0f} {N / (1 + 2 * N * lam):7.0f} {ET2(*expansion(N)) / 2:10.0f} {ET2(*cycles(N)) / 2:7.0f}")
for name, model in [("expansion", expansion), ("cycles", cycles)]:
    print(f"{name}, N = 1e7: exact {ET2(*model(1e7)) / 2:.0f}, msprime {ET2_msprime(*model(1e7)) / 2:.0f}")
# N      equilibrium   draft  expansion  cycles
# 1e+04       10000    9091      10000   10000
# 1e+05      100000   50000      63409   53698
# 1e+06     1000000   90909      95208   93802
# 1e+07    10000000   99010      99507  101354
# 1e+08   100000000   99900      99951  102177
# 1e+09  1000000000   99990      99995  102260
# 1e+10 10000000000   99999     100000  102268
# expansion, N = 1e7: exact 99507, msprime 99461
# cycles, N = 1e7: exact 101354, msprime 101092
```

**表 1** 三种机制下由多样性推算的有效大小 $\pi/(4\mu)$（参数见正文；代码验算）

| $N$ | 平衡 | 牵引 | 扩张 | 周期性瓶颈 |
|---|---|---|---|---|
| $10^{4}$ | 10 000 | 9 091 | 10 000 | 10 000 |
| $10^{5}$ | 100 000 | 50 000 | 63 409 | 53 698 |
| $10^{6}$ | $10^{6}$ | 90 909 | 95 208 | 93 802 |
| $10^{7}$ | $10^{7}$ | 99 010 | 99 507 | 101 354 |
| $10^{8}$ | $10^{8}$ | 99 900 | 99 951 | 102 177 |
| $10^{9}$ | $10^{9}$ | 99 990 | 99 995 | 102 260 |
| $10^{10}$ | $10^{10}$ | 99 999 | 100 000 | 102 268 |

普查大小跨越 6 个数量级，三种机制下的多样性都只变化约 1 个数量级，对数坐标上的平均斜率约为 0.17，而且都在 $N \approx 10^{6}$ 以上趋于饱和。msprime 的结果与精确计算相符。周期性瓶颈的上限略高于调和平均给出的 $N_b/f = 10^{5}$，因为现在恰好处于高位期的末尾，最近 9000 代中几乎不发生溯祖；若对取样时刻在周期中的位置取平均，$N = 10^{10}$ 时得到 100 016，与调和平均一致（代码验算）。

这张表的要点不在具体数值，而在于三种机制的共同结构：每一种都引入了一个与当前 $N$ 无关的尺度，即 $1/(2\lambda)$、$N_0 + t/2$ 与 $N_b/f$。只有当这些尺度在物种之间的差异远小于普查大小的差异时，它们才能解释悖论。若瓶颈大小与当前大小成正比，压缩就会消失（练习 4）。这些尺度是否真的相近，是经验问题。三种机制的印记也不同：扩张使位点频谱偏向稀有变异（Day 045）；牵引产生多重合并的谱系；快速波动下的谱系则近似为有效大小等于调和平均的 Kingman 溯祖。

## 4 生活史与突变率

### 4.1 生活史与 $N_e/N_c$

Day 031 第 3.2 节给出 $N_e = (4N - 2)/(V_k + 2)$，其中 $V_k$ 为子代数的方差：$V_k$ 越大，$N_e/N$ 越小。Hauser 等（2002）对一个被过度捕捞的真鲷群体的研究表明，高繁殖力海洋鱼类的 $N_e/N$ 可以低到 $10^{-5}$ 的数量级（Day 031 第 6 节）。若这种极端的繁殖方差在丰富物种中更常见，$N_e/N_c$ 就会随 $N_c$ 下降。Romiguier 等（2014）对 76 种动物的比较（Day 051 第 3.1 节）提供了另一类证据：多样性主要可以由与亲代投入有关的生活史性状预测，长寿、低繁殖力、育幼的物种多样性低，短寿、高繁殖力的物种多样性高，而地理分布范围与是否为入侵种则没有可检测的影响。这意味着，决定长期 $N_e$ 的因素与生活史的关联，可能比与当前分布范围的关联更紧密。值得注意的是，高繁殖力物种的多样性较高，与"高繁殖力导致极大的子代数方差"这一简单推论的方向相反，说明生活史对 $N_e$ 的作用不能只用 $V_k$ 概括。

### 4.2 突变率

漂变障碍假说（Day 016）认为，选择不断提高复制的保真度，而改进的极限由漂变的强度决定（Lynch et al. 2016）。因此，$N_e$ 较大的物种可以把突变率压得更低。若 $\mu \propto N_e^{-a}$（$0 < a < 1$），则 $\pi \propto N_e^{1 - a}$，多样性的种间范围随之缩小。不过，这只涉及 $\pi$ 与 $N_e$ 的关系，不涉及 $N_e$ 与 $N_c$ 之间的差距：用各物种自身的突变率换算得到的 $N_e = \pi/(4\mu)$，仍然需要前几节的机制来解释。

## 5 案例研究：多样性与普查大小的定量关系

**问题** 在基因组时代的数据中，多样性与普查大小究竟有多大关系？现有的连锁选择模型能否把多样性降低到足以解释悖论的程度？

**方法** Buffalo（2021）汇总了 9 个门、172 个后生动物类群已发表的多样性估计，并为每个类群重新估计普查大小：由地理分布记录估计分布范围，由体重推算种群密度。作者用系统发育比较方法检验多样性与普查大小的关系，并估计其系统发育信号。然后，作者以观察到的多样性与无连锁选择时预期多样性之比度量连锁选择的作用，用背景选择与循环搭车模型预测这一比值在各物种中可能有多小，再检验预测能否再现观察到的多样性–普查大小关系。

**结果** 多样性随普查大小显著增加，在考虑系统发育之后依然如此，但普查大小极大的类群多样性出奇地低。遗传图谱长度与普查大小负相关，说明在丰富物种中连锁选择对多样性的降低应当更强。尽管如此，即使假定选择强而普遍，即使采用一般认为连锁选择特别强的黑腹果蝇中估计的选择参数，模型预测的多样性格局也与观察不符。作者据此认为，现有的连锁选择模型不太可能解释这一关系，背景选择与循环搭车之外的过程必定也在限制多样性。

**意义** 第一，悖论在基因组数据与更系统的普查估计下依然存在，而且可以定量地提出：一种解释必须给出所需的降低幅度，而不只是方向（第 2.3 节）。第二，连锁选择的方向正确，丰富物种重组较少，降低应当更强，但量级不足，这与 Coop（2016）的论证一致。第三，剩下的候选主要是第 3–4 节的机制：非平衡、反复的瓶颈、生活史与繁殖方差。这类解释需要独立的人口历史证据，例如位点频谱（Day 045）或时间序列样本。第四，结论依赖于普查大小的估计。由体重推算密度、由分布记录推算范围，只能给出数量级；Charlesworth 与 Jensen（2022）也指出，普查大小的估计往往依赖间接方法，不确定性很大。对于连续分布、按距离隔离的物种（Day 038），用整个物种的个体数衡量 $N_c$ 是否恰当，本身就是一个问题。这一悖论尚无公认的解答。它提醒我们，$\pi = 4N_e\mu$ 中的 $N_e$ 是由谱系定义的量，并不简单地等于今天数得出来的个体数。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 4 章 Genetic Drift and Neutral Diversity](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity) | 重读中性多样性与有效群体大小的部分，与第 1、3 节对照，约 15 分钟 |
| 必读 | Coop：[第 13 章 The Effects of Linked Selection](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/13%3A_The_Effects_of_Linked_Selection) | 重读连锁选择降低中性多样性的论证，与第 2 节对照，约 15 分钟 |
| 精读 | Buffalo（2021）：[eLife 全文](https://elifesciences.org/articles/67509) | 第 5 节的案例研究，约 30 分钟 |
| 选读 | Leffler et al.（2012）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3439417) | 测序时代对悖论的重提；第 1 节 |
| 选读 | Corbett-Detig et al.（2015）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4393120) | 40 个物种中连锁选择的估计；第 2.3 节 |
| 选读 | Charlesworth & Jensen（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9305300) | 各种解释的评述；第 3 节与第 5 节 |
| 选读 | Gillespie（2000）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461093) | 遗传牵引与伪搭车模型；第 2.1 节 |

## 思考与练习

1. **（计算）** 悖论的量级与背景选择。(a) 设两个物种的 $N_c$ 相差 $10^{8}$ 倍，$\pi$ 只相差 $10^{2}$ 倍，二者的 $\mu$ 与 $N_e/N_c$ 原本相同（练习假设）。对数坐标上两点连线的斜率是多少？若全部差距都由丰富物种中的连锁选择造成，其 B 值需要多小？(b) 由 $B = e^{-U/R}$ 求 $B = 10^{-2}$、$10^{-4}$ 与 $10^{-6}$ 所需的 $U/R$。(c) 设某条染色体的图距为 1 摩尔根（练习假设），要使其中部的 $B = 10^{-4}$，这条染色体每代需要产生多少个有害突变？(d) 为什么一个对所有物种都相同的 $N_e/N_c$ 不能解释悖论？
2. **（推导与计算）** 遗传牵引。(a) 由 $\pi = 4N\mu/(1 + 2N\lambda)$ 求 $N \to \infty$ 时的极限，以及 $\pi$ 降为中性预期一半时的 $N$。(b) 取 $\lambda = 5 \times 10^{-6}$，计算 $N = 10^{4}$、$10^{6}$ 与 $10^{8}$ 时的 $\pi/(4\mu)$，并与表 1 比较。(c) 若 $\lambda = kN$，证明 $\pi$ 在 $N^{*} = (2k)^{-1/2}$ 处最大，且最大值为 $\pi^{*} = 2N^{*}\mu$。(d) 取 $k = 5 \times 10^{-11}$（$N = 10^{5}$ 时 $\lambda = 5 \times 10^{-6}$），求 $N^{*}$ 以及 $N = 10^{7}$ 时的 $\pi/(4\mu)$。(e) 第 5 节的结果与 (d) 的预测是否相容？
3. **（计算）** 非平衡。(a) 由第 3.1 节的公式证明：$N_1 \gg N_0$、$t \ll 2N_1$ 时 $\pi(t) \approx 4N_0\mu + 2\mu t$。(b) 多样性升至原来的 10 倍需要多少代？取 $N_0 = 10^{5}$ 求数值，并以 $N_1 = 10^{9}$ 用精确公式检验。(c) 比较多样性与新平衡值之差减半所需的代数：群体由 $10^{6}$ 降至 $10^{4}$，以及由 $10^{4}$ 增至 $10^{6}$。(d) 一个物种在 2 万年前由 $10^{6}$ 扩张至 $10^{10}$，每年 10 代，$\mu = 10^{-9}$（练习假设）。求现今的 $\pi$ 与 $\pi/(4\mu)$，并与平衡值比较。
4. **（计算与思考）** 波动与调和平均。(a) 用第 3.2 节的调和平均近似计算表 1 中 $N = 10^{5}$ 与 $10^{6}$ 时周期性瓶颈的 $N_e$，并与表中的精确值比较。(b) 若瓶颈大小与当前大小成正比（$N_b = N/10$，$f = 0.1$），$N_e$ 如何随 $N$ 变化？这对用群体大小的波动解释悖论意味着什么？(c) 调和平均近似要求什么条件？若波动的周期远长于 $2N_e$ 代，现今的多样性主要反映哪一段历史？
5. **（文献评论）** 连锁选择能否解释悖论。(a) 为什么"连锁选择造成的降低与普查大小正相关"本身不足以解释悖论？Coop（2016）的论证要求满足什么定量条件？(b) Buffalo（2021）的普查大小由分布范围与由体重推算的密度得到。若 $\log N_c$ 含有较大的随机测量误差，多样性对 $\log N_c$ 的回归斜率会偏高还是偏低（Day 051 第 2.3 节）？这对悖论的强弱意味着什么？(c) 设计一项研究，区分非平衡的人口历史与遗传牵引这两种解释：需要哪些数据，两种解释的预期有何不同？

<details><summary>答案要点</summary>

1. (a) 斜率为 $\log 10^{2}/\log 10^{8} = 0.25$。缺失的倍数为 $10^{8}/10^{2} = 10^{6}$，即 $B = 10^{-6}$。(b) $U/R = \ln(1/B)$，依次为 4.61、9.21 与 13.82（代码验算）。(c) $U = 9.21 \times 1 \approx 9.2$，即这条染色体每代平均要出现约 9 个有害突变，而且都受到足够强的选择。(d) $\log\pi = \log 4 + \log N_c + \log(N_e/N_c) + \log\mu$。比值为常数时，第三项只是一个常数，直线平移而斜率仍为 1。
2. (a) $N \to \infty$ 时 $\pi \to 2\mu/\lambda$；$2N\lambda = 1$ 即 $N = 1/(2\lambda)$ 时为中性预期的一半。(b) 9091、90 909 与 99 900，与表 1 的"牵引"列一致；极限为 $1/(2\lambda) = 10^{5}$，在 $N = 10^{5}$ 处恰为一半。(c) 令 $\mathrm{d}\pi/\mathrm{d}N = 0$，得 $(1 + 2kN^{2}) - 4kN^{2} = 0$，$N^{*} = (2k)^{-1/2}$；代入得 $\pi^{*} = 4N^{*}\mu/2 = 2N^{*}\mu$。(d) $N^{*} = 10^{5}$，此时 $\pi/(4\mu) = 5 \times 10^{4}$；$N = 10^{7}$ 时 $\pi/(4\mu) = 10^{7}/(1 + 10^{4}) \approx 1000$（代码验算）。(e) 不相容。Buffalo（2021）发现多样性随普查大小显著增加，而 (d) 预言丰富物种的多样性更低。若牵引起作用，$\lambda$ 随 $N$ 增长的速度应当慢得多，例如适应不受新突变供给的限制。
3. (a) 令 $x = t/(2N_1)$，由 $e^{-x} \approx 1 - x$ 得 $\pi \approx 4\mu[N_1x + N_0(1 - x)] = 4N_0\mu + 2\mu t - 2N_0\mu t/N_1$，末项相对于 $2\mu t$ 可以忽略。(b) $4N_0\mu + 2\mu t = 40N_0\mu$，$t = 18N_0 = 1.8 \times 10^{6}$ 代。$N_1 = 10^{9}$ 时精确公式给出的倍数为 9.995。(c) 两种情形都按 $e^{-t/(2N_1)}$ 衰减，减半需 $2N_1\ln 2$ 代：降至 $10^{4}$ 时约 13 863 代，增至 $10^{6}$ 时约 1 386 294 代，相差 100 倍。(d) $t = 2 \times 10^{5}$ 代，$\pi/(4\mu) = 10^{10}(1 - e^{-10^{-5}}) + 10^{6}e^{-10^{-5}} \approx 1.1 \times 10^{6}$，$\pi \approx 0.0044$（代码验算）。这只有当前大小的 0.011%，几乎完全反映扩张之前的群体。平衡值 $4N_1\mu = 40$ 已超出无限位点模型的适用范围，意味着几乎每个位点都会是多态的，它不是有意义的"预期"。
4. (a) 调和平均分别为 52 632 与 91 743，精确值为 53 698 与 93 802，高约 2%，原因见第 3.3 节（现在处于高位期的末尾）。(b) $N_e \approx 1/(0.9/N + 1/N) = N/1.9$，与 $N$ 成正比，斜率为 1。波动只降低 $N_e/N_c$，并不压缩范围。要用波动解释悖论，必须假定各物种瓶颈的大小比它们当前的大小相近得多。(c) 要求波动的周期远短于 $2N_e$ 代。周期远长于 $2N_e$ 时，多样性主要反映最近一个阶段，其弛豫时间为该阶段大小的 2 倍代数。小群体很快忘记过去，大群体则长期保留过去的印记。
5. (a) 正相关只说明方向。要把斜率从 1 压到观察值，丰富物种中的降低必须比稀有物种大好几个数量级。Coop 指出，按 Corbett-Detig 等的估计，去除连锁选择影响后各物种的多样性仍相差不大，所估计的降低远不足以填补普查大小的跨度。(b) 自变量中的随机误差使斜率向零偏（回归稀释），观察到的斜率会低估真实斜率，悖论因而显得比实际更强。系统误差的方向则难以一概而论，例如密度与体重的异速关系在不同类群中可能不同，物种的分布范围也不等于实际占据的面积。(c) 一种设计是：同一物种内比较重组率与基因密度不同的区域，并比较多个物种。非平衡的人口历史作用于全基因组，各区域的频谱偏斜相似，而且与局部重组率无关。牵引的作用集中在重组率低、功能元件密集的区域，频谱带有多重合并的特征，并随局部重组率变化。时间序列样本或古 DNA 可以直接检验多样性是否随时间变化。比较 X 染色体与常染色体也能提供额外的约束。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| Lewontin 悖论 | Lewontin's paradox | 又称变异悖论（paradox of variation）：物种间中性多样性的变化范围远窄于普查群体大小的变化范围，与 π = 4Nₑμ 的简单中性预期不符的现象 |
| 遗传牵引 | genetic draft | 选择替换在紧密连锁的中性位点上诱发的类似漂变的随机变化；Gillespie（2000）命名，其强度主要取决于清除的速率而非群体大小 |
| 伪搭车模型 | pseudohitchhiking model | Gillespie 用来近似循环搭车效应的单位点模型；其溯祖在每个节点上有随机数目的分支 |
| 弛豫时间 | relaxation time | 群体大小改变后，中性多样性与新平衡值之差按指数衰减的时间常数；对成对多样性而言为新的有效大小的 2 倍代数 |

## 参考文献

- Buffalo, V. (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. *eLife, 10*, e67509. https://doi.org/10.7554/eLife.67509 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8486380)］
- Charlesworth, B., & Jensen, J. D. (2022). How can we resolve Lewontin's paradox? *Genome Biology and Evolution, 14*(7), evac096. https://doi.org/10.1093/gbe/evac096 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9305300)］
- Coop, G. (2016). Does linked selection explain the narrow range of genetic diversity across species? *bioRxiv*. https://doi.org/10.1101/042598
- Corbett-Detig, R. B., Hartl, D. L., & Sackton, T. B. (2015). Natural selection constrains neutral diversity across a wide range of species. *PLoS Biology, 13*(4), e1002112. https://doi.org/10.1371/journal.pbio.1002112 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4393120)］
- Frankham, R. (1995). Effective population size/adult population size ratios in wildlife: A review. *Genetical Research, 66*(2), 95–107. https://doi.org/10.1017/S0016672300034455
- Gillespie, J. H. (2000). Genetic drift in an infinite population: The pseudohitchhiking model. *Genetics, 155*(2), 909–919. https://doi.org/10.1093/genetics/155.2.909 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461093)］
- Gillespie, J. H. (2001). Is the population size of a species relevant to its evolution? *Evolution, 55*(11), 2161–2169. https://doi.org/10.1111/j.0014-3820.2001.tb00732.x
- Hauser, L., Adcock, G. J., Smith, P. J., Ramirez, J. H., & Carvalho, G. R. (2002). Loss of microsatellite diversity and low effective population size in an overexploited population of New Zealand snapper (*Pagrus auratus*). *Proceedings of the National Academy of Sciences of the United States of America, 99*(18), 11742–11747. https://doi.org/10.1073/pnas.172242899 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC129339)］
- Leffler, E. M., Bullaughey, K., Matute, D. R., Meyer, W. K., Ségurel, L., Venkat, A., Andolfatto, P., & Przeworski, M. (2012). Revisiting an old riddle: What determines genetic diversity levels within species? *PLoS Biology, 10*(9), e1001388. https://doi.org/10.1371/journal.pbio.1001388 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3439417)］
- Lewontin, R. C. (1974). *The genetic basis of evolutionary change*. Columbia University Press.
- Lynch, M., Ackerman, M. S., Gout, J.-F., Long, H., Sung, W., Thomas, W. K., & Foster, P. L. (2016). Genetic drift, selection and the evolution of the mutation rate. *Nature Reviews Genetics, 17*(11), 704–714. https://doi.org/10.1038/nrg.2016.104
- Maynard Smith, J., & Haigh, J. (1974). The hitch-hiking effect of a favourable gene. *Genetical Research, 23*(1), 23–35. https://doi.org/10.1017/S0016672300014634
- Romiguier, J., Gayral, P., Ballenghien, M., Bernard, A., Cahais, V., Chenuil, A., Chiari, Y., Dernat, R., Duret, L., Faivre, N., Loire, E., Lourenco, J. M., Nabholz, B., Roux, C., Tsagkogeorga, G., Weber, A. A.-T., Weinert, L. A., Belkhir, K., Bierne, N., … Galtier, N. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. *Nature, 515*(7526), 261–263. https://doi.org/10.1038/nature13685

**网络资源**（访问日期 2026-12-26）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 4 Genetic drift and neutral diversity. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/04%3A_Genetic_Drift_and_Neutral_Diversity
- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 13 The effects of linked selection. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/13%3A_The_Effects_of_Linked_Selection

---

**上一讲** [Day 053 · 背景选择与 Hill–Robertson 干扰](day053-background-selection-hill-robertson-interference.md) ｜ **下一讲** [Day 055 · 重组的进化：遗传学理论](day055-evolution-of-recombination-genetic-theories.md)
