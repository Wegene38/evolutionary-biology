# Day 057 · 数量性状与多基因遗传

> **部分** 第三部分 表型进化与适应 ｜ **周次** 第 9 周 数量遗传学 ｜ **发布日期** 2026-12-29 ｜ **建议用时** 约 150 分钟（讲义 40′ · 主读／主看 75′ · 练习 35′）
> **主读** Coop 讲义第 7 章 *Phenotypic Variation and the Resemblance Between Relatives*；Fisher（1918）*The correlation between relatives on the supposition of Mendelian inheritance*
> **关键词** quantitative trait · polygenic inheritance · regression toward the mean · pure line · segregation variance · Castle–Wright estimator · liability-threshold model · infinitesimal model · Mendelian sampling variance · genic variance · Bulmer effect · omnigenic model

## 学习目标

完成本讲后，应能够：

1. 说明 Galton 的回归、Johannsen 的纯系与 East 的烟草杂交各自揭示了连续变异的什么性质，以及它们怎样把连续变异与孟德尔遗传联系起来；
2. 写出加性多基因模型的均值与方差，解释环境变异为何会抹平离散的基因型类别，并用易患性–阈值模型说明离散的表型也可以由多基因决定；
3. 推导 Castle–Wright 有效因子数估计量，说明它为何只给出位点数的下限；
4. 叙述无穷小模型的定义，解释选择为何能显著改变性状均值，而每个位点的等位基因频率几乎不变；
5. 推导 Bulmer 效应的递推式，用模拟检验无穷小模型的预测，并评价人类身高的全基因组关联研究对多基因模型的意义。

---

## 1 从连续变异到孟德尔因子

### 1.1 问题

**数量性状**（quantitative trait）是表型值在群体中连续分布或可取许多个值的性状，例如身高、体重与作物产量。这类性状受许多位点与环境共同影响，通常无法按孟德尔比例分类；许多位点共同决定一个性状的遗传方式称为**多基因遗传**（polygenic inheritance）。Day 003 第 4 节介绍了 20 世纪初生物统计学派与孟德尔学派之争，以及 Fisher（1918）的调和；在 Fisher 之前，已有人尝试调和两派（Visscher & Goddard 2019）。本讲先回顾三项早期工作，再建立加性多基因模型与无穷小模型。

### 1.2 Galton 的回归

Galton（1886）分析了家庭的身高记录。为把两性放在同一尺度上，Galton 把女性身高乘以 1.08，再按父母身高的平均值，即**中亲值**（mid-parent value），对子女分组。结果，子女偏离群体平均的幅度与中亲值偏离幅度之比约为 2∶3：很高的父母，子女平均也高，但不如父母那样高。Galton 称之为"向平庸回归"（regression towards mediocrity），今天称为**向均值回归**（regression toward the mean）。

亲属间的相似性由此可以用回归系数定量描述，这是估计遗传力的出发点（Day 059）。它也带来一个难题：若每代子女都向均值回归，群体变异为何没有逐代缩小？答案是同一家庭的子女之间仍有变异，回归只说明条件均值向群体平均靠拢（练习 3）。

### 1.3 Johannsen 的纯系

Johannsen（1911）总结了用菜豆所做的实验。菜豆自花授粉，一株植物经连续自交得到的后代构成一个**纯系**（pure line），在遗传上近乎同质。在由许多纯系混合而成的群体中，选种大粒种子可以使后代粒重增加，因为被选中的往往属于遗传上偏大的纯系；但在同一个纯系内部，个体之间的变异不遗传，选择没有效果。Johannsen 由此区分了基因型与表型（Day 003 第 3 节）：表型相同的个体可以有不同的基因型，基因型相同的个体也可以因环境不同而有不同的表型。因此，表型变异至少有遗传与环境两个来源，选择只有在存在遗传变异时才产生响应（Day 058）。

### 1.4 East 的烟草杂交

多因子假说（Day 003）认为，连续变异由许多孟德尔因子共同决定。East（1913）用两种花冠长度相差很大的烟草做杂交：*Nicotiana forgetiana* 的花冠平均长约 25.6 mm，*N. alata* var. *grandiflora* 约 78.8 mm。F1 介于两个亲本之间。East 认为环境对花冠长度的影响可以忽略，而 F2 的分布可以用四对累加而独立的因子的分离来解释。

按这一假说，设两个纯合亲本在 $L$ 对独立、效应相等且可加的因子上差别最大。F1 全为杂合子，个体之间只有环境差异；F2 中各对因子重新分离，F2 方差超出 F1 方差的部分称为**分离方差**（segregation variance）。F2 中在全部 $L$ 对因子上都与某一亲本相同的个体只占 $(1/4)^L$，两端合计 $2(1/4)^L$：$L = 1$ 时为一半，$L = 4$ 时为 1/128，$L = 10$ 时约为 $1.9 \times 10^{-6}$（代码验算）。因子数越多，F2 越难重现亲本的极端值，分布也越接近连续的单峰曲线。

## 2 加性多基因模型

### 2.1 模型与中心极限定理

设性状受 $L$ 个位点影响。位点 $l$ 上"+"等位基因的频率为 $p_l$，$q_l = 1 - p_l$；个体在该位点携带的"+"等位基因数为 $n_l \in \{0, 1, 2\}$，每个拷贝使性状增加 $a_l$。加性模型假设效应在位点内与位点间都可以相加，即没有显性与上位效应：

$$z = \mu + \sum_{l=1}^{L} a_l (n_l - 2p_l) + e,$$

其中 $z$ 为表型值，$\mu$ 为群体均值，$e$ 为均值为 0、方差为 $V_E$、与基因型独立的环境偏差。若各位点处于 Hardy–Weinberg 平衡，则 $\operatorname{Var}(n_l) = 2p_l q_l$；若位点之间处于连锁平衡（Day 024），不同位点的 $n_l$ 互不相关，于是

$$V_G = \sum_{l=1}^{L} 2 p_l q_l a_l^2, \qquad V_P = V_G + V_E,$$

$V_G$ 为遗传方差，$V_P$ 为表型方差。在加性模型下，$V_G$ 就是加性遗传方差 $V_A$；显性与上位效应留待 Day 058。$L$ 个位点的频率均为 1/2、效应均为 $a$ 时，$V_G = L a^2/2$，即 Day 003 的结果。

当 $L$ 很大、且没有哪一个位点在 $V_G$ 中占主导时，遗传值是许多独立小量之和，由中心极限定理近似服从正态分布，这解释了许多数量性状的钟形分布。

### 2.2 环境变异抹平基因型类别

每个基因型类别加上环境偏差后成为一条正态曲线，相邻曲线重叠到一定程度，各个峰便融为一个。以 F2 为例，设相邻基因型类别的间隔为 $a$（一个等位基因拷贝的效应），环境偏差的标准差为 $\sigma_E$。数值计算表明，一个位点的 F2（三个基因型类别，频率为 1/4、1/2、1/4）在 $\sigma_E > 0.381a$ 时只剩一个峰；两个与三个位点的临界值分别为 $0.412a$ 与 $0.431a$（代码验算，练习 1）。可见，即使只有一个位点，中等程度的环境变异也足以使分布看起来连续，钟形分布本身不能说明位点有多少；要判断位点数，需要杂交设计（第 2.4 节）或基因组定位（Day 068）。

### 2.3 离散的表型，连续的基础

有些性状只有"有"与"无"两类，例如某些疾病，但同样可以是多基因的。**易患性–阈值模型**（liability-threshold model）假设每个个体有一个不能直接观察的连续变量，即易患性（liability），它由许多位点与环境共同决定，易患性超过阈值的个体发病。Falconer（1965）把易患性的度量尺度选定为使其服从正态分布，这是对度量尺度的约定，而不是对生物学机制的假设；由此可以从亲属中的发病率估计易患性的遗传力。若群体患病率为 1%，阈值位于均值以上 2.33 个标准差处，患者易患性的平均值为 2.67 个标准差（代码验算）。在这一模型中，患者亲属的发病率可以远高于群体患病率，而并不需要一个主效基因（练习 6）。

### 2.4 有效因子数：Castle–Wright 估计量

比判断 F2 分布形状更定量的方法，是比较两个亲本的均值差与分离方差。设两个近交系在 $L$ 个不连锁的加性位点上固定了相反的等位基因，亲本 1 在每个位点上都携带"+"等位基因，每个拷贝的效应为 $a$，于是两个亲本的均值差为 $D = 2La$。F1 全为杂合子，方差仅为 $V_E$；F2 中每个位点的基因型值以 1/4、1/2、1/4 的概率取 $+a$、$0$、$-a$，方差为 $a^2/2$。因此

$$\sigma^2_{\mathrm{seg}} = V_{F_2} - V_{F_1} = \frac{L a^2}{2}, \qquad n_e = \frac{D^2}{8\sigma^2_{\mathrm{seg}}},$$

其中 $\sigma^2_{\mathrm{seg}}$ 为分离方差，$V_{F_1}$、$V_{F_2}$ 为两代的表型方差，$n_e$ 为有效因子数。在上述假设下 $n_e = L$。这一估计量通常以 Castle 与 Wright 命名。Lande（1981）指出，该方法并不要求亲本是纯合的近交系，也可用于远交群体之间的差异，但它给出的只是位点数的下限。若各位点效应 $a_l$ 不等，$n_e = (\sum_l a_l)^2 / \sum_l a_l^2$，由 Cauchy–Schwarz 不等式，它不大于 $L$；若亲本 1 在部分位点上携带"−"等位基因，这些位点对 $D$ 的贡献相互抵消，却照样贡献分离方差，$n_e$ 更小（练习 2）。紧密连锁的位点在 F2 中像一个因子一样分离，同样使估计值偏小。

## 3 Fisher（1918）的综合

Fisher（1918）证明，若性状由大量孟德尔因子与环境共同决定，生物统计学派测得的亲属间相关可以从孟德尔遗传定量地推导出来。这篇论文奠定了数量遗传学的基础，也以艰深难读著称，因为它同时引入了新的概念、模型与统计方法（Visscher & Goddard 2019）；统计学中的"方差"（variance）一词即由此文引入（Charlesworth & Edwards 2018）。

现代的表述借助回归（Coop 第 7 章）。对任一位点，把基因型值对"+"等位基因的拷贝数做最小二乘回归，斜率称为该等位基因的平均效应（average effect）$\alpha_l$；各位点拟合值之和 $A = \sum_l \alpha_l (n_l - 2p_l)$ 称为个体的育种值（breeding value），其方差即加性遗传方差 $V_A$，基因型值中回归不能解释的部分则来自显性与上位效应（Day 058）。纯加性模型中 $\alpha_l = a_l$，育种值就是遗传值。由于子代从双亲各得到一个随机配子，子代育种值的期望等于双亲育种值的平均。

亲属之间的相似性由此得到解释：不考虑上位效应时，两个亲属之间的遗传协方差只取决于 $V_A$、显性方差 $V_D$ 以及二者同源相同（Day 039）的期望程度（Visscher & Goddard 2019）。写成公式，

$$\operatorname{Cov}(x, y) = 2\Theta_{xy} V_A + \Delta_{xy} V_D,$$

其中 $\Theta_{xy}$ 为个体 $x$ 与 $y$ 的亲缘系数（Day 039），$\Delta_{xy}$ 为二者在同一位点上的两个等位基因都分别与对方同源相同的概率。亲子之间 $\Theta = 1/4$、$\Delta = 0$，协方差为 $V_A/2$；全同胞之间 $\Theta = 1/4$、$\Delta = 1/4$，协方差为 $V_A/2 + V_D/4$。在随机交配下，中亲值的方差为 $V_P/2$，子代对中亲值的回归斜率为 $(V_A/2)/(V_P/2) = V_A/V_P$，即狭义遗传力 $h^2$（Day 058、Day 059）。

## 4 无穷小模型

### 4.1 定义与检验

Barton et al.（2017）回顾了无穷小模型（infinitesimal model）的长期历史，其根源可追溯到 Galton 的观察以及 Pearson 对这些观察的分析。在他们的表述中，性状是遗传成分与非遗传成分之和；在每个家庭内部，子代的遗传成分服从正态分布，其均值为双亲遗传成分的平均，方差与双亲的性状值无关。对加性性状，

$$A_o = \frac{A_m + A_f}{2} + \delta, \qquad \delta \sim N\!\left(0, \tfrac{1}{2} V_0\right),$$

其中 $A_o$、$A_m$、$A_f$ 分别为子代、母本与父本的育种值，$\delta$ 为孟德尔抽样偏差，其方差称为**孟德尔抽样方差**（Mendelian sampling variance），$V_0$ 为基础群体（处于连锁平衡）的加性遗传方差。若双亲本身是近交个体，其纯合的位点不再分离，$\delta$ 的方差相应减小。

Barton et al.（2017）强调了三点。第一，家系内的分离方差不受选择扰动，可以由方差分量预测。第二，这并不意味着整个群体的性状分布是正态的，选择与群体结构都可能显著改变总体分布。第三，若遗传成分是 $L$ 个孟德尔位点的加性效应之和（模型还包括突变与环境噪声），可以证明家系内遗传成分近似正态、方差与祖先性状值无关，误差为 $1/\sqrt{L}$ 量级（原文以 $M$ 记位点数），模拟表明有时误差可小至 $1/L$ 量级；模型也可以推广到包含上位效应的情形。

下面的程序检验第一点，并为第 4.2、4.3 节提供数据。基础群体中 $L$ 个不连锁位点的频率均为 1/2，每个拷贝的效应为 $a = \sqrt{2/L}$，使 $V_0 = 1$；环境方差 $V_E = 1$，群体大小为 20,000，每种情形重复 20 次。

```python
import numpy as np
from scipy.stats import norm

N, KEEP, REPS = 20_000, 0.2, 20               # population size, fraction selected, replicates

def founders(rng, L):                          # G[0], G[1]: the two haplotypes; p = 1/2, linkage equilibrium
    return (rng.random((2, N, L)) < 0.5).astype(np.int8)

def breeding_values(G, a):                     # deviation from the base-population mean
    return a * (G.sum(axis=0) - 1.0).sum(axis=1)

def offspring(rng, G, mothers, fathers):       # unlinked loci: each locus takes either parental copy
    def gamete(par):
        pick = rng.random((par.size, G.shape[2])) < 0.5
        return np.where(pick, G[0, par], G[1, par])
    return np.stack([gamete(mothers), gamete(fathers)])

def mates(rng, pool, n):                       # random mating within the pool, no selfing
    m, f = rng.choice(pool, n), rng.choice(pool, n)
    while (s := m == f).any():
        f[s] = rng.choice(pool, s.sum())
    return m, f

def mendelian_sampling(L, rng, families=4_000):
    a = np.sqrt(2 / L); G = founders(rng, L); A = breeding_values(G, a)
    order = np.argsort(A + rng.normal(0, 1, N))           # rank by phenotype, V_E = 1
    pools = {"top 5%": order[-N // 20:], "middle 10%": order[9 * N // 20:11 * N // 20],
             "random": np.arange(N)}
    out = {}
    for name, pool in pools.items():
        m, f = mates(rng, pool, families)
        out[name] = (breeding_values(offspring(rng, G, m, f), a) - (A[m] + A[f]) / 2).var()
    return out

def selection(L, rng, sel_gens=5, relax_gens=3):
    a = np.sqrt(2 / L); G = founders(rng, L); VA = []
    for t in range(sel_gens + relax_gens):
        A = breeding_values(G, a); VA.append(A.var()); p = G.mean(axis=(0, 1))
        if t < sel_gens:                                   # truncation selection on phenotype
            z = A + rng.normal(0, 1, N); pool = np.argsort(z)[-int(KEEP * N):]
        else:                                              # selection relaxed
            pool = np.arange(N)
        G = offspring(rng, G, *mates(rng, pool, N))
        if t == 0:
            S = z[pool].mean() - z.mean(); R = breeding_values(G, a).mean() - A.mean()
            dp = (G.mean(axis=(0, 1)) - p).mean()
    A = breeding_values(G, a); VA.append(A.var()); p = G.mean(axis=(0, 1))
    return R / S, dp, VA, (2 * p * (1 - p) * a * a).sum()   # last item: genic variance

x = norm.isf(KEEP); i = norm.pdf(x) / KEEP; kappa = i * (i - x)
V = [1.0]                                                  # infinitesimal prediction, V_0 = V_E = 1
for t in range(8):
    V.append(0.5 * V[-1] * (1 - kappa * V[-1] / (V[-1] + 1) * (t < 5)) + 0.5)
print("prediction", np.round(V, 3))
for L in (1, 10, 100, 1000):
    rng = np.random.default_rng(L)
    ms = [mendelian_sampling(L, rng) for _ in range(REPS)]
    sel = [selection(L, rng) for _ in range(REPS)]
    print(f"L = {L}:", "  ".join(f"{k} {np.mean([m[k] for m in ms]):.3f}" for k in ms[0]),
          f"  R/S {np.mean([s[0] for s in sel]):.3f}  dp {np.mean([s[1] for s in sel]):.4f}")
    print("   V_A by generation", np.round(np.mean([s[2] for s in sel], axis=0), 3),
          f" genic variance {np.mean([s[3] for s in sel]):.3f}", flush=True)
```

表 1 中，双亲分别取自表型最高的 5%、中间的 10% 或随机个体，预测值均为 0.5；每个数值基于 8 万个家庭，抽样标准误约 0.0025。

**表 1** 孟德尔抽样方差与双亲表型的关系（预测值 0.5）

| 位点数 $L$ | 双亲来自最高 5% | 双亲来自中间 10% | 双亲随机 |
|---|---|---|---|
| 1 | 0.104 | 0.731 | 0.499 |
| 10 | 0.459 | 0.512 | 0.503 |
| 100 | 0.494 | 0.501 | 0.502 |
| 1000 | 0.498 | 0.505 | 0.498 |

只有一个位点时，最高 5% 的个体大多是"++"纯合子，子代几乎不分离；中间 10% 多为杂合子，分离方差反而偏大。$L = 10$ 时，选自上端的双亲仍使分离方差偏低约 8%；$L = 100$ 时偏差已不到 0.01。效应分散在许多位点上时，极端双亲在每个位点上的基因型偏移都很小，对杂合度的影响可以忽略。

### 4.2 选择改变均值，几乎不改变每个位点

设亲本按表型被选择，$S$ 为被选亲本的平均表型与选择前群体平均之差（选择差，Day 060），$\beta = S/V_P$ 为相对适合度对表型的回归斜率（选择梯度，Day 062）。当每个位点的效应远小于表型标准差时，位点 $l$ 上"+"等位基因的频率变化近似为

$$\Delta p_l \approx p_l q_l a_l \beta.$$

这是因为 $\Delta p_l$ 等于相对适合度与 $n_l/2$ 的协方差，而这一协方差近似为 $\beta \operatorname{Cov}(z, n_l)/2 = \beta p_l q_l a_l$。子代均值的变化，即选择响应 $R$，为

$$R = \sum_{l} 2 a_l \Delta p_l = \beta \sum_l 2 p_l q_l a_l^2 = \frac{V_A}{V_P}\, S = h^2 S.$$

这就是育种者方程（breeder's equation，Day 060）。在无穷小模型中 $a_l$ 与 $1/\sqrt{L}$ 同量级，因此每个位点的 $\Delta p_l$ 也只有 $1/\sqrt{L}$ 量级，而 $R$ 与 $L$ 无关：性状均值的显著变化由大量位点上难以察觉的频率微移累积而成。表 2 是保留表型最高 20% 时第一代的模拟结果。此时选择强度 $i = 1.400$（见第 4.3 节），$S = i\sqrt{V_P}$，预测的 $\Delta p$ 为 $0.350/\sqrt{L}$。

**表 2** 一代截断选择后的响应与等位基因频率变化（预测 $R/S = h^2 = 0.5$）

| 位点数 $L$ | $R/S$ | 每个位点的平均 $\Delta p$ | 预测 $\Delta p$ |
|---|---|---|---|
| 1 | 0.508 | 0.3561 | 0.3500 |
| 10 | 0.501 | 0.1110 | 0.1107 |
| 100 | 0.503 | 0.0352 | 0.0350 |
| 1000 | 0.500 | 0.0111 | 0.0111 |

第一代的 $R/S$ 在所有 $L$ 下都接近 $h^2 = 0.5$，即使只有一个位点。差别出现在以后的世代（第 4.3 节）：位点很少时，频率很快趋于固定，遗传方差随之耗尽。练习 4 表明，$L = 10^4$ 时每个位点 0.0035 的频率变化远小于抽样误差；这正是多基因适应难以在单个位点上检测的原因（Day 066）。

### 4.3 Bulmer 效应

等位基因频率几乎不变，加性遗传方差却会改变，原因是连锁不平衡。被选个体的遗传值总和较高；其中在一个位点上携带较多"+"等位基因的个体，在其他位点上不必携带同样多，于是位点之间产生负的关联（Day 024）。加性遗传方差因此可以写成 $V_A = V_0 + d$，其中 $V_0 = \sum_l 2p_l q_l a_l^2$ 称为**基因方差**（genic variance），即连锁平衡时的方差；$d$ 为所有位点对之间协方差的总和，即连锁不平衡的贡献。选择通过连锁不平衡降低遗传变异的现象由 Bulmer（1971）分析，称为 **Bulmer 效应**（Bulmer effect）。

在无穷小模型下，Bulmer 效应可以逐代计算。对正态分布做截断选择时，被选个体的表型方差缩小为原来的 $1 - \kappa$ 倍，$\kappa = i(i - x)$，其中 $x$ 为以标准差为单位的截断点，$P$ 为保留比例，$\varphi$ 为标准正态密度，$i = \varphi(x)/P$ 为选择强度，即被选个体的平均表型偏离群体均值的标准差数。育种值对表型的回归斜率为 $h^2$，于是被选亲本的育种值方差近似为 $V_A(1 - \kappa h^2)$。子代育种值方差的一半来自双亲平均，一半来自孟德尔抽样，后者不受选择影响：

$$V_A(t+1) = \tfrac{1}{2} V_A(t)\left[1 - \kappa h_t^2\right] + \tfrac{1}{2} V_0, \qquad h_t^2 = \frac{V_A(t)}{V_A(t) + V_E}.$$

用 $d$ 表示即 $d(t+1) = \tfrac{1}{2} d(t) - \tfrac{1}{2}\kappa h_t^2 V_A(t)$：不连锁的位点每代使已有的连锁不平衡减半，选择又产生新的负值。$V_0 = V_E$ 时平衡值为 $\hat V_A = V_0/\sqrt{1 + \kappa}$。保留最高 20% 时 $x = 0.842$，$i = 1.400$，$\kappa = 0.781$；取 $V_0 = V_E = 1$，一代选择后 $V_A$ 降到 0.805，平衡值为 0.749，遗传力相应从 0.5 降到 0.428；五代的累积响应为 4.22 个性状单位，若 $V_A$ 保持为 1 则为 4.95（代码验算）。

表 3 比较了预测与模拟：第 0–4 代进行截断选择，此后随机交配三代。

**表 3** 截断选择及停止选择后加性遗传方差的变化

| 代数 | 无穷小模型预测 | $L = 1000$ | $L = 100$ | $L = 10$ |
|---|---|---|---|---|
| 0（基础群体） | 1.000 | 0.999 | 1.003 | 1.001 |
| 1 | 0.805 | 0.804 | 0.803 | 0.782 |
| 2 | 0.762 | 0.766 | 0.756 | 0.667 |
| 3 | 0.752 | 0.752 | 0.734 | 0.554 |
| 4 | 0.750 | 0.749 | 0.718 | 0.434 |
| 5（停止选择） | 0.749 | 0.749 | 0.698 | 0.311 |
| 6 | 0.875 | 0.870 | 0.806 | 0.334 |
| 7 | 0.937 | 0.929 | 0.855 | 0.347 |
| 8 | 0.969 | 0.960 | 0.885 | 0.352 |
| 第 8 代的基因方差 | 1.000 | 0.990 | 0.912 | 0.358 |

$L = 1000$ 时，模拟与预测几乎重合：五代选择中基因方差只下降了 1%，$V_A$ 的下降几乎全部来自负的连锁不平衡；停止选择后 $d$ 每代约减半，$V_A$ 迅速回升，可见 Bulmer 效应是可逆的。$L = 100$ 时，$V_A$ 在前两代与预测一致，此后等位基因频率的累积变化使基因方差逐渐下降（第 8 代为 0.912），停止选择后 $V_A$ 只能回升到基因方差附近。$L = 10$ 时，基因方差五代内降到 0.36，$V_A$ 的损失主要来自频率变化，停止选择后几乎不回升，无穷小模型已不适用。因此，无穷小模型是短期选择的良好近似，位点越多，适用的世代越长；长期响应与选择极限见 Day 060。

## 5 案例研究：人类身高——从 Galton 到 GWAS

**问题** 身高是复杂性状的经典例子：分布接近正态，亲属之间相似性很强（Visscher et al. 2010）。Galton 以来的问题是：身高是否真是许多微效孟德尔因子之和？这些因子有多少，在基因组中如何分布？

**方法** Galton（1886）只有家系记录与回归分析；Visscher et al.（2010）指出，Galton 观察到的向均值回归相当于由子代对中亲值的回归得到的遗传力估计。一个多世纪之后，Yengo et al.（2022）对约 540 万名不同血统的个体做了全基因组关联研究（genome-wide association study，GWAS；Day 068），检验常见单核苷酸多态性（SNP）与身高的关联。

**结果** 他们找到 12,111 个相互独立、与身高显著关联的 SNP，这些 SNP 几乎解释了全部的常见 SNP 遗传力（Day 059）。它们聚集在 7,209 个互不重叠的基因组片段中，片段平均长约 90 kb，合计约占基因组的 21%。在独立样本中，这些 SNP 可解释欧洲血统人群约 40% 的表型方差，在其他血统人群中只有约 10%–20%；作者强调，这张图谱只对欧洲血统人群达到了饱和。

**意义** 一万多个独立的关联、约五分之一的基因组：这正是 Fisher（1918）与无穷小模型所设想的"大量微效因子"。至于这些位点怎样影响性状，Boyle et al.（2017）提出了**全基因模型**（omnigenic model）：基因调控网络高度互联，在与性状相关的细胞中表达的几乎所有基因都可能影响少数核心基因的功能，大部分遗传力来自核心通路以外的基因。Wray et al.（2018）则认为，以核心基因为中心的全基因模型可能低估了生物学的复杂性，寻找核心基因不应成为实验设计的指导原则。这一争论关心的是位点"怎样"起作用，而不是性状是否由大量微效位点决定；就身高而言，后一问题的答案已相当明确。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 7 章 Phenotypic Variation and the Resemblance Between Relatives](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives) | 加性模型、平均效应与亲属相似性；与第 2、3 节对照，约 50 分钟 |
| 精读 | Fisher（1918）：[阿德莱德大学 Fisher 文献库扫描本](https://digital.library.adelaide.edu.au/dspace/handle/2440/15097) | 经典文献；建议先读 Visscher & Goddard（2019）的导读，再读原文引言，约 25 分钟 |
| 选读 | Visscher & Goddard（2019）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6456325) | Fisher（1918）的百年回顾；第 3 节 |
| 选读 | Barton, Etheridge & Véber（2017）：[开放获取全文](https://doi.org/10.1016/j.tpb.2017.06.001) | 无穷小模型的定义、历史与推广；第 4 节 |
| 选读 | Yengo et al.（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9605867) | 第 5 节的案例研究 |

## 思考与练习

1. **（计算）** 两个纯合亲本在 $L$ 对独立、等效、可加的因子上差别最大。(a) 求 F2 中在全部因子上都与亲本 1 相同的个体比例，以及两端合计的比例；分别求 $L = 1, 3, 5, 10$ 时一个 1000 株的 F2 群体中两端个体的期望数。(b) 设相邻基因型类别的间隔为 $a$，环境偏差服从 $N(0, \sigma_E^2)$，用数值方法求 $L = 1, 2, 3$ 时 F2 分布由多峰变为单峰的临界值 $\sigma_E / a$。(c) 能否由 F2 分布的形状推断位点数？
2. **（计算）** 两个近交系的均值差 $D = 40$，$V_{F_1} = 4$，$V_{F_2} = 24$。(a) 求分离方差与 $n_e$。(b) 若真实的遗传结构是 4 个 $a = 4$ 的位点加 16 个 $a = 0.25$ 的位点，亲本 1 在所有位点上携带"+"等位基因，求 $D$、分离方差与 $n_e$。(c) 若真实结构是 10 个等效位点，亲本 1 在其中 8 个位点上携带"+"、在 2 个位点上携带"−"，且 $D$ 仍为 40，求 $a$ 与 $n_e$。(d) 说明 $n_e$ 为何只是位点数的下限。
3. **（推导）** 在加性模型与随机交配下：(a) 证明子代表型对中亲值的回归斜率为 $h^2$。(b) 取 Galton 的 $h^2 = 2/3$：中亲值高于均值 2 个表型标准差时，子代平均高多少？(c) 证明给定中亲值时子代表型的条件方差为 $V_P(1 - h^4/2)$，计算 $h^2 = 2/3$ 时的数值，并说明向均值回归为什么不会使群体方差逐代缩小。
4. **（计算）** 某性状由 $L = 10^4$ 个不连锁、等效、加性的位点决定，基础群体各位点频率均为 1/2，$V_A = V_E = 1$；保留表型最高的 20%（$i = 1.400$）。(a) 求 $a$、$S$ 与 $\beta$。(b) 求每个位点的 $\Delta p$ 与选择响应 $R$。(c) 用 1000 个二倍体个体估计一个位点的频率，抽样标准误是多少？能否检测单个位点的频率变化？(d) 要使均值升高一个表型标准差，各位点平均需要改变多少频率？
5. **（计算）** 沿用第 4.3 节的设定（$V_0 = V_E = 1$，保留最高 20%）。(a) 由 $x = 0.8416$ 计算 $i$ 与 $\kappa$。(b) 求 $V_A(1)$ 与 $V_A(2)$。(c) 推导 $V_0 = V_E$ 时的平衡值 $\hat V_A = V_0/\sqrt{1 + \kappa}$，并求平衡时的遗传力。(d) 停止选择后，不连锁位点之间的 $d$ 每代减半；至少需要几代，$d$ 才降到停止选择时的 10% 以下？若位点紧密连锁，恢复会更快还是更慢？
6. **（计算）** 某种疾病的群体患病率为 1%，按易患性–阈值模型分析，易患性的遗传力为 $h^2$。(a) 求阈值 $T$ 与患者易患性的平均值（均以易患性的标准差为单位）。(b) $h^2 = 0.5$ 时，双亲都患病的子女患病风险是多少？只有一方患病（另一方随机）呢？提示：给定双亲易患性 $\ell_m$、$\ell_f$，子代易患性服从均值为 $h^2(\ell_m + \ell_f)/2$、方差为 $1 - h^4/2$ 的正态分布，再对患者的易患性分布求积分。(c) $h^2 = 0.8$ 时重复 (b)。(d) 为什么疾病的家族聚集本身不足以证明存在主效基因？

<details><summary>答案要点</summary>

1. (a) 每对因子都是亲本 1 纯合型的概率为 1/4，故比例为 $(1/4)^L$，两端合计 $2(1/4)^L$。1000 株中的期望数：$L = 1$ 为 500，$L = 3$ 约 31，$L = 5$ 约 2，$L = 10$ 约 0.002（代码验算）。(b) 临界值分别约为 0.381、0.412、0.431（代码验算：在细网格上计算混合正态密度的局部极大值个数，再用二分法求峰数降为 1 时的 $\sigma_E/a$）。(c) 不能。一个位点在 $\sigma_E > 0.38a$ 时已呈单峰；样本中缺少亲本的极端型，也可能只是因为样本太小。需要 F3 后代测验、Castle–Wright 估计或基因组定位。
2. (a) $\sigma^2_{\mathrm{seg}} = 24 - 4 = 20$，$n_e = 40^2/(8 \times 20) = 10$。(b) $D = 2(4 \times 4 + 16 \times 0.25) = 40$；$\sigma^2_{\mathrm{seg}} = (4 \times 16 + 16 \times 0.0625)/2 = 32.5$；$n_e = 1600/260 = 6.15$，而真实位点数为 20（代码验算）。(c) $D = 2a(8 - 2) = 12a = 40$，$a = 3.33$；$\sigma^2_{\mathrm{seg}} = 10a^2/2 = 55.6$；$n_e = 3.6$，而真实位点数为 10（代码验算）。(d) 由 Cauchy–Schwarz 不等式 $(\sum_l a_l)^2 \le L \sum_l a_l^2$，效应不等时 $n_e < L$；方向相反的位点减小 $D$ 而不减小分离方差；连锁使若干位点合为一个分离单位。三者都使 $n_e$ 偏小。
3. (a) 记子代表型为 $O$、中亲值为 $\bar P$。每个亲本与子代的协方差为 $V_A/2$，故 $\operatorname{Cov}(O, \bar P) = V_A/2$；随机交配下 $\operatorname{Var}(\bar P) = V_P/2$，斜率为 $(V_A/2)/(V_P/2) = h^2$。(b) $2h^2 = 1.33$ 个标准差。(c) 条件方差为 $V_P - h^4 \operatorname{Var}(\bar P) = V_P(1 - h^4/2)$；$h^2 = 2/3$ 时为 $0.778V_P$，标准差为 $0.882\sqrt{V_P}$（代码验算）。子代的总方差为 $h^4 V_P/2 + V_P(1 - h^4/2) = V_P$：回归缩小的是家庭均值之间的方差，家庭内部的孟德尔分离与环境变异把它补了回来。
4. (a) $a = \sqrt{2/L} = 0.0141$；$\sqrt{V_P} = \sqrt{2}$，$S = i\sqrt{V_P} = 1.980$，$\beta = S/V_P = 0.990$。(b) $\Delta p = a\beta/4 = 0.0035$；$R = 2La\,\Delta p = 0.990 = h^2 S$（代码验算）。(c) 标准误为 $\sqrt{pq/(2n)} = \sqrt{0.25/2000} = 0.0112$，$\Delta p$ 只有它的 0.31 倍，单个位点上无法检测（代码验算）。(d) 需要 $2La\,\overline{\Delta p} = \sqrt{2}$，即 $\overline{\Delta p} = 0.005$（代码验算）。
5. (a) $\varphi(0.8416) = 0.2800$，$i = 0.2800/0.2 = 1.400$，$\kappa = 1.400 \times (1.400 - 0.842) = 0.781$。(b) $h_0^2 = 0.5$，$V_A(1) = \tfrac{1}{2}(1 - 0.781 \times 0.5) + \tfrac{1}{2} = 0.805$；$h_1^2 = 0.805/1.805 = 0.446$，$V_A(2) = \tfrac{1}{2} \times 0.805 \times (1 - 0.781 \times 0.446) + \tfrac{1}{2} = 0.762$（代码验算）。(c) 令 $V_A(t+1) = V_A(t) = \hat V$ 且 $V_E = V_0$，得 $\hat V + \kappa \hat V^2/(\hat V + V_0) = V_0$，整理为 $(1 + \kappa)\hat V^2 = V_0^2$，故 $\hat V = V_0/\sqrt{1+\kappa} = 0.749$，$h^2 = 0.749/1.749 = 0.428$（代码验算）。(d) $(1/2)^n < 0.1$ 需要 $n \ge 4$（$1/16 = 0.0625$，而三代后仍为 0.125）。紧密连锁时，位点对之间的连锁不平衡每代只按 $1 - r$ 的比例衰减（Day 024），$r$ 为重组率，恢复更慢。
6. (a) $T = 2.326$，患者的平均易患性为 $\varphi(T)/0.01 = 2.665$（代码验算）。(b) 双亲都患病：14.6%，约为群体患病率的 15 倍；只有一方患病：4.4%（代码验算，数值积分，并经蒙特卡罗模拟核对）。(c) 40.8% 与 8.7%（代码验算）。(d) 多基因的易患性在中等遗传力下就能产生很强的家族聚集，并使发病风险随患病亲属数增加而升高；要判断是否存在主效基因，需要分离分析、连锁或关联研究等直接证据。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 数量性状 | quantitative trait | 表型值在群体中连续分布或可取许多个值的性状，通常受许多位点与环境共同影响 |
| 多基因遗传 | polygenic inheritance | 一个性状受许多位点共同影响、每个位点效应通常较小的遗传方式 |
| 中亲值 | mid-parent value | 父母表型值的平均 |
| 向均值回归 | regression toward the mean | 子代偏离群体平均的幅度平均小于中亲值偏离幅度的现象；Galton 称之为向平庸回归 |
| 纯系 | pure line | 一株自花授粉植物经连续自交得到、遗传上近乎同质的后代；其内部的表型变异不遗传 |
| 分离方差 | segregation variance | 杂交后代中因各位点重新分离而产生的遗传方差，可由 F2 与 F1 的表型方差之差估计 |
| Castle–Wright 估计量 | Castle–Wright estimator | 由两个系的均值差与分离方差估计有效因子数的方法；效应不等、方向相反或位点连锁时偏低，只给出位点数的下限 |
| 易患性–阈值模型 | liability-threshold model | 假设离散性状（如发病）背后有一个连续分布、不可直接观察的易患性，易患性超过阈值者表现该性状的模型 |
| 无穷小模型 | infinitesimal model | 家庭内子代遗传值服从以双亲平均为中心、方差与双亲性状值无关的正态分布的模型；可作为大量微效加性位点的极限导出 |
| 孟德尔抽样方差 | Mendelian sampling variance | 子代育种值偏离双亲育种值平均值的方差；无近交时为基础群体加性遗传方差的一半，不受选择影响 |
| 基因方差 | genic variance | 位点处于连锁平衡时的加性遗传方差，即各位点方差贡献之和 |
| Bulmer 效应 | Bulmer effect | 定向选择在位点之间产生负的连锁不平衡，使加性遗传方差低于基因方差的现象；停止选择后随重组消退 |
| 全基因模型 | omnigenic model | Boyle 等提出的假说：在相关细胞中表达的几乎所有基因都可通过调控网络影响少数核心基因，从而对复杂性状有微小贡献 |

## 参考文献

- Barton, N. H., Etheridge, A. M., & Véber, A. (2017). The infinitesimal model: Definition, derivation, and implications. *Theoretical Population Biology, 118*, 50–73. https://doi.org/10.1016/j.tpb.2017.06.001 ［[开放获取全文](https://doi.org/10.1016/j.tpb.2017.06.001)］
- Boyle, E. A., Li, Y. I., & Pritchard, J. K. (2017). An expanded view of complex traits: From polygenic to omnigenic. *Cell, 169*(7), 1177–1186. https://doi.org/10.1016/j.cell.2017.05.038 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5536862)］
- Bulmer, M. G. (1971). The effect of selection on genetic variability. *The American Naturalist, 105*(943), 201–211. https://doi.org/10.1086/282718
- Charlesworth, B., & Edwards, A. W. F. (2018). A century of variance. *Significance, 15*(4), 20–25. https://doi.org/10.1111/j.1740-9713.2018.01170.x
- East, E. M. (1913). Inheritance of flower size in crosses between species of *Nicotiana*. *Botanical Gazette, 55*(3), 177–188. https://doi.org/10.1086/331017
- Falconer, D. S. (1965). The inheritance of liability to certain diseases, estimated from the incidence among relatives. *Annals of Human Genetics, 29*(1), 51–76. https://doi.org/10.1111/j.1469-1809.1965.tb00500.x
- Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. *Transactions of the Royal Society of Edinburgh, 52*, 399–433. https://doi.org/10.1017/S0080456800012163 ［[阿德莱德大学扫描本](https://digital.library.adelaide.edu.au/dspace/handle/2440/15097)］
- Galton, F. (1886). Regression towards mediocrity in hereditary stature. *The Journal of the Anthropological Institute of Great Britain and Ireland, 15*, 246–263. https://doi.org/10.2307/2841583
- Johannsen, W. (1911). The genotype conception of heredity. *The American Naturalist, 45*(531), 129–159. https://doi.org/10.1086/279202
- Lande, R. (1981). The minimum number of genes contributing to quantitative variation between and within populations. *Genetics, 99*(3–4), 541–553.（DOI 未核实）［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1214520)］
- Visscher, P. M., & Goddard, M. E. (2019). From R.A. Fisher's 1918 paper to GWAS a century later. *Genetics, 211*(4), 1125–1130. https://doi.org/10.1534/genetics.118.301594 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6456325)］
- Visscher, P. M., McEvoy, B., & Yang, J. (2010). From Galton to GWAS: Quantitative genetics of human height. *Genetics Research, 92*(5–6), 371–379. https://doi.org/10.1017/S0016672310000571
- Wray, N. R., Wijmenga, C., Sullivan, P. F., Yang, J., & Visscher, P. M. (2018). Common disease is more complex than implied by the core gene omnigenic model. *Cell, 173*(7), 1573–1580. https://doi.org/10.1016/j.cell.2018.05.051
- Yengo, L., Vedantam, S., Marouli, E., Sidorenko, J., Bartell, E., Sakaue, S., Graff, M., Eliasen, A. U., Jiang, Y., Raghavan, S., Miao, J., Arias, J. D., Graham, S. E., Mukamel, R. E., Spracklen, C. N., Yin, X., Chen, S.-H., Ferreira, T., Highland, H. H., … Hirschhorn, J. N. (2022). A saturated map of common genetic variants associated with human height. *Nature, 610*(7933), 704–712. https://doi.org/10.1038/s41586-022-05275-y ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9605867)］

**网络资源**（访问日期 2026-12-29）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 7 Phenotypic variation and the resemblance between relatives. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives

---

**上一讲** [Day 056 · 第 8 周复盘：中性理论、近中性理论与连锁选择](../week08/day056-week08-review.md) ｜ **下一讲** [Day 058 · 方差分解与遗传力](day058-variance-components-heritability.md)
