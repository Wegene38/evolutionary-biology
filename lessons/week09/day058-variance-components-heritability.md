# Day 058 · 方差分解与遗传力

> **部分** 第三部分 表型进化与适应 ｜ **周次** 第 9 周 数量遗传学 ｜ **发布日期** 2026-12-30 ｜ **建议用时** 约 150 分钟（讲义 40′ · 主读／主看 75′ · 练习 35′）
> **主读** Coop 讲义第 7 章 *Phenotypic Variation and the Resemblance Between Relatives*；Hill, Goddard & Visscher（2008）*Data and theory point to mainly additive genetic variance for complex traits*
> **关键词** variance components · genotypic value · average effect · breeding value · dominance deviation · additive genetic variance · dominance variance · epistatic variance · broad-sense heritability · narrow-sense heritability · evolvability

## 学习目标

完成本讲后，应能够：

1. 在单位点模型中推导平均效应、育种值与显性偏差，证明随机交配群体中 $V_G = V_A + V_D$；
2. 说明加性、显性与上位方差是统计意义上的分解，解释为什么显性或上位的基因作用在群体中仍主要表现为加性方差；
3. 区分广义遗传力与狭义遗传力，推导 $h^2$ 作为育种值对表型的回归系数的含义；
4. 辨析关于遗传力的常见误解，包括群体与环境特异性、组内与组间差异以及个体层面的解读；
5. 用均值标准化的加性方差比较不同性状的进化潜力，并解释生活史性状遗传力偏低的原因。

---

## 1 遗传值的分解

### 1.1 基因型值与群体均值

Day 057 把表型写成 $P = G + E$。$G$ 为**基因型值**（genotypic value），即具有该基因型的个体在群体所处环境范围内的平均表型；$E$ 为环境偏差，均值为零。本节先假定 $G$ 与 $E$ 相互独立，第 1.4 节再放宽这一假定。

考虑一个位点上的两个等位基因 $A_1$ 与 $A_2$，频率分别为 $p$ 与 $q = 1 - p$，群体随机交配并处于 Hardy–Weinberg 平衡（Day 022）。以两种纯合子的中点为原点，三种基因型的基因型值记为

$$A_1A_1:\ +a, \qquad A_1A_2:\ d, \qquad A_2A_2:\ -a,$$

其中 $d = 0$ 表示没有显性，$d = a$ 表示 $A_1$ 完全显性，$d > a$ 表示超显性（Day 026）。三种基因型的频率为 $p^2$、$2pq$、$q^2$，群体均值为

$$M = p^2 a + 2pq\,d - q^2 a = a(p - q) + 2pq\,d .$$

第一项来自纯合子，第二项来自杂合子；均值同时取决于等位基因频率与显性程度。

### 1.2 平均效应、育种值与显性偏差

亲本传给子代的是等位基因，不是基因型，因此需要衡量单个等位基因的效应。设想在群体中随机取一个 $A_2$，把它换成 $A_1$。这个 $A_2$ 所在个体的另一个等位基因以概率 $p$ 是 $A_1$，此时基因型由 $A_1A_2$ 变为 $A_1A_1$，基因型值增加 $a - d$；以概率 $q$ 是 $A_2$，基因型由 $A_2A_2$ 变为 $A_1A_2$，增加 $d + a$。期望增量

$$\alpha = p(a - d) + q(d + a) = a + d(q - p)$$

称为等位基因替换的**平均效应**（average effect）。它恰好等于基因型值对 $A_1$ 拷贝数 $n \in \{0, 1, 2\}$ 按基因型频率加权的最小二乘回归斜率，即 Day 057 中的 $\alpha_l$（Fisher 1918；Coop 第 7 章）。

回归的拟合值 $A = \alpha(n - 2p)$ 称为**育种值**（breeding value），三种基因型分别为 $2q\alpha$、$(q - p)\alpha$ 与 $-2p\alpha$。由于子代育种值的期望等于双亲育种值的平均（Day 057），一个个体与随机配偶所生子代的平均表型偏离群体均值的期望，等于该个体育种值的一半；育种值因此原则上可以由子代的表现来估计。回归的残差

$$D = G - M - A$$

称为**显性偏差**（dominance deviation），三种基因型分别为 $-2q^2 d$、$2pq\,d$ 与 $-2p^2 d$。它是两个等位基因同处一个位点时产生的、不能由各自的平均效应相加得到的部分，只有 $d \ne 0$ 时才存在。

最小二乘回归保证 $A$ 与 $D$ 的均值为零且互不相关，于是

$$V_G = V_A + V_D, \qquad V_A = 2pq\,\alpha^2, \qquad V_D = (2pq\,d)^2,$$

$V_A$ 称为**加性遗传方差**（additive genetic variance），即育种值的方差；$V_D$ 称为**显性方差**（dominance variance）。有两点值得注意。第一，$\alpha$ 依赖于等位基因频率，因此即使 $a$ 与 $d$ 固定不变，$V_A$ 与 $V_D$ 的相对大小也随频率而变。"加性"描述的是群体中的统计关系，而不是位点本身的生理性质。第二，显性的基因作用并不只贡献显性方差：$d$ 也进入 $\alpha$，从而进入 $V_A$。下面的程序计算表 1、表 2 以及第 1.3 节的加权平均。

```python
import numpy as np
from scipy.integrate import quad

def single_locus(p, a, d):            # genotypic values a, d, -a for A1A1, A1A2, A2A2; p = freq(A1)
    q = 1 - p
    alpha = a + d * (q - p)            # average effect of substituting A2 by A1
    VA, VD = 2 * p * q * alpha**2, (2 * p * q * d)**2
    return VA, VD

print("Table 1: V_A / V_G at one locus, a = 1")
for d in (0, 0.5, 1, 2):
    print(f"d = {d:3}:", "  ".join(f"{VA / (VA + VD):.3f}" for VA, VD in
          (single_locus(p, 1, d) for p in (0.1, 0.25, 0.5, 0.75, 0.9))))

print("Table 2: G = z1*z2, z = (copies of the + allele) - 1, both loci at frequency p")
for p in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
    q, m = 1 - p, 2 * p - 1            # m = E[z]; Var(z) = 2pq
    VA, VI = 2 * m**2 * 2 * p * q, (2 * p * q)**2
    print(f"p = {p:4}: V_A/V_G = {VA / (VA + VI):.3f}   V_I/V_G = {VI / (VA + VI):.3f}")

print("Complete dominance (d = a = 1), loci weighted by neutral frequency spectra")
for name, w in (("derived allele recessive, 1/q", lambda p: 1 / (1 - p)),
                ("derived allele dominant,  1/p", lambda p: 1 / p),
                ("no polarity,         1/(pq)", lambda p: 1 / (p * (1 - p)))):
    VA = quad(lambda p: single_locus(p, 1, 1)[0] * w(p), 0, 1)[0]
    VG = quad(lambda p: sum(single_locus(p, 1, 1)) * w(p), 0, 1)[0]
    print(f"{name}: E[V_A]/E[V_G] = {VA / VG:.3f}")
```

**表 1** 单位点上加性方差占遗传方差的比例 $V_A/V_G$（$a = 1$；$p$ 为 $A_1$ 的频率；代码验算）

| $d$ | $p = 0.1$ | $p = 0.25$ | $p = 0.5$ | $p = 0.75$ | $p = 0.9$ |
|---|---|---|---|---|---|
| 0（无显性） | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 0.5（部分显性） | 0.978 | 0.943 | 0.889 | 0.857 | 0.889 |
| 1（完全显性） | 0.947 | 0.857 | 0.667 | 0.400 | 0.182 |
| 2（超显性） | 0.904 | 0.727 | 0.333 | 0.000 | 0.333 |

完全显性时 $\alpha = 2aq$，$V_D/V_A = p/(2q)$（练习 3）。隐性等位基因 $A_2$ 常见时，遗传方差几乎全是加性的（Hill et al. 2008）；隐性等位基因稀有时，显性方差占主导。由突变–选择平衡维持在低频的隐性有害等位基因（Day 034、Day 040）属于后一种情形。超显性时，$\alpha$ 在 $p = (a + d)/(2d)$ 处为零（表中 $d = 2$、$p = 0.75$），位点仍有遗传方差，却没有加性方差。若这一性状就是适合度，该频率正是杂合子优势下的稳定平衡点（Day 026）：两种等位基因的边际适合度相等，选择不再改变频率，亲子之间在适合度上也没有遗传相似性。

### 1.3 多位点与上位方差

多个位点时，基因型值还可能含有位点之间的交互项。Fisher（1918）已经在加性效应与显性偏差之外讨论了位点间的交互，称之为 epistacy。Cockerham（1954）在随机交配与连锁平衡的条件下，把上位部分进一步分解为互不相关的加性 × 加性、加性 × 显性、显性 × 显性等成分，并给出它们在亲属协方差中的系数（Day 059）：

$$V_G = V_A + V_D + V_I, \qquad V_I = V_{AA} + V_{AD} + V_{DD} + \cdots .$$

$V_I$ 称为**上位方差**（epistatic variance），是 Day 020 所说统计上位性的方差。

与显性一样，上位的基因作用不等于上位方差。考虑两个位点、纯粹相乘的作用方式：令 $z_1, z_2 \in \{-1, 0, 1\}$ 分别为两个位点上"+"等位基因的拷贝数减 1，基因型值 $G = z_1 z_2$。频率为 1/2 时，任何一个位点单独都没有平均效应，遗传方差全是上位的；频率偏离 1/2 之后，大部分遗传方差却变成了加性的（表 2；推导见练习 4）。

**表 2** 纯相乘上位作用 $G = z_1 z_2$ 下的方差组成（两位点处于连锁平衡、频率均为 $p$；代码验算）

| $p$ | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|---|
| $V_A/V_G$ | 0.000 | 0.143 | 0.432 | 0.692 | 0.877 | 0.945 |
| $V_I/V_G$ | 1.000 | 0.857 | 0.568 | 0.308 | 0.123 | 0.055 |

原因在于：当另一位点上多数个体携带"+"等位基因时，一个位点的效应在群体中平均下来有确定的方向，这部分平均效应就进入了 $V_A$。Hill et al.（2008）据此指出，在中性突变所产生的 U 形频率分布下，多数位点处于极端频率，因此无论显性与上位的程度如何，都应预期较高比例的加性方差；他们汇总的经验数据也表明，加性方差通常占总遗传方差的一半以上，常接近全部。以完全显性为例，按中性频率谱对位点加权平均（代码验算），若衍生等位基因都是隐性的，加性方差的期望比例为 0.667；若都是显性的，为 0.857；不区分祖先与衍生状态、按 U 形分布加权时为 0.800。

因此，"遗传方差主要是加性的"并不说明基因之间没有相互作用（Hill et al. 2008）。功能上位性（Day 020）可以普遍存在，而它在群体中留下的方差大多被平均效应吸收了。

### 1.4 环境方差与基因型–环境关系

放宽 $G$ 与 $E$ 相互独立的假定后，表型方差一般写成

$$V_P = V_G + V_E + 2\,\mathrm{Cov}(G, E) + V_{G \times E} .$$

$V_E$ 为**环境方差**（environmental variance），包括发育中的随机扰动与测量误差。**基因型–环境协方差**（genotype–environment covariance）出现在不同基因型的个体系统地处于不同环境时，例如亲代同时向子代提供基因与环境。$V_{G \times E}$ 来自反应规范不平行（Day 020）。这两项既不属于纯粹的遗传，也不属于纯粹的环境；存在交互时，"遗传"与"环境"两部分的大小取决于所取样的基因型与环境组合（Lewontin 1974）。把个体随机分配到环境中（如共同园实验，Day 011）可以消除协方差项，交互项则只能在特定的环境范围内描述。

## 2 遗传力

### 2.1 广义与狭义遗传力

作为可估计的无量纲群体参数，遗传力（heritability）的概念由 Wright 与 Fisher 在约一个世纪前提出（Visscher et al. 2008）。它有两种定义：

$$H^2 = \frac{V_G}{V_P}, \qquad h^2 = \frac{V_A}{V_P} .$$

**广义遗传力**（broad-sense heritability）$H^2$ 衡量表型差异在多大程度上来自基因型差异；**狭义遗传力**（narrow-sense heritability）$h^2$ 衡量表型差异中可由育种值解释的部分，满足 $0 \le h^2 \le H^2 \le 1$。

两者回答不同的问题。$H^2$ 回答"若所有个体处于同样的环境范围，表型差异还剩多少"，在克隆或近交系中可以由系间方差直接估计。$h^2$ 回答"亲本的表型差异有多少会传给子代"：亲本传递的是等位基因，显性偏差与上位组合在减数分裂中被分离与重组打散，不能稳定传递。Day 057 推导过子代对中亲值的回归斜率等于 $h^2$；育种者方程 $R = h^2 S$（Day 011、Day 060）中出现的也是 $h^2$。下文所说的遗传力，若无特别说明，均指 $h^2$。

### 2.2 $h^2$ 的回归含义

把表型写成 $P = A + R$，其中 $R = D + I + E$，并设第 1.4 节的协方差与交互项为零，于是 $R$ 与 $A$ 不相关，

$$b_{AP} = \frac{\mathrm{Cov}(A, P)}{V_P} = \frac{V_A}{V_P} = h^2, \qquad r_{AP} = \frac{V_A}{\sqrt{V_A V_P}} = h .$$

第一式说明，仅凭个体自身的表型预测其育种值时，最佳线性预测为 $\hat{A} = h^2 (P - \mu)$，其中 $\mu$ 为群体均值：表型偏离均值越远，预测的育种值越大，但要按 $h^2$ 打折。被选亲本的平均育种值因此只有其表型优势的 $h^2$ 倍，这正是选择响应小于选择差的原因（Day 060）。第二式说明 $h$ 是表型作为育种值指标的准确度。两式都只要求 $A$ 与其余成分不相关，并不要求正态分布。

### 2.3 遗传力是一个比值

$h^2$ 的分子与分母都可以改变。Visscher et al.（2008）强调，同一性状的遗传力并非常数：测量方法的改变、环境变化、迁移、选择与近交都能改变它；它是特定群体在特定环境中的参数，理论上不能从一个群体直接外推到另一个群体。环境越均一，$V_E$ 越小，$h^2$ 反而越高；持续的选择消耗 $V_A$（Day 057 的 Bulmer 效应），使 $h^2$ 下降；测量误差计入 $V_E$，同样会压低 $h^2$。

## 3 对遗传力的常见误解

### 3.1 遗传力不描述个体

"某性状的遗传力为 0.8"不表示某个人的这一性状有 80% 由基因决定。$h^2$ 是群体内方差的比例，对单个个体没有意义：任何个体的表型都由基因与环境在发育中共同产生，不能分成两份。存在基因型 × 环境互作时，连群体层面的分解也只在所取样的环境范围内成立（Lewontin 1974）。

### 3.2 遗传力不等于"由基因决定的程度"

遗传力衡量的是变异，而不是性状的发育基础。若群体中所有个体在某个位点上都相同，该位点对发育再重要，也不贡献任何方差；一个由基因程序控制、但在群体中没有遗传变异的性状，遗传力为零。反之，高遗传力也不意味着性状不可改变。Day 020 的苯丙酮尿症就是一例：在普通饮食下，患病与否几乎完全取决于基因型，但出生后立即开始的饮食治疗改变了结果。遗传力描述的是现有环境范围内的变异，不能预测新环境中的表型。

### 3.3 组内遗传力与组间差异

Lewontin（1970）用一个思想实验说明，遗传力只能针对特定群体来理解。把同一批遗传上多样的种子随机分成两份，分别种在营养充足与营养不足的条件下。每份内部的环境是一致的，株高的差异主要来自基因；两份之间的平均差异却完全来自环境。因此，即使两个群体内部的遗传力都很高，也不能据此推断它们之间的平均差异是遗传的；组间差异的原因必须用针对组间的实验或数据来检验（练习 5）。

### 3.4 低遗传力不等于缺乏遗传变异

$h^2$ 低，可能因为 $V_A$ 小，也可能因为 $V_P$ 中的其他成分大。Hill et al.（2008）指出，低遗传力并不必然意味着遗传方差低：与适合度相关的性状仍有加性方差，按均值标准化的可进化性甚至高于形态性状。第 4 节介绍这种标准化，第 5 节给出证据。

## 4 可进化性：换一把尺子

$h^2$ 用表型方差为加性方差标准化，回答的是"表型能在多大程度上预测育种值"。比较不同性状的进化潜力时，Houle（1992）主张改用性状均值标准化：

$$CV_A = \frac{100\sqrt{V_A}}{\mu}, \qquad I_A = \frac{V_A}{\mu^2},$$

$CV_A$ 称为**加性遗传变异系数**（coefficient of additive genetic variation），以百分数表示；$I_A$ 为均值标准化的加性方差，也称**可进化性**（evolvability）。

$I_A$ 有直接的进化含义。Day 057 第 4.2 节得到 $R = V_A\,\beta = h^2 S$，其中 $\beta$ 为选择梯度（Day 062）。两边除以 $\mu$：

$$\frac{R}{\mu} = \frac{V_A}{\mu^2}\,(\beta\mu) = I_A\,\beta_\mu ,$$

$\beta_\mu = \beta\mu$ 为均值标准化的选择梯度。若所选的"性状"就是相对适合度本身，则 $\mu = 1$、$\beta = 1$，故 $\beta_\mu = 1$ 代表与直接作用于适合度同样强的选择。$I_A$ 因此可以理解为单位强度选择下每代均值的期望比例变化（Houle 1992；Hansen et al. 2011）。均值标准化要求性状有自然零点，如长度、质量与产卵数；对以摄氏度表示的温度或日期之类没有自然零点的量并不适用。对数尺度上的方差本身已近似等于原尺度上均值标准化的方差。

两种标准化可以给出相反的排序（练习 6）。形态性状的 $h^2$ 通常较高（Mousseau & Roff 1987），相对于均值的加性变异却较小；生活史性状 $h^2$ 较低，$CV_A$ 却往往更高（Houle 1992）。Hansen et al.（2011）的汇总分析发现，$h^2$ 与均值标准化的可进化性几乎不相关，并认为原因在于加性方差与表型方差的其他成分正相关：加性方差大的性状，其他方差往往也大。

## 5 案例研究：生活史性状的遗传力为什么低？

**问题** 一个经典的预期是：选择会耗尽与适合度密切相关的性状的加性方差，使其遗传力较低。Mousseau & Roff（1987）汇总了野生、远交动物群体中的 1120 个狭义遗传力估计值，发现结果符合 Fisher 与 Falconer 的这一经典预期：生活史性状的遗传力一般低于形态性状。但他们同时指出，一些受到选择的性状在自然群体中仍保持较高的遗传力。问题在于：低遗传力究竟反映加性方差被耗尽，还是另有原因？

**方法** Price & Schluter（1991）从理论上提出另一种解释：生活史性状（如繁殖力）建立在一个或多个基础的度量性状之上，会累积这些基础性状的全部环境变异，再加上自身特有的环境来源，因此残差方差格外大。Houle（1992）则做了实证检验，重新分析了大量已发表的数量遗传学研究，不再以表型方差、而以性状均值为加性方差与残差方差标准化，比较不同类别性状的变异系数。

**结果** 按变异系数衡量，与适合度密切相关的性状，其加性遗传变异与非遗传变异都高于受弱选择的性状（Houle 1992）。生活史性状遗传力低，不是因为 $V_A$ 小，而是因为残差方差更大。Houle 提出了两种可能的原因：这些性状受大量遗传与环境事件影响，或者缺乏压低表型方差的稳定化选择。据此，Houle 认为，狭义遗传力几乎总是比较不同性状可进化性与变异性的不恰当指标。Hansen et al.（2011）的汇总分析也发现遗传力与可进化性几乎不相关。

**意义** 第一，同一组方差组分，换一种标准化就可能得出相反的结论；"哪个性状更能进化"既取决于所问的问题，也取决于所用的尺度。第二，适合度相关性状仍保有大量加性方差，说明选择并没有耗尽它们的遗传变异；变异如何得到维持，涉及突变–选择平衡与波动选择等机制（Day 027、Day 034）。第三，遗传力是有用的预测量，它决定一代选择中表型差异有多少传给子代；但它不是衡量遗传变异多少的指标，更不是衡量"基因决定程度"的指标。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 7 章 Phenotypic Variation and the Resemblance Between Relatives](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives) | 与 Day 057 同一章；重读加性遗传方差与遗传力的部分，与第 1、2 节对照，约 40 分钟 |
| 精读 | Hill, Goddard & Visscher（2008）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2265475) | 基因作用的非加性与方差的加性；第 1.3 节，约 35 分钟 |
| 选读 | Houle（1992）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204793) | 均值标准化与可进化性；第 4、5 节 |
| 选读 | Hansen, Pélabon & Houle（2011）：[作者主页全文](https://www.bio.fsu.edu/dhoule/Publications/Hansen@@11h2ev.pdf) | 遗传力与可进化性的比较；第 4 节 |
| 选读 | Price & Schluter（1991）：[作者主页全文](https://www.zoology.ubc.ca/~schluter/reprints/price%20&%20schluter%201991%20evolution%20-%20low%20heritability%20of%20life%20history%20traits.pdf) | 生活史性状遗传力低的残差方差解释；第 5 节 |
| 选读 | Lewontin（1974）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1762622) | 复习 Day 020；第 1.4 节与第 3 节 |

## 思考与练习

1. **（计算）** 一个位点上 $a = 1$、$d = 0.5$，$A_1$ 的频率 $p = 0.3$，群体处于 Hardy–Weinberg 平衡。(a) 求群体均值 $M$ 与平均效应 $\alpha$。(b) 求三种基因型的育种值与显性偏差，并验证 $G - M = A + D$。(c) 求 $V_A$、$V_D$、$V_G$ 与 $V_A/V_G$。
2. **（推导）** (a) 设 $P = A + R$，且 $R$ 与 $A$ 不相关。证明育种值对表型的回归斜率为 $h^2$，二者的相关系数为 $h$。(b) 某性状 $h^2 = 0.4$，一个个体的表型比群体均值高 10 个单位。求其育种值的最佳线性预测，以及它与随机个体交配所生子代的期望偏差。(c) 为什么 (b) 只需要 $h^2$，而不必知道 $V_D$、$V_I$ 与 $V_E$ 各自的大小？
3. **（推导）** (a) 完全显性（$d = a$）时，证明 $\alpha = 2aq$、$V_A = 8pq^3a^2$、$V_D = 4p^2q^2a^2$，并求 $V_D = V_A$ 时的 $p$。(b) 隐性等位基因的频率 $q = 0.1$ 与 $q = 0.9$ 时，$V_A/V_G$ 各为多少？(c) 超显性（$d > a > 0$）时，证明 $\alpha = 0$ 当且仅当 $p = (a + d)/(2d)$，并说明这一频率对适合度性状的意义。
4. **（推导）** 对表 2 的模型 $G = z_1 z_2$，设两位点处于连锁平衡、频率均为 $p$，记 $m = E[z] = 2p - 1$，$\mathrm{Var}(z) = 2pq$。(a) 证明 $E[G \mid z_1] = m z_1$，从而每个位点的主效应没有显性偏差。(b) 证明 $V_A = 4pq\,m^2$、$V_I = 4p^2q^2$，进而 $V_A/V_G = m^2/(pq + m^2)$。(c) 用这一结果解释 Hill et al.（2008）的论点。
5. **（计算）** 两个群体的遗传组成完全相同，群体内 $V_A = 8$、$V_E = 2$、$V_D = V_I = 0$。由于环境不同，群体 2 的均值比群体 1 低 5 个单位。(a) 求群体内的 $h^2$。(b) 把两个等大的群体合并，求合并后的 $V_P$、组间差异所占比例以及按合并数据计算的 $V_A/V_P$。(c) 两群体均值之差中有多大比例是遗传的？这说明什么？
6. **（计算）** 某鸟类群体中，跗跖长均值 20 mm，$V_A = 0.16$ mm²，$V_P = 0.32$ mm²；窝卵数均值 4 枚，$V_A = 0.64$，$V_P = 6.4$。(a) 分别求两个性状的 $h^2$、$CV_A$ 与 $I_A$。(b) 若对两个性状施加相同强度 $i$ 的截断选择（以表型标准差衡量），哪个性状以表型标准差为单位的响应更大？(c) 若均值标准化的选择梯度 $\beta_\mu = 1$，两个性状的均值每代各变化百分之几？为什么 (b) 与 (c) 的结论相反？

<details><summary>答案要点</summary>

1. (a) $M = a(p - q) + 2pq\,d = -0.4 + 0.21 = -0.19$；$\alpha = a + d(q - p) = 1 + 0.5 \times 0.4 = 1.2$。(b) 育种值：$A_1A_1$ 为 $2q\alpha = 1.68$，$A_1A_2$ 为 $(q - p)\alpha = 0.48$，$A_2A_2$ 为 $-2p\alpha = -0.72$；显性偏差依次为 $-0.49$、$0.21$、$-0.09$。$G - M$ 依次为 $1.19$、$0.69$、$-0.81$，恰为两者之和。(c) $V_A = 2pq\,\alpha^2 = 0.6048$，$V_D = (2pq\,d)^2 = 0.0441$，$V_G = 0.6489$，$V_A/V_G \approx 0.932$（代码验算）。
2. (a) $\mathrm{Cov}(A, P) = \mathrm{Cov}(A, A) + \mathrm{Cov}(A, R) = V_A$，故斜率为 $V_A/V_P = h^2$；相关系数为 $V_A/\sqrt{V_A V_P} = \sqrt{V_A/V_P} = h$。(b) $\hat{A} = 0.4 \times 10 = 4$；随机配偶的期望育种值为 0，子代的期望偏差为 $\hat{A}/2 = 2$ 个单位（代码验算）。(c) 回归斜率只取决于 $\mathrm{Cov}(A, P) = V_A$ 与总方差 $V_P$；只要其余成分与 $A$ 不相关，$V_P - V_A$ 如何在 $V_D$、$V_I$ 与 $V_E$ 之间分配都不影响预测。
3. (a) $d = a$ 时 $\alpha = a[1 + (q - p)] = 2aq$，于是 $V_A = 2pq(2aq)^2 = 8pq^3a^2$，$V_D = (2pqa)^2 = 4p^2q^2a^2$，$V_D/V_A = p/(2q)$；两者相等时 $p = 2q$，即 $p = 2/3$。(b) $V_A/V_G = 2q/(1 + q)$：$q = 0.1$ 时约为 0.182，$q = 0.9$ 时约为 0.947（代码验算；对应表 1 中 $p = 0.9$ 与 $p = 0.1$ 两列）。(c) 由 $\alpha = a + d(1 - 2p) = 0$ 解得 $p = (a + d)/(2d)$；因 $d > a > 0$，该值位于 1/2 与 1 之间。在这一频率上等位基因替换的平均效应为零，两种等位基因的边际适合度相等，正是杂合子优势的稳定平衡点（Day 026）；此时适合度没有加性方差，选择不再改变频率，但 $V_D > 0$。例如 $a = 1$、$d = 2$ 时 $p = 0.75$，$V_D = 0.5625$（代码验算）。
4. (a) 连锁平衡下 $z_1$ 与 $z_2$ 独立，$E[G \mid z_1] = z_1 E[z_2] = m z_1$。主效应 $m(z_1 - m)$ 是 $z_1$、从而是拷贝数 $n_1 = z_1 + 1$ 的线性函数，回归没有残差，显性偏差为零。(b) 一个位点主效应的方差为 $m^2\,\mathrm{Var}(z_1) = 2pq\,m^2$，两个位点合计 $V_A = 4pq\,m^2$。$V_G = E[z_1^2]\,E[z_2^2] - m^4 = (2pq + m^2)^2 - m^4 = 4p^2q^2 + 4pq\,m^2$，故 $V_I = V_G - V_A = 4p^2q^2$，$V_A/V_G = m^2/(pq + m^2)$；$p = 0.5$ 时为 0，$p = 0.9$ 时为 $0.64/0.73 \approx 0.877$（代码验算）。(c) 这一模型中的基因作用完全是交互的，但只要频率偏离 1/2，交互效应的平均就成为平均效应的一部分；在 U 形频率分布下多数位点处于极端频率，因此即使上位作用普遍，方差也以加性为主（Hill et al. 2008）。
5. (a) $h^2 = 8/(8 + 2) = 0.8$。(b) 两个等大群体的均值相差 $\Delta = 5$ 时，组间成分为 $(\Delta/2)^2 = 6.25$，合并后 $V_P = 10 + 6.25 = 16.25$，组间差异约占 38.5%；合并后 $V_A$ 仍为 8，$V_A/V_P \approx 0.492$（代码验算）。(c) 0。两个群体的遗传组成完全相同，组间差异完全来自环境；群体内 $h^2 = 0.8$ 对组间差异的原因不提供任何信息（Lewontin 1970）。同一批个体按群体内与按合并数据得到不同的"遗传力"，也说明它是针对特定群体定义的参数。
6. (a) 跗跖长：$h^2 = 0.5$，$CV_A = 100 \times 0.4/20 = 2\%$，$I_A = 0.16/400 = 0.04\%$；窝卵数：$h^2 = 0.1$，$CV_A = 100 \times 0.8/4 = 20\%$，$I_A = 0.64/16 = 4\%$（代码验算）。(b) 以表型标准差为单位，响应为 $R/\sigma_P = i\,h^2$（$i$ 为选择强度，Day 057），跗跖长为 $0.5i$，窝卵数为 $0.1i$，跗跖长的响应是窝卵数的 5 倍。(c) $R/\mu = I_A\,\beta_\mu$：跗跖长每代变化 0.04%，窝卵数变化 4%，后者是前者的 100 倍。窝卵数的残差方差很大（$V_P - V_A = 5.76$），压低了 $h^2$，但相对于均值，它的加性方差远大于跗跖长；两种比较以不同的量为单位，回答的是不同的问题。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 基因型值 | genotypic value | 具有某一基因型的个体在给定环境范围内的平均表型，常以相对于群体均值或纯合子中点的偏差表示 |
| 表型方差 | phenotypic variance | 群体中个体表型值的方差，可分解为遗传方差、环境方差以及二者的协方差与互作项 |
| 遗传方差 | genotypic variance | 基因型值的方差；随机交配与连锁平衡下等于加性、显性与上位方差之和 |
| 环境方差 | environmental variance | 表型方差中由环境偏差造成的部分，包括发育中的随机扰动与测量误差 |
| 平均效应 | average effect (of allele substitution) | 在群体中随机把一个等位基因替换为另一个时基因型值的期望变化，等于基因型值对该等位基因拷贝数的回归斜率，随等位基因频率而变 |
| 育种值 | breeding value | 个体所携等位基因的平均效应之和（以群体均值为基准），等于该个体与随机配偶所生子代期望偏差的两倍 |
| 显性偏差 | dominance deviation | 基因型值中不能由所含等位基因的平均效应相加解释的部分，来自同一位点两个等位基因的交互 |
| 加性遗传方差 | additive genetic variance | 育种值的方差，决定亲子相似性与对选择的响应 |
| 显性方差 | dominance variance | 显性偏差的方差 |
| 上位方差 | epistatic variance | 位点间交互偏差的方差，可再分为加性 × 加性、加性 × 显性、显性 × 显性等成分 |
| 基因型–环境协方差 | genotype–environment covariance | 基因型值与环境偏差之间的协方差，出现在不同基因型的个体系统地处于不同环境时 |
| 广义遗传力 | broad-sense heritability | 遗传方差占表型方差的比例 |
| 狭义遗传力 | narrow-sense heritability | 加性遗传方差占表型方差的比例，等于育种值对表型的回归斜率 |
| 加性遗传变异系数 | coefficient of additive genetic variation | 加性遗传标准差与性状均值之比，常以百分数表示 |
| 可进化性 | evolvability (mean-scaled additive variance) | 加性遗传方差除以性状均值的平方，可理解为单位强度选择下每代均值的期望比例变化 |

## 参考文献

- Cockerham, C. C. (1954). An extension of the concept of partitioning hereditary variance for analysis of covariances among relatives when epistasis is present. *Genetics, 39*(6), 859–882. https://doi.org/10.1093/genetics/39.6.859
- Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. *Transactions of the Royal Society of Edinburgh, 52*, 399–433. https://doi.org/10.1017/S0080456800012163 ［[阿德莱德大学扫描本](https://digital.library.adelaide.edu.au/dspace/handle/2440/15097)］
- Hansen, T. F., Pélabon, C., & Houle, D. (2011). Heritability is not evolvability. *Evolutionary Biology, 38*(3), 258–277. https://doi.org/10.1007/s11692-011-9127-6 ［[作者主页全文](https://www.bio.fsu.edu/dhoule/Publications/Hansen@@11h2ev.pdf)］
- Hill, W. G., Goddard, M. E., & Visscher, P. M. (2008). Data and theory point to mainly additive genetic variance for complex traits. *PLoS Genetics, 4*(2), e1000008. https://doi.org/10.1371/journal.pgen.1000008 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2265475)］
- Houle, D. (1992). Comparing evolvability and variability of quantitative traits. *Genetics, 130*(1), 195–204. https://doi.org/10.1093/genetics/130.1.195 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204793)］
- Lewontin, R. C. (1970). Race and intelligence. *Bulletin of the Atomic Scientists*.（卷期页码与 DOI 未核实）
- Lewontin, R. C. (1974). The analysis of variance and the analysis of causes. *American Journal of Human Genetics, 26*(3), 400–411.（DOI 未核实）［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1762622)］
- Mousseau, T. A., & Roff, D. A. (1987). Natural selection and the heritability of fitness components. *Heredity, 59*(2), 181–197. https://doi.org/10.1038/hdy.1987.113
- Price, T., & Schluter, D. (1991). On the low heritability of life-history traits. *Evolution, 45*(4), 853–861.（DOI 未核实）［[作者主页全文](https://www.zoology.ubc.ca/~schluter/reprints/price%20&%20schluter%201991%20evolution%20-%20low%20heritability%20of%20life%20history%20traits.pdf)］
- Visscher, P. M., Hill, W. G., & Wray, N. R. (2008). Heritability in the genomics era — concepts and misconceptions. *Nature Reviews Genetics, 9*(4), 255–266. https://doi.org/10.1038/nrg2322

**网络资源**（访问日期 2026-12-30）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 7 Phenotypic variation and the resemblance between relatives. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives

---

**上一讲** [Day 057 · 数量性状与多基因遗传](day057-quantitative-traits-polygenic-inheritance.md) ｜ **下一讲** [Day 059 · 亲属相似性与遗传力估计](day059-resemblance-relatives-heritability-estimation.md)
