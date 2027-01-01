# Day 059 · 亲属相似性与遗传力估计

> **部分** 第三部分 表型进化与适应 ｜ **周次** 第 9 周 数量遗传学 ｜ **发布日期** 2026-12-31 ｜ **建议用时** 约 150 分钟（讲义 40′ · 主读／主看 75′ · 练习 35′）
> **主读** Coop 讲义第 7 章 *Phenotypic Variation and the Resemblance Between Relatives*；Kruuk（2004）*Estimating genetic parameters in natural populations using the 'animal model'*
> **关键词** resemblance between relatives · parent–offspring regression · half-sib design · intraclass correlation · common environment · maternal effect · twin design · animal model · REML · BLUP · SNP heritability · missing heritability

## 学习目标

完成本讲后，应能够：

1. 由亲缘系数与 IBD 共享概率写出常见亲属之间的遗传协方差，说明显性、上位与共同环境如何进入其中；
2. 推导亲子回归、半同胞与全同胞设计的估计量，判断各自受哪些非加性成分与环境成分的影响；
3. 推导双生子设计的估计量，说明等环境假设的作用，以及这一设计为什么不能同时估计显性与共同环境；
4. 写出动物模型，说明 REML 与 BLUP 各自的作用，以及遗漏共同环境或误用 BLUP 时产生的偏倚；
5. 解释基因组亲缘矩阵如何把动物模型推广到无亲缘个体，区分 SNP 遗传力与由亲属估计的遗传力。

---

## 1 亲属之间的协方差

### 1.1 遗传协方差的一般形式

Day 058 把表型方差分解为加性、显性与上位等成分，但这些成分不能直接观察；能够观察的是**亲属相似性**（resemblance between relatives）。各种遗传力估计方法的共同逻辑，是把观察到的亲属协方差与它的理论组成相对照。Day 057 给出了不考虑上位效应时的结果 $\mathrm{Cov}(x, y) = 2\Theta_{xy} V_A + \Delta_{xy} V_D$；对非近交个体，用 Day 039 的 IBD 共享概率表示，$2\Theta = k_1/2 + k_2$，$\Delta = k_2$。Cockerham（1954）在随机交配、连锁平衡与双方非近交的条件下，把这一结果推广到上位成分：

$$\mathrm{Cov}_G(x, y) = 2\Theta V_A + \Delta V_D + (2\Theta)^2 V_{AA} + 2\Theta\Delta\,V_{AD} + \Delta^2 V_{DD} + \cdots,$$

其中 $\mathrm{Cov}_G$ 表示遗传协方差。一个方差成分中每含一个加性因子，系数就乘一次 $2\Theta$；每含一个显性因子，就乘一次 $\Delta$。表 1 列出常见亲属的系数。

**表 1** 常见亲属之间遗传协方差的系数（双方均为非近交个体；随机交配、连锁平衡；代码验算）

| 关系 | $2\Theta$ | $\Delta$ | $V_{AA}$ 的系数 | 遗传协方差的主要项 | $1/(2\Theta)$ |
|---|---|---|---|---|---|
| 同卵双生 | 1 | 1 | 1 | $V_G$（全部遗传方差） | 1 |
| 亲子 | 1/2 | 0 | 1/4 | $V_A/2 + V_{AA}/4$ | 2 |
| 全同胞（含异卵双生） | 1/2 | 1/4 | 1/4 | $V_A/2 + V_D/4 + V_{AA}/4$ | 2 |
| 半同胞、祖孙、叔侄 | 1/4 | 0 | 1/16 | $V_A/4 + V_{AA}/16$ | 4 |
| 双重堂（表）兄妹 | 1/4 | 1/16 | 1/16 | $V_A/4 + V_D/16 + V_{AA}/16$ | 4 |
| 堂（表）兄妹 | 1/8 | 0 | 1/64 | $V_A/8 + V_{AA}/64$ | 8 |

表 1 有三点值得注意。第一，亲子与全同胞的 $2\Theta$ 相同，但只有全同胞共享显性成分：亲子在每个位点上恰好共享一个同源相同的拷贝（$k_1 = 1$），而显性偏差取决于一个位点上的两个等位基因，只有两个拷贝都同源相同时才被共享。第二，上位成分随亲缘变远衰减得更快：$V_{AA}$ 与 $V_A$ 的系数之比就是 $2\Theta$，远亲之间的协方差几乎只反映 $V_A$。第三，把任何一类亲属的协方差除以 $V_P$、再乘以 $1/(2\Theta)$ 来估计 $h^2$，都会把一部分上位方差（对全同胞等 $\Delta > 0$ 的亲属还有显性方差）计入其中。好在加性方差通常占遗传方差的一半以上（Hill et al. 2008；Day 058），这些偏差一般不大。练习 1 计算它们的大小。

### 1.2 共同环境与母体效应

上式只描述遗传协方差。亲属往往还共享环境：一起长大的全同胞与双生子共享子宫环境、巢穴与亲代抚育。这部分称为**共同环境方差**（common environment variance），记作 $V_C$，它使共享环境的亲属之间的协方差增加 $V_C$。在哺乳类与鸟类中，母亲还能通过营养供给与抚育等基因以外的途径影响子代，称为**母体效应**（maternal effect）；它使母子之间、同母同胞之间比父子之间、同父半同胞之间更相似。Kruuk et al.（2000）在红鹿（*Cervus elaphus*）的多个性状中检测到显著的母体效应，雌性的性状尤为明显。

在自然条件下，共享的基因与共享的环境往往同时出现，单靠一类亲属无法区分。区分二者有两条思路：一是比较遗传关系已知、环境相似程度不同的亲属，例如父本不参与抚育时的同父半同胞；二是在实验中打破遗传与环境的对应，例如**交叉抚育**（cross-fostering），即把同一窝的卵或幼体分到不同的巢中养育，使遗传上的同胞在不同环境中长大，无亲缘的个体在同一环境中长大。下面几节的设计，都可以看作这两条思路的不同实现。

## 2 亲子回归

**亲子回归**（parent–offspring regression）是最直接的方法。Day 057 证明了子代表型对中亲值的回归斜率等于 $h^2$。只测得一个亲本时，由表 1，亲子协方差为 $V_A/2$，斜率 $b_{OP} = V_A/(2V_P) = h^2/2$，故 $h^2 = 2b_{OP}$。

亲子回归有两个优点。其一，亲子之间不共享显性成分（$\Delta = 0$），偏差只来自 $V_{AA}/4$ 之类的上位项。其二，回归不受亲本选择的影响：只要给定亲本表型时子代的条件期望是线性的（例如二者服从二元正态分布），按亲本表型截断取样只改变自变量的分布，不改变回归斜率；相关系数则会下降（练习 3）。这对只测量了部分亲本的野外研究与人工选择实验都很重要。

它也有几个陷阱。母亲–子代的协方差包含母体效应；父本不参与抚育时，父亲–子代的协方差则不包含，两者之差可以用来估计母体效应。但若存在婚外父权（extra-pair paternity），社会父亲与名下的部分子代并无遗传关系，父亲–子代回归会低估 $h^2$，母体效应则会被高估。亲子两代若在同一地点生长，环境的相似也会进入协方差。选型交配（Day 023）使配偶的表型相关；在一代选型交配下，对单亲的回归会高估 $h^2$，对中亲值的回归却不受影响。这几点都在练习 3 中推导。

## 3 同胞与双生子设计

### 3.1 半同胞与全同胞

实验群体中常用巢式的**半同胞设计**（half-sib design）：每个父本与 $d$ 个母本交配，每个母本产 $n$ 个子代，测量子代。巢式方差分析把表型方差分为父本间、父本内母本间与全同胞家系内三部分，各方差分量的期望（略去上位）为

$$\sigma_S^2 = \mathrm{Cov}_{\mathrm{PHS}} = \tfrac14 V_A, \qquad \sigma_D^2 = \mathrm{Cov}_{\mathrm{FS}} - \mathrm{Cov}_{\mathrm{PHS}} = \tfrac14 V_A + \tfrac14 V_D + V_C, \qquad \sigma_W^2 = V_P - \mathrm{Cov}_{\mathrm{FS}},$$

其中 PHS 与 FS 分别表示同父半同胞与全同胞，$V_C$ 包括母体效应与全同胞共享的其他环境，$\sigma_T^2 = \sigma_S^2 + \sigma_D^2 + \sigma_W^2 = V_P$。同父半同胞的**组内相关系数**（intraclass correlation）$t_{\mathrm{HS}} = \sigma_S^2/\sigma_T^2$ 只含加性方差，$h^2 = 4t_{\mathrm{HS}}$ 是这一设计中最可靠的估计。由母本分量得到的 $4\sigma_D^2/\sigma_T^2$ 与由全同胞相关得到的 $2t_{\mathrm{FS}} = 2(\sigma_S^2 + \sigma_D^2)/\sigma_T^2$ 都包含显性与共同环境，一般只能视为上限；母本分量与父本分量之差 $\sigma_D^2 - \sigma_S^2 = V_D/4 + V_C$ 则提供了非加性与母体成分的信息（练习 4）。代价是精度：$V_A$ 的信息只来自父本之间的差异，需要大量父本（第 4.3 节）。

### 3.2 双生子设计

人类不能做交配实验。**双生子设计**（twin design）利用一种自然的对照：同卵双生子的基因型完全相同，异卵双生子则与普通全同胞一样。由表 1（略去上位），在同一家庭中长大的双生子满足

$$r_{\mathrm{MZ}} = \frac{V_A + V_D + V_C}{V_P}, \qquad r_{\mathrm{DZ}} = \frac{V_A/2 + V_D/4 + V_C}{V_P},$$

于是

$$2(r_{\mathrm{MZ}} - r_{\mathrm{DZ}}) = \frac{V_A + \tfrac32 V_D}{V_P}, \qquad 2r_{\mathrm{DZ}} - r_{\mathrm{MZ}} = \frac{V_C - \tfrac12 V_D}{V_P} .$$

若 $V_D = 0$，前者即 $h^2$，后者即 $c^2 = V_C/V_P$。这一设计有两点限制。第一，它只能估计 $V_C - V_D/2$ 这一组合：$r_{\mathrm{MZ}} > 2r_{\mathrm{DZ}}$ 提示存在显性（或上位），$r_{\mathrm{MZ}} < 2r_{\mathrm{DZ}}$ 提示存在共同环境，但二者可能同时存在而相互抵消。常用的 ACE 与 ADE 模型（A、C、D、E 分别代表加性遗传、共同环境、显性与个体特有的环境）都先假定其中一项为零。第二，推导依赖**等环境假设**（equal environments assumption），即同卵与异卵双生子共享环境的程度相同。若同卵双生子的环境更相似，多出的环境协方差会加倍计入 $h^2$（练习 2）。

Polderman et al.（2015）汇总了 1958–2012 年间发表的 2,748 篇双生子研究，涉及 17,804 个性状。全部性状的遗传力合并估计约为 49%；在 69% 的性状中，观察到的双生子相关符合"相似性只来自加性遗传"的简单模型，即 $r_{\mathrm{MZ}} \approx 2r_{\mathrm{DZ}}$。由上式，这一模式只说明 $V_C - V_D/2$ 接近零，本身并不能区分"两项都为零"与"两项相互抵消"（练习 2）。

## 4 动物模型

### 4.1 利用全部系谱

上述设计都要求整齐的家系结构。野生群体的数据很少如此：世代重叠，家庭大小不一，许多亲本未知，同一个体既是某些个体的子代，又是另一些个体的亲本。**动物模型**（animal model）为每个个体设一个育种值作为随机效应，直接用系谱描述它们之间的协方差：

$$\mathbf{y} = \mathbf{X}\boldsymbol{\beta} + \mathbf{Z}\mathbf{a} + \mathbf{e}, \qquad \mathbf{a} \sim N(\mathbf{0}, \mathbf{A}\sigma_A^2), \qquad \mathbf{e} \sim N(\mathbf{0}, \mathbf{I}\sigma_E^2),$$

其中 $\mathbf{y}$ 为表型向量，$\boldsymbol{\beta}$ 为性别、年龄、年份等固定效应，$\mathbf{a}$ 为育种值，$\mathbf{X}$ 与 $\mathbf{Z}$ 为相应的设计矩阵，$\mathbf{e}$ 为残差，$\mathbf{I}$ 为单位矩阵。$\mathbf{A}$ 称为**加性亲缘关系矩阵**（additive relationship matrix），由系谱计算：非对角元素为 $2\Theta_{jk}$，对角元素为 $1 + F_j$（Day 039）。这样，亲子、同胞、祖孙乃至更远的亲属都按各自的 $2\Theta$ 提供信息，不再需要平衡的设计。模型还可以加入其他随机效应，例如以母亲身份表示的母体效应，或以出生年份、出生家庭表示的共同环境。Kruuk（2004）综述了 REML 动物模型在野生群体多代数据中的应用，用以估计方差组分并预测个体的育种值。

Kruuk et al.（2000）对红鹿的研究是早期的范例。苏格兰拉姆岛（Isle of Rum）上的这个未经管理的红鹿群体，自 1971 年起逐个体受到持续监测。作者用基于 REML 的动物模型估计了形态与生活史性状的遗传力，发现性状与适合度的关联越强，遗传力越低；总适合度（终生繁殖成功）没有显著的遗传力。遗传力的下降部分源于寿命的残差方差较大，因为这一群体中的寿命受环境因素的强烈影响；与寿命无关的生活史性状（如平均年繁殖成功）遗传力较高。各性状的加性遗传变异系数差别很大，雄性繁殖成功等高度偏斜的度量通常高于形态性状。这与 Day 058 第 5 节的结论一致：遗传力低，不等于缺乏加性方差。

### 4.2 REML 与 BLUP

方差组分通常用**约束最大似然**（restricted maximum likelihood, REML）估计。Patterson & Thompson（1971）提出只用误差对比——期望不依赖固定效应的数据线性组合——的似然来估计方差，从而考虑了估计固定效应所损失的自由度。样本方差以 $n - 1$ 而不是 $n$ 为分母，正是这一思想最简单的情形。

给定方差组分，个体的育种值由**最佳线性无偏预测**（best linear unbiased prediction, BLUP）给出。在 $\mathbf{Z} = \mathbf{I}$ 时，

$$\hat{\mathbf{a}} = \sigma_A^2\,\mathbf{A}\,\mathbf{V}^{-1}(\mathbf{y} - \mathbf{X}\hat{\boldsymbol{\beta}}), \qquad \mathbf{V} = \mathbf{A}\sigma_A^2 + \mathbf{I}\sigma_E^2 .$$

一个个体若没有任何亲属的记录、只有自身一次测量，上式退化为 Day 058 第 2.2 节的 $\hat{A} = h^2(P - \mu)$。亲属的记录越多、关系越近，预测越准确，向均值的收缩也越少（练习 5）。

BLUP 是预测值，不是观测值。Hadfield et al.（2010）指出，把 BLUP 当作已知的育种值用于后续检验，往往得到有偏且过于自信的结论：预测值本身的不确定性很大，后续检验若忽略它，就会严重高估显著性；而当所关心的效应没有写进预测模型时，预测的育种值往往更多反映表型的模式，而不是所关心的遗传模式。他们重新分析了 Soay 绵羊与大山雀的长期数据，发现此前报道的育种值时间趋势得不到支持；作为替代，他们给出了基于 REML 与贝叶斯方法、能正确计入不确定性的检验，其中包括一个同时考虑预测误差与遗传漂变的进化变化检验。

### 4.3 模拟比较

下面的程序在同一组遗传参数下比较以上各种方法。性状由 400 个不连锁的位点决定，各位点的杂合子都偏向较高的一端（方向性显性，Day 040），$V_A = 0.4$，$V_D = 0.1$；全同胞与双生子共享 $V_C = 0.15$（或 $V_C = 0$），$V_P = 1$，故真值 $h^2 = 0.4$。每次重复有 50 个父本，各与 3 个母本交配，每个母本产 4 个子代；亲本与子代都有测量值，亲本的共同环境来自各自的出生家庭，与子代无关。另外模拟同卵与异卵双生子各 1000 对。动物模型用 REML 拟合，一个只含育种值，另一个再加入全同胞家庭效应。共 500 次重复。

```python
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

VA, VD = 0.4, 0.1                        # additive and dominance variance; V_P = 1
L, S, D, n = 400, 50, 3, 4               # unlinked loci; sires, dams per sire, offspring per dam
NTW, R = 1000, 500                       # twin pairs of each kind; replicates
rng = np.random.default_rng(2026)

p = rng.uniform(0.1, 0.9, L); q = 1 - p
a0 = rng.normal(0, 1, L); d0 = rng.uniform(0, 1, L) * np.abs(a0)   # directional dominance, d > 0
d = d0 * np.sqrt(VD / np.sum((2 * p * q * d0) ** 2))               # V_D = sum (2pqd)^2
b2, b1, b0 = (np.sum(2 * p * q * x) for x in (a0**2, 2 * a0 * d * (q - p), (d * (q - p))**2))
a = a0 * (-b1 + np.sqrt(b1**2 - 4 * b2 * (b0 - VA))) / (2 * b2)    # V_A = sum 2pq alpha^2
alpha = a + d * (q - p)
assert np.isclose(np.sum(2 * p * q * alpha**2), VA) and np.isclose(np.sum((2 * p * q * d)**2), VD)

def founders(m):                         # m individuals x 2 gametes x L loci; 1 = allele with value +a
    return (rng.random((m, 2, L)) < p).astype(np.int8)
def gamete(par):                         # one random allele per locus from each parent
    pick = rng.integers(0, 2, (par.shape[0], L))
    return np.take_along_axis(par, pick[:, None, :], axis=1)[:, 0, :]
def gval(ind):
    g = ind.sum(axis=1)
    return np.where(g == 2, a, np.where(g == 1, d, -a)).sum(axis=1)

sire_of, dam_of = np.repeat(np.arange(S), D * n), np.repeat(np.arange(S * D), n)
N, off = S + S * D + S * D * n, S + S * D + np.arange(S * D * n)
same_dam = dam_of[:, None] == dam_of[None, :]
A = np.eye(N)                            # additive relationship matrix 2*Theta
for par in (sire_of, S + dam_of):
    A[off, par] = A[par, off] = 0.5
A[np.ix_(off, off)] = np.where(same_dam, 0.5, np.where(sire_of[:, None] == sire_of[None, :], 0.25, 0.0))
np.fill_diagonal(A, 1.0)
W = np.eye(N); W[np.ix_(off, off)] = same_dam   # common environment: own natal family for parents

def reml(y, Ks):                         # REML for y = mu + sum of random effects + e
    X = np.ones((len(y), 1))
    def nll(th):
        v = np.exp(th)
        V = v[-1] * np.eye(len(y)) + sum(vi * K for vi, K in zip(v[:-1], Ks))
        cf = cho_factor(V, lower=True)
        ViX, Viy = cho_solve(cf, X), cho_solve(cf, y)
        XVX = X.T @ ViX
        r = y - X @ np.linalg.solve(XVX, X.T @ Viy)
        return 0.5 * (2 * np.log(np.diag(cf[0])).sum() + np.log(np.linalg.det(XVX)) + r @ cho_solve(cf, r))
    v = np.exp(minimize(nll, np.log(np.full(len(Ks) + 1, y.var() / (len(Ks) + 1))), method="L-BFGS-B").x)
    return v[0] / v.sum()

def twin_r(mz, VC, VE):                  # double-entry correlation of twin pairs sharing c
    p1, p2 = founders(NTW), founders(NTW)
    t1 = np.stack([gamete(p1), gamete(p2)], axis=1)
    t2 = t1 if mz else np.stack([gamete(p1), gamete(p2)], axis=1)
    c = rng.normal(0, np.sqrt(VC), NTW)
    y1 = gval(t1) + c + rng.normal(0, np.sqrt(VE), NTW)
    y2 = gval(t2) + c + rng.normal(0, np.sqrt(VE), NTW)
    return np.corrcoef(np.r_[y1, y2], np.r_[y2, y1])[0, 1]

for VC in (0.15, 0.0):                   # common environment shared by full sibs and by twins
    VE = 1 - VA - VD - VC
    est = []
    for rep in range(R):
        sires, dams = founders(S), founders(S * D)
        kids = np.stack([gamete(sires[sire_of]), gamete(dams[dam_of])], axis=1)
        ys = gval(sires) + rng.normal(0, np.sqrt(VC + VE), S)
        yd = gval(dams) + rng.normal(0, np.sqrt(VC + VE), S * D)
        yo = gval(kids) + rng.normal(0, np.sqrt(VC), S * D)[dam_of] + rng.normal(0, np.sqrt(VE), S * D * n)
        mp, fam = (ys[np.repeat(np.arange(S), D)] + yd) / 2, yo.reshape(S * D, n).mean(axis=1)
        b_mp = np.cov(mp, fam)[0, 1] / mp.var(ddof=1)
        Y = yo.reshape(S, D, n); msd, ms = Y.mean(axis=2), Y.mean(axis=(1, 2))
        MSs = D * n * np.sum((ms - Y.mean())**2) / (S - 1)
        MSd = n * np.sum((msd - ms[:, None])**2) / (S * (D - 1))
        MSw = np.sum((Y - msd[:, :, None])**2) / (S * D * (n - 1))
        vs, vd, vw = (MSs - MSd) / (D * n), (MSd - MSw) / n, MSw
        y = np.r_[ys, yd, yo]
        rmz, rdz = twin_r(True, VC, VE), twin_r(False, VC, VE)
        est.append([b_mp, 4 * vs / (vs + vd + vw), 2 * (vs + vd) / (vs + vd + vw),
                    reml(y, [A]), reml(y, [A, W]), 2 * (rmz - rdz), 2 * rdz - rmz])
    est = np.array(est)
    names = ["offspring on midparent", "4 x paternal half-sib t", "2 x full-sib t",
             "animal model, A only", "animal model, A + family", "2(r_MZ - r_DZ)", "2 r_DZ - r_MZ (c^2)"]
    print(f"V_A = {VA}, V_D = {VD}, V_C = {VC}, V_E = {VE:.2f}; {R} replicates")
    for name, col in zip(names, est.T):
        print(f"  {name:26s} mean {col.mean():.3f}  SD {col.std(ddof=1):.3f}")
```

**表 2** 不同设计的遗传力估计（真值 $h^2 = 0.4$，$V_D = 0.1$；500 次重复的均值，括号内为标准差；代码验算）

| 估计量 | 期望（$V_C = 0.15$） | 模拟 | 期望（$V_C = 0$） | 模拟 |
|---|---|---|---|---|
| 子代对中亲值的回归 | 0.40 | 0.397（0.084） | 0.40 | 0.400（0.073） |
| $4t_{\mathrm{HS}}$（同父半同胞） | 0.40 | 0.387（0.198） | 0.40 | 0.389（0.166） |
| $2t_{\mathrm{FS}}$（全同胞） | 0.75 | 0.748（0.093） | 0.45 | 0.445（0.088） |
| 动物模型，只含育种值 | — | 0.456（0.058） | — | 0.410（0.064） |
| 动物模型，加入家庭效应 | 0.40 | 0.396（0.078） | 0.40 | 0.397（0.069） |
| $2(r_{\mathrm{MZ}} - r_{\mathrm{DZ}})$ | 0.55 | 0.549（0.067） | 0.55 | 0.547（0.079） |
| $2r_{\mathrm{DZ}} - r_{\mathrm{MZ}}$ | 0.10 | 0.099（0.059） | −0.05 | −0.048（0.066） |

表 2 中各估计量的均值与期望之差都在抽样误差之内（均值的标准误约为表中标准差的 1/22）。第一，中亲回归、半同胞设计与加入家庭效应的动物模型都近似无偏，但半同胞估计的标准差为 0.17–0.20，是中亲回归的两倍多，这就是第 3.1 节所说的代价。第二，全同胞相关计入了显性与共同环境：$V_C = 0.15$ 时接近 0.75；即使 $V_C = 0$，显性也使它偏高约 0.05。第三，只含育种值的动物模型在 $V_C = 0.15$ 时把部分家庭共享的环境归入 $V_A$，估计约为 0.46；偏差远小于全同胞相关，因为模型同时利用了亲子与同父半同胞之间不受共同环境影响的信息。偏差的大小取决于数据中有多少信息来自共享环境的亲属；野外数据若主要来自同母同胞与母子，遗漏母体效应的后果会更严重。第四，双生子估计量与第 3.2 节的推导一致：$2(r_{\mathrm{MZ}} - r_{\mathrm{DZ}})$ 约为 0.55，包含 $\tfrac32 V_D$；$V_C = 0$ 时 $2r_{\mathrm{DZ}} - r_{\mathrm{MZ}}$ 的均值为负，提示的是显性，而不是"负的共同环境"。

## 5 从系谱到基因组

### 5.1 基因组亲缘矩阵与 SNP 遗传力

动物模型中的 $\mathbf{A}$ 是系谱给出的期望亲缘。把它换成由 SNP 计算的基因组亲缘矩阵（Day 039 第 3.1 节），模型形式不变，信息来源却变了。对系谱上"无亲缘"的个体，基因组亲缘矩阵的非对角元素在零附近微小地波动，反映极其久远的共同祖先；只要个体足够多，表型协方差随这些微小差异而变化的趋势就足以估计方差。由此得到

$$h^2_{\mathrm{SNP}} = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_E^2},$$

其中 $\sigma_g^2$ 为全部 SNP 效应之和的方差。$h^2_{\mathrm{SNP}}$ 称为 **SNP 遗传力**（SNP heritability），即全部已分型 SNP 通过与因果变异的连锁不平衡而共同解释的表型方差比例。Yang et al.（2011）的 GCTA 软件实现了这一方法，并在分析前从亲缘值高于阈值的每对个体中剔除一个，因为近亲会使估计产生偏倚：近亲可能共享环境；近亲还共享很长的染色体片段，会把未被 SNP 标记的因果变异也一并计入，使估计接近由系谱得到的遗传力。

估计的精度取决于亲缘的变异。Visscher et al.（2014）用解析推导与模拟表明，在无亲缘样本中，SNP 遗传力估计的抽样方差与个体对的数目成反比，也与基因组亲缘值的方差成反比。无亲缘个体之间基因组亲缘值的方差极小，因此需要数千乃至上万个体，才能得到有用的精度（练习 6）。

### 5.2 家庭内的实际亲缘

另一条思路是利用家庭内部实际亲缘的变异。Day 039 介绍过，由于孟德尔分离与重组，全同胞实际共享的 IBD 比例围绕 0.5 波动。Visscher et al.（2006）用其中有身高数据的 3,375 对全同胞，由这一变异估计身高的遗传力为 0.80。同一对全同胞所共享的家庭环境与它们碰巧共享多少基因组无关，因此这一估计不需要关于共同环境的假设。代价同样是精度：实际亲缘的变异很小，作者估计在 $h^2 = 0.8$ 时，2,500 对全同胞的标准误约为 0.2。

## 6 案例研究：常见 SNP 能解释多少身高遗传力？

**问题** Yang et al.（2010）指出，由亲属估计的人类身高遗传力约为 0.8，而当时全基因组关联研究（GWAS；Day 068）找到并经过验证的 SNP 合计只能解释约 5% 的身高方差。其余的遗传力在哪里？一种可能是大量常见变异的效应都太小，单个达不到显著性阈值；另一种可能是起作用的主要是芯片上没有的稀有变异。这一差距常被称为**遗传力缺失**（missing heritability）。

**方法** Yang et al.（2010）对 3,925 名无亲缘关系的个体分型了 294,831 个 SNP。他们不再逐个检验 SNP，而是把全部 SNP 的效应作为随机效应放入混合线性模型——相当于以基因组亲缘矩阵代替系谱的动物模型——估计这些 SNP 共同解释的方差。

**结果** 全部 SNP 共同解释了身高方差的 45%，约为已验证 SNP 所解释方差的 10 倍。作者把剩余的差距归因于因果变异与所分型 SNP 之间的连锁不平衡不完全；若因果变异的次要等位基因频率普遍低于所分型的 SNP，这种不完全会更严重。

**意义** 第一，作者的结论是，大部分遗传力并没有缺失，只是单个变异的效应太小，通不过严格的显著性检验，因而此前未被检测到；遗传力分散在大量效应微小的常见变异之中，这正是无穷小模型的图景（Day 057）。十二年后，Yengo et al.（2022）在约 540 万人中找到 12,111 个独立的关联 SNP，它们几乎解释了全部常见 SNP 遗传力（Day 057），从正面证实了这一点。第二，SNP 遗传力与由亲属估计的遗传力是不同的量：前者只计入能被所分型 SNP 标记的加性方差，通常低于 $h^2$；后者则可能混入共同环境与非加性方差（第 1–3 节）。两者之间的差距，因此同时包含"标记不完全"与"亲属估计偏高"两种来源。第三，从方法上看，这项研究与红鹿的研究用的是同一类模型，只是把系谱期望的亲缘换成了基因组实测的亲缘；信息也从近亲之间的强相似，转向了大量远亲之间的微弱相似。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 7 章 Phenotypic Variation and the Resemblance Between Relatives](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives) | 与 Day 057、058 同一章；重读亲属间协方差与遗传力估计的部分，与第 1–3 节对照，约 40 分钟 |
| 精读 | Kruuk（2004）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1693385) | 动物模型在野生群体中的应用；第 4 节，约 35 分钟 |
| 选读 | Yang et al.（2010）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3232052) | 第 6 节的案例研究 |
| 选读 | Kruuk et al.（2000）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC15393) | 红鹿适合度的遗传力；第 4.1 节 |
| 选读 | Visscher et al.（2014）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3983037) | SNP 遗传力估计的精度；第 5.1 节与练习 6 |
| 实践 | Martin & Videlier，*How to fit an animal model*：[在线教程](https://wam-tutorial.github.io/en) | 用 ASReml-R、gremlin、MCMCglmm 与 brms 演示动物模型的拟合 |

## 思考与练习

1. **（计算）** 设 $V_A = 0.4$，$V_D = 0.1$，$V_{AA} = 0.05$，其余上位成分为零；全同胞与同卵双生子都在同一家庭中长大，共享 $V_C = 0.15$；同父半同胞之间、亲子之间不共享环境；$V_P = 1$。(a) 由表 1 求亲子、同父半同胞、全同胞与同卵双生子之间的协方差。(b) 分别用 $2\mathrm{Cov}_{\mathrm{PO}}$、$4\mathrm{Cov}_{\mathrm{PHS}}$ 与 $2\mathrm{Cov}_{\mathrm{FS}}$ 估计 $h^2$，并把各估计与真值之差分解到各方差成分。
2. **（推导）** (a) 由第 3.2 节的 $r_{\mathrm{MZ}}$ 与 $r_{\mathrm{DZ}}$ 推导 $2(r_{\mathrm{MZ}} - r_{\mathrm{DZ}})$ 与 $2r_{\mathrm{DZ}} - r_{\mathrm{MZ}}$ 的组成；再加入 $V_{AA}$，写出两者的一般形式。(b) 用练习 1 的参数（异卵双生子与全同胞相同）计算两个估计量。(c) 若同卵双生子因受到更相似的对待，比异卵双生子多共享 0.05 的环境协方差（违反等环境假设），两个估计量各变为多少？(d) 设 $V_A = 0.4$、$V_D = 0.1$、$V_C = 0.05$，$V_P = 1$，计算 $r_{\mathrm{MZ}}$ 与 $r_{\mathrm{DZ}}$。结合 Polderman et al.（2015）的发现，说明 $r_{\mathrm{MZ}} \approx 2r_{\mathrm{DZ}}$ 能说明什么、不能说明什么。
3. **（推导与计算）** (a) 设配偶表型之间的相关为 $r$（一代选型交配），亲本育种值对自身表型的回归斜率为 $h^2$，且配偶之间只通过表型发生关联。证明子代对单亲的回归斜率为 $h^2(1 + r)/2$，而对中亲值的回归斜率仍为 $h^2$；取 $h^2 = 0.5$、$r = 0.3$ 计算两者。(b) 设亲子表型都已标准化，服从二元正态分布，子代对单亲的回归斜率为 0.25。若只测量了表型高于均值的亲本，求选择后的回归斜率与相关系数（提示：标准正态变量截断于 0 以上后，方差为 $1 - 2/\pi$）。(c) 某鸟类中，母亲–子代回归斜率为 0.35，父亲–子代为 0.25，父亲不参与育雏。先假定没有婚外父权，估计 $h^2$ 与母体效应造成的协方差（以 $V_P$ 为单位）；再假定社会父亲名下 20% 的子代并非其亲生，重新估计二者。
4. **（计算）** 一个半同胞实验有 50 个父本，每个父本与 3 个母本交配，每个母本产 4 个子代。巢式方差分析的均方为：父本间 $MS_S = 3.0$，父本内母本间 $MS_D = 1.8$，家系内 $MS_W = 0.6$。已知 $E[MS_W] = \sigma_W^2$，$E[MS_D] = \sigma_W^2 + n\sigma_D^2$，$E[MS_S] = \sigma_W^2 + n\sigma_D^2 + dn\sigma_S^2$。(a) 估计三个方差分量。(b) 分别由父本分量、母本分量与全同胞相关估计 $h^2$。(c) $\sigma_D^2 - \sigma_S^2$ 估计的是什么？由母本分量得到的"遗传力"说明了什么？
5. **（推导与计算）** 后裔测定与 BLUP。一个父本与 $n$ 个随机母本各产一个子代，子代表型已标准化（$V_P = 1$），遗传力为 $h^2$，子代之间只通过父本相关。(a) 证明由子代均值 $\bar{y}$ 预测父本育种值 $A$ 的最佳线性预测为 $\hat{A} = \frac{2n}{n + k}\,\bar{y}$，其中 $k = (4 - h^2)/h^2$；并证明预测的可靠性（$\hat{A}$ 与 $A$ 的相关系数的平方）为 $n/(n + k)$。(b) 取 $h^2 = 0.25$，计算 $n = 1, 10, 100$ 时的系数 $2n/(n + k)$ 与可靠性。(c) $n \to \infty$ 时 $\hat{A}$ 趋于何值？与 Day 058 中育种值的定义有何联系？(d) 结合 (b) 说明，为什么不能把不同个体的 BLUP 当作同样可靠的"数据"直接比较（Hadfield et al. 2010）。
6. **（推导与计算）** SNP 遗传力的精度。设 $N$ 个无亲缘个体的表型已标准化，基因组亲缘矩阵的非对角元素 $A_{jk}$ 的方差为 $\sigma_a^2$。(a) 若 $M$ 个 SNP 相互独立，标准化基因型为 $z_{jl}$，$A_{jk} = \frac1M\sum_l z_{jl}z_{kl}$，证明无亲缘个体之间 $\mathrm{Var}(A_{jk}) \approx 1/M$。(b) 由于 $E[y_j y_k] = A_{jk}\,h^2_{\mathrm{SNP}}$，可以用全部个体对的乘积 $y_j y_k$ 对 $A_{jk}$ 作最小二乘回归来估计 $h^2_{\mathrm{SNP}}$。设 $h^2_{\mathrm{SNP}}$ 接近零，各个体对的乘积互不相关、方差约为 1，证明斜率的抽样方差约为 $2/(N^2\sigma_a^2)$。(c) 取 $\sigma_a^2 = 2 \times 10^{-5}$，求 $N = 3925$ 时的标准误，以及标准误降到 0.05 与 0.01 所需的 $N$。(d) 为什么这一方法要剔除近亲？

<details><summary>答案要点</summary>

1. (a) 亲子 $0.4/2 + 0.05/4 = 0.2125$；同父半同胞 $0.4/4 + 0.05/16 = 0.103125$；全同胞 $0.2 + 0.1/4 + 0.05/4 + 0.15 = 0.3875$；同卵双生子 $0.4 + 0.1 + 0.05 + 0.15 = 0.70$（代码验算）。(b) 三个估计依次为 0.425、0.4125 与 0.775，真值为 0.4；偏差分别为 $V_{AA}/2 = 0.025$、$V_{AA}/4 = 0.0125$ 与 $V_D/2 + V_{AA}/2 + 2V_C = 0.05 + 0.025 + 0.30 = 0.375$（代码验算）。上位项对半同胞估计的影响最小；全同胞估计的偏差主要来自共同环境，其次才是显性。
2. (a) 两式相减得 $r_{\mathrm{MZ}} - r_{\mathrm{DZ}} = (V_A/2 + 3V_D/4)/V_P$，乘以 2 即得第一式；$2r_{\mathrm{DZ}} - r_{\mathrm{MZ}} = (V_C - V_D/2)/V_P$。加入 $V_{AA}$（同卵的系数为 1，异卵为 1/4）后，两者分别为 $(V_A + \tfrac32 V_D + \tfrac32 V_{AA})/V_P$ 与 $(V_C - \tfrac12 V_D - \tfrac12 V_{AA})/V_P$。(b) $r_{\mathrm{MZ}} = 0.70$，$r_{\mathrm{DZ}} = 0.3875$，故 $2(r_{\mathrm{MZ}} - r_{\mathrm{DZ}}) = 0.625 = 0.4 + 0.15 + 0.075$，$2r_{\mathrm{DZ}} - r_{\mathrm{MZ}} = 0.075 = 0.15 - 0.05 - 0.025$（代码验算）：遗传力被高估，共同环境被低估。(c) $r_{\mathrm{MZ}}$ 变为 0.75，两个估计量分别为 0.725 与 0.025（代码验算）：多出的 0.05 加倍计入遗传力，又从共同环境中扣除。(d) $r_{\mathrm{MZ}} = 0.55$，$r_{\mathrm{DZ}} = 0.275$，恰好 $r_{\mathrm{MZ}} = 2r_{\mathrm{DZ}}$（代码验算），而 $V_C$ 与 $V_D$ 都不为零。因此，这一模式与"只有加性遗传"的模型相容（Polderman et al. 2015 中 69% 的性状如此），却不能排除共同环境与显性相互抵消；要把二者分开，需要分开抚养的双生子、收养家庭或包含更多类亲属的扩展家系。
3. (a) 记子代 $O = (A_m + A_f)/2 + \delta$，其中 $\delta$ 为孟德尔抽样偏差与子代自身的环境偏差之和，与亲本表型无关。$\mathrm{Cov}(O, P_m) = \tfrac12\mathrm{Cov}(A_m, P_m) + \tfrac12\mathrm{Cov}(A_f, P_m) = \tfrac12 h^2 V_P + \tfrac12 h^2\,\mathrm{Cov}(P_f, P_m) = \tfrac12 h^2 V_P(1 + r)$，除以 $V_P$ 即得单亲斜率。中亲值 $\bar{P} = (P_m + P_f)/2$ 的方差为 $V_P(1 + r)/2$，而 $\mathrm{Cov}(O, \bar{P}) = \tfrac12 h^2 V_P(1 + r)$，二者之比为 $h^2$。$h^2 = 0.5$、$r = 0.3$ 时，单亲斜率为 0.325，加倍后为 0.65，高估了 30%；中亲斜率为 0.5（代码验算；模拟值分别为 0.3256 与 0.5005）。(b) 回归斜率仍为 0.25，因为截断只改变自变量的分布，不改变给定自变量时的条件期望。选择后亲本表型的方差为 0.3634，子代表型的方差为 $0.25^2 \times 0.3634 + (1 - 0.25^2) = 0.9602$，相关系数降为 $0.25\sqrt{0.3634/0.9602} \approx 0.154$（代码验算；模拟值为 0.1533）。(c) 无婚外父权时，由父亲得 $h^2 = 0.5$，由母亲得 0.7，母体效应造成的协方差约为 $(0.35 - 0.25)V_P = 0.10V_P$。若 20% 的子代非亲生，父亲–子代斜率等于 $0.8 \times h^2/2$，故 $h^2 = 2 \times 0.25/0.8 = 0.625$，母体效应的协方差降为 $(0.35 - 0.3125)V_P = 0.0375V_P$（代码验算）：忽略婚外父权会低估遗传力、高估母体效应。
4. (a) $\hat\sigma_W^2 = 0.6$，$\hat\sigma_D^2 = (1.8 - 0.6)/4 = 0.3$，$\hat\sigma_S^2 = (3.0 - 1.8)/12 = 0.1$，$\hat\sigma_T^2 = 1.0$（代码验算）。(b) 父本分量：$4 \times 0.1 = 0.4$；母本分量：$4 \times 0.3 = 1.2$；全同胞：$2 \times 0.4 = 0.8$（代码验算）。(c) $\sigma_D^2 - \sigma_S^2 = 0.2$，估计 $V_D/4 + V_C$（略去上位），即显性与母体或共同环境成分之和。母本分量给出大于 1 的"遗传力"，本身就说明它混入了非加性与环境成分；在这一设计中，只有父本分量可以作为 $h^2$ 的估计。若要把显性与母体效应分开，还需要交叉抚育或其他类型的亲属。
5. (a) 子代 $y_i = A/2 + u_i$，$u_i$ 的方差为 $1 - h^2/4$，彼此独立且与 $A$ 无关。于是 $\mathrm{Cov}(\bar{y}, A) = h^2/2$，$\mathrm{Var}(\bar{y}) = h^2/4 + (1 - h^2/4)/n$。最佳线性预测的系数为二者之比，$\frac{h^2/2}{h^2/4 + (1 - h^2/4)/n} = \frac{2nh^2}{nh^2 + 4 - h^2} = \frac{2n}{n + k}$。可靠性为 $\mathrm{Cov}(\bar{y}, A)^2/[\mathrm{Var}(\bar{y})\,\mathrm{Var}(A)] = (h^2/4)/\mathrm{Var}(\bar{y}) = n/(n + k)$。(b) $k = 15$。$n = 1$ 时系数为 0.125，可靠性为 0.0625；$n = 10$ 时为 0.8 与 0.4；$n = 100$ 时约为 1.739 与 0.870（代码验算；$n = 10$ 时模拟的回归系数为 0.7999，相关系数的平方为 0.4003）。(c) 趋于 $2\bar{y}$，即子代平均偏差的两倍，这正是 Day 058 第 1.2 节中育种值的含义。(d) 信息少的个体，其 BLUP 被强烈地收缩向均值；信息多的个体则收缩较少。把它们当作同等精确的观测值去对年份或环境回归，既忽略了预测误差，又可能把收缩程度的差异误当作真实的差异；这正是 Hadfield et al.（2010）所警告的情形。
6. (a) 对无亲缘个体，$z_{jl}$ 与 $z_{kl}$ 独立、均值为 0、方差为 1，故 $\mathrm{Var}(z_{jl}z_{kl}) = 1$；$M$ 个独立项相加再除以 $M$，方差为 $1/M$（代码验算：$M = 2000$ 时模拟值为 0.000492）。SNP 之间存在连锁不平衡时，有效的独立 SNP 数小于 $M$，方差相应增大。(b) 共有 $N(N - 1)/2 \approx N^2/2$ 个个体对；最小二乘斜率的方差等于残差方差除以自变量的离差平方和，即约 $1/[(N^2/2)\sigma_a^2] = 2/(N^2\sigma_a^2)$。用 2000 个个体、1000 个独立 SNP、$h^2_{\mathrm{SNP}} = 0$ 模拟，斜率的标准差为 0.0235，近似式给出 0.0223；$h^2_{\mathrm{SNP}}$ 较大时，个体对的乘积不再互不相关，实际标准误略大（$h^2_{\mathrm{SNP}} = 0.5$、$N = 500$、$M = 10^4$ 时为 0.317，近似式为 0.282；代码验算）。这与 Visscher et al.（2014）的结论一致：抽样方差与个体对的数目以及亲缘值的方差成反比。(c) $N = 3925$ 时标准误约为 0.081；标准误降到 0.05 约需 6,300 个个体，降到 0.01 约需 31,600 个（代码验算）。(d) 近亲之间的 $A_{jk}$ 很大，少数近亲对就会主导回归。它们可能共享环境；它们还共享很长的染色体片段，会把未被 SNP 标记的因果变异也计入，使估计不再是 SNP 遗传力，而接近由系谱得到的遗传力。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 亲属相似性 | resemblance between relatives | 亲属之间表型的协方差或相关，来自共享的同源相同等位基因与共享的环境 |
| 共同环境方差 | common environment variance | 由一起长大的亲属所共享的环境造成的表型方差，使这些亲属之间的协方差增大 |
| 母体效应 | maternal effect | 母亲通过基因以外的途径（如营养供给与抚育）对子代表型的影响，使母子与同母同胞更相似 |
| 交叉抚育 | cross-fostering | 把子代交换到不同的家庭中养育，使遗传亲缘与共享环境分离的实验设计 |
| 亲子回归 | parent–offspring regression | 子代表型对亲本表型的回归；对中亲值的斜率估计狭义遗传力，对单亲的斜率估计其一半 |
| 半同胞设计 | half-sib design | 每个父本与多个母本交配的巢式设计，由父本间方差分量（等于四分之一加性方差）估计遗传力 |
| 组内相关系数 | intraclass correlation | 同一组成员之间的相关，等于组间方差分量占总方差的比例 |
| 双生子设计 | twin design | 比较同卵与异卵双生子的相似性，以估计遗传方差与共同环境方差的设计 |
| 等环境假设 | equal environments assumption | 双生子设计的假定：同卵与异卵双生子共享环境的程度相同 |
| 动物模型 | animal model | 以每个个体的育种值为随机效应、以系谱亲缘描述其协方差的线性混合模型，可利用任意结构的系谱 |
| 加性亲缘关系矩阵 | additive (numerator) relationship matrix | 由系谱计算的矩阵，非对角元素为两倍亲缘系数，对角元素为 1 加个体的近交系数 |
| 约束最大似然 | restricted maximum likelihood (REML) | 用不含固定效应的误差对比的似然估计方差组分的方法，考虑了估计固定效应所损失的自由度 |
| 最佳线性无偏预测 | best linear unbiased prediction (BLUP) | 在给定方差组分时预测随机效应（如育种值）的方法；预测值向均值收缩，并带有不确定性 |
| SNP 遗传力 | SNP heritability | 全部已分型 SNP 共同解释的表型方差比例，通常由无亲缘个体的基因组亲缘矩阵估计 |
| 遗传力缺失 | missing heritability | 全基因组关联研究中显著位点所解释的方差远小于由亲属估计的遗传力这一差距 |

## 参考文献

- Cockerham, C. C. (1954). An extension of the concept of partitioning hereditary variance for analysis of covariances among relatives when epistasis is present. *Genetics, 39*(6), 859–882. https://doi.org/10.1093/genetics/39.6.859
- Hadfield, J. D., Wilson, A. J., Garant, D., Sheldon, B. C., & Kruuk, L. E. B. (2010). The misuse of BLUP in ecology and evolution. *The American Naturalist, 175*(1), 116–125. https://doi.org/10.1086/648604
- Hill, W. G., Goddard, M. E., & Visscher, P. M. (2008). Data and theory point to mainly additive genetic variance for complex traits. *PLoS Genetics, 4*(2), e1000008. https://doi.org/10.1371/journal.pgen.1000008 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2265475)］
- Kruuk, L. E. B. (2004). Estimating genetic parameters in natural populations using the 'animal model'. *Philosophical Transactions of the Royal Society of London. Series B: Biological Sciences, 359*(1446), 873–890. https://doi.org/10.1098/rstb.2003.1437 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1693385)］
- Kruuk, L. E. B., Clutton-Brock, T. H., Slate, J., Pemberton, J. M., Brotherstone, S., & Guinness, F. E. (2000). Heritability of fitness in a wild mammal population. *Proceedings of the National Academy of Sciences of the United States of America, 97*(2), 698–703. https://doi.org/10.1073/pnas.97.2.698 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC15393)］
- Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block information when block sizes are unequal. *Biometrika, 58*(3), 545–554. https://doi.org/10.1093/biomet/58.3.545
- Polderman, T. J. C., Benyamin, B., de Leeuw, C. A., Sullivan, P. F., van Bochoven, A., Visscher, P. M., & Posthuma, D. (2015). Meta-analysis of the heritability of human traits based on fifty years of twin studies. *Nature Genetics, 47*(7), 702–709. https://doi.org/10.1038/ng.3285
- Visscher, P. M., Hemani, G., Vinkhuyzen, A. A. E., Chen, G.-B., Lee, S. H., Wray, N. R., Goddard, M. E., & Yang, J. (2014). Statistical power to detect genetic (co)variance of complex traits using SNP data in unrelated samples. *PLoS Genetics, 10*(4), e1004269. https://doi.org/10.1371/journal.pgen.1004269 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3983037)］
- Visscher, P. M., Medland, S. E., Ferreira, M. A. R., Morley, K. I., Zhu, G., Cornes, B. K., Montgomery, G. W., & Martin, N. G. (2006). Assumption-free estimation of heritability from genome-wide identity-by-descent sharing between full siblings. *PLoS Genetics, 2*(3), e41. https://doi.org/10.1371/journal.pgen.0020041 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1413498)］
- Yang, J., Benyamin, B., McEvoy, B. P., Gordon, S., Henders, A. K., Nyholt, D. R., Madden, P. A., Heath, A. C., Martin, N. G., Montgomery, G. W., Goddard, M. E., & Visscher, P. M. (2010). Common SNPs explain a large proportion of the heritability for human height. *Nature Genetics, 42*(7), 565–569. https://doi.org/10.1038/ng.608 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3232052)］
- Yang, J., Lee, S. H., Goddard, M. E., & Visscher, P. M. (2011). GCTA: A tool for genome-wide complex trait analysis. *American Journal of Human Genetics, 88*(1), 76–82. https://doi.org/10.1016/j.ajhg.2010.11.011 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3014363)］
- Yengo, L., Vedantam, S., Marouli, E., Sidorenko, J., Bartell, E., Sakaue, S., Graff, M., Eliasen, A. U., Jiang, Y., Raghavan, S., Miao, J., Arias, J. D., Graham, S. E., Mukamel, R. E., Spracklen, C. N., Yin, X., Chen, S.-H., Ferreira, T., Highland, H. H., … Hirschhorn, J. N. (2022). A saturated map of common genetic variants associated with human height. *Nature, 610*(7933), 704–712. https://doi.org/10.1038/s41586-022-05275-y ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9605867)］

**网络资源**（访问日期 2026-12-31）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 7 Phenotypic variation and the resemblance between relatives. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/07%3A_Phenotypic_Variation_and_the_Resemblance_Between_Relatives
- Martin, J., & Videlier, M. (2024). *How to fit an animal model* (Version 1.0.0). https://doi.org/10.5281/zenodo.10891227 ［[在线版](https://wam-tutorial.github.io/en)］

---

**上一讲** [Day 058 · 方差分解与遗传力](day058-variance-components-heritability.md) ｜ **下一讲** [Day 060 · 育种者方程与选择响应](day060-breeders-equation-selection-response.md)
