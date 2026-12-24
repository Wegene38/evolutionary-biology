# Day 051 · 近中性理论

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 中性理论、近中性理论与连锁选择 ｜ **发布日期** 2026-12-23 ｜ **建议用时** 约 110 分钟（讲义 35′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 12 章 *The Impact of Genetic Drift on Selected Alleles*；Akashi et al.（2012）*Weak selection and protein evolution*
> **关键词** nearly neutral theory · slightly deleterious mutation · effectively neutral mutation rate · efficacy of selection · gamma-distributed fitness effects · shape parameter · polymorphism and divergence · neutrality index · πN/πS · regression dilution · generation-time effect · overdispersed molecular clock · genome complexity · phylogenetically independent contrasts

## 学习目标

完成本讲后，应能够：

1. 说明近中性理论对严格中性理论的修正：突变的命运取决于 $N_e s$，有效中性的范围随 $N_e$ 而变；并列出两种理论在替代速率、多态、世代时间效应与基因组结构上的不同预测；
2. 推导单一选择系数下轻微有害突变对种间分化与群体内多态的相对贡献，解释它们为什么在多态中远比在分化中常见；
3. 在伽马分布的适合度效应模型下导出替代速率与 $\pi_N/\pi_S$ 都近似正比于 $N_e^{-\beta}$，说明形状参数 $\beta$ 的含义，并解读跨物种的 $\pi_N/\pi_S$–$\pi_S$ 关系及其斜率；
4. 用近中性理论解释同义与非同义位点世代时间效应的差异，以及分子钟过度离散对 $N_e$ 的依赖，并评价 Ohta（1993）的检验；
5. 评价"长期 $N_e$ 较小导致基因组复杂化"的假说及其系统发育比较检验。

---

## 1 从中性到近中性

### 1.1 Ohta 的修正

严格中性模型把新突变分为两类：中性者以突变率替代，有害者被选择清除（Day 050）。Day 032 第 4 节已经指出，这一二分法在有限群体中并不成立。在加性选择下，突变的命运由标度选择系数 $S = 2N_e s$ 决定，而不是由 $s$ 本身决定。同一个 $s = -10^{-5}$ 的突变，在 $N_e = 10^{4}$ 的群体中（$S = -0.2$），固定概率约为中性突变的 90%，几乎像中性突变一样漂变；在 $N_e = 10^{6}$ 的群体中（$S = -20$），固定概率只有中性突变的 $4 \times 10^{-8}$。

Ohta（1973）把中性漂变的思想推广到非常轻微的有害突变：它们在小群体中更容易随机固定，因此进化在小群体中或物种形成时应当较快。这就是**近中性理论**（nearly neutral theory）的出发点。它与严格中性理论的根本区别在于"中性"归属于什么。在严格中性理论中，中性是突变本身的性质；在近中性理论中，有效中性是突变与群体的共同性质，同一个突变在小群体中有效中性，在大群体中则受到有效的选择。由此，近中性理论预言了严格中性理论所没有的一整类现象：分子进化的速率与模式应当随 $N_e$ 系统地变化（表 1）。

Ohta（1992）对这一理论作了系统的综述。Akashi、Osada 与 Ohta（2012）的综述则评估了蛋白质进化中突变、漂变与处于效力极限的选择这三种弱作用力相互作用的证据。他们认为，凹形的适合度函数是弱选择的一种合理基础：适合度随性状接近最优而趋于饱和时，单个突变的效应自然很小。他们同时承认，模型对参数的敏感性仍是其局限。

### 1.2 有效中性突变率

Kimura（1979）把这一思想写成了模型。设有害效应 $s'$ 在不同位点之间服从伽马分布（形状参数 $\beta$，均值 $\bar s'$），把 $s' < 1/(2N_e)$ 的突变视为有效中性，其产生速率称为**有效中性突变率** $v_e$。伽马分布在零附近的密度正比于 $s'^{\,\beta - 1}$，因此有效中性所占的比例近似为

$$\Pr\!\left(s' < \frac{1}{2N_e}\right) \approx \frac{1}{\Gamma(1 + \beta)}\left(\frac{\beta}{2N_e\bar s'}\right)^{\beta} \propto N_e^{-\beta} .$$

以 Kimura 讨论过的 $\beta = 0.5$、$\bar s' = 0.001$ 为例，$N_e = 10^{4}$、$10^{5}$、$10^{6}$ 时，有效中性的比例分别约为 17.7%、5.6% 与 1.8%（伽马分布函数的精确值）。于是多样性 $4N_e v_e$ 只按 $N_e^{1-\beta} = N_e^{1/2}$ 增长：$N_e$ 增大 100 倍，多样性只增大约 10 倍。Kimura 据此说明，在这一模型中，杂合度随 $N_e$ 的增长远比有效中性比例固定时缓慢。这为 Day 054 的 Lewontin 悖论提供了一种解释思路，但不是唯一的一种。有效中性的阈值取 $1/(2N_e)$ 还是 $1/N_e$（Day 017 练习 4），只改变常数，不改变 $N_e^{-\beta}$ 的标度。

**表 1** 严格中性与近中性模型的预测（近中性一栏假设有害效应服从伽马分布，$\beta < 1$）

| 观测 | 严格中性 | 近中性 | 本讲 |
|---|---|---|---|
| 每代非同义替代速率 | 与 $N_e$ 无关 | 约正比于 $N_e^{-\beta}$ | 第 2.2 节 |
| $\pi_N/\pi_S$ | 与 $N_e$ 无关 | 约正比于 $N_e^{-\beta}$ | 第 2.2–2.3 节 |
| 中性指数 | 1 | 大于 1，近似与 $N_e$ 无关 | 第 2.1–2.2 节；Day 073 |
| 世代时间效应 | 同义与非同义位点相同 | 非同义位点较弱 | 第 3.1 节 |
| 非同义替代的过度离散 | 不随 $N_e$ 系统变化 | $N_e$ 在谱系间波动时出现，小群体中较强 | 第 3.2 节 |
| 轻微有害的基因组结构变化 | 不随 $N_e$ 系统变化 | 在小群体中更易固定 | 第 4 节 |

---

## 2 Nₑ 与选择效率

### 2.1 同一突变的两种标度：分化与多态

Day 050 第 2.3 节说明，中性突变对种间分化与群体内多态的贡献正比于同一个 $\mu$。受选择的突变则不然。记 $\sigma = 2N_e\lvert s\rvert$ 为加性有害突变的标度选择系数，以中性突变为基准，定义两个相对贡献：

- 对分化的贡献 $R_D$，即固定概率与 $1/(2N)$ 之比。由 Day 032，$R_D = \sigma/(e^{\sigma} - 1)$。
- 对多态的贡献 $R_H$，即一个新突变一生中累积的杂合度 $\sum_t 2p_t(1 - p_t)$ 的期望与中性期望（约为 2）之比。在平衡态，这类突变贡献的期望杂合度为 $\theta R_H$。

$R_H$ 可以由一个恒等式求出。加性选择下 $\mathrm{E}[\Delta p] = (s/2)\,p(1 - p)$（Day 032 第 1 节），漂变不改变期望。把一个新突变一生中各代的期望变化相加，左边是最终频率的期望减去初始频率，即 $u - 1/(2N)$；右边是 $s/4$ 乘以累积杂合度的期望。于是

$$\mathrm{E}\Big[\sum_t 2p_t(1 - p_t)\Big] = \frac{4\,[u - 1/(2N)]}{s}, \qquad R_H = \frac{2\,(1 - R_D)}{\sigma} .$$

这与 Day 050 第 2.1 节的鞅论证同出一源。中性时期望不变，固定概率因而等于初始频率；有选择时，期望的累积漂移恰好记录了突变在分离期间被选择"看见"的总量。

**表 2** 加性有害突变对分化与多态的相对贡献（中性突变为 1）

| $\sigma$ | $R_D$ | $R_H$ | $R_H/R_D$ |
|---|---|---|---|
| 0 | 1 | 1 | 1 |
| 1 | 0.582 | 0.836 | 1.44 |
| 2 | 0.313 | 0.687 | 2.20 |
| 5 | 0.0339 | 0.386 | 11.4 |
| 10 | $4.5 \times 10^{-4}$ | 0.200 | 440 |
| 20 | $4.1 \times 10^{-8}$ | 0.100 | $2.4 \times 10^{6}$ |

表 2 的要点是两种贡献衰减的速度不同：$R_D$ 随 $\sigma$ 指数下降，$R_H$ 只按 $2/\sigma$ 下降。$\sigma$ 在 2 到 20 之间的突变几乎不出现在种间替代中，却仍以低频多态的形式大量存在于群体中。因此，即使没有正选择，非同义与同义多态之比也会高于非同义与同义分化之比。两者之比称为**中性指数**（neutrality index），严格中性时为 1，轻微有害突变使它大于 1，从而使 MK 类方法低估适应性替代的比例（Day 073）。Sawyer 与 Hartl（1992）的泊松随机场模型把两个近缘物种中各突变位点的频率视为泊松随机场，新突变可以是有利、中性或有害的，从而在同一框架下给出多态与分化的期望；$R_D$ 与 $R_H$ 正对应于这一框架中分化与多态的两部分。

下面的程序模拟 Wright–Fisher 群体（$N = 500$）中 $10^{7}$ 个新突变的一生，以检验表 2：

```python
import numpy as np

def lifetime(sigma, N=500, M=10_000_000, seed=1):
    rng = np.random.default_rng(seed)
    s = -sigma / (2 * N)                 # homozygote effect; heterozygote s/2
    n = np.ones(M, dtype=np.int64)       # M new mutations, one copy each
    fixed, H = 0, 0.0
    while n.size:
        p = n / (2 * N)
        H += (2 * p * (1 - p)).sum()
        p = p * (1 + s / 2 + p * s / 2) / (1 + p * s)
        n = rng.binomial(2 * N, p)
        fixed += (n == 2 * N).sum()
        n = n[(n > 0) & (n < 2 * N)]
    return fixed / M * 2 * N, H / M / 2

for sigma in (0, 2, 10):
    rd, rh = lifetime(sigma)
    print(sigma, round(rd, 3), round(rh, 3))
# 0 1.02 1.01
# 2 0.309 0.696
# 10 0.0 0.201
```

三种情形的理论值依次为 1 与 1、0.313 与 0.687、$4.5 \times 10^{-4}$ 与 0.200。$\sigma = 10$ 时，$10^{7}$ 个突变中期望只有约 4.5 个固定，模拟几乎无法估计它们对分化的贡献，却能准确地估计它们对多态的贡献。这本身就是表 2 的要点。

### 2.2 伽马 DFE：选择效率的标度律

实际的新突变具有一个效应分布（Day 017）。设 $\sigma$ 服从形状参数为 $\beta$、均值为 $\bar\sigma = 2N_e\bar s$ 的伽马分布。对表 2 的 $R_D$ 取期望，当 $\bar\sigma \gg 1$ 时，

$$\frac{k}{\mu} = \mathrm{E}\!\left[\frac{\sigma}{e^{\sigma} - 1}\right] \approx \beta^{1+\beta}\,\zeta(1+\beta)\,\bar\sigma^{-\beta} \propto N_e^{-\beta},$$

其中 $\zeta$ 为 Riemann zeta 函数。推导的要点是：$\sigma/(e^{\sigma} - 1)$ 只在 $\sigma$ 不超过几的范围内不可忽略；当 $\bar\sigma \gg 1$ 时，伽马密度在这一范围内近似为常数乘以 $\sigma^{\beta - 1}$，积分化为 $\int_0^\infty \sigma^{\beta}/(e^{\sigma} - 1)\,d\sigma = \Gamma(1+\beta)\,\zeta(1+\beta)$。同样的论证表明 $\mathrm{E}[R_H]$ 也正比于 $N_e^{-\beta}$。由此得到三个推论。

第一，有害非同义突变的替代速率（以同义速率为单位，即 Day 050 第 5 节的 $\omega_{na}$）与 $\pi_N/\pi_S$ 都近似正比于 $N_e^{-\beta}$。Day 050 第 5 节由 Galtier（2016）的结果推出 $\omega_{na}$ 随 $N_e$ 下降，正是这一推论的表现。

第二，二者之比即中性指数，趋于一个与 $N_e$ 无关的常数：$\beta = 0.2$ 时约为 1.31，$\beta = 0.5$ 时约为 2.1–2.2。Welch、Eyre-Walker 与 Waxman（2008）用特殊函数与级数展开系统地处理了近中性理论下的分化与多态，发现在伽马分布下，中性指数基本不依赖 $N_e$；但当分布的函数形式设定错误时，这一结论并不稳健。

第三，$\beta$ 决定了选择效率对 $N_e$ 的敏感程度。取 $\bar s = 0.01$、$\beta = 0.2$，$N_e = 10^{4}$、$10^{5}$、$10^{6}$ 时，$k/\mu$ 分别为 0.281、0.177 与 0.112（数值积分；渐近式在三位有效数字上一致）。$N_e$ 每增大 10 倍，速率只下降为原来的 $1/10^{0.2} \approx 1/1.58$；$\beta = 0.5$ 时则下降为约 1/3.16。

直观地说，有效中性与有效选择之间的"近中性窗口"位于 $\lvert s\rvert \approx 1/N_e$ 附近。$N_e$ 改变时，窗口沿 $\lvert s\rvert$ 的对数轴平移，而伽马分布落在窗口以下的概率质量按 $N_e^{-\beta}$ 变化。$\beta$ 越小，突变效应跨越的数量级越多，$N_e$ 的变化能使之改变归属的突变就越少。可见，**选择效率**（efficacy of selection）不是突变本身的属性，而是效应分布与 $N_e$ 的共同属性。

### 2.3 跨物种检验与回归稀释

推论一给出了一个可检验的预测：$\ln(\pi_N/\pi_S) \approx -\beta\ln N_e + c$。困难在于 $N_e$ 不可直接观测，通常以 $\pi_S \approx 4N_e\mu$ 代替。若各物种 $\ln\mu$ 的变异与 $\ln N_e$ 无关，二者的方差分别为 $V_\mu$ 与 $V_N$，则以 $\ln\pi_S$ 为自变量的最小二乘斜率为

$$b = -\beta\,\frac{V_N}{V_N + V_\mu} .$$

突变率的变异使横轴混入与 $N_e$ 无关的成分，斜率因而向零偏，这就是**回归稀释**（regression dilution）。只有以突变率重新标度 $\pi_S$（$\pi_S/\mu \propto N_e$）之后，斜率才可能直接与 $-\beta$ 比较。另有两点需要注意。其一，$\pi_S$ 同时出现在纵轴的分母与横轴上，其抽样误差会制造虚假的负相关（练习 5）。其二，$\pi_S$ 还受连锁选择的影响（Day 052–054）：连锁选择降低中性多样性的程度，与它降低选择效率的程度是否相同？这一问题留待 Day 053 讨论。在第 5 节的案例研究中，突变率的差异正是斜率差异的主要来源。

---

## 3 世代时间效应与分子钟

### 3.1 同义与非同义位点为什么不同

Day 050 第 3.3 节留下了一个问题：Wu 与 Li（1985）发现，啮齿类谱系的同义替代约为人类谱系的 2.0 倍，非同义替代则只约为 1.3 倍。在严格中性且每代突变率相同的条件下，两类位点的每年速率都正比于 $1/g$，世代时间效应应当相同。近中性理论的解释是：非同义替代的每年速率为 $\mu\,\mathrm{E}[R_D]/g$，而世代短的物种往往 $N_e$ 较大，较小的 $\mathrm{E}[R_D]$ 部分抵消了世代较短带来的加速。若 $N_e \propto g^{-a}$（$a > 0$），在伽马 DFE 下

$$k_S \propto g^{-1}, \qquad k_N \propto g^{a\beta - 1},$$

非同义位点的世代时间效应因而较弱。

这一解释的前提是 $N_e$ 与世代时间负相关。Romiguier 等（2014）用 76 种非模式动物（每种 2–10 个个体）的转录组测定了全基因组的多样性，发现多样性主要可以由与亲代投入有关的生活史性状预测：长寿、低繁殖力、育幼的物种多样性低，短寿、高繁殖力的物种多样性高；地理分布范围与是否为入侵种则没有可检测的影响。多样性约为 $4N_e\mu$，这一结果与上述前提相符，尽管它不能把 $N_e$ 与 $\mu$ 完全分开。

Ohta（1993）直接检验了这一预测。该研究用 17 个哺乳类基因，以啮齿类、偶蹄类与灵长类构成的星状系统发育比较三个谱系的替代数；用三种估计同义与非同义距离的方法，都发现同义替代的世代时间效应比非同义替代明显。据其估计，灵长类谱系中被接受的氨基酸替代比例约为啮齿类谱系的 2 倍。Ohta 认为这与近中性理论一致。这一设计的优点在于，比较是在同一组谱系的两类位点之间进行的：每代突变率与世代时间的谱系差异同等地作用于两类位点，在比较中相互抵消。它的弱点则在于对两类位点的假设。同义位点未必严格中性，密码子使用偏好受弱选择，其效率同样依赖 $N_e$（Day 095）；非同义替代中也可能包含正选择的贡献。用练习 3 的玩具模型可以算出，若要完全用 $N_e$ 的差异解释 Wu 与 Li 的数据，$\beta = 0.2$ 时两谱系的长期 $N_e$ 需相差约 8.6 倍，$\beta = 0.5$ 时约 2.4 倍。这一解释是否合理，取决于 $\beta$ 与独立的 $N_e$ 估计。

### 3.2 过度离散与 Nₑ

Day 050 第 3.2 节留下的另一个问题是 Bedford 等（2008）的发现：跨类群看，分子钟过度离散的程度与有效群体大小强烈负相关。近中性模型提供了一种候选机制。设各谱系的长期 $N_e$ 在对数尺度上的标准差为 $d$。由第 2.2 节，非同义替代速率约正比于 $N_e^{-\beta}$，其变异系数约为 $\beta d$；代入 Day 050 的谱系效应公式 $R = 1 + c^{2}m$，得

$$R_N \approx 1 + \beta^{2}d^{2}m_N ,$$

而同义位点不受影响。取 $\beta = 0.2$、$d = 1$（$N_e$ 的典型偏离约为 $e \approx 2.7$ 倍）、$m_N = 100$，则 $R_N \approx 5$。又因为 $m_N \propto N_e^{-\beta}$，在其他条件相同时，$N_e$ 较小的类群积累更多的近中性替代，过度离散也更强。这与 Bedford 等的负相关方向一致，但不是唯一的解释：世代时间、每代突变率等谱系效应本身也可能与 $N_e$ 共变（Day 050 练习 6）。区分二者的关键，仍是比较同一组谱系中同义与非同义位点的离散指数。

---

## 4 对基因组结构的预测

### 4.1 Lynch–Conery 假说

近中性的逻辑同样适用于基因组的结构。一个内含子的插入、一个移动元件的插入、一个重复基因的保留，往往都带有微小的适合度代价。设一段插入序列中有 $n$ 个位点必须保持完好（例如剪接信号），任一位点的突变都会损害携带者，则插入的有害效应约为 $\lvert s\rvert \approx nu$（$u$ 为每位点突变率），标度选择系数约为 $2nN_eu$。选择的效率因而取决于复合参数 $N_eu$，而它可以由沉默位点的多样性估计。这说明了为什么这一领域的比较分析以 $N_eu$ 作为解释变量。

Lynch 与 Conery（2003）认为，多细胞真核生物的**基因组复杂性**（genome complexity），包括基因数目（经由重复基因的保留）、剪接体内含子与移动元件，主要是长期 $N_e$ 较小的被动产物：$N_e$ 较小时，选择不足以清除轻微有害的插入。按照他们的模型，真核生物基因组的大部分重构是由非适应性过程启动的，这些变化又为自然选择进一步塑造表型复杂性提供了新的材料；原核生物巨大的长期 $N_e$ 则可能构成复杂基因组与复杂形态演化的一道屏障。以 $\lvert s\rvert = 10^{-6}$ 为例，$N_e = 10^{4}$、$10^{6}$、$10^{8}$ 时，插入的固定概率分别为中性突变的 0.99 倍、0.31 倍与约 $3 \times 10^{-85}$ 倍（练习 4）。这与 Day 016 讨论的突变率漂变障碍（Lynch et al. 2016）结构相同：选择所能达到的精度受限于 $1/N_e$。

### 4.2 系统发育比较的检验

Lynch 与 Conery 的证据是跨物种的相关性。然而，物种因共同祖先而不是独立的数据点（Felsenstein 1985）。若基因组结构与 $N_eu$ 都主要在少数几次深层分化时发生改变，许多物种的数值就可以形成很强的相关，但真正独立的进化事件只有几次。Whitney 与 Garland（2010）用系统发育校正的方法重新分析了这些数据，没有发现 $N_eu$ 与基因数目、内含子大小、内含子数目、重复基因的半衰期、转座子数目、转座子占基因组的比例或基因组大小之间存在一致的进化关联；他们认为，重新分析不支持"$N_e$ 驱动了生命之树上的基因组大小格局"这一结论。Whitney 等（2011）回应了 Lynch 的批评（后者认为纳入层级系统发育树的分析并无必要，甚至可能误导），其进一步的分析仍不支持 $N_eu$ 能解释基因组大小等特征的显著部分变异。

这场争论的分歧不只在统计方法。若 $N_e$ 的主要变化确实集中在原核生物与多细胞真核生物之间等少数几次转变上，系统发育校正后的检验功效必然很低；而未经校正的相关又会夸大证据的分量。近中性理论关于基因组结构的预测涉及难以测量的长期 $N_e$，这使它比关于 $\pi_N/\pi_S$ 的预测更难检验。其他推论包括：密码子使用偏好的强度应随 $N_e$ 增大（Day 095）；动物线粒体基因中的轻微有害替换应在小群体中较多（Day 032 第 5 节）；在重组率低的区域，连锁选择降低局部的 $N_e$，选择效率随之下降（Day 053）。

---

## 5 案例研究：动植物中净化选择的效率

**问题** 近中性理论预测，净化选择的效率随 $N_e$ 增大而提高，$\pi_N/\pi_S$ 随之下降（第 2.2 节）。这一关系在动物与植物中是否同样成立？其斜率能否读作 DFE 的形状参数？Chen、Glémin 与 Lascoux（2017）比较了两个界的数据。

**方法** 作者用全基因组数据估计了 34 种动物与 28 种植物的同义位点多样性 $\pi_S$、非同义位点多样性 $\pi_N$，以及作为选择效率度量的 $\pi_N/\pi_S$。他们在对数尺度上考察 $\pi_N/\pi_S$ 与 $\pi_S$ 的关系，比较两个界的斜率，并以突变率重新标度 $\pi_S$；此外还考察了新突变适合度效应分布的物种间差异对 $\pi_N/\pi_S$ 变异的贡献。

**结果** $\ln(\pi_N/\pi_S)$ 随 $\ln\pi_S$ 线性下降，但植物的斜率比动物平缓。作者认为这主要源于长寿植物较高的突变率：以突变率重新标度 $\pi_S$ 后，两个界之间的差异消失。适合度效应分布的物种间差异也是 $\pi_N/\pi_S$ 变异的来源之一。

**意义** 第一，这一结果在两个界中都支持了近中性理论的核心预测：净化选择的效率随 $N_e$ 变化，"中性"与"有害"的界线因物种而异。第二，它直观地展示了第 2.3 节的回归稀释：以 $\pi_S$ 为横轴时，突变率的变异使斜率变缓，只有分离出 $N_e$ 之后，斜率才可能与 $\beta$ 比较。第三，DFE 本身因物种而异，因此 $-\beta$ 不是一个普适常数；跨物种的斜率可能同时反映 DFE 的形状、突变率的变异以及连锁选择。阅读这类比较研究时，应当追问横轴究竟度量了什么。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 12 章 The Impact of Genetic Drift on Selected Alleles](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/12%3A_The_Impact_of_Genetic_Drift_on_Selected_Alleles) | 重读弱选择等位基因的固定概率，对照第 2.1 节，约 20 分钟 |
| 精读 | Akashi et al.（2012）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3430532) | 近中性理论的综述：模型、预测与蛋白质进化中的证据，约 30 分钟 |
| 精读 | Ohta（1993）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC47840) | 世代时间效应的检验；对照第 3.1 节与练习 3 |
| 选读 | Kimura（1979）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC383841) | 有效中性突变模型：伽马分布的选择约束 |
| 选读 | Chen et al.（2017）：[HAL 全文](https://hal.umontpellier.fr/hal-03078522) | 第 5 节的案例研究；练习 5 |
| 选读 | Whitney & Garland（2010）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2928810)；Whitney et al.（2011）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111538) | 基因组复杂性之争；第 4.2 节与练习 4 |
| 选读 | Sawyer & Hartl（1992）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205236) | 泊松随机场：选择下多态与分化的联合理论；作为 Day 073 的预习 |

---

## 思考与练习

1. **（推导与计算）** 分化与多态的两种标度。(a) 由 $\mathrm{E}[\Delta p] = (s/2)p(1 - p)$ 与"漂变不改变期望"推导第 2.1 节的 $R_H = 2(1 - R_D)/\sigma$，并求 $\sigma \to 0$ 与 $\sigma \to \infty$ 时 $R_H$ 的极限。(b) 一类非同义突变的 $s = -10^{-4}$（加性）。求 $N_e = 10^{4}$ 与 $5 \times 10^{4}$ 时的 $R_D$、$R_H$ 与 $R_H/R_D$；$N_e$ 增大 5 倍时，这类突变对分化与对多态的贡献各下降多少倍？(c) 修改第 2.1 节的程序，模拟 $\sigma = 5$，并与表 2 比较。(d) Day 073 将说明，MK 类方法对适应性替代比例 $\alpha$ 的估计等于 1 减去中性指数。若一个基因的非同义突变中混有这类突变而没有正选择，$\alpha$ 的估计值是什么符号？
2. **（计算）** 伽马 DFE 的标度律。设有害非同义突变的 $\lvert s\rvert$ 服从形状参数 $\beta = 0.2$、均值 $\bar s = 0.01$ 的伽马分布（假设参数，与 Day 017 练习 4 相同）。(a) 用第 2.2 节的渐近式求 $N_e = 10^{4}$、$10^{5}$、$10^{6}$ 时这类突变的 $k/\mu$，并说明渐近式为什么在这里足够准确。(b) 若 $\beta = 0.5$，$N_e$ 每增大 10 倍，$k/\mu$ 变为原来的几分之一？(c) Day 017 练习 4 以 $\lvert s\rvert < 1/N_e$ 为判据，得到 $N_e = 10^{4}$ 与 $10^{6}$ 时有效中性的比例约为 31% 与 13%。比较这一比值与 (a) 中相应的比值，说明两种算法的共同之处与差别。(d) 为什么说选择效率不是突变本身的属性？
3. **（计算）** 世代时间效应的玩具模型。(a) 设各谱系每代突变率相同，非同义突变的有害效应服从伽马分布，且 $N_e \propto g^{-a}$（$a > 0$）。证明同义与非同义替代的每年速率分别正比于 $g^{-1}$ 与 $g^{a\beta - 1}$。(b) Wu 与 Li（1985）发现，啮齿类与人类谱系的同义替代之比约为 2.0，非同义替代之比约为 1.3。若差别全部来自 $N_e$，$\beta = 0.2$、0.3 与 0.5 时，两谱系的长期 $N_e$ 之比各需多大？(c) Ohta（1993）估计灵长类谱系中被接受的氨基酸替代比例约为啮齿类谱系的 2 倍。按同一模型，$\beta = 0.2$ 与 0.5 时对应的 $N_e$ 之比各是多少？(d) 列举这一模型忽略的至少三个因素，并说明它们对 (b) 的结论有什么影响。
4. **（计算与讨论）** 基因组复杂性。(a) 设一类插入的加性有害效应 $\lvert s\rvert = 10^{-6}$，求 $N_e = 10^{4}$、$10^{6}$ 与 $10^{8}$ 时其固定概率与中性突变之比。(b) 若插入的代价来自其中 $n = 20$ 个必须保持完好的位点，$u = 10^{-8}$，$\lvert s\rvert$ 约为多少？$N_e$ 多大时 $\sigma = 1$？(c) 构想一个跨物种相关性很强、但经系统发育校正后不显著的数据集，并据此说明 Felsenstein（1985）的论点。(d) 根据 Whitney 与 Garland（2010）及 Whitney 等（2011），这场争论的关键分歧是什么？什么样的数据能推进这一问题？
5. **（推导与讨论）** 斜率的解读。(a) 设 $\ln(\pi_N/\pi_S) = -\beta\ln N_e + c$，$\pi_S = 4N_e\mu$，$\ln\mu$ 与 $\ln N_e$ 相互独立，方差分别为 $V_\mu$ 与 $V_N$。推导以 $\ln\pi_S$ 为自变量的最小二乘斜率；若二者的协方差为 $C$，结果如何变化？(b) $\beta = 0.2$，$V_\mu/V_N = 0.25$、0.5 与 1 时，斜率各是多少？(c) 用 (a) 解释 Chen 等（2017）中植物的斜率较缓，以及"以突变率重新标度后差异消失"。(d) $\pi_S$ 同时出现在纵轴的分母与横轴上。说明 $\pi_S$ 的抽样误差会怎样影响斜率，并提出一种避免的办法。

<details>
<summary>答案要点</summary>

1. (a) 各代期望变化之和等于 $u - 1/(2N)$，也等于 $(s/4)\,\mathrm{E}[\sum_t 2p_t(1 - p_t)]$。中性时，期望杂合度每代乘以 $1 - 1/(2N)$，累积杂合度的期望为 $2[1 - 1/(2N)] \approx 2$。以中性值 2 去除，并代入 $s = -\sigma/(2N)$（$N_e = N$），得 $R_H = 2(1 - R_D)/\sigma$。由 $R_D = 1 - \sigma/2 + \sigma^{2}/12 - \cdots$，$\sigma \to 0$ 时 $R_H \approx 1 - \sigma/6 \to 1$；$\sigma \to \infty$ 时 $R_D$ 指数地趋于 0，$R_H \approx 2/\sigma$。(b) $N_e = 10^{4}$ 时 $\sigma = 2$：$R_D = 0.313$，$R_H = 0.687$，比值 2.20；$N_e = 5 \times 10^{4}$ 时 $\sigma = 10$：$R_D = 4.54 \times 10^{-4}$，$R_H = 0.200$，比值 440。对分化的贡献下降约 690 倍，对多态的贡献只下降约 3.4 倍。(c) 以 $M = 10^{7}$、seed = 1 运行，得到 `5 0.032 0.386`，理论值为 0.0339 与 0.386。期望约 339 次固定（实际 324 次），$R_D$ 估计的相对标准误约 5%，模拟值在一个标准误之内。(d) 中性指数大于 1，$\alpha$ 的估计值为负。更一般地，混入的轻微有害多态使 $\alpha$ 被低估；Day 073 将讨论相应的校正。
2. (a) $\bar\sigma = 2N_e\bar s = 200$、2000 与 20000；$\beta^{1+\beta}\zeta(1+\beta) = 0.2^{1.2} \times \zeta(1.2) \approx 0.145 \times 5.59 \approx 0.811$，故 $k/\mu \approx 0.811\,\bar\sigma^{-0.2}$，分别为 0.281、0.177 与 0.112；数值积分为 0.2808、0.1772 与 0.1118。渐近式准确，是因为 $\bar\sigma \gg 1$：在 $\sigma/(e^{\sigma} - 1)$ 不可忽略的范围内（$\sigma$ 不超过约 10），伽马密度中的指数因子 $e^{-\beta\sigma/\bar\sigma}$ 接近 1。(b) 约为 1/3.16（$10^{0.5}$）；数值积分在 $N_e = 10^{4}$、$10^{5}$、$10^{6}$ 时为 0.0652、0.0207 与 0.00653。(c) 31% 与 13% 之比（精确值 0.314 与 0.125）约为 2.51，(a) 中 0.281 与 0.112 之比也约为 2.51，都等于 $100^{0.2}$。两种算法都依赖伽马分布在零附近的形状，因而都按 $N_e^{-\beta}$ 标度；阈值法计算的是落在阈值以下的概率质量，精确算法则按固定概率给每一类突变加权，二者只在常数上不同。(d) 同一个突变的命运取决于 $N_e s$；对一类效应各异的突变，受到有效选择者所占的比例取决于效应分布的形状与 $N_e$。
3. (a) 同义替代的每年速率为 $\mu/g$；非同义替代为 $\mu\,\mathrm{E}[R_D]/g \propto N_e^{-\beta}/g \propto (g^{-a})^{-\beta}/g = g^{a\beta - 1}$。(b) 两谱系 $N_e$ 之比的 $\beta$ 次方应等于 $2.0/1.3 \approx 1.54$，故 $\beta = 0.2$、0.3、0.5 时分别需约 8.6、4.2 与 2.4 倍。(c) $2^{1/\beta}$，即 32 倍与 4 倍。$\beta$ 越小，解释同样的差异所需的 $N_e$ 差别越大。(d) 例如：其一，各谱系每代突变率的差异，它同等地作用于两类位点，在两类位点之比中抵消，不影响结论，这正是比较两类位点的优点；其二，同义位点上的弱选择（密码子使用偏好，Day 095），它使大群体谱系的同义速率偏低、观测到的 2.0 低于中性值，(b) 因而低估了所需的 $N_e$ 之比；其三，正选择，若适应性替代速率随 $N_e$ 增大，它会抬高 1.3，(b) 同样低估所需的 $N_e$ 之比；其四，各谱系的 DFE 不同，以及 $\bar\sigma$ 不够大时局部斜率小于 $\beta$，后者也要求更大的 $N_e$ 之比。
4. (a) $\sigma = 0.02$、2 与 200，相应的比值为 0.990、0.313 与约 $2.8 \times 10^{-85}$。(b) $\lvert s\rvert \approx nu = 2 \times 10^{-7}$，$\sigma = 2nN_eu = 40N_eu$；$\sigma = 1$ 时 $N_e = 1/(2nu) = 2.5 \times 10^{6}$。选择效率只通过乘积 $N_eu$ 依赖 $N_e$ 与 $u$，而二倍体中 $N_eu \approx \pi_S/4$。(c) 例如两个深层类群（原核生物：$N_eu$ 大、基因组小；多细胞真核生物：$N_eu$ 小、基因组大），每个类群各有许多物种。跨物种的相关很强，但它基本上只代表一次进化上的对比，而在各类群内部可能并无关系。Felsenstein 的论点是：物种共享进化历史，把它们当作独立样本会夸大自由度、提高第一类错误率；独立对比或系统发育广义最小二乘利用系统发育来得到独立的比较。(d) 分歧在于跨越生命之树的比较是否需要、以及能否恰当地进行层级的系统发育校正：Whitney 等认为校正必不可少，并发现校正后不支持该假说；按 Whitney 等（2011）的转述，Lynch 认为这类分析并无必要甚至可能误导。能推进问题的数据包括：类群内部多次独立的 $N_e$ 变化（如岛屿与大陆种群、自交与异交的转变、姐妹种对比）及其基因组结构的测量；以及同一基因组内局部 $N_e$ 不同的区域之间的比较。
5. (a) 记 $x = \ln N_e$、$y = \ln\mu$。$b = \mathrm{Cov}(-\beta x, x + y)/\mathrm{Var}(x + y) = -\beta V_N/(V_N + V_\mu)$。有协方差时 $b = -\beta(V_N + C)/(V_N + V_\mu + 2C)$；只要 $C > -V_\mu$，斜率就比 $-\beta$ 平缓，只有 $\mu$ 与 $N_e$ 强烈负相关时斜率才会更陡。(b) $-0.16$、$-0.133$ 与 $-0.10$。(c) 若植物之间突变率的变异较大（例如长寿植物的突变率较高），且这一变异与 $N_e$ 没有强烈的负相关，植物的 $V_\mu$ 较大，斜率因而较缓；以突变率重新标度 $\pi_S$ 去除了这一成分，两个界的斜率随之趋同。(d) 设 $\ln\pi_S$ 的估计误差为 $\varepsilon$，则横轴为 $X + \varepsilon$、纵轴为 $Y - \varepsilon$，协方差减少 $\mathrm{Var}(\varepsilon)$，分母增加 $\mathrm{Var}(\varepsilon)$，斜率被拉向 $-1$，即使真实斜率为 0 也会出现负相关。避免的办法包括：把同义位点（或基因）随机分成两半，分别用于横轴与纵轴；或采用与 $\pi_S$ 无关的 $N_e$ 代理变量，如生活史性状（Romiguier et al. 2014）。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 有效中性突变率 | effectively neutral mutation rate | Kimura（1979）模型中有害效应小于 1/(2Nₑ) 的突变的产生速率；在伽马分布的效应模型下约与 Nₑ 的 −β 次方成正比 |
| 选择效率 | efficacy of selection | 选择相对于漂变决定突变命运的程度，取决于 Nₑs 而非 s；对效应各异的一类突变，表现为其中受到有效选择者所占的比例 |
| 适合度效应分布的形状参数 | shape parameter of the DFE | 伽马分布的适合度效应模型中的参数 β；β 越小，有害效应跨越的数量级越多，替代速率与 πN/πS 随 Nₑ 的变化越平缓（约为 Nₑ 的 −β 次方） |
| 中性指数 | neutrality index | 非同义与同义多态之比除以非同义与同义分化之比；严格中性时为 1，轻微有害突变使其大于 1 |
| 非同义与同义多样性之比 | πN/πS ratio | 群体内非同义位点与同义位点的核苷酸多样性之比；常用作净化选择效率的度量，近中性理论预测它随 Nₑ 增大而下降 |
| 回归稀释 | regression dilution | 自变量含有与因变量无关的变异（如测量误差或与 Nₑ 无关的突变率变异）时，最小二乘斜率的绝对值被低估的现象 |
| 基因组复杂性 | genome complexity | 基因数目、内含子、移动元件等基因组结构特征的总称；Lynch 与 Conery（2003）认为其增加主要是长期 Nₑ 较小的被动结果 |
| 系统发育独立对比 | phylogenetically independent contrasts | Felsenstein（1985）提出的比较方法：以系统发育树上姐妹分支之间按枝长标准化的差值作为独立的数据点，校正物种之间因共同祖先造成的非独立性 |

---

## 参考文献

- Akashi, H., Osada, N., & Ohta, T. (2012). Weak selection and protein evolution. *Genetics, 192*(1), 15–31. https://doi.org/10.1534/genetics.112.140178 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3430532)］
- Bedford, T., Wapinski, I., & Hartl, D. L. (2008). Overdispersion of the molecular clock varies between yeast, *Drosophila* and mammals. *Genetics, 179*(2), 977–984. https://doi.org/10.1534/genetics.108.089185 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2429890)］
- Chen, J., Glémin, S., & Lascoux, M. (2017). Genetic diversity and the efficacy of purifying selection across plant and animal species. *Molecular Biology and Evolution, 34*(6), 1417–1428. https://doi.org/10.1093/molbev/msx088 ［[HAL 全文](https://hal.umontpellier.fr/hal-03078522)］
- Felsenstein, J. (1985). Phylogenies and the comparative method. *The American Naturalist, 125*(1), 1–15. https://doi.org/10.1086/284325
- Galtier, N. (2016). Adaptive protein evolution in animals and the effective population size hypothesis. *PLoS Genetics, 12*(1), e1005774. https://doi.org/10.1371/journal.pgen.1005774 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4709115)］
- Kimura, M. (1979). Model of effectively neutral mutations in which selective constraint is incorporated. *Proceedings of the National Academy of Sciences of the United States of America, 76*(7), 3440–3444. https://doi.org/10.1073/pnas.76.7.3440 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC383841)］
- Lynch, M., Ackerman, M. S., Gout, J.-F., Long, H., Sung, W., Thomas, W. K., & Foster, P. L. (2016). Genetic drift, selection and the evolution of the mutation rate. *Nature Reviews Genetics, 17*(11), 704–714. https://doi.org/10.1038/nrg.2016.104
- Lynch, M., & Conery, J. S. (2003). The origins of genome complexity. *Science, 302*(5649), 1401–1404. https://doi.org/10.1126/science.1089370
- Ohta, T. (1973). Slightly deleterious mutant substitutions in evolution. *Nature, 246*(5428), 96–98. https://doi.org/10.1038/246096a0
- Ohta, T. (1992). The nearly neutral theory of molecular evolution. *Annual Review of Ecology and Systematics, 23*, 263–286.（DOI 未核实）
- Ohta, T. (1993). An examination of the generation-time effect on molecular evolution. *Proceedings of the National Academy of Sciences of the United States of America, 90*(22), 10676–10680. https://doi.org/10.1073/pnas.90.22.10676 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC47840)］
- Romiguier, J., Gayral, P., Ballenghien, M., Bernard, A., Cahais, V., Chenuil, A., Chiari, Y., Dernat, R., Duret, L., Faivre, N., Loire, E., Lourenco, J. M., Nabholz, B., Roux, C., Tsagkogeorga, G., Weber, A. A.-T., Weinert, L. A., Belkhir, K., Bierne, N., … Galtier, N. (2014). Comparative population genomics in animals uncovers the determinants of genetic diversity. *Nature, 515*(7526), 261–263. https://doi.org/10.1038/nature13685
- Sawyer, S. A., & Hartl, D. L. (1992). Population genetics of polymorphism and divergence. *Genetics, 132*(4), 1161–1176. https://doi.org/10.1093/genetics/132.4.1161 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205236)］
- Welch, J. J., Eyre-Walker, A., & Waxman, D. (2008). Divergence and polymorphism under the nearly neutral theory of molecular evolution. *Journal of Molecular Evolution, 67*, 418–426. https://doi.org/10.1007/s00239-008-9146-9
- Whitney, K. D., Boussau, B., Baack, E. J., & Garland, T., Jr. (2011). Drift and genome complexity revisited. *PLoS Genetics, 7*(6), e1002092. https://doi.org/10.1371/journal.pgen.1002092 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3111538)］
- Whitney, K. D., & Garland, T., Jr. (2010). Did genetic drift drive increases in genome complexity? *PLoS Genetics, 6*(8), e1001080. https://doi.org/10.1371/journal.pgen.1001080 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2928810)］
- Wu, C.-I., & Li, W.-H. (1985). Evidence for higher rates of nucleotide substitution in rodents than in man. *Proceedings of the National Academy of Sciences of the United States of America, 82*(6), 1741–1745. https://doi.org/10.1073/pnas.82.6.1741 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC397348)］

**网络资源**（访问日期 2026-12-23）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 12 The impact of genetic drift on selected alleles. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/12%3A_The_Impact_of_Genetic_Drift_on_Selected_Alleles

---

**上一讲** [Day 050 · 中性理论与分子钟](day050-neutral-theory-molecular-clock.md) ｜ **下一讲** [Day 052 · 遗传搭车与选择清除](day052-genetic-hitchhiking-selective-sweeps.md)
