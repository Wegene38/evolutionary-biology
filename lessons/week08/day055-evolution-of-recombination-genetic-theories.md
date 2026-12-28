# Day 055 · 重组的进化：遗传学理论

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 中性理论、近中性理论与连锁选择 ｜ **发布日期** 2026-12-27 ｜ **建议用时** 约 150 分钟（讲义 35′ · 主读／主看 80′ · 练习 35′）
> **主读** Yale EEB 122 第 9 讲 *The Evolution of Sex*；Coop 讲义第 14 章 *Interaction of Multiple Selected Loci*；Felsenstein（1974）*The evolutionary advantage of recombination*
> **关键词** evolution of recombination · Muller's ratchet · least-loaded class · Fisher–Muller hypothesis · clonal interference · Hill–Robertson interference · recombination modifier · linkage disequilibrium · epistasis · mutational deterministic hypothesis · experimental evolution

## 学习目标

完成本讲后，应能够：

1. 说明重组只能通过连锁不平衡影响进化，并区分"重组的群体是否进化得更好"与"提高重组率的等位基因能否扩散"两个问题；
2. 用最少突变类的大小 $n_0 = Ne^{-U/s}$ 解释 Muller 棘轮，并用模拟说明棘轮的速度如何随 $n_0$ 变化、重组为何能使它停止；
3. 推导无性群体中有利突变相互干扰的条件，用模拟比较有性与无性群体的适应速度，解释 Fisher–Muller 假说与克隆干扰；
4. 比较重组修饰子理论的两条路线，即依赖上位效应的确定性理论与依赖漂变的 Hill–Robertson 理论，说明各自需要的条件；
5. 评价 McDonald 等（2016）的实验进化证据及其局限。

---

## 1 问题的提出

### 1.1 重组改变什么

有性生殖与重组在真核生物中极为普遍，它们为何得以维持，一直是进化生物学的难题。有性生殖还涉及繁殖上的代价与生态学解释，留待 Day 148；本讲只讨论遗传学上的问题：重组本身能为进化带来什么。

重组的直接作用是改变位点之间的关联。Day 024 第 3 节表明，在随机交配的大群体中，两个位点之间的连锁不平衡每代按 $D_{t+1} = (1 - r)D_t$ 衰减，其中 $D$ 为连锁不平衡系数，$r$ 为两个位点之间的重组率。若 $D = 0$，重组既不改变等位基因频率，也不改变单倍型频率。因此，重组的任何进化后果都必须通过连锁不平衡体现，问题于是变成：受选择的位点之间为什么会有连锁不平衡，它是什么符号。已知的来源有两类，一是位点之间的上位效应（epistasis，Day 020），二是有限群体中的随机漂变（Day 053 第 3.2 节）。

还需要区分两个层次的问题。第一，重组的群体与不重组的群体相比，是否积累更少的有害突变、适应得更快？这是群体之间的比较，Fisher（1930）与 Muller（1932，1964）的经典论证都属于这一类。第二，在一个群体内部，一个提高重组率的等位基因能否在频率上增加？群体层面的好处并不自动转化为对这种等位基因的选择。现代理论因此转而研究**重组修饰子**（recombination modifier）的命运。Otto 与 Lenormand（2002）的综述在统一的群体遗传学框架下梳理了这些理论。

### 1.2 有限群体与无限群体

Felsenstein（1974）回顾了始于 Fisher 与 Muller 的争论，并指出一个规律：模型中含有有限群体效应的作者发现了重组的优势，假定群体无限大的作者则没有发现。Felsenstein 认为，重组的优势在于消除遗传漂变产生的连锁不平衡；这一效应与 Fisher 和 Muller 最初的论证相同，也预言了 Muller 发现的"棘轮机制"。文中对有利突变的替代与有害突变的长期积累所作的计算机模拟，也支持 Fisher–Muller 论证的基本正确性。用 Day 053 的语言说，下面两节讨论的 Muller 棘轮与 Fisher–Muller 效应，都是 Hill–Robertson 干扰在不重组或少重组时的表现：一个位点上的选择，因与其他受选择位点连锁而效率降低。

## 2 Muller 棘轮

### 2.1 最少突变类的丢失

考虑一个由 $N$ 个单倍体个体组成的无性群体。每个基因组每代新增的有害突变数服从均值为 $U$ 的泊松分布，每个突变使适合度乘以 $1 - s$（$s > 0$），各突变的效应相乘，忽略回复突变。与 Day 034 第 3.3 节的论证相同，突变–选择平衡时每个个体携带的突变数近似服从均值为 $U/s$ 的泊松分布。于是，携带突变最少（此时为零个）的一类个体，即**最少突变类**（least-loaded class），其个体数约为

$$n_0 = Ne^{-U/s}.$$

Day 053 第 1.2 节给出过二倍体不重组区域中的对应结果。在无限群体中，这一类由选择稳定地维持；在有限群体中，它的个体数随机波动，可能全部丢失。没有重组时，它不能再生：要从携带突变的基因组得到突变更少的基因组，只能依靠回复突变或补偿突变。于是原来的第二类成为新的最少突变类，整个分布向右平移一格。这一不可逆的过程称为 **Muller 棘轮**（Muller's ratchet），每平移一次称为棘轮转动一齿。Muller（1964）指出，在没有重组的群体中，有害突变更容易积累；Felsenstein（1974）称之为 Muller 发现的"棘轮机制"。Haigh（1978）用 Wright–Fisher 模型对这一过程作了定量研究，并把 $n_0$ 视为模型中最重要的单一参数。

记最少突变类的适合度为 $w_0$，群体的平均适合度为 $\bar w$。最少突变类每代有 $1 - e^{-U}$ 的成员获得新突变而离开这一类，要维持自身的频率，它在选择中的相对优势必须恰好抵消这一损失，即 $w_0/\bar w = e^{U}$，于是平衡时 $\bar w = w_0e^{-U}$。在效应相乘的模型中，重组的群体在平衡时的平均适合度也是 $e^{-U}$（Day 034 第 3.2–3.3 节）。两类群体的负荷起初相同；区别在于，无性群体每转一齿，$w_0$ 就乘以 $1 - s$，平均适合度随之下降。

### 2.2 模拟

下面的程序模拟单倍体 Wright–Fisher 群体。每个基因组用 $64W$ 个二进制位表示 $64W$ 个位点，每个位点上至多有一个突变；每个突变使适合度乘以 $1 + s$，有害突变取 $s < 0$。每代先按适合度抽取亲本，这一步同时体现选择与漂变；有性群体再为每个后代抽取第二个亲本，各位点独立地从两个亲本之一继承，即位点之间自由重组；然后在随机位点上加入新突变。一个突变在全群体中固定后即被记录并移除，因为它不再影响个体之间的相对适合度。同一函数也用于第 3 节的有利突变。全部运行约需 1 分钟。

```python
import numpy as np

def evolve(N, U, s, sex, T=10_000, burn=1_000, W=64, seed=1):
    """Haploid Wright-Fisher population. Each genome is a string of 64*W bits (loci); each mutation
    multiplies fitness by 1 + s. Returns mutations fixed per 1000 generations after the burn-in."""
    rng = np.random.default_rng(seed)
    G = np.zeros((N, W), dtype=np.uint64)
    bit = np.uint64(1) << np.arange(64, dtype=np.uint64)
    fixed = 0
    for t in range(burn + T):
        k = np.bitwise_count(G).sum(axis=1)                 # mutations carried by each genome
        w = (1 + s) ** (k - k.min()); w /= w.sum()          # relative fitness
        P = G[rng.choice(N, N, p=w)]                        # selection and drift
        if sex:                                             # free recombination with a second parent
            Q = G[rng.choice(N, N, p=w)]
            m = rng.integers(0, 2**64, size=(N, W), dtype=np.uint64)
            P = (P & m) | (Q & ~m)                          # each locus comes from either parent
        n = rng.poisson(U, N)                               # new mutations, at random loci
        loc = rng.integers(0, 64 * W, n.sum())
        np.bitwise_or.at(P, (np.repeat(np.arange(N), n), loc // 64), bit[loc % 64])
        f = np.bitwise_and.reduce(P, axis=0)                # loci fixed in the whole population
        fixed += int(np.bitwise_count(f).sum()) if t >= burn else 0
        G = P & ~f                                          # drop fixed mutations: relative fitness is unchanged
    return 1000 * fixed / T

N = 1000
print("Muller's ratchet, s = -0.05")
for U in (0.15, 0.25, 0.35):
    print(f"U = {U}: n0 = {N * np.exp(-U / 0.05):4.1f}  asexual {evolve(N, U, -0.05, False, W=16):5.1f}"
          f"  sexual {evolve(N, U, -0.05, True, W=16):5.1f}")
print("Fisher-Muller, s = 0.05")
u = (1 - np.exp(-0.1)) / (1 - np.exp(-0.1 * N))               # fixation probability of one new mutation
for Ub in (1e-4, 1e-3, 1e-2):
    print(f"N*Ub = {N * Ub:g}: no interference {1000 * N * Ub * u:5.1f}  asexual {evolve(N, Ub, 0.05, False):5.1f}"
          f"  sexual {evolve(N, Ub, 0.05, True):5.1f}")
# Muller's ratchet, s = -0.05
# U = 0.15: n0 = 49.8  asexual   3.4  sexual   0.0
# U = 0.25: n0 =  6.7  asexual  20.2  sexual   0.0
# U = 0.35: n0 =  0.9  asexual  47.4  sexual   0.0
# Fisher-Muller, s = 0.05
# N*Ub = 0.1: no interference   9.5  asexual   5.7  sexual   9.2
# N*Ub = 1: no interference  95.2  asexual  19.7  sexual  89.5
# N*Ub = 10: no interference 951.6  asexual  76.8  sexual 794.7
```

**表 1** 无性与有性群体每 1000 代固定的有害突变数（$N = 1000$，$s = 0.05$；预热 1000 代后统计 10 000 代；代码验算）

| $U$ | $U/s$ | $n_0$ | 无性 | 有性 |
|---|---|---|---|---|
| 0.15 | 3 | 49.8 | 3.4 | 0 |
| 0.25 | 5 | 6.7 | 20.2 | 0 |
| 0.35 | 7 | 0.9 | 47.4 | 0 |

在无性群体中，三组参数下棘轮都在转动，速度随 $n_0$ 的减小而急剧增加：$n_0 \approx 50$ 时约每 290 代转一齿，$n_0 \approx 1$ 时约每 21 代一齿。另一个只记录各个体突变数的独立程序给出的最少突变类上移速度，与表中的固定速度一致（代码验算）。$U = 0.25$ 时，无性群体的适合度每 1000 代下降为原来的 $0.95^{20.2} \approx 0.36$（练习 1）。在自由重组的有性群体中，没有一个有害突变固定：丢失的最少突变类可以由两个在不同位点上各带突变的基因组重组而再生，而 $Ns = 50$ 时，单个有害突变因漂变而固定的概率可以忽略。

这一机制在不重组的系统中得到了实验检验。Chao（1990）让 RNA 噬菌体 φ6 的 20 个谱系在反复的单个体瓶颈下传代，观察到由棘轮造成的适合度显著下降。不重组的基因组，如 Day 032 第 5 节讨论的线粒体基因组，同样缺少重组这一再生途径。

## 3 Fisher–Muller 加速适应

### 3.1 论证与条件

Fisher（1930）与 Muller（1932）提出了另一种论证：在无性群体中，出现在不同个体中的两个有利突变无法组合到同一个基因组中，除非第二个突变恰好出现在第一个突变携带者的后代中；在有性群体中，重组可以把它们组合起来。这一论证后来称为 **Fisher–Muller 假说**（Fisher–Muller hypothesis）。Crow 与 Kimura（1965）比较了有性与无性系统纳入有利基因组合的速度，认为有性生殖的优势可以很大，这一结论随后引起了争论（见 Felsenstein 1974 的回顾）。

这一效应何时重要，可以用数量级的论证判断。设每个基因组每代的有利突变率为 $U_b$，每个有利突变使适合度乘以 $1 + s$。一个新突变的固定概率为 $u = (1 - e^{-2s})/(1 - e^{-2Ns}) \approx 2s$（Day 053 第 3.2 节的单倍体扩散近似）。逃过早期的随机丢失之后，它的频率近似按 $\mathrm{d}p/\mathrm{d}t = sp(1 - p)$ 增长，从 $1/N$ 升至 $1 - 1/N$ 约需

$$t_{\mathrm{sw}} \approx \frac{2}{s}\ln N$$

代。在一次清除期间，群体中新出现的、本可固定的有利突变的期望数为

$$NU_b \cdot u \cdot t_{\mathrm{sw}} \approx 4NU_b\ln N ,$$

它与 $s$ 无关。若这一数值远小于 1，有利突变一个接一个地出现并扩散，重组与否无关紧要，适应速度都约为每代 $NU_bu$ 次替代。若它接近或大于 1，在无性群体中，出现在不同谱系中的有利突变就会相互竞争；除了恰好出现在正在扩散的谱系中的突变，其余多数终将被排挤掉。Gerrish 与 Lenski（1998）称之为**克隆干扰**（clonal interference），并导出了考虑这种竞争的固定概率；按照他们的理论，最终获胜的有利突变效应更大，固定所需的时间更长。重组能把不同谱系中的有利突变组合到同一遗传背景上，从而解除这种干扰（Coop 讲义第 14 章）。

### 3.2 模拟

用同一程序，取 $N = 1000$、$s = 0.05$，令 $NU_b$ 从 0.1 增至 10（表 2）。

**表 2** 每 1000 代固定的有利突变数（$N = 1000$，$s = 0.05$；预热 1000 代后统计 10 000 代；"无干扰"为 $1000NU_bu$；代码验算）

| $NU_b$ | $4NU_b\ln N$ | 无干扰 | 无性 | 有性 |
|---|---|---|---|---|
| 0.1 | 2.8 | 9.5 | 5.7 | 9.2 |
| 1 | 27.6 | 95.2 | 19.7 | 89.5 |
| 10 | 276 | 951.6 | 76.8 | 794.7 |

无性群体的适应速度依次只有无干扰预期的 60%、21% 与 8%：突变供给增加 100 倍，固定速度只增加约 13 倍。有性群体则接近预期，同样的供给增加使其速度增加约 86 倍。还有两点值得注意。第一，$NU_b = 10$ 时，无性群体每 1000 代仍固定约 77 个突变，远多于依次清除所能容纳的约 3.6 次（$1000/t_{\mathrm{sw}}$），说明许多突变是成批固定的：获胜的克隆在扩散途中又积累了新的有利突变。第二，有性群体在 $NU_b = 10$ 时也比预期低约 17%，而且位点数从 4096 增至 16 384 时这一差距不变（代码验算），可见它不是模拟的人为结果。大量清除同时进行时，个体之间的适合度差异很大，即使位点间自由重组，一个新突变的命运仍部分取决于它恰好出现在什么样的遗传背景上。

实验证据与这一预期相符。Colegrave（2002）以莱茵衣藻（*Chlamydomonas reinhardtii*）为材料，发现有性生殖加快了对新培养条件的适应，这一效应在大群体中明显，在小群体中则较弱。按照 $4NU_b\ln N$ 的判据，Fisher–Muller 效应正应随群体增大而增强。

## 4 重组修饰子

### 4.1 修饰子的逻辑

表 1 与表 2 比较的是有性群体与无性群体。一个群体从重组中受益，并不意味着提高重组率的等位基因会在群体内扩散。设修饰位点上的等位基因 $M$ 只改变其携带者的重组率，本身不影响适合度。它的频率只能通过与受选择位点的关联而改变，也就是搭车（Day 052）：$M$ 的携带者产生更多的重组后代，若这些后代的平均适合度高于被拆散的原有组合，$M$ 就随之上升，反之则下降。

在无限群体中，若各位点的效应相乘、没有上位效应，选择不会在位点之间产生连锁不平衡（练习 3），重组无物可拆，修饰子保持中性。Otto（2009）也强调，有性生殖未必增加变异，而通过有性生殖产生变异往往会降低适合度。因此，修饰子理论的核心问题是：选择、上位效应与漂变共同产生的连锁不平衡是什么符号；重组拆散它之后，后代是变好还是变坏。

### 4.2 上位效应与确定性理论

Barton（1995）建立了重组修饰子的一般模型，表明在确定性模型中，重组可以通过两条途径受到青睐。第一条是短期效应。重组拆散的是选择在过去建立的组合；若上位效应的符号保持不变，被拆散的恰是当前受偏好的组合，后代的平均适合度下降。只有上位效应频繁改变符号（约每 2–5 代一次）时，短期效应才对重组有利。第二条是长期效应，来自定向选择与上位效应的相互作用。若有利等位基因之间存在负上位效应，即联合效应小于各自效应之积，选择会在它们之间产生负的连锁不平衡，使有利等位基因分散在不同的基因组上，降低适合度的遗传方差（练习 3）。重组解除这种关联，增加方差，加快对选择的响应；提高重组率的等位基因则随它产生的更适合的组合一起上升。只有当负上位效应足够弱、短期代价不太大时，长期效应才占优势。

Kondrashov（1988）的**突变确定性假说**（mutational deterministic hypothesis）把这一逻辑用于有害突变：若每个基因组每代的有害突变率大于 1，有性群体中对有害突变的选择更有效，这可能正是有性生殖得以进化的原因。Keightley 与 Eyre-Walker（2000）指出，有性生殖要借此获得优势，每个二倍体基因组每代的有害突变率需超过 1，而且突变之间存在协同作用（协同上位，Day 034 第 3.3 节）；在世代短的物种中，这一突变率预计远低于 1，作者据此认为，有性生殖并不主要依靠清除有害突变来维持。

### 4.3 漂变与 Hill–Robertson 理论

Day 053 第 3.2 节说明，有限群体中的漂变会在受选择位点之间产生随机的连锁不平衡。平均而言，这种连锁不平衡是负的：有利等位基因恰好聚在一起的正关联很快被选择推向固定而消失，有利等位基因分处不同基因组的负关联则削弱选择，存续得更久。重组拆散负关联，增加适合度的方差，提高重组率的修饰子由此与更适合的基因型相关联。

一系列模型把 Felsenstein（1974）的结论推进到修饰子的层次。Otto 与 Barton（1997）发现，提高重组率的等位基因即使本身中性，固定概率也会增加；这种选择在连锁紧密或许多位点同时受定向选择时最为可观。Barton 与 Otto（2005）表明，有限群体中连锁不平衡的随机波动有利于提高重组率，这一结论既不需要上位效应，也不需要初始的连锁不平衡；位点间连锁紧密、有利等位基因从低频升至高频、群体较小时，对修饰子的选择最强。Keightley 与 Otto（2006）则表明，许多位点上反复出现的有害突变之间的 Hill–Robertson 干扰，不论上位效应如何，都有利于提高重组率的修饰子：重组拆散有害突变之间的负连锁不平衡，增加遗传方差，改善有限群体对选择的响应。

与第 4.2 节相比，这一路线不需要特定符号与大小的上位效应，但其强度依赖群体大小、连锁的紧密程度与受选择位点的数目。哪一类机制在自然群体中起主要作用，至今仍有争议；Otto（2009）仍把有性生殖的进化称为一个谜（enigma）。

## 5 案例研究：有性生殖与分子进化的动态

**问题** 有性生殖能否加快适应？若能，它在基因组层面改变了什么？此前的实验虽已表明有性生殖可以加快适应，但只测量了表型，看不到其背后突变的动态。

**方法** McDonald、Rice 与 Desai（2016）用酿酒酵母（*Saccharomyces cerevisiae*）进行实验进化，比较多个重复的有性群体与无性群体。在约 1000 代的适应过程中，有性群体经历了 11 轮有性生殖。作者测定了从各群体分离的多个克隆的适合度，并每隔 90 代对 4 个有性群体与 4 个无性群体的全群体样本测序，鉴定正在分离的突变，追踪它们的频率随时间的变化。

**结果** 有性群体的适应显著快于无性对照。无性群体表现出搭车与克隆干扰的特征：同一遗传背景上功能互不相关的一组突变作为"克隆群"（clonal cohort）同步升降，明显有害的突变也能借连锁搭车固定；在有性群体中，重组阻止了这类有害突变的固定。作者认为，有性生殖减少了克隆干扰，并改变了被自然选择固定的突变类型，因为它使选择能更有效地把有利突变与有害突变区分开。

**意义** 第一，实验在同一系统中直接看到了第 2–3 节的两类过程：有利突变之间的竞争，以及有害突变因与有利突变连锁而搭车固定。后者与 Muller 棘轮同属 Hill–Robertson 干扰：在不重组的背景上，选择不能把同一个基因组中的有利成分与有害成分分开。第二，这些机制都不需要特定的上位效应，与 Felsenstein（1974）的结论一致。第三，实验回答的是第 1.1 节的第一个问题，即有性与无性群体的比较，而不是修饰子能否扩散；后者需要在同一群体中让重组率不同的等位基因相互竞争。第四，实验群体在实验室条件下快速适应，很可能处于有利突变供给充足、Fisher–Muller 效应最显著的区域（表 2）。在接近平衡、适应缓慢的自然群体中，这一效应可能小得多，而且实验没有计入有性生殖的代价（Day 148）。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必看 | [Yale EEB 122](https://oyc.yale.edu/ecology-and-evolutionary-biology/eeb-122) 第 9 讲 *The Evolution of Sex* | 约 50 分钟；本讲涉及其中关于加快有利突变扩散、加速清除有害突变的解释，代价与生态学解释留待 Day 148 |
| 必读 | Coop，*Population and Quantitative Genetics*：[第 14 章 Interaction of Multiple Selected Loci](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/14%3A_Interaction_of_Multiple_Selected_Loci) | 克隆干扰与重组的作用，与第 3 节对照，约 10 分钟 |
| 精读 | Felsenstein（1974）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213231) | 经典文献；有限与无限群体模型的分歧，与第 1.2 节对照，约 20 分钟 |
| 选读 | McDonald et al.（2016）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855304) | 第 5 节的案例研究；练习 5 |
| 选读 | Otto & Barton（1997）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1208206) | 重组修饰子的随机理论；第 4.3 节 |
| 选读 | Otto（2009）：[作者主页全文](https://www.zoology.ubc.ca/~otto/Reprints/Otto2009.pdf) | 评述有性生殖与变异的关系；第 4 节 |

## 思考与练习

1. **（计算）** Muller 棘轮。(a) 计算表 1 中三组参数的 $n_0$；再取 $U = 0.1$、$s = 0.01$（练习假设），计算 $N = 10^{4}$ 与 $N = 10^{6}$ 时的 $n_0$。(b) 依据表 1，三种情形下无性群体的适合度每 1000 代各下降为原来的多少？平均每隔多少代转一齿？(c) 三种情形下两类群体在平衡时的平均适合度是多少？为什么二者起初相同，却只有无性群体的适合度持续下降？(d) 用固定概率 $u = (1 - e^{-2s'})/(1 - e^{-2Ns'})$（$s' = -0.05$，$N = 1000$）说明，有性群体为什么几乎不会固定有害突变；无性群体中的突变又是怎样固定的？
2. **（推导与计算）** Fisher–Muller 效应。(a) 由 $\mathrm{d}p/\mathrm{d}t = sp(1 - p)$ 推导 $t_{\mathrm{sw}} \approx (2/s)\ln N$，并计算 $N = 1000$、$s = 0.05$ 时的数值。(b) 对表 2 的三行计算 $NU_bu\,t_{\mathrm{sw}}$，并与 $4NU_b\ln N$ 比较。(c) 计算表 2 中无性与有性群体的固定速度占无干扰预期的比例。(d) 设 $U_b = 10^{-8}$（练习假设），分别计算 $N = 10^{4}$ 与 $N = 10^{9}$ 时的 $4NU_b\ln N$，并判断 Fisher–Muller 效应在哪种群体中重要。
3. **（推导与计算）** 上位效应与连锁不平衡。考虑单倍体两位点模型，四种单倍型的适合度为 $w_{ab} = 1$、$w_{Ab} = w_{aB} = 1 + s$、$w_{AB} = (1 + s)^{2}(1 + e)$，其中 $e$ 度量上位效应。(a) 证明：若 $e = 0$ 且选择前 $D = 0$，选择后仍有 $D = 0$。(b) 取 $s = 0.1$，从 $p_A = p_B = 0.5$、$D = 0$ 出发，计算 $e = -0.05$ 与 $e = 0.05$ 时一轮选择后的 $D$。(c) 记一个基因组中有利等位基因的数目为 $X$，证明 $\mathrm{Var}(X) = p_Aq_A + p_Bq_B + 2D$（$q = 1 - p$），并计算 (b) 中两种情形下 $\mathrm{Var}(X)$ 与 $D = 0$ 时之比。(d) 以 (b) 中 $e = -0.05$ 的情形为例，比较一对 $AB$ 与 $ab$ 和一对 $Ab$ 与 $aB$ 的平均适合度，并结合第 4.2 节解释：为什么重组在短期内降低后代的平均适合度，却可能在长期内受到青睐。
4. **（概念）** 群体与等位基因。(a) 为什么 Felsenstein（1974）认为，只有含有有限群体效应的模型才能找到重组的优势？在无限群体的确定性模型中，什么条件下仍可能存在对重组的选择？(b) 表 2 显示有性群体适应得更快。为什么这不足以说明提高重组率的等位基因会在群体内扩散？修饰子的频率只能通过什么途径改变？(c) 比较第 4.2 节与第 4.3 节两类理论各自需要的条件，并说明群体大小对二者的影响有何不同。
5. **（文献评论）** (a) 在 McDonald 等（2016）的结果中，哪些观察对应 Fisher–Muller 效应，哪些对应有害突变的搭车？为什么说后者与 Muller 棘轮同源？(b) 这一实验回答的是第 1.1 节的哪一个问题？若要检验修饰子理论，应当如何设计实验？(c) Keightley 与 Eyre-Walker（2000）的论证对突变确定性假说意味着什么？它是否同样削弱第 4.3 节的理论？

<details><summary>答案要点</summary>

1. (a) 表 1 的三组参数依次为 49.8、6.74 与 0.91。$U/s = 10$ 时，$N = 10^{4}$ 给出 0.45，$N = 10^{6}$ 也只有 45.4（代码验算）：$U/s$ 较大时，即使群体很大，最少突变类也很小。(b) 依次为 $0.95^{3.4} \approx 0.84$、$0.95^{20.2} \approx 0.36$ 与 $0.95^{47.4} \approx 0.088$；平均约每 294、50 与 21 代转一齿。(c) 都是 $e^{-U}$，依次为 0.861、0.779 与 0.705。对无性群体，这是相对于最少突变类而言的，$\bar w = w_0e^{-U}$；对重组的群体，它由 Haldane–Muller 原理给出。无性群体每转一齿，$w_0$ 乘以 0.95，而分布的形状不变，平均适合度随之下降；重组的群体可以不断重新产生低负荷的基因型，平均适合度停留在 $e^{-U}$。(d) $u = (e^{0.1} - 1)/(e^{100} - 1) \approx 3.9 \times 10^{-45}$；$U = 0.25$ 时每代产生 250 个新突变，每代期望的固定数约为 $10^{-42}$，可以忽略（代码验算）。无性群体中的突变不是逐个因漂变而固定的：最少突变类丢失之后，所有个体都携带这些突变，它们作为所在背景的一部分随之固定。
2. (a) 分离变量得 $\ln[p/(1 - p)] = st + C$，于是 $t_{\mathrm{sw}} = (1/s)\{\ln[(1 - 1/N)/(1/N)] - \ln[(1/N)/(1 - 1/N)]\} = (2/s)\ln(N - 1) \approx (2/s)\ln N$；数值为 276 代。(b) $u = 0.0952$，$NU_bu\,t_{\mathrm{sw}}$ 依次为 2.63、26.3 与 263，$4NU_b\ln N$ 依次为 2.76、27.6 与 276；后者用了 $u \approx 2s$，略为偏高。(c) 无性群体依次为 0.60、0.21 与 0.081，有性群体依次为 0.97、0.94 与 0.84（代码验算）。(d) 分别约为 0.0037 与 829。前者中有利突变依次清除，重组与否几乎没有差别；后者中克隆干扰极为严重，Fisher–Muller 效应可能很大。
3. (a) 选择后 $x'_{ij} = x_iy_jw_iv_j/\bar w$，其中 $x_i$、$y_j$ 为两个位点的等位基因频率，$w_i$、$v_j$ 为各自的适合度因子；$\bar w$ 也可分解为两个位点的平均适合度之积，于是 $x'_{ij}$ 仍是两个边际频率之积，$D = 0$。(b) $e = -0.05$ 时 $D = -0.00320$，$e = 0.05$ 时 $D = 0.00303$（代码验算）：选择产生的连锁不平衡与上位效应同号。(c) 记 $X = X_A + X_B$，其中 $X_A$、$X_B$ 为两个位点上是否携带有利等位基因的示性变量，则 $\mathrm{Var}(X) = \mathrm{Var}(X_A) + \mathrm{Var}(X_B) + 2\,\mathrm{Cov}(X_A, X_B)$，其中 $\mathrm{Var}(X_A) = p_Aq_A$，$\mathrm{Cov}(X_A, X_B) = p_{AB} - p_Ap_B = D$。两种情形下的比值分别为 0.987 与 1.012（代码验算）。(d) 一对 $AB$ 与 $ab$ 的平均适合度为 $[(1.1)^{2}(0.95) + 1]/2 \approx 1.075$，低于一对 $Ab$ 与 $aB$ 的 1.1（代码验算）。负的 $D$ 意味着 $Ab$ 与 $aB$ 偏多；重组把它们拆开，使后代向 $AB$ 与 $ab$ 偏移，后代的平均适合度因此下降，这是短期代价。但负的 $D$ 也降低了有利等位基因数目的方差（(c)），使选择响应变慢；重组恢复方差之后，携带高重组等位基因的谱系更可能产生并保留 $AB$，修饰子随这些组合一起上升，这是长期收益。负上位效应足够弱时，长期收益可以超过短期代价（Barton 1995）。
4. (a) 在无限群体中，若没有上位效应，选择不产生连锁不平衡，重组无从起作用。漂变是有限群体中连锁不平衡的普遍来源，而且平均为负，重组的好处正来自消除它。在无限群体的确定性模型中，只有上位效应才能产生连锁不平衡：定向选择下的弱负上位效应，或频繁改变符号的上位效应（Barton 1995）。(b) 表 2 比较的是两个群体，属于群体层面的好处。修饰子本身不影响适合度，它的频率只能通过与受选择位点的关联（搭车）改变；只有当它产生的重组后代恰好更适合，而且关联维持得足够久时，它才会上升。修饰子与受选择位点之间的关联会被重组迅速打散；Otto 与 Barton（1997）也发现，只有在连锁紧密或许多位点同时受定向选择时，对修饰子的选择才可观。(c) 确定性理论需要特定的上位效应，突变确定性假说还需要很高的有害突变率；它不依赖漂变，因此原则上不随群体增大而减弱。Hill–Robertson 理论不需要特定的上位效应，但需要漂变与连锁共同作用；Barton 与 Otto（2005）发现群体较小、连锁紧密时对修饰子的选择最强。
5. (a) 有性群体适应更快、无性群体中出现相互竞争的克隆群，对应 Fisher–Muller 效应与克隆干扰；明显有害的突变在适应中的无性群体里搭车固定，而重组阻止了这种固定，对应有害突变的搭车。二者同源：没有重组时，选择只能作用于整个基因组。在棘轮中，最好的背景因漂变丢失；在这里，有害突变恰好位于一个有利的背景上而被带向固定。两者都是同一基因组中受选择位点之间的干扰。(b) 第一个问题，即群体之间的比较。要检验修饰子理论，可以在同一群体中混合仅在重组率（或有性生殖频率）上不同的品系，追踪其频率，并在不同的群体大小与突变供给下重复，以比较 Hill–Robertson 理论与上位效应理论的预测。(c) 若世代短的物种的有害突变率远低于 1，突变确定性假说就不能作为有性生殖普遍维持的解释，至多适用于突变率高的物种。第 4.3 节的理论不要求有害突变率大于 1，也不要求协同上位，因此不受这一论证的同等削弱；不过，它在大型自然群体中的强度仍需经验检验。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| Muller 棘轮 | Muller's ratchet | 无性或不重组的群体中，最少突变类因漂变丢失而不能经重组再生，有害突变由此不可逆地积累的过程 |
| 最少突变类 | least-loaded class | 群体中携带有害突变最少的一类个体；单倍体无性群体平衡时其个体数约为 n₀ = N·exp(−U/s)，是决定棘轮速度的关键参数 |
| Fisher–Muller 假说 | Fisher–Muller hypothesis | 重组能把出现在不同个体中的有利突变组合到同一基因组中，从而加快适应的假说 |
| 克隆干扰 | clonal interference | 无性群体中出现在不同谱系的有利突变相互竞争，降低彼此的固定概率并减慢适应的现象 |
| 重组修饰子 | recombination modifier | 改变重组率而本身不直接影响适合度的等位基因；只能通过与受选择位点的关联（搭车）而改变频率 |
| 突变确定性假说 | mutational deterministic hypothesis | Kondrashov 的假说：若每个基因组每代的有害突变率大于 1，且有害突变之间存在协同上位，有性群体能更有效地清除有害突变，有性生殖由此得以维持 |

## 参考文献

- Barton, N. H. (1995). A general model for the evolution of recombination. *Genetical Research, 65*(2), 123–144. https://doi.org/10.1017/S0016672300033140
- Barton, N. H., & Otto, S. P. (2005). Evolution of recombination due to random drift. *Genetics, 169*(4), 2353–2370. https://doi.org/10.1534/genetics.104.032821
- Chao, L. (1990). Fitness of RNA virus decreased by Muller's ratchet. *Nature, 348*(6300), 454–455. https://doi.org/10.1038/348454a0
- Colegrave, N. (2002). Sex releases the speed limit on evolution. *Nature, 420*(6916), 664–666. https://doi.org/10.1038/nature01191
- Crow, J. F., & Kimura, M. (1965). Evolution in sexual and asexual populations. *The American Naturalist, 99*(909), 439–450. https://doi.org/10.1086/282389
- Felsenstein, J. (1974). The evolutionary advantage of recombination. *Genetics, 78*(2), 737–756. https://doi.org/10.1093/genetics/78.2.737 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213231)］
- Fisher, R. A. (1930). *The genetical theory of natural selection*. Clarendon Press.
- Gerrish, P. J., & Lenski, R. E. (1998). The fate of competing beneficial mutations in an asexual population. *Genetica, 102/103*, 127–144. https://doi.org/10.1023/A:1017067816551
- Haigh, J. (1978). The accumulation of deleterious genes in a population—Muller's ratchet. *Theoretical Population Biology, 14*(2), 251–267. https://doi.org/10.1016/0040-5809(78)90027-8
- Keightley, P. D., & Eyre-Walker, A. (2000). Deleterious mutations and the evolution of sex. *Science, 290*(5490), 331–333.（DOI 未核实）
- Keightley, P. D., & Otto, S. P. (2006). Interference among deleterious mutations favours sex and recombination in finite populations. *Nature, 443*(7107), 89–92. https://doi.org/10.1038/nature05049
- Kondrashov, A. S. (1988). Deleterious mutations and the evolution of sexual reproduction. *Nature, 336*(6198), 435–440. https://doi.org/10.1038/336435a0
- McDonald, M. J., Rice, D. P., & Desai, M. M. (2016). Sex speeds adaptation by altering the dynamics of molecular evolution. *Nature, 531*(7593), 233–236. https://doi.org/10.1038/nature17143 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855304)］
- Muller, H. J. (1932). Some genetic aspects of sex. *The American Naturalist, 66*(703), 118–138. https://doi.org/10.1086/280418
- Muller, H. J. (1964). The relation of recombination to mutational advance. *Mutation Research, 1*(1), 2–9. https://doi.org/10.1016/0027-5107(64)90047-8
- Otto, S. P. (2009). The evolutionary enigma of sex. *The American Naturalist, 174*(S1), S1–S14. https://doi.org/10.1086/599084 ［[作者主页全文](https://www.zoology.ubc.ca/~otto/Reprints/Otto2009.pdf)］
- Otto, S. P., & Barton, N. H. (1997). The evolution of recombination: Removing the limits to natural selection. *Genetics, 147*(2), 879–906. https://doi.org/10.1093/genetics/147.2.879 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1208206)］
- Otto, S. P., & Lenormand, T. (2002). Resolving the paradox of sex and recombination. *Nature Reviews Genetics, 3*(4), 252–261. https://doi.org/10.1038/nrg761

**网络资源**（访问日期 2026-12-27）

- Stearns, S. C. (2009). *EEB 122: Principles of evolution, ecology and behavior* [Video lectures]. Open Yale Courses. https://oyc.yale.edu/ecology-and-evolutionary-biology/eeb-122
- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 14 Interaction of multiple selected loci. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/14%3A_Interaction_of_Multiple_Selected_Loci

---

**上一讲** [Day 054 · Lewontin 悖论](day054-lewontins-paradox.md) ｜ **下一讲** [Day 056 · 第 8 周复盘：中性理论、近中性理论与连锁选择](day056-week08-review.md)
