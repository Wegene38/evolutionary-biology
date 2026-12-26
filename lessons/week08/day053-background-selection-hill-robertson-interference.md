# Day 053 · 背景选择与 Hill–Robertson 干扰

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 中性理论、近中性理论与连锁选择 ｜ **发布日期** 2026-12-25 ｜ **建议用时** 约 110 分钟（讲义 35′ · 主读 40′ · 练习 35′）
> **主读** Coop 讲义第 13 章 *The Effects of Linked Selection*；Charlesworth, Morgan & Charlesworth（1993）*The effect of deleterious mutations on neutral molecular variation*
> **关键词** background selection · mutation-free class · B value · B map · long-term contribution · Hill–Robertson interference · linked selection · efficacy of selection · diversity–recombination correlation · Muller's ratchet

## 学习目标

完成本讲后，应能够：

1. 说明背景选择的含义，并解释在不重组的区域中，中性多样性为何按无突变类的频率 $f_0 = \exp[-U/(2hs)]$ 降低；
2. 写出单个受选择位点与连续区域的 B 值公式，说明在重组较多的区域中 B 主要取决于有害突变率与图距之比、而对选择系数不敏感，并用模拟检验这些公式；
3. 解释 Hill–Robertson 干扰的机制，用两位点模拟说明干扰的强弱如何取决于重组率与两个位点的效应之比，并把选择清除与背景选择看作它的特例；
4. 计算连锁选择对弱选择突变固定概率的影响，回答 Day 051 留下的问题：连锁选择降低中性多样性的程度，与它降低选择效率的程度是否相同；
5. 比较背景选择与选择清除对位点频谱与种间分化的不同预测，并评价基于 B 图的研究。

---

## 1 背景选择

### 1.1 多样性与重组率的相关

Day 052 第 4 节由循环清除导出了多样性随局部重组率升高的关系，而这一关系最先是在数据中看到的。Begun 与 Aquadro（1992）发现，在黑腹果蝇（*Drosophila melanogaster*）中，基因座的 DNA 多态水平与局部重组率正相关，而这些基因座与拟果蝇（*D. simulans*）之间的分化与重组率并不相关。中性替代速率等于突变率（Day 050），分化不随重组率变化，说明这一相关不能用突变率或功能约束的差异来解释。作者把它归因于有利突变周围的搭车，认为搭车可能是自然界遗传变异水平的一个主要约束。Day 056 将精读这篇论文。

一年后，Charlesworth、Morgan 与 Charlesworth（1993）提出了另一种解释：净化选择清除由反复突变维持的有害等位基因时（Day 034），也会降低连锁中性位点上的变异。这一过程称为**背景选择**（background selection, BGS）。他们的模拟显示，这一效应随重组率或异交率的升高而迅速减弱，因而可能部分解释果蝇常染色体着丝粒附近等低重组区以及高度自交植物中多样性偏低的现象。背景选择不需要有利突变，只需要不断产生的有害突变。它与选择清除被视为**连锁选择**（linked selection）的两种主要形式。

### 1.2 无突变类

先看最极端的情形：一段完全不重组的区域。沿用 Day 034 的记号：每个有害突变在杂合子中使适合度乘以 $1 - hs$，各突变的效应相乘；$U$ 为这一区域中每个二倍体每代新产生的有害突变数。从配子的角度看，每个配子每代新增约 $U/2$ 个突变，每个突变每代约有 $hs$ 的比例被淘汰。由 Day 034 第 3.3 节，平衡时配子携带的突变数近似服从均值为 $U/(2hs)$ 的泊松分布，于是不携带有害突变的配子，即**无突变类**（mutation-free class），其频率为

$$f_0 = \exp\Big(-\frac{U}{2hs}\Big).$$

Charlesworth 等（1993）的关键论点是：在大群体中，一个新的中性变异只有在不携带有害等位基因的配子中才能长期存留。不重组时，携带 $k \ge 1$ 个有害突变的染色体，其后代至少携带同样多的突变（忽略回复突变），终将被选择淘汰；只有无突变类能无限期地延续。逆时间看，中性位点的谱系在足够久远的过去都追溯到无突变类，于是 $\pi \approx 4Nf_0\mu$，有效群体大小被乘以 $f_0$。例如 $hs = 0.01$ 时，$U = 0.02$ 给出 $f_0 \approx 0.37$，$U = 0.1$ 给出 $f_0 \approx 0.0067$。

这一近似要求无突变类足够大，选择能可靠地维持它，即 $Nf_0hs \gg 1$；否则无突变类可能因漂变而丢失，突变最少的一类随之上移，这就是 **Muller 棘轮**（Muller's ratchet），留待 Day 055 讨论。

## 2 B 值

### 2.1 单个受选择位点

重组使中性位点能从携带有害突变的染色体上逃逸。设中性位点与第 $i$ 个受选择位点之间的重组率为 $r_i$，该位点每个配子每代的有害突变率为 $u_i$。Hudson 与 Kaplan（1995）以及 Nordborg、Charlesworth 与 Charlesworth（1996）给出的近似为

$$B = \frac{\pi}{\pi_0} = \exp\Big(-\sum_i \frac{u_i\,hs}{\big[hs + r_i(1 - hs)\big]^{2}}\Big),$$

其中 $\pi_0$ 为没有连锁选择时的中性多样性。**B 值**（B value）也就是局部有效群体大小与 $N_e$ 之比。各 $r_i = 0$ 时，指数为 $\sum_i u_i/hs = U/(2hs)$，B 回到 $f_0$。

这一公式的结构可以用启发式的论证理解。Day 031 第 3.2 节说明，子代数的方差会降低有效群体大小；连锁选择的作用类似，只是方差来自许多代的累积。把一个等位基因在遥远未来留下的后代数相对于平均值的期望称为它的**长期贡献**（long-term contribution）。若中性等位基因所在的染色体在第 $i$ 个位点上携带有害等位基因，二者连锁期间，其后代数每代期望乘以 $1 - hs$；每代又有概率 $r_i$ 重组到一条普通的染色体上，此后的期望贡献回到平均水平。于是长期贡献约为 $v = r_i/(hs + r_i)$，比平均值低 $hs/(hs + r_i)$。这类染色体约占 $u_i/hs$（Day 034），长期贡献的方差因而约为 $V_i = (u_i/hs)(1 - v)^{2} = u_i hs/(hs + r_i)^{2}$。有效群体大小近似乘以 $1/(1 + V_i) \approx e^{-V_i}$，正是上式中的一项。

单项的形式也给出背景选择的作用范围：与 $r_i = 0$ 相比，贡献按 $[hs/(hs + r_i)]^{2}$ 衰减，在 $r_i = hs$ 处降为四分之一。取 $hs = 0.01$、每碱基每代重组率 $10^{-8}$，这相当于约 1 Mb，比 Day 052 中 $s = 0.01$ 的清除半宽（33 kb）宽得多；但每个位点上有害等位基因的频率 $u_i/hs$ 极小。背景选择是大量位点的微小效应在宽广区域内的累积。

### 2.2 区域与染色体

把受选择位点看作沿遗传图连续分布。设图距为 $R$（摩尔根）的一段区域中，每个二倍体每代共产生 $U$ 个有害突变；取重组率等于图距，并略去 $1 - hs$ 中的 $hs$。积分得到中性位点位于区域中央与端点时的 B 值（练习 1）：

$$B_{\mathrm{mid}} = \exp\Big(-\frac{U}{2hs + R}\Big), \qquad B_{\mathrm{end}} = \exp\Big(-\frac{U}{2hs + 2R}\Big).$$

由此有三点推论。第一，$R \to 0$ 时二者都回到 $f_0$。第二，$R \gg 2hs$ 时 $B_{\mathrm{mid}} \approx e^{-U/R}$，只取决于单位图距上的有害突变率，几乎与 $hs$ 无关：$hs$ 越小，有害等位基因的频率越高，对紧密连锁位点的影响越强，但影响所及的图距（约为 $hs$）也越窄，单项对图距的积分恰为 $u_i$。因此预测 B 并不需要准确知道选择系数，只要它不至于小到使漂变占优（第 3.3 节）。第三，端点处的指数只有中央的一半，因为中性位点只有一侧存在受选择位点。Nordborg 等（1996）同样指出，染色体最末端的位点受背景选择的影响较小。他们还认为，在染色体少、遗传图短的生物（如果蝇）中，背景选择可以使总体多样性大幅降低；在重组较多的物种（如哺乳动物）中，不太可能出现很大的总体效应，但低重组区的局部降低可能被检测到。

### 2.3 模拟检验

下面的程序检验第 2.1 节的公式。为简化，模拟单倍体群体：携带 $k$ 个有害突变的个体适合度为 $(1 - t)^{k}$，每代每个受选择位点以概率 $u/L$ 新增一个突变。$t$ 与 $u$ 对应二倍体中的 $hs$ 与 $U/2$，无突变类的频率为 $e^{-u/t}$。$L = 20$ 个受选择位点均匀分布在图距 $R$ 上，中性位点位于正中；每个后代由两个按适合度抽取的亲代重组而成，交换服从 Haldane 作图函数（Day 015）。溯祖时间用标记法估计：在某一代给每个个体一个不同的标记，此后每个个体继承其中性位点所来自的亲代的标记，$a$ 代后两个随机个体标记相同的概率即 $\Pr(T_2 \le a)$。由此得到 $\mathrm{E}[T_2]$，除以中性期望 $N$ 即为 B。理论值用第 2.1 节的求和式，$r_i$ 由作图函数从图距换算；最后一列为第 2.2 节的闭式。全部六行约需 6 分钟。

```python
import numpy as np
rng = np.random.default_rng(1)
N, u, t, L = 500, 0.2, 0.1, 20          # haploids; new deleterious mutations per genome per generation;
                                        # fitness (1 - t)^k for k mutations; number of selected loci
REPS = 20                               # independent populations, simulated side by side
row = np.arange(REPS)[:, None]

def pick(w):                            # N parents per population, chosen with probability w / sum(w)
    c = np.cumsum(w, 1)
    c = c / c[:, -1:] + row             # row i lies in (i, i + 1]: one sorted array for searchsorted
    return np.searchsorted(c.ravel(), (rng.random((REPS, N)) + row).ravel()).reshape(REPS, N) - row * N

def B_sim(R, G=12_000, burn=1_500, every=200, horizon=5_000):
    """E[T2]/N at a neutral site in the middle of L selected loci spread evenly over R Morgans."""
    q = (1 - np.exp(-2 * R / L)) / 2    # P(odd number of crossovers) between neighbouring loci (Haldane)
    qh = (1 - np.exp(-R / L)) / 2       # ... between the neutral site and either neighbouring locus
    K = rng.poisson(u / (t * L), (REPS, N, L)).astype(np.int16)   # mutations per locus, near equilibrium
    S, C, runs = np.zeros(horizon + 1), np.zeros(horizon + 1), []
    for g in range(G):
        w = (1 - t) ** K.sum(2)
        p1, p2 = pick(w), pick(w)
        cross = rng.random((REPS, N, L)) < q              # switch of parent between loci j - 1 and j
        h1, h2 = rng.random((2, REPS, N)) < qh            # the two halves around the neutral site
        cross[:, :, L // 2] = h1 ^ h2
        cross[:, :, 0] = False
        from2 = np.logical_xor.accumulate(cross, axis=2)  # True: this locus comes from the second parent
        K = np.where(from2, K[row, p2], K[row, p1]) + (rng.random((REPS, N, L)) < u / L)   # new mutations
        par = np.where(from2[:, :, L // 2 - 1] ^ h1, p2, p1)   # parent of the neutral site
        keep = []
        for g0, lab in runs:            # labels given at g0 are inherited through the neutral site
            lab = lab[row, par]
            a = g - g0
            c = np.bincount((lab + row * N).ravel(), minlength=REPS * N)
            S[a] += (c * (c - 1)).sum() / (N * (N - 1))  # summed over populations: P(T2 <= a)
            C[a] += REPS
            if a < horizon:
                keep.append((g0, lab))
        runs = keep
        if g >= burn and g % every == 0:
            runs.append((g, np.tile(np.arange(N), (REPS, 1))))
    a = C > 0
    return (1 + (1 - S[a] / C[a]).sum()) / N           # E[T2] = sum over a >= 0 of P(T2 > a)

def B_theory(R):                        # exp(-sum u_i t / (t + r_i (1 - t))^2)
    d = np.abs((np.arange(L) + 0.5) / L - 0.5) * R      # map distance to the neutral site
    r = (1 - np.exp(-2 * d)) / 2
    return np.exp(-np.sum(u / L * t / (t + r * (1 - t)) ** 2))

for R in [0, 0.05, 0.1, 0.2, 0.4, 1.0]:
    print(f"R={R:<5} B_sim={B_sim(R):.3f}  B={B_theory(R):.3f}  exp(-u/(t+R/2))={np.exp(-u / (t + R / 2)):.3f}")
# R=0     B_sim=0.153  B=0.135  exp(-u/(t+R/2))=0.135
# R=0.05  B_sim=0.205  B=0.195  exp(-u/(t+R/2))=0.202
# R=0.1   B_sim=0.255  B=0.249  exp(-u/(t+R/2))=0.264
# R=0.2   B_sim=0.339  B=0.340  exp(-u/(t+R/2))=0.368
# R=0.4   B_sim=0.459  B=0.469  exp(-u/(t+R/2))=0.513
# R=1.0   B_sim=0.626  B=0.659  exp(-u/(t+R/2))=0.717
```

**表 1** 背景选择下 B 的模拟值与理论值（单倍体，$N = 500$，$u = 0.2$，$t = 0.1$，$L = 20$；20 个重复群体，各 12 000 代；$f_0 = e^{-2} = 0.135$）

| $R$ | 模拟 | 求和式 | 闭式 |
|---|---|---|---|
| 0 | 0.153 | 0.135 | 0.135 |
| 0.05 | 0.205 | 0.195 | 0.202 |
| 0.1 | 0.255 | 0.249 | 0.264 |
| 0.2 | 0.339 | 0.340 | 0.368 |
| 0.4 | 0.459 | 0.469 | 0.513 |
| 1 | 0.626 | 0.659 | 0.717 |

$R$ 在 0.05–0.4 之间时，模拟值与求和式之差在 0.01 左右或更小。$R = 1$ 时模拟值低 0.03；换用另外四个随机数种子重复，得到 0.641–0.660，五次平均为 0.645，比求和式低约 2%，单次运行的差异大部分来自抽样误差（代码验算）。闭式在 $R$ 较大时明显偏高，因为它把重组率取为图距（按 Haldane 作图函数，较远位点的重组率小于图距），并略去了 $1 - t$ 中的 $t$。$R = 0$ 时模拟值比 $f_0$ 高约 13%：这里 $Nf_0t \approx 6.8$，近似条件并不满足，Muller 棘轮在模拟中转动了数次（模拟结束时平均突变数已从 2 升到约 7.7）。在不重组的模型中把 $N$ 增至 1000 与 2000，模拟值为 0.139 与 0.133，偏差缩小到 3% 以内（代码验算）。

## 3 Hill–Robertson 干扰

### 3.1 两位点模型

若两个连锁位点都受选择，它们也会相互影响。Hill 与 Robertson（1966）研究人工选择的极限时，用计算机模拟考察了两个位点的情形：两个位点对性状的效应都是加性的，位点间没有互作，群体从连锁平衡出发，但大小有限。他们发现，连锁只有在两个位点效应大致相当（相差不超过约两倍）时才显得重要；两个位点的固定概率都在 0.7–0.8 之间时，连锁对选择进展的影响最大。这种连锁位点上的选择相互削弱的现象后来称为 **Hill–Robertson 干扰**（Hill–Robertson interference）或 Hill–Robertson 效应。

### 3.2 干扰的机制

干扰的根源是有限群体中的随机连锁不平衡。设两个位点上各有一个有利等位基因 A 与 B。在有限群体中，它们的拷贝不会恰好按连锁平衡分布，漂变还会不断产生新的随机关联。若 A 恰好较多地位于不携带 B 的染色体上，B 的上升就会把这些染色体连同 A 一起排挤出去。对 A 而言，B 位点上的选择相当于额外的随机扰动，降低了它所经历的有效群体大小；重组能把 A 与 B 组合到同一条染色体上，从而解除干扰（表 2）。

**表 2** 两位点单倍体模型中有利等位基因 A 的固定概率（$N = 200$，$s_A = 0.05$，适合度相乘；A 与 B 各从 10 个随机分配的拷贝出发；每种情形 20 000 次重复，标准误约 0.0035；代码验算）

| $r$ | $s_B = 0$ | $s_B = 0.05$ | $s_B = 0.2$ |
|---|---|---|---|
| 0 | 0.631 | 0.470 | 0.173 |
| 0.005 | 0.631 | 0.571 | 0.241 |
| 0.05 | 0.628 | 0.616 | 0.487 |
| 0.5 | 0.624 | 0.625 | 0.620 |

B 为中性时（第一列），连锁无关紧要，A 的固定概率与单位点扩散近似 $(1 - e^{-2Nsp_0})/(1 - e^{-2Ns}) = 0.632$ 一致。两个位点效应相同时（第二列），完全连锁使 A 与 B 的固定概率都降至 0.47；$r = 0.005$ 即 $Nr = 1$ 时，损失已挽回一半以上。B 的效应为 A 的 4 倍时（第三列），A 受害更深，完全连锁时只有 0.17，$r = 0.05$ 时仍只有 0.49，而 B 的固定概率始终在 0.97–0.98 之间。这时 A 的命运取决于它是否恰好位于 B 的背景上，这正是 Day 052 的搭车，只是搭车者本身也受选择。若两个位点对性状的贡献与选择系数成正比，完全连锁使第二列的总进展降低约 25%，第三列只降低约 10%（练习 4）：效应悬殊时，受害最深的较弱位点对总进展的贡献本来就小，这与 Hill 与 Robertson 的结论一致。

由此看来，选择清除、背景选择与有利突变之间的竞争是同一现象的不同侧面：一个位点上的选择使连锁位点经历额外的随机性，局部有效群体大小因而降低。Charlesworth（2012）的综述也把有害突变对连锁位点的影响视为 Hill–Robertson 效应的一种形式。干扰的强弱取决于选择的强度、受选择位点的密度以及它们之间的重组率。Day 055 将讨论这一效应对重组本身的进化意味着什么。

### 3.3 连锁选择与选择效率

Day 051 第 2.3 节留下一个问题：连锁选择降低中性多样性的程度，与它降低选择效率的程度是否相同？就背景选择而言，有效群体大小按同一因子缩放，但两类后果的大小不同。Charlesworth（1994）分析了与有害突变完全连锁、本身受弱选择的位点，发现背景选择的大多数效应都可以通过把有效群体大小乘以无突变配子的频率来预测：轻微有害突变的固定速率升高，有利突变的固定速率降低。

缩放作用在 $2N_e s$ 上，而固定概率是 $2N_e s$ 的非线性函数（Day 051 第 2.1 节）。取 $N_e = 10^{5}$、$B = 0.2$：中性多样性降为五分之一；$s = -10^{-5}$ 的轻微有害突变，相对固定概率从 0.31 升至 0.81；$s = 10^{-4}$ 的有利突变，从 20 降至约 4.1（练习 3）。对有害突变，$\lvert N_e s\rvert$ 远小于 1 者本来近似中性，远大于 1 者仍被有效清除，处于二者之间者受影响最大；对 $N_eBs \gg 1$ 的有利突变，相对固定概率约为 $2N_eBs$，随 B 成比例下降。因此，在低重组区与不重组的基因组（如 Day 032 第 5 节的线粒体基因组）中，应当看到更多轻微有害的替代与更少的适应性替代。

这一缩放有其适用范围。它假定造成背景选择的有害突变受到足够强的选择，频率近似处于确定性平衡。若大量位点上的突变都只受弱选择，它们彼此也会干扰（表 2 显示效应相近时干扰最强），频率远离平衡而随机波动；Charlesworth（2012）指出，这时它们对连锁中性位点的影响小于背景选择理论的预测。选择清除则不仅改变谱系的时间尺度，还改变其形状（Day 052 第 3.2 节），不能简单地等价为 $N_e$ 的缩放；Day 054 将回到这一点。

## 4 背景选择与选择清除的区分

### 4.1 位点频谱

两种连锁选择都预言多样性在低重组区与功能元件附近降低，区分它们需要其他印记。选择清除刚结束时谱系接近星状，频谱偏向稀有变异（Day 052 第 3.2 节）。而在强选择、$Nf_0hs$ 很大的极限下，背景选择下的中性谱系近似为时间尺度按 B 缩短的 Kingman 溯祖，频谱的形状接近中性。Charlesworth 等（1993）的模拟显示，除非群体大小达到约 $10^{5}$ 或更大，新中性突变丢失前的平均时间与分离位点总数对背景选择的反应都弱于其他统计量。分离位点数降低得较少，意味着在中等大小的群体中频谱会略微偏向稀有变异。Day 052 提到，Braverman 等（1995）发现有些基因座分离位点偏少、频谱却无明显偏斜，简单的搭车模型难以解释；背景选择预期的正是这种格局。

### 4.2 种间分化

背景选择也影响种间分化，但不是通过改变替代速率。来自两个物种的两条序列，其溯祖时间等于分歧时间 $T$ 加上在祖先群体中的溯祖时间，后者的期望约为 $2N_{\mathrm{anc}}B$ 代（Day 046），其中 $N_{\mathrm{anc}}$ 为祖先群体大小。于是

$$d = 2\mu\,(T + 2N_{\mathrm{anc}}B).$$

B 较低的区域，祖先多态贡献的分化较少；$T$ 与 $2N_{\mathrm{anc}}$ 同一量级时，这一效应清晰可见（练习 5）。忽略它，就可能把分化沿基因组的变化误读为突变率的变化，或物种形成的复杂历史。

## 5 案例研究：人类基因组的 B 图

**问题** 人类与黑猩猩之间的中性分化、以及人类群体内的多样性，都沿基因组变化很大。这些变化来自突变率的差异、复杂的物种形成历史，还是连锁选择？若是后者，连锁选择使人类的中性多样性降低了多少？

**方法** McVicker、Gordon、Davis 与 Green（2009）不依赖基因注释，而用胎盘哺乳动物间的序列保守性把基因组分为受长期净化选择的保守片段与推定中性的片段。按照背景选择模型，每个中性位点的 B 值综合了局部重组率与周围保守片段的密度，全基因组的 B 值构成 **B 图**（B map）。作者比较了离保守片段远近不同的中性位点上的人类多态与人类–黑猩猩分化（后者包含祖先群体的多态，第 4.2 节）。参数以人类与黑猩猩在 24 万代前分歧为标定，改用其他标定只会使所有数值乘以同一常数。

**结果** 在保守片段附近，人类与祖先人科群体的中性多样性都明显降低。按模型估计，选择使全基因组平均的中性多样性在常染色体上降低了 19%–26%，在 X 染色体上降低了 12%–40%；外显子中的保守片段（包括蛋白编码区与非翻译区）所受的平均选择远强于非外显子的保守片段。作者认为，总体趋势与祖先群体中的背景选择或搭车大体相符，人类–黑猩猩分化沿基因组的巨大变化可以由长期选择而非复杂的物种形成情景解释。

**意义** 第一，B 图把第 2 节的理论变成逐个位点的预测，可用于挑选受连锁选择影响较小的区域推断人口历史，或作为检验选择时的协变量。第二，背景选择在祖先群体中同样起作用，并通过祖先多态改变种间分化（练习 5）；Day 046 第 4 节案例中基因附近不完全谱系分选较少，也可以用这一机制理解。第三，结论依赖于模型：作者没有区分背景选择与搭车，参数依赖于标定，"中性"片段中也可能含有未识别的受约束位点。第四，Nordborg 等（1996）曾认为哺乳动物中不太可能出现很大的总体效应，而这一估计说明，即使在人类中，连锁选择的总体效应也不可忽视。后续的 Murphy、Elyashiv、Amster 与 Sella（2022）用千人基因组计划的常染色体数据拟合清除与背景选择的联合模型：控制突变率的变化后，单独的背景选择模型可解释兆碱基尺度上多样性方差的约 60%，加入清除并不改善拟合。但 Day 052 第 5 节也提到，另一项研究在校正背景选择后，仍在氨基酸替换附近发现了适应性替换的信号；人类中连锁选择以哪种方式为主仍有争论。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 13 章 The Effects of Linked Selection](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/13%3A_The_Effects_of_Linked_Selection) | 重读本章关于连锁选择降低中性多样性的论证，与第 1–2 节对照，约 20 分钟 |
| 精读 | Charlesworth, Morgan & Charlesworth（1993）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205596) | 背景选择的提出；对照第 1.2 与 4.1 节，约 30 分钟 |
| 选读 | Hudson & Kaplan（1995）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1206891) | 有重组时的背景选择；第 2 节与练习 1 |
| 选读 | Charlesworth（2012）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3249359) | 有害突变对连锁位点影响的综述；第 3 节 |
| 选读 | McVicker et al.（2009）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669884) | 第 5 节的案例研究；练习 5 |
| 选读 | Murphy et al.（2022）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10299832) | 人类多样性的背景选择与清除联合模型；第 5 节 |

## 思考与练习

1. **（推导）** 区域的 B 值。(a) 设长度为 $R$ 的区域中，每个配子每单位图距的有害突变率为 $U/(2R)$，取重组率等于图距 $x$，并略去 $1 - hs$ 中的 $hs$。由第 2.1 节的单项对 $x$ 积分，证明中性位点位于区域端点时 $B_{\mathrm{end}} = \exp[-U/(2hs + 2R)]$，位于中央时 $B_{\mathrm{mid}} = \exp[-U/(2hs + R)]$。(b) 说明 $R \to 0$ 与 $R \gg 2hs$ 两个极限的含义。(c) 取 $U = 0.05$、$hs = 0.01$，计算 $R = 0$、0.01、0.1 与 1 时的 $B_{\mathrm{mid}}$，以及 $R = 0.1$ 时的 $B_{\mathrm{end}}$。(d) 把 $hs$ 改为 0.001，$R = 0.1$ 时的 $B_{\mathrm{mid}}$ 变化多少？为什么？
2. **（计算）** 作用范围与适用条件。(a) 单个受选择位点的贡献相对于 $r = 0$ 时按 $[hs/(hs + r)]^{2}$ 衰减。$hs = 0.01$ 与 0.001 时，贡献降为 1/4 与 1/100 处的重组率各是多少？若每碱基每代的重组率为 $10^{-8}$，各相当于多少碱基？(b) 设 $N = 10^{5}$，一段不重组区域的 $U = 0.1$、$hs = 0.01$。求 $f_0$、$Nf_0$ 与 $Nf_0hs$，第 1.2 节的近似是否可靠？(c) 若 $U = 0.1$、$hs = 0.05$，或 $U = 0.02$、$hs = 0.01$ 呢？(d) 结合第 2.3 节的模拟，说明为什么在重组较多的区域中背景选择对 $hs$ 不敏感，而在不重组的区域中，$hs$ 的大小决定了近似是否成立。
3. **（计算）** 连锁选择与选择效率。取 $N_e = 10^{5}$（练习假设），比较 $B = 1$ 与 $B = 0.2$ 的区域。(a) 两个区域的中性多样性之比是多少？(b) 对 $s = -10^{-5}$ 的加性轻微有害突变，记 $\sigma = 2N_eB\lvert s\rvert$，用 Day 051 的 $R_D = \sigma/(e^{\sigma} - 1)$ 与 $R_H = 2(1 - R_D)/\sigma$ 求两个区域中它对分化与多态的相对贡献。(c) 对 $s = 10^{-4}$ 的加性有利突变，相对固定概率为 $\sigma/(1 - e^{-\sigma})$，其中 $\sigma = 2N_eBs$，求两个区域中的值。(d) 据此说明低重组区中非同义替代与非同义多态应如何变化，并说明为什么这一结论不能直接推广到选择清除。
4. **（计算与思考）** Hill–Robertson 干扰。依据表 2。(a) 用扩散近似 $u(p_0) = (1 - e^{-2Nsp_0})/(1 - e^{-2Ns})$（单倍体，$N = 200$，$s = 0.05$，$p_0 = 0.05$）计算单位点的固定概率，与表 2 第一列比较。(b) 设两个位点对性状的贡献与其选择系数成正比，以 $P_A + P_B$（效应相同）与 $P_A + 4P_B$（B 的效应为 A 的 4 倍）度量总进展。已知 $s_B = 0.05$ 时 $P_B$ 在 $r = 0$ 与 $r = 0.5$ 下为 0.468 与 0.628，$s_B = 0.2$ 时为 0.977 与 0.978。求完全连锁造成的总进展降低的比例。(c) 为什么 $Nr = 1$ 的少量重组就能挽回一半以上的损失？(d) 第三列中 A 受到的影响远大于 B。从 Day 052 的角度解释这一现象，并说明它与背景选择有何相同与不同。
5. **（计算与思考）** 分化、B 值与案例研究。(a) 设人类与黑猩猩在 $T = 2.4 \times 10^{5}$ 代前分歧（与 McVicker 等的标定相同），祖先群体 $N_{\mathrm{anc}} = 5 \times 10^{4}$，$\mu = 1.25 \times 10^{-8}$（练习假设）。求 $B = 1$、0.5 与 0.2 时的中性分化及其相对于 $B = 1$ 的比例。(b) 若把分化沿基因组的变化全部归因于局部突变率的差异，会得出什么结论？若归因于物种形成之后的基因流呢？(c) McVicker 等的估计依赖于"中性片段确实是中性的"这一假定。若中性片段中混有受直接选择的位点，背景选择的效应会被高估还是低估？(d) 背景选择与选择清除都使多样性随重组率升高。列举至少三类数据或分析，可以帮助区分二者。

<details><summary>答案要点</summary>

1. (a) 单侧：$\int_0^{R} \frac{U}{2R}\,\frac{hs}{(hs + x)^{2}}\,dx = \frac{U}{2R}\Big[1 - \frac{hs}{hs + R}\Big] = \frac{U}{2(hs + R)}$，即 $B_{\mathrm{end}}$。中央：两侧各长 $R/2$，每侧为 $\frac{U}{2R}\cdot\frac{R/2}{hs + R/2} = \frac{U}{2(2hs + R)}$，两侧相加得 $U/(2hs + R)$。(b) $R \to 0$ 时二者都回到 $f_0 = e^{-U/(2hs)}$；$R \gg 2hs$ 时 $B_{\mathrm{mid}} \approx e^{-U/R}$、$B_{\mathrm{end}} \approx e^{-U/(2R)}$，只取决于单位图距上的有害突变率，端点的效应只有中央的一半（指数意义上）。(c) $B_{\mathrm{mid}}$ 依次为 0.082、0.189、0.659 与 0.952；$B_{\mathrm{end}} = 0.797$。保留 $1 - hs$ 的数值积分给出 0.188、0.657 与 0.952（端点 0.795），差别很小（代码验算）。(d) 变为 0.613，只降低约 7%。$R = 0.1$ 远大于 $2hs$，两种情形都接近 $e^{-U/R} = 0.607$。
2. (a) 降为 1/4 处 $r = hs$，降为 1/100 处 $r = 9hs$。$hs = 0.01$：0.01 与 0.09，约 1 Mb 与 9 Mb；$hs = 0.001$：0.001 与 0.009，约 100 kb 与 900 kb。(b) $f_0 = e^{-5} = 0.0067$，$Nf_0 \approx 674$，$Nf_0hs \approx 6.7$。这与第 2.3 节 $R = 0$ 的模拟（$Nf_0t \approx 6.8$）相当，近似只是粗略的，Muller 棘轮可能转动。(c) $U = 0.1$、$hs = 0.05$：$f_0 = e^{-1} = 0.368$，$Nf_0hs \approx 1839$；$U = 0.02$、$hs = 0.01$：$f_0 = 0.368$，$Nf_0hs \approx 368$。两种情形的近似都可靠。(d) 在重组区，单项对图距的积分为 $u_i$，与 $hs$ 无关，只要 $hs$ 远小于区域图距、选择又足够强，B 由 $U/R$ 决定（表 1 中 $R \ge 0.05$ 的各行与公式相符）。不重组时 $B = f_0$ 直接取决于 $U/(2hs)$：$hs$ 越小，$f_0$ 越小，$Nf_0hs$ 也越小，近似越可能失效。
3. (a) 0.2。(b) $B = 1$：$\sigma = 2$，$R_D = 0.313$，$R_H = 0.687$；$B = 0.2$：$\sigma = 0.4$，$R_D = 0.813$，$R_H = 0.934$。固定概率约为原来的 2.6 倍。(c) $B = 1$：$\sigma = 20$，相对固定概率为 20.0；$B = 0.2$：$\sigma = 4$，为 4.07，约为原来的 1/5（代码验算）。(d) 低重组区中，轻微有害的非同义突变更多地以多态存在并更多地被固定，适应性替代则减少；以同义位点为基准，$\pi_N/\pi_S$ 应升高，非同义替代中轻微有害者所占的比例也应升高。背景选择近似等价于 $N_e$ 的缩放，因此可以直接代入固定概率公式；选择清除还改变谱系的形状，并伴随偶发的剧烈扰动，它对多样性的降低与对选择效率的影响之间没有同样简单的对应（Day 054）。
4. (a) $2Nsp_0 = 1$、$2Ns = 20$，$u = (1 - e^{-1})/(1 - e^{-20}) = 0.632$。第一列为 0.624–0.631，与之一致：B 为中性时没有干扰。(b) 效应相同：$r = 0$ 时 $0.470 + 0.468 = 0.938$，$r = 0.5$ 时 $0.625 + 0.628 = 1.253$，降低 25.1%。效应悬殊：$0.173 + 4 \times 0.977 = 4.081$ 与 $0.620 + 4 \times 0.978 = 4.532$，降低 10.0%。(c) 干扰发生在 A 与 B 同时分离的这段时间，量级约为 $(1/s)\ln N \approx 100$ 代。在此期间群体中约发生 $Nr \times 100 = 100$ 次重组，其中一部分在分别携带 A 与 B 的染色体之间发生，产生同时携带二者的染色体；它的适合度最高，一旦出现便迅速扩散，干扰随之解除。(d) $s_B = 0.2$ 时 B 迅速固定，A 的命运取决于它是否位于 B 的背景上：位于 B 背景上的 A 被带着上升，位于 b 背景上的 A 除非及时重组，否则随 b 一起被清除。这是 Day 052 的搭车，要挽回它，$r$ 需要与 $s_B$ 相当。与背景选择相同之处在于：连锁位点上的选择降低了 A 所经历的有效群体大小。不同之处在于：清除是偶发、短暂的事件，由有利突变驱动，会留下暂时的频谱偏斜；背景选择由有害突变持续驱动，处于稳态，近似等价于 $N_e$ 的缩放。
5. (a) $B = 1$：$d = 2 \times 1.25 \times 10^{-8} \times (2.4 \times 10^{5} + 10^{5}) = 0.00850$；$B = 0.5$：0.00725（0.853）；$B = 0.2$：0.00650（0.765）（代码验算）。(b) 归因于突变率，会推断 B 为 0.5 与 0.2 的区域突变率分别低约 15% 与 24%，从而高估突变率沿基因组的变异；归因于基因流，会把 B 较低、分化较低的区域误读为物种形成之后仍有基因交流的区域，进而推断出本不需要的复杂物种形成情景。(c) 若"中性"片段中混有受直接净化选择的位点，靠近保守片段处的多样性与分化降低就有一部分来自直接选择，模型会把它归于背景选择，背景选择的效应因而被高估。反过来，若整个基因组都受连锁选择影响，"远离保守片段"的参照位点本身也被压低，以它们为基准会低估总体效应。(d) 位点频谱的形状，如 Tajima's D 与高频派生等位基因（Day 052，Day 074）；单倍型与连锁不平衡的格局（Day 075）；氨基酸替换与同义替换周围多样性低谷的比较（Day 052 第 5 节）；用 B 图与清除模型联合拟合多样性的空间分布（第 5 节）；多样性降低与功能元件密度、与适应性替代速率各自的相关；种间分化中的祖先多态成分（第 4.2 节）。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 背景选择 | background selection | 净化选择清除反复产生的有害突变时，连带降低与之连锁的中性位点多样性的过程；Charlesworth、Morgan 与 Charlesworth（1993）提出 |
| 无突变类 | mutation-free class | 不携带有害突变的配子或染色体；突变–选择平衡时其频率约为 exp[−U/(2hs)]，在不重组的区域中决定中性位点的有效群体大小 |
| B 值 | B value | 连锁选择（通常指背景选择）下的中性多样性与无连锁选择时之比，亦即局部有效群体大小与 Nₑ 之比 |
| B 图 | B map | 根据受选择元件的分布与遗传图谱，对基因组中每个位点预测的 B 值 |
| 长期贡献 | long-term contribution | 一条染色体上的等位基因在遥远未来留下的后代数相对于平均值的期望；其方差降低连锁中性位点的有效群体大小 |
| Hill–Robertson 干扰 | Hill–Robertson interference | 有限群体中连锁位点上的选择相互削弱的现象；源于漂变产生的随机连锁不平衡，可由重组解除 |
| 连锁选择 | linked selection | 选择通过连锁改变邻近位点多样性与进化的各种过程的统称，主要包括选择清除与背景选择 |

## 参考文献

- Begun, D. J., & Aquadro, C. F. (1992). Levels of naturally occurring DNA polymorphism correlate with recombination rates in *D. melanogaster*. *Nature, 356*, 519–520. https://doi.org/10.1038/356519a0
- Braverman, J. M., Hudson, R. R., Kaplan, N. L., Langley, C. H., & Stephan, W. (1995). The hitchhiking effect on the site frequency spectrum of DNA polymorphisms. *Genetics, 140*(2), 783–796. https://doi.org/10.1093/genetics/140.2.783 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1206652)］
- Charlesworth, B. (1994). The effect of background selection against deleterious mutations on weakly selected, linked variants. *Genetical Research, 63*(3), 213–227. https://doi.org/10.1017/S0016672300032365
- Charlesworth, B. (2012). The effects of deleterious mutations on evolution at linked sites. *Genetics, 190*(1), 5–22. https://doi.org/10.1534/genetics.111.134288 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3249359)］
- Charlesworth, B., Morgan, M. T., & Charlesworth, D. (1993). The effect of deleterious mutations on neutral molecular variation. *Genetics, 134*(4), 1289–1303. https://doi.org/10.1093/genetics/134.4.1289 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205596)］
- Hill, W. G., & Robertson, A. (1966). The effect of linkage on limits to artificial selection. *Genetical Research, 8*(3), 269–294. https://doi.org/10.1017/S0016672300010156
- Hudson, R. R., & Kaplan, N. L. (1995). Deleterious background selection with recombination. *Genetics, 141*(4), 1605–1617. https://doi.org/10.1093/genetics/141.4.1605 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1206891)］
- McVicker, G., Gordon, D., Davis, C., & Green, P. (2009). Widespread genomic signatures of natural selection in hominid evolution. *PLoS Genetics, 5*(5), e1000471. https://doi.org/10.1371/journal.pgen.1000471 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669884)］
- Murphy, D. A., Elyashiv, E., Amster, G., & Sella, G. (2022). Broad-scale variation in human genetic diversity levels is predicted by purifying selection on coding and non-coding elements. *eLife, 11*, e76065. https://doi.org/10.7554/eLife.76065 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10299832)］
- Nordborg, M., Charlesworth, B., & Charlesworth, D. (1996). The effect of recombination on background selection. *Genetical Research, 67*(2), 159–174. https://doi.org/10.1017/S0016672300033619

**网络资源**（访问日期 2026-12-25）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 13 The effects of linked selection. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/13%3A_The_Effects_of_Linked_Selection

---

**上一讲** [Day 052 · 遗传搭车与选择清除](day052-genetic-hitchhiking-selective-sweeps.md) ｜ **下一讲** [Day 054 · Lewontin 悖论](day054-lewontins-paradox.md)
