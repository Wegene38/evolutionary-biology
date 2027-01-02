# Day 060 · 育种者方程与选择响应

> **部分** 第三部分 表型进化与适应 ｜ **周次** 第 9 周 数量遗传学 ｜ **发布日期** 2027-01-01 ｜ **建议用时** 约 150 分钟（讲义 40′ · 主读／主看 75′ · 练习 35′）
> **主读** Coop 讲义第 8 章 *The Response to Phenotypic Selection*；Laurie et al.（2004）*The genetic architecture of response to long-term artificial selection for oil concentration in the maize kernel*
> **关键词** breeder's equation · selection differential · response to selection · selection intensity · accuracy of selection · generation interval · realized heritability · Robertson–Price identity · secondary theorem of selection · selection limit · mutational variance · long-term selection

## 学习目标

完成本讲后，应能够：

1. 由子代对中亲值的回归推导育种者方程 $R = h^2 S$，列出它成立所需的假设，并把它写成选择强度、选择准确度与世代间隔的形式；
2. 用 Robertson–Price 恒等式与选择第二定理说明育种者方程何时给出有偏的预测，尤其是在自然群体中；
3. 由多代选择数据估计实现遗传力，并估计遗传漂变使重复系之间产生的差异；
4. 用 Robertson 的选择极限理论解释短期响应与长期极限之间的权衡，并用 Hill 的理论估计新突变所维持的渐近响应；
5. 评述伊利诺伊玉米长期选择实验的结果，及其对数量性状遗传结构的启示。

---

## 1 育种者方程

### 1.1 从亲子回归到选择响应

Day 011 用达尔文雀引入了育种者方程，Day 057 又从等位基因频率的变化推导了它。这里从亲子回归出发再推导一次，以便看清它依赖哪些假设。

设亲本按表型被选择。记选择前群体的平均表型为 $\mu$，实际留下后代的亲本的平均表型为 $\mu_s$，二者之差 $S = \mu_s - \mu$ 称为**选择差**（selection differential）。子代的平均表型与 $\mu$ 之差称为**选择响应**（response to selection），记作 $R$。Day 057 证明，若子代表型 $z_o$ 对中亲值 $\bar z_p = (z_1 + z_2)/2$（$z_1$、$z_2$ 为双亲的表型）的回归是线性的，则

$$E[z_o \mid z_1, z_2] = \mu + h^2(\bar z_p - \mu).$$

对全部被选中的亲本对取平均，右边的 $\bar z_p$ 就变为被选亲本的平均表型，于是

$$R = h^2 S.$$

两性受到的选择不同时，$S$ 取两性选择差的平均 $(S_{\mathrm{M}} + S_{\mathrm{F}})/2$，下标 M 与 F 分别表示雄性与雌性；例如只选雄性、雌性随机留种时，$S = S_{\mathrm{M}}/2$。Day 058 给出了同一结果的另一种读法：被选亲本的平均育种值只有其表型优势的 $h^2$ 倍，而子代的期望值等于双亲育种值的平均。

推导过程显示了方程成立的条件。第一，给定亲本表型时，子代表型的条件期望是线性的；在加性模型中，若育种值与环境偏差都服从正态分布，这一点成立。第二，子代与亲本一代所处的环境相同，或者可以用不加选择的对照群体扣除环境的变化。第三，亲子协方差只来自加性遗传，没有母体效应、共同环境或基因型–环境互作（Day 059）。第四，$S$ 要按实际留下后代的个体、并按各自的后代数加权计算，因为繁殖力的差异本身也是选择。最后，方程描述的只是一代的响应；连续选择时，$h^2$ 会因连锁不平衡与等位基因频率的变化而改变（Day 057；第 3 节）。

这一关系因动植物育种而得名。数量遗传学原理在动物育种中的系统应用，主要由 Lush 发展与阐述；Lush 把自己的许多理解归功于 Wright，而这些原理在 Fisher 的无穷小模型中得到了形式化的表述（Hill 2014）。Lush 的 *Animal Breeding Plans* 初版于 1937 年（Lush 1937）。

### 1.2 选择强度、准确度与世代间隔

$S$ 依赖于性状的单位。把它除以表型标准差 $\sigma_P$，得到**选择强度**（selection intensity）$i = S/\sigma_P$，于是

$$R = i\,h^2\sigma_P = i\,h\,\sigma_A,$$

其中 $\sigma_A$ 为加性遗传标准差，$h = \sigma_A/\sigma_P$ 是表型作为育种值指标的准确度（Day 058）。在截断选择下保留表型最高的比例 $P$，截断点 $x$ 满足 $P = 1 - \Phi(x)$，$i = \varphi(x)/P$，其中 $\Phi$ 与 $\varphi$ 分别为标准正态分布的分布函数与密度（Day 057）。群体有限时，从 $n$ 个个体中选出最高的 $k$ 个，被选者的期望均值等于 $n$ 个标准正态变量中最大的 $k$ 个次序统计量的平均，略小于无穷群体的 $i$。表 1 列出了二者。

**表 1** 截断选择的选择强度（代码验算，程序见第 3.2 节）

| 保留比例 $P$ | 截断点 $x$ | $i$（无穷群体） | $\kappa = i(i - x)$ | 100 个中选 $100P$ 个 | 20 个中选 $20P$ 个 |
|---|---|---|---|---|---|
| 0.50 | 0.000 | 0.798 | 0.637 | 0.786 | 0.767 |
| 0.20 | 0.842 | 1.400 | 0.781 | 1.347 | 1.332 |
| 0.10 | 1.282 | 1.755 | 0.831 | 1.719 | 1.638 |
| 0.05 | 1.645 | 2.063 | 0.862 | 1.979 | 1.867 |
| 0.01 | 2.326 | 2.665 | 0.903 | 2.508 | — |

$\kappa$ 是被选个体的表型方差缩小的比例，决定 Bulmer 效应的强弱（Bulmer 1971；Day 057）。表 1 显示，$P$ 从 0.5 减到 0.1，$i$ 增大一倍多；再减到 0.01，只再增大约一半：继续提高选择强度，收益递减。小群体中的选择强度也明显低于无穷群体的值，例如从 20 个个体中只选 1 个时，$i$ 为 1.867，而不是 2.063。

育种者关心的常常是每年而不是每代的进展。把 $h$ 推广为选择所依据的指标与育种值之间的相关 $r$，称为**选择准确度**（accuracy of selection）；再记**世代间隔**（generation interval）$L$ 为子代出生时亲本的平均年龄。两性分别计算时，每年的遗传进展为

$$\Delta G_{\mathrm{year}} = \frac{(i_{\mathrm{M}} r_{\mathrm{M}} + i_{\mathrm{F}} r_{\mathrm{F}})\,\sigma_A}{L_{\mathrm{M}} + L_{\mathrm{F}}},$$

即每代响应 $(i_{\mathrm{M}} r_{\mathrm{M}} + i_{\mathrm{F}} r_{\mathrm{F}})\sigma_A/2$ 除以平均世代间隔。提高准确度的方法，例如以大量子代的平均表型评估雄性的后裔测定（Day 059 练习 5），往往同时延长世代间隔；设计育种方案时必须在二者之间权衡（练习 1）。

### 1.3 育种者方程何时失效

把选择写成协方差，可以更清楚地看出育种者方程的前提。设个体的相对适合度 $w$ 为其后代数除以群体的平均后代数（Day 025），则按后代数加权的亲本平均表型与群体均值之差为

$$S = \mathrm{Cov}(w, z),$$

这一关系称为 **Robertson–Price 恒等式**（Robertson–Price identity；Price 1970）。同样，若子代的平均育种值等于按后代数加权的亲本平均育种值，则

$$R = \mathrm{Cov}(w, A),$$

其中 $A$ 为性状的育种值；右边即相对适合度与性状之间的加性遗传协方差。这一结果称为 Robertson 的**选择第二定理**（secondary theorem of selection），它不需要关于选择如何作用于表型的任何模型（Morrissey et al. 2012）。比较两式可知，育种者方程成立的条件是 $\mathrm{Cov}(w, A) = h^2\,\mathrm{Cov}(w, z)$。若适合度只通过所测性状 $z$ 起作用，且 $A$ 对 $z$ 的回归是斜率为 $h^2$ 的直线，这一条件成立（练习 2）。人工选择正是这种情形：育种者只依据 $z$ 决定哪些个体留下后代。

自然选择则不然。若某个未测量的因素同时影响性状与适合度，例如营养状况好的个体既长得更大、又留下更多后代，表型与适合度之间就会出现一部分纯粹由环境造成的协方差。这时 $S$ 不为零，育种者方程预测体型会增大，而 $\mathrm{Cov}(w, A)$ 可以为零，实际并不发生进化（练习 2）。Morrissey et al.（2010）指出，在自然选择而非人工选择的研究中，育种者方程所需的因果假设很可能被严重违反，因而主张更多地使用假设较少的 Robertson–Price 恒等式。Morrissey et al.（2012）在圣基尔达岛 Soay 绵羊的四个形态性状中比较了两种预测：育种者方程预测体型增大，选择第二定理则不然；作者认为，这说明有未测量的因素使表型选择的估计向上偏倚。Pemberton（2010）讨论了野外群体中的几种具体情形，包括反梯度变异、环境诱导的性状间协方差，以及波动环境造成的相关效应。如何在自然群体中测量选择，是 Day 062 的主题。

## 2 多代选择

### 2.1 实现遗传力与实验设计

连续选择多代时，每一代的 $S$ 与 $R$ 都可以测量。累积响应 $\sum_t R_t$ 对累积选择差 $\sum_t S_t$ 的回归斜率称为**实现遗传力**（realized heritability），记作 $h_R^2$。它直接回答"选择实际带来了多少响应"，不依赖亲属协方差的模型。估计实现遗传力需要两项设计。其一是**对照系**（control line）：与选择系在同样的环境中维持、但不加选择的品系，用以扣除环境的年际变化。其二是**双向选择**（two-way selection）：从同一基础群体出发，分别向上、向下选择两个系，以二者之差衡量响应；这样每代的信号加倍，而近交衰退等使两系同向变化的影响在差值中相互抵消。上、下两个方向的响应常常并不对称，伊利诺伊实验的低油系就是一例（第 4 节）。

### 2.2 漂变使重复系分化

选择系通常很小，漂变本身就会改变均值。由 Day 031 与 Day 039，有效大小为 $N_e$ 的群体在 $t$ 代后的近交系数为

$$F_t = 1 - \left(1 - \frac{1}{2N_e}\right)^t \approx \frac{t}{2N_e}.$$

不考虑选择时，各重复系平均育种值之间的方差为 $2F_tV_A \approx tV_A/N_e$；若每个系的均值由 $M$ 个个体估计，还要加上抽样方差 $V_P/M$。例如 $N_e = 20$、$V_A = 0.4$、$V_P = 1$ 时，5 代之后单个系的均值因漂变而偏离期望的标准差约为 0.32（练习 4）。因此，单个选择系的响应即使明显偏离预测，也未必说明预测有误；选择实验需要重复系。

## 3 长期响应与选择极限

### 3.1 Robertson 的选择极限理论

育种者方程描述的是短期响应。预测长期响应，需要回到单个位点。设一个加性位点上每个"+"等位基因使性状增加 $a$，其频率为 $p$，$q = 1 - p$。Day 057 表明，在选择强度为 $i$ 的截断选择下，$\Delta p \approx pq\,a\,i/\sigma_P$，相当于选择系数 $s = ia/\sigma_P$ 的加性选择。在有效大小为 $N_e$ 的群体中，这个等位基因最终固定的概率为（Kimura 1962；Day 032）

$$u(p) = \frac{1 - e^{-4N_e s p}}{1 - e^{-4N_e s}},$$

这里的 $s$ 是 $\Delta p \approx spq$ 中的系数，即每个"+"等位基因带来的相对适合度优势，相当于 Day 032 中纯合子优势的一半，因此指数中是 $4N_e s$ 而不是 $2N_e s$。该位点对选择极限的贡献为 $2a[u(p) - p]$。Robertson（1960）由此建立了**选择极限**（selection limit）理论，要点有三。第一，固定概率只取决于 $N_e s$，因而极限取决于 $N_e$ 与 $i$ 之积。第二，$N_e s$ 很小时，$u(p) - p \approx 2N_e s pq$，即总响应约为第一代响应的 $2N_e$ 倍；对加性基因，响应的半衰期不超过约 $1.4N_e$ 代，这也是漂变使杂合度减半所需的时间（$2N_e\ln 2$）。第三，若每代测量的个体数 $T$ 固定，亲本数 $N = PT$，则 $Ni = T\varphi(x)$，在 $P = 1/2$（$x = 0$）时最大：两性以同样强度选择时，每代保留一半个体可以达到最远的极限。选择越强，短期进展越快，但被选亲本越少，漂变丢失的有利等位基因也越多。反之，$N_e s$ 很大时，几乎所有有利等位基因都会固定，极限趋于 $2\sum_l a_l q_l$，即全部"+"等位基因固定时均值的变化。

### 3.2 模拟

下面的程序检验这一理论。性状由 1000 个不连锁的加性位点决定，各位点的初始频率都是 0.5，效应相同，使 $V_A = 1$、$V_E = 1$、$h^2 = 0.5$；全部"+"等位基因固定时，均值可以增加 44.72，约为基础群体表型标准差的 32 倍。每代测量 $T = 40$ 个个体，保留表型最高的 $N = PT$ 个作为亲本随机交配，产生下一代的 40 个个体。另设 200 个中性位点，由其杂合度下降的速度估计实际的 $N_e$。每种方案重复 200 次，最多进行 300 代。

```python
import numpy as np
from scipy import integrate, stats
from scipy.special import gammaln

def i_top(k, n):                         # expected mean of the top k of n standard normal deviates
    tot = 0.0
    for r in range(n - k + 1, n + 1):    # r-th smallest of n
        c = np.exp(gammaln(n + 1) - gammaln(r) - gammaln(n - r + 1))
        f = lambda x: x * stats.norm.pdf(x) * stats.norm.cdf(x)**(r - 1) * stats.norm.sf(x)**(n - r)
        tot += c * integrate.quad(f, -12, 12)[0]
    return tot / k

print("Table 1: truncation selection")
for P in (0.5, 0.2, 0.1, 0.05, 0.01):
    x = stats.norm.isf(P); i = stats.norm.pdf(x) / P
    fin = [f"{i_top(round(P * n), n):.3f}" if P * n >= 1 else "-" for n in (100, 20)]
    print(f"  P = {P:<5} x = {x:.3f}  i = {i:.3f}  kappa = {i * (i - x):.3f}  top {P:.0%} of 100, of 20: {fin}")

L, L0, T, R, G = 1000, 200, 40, 200, 300   # selected loci, neutral loci, scored per generation, replicates, generations
a, VE = np.sqrt(2 / L), 1.0                # p = 0.5 at every locus: V_A(0) = 2pq a^2 L = 1, h^2 = 0.5
sdP = np.sqrt(1 + VE)
rng = np.random.default_rng(2027)

def u(p, S):                               # Kimura fixation probability with S = 4 N_e s
    return (1 - np.exp(-S * p)) / (1 - np.exp(-S))

def run(N):                                # T scored, top N become parents, random mating, free recombination
    g = (rng.random((R, T, 2, L + L0)) < 0.5).astype(np.int8)
    mean_g, het = [], []
    for t in range(G + 1):
        n = g[:, :, :, :L].sum(axis=(2, 3), dtype=np.int32)
        mean_g.append(a * n.mean(axis=1))
        q0 = g[:, :, :, L:].mean(axis=(1, 2))
        het.append(np.mean(2 * q0 * (1 - q0)))
        p = g[:, :, :, :L].mean(axis=(1, 2))
        if t == G or np.all((p == 0) | (p == 1)):
            break
        z = a * n + rng.normal(0, np.sqrt(VE), (R, T))
        par = np.take_along_axis(g, np.argsort(-z, axis=1)[:, :N, None, None], axis=1)
        kids = np.empty_like(g)
        for s in range(2):                 # each parent of each offspring is drawn at random from the N selected
            pp = np.take_along_axis(par, rng.integers(0, N, (R, T))[:, :, None, None], axis=1)
            pick = rng.integers(0, 2, (R, T, L + L0), dtype=np.int8).astype(bool)
            kids[:, :, s, :] = np.where(pick, pp[:, :, 1, :], pp[:, :, 0, :])
        g = kids
    return np.array(mean_g) - mean_g[0], np.array(het), np.mean((p > 0) & (p < 1))

print(f"Table 2: long-term truncation selection, T = {T} scored, {L} loci, {R} replicates; maximum advance {L * a:.2f}")
for P in (0.1, 0.25, 0.5, 0.75):
    N = round(P * T); i = i_top(N, T)
    R1, S4 = i * sdP / 2, 4 * N * i * a / sdP        # h^2 i sigma_P; 4 N s with s = i a / sigma_P
    resp, het, seg = run(N)
    tt = np.arange(1, min(2 * N, len(het) - 1) + 1)
    Ne = 1 / (2 * (1 - np.exp(np.polyfit(tt, np.log(het[tt] / het[0]), 1)[0])))
    tot, m = resp[-1], resp.mean(axis=1)
    half = int(np.argmax(m >= m[-1] / 2))
    print(f"  P = {P:<4} N = {N:2d}  i = {i:.3f}  R1 pred {R1:.3f} sim {m[1]:.3f}  2N*R1 {2 * N * R1:.2f}"
          f"  limit pred {2 * a * L * (u(0.5, S4) - 0.5):.2f} (Ne from neutral loci {Ne:.1f}:"
          f" {2 * a * L * (u(0.5, S4 * Ne / N) - 0.5):.2f})  sim {tot.mean():.2f} (SD {tot.std(ddof=1):.2f})"
          f"  half-life {half} (1.4N = {1.4 * N:.1f})  generations run {len(m) - 1},"
          f" 50 earlier {m[-51]:.2f}, loci still segregating {seg:.2%}")
```

**表 2** 固定测量规模下的长期截断选择（$T = 40$，1000 个位点，初始 $h^2 = 0.5$；200 次重复；代码验算）

| 保留比例 $P$ | 亲本数 $N$ | $i$ | 第一代响应：预测／模拟 | $2NR_1$ | 极限：预测／模拟（标准差） | 半衰期（代）：模拟／$1.4N$ |
|---|---|---|---|---|---|---|
| 0.10 | 4 | 1.694 | 1.198／1.221 | 9.58 | 9.44／8.55（1.36） | 6／5.6 |
| 0.25 | 10 | 1.240 | 0.877／0.872 | 17.54 | 16.69／15.18（1.43） | 14／14 |
| 0.50 | 20 | 0.781 | 0.552／0.564 | 22.10 | 20.46／19.90（1.13） | 28／28 |
| 0.75 | 30 | 0.413 | 0.292／0.302 | 17.54 | 16.69／17.30（1.21） | 44／42 |

表 2 中的 $i$ 是从 40 个个体中选最高 $N$ 个时的有限样本值；预测的第一代响应为 $ih^2\sigma_P$，预测的极限由上式以 $N_e = N$ 与初始的 $\sigma_P$ 计算。结果有五点。第一，第一代响应与育种者方程的预测一致。第二，极限在 $P = 0.5$ 时最高，约为 19.9，相当于基础群体的 14 个表型标准差，但只有全部有利等位基因固定时的 44%；$P = 0.1$ 时第一代响应是 $P = 0.5$ 时的两倍多，极限却不到其一半。这正是 Robertson 所说的权衡。第三，各方案的极限为 $2NR_1$ 的 87%–99%，半衰期都接近 $1.4N$。第四，模拟与预测的差别取决于选择强度。由中性位点估计的 $N_e$ 依次为 3.4、8.6、18.2 与 29.3，都低于亲本数，选择越强差距越大：被选中的个体往往来自同一些育种值高的家系，使各家系留下的后代数差异增大。以这些 $N_e$ 代替 $N$，预测的极限依次为 8.08、14.58、18.83 与 16.34，$P \le 0.5$ 时的模拟值恰好落在两种预测之间。理论上 $Ni$ 相同的 $P = 0.25$ 与 $P = 0.75$，模拟的极限相差约 12%；以中性位点的 $N_e$ 计算，预测也相差约 11%，可见差别主要来自 $N_e$ 的下降。$P = 0.75$ 时模拟值反而略高于两种预测，而且第 300 代仍有 0.56% 的位点在分离，最后 50 代均值又增加了 0.13，真正的极限还要略高；一个可能的原因是，预测只用了初始的 $\sigma_P$，而随着 $V_A$ 耗尽，$\sigma_P$ 减小，每个位点受到的选择 $s = ia/\sigma_P$ 随之增强。第五，200 个重复系的极限有 1.1–1.4 的标准差：即使条件完全相同，各系也因漂变而停在不同的位置。

### 3.3 新突变与持续的响应

上述理论只考虑基础群体中已有的变异。长期选择中，新突变每代引入新的加性方差 $V_M$，称为**突变方差**（mutational variance）；$V_M/V_E$ 称为**突变遗传力**（mutational heritability）。Lynch（1988）汇总的估计在不同群体、物种与性状之间约为 $10^{-4}$ 到 $5 \times 10^{-2}$。不考虑选择时，漂变每代使加性方差减少 $1/(2N_e)$，突变又补充 $V_M$，二者平衡于 $V_A = 2N_eV_M$。Hill（1982）表明，对效应对称分布的加性突变，持续选择最终达到的渐近响应速率为

$$R_\infty = \frac{2N_e\,i\,V_M}{\sigma_P},$$

相当于把平衡方差 $2N_eV_M$ 代入 $R = iV_A/\sigma_P$；渐近方差与选择强度无关。Hill 据此认为，新突变对许多实验室选择实验的长期响应有相当大的贡献。取 $N_e = 50$、$V_M = 10^{-3}V_E$、保留 20%（$i = 1.4$），渐近响应约为每代 0.13 个环境标准差，100 代可累积约 13 个（练习 5）。与第 3.1 节一样，$N_e$ 又出现在分子上：大群体既能保留更多原有的变异，又能利用更多新突变。长期选择中遗传变异的各种来源，可进一步参阅 Hill（2010）的综述。

## 4 案例研究：伊利诺伊长期选择实验

**问题** 1896 年，Hopkins 在伊利诺伊大学开始对玉米籽粒的含油量与蛋白质含量进行双向选择；到 2005 年，高油方向已完成 106 代选择，高蛋白方向已完成 105 代（Dudley 2007）。Dudley & Lambert（2004）汇总了前 100 代的结果，Dudley（2007）又从经典数量遗传学与 QTL 分析两方面作了回顾。一个多世纪的选择能带来多大的响应？响应最终是否受到极限的约束？其背后的遗传结构又是什么？

**方法** 高油系（IHO）与低油系（ILO）都以开放授粉品种 Burr's White 为基础群体，向相反方向选择（Laurie et al. 2004）；另外两个系分别向高蛋白（IHP）与低蛋白（ILP）方向选择（Dudley 2007）。为分析含油量响应的遗传基础，Laurie et al.（2004）使用的群体来自第 70 代时 IHO 与 ILO 的杂交，杂交群体又随机交配了 10 代，再经自交得到 500 个品系。作者对这些品系做关联分析：每个品系用 488 个遗传标记分型，含油量在重复的田间试验中测定，再用多元回归中的模型选择寻找数量性状位点（QTL）。

**结果** 第 89 代时，ILO 因活力差、含油量低到无法准确测量而停止选择；此时 IHO 的含油量已从 4.7% 升至 19.3%，ILO 则降至 1.1%（Laurie et al. 2004）。Dudley（2007）总结道，低油与低蛋白方向都达到了选择极限，高油与高蛋白方向则没有；选择带来的进展远大于当初所能预测的程度。Laurie et al.（2004）检测到约 50 个 QTL，合计解释约一半的遗传方差，据此推断参与的位点多于 50 个；各位点的效应都很小，且以加性为主；约 20% 的 QTL 的效应方向与两个亲本系之间的差异相反，作者认为这与选择期间的搭车效应和小群体有关。

**意义** 第一，作者认为，大量效应微小、以加性为主的位点可以解释一个世纪里平稳而持续的响应；在 Robertson 的理论中，$N_e s$ 小的位点固定得慢，响应可以持续许多代。第二，响应是不对称的。低油方向既有含油量不能低于零的下限，又伴随活力的下降；后者提示自然选择可能与人工选择方向相反。这正是第 2.1 节所说的不对称。第三，Dudley（2007）所说的进展超出预测，提示长期响应不能只由基础群体中已有的加性方差来解释。第 3 节提供了几种可能的解释：大量 $N_e s$ 很小的位点、新突变的持续输入（Hill 1982），以及 Dudley（2007）认为可能起重要作用的上位性。第四，效应方向相反的 QTL 说明，在小的选择群体中，漂变与搭车（Day 052–053）可以把不利的等位基因一并固定。表 2 中的极限远低于最大可能值，也源于有限群体中的漂变：许多有利等位基因在被选择固定之前就已丢失。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 8 章 The Response to Phenotypic Selection](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/08%3A_The_Response_to_Phenotypic_Selection) | 育种者方程的推导与长期选择的实例，与第 1–3 节对照，约 40 分钟 |
| 精读 | Laurie et al.（2004）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1448749) | 伊利诺伊实验中含油量响应的遗传结构；第 4 节的案例研究，约 35 分钟 |
| 选读 | Hill（1982）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC345678) | 新突变带来的渐近响应；第 3.3 节与练习 5 |
| 选读 | Pemberton（2010）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2935108) | 在野外群体中应用育种者方程的陷阱；第 1.3 节 |
| 选读 | Hill（2014）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3872177) | 从 Wright、Fisher 与 Lush 到基因组预测的动物育种理论 |
| 选读 | Hill（2010）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2842708) | 亲属间的变异与协变、进化变化的动态与动植物育种方法的综述 |

## 思考与练习

1. **（计算）** 某性状的表型标准差 $\sigma_P = 10$，$h^2 = 0.3$。(a) 两性都保留表型最高的 10%，求 $i$、$S$ 与 $R$。(b) 只在雄性中保留最高的 5%，雌性随机留种，求 $S$ 与 $R$。(c) 比较三种方案每年的遗传进展。方案 A：两性都按个体表型保留最高的 10%，世代间隔都是 2 年。方案 B：雄性经后裔测定（每个雄性 20 个子代，可靠性按 Day 059 练习 5 的公式计算，准确度为其平方根）后保留最高的 5%，雄性的世代间隔延长到 5 年；雌性同方案 A。方案 C：假设有一种方法能在雄性 2 岁时以 0.7 的准确度预测育种值，据此保留最高的 5%；雌性同方案 A。哪个方案每代的进展最大？哪个每年的进展最大？
2. **（推导与计算）** (a) 由相对适合度的定义证明 $S = \mathrm{Cov}(w, z)$；若子代的平均育种值等于按 $w$ 加权的亲本平均育种值，证明 $R = \mathrm{Cov}(w, A)$。(b) 以群体均值为原点度量 $z$ 与 $A$。证明：若 $w$ 只是 $z$ 的函数，且 $E[A \mid z] = h^2 z$，则 $\mathrm{Cov}(w, A) = h^2\,\mathrm{Cov}(w, z)$。(c) 设 $z = A + C + e$，三者的均值都为 0 且相互独立，$V_A = 0.4$，$V_C = 0.3$，$V_e = 0.3$，其中 $C$ 是不遗传的营养状况；相对适合度 $w = 1 + 0.5C$。求 $S$、育种者方程预测的 $R$ 与真实的 $R$。(d) 若 $w = 1 + 0.2z + 0.5C$，重复 (c)。
3. **（计算）** 一个加性位点上，"+"等位基因使性状增加 $a = 0.05\sigma_P$，初始频率 $p = 0.2$；每代保留表型最高的 20%。(a) 求 $s$ 与第一代的 $\Delta p$。(b) 分别取 $N_e = 5$ 与 50，用 Kimura 公式求固定概率与频率的期望总变化，并与 $2N_e$ 乘以第一代 $\Delta p$ 比较。(c) 设每代测量 100 个个体，两性以同样强度选择。在 $N_e s$ 很小的情形下，比较 $P = 0.05$、0.2 与 0.5 时第一代响应与选择极限的相对大小。(d) 两种 $N_e$ 下，响应的半衰期大约不超过多少代？
4. **（计算）** 一个双向选择实验的数据均以相对于对照系的偏差表示，$V_P = 1$。上选系第 1–5 代的累积选择差为 1.40、2.75、4.05、5.30、6.50，累积响应为 0.62、1.05、1.66、2.20、2.55；下选系的累积选择差为 −1.40、−2.78、−4.10、−5.40、−6.62，累积响应为 −0.48、−1.12、−1.50、−2.05、−2.70。(a) 用过原点的回归，分别估计上选系、下选系以及两系之差的实现遗传力。(b) 设每个系的 $N_e = 20$，$V_A = 0.4$，各代均值由 100 个个体估计。估计第 5 代时单个系的均值因漂变与抽样而偏离期望的标准差，以及两系之差的标准差；若只用第 5 代的分化估计实现遗传力，漂变与抽样带来的标准误约为多少？(c) 两个方向的实现遗传力是否有实质差异？实验为什么需要对照系与重复系？
5. **（推导与计算）** (a) 不考虑选择时，设 $V_A(t+1) = [1 - 1/(2N_e)]V_A(t) + V_M$。求平衡值，以及从 $V_A = 0$ 出发经过 $2N_e$ 代后达到平衡值的比例。(b) 取 $V_E = 1$、$V_M = 10^{-3}$、每代保留最高的 20%，分别对 $N_e = 50$ 与 500 计算平衡时的 $h^2$ 与 Hill（1982）的渐近响应 $R_\infty$。(c) $N_e$ 扩大 10 倍，为什么 $R_\infty$ 却增大不到 10 倍？
6. **（文献评论）** 结合 Laurie et al.（2004）与第 4 节回答：(a) 到第 89 代，IHO 与 ILO 的含油量各变化了多少？为什么低油方向会遇到极限，而高油方向没有？(b) 约 20% 的 QTL 效应方向与亲本系之间的差异相反，这说明了什么？它与表 2 中的极限远低于最大可能值有何联系？(c) Dudley（2007）认为选择进展远大于预测。结合第 3 节提出至少三种可能的解释，并说明可以用什么实验区分它们。

<details><summary>答案要点</summary>

1. (a) $i = 1.755$，$S = 17.55$，$R = 0.3 \times 17.55 = 5.27$（代码验算）。(b) 雄性 $i = 2.063$，$S = (2.063 \times 10 + 0)/2 = 10.31$，$R = 3.09$（代码验算）：只选一个性别，选择差减半。(c) $\sigma_A = \sqrt{30} = 5.477$。方案 B 中 $k = (4 - 0.3)/0.3 = 12.33$，可靠性 $20/(20 + 12.33) = 0.619$，准确度 $r = 0.787$。每年的进展：A 为 $(1.755 \times 0.548 \times 2)\times 5.477/4 = 2.63$；B 为 $(2.063 \times 0.787 + 1.755 \times 0.548)\times 5.477/7 = 2.02$；C 为 $(2.063 \times 0.7 + 1.755 \times 0.548)\times 5.477/4 = 3.29$（代码验算）。每代的进展以 B 最大（7.08，A 为 5.27），每年的进展却以 B 最小：准确度的提高被更长的世代间隔抵消。C 兼有较高的选择强度、较高的准确度与较短的世代间隔，因而最快。
2. (a) 设群体有 $n$ 个个体，个体 $j$ 的后代数为 $W_j$，$w_j = W_j/\bar{W}$，故 $E[w] = 1$。按后代数加权的亲本平均表型为 $\sum_j w_j z_j/n = E[wz]$，减去 $E[z]$ 即得 $E[wz] - E[w]E[z] = \mathrm{Cov}(w, z)$。把 $z$ 换成 $A$，同理得到 $R = \mathrm{Cov}(w, A)$。(b) 由 $E[w] = 1$ 与 $E[A] = 0$，$\mathrm{Cov}(w, A) = E[wA] = E\{w(z)E[A \mid z]\} = h^2E[w(z)z] = h^2\,\mathrm{Cov}(w, z)$。(c) $S = \mathrm{Cov}(1 + 0.5C, z) = 0.5V_C = 0.15$；育种者方程预测 $R = 0.4 \times 0.15 = 0.06$；真实的 $R = \mathrm{Cov}(w, A) = 0$（代码验算：200 万个体的模拟值为 0.1499 与 0.0002）。表型与适合度相关，完全是因为营养状况同时影响二者。(d) $S = 0.2V_P + 0.5V_C = 0.35$，预测 $R = 0.14$；真实的 $R = 0.2V_A = 0.08$（代码验算：模拟值为 0.3496 与 0.0799）。育种者方程高估了 75%；这就是 Morrissey et al.（2012）在 Soay 绵羊中所怀疑的偏倚。
3. (a) $i = 1.400$，$s = 1.4 \times 0.05 = 0.07$，$\Delta p = spq = 0.0112$（代码验算）。(b) $N_e = 5$：$4N_es = 1.4$，$u(0.2) = 0.324$，频率的期望总变化为 0.124，$2N_e\Delta p = 0.112$，二者接近。$N_e = 50$：$4N_es = 14$，$u = 0.939$，期望总变化为 0.739；而 $2N_e\Delta p = 1.12$，超过了可能的最大值 0.8，说明 $N_e s$ 大时 $2N_e$ 倍的近似不再适用（代码验算；Wright–Fisher 模拟的固定概率分别为 0.315 与 0.932）。(c) 第一代响应与 $i$ 成正比，三者之比为 $2.063 : 1.400 : 0.798$；$N_e s$ 很小时极限与 $Ni = 100\,P i = 100\,\varphi(x)$ 成正比，三者之比为 $0.103 : 0.280 : 0.399$，即 $0.26 : 0.70 : 1$（代码验算）。短期最快的方案，长期极限最低。(d) 约 $1.4N_e$，即 7 代与 70 代。
4. (a) 上选系 0.402，下选系 0.391，两系之差 0.396（代码验算）。(b) 漂变方差 $tV_A/N_e = 5 \times 0.4/20 = 0.10$，抽样方差 $V_P/M = 0.01$，单个系的标准差约为 0.33；两系相互独立，其差的标准差约为 0.47。由第 5 代的分化估计，$h_R^2 = 5.25/13.12 = 0.400$，标准误约为 $0.47/13.12 = 0.036$（代码验算；用 2000 个位点、$N_e = 20$ 模拟 5 代中性漂变，平均育种值的方差为 0.0975，$2F_tV_A = 0.0951$）。(c) 两个方向相差约 0.01，远小于漂变造成的误差，没有证据表明响应不对称。对照系用来扣除环境的年际变化与测量条件的改变；重复系用来估计漂变造成的系间差异，否则无法判断某个系偏离预测是真实效应还是偶然。
5. (a) 令 $V_A(t+1) = V_A(t)$，得 $\hat{V}_A = 2N_eV_M$。解为 $V_A(t) = \hat{V}_A\{1 - [1 - 1/(2N_e)]^t\}$，$2N_e$ 代后约达 $1 - e^{-1} \approx 0.63$（$N_e = 50$ 时为 0.634；代码验算）。(b) $N_e = 50$：$\hat{V}_A = 0.1$，$h^2 = 0.091$，$R_\infty = 0.1 \times 1.4/\sqrt{1.1} = 0.134$ 每代，100 代约 13.4。$N_e = 500$：$\hat{V}_A = 1.0$，$h^2 = 0.5$，$R_\infty = 1.0 \times 1.4/\sqrt{2} = 0.990$ 每代（代码验算）。(c) $R_\infty = iV_A/\sigma_P$，$V_A$ 增大 10 倍的同时，$\sigma_P$ 也从 1.049 增大到 1.414，故 $R_\infty$ 只增大约 7.4 倍。此外，达到平衡约需 $2N_e$ 代的数量级，大群体要经过更长的时间才能达到这一速率。
6. (a) IHO 增加了 14.6 个百分点（为初始值的 4.1 倍）；ILO 减少了 3.6 个百分点，已走完从初始值到零的 77%（代码验算）。低油方向既有含油量不能低于零的下限，又伴随活力下降（提示自然选择可能与人工选择方向相反），最终因活力差、含油量低到无法准确测量而停止选择；高油方向没有这样的下限，且仍有可利用的变异。(b) 在小的选择群体中，漂变可以固定不利的等位基因，与有利等位基因连锁的不利等位基因也会随之搭车（Day 052–053）。表 2 中的极限远低于全部有利等位基因固定时的值，原因相同：有限群体中，许多有利等位基因在被选择固定之前就因漂变而丢失。(c) 可能的解释包括：大量 $N_e s$ 很小的位点，其贡献在许多代中缓慢累积；新突变的持续输入（Hill 1982）；上位性（Dudley 2007 认为它可能对长期响应很重要），即遗传背景改变后，上位互作可以转化为新的加性方差；以及基础群体遗传参数的估计本身有误差。区分的办法举例：从近交的、几乎没有原有变异的基础群体开始选择，可以直接估计突变的贡献；在不同世代重新估计 $V_A$，与仅由频率变化预期的下降相比，可以检验上位性或新变异的作用；QTL 定位（如 Laurie et al. 2004）可以估计位点数目与效应大小。

</details>

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 育种者方程 | breeder's equation | 一代选择的响应等于狭义遗传力与选择差之积（R = h²S）；要求亲子回归为线性，且适合度只通过所测性状起作用 |
| 选择差 | selection differential | 按后代数加权的被选亲本平均表型与选择前群体均值之差，等于表型与相对适合度的协方差 |
| 选择响应 | response to selection | 子代平均表型与亲代选择前平均表型之差 |
| 选择强度 | selection intensity | 以表型标准差为单位的选择差；截断选择下只取决于保留的比例 |
| 选择准确度 | accuracy of selection | 选择所依据的指标与育种值之间的相关；按个体表型选择时等于遗传力的平方根 |
| 世代间隔 | generation interval | 子代出生时亲本的平均年龄；每年的遗传进展等于每代的进展除以它 |
| 实现遗传力 | realized heritability | 多代选择中累积选择响应对累积选择差的回归斜率 |
| 对照系 | control line | 与选择系在相同环境中维持、但不加选择的品系，用以扣除环境变化造成的趋势 |
| 双向选择 | two-way selection | 从同一基础群体出发分别向上、向下选择两个系，以二者之差衡量响应的实验设计 |
| Robertson–Price 恒等式 | Robertson–Price identity | 选择差等于性状与相对适合度之间的协方差 |
| 选择第二定理 | secondary theorem of selection | 性状的进化响应等于性状与相对适合度之间的加性遗传协方差，不需要关于选择如何作用于表型的模型 |
| 选择极限 | selection limit | 长期选择下响应停止时性状均值所达到的水平；在有限群体中取决于有效群体大小与选择强度之积 |
| 突变方差 | mutational variance | 每代由新突变引入的加性遗传方差 |
| 突变遗传力 | mutational heritability | 突变方差与环境方差之比，用于比较不同性状与物种的突变输入 |

## 参考文献

- Bulmer, M. G. (1971). The effect of selection on genetic variability. *The American Naturalist, 105*(943), 201–211. https://doi.org/10.1086/282718
- Dudley, J. W. (2007). From means to QTL: The Illinois long-term selection experiment as a case study in quantitative genetics. *Crop Science, 47*(S3), S20–S31. https://doi.org/10.2135/cropsci2007.04.0003IPBS
- Dudley, J. W., & Lambert, R. J. (2004). 100 generations of selection for oil and protein in corn. In J. Janick (Ed.), *Plant breeding reviews* (Vol. 24, Part 1, pp. 79–110). Wiley.（DOI 未核实）
- Hill, W. G. (1982). Rates of change in quantitative traits from fixation of new mutations. *Proceedings of the National Academy of Sciences of the United States of America, 79*(1), 142–145. https://doi.org/10.1073/pnas.79.1.142 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC345678)］
- Hill, W. G. (2010). Understanding and using quantitative genetic variation. *Philosophical Transactions of the Royal Society B: Biological Sciences, 365*(1537), 73–85. https://doi.org/10.1098/rstb.2009.0203 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2842708)］
- Hill, W. G. (2014). Applications of population genetics to animal breeding, from Wright, Fisher and Lush to genomic prediction. *Genetics, 196*(1), 1–16. https://doi.org/10.1534/genetics.112.147850 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3872177)］
- Kimura, M. (1962). On the probability of fixation of mutant genes in a population. *Genetics, 47*(6), 713–719. https://doi.org/10.1093/genetics/47.6.713 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210364)］
- Laurie, C. C., Chasalow, S. D., LeDeaux, J. R., McCarroll, R., Bush, D., Hauge, B., Lai, C., Clark, D., Rocheford, T. R., & Dudley, J. W. (2004). The genetic architecture of response to long-term artificial selection for oil concentration in the maize kernel. *Genetics, 168*(4), 2141–2155. https://doi.org/10.1534/genetics.104.029686 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1448749)］
- Lush, J. L. (1937). *Animal breeding plans*. Collegiate Press.
- Lynch, M. (1988). The rate of polygenic mutation. *Genetical Research, 51*(2), 137–148. https://doi.org/10.1017/S0016672300024150
- Morrissey, M. B., Kruuk, L. E. B., & Wilson, A. J. (2010). The danger of applying the breeder's equation in observational studies of natural populations. *Journal of Evolutionary Biology, 23*(11), 2277–2288.（DOI 未核实）
- Morrissey, M. B., Parker, D. J., Korsten, P., Pemberton, J. M., Kruuk, L. E. B., & Wilson, A. J. (2012). The prediction of adaptive evolution: Empirical application of the secondary theorem of selection and comparison to the breeder's equation. *Evolution, 66*(8), 2399–2410.（DOI 未核实）
- Pemberton, J. M. (2010). Evolution of quantitative traits in the wild: Mind the ecology. *Philosophical Transactions of the Royal Society B: Biological Sciences, 365*(1552), 2431–2438. https://doi.org/10.1098/rstb.2010.0108 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2935108)］
- Price, G. R. (1970). Selection and covariance. *Nature, 227*(5257), 520–521. https://doi.org/10.1038/227520a0
- Robertson, A. (1960). A theory of limits in artificial selection. *Proceedings of the Royal Society of London. Series B: Biological Sciences, 153*(951), 234–249. https://doi.org/10.1098/rspb.1960.0099

**网络资源**（访问日期 2027-01-01）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 8 The response to phenotypic selection. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/08%3A_The_Response_to_Phenotypic_Selection

---

**上一讲** [Day 059 · 亲属相似性与遗传力估计](day059-resemblance-relatives-heritability-estimation.md) ｜ **下一讲** [Day 061 · 多变量进化：Lande 方程与 G 矩阵](day061-multivariate-evolution-lande-g-matrix.md)
