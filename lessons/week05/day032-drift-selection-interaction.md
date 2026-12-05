# Day 032 · 漂变与选择的相互作用

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 5 周 遗传漂变与有效群体大小 ｜ **发布日期** 2026-12-04 ｜ **建议用时** 约 110 分钟（讲义 45′ · 主读 35′ · 练习 30′）
> **主读** Coop 讲义第 12 章 *The Impact of Genetic Drift on Selected Alleles*；Felsenstein《Theoretical Evolutionary Genetics》第 VII 章（选读）
> **关键词** fixation probability · Kimura's formula · backward equation · establishment probability · branching process · dominance · Haldane's sieve · scaled selection coefficient · effectively neutral · slightly deleterious mutation · nearly neutral theory · substitution rate

## 学习目标

完成本讲后，应能够：

1. 由扩散近似的后向方程推导 Kimura 固定概率公式，并说明它在中性、有利与有害三种情形下的极限；
2. 用分支过程论证有利新突变的存留概率约为杂合子选择优势的 2 倍，并说明子代数方差与 $N_e/N$ 的作用；
3. 计算不同显性度下有利新突变的固定概率，从定量上理解 Haldane 筛；
4. 用标度选择系数区分选择主导、漂变主导与近中性三种情形，并推导替代速率与 $N_e$ 的关系；
5. 评述 Popadin 等（2007）以体重作为 $N_e$ 的代理检验近中性理论的研究。

---

## 1 问题的提出

第 4 周把选择当作确定性的过程（Day 025–027），本周前三讲则只讨论漂变（Day 029–031）。真实群体中二者同时作用，由此产生两个基本问题：一个有利突变最终被固定的概率有多大？一个效应很小的突变，在什么条件下仍然"看得见"选择？

沿用 Day 025 与 Day 026 的记号：突变等位基因 $A$ 的频率为 $p$，基因型 $AA$、$Aa$、$aa$ 的相对适合度分别为 $1 + s$、$1 + hs$、$1$，其中 $s$ 为选择系数，$h$ 为显性度。新突变出现时几乎只存在于杂合子中，因此杂合子的选择优势 $hs$ 对它的早期命运最为关键。

在弱选择下，一代之内频率变化的期望与方差分别为

$$M(p) = E[\Delta p] \approx s\,p(1 - p)\left[h + (1 - 2h)p\right], \qquad V(p) = \mathrm{Var}(\Delta p) \approx \frac{p(1 - p)}{2N_e}.$$

前者来自选择（Day 026），后者来自漂变（Day 029、Day 031）。在加性情形（$h = 1/2$）下，$M(p) = s\,p(1 - p)/2$，二者之比 $2M/V = 2N_e s$ 与频率无关。选择推动频率的速度正比于 $s$，漂变的时间尺度正比于 $N_e$，两种力量的相对强弱因而由乘积 $N_e s$ 决定。本讲的结论都是这一判断的定量展开。

---

## 2 Kimura 固定概率公式

### 2.1 后向方程

Day 030 用后向方程求出了平均吸收时间，同样的方法可以求固定概率。记 $u(p)$ 为从频率 $p$ 出发最终固定的概率。经过一代，频率变为 $p + \Delta p$，于是 $u(p) = E[u(p + \Delta p)]$。把右边展开到二阶，得到

$$M(p)\,\frac{du}{dp} + \frac{V(p)}{2}\,\frac{d^{2}u}{dp^{2}} = 0, \qquad u(0) = 0, \quad u(1) = 1.$$

这是关于 $du/dp$ 的一阶线性方程，积分两次即得

$$u(p) = \frac{\int_0^{p} G(x)\,dx}{\int_0^{1} G(x)\,dx}, \qquad G(x) = \exp\left[-\int_0^{x}\frac{2M(y)}{V(y)}\,dy\right].$$

Kimura（1962）在 Haldane、Fisher 与 Wright 早期工作的基础上给出了这一结果：固定概率只取决于初始频率，以及每代频率变化的均值与方差。

### 2.2 加性选择

$h = 1/2$ 时，$2M/V = 2N_e s$，$G(x) = e^{-2N_e s x}$，于是

$$u(p) = \frac{1 - e^{-2N_e s p}}{1 - e^{-2N_e s}}.$$

Kimura（1962）原文以杂合子的选择优势（即本讲的 $s/2$）为 $s$，因此公式中出现的是 $4N_e s$。这一公式有三个极限。

第一，$s \to 0$ 时，分子与分母都可以线性化，$u(p) \to p$，回到 Day 030 的中性结果。

第二，新突变的初始频率为 $p = 1/2N$，其中 $N$ 为个体数。当 $2N_e s \gg 1$ 而 $s$ 很小时，分母接近 1，分子约为 $sN_e/N$，于是

$$u\left(\frac{1}{2N}\right) \approx s\,\frac{N_e}{N} = 2hs\,\frac{N_e}{N}.$$

在理想群体中（$N_e = N$），有利新突变的固定概率约为杂合子选择优势的 2 倍。例如 $N = N_e = 1000$、$s = 0.01$ 时，$u \approx 0.00995$，约为中性突变（$1/2000$）的 20 倍，但这个有利突变仍有 99% 的概率丢失；用转移矩阵的精确计算得到 0.00993（练习 1）。若 $N = 1000$ 而 $N_e = 250$，同一突变的固定概率降为约 0.0025：子代数方差越大，稀有的有利突变越容易在选择发挥作用之前被偶然丢失（Day 031）。

第三，对有害突变（$s < 0$），当 $2N_e|s| \gg 1$ 时，固定概率随 $N_e|s|$ 指数下降。$N = N_e = 1000$、$s = -0.01$ 时，$u \approx 2 \times 10^{-11}$。

### 2.3 显性度的影响

对一般的 $h$，由 2.1 节的公式得 $G(x) = \exp\{-2N_e s[2hx + (1 - 2h)x^{2}]\}$。新突变出现时频率很低，而 $G(x)$ 在 $x$ 很小的范围内就已大幅下降，起决定作用的是一次项，也就是杂合子中的效应。当 $h \gg 1/\sqrt{8N_e s}$ 时，$u \approx 2hs\,N_e/N$；完全隐性时（$h = 0$）只剩二次项，$u \approx \sqrt{2N_e s/\pi}\,/N$。

以 $N = N_e = 10^{4}$、$s = 0.1$ 为例，$h = 1$、0.5、0.05 与 0 时，新突变的固定概率依次约为 0.18、0.095、0.011 与 0.0025（练习 4）。完全隐性的有利突变虽然仍是中性突变（$5 \times 10^{-5}$）的约 50 倍，却只有加性突变的约 1/38。这就是 Day 026 所述 Haldane 筛的定量依据：在由新突变推动的适应中，能逃脱早期丢失的主要是在杂合子中就表现出优势的突变。

---

## 3 分支过程：为什么是 2 倍

### 3.1 Haldane 的近似

Haldane（1927）讨论了只出现少数几次的新突变的命运，并用分支过程得到了"约为 2 倍"的近似。下面给出这一论证的标准形式。突变稀有时，几乎每个突变拷贝都位于不同的杂合子中，彼此独立地繁殖；设每个拷贝留下的拷贝数服从均值为 $1 + hs$ 的泊松分布。记 $q$ 为这一谱系最终灭绝的概率。第一代留下 $k$ 个拷贝时，全部灭绝的概率为 $q^{k}$，对 $k$ 取期望得到

$$q = \exp\left[-(1 + hs)(1 - q)\right].$$

$hs = 0$ 时只有解 $q = 1$，与 Day 030 第 3.3 节的结论一致：在这一近似下，中性新突变终将丢失。$hs > 0$ 时出现小于 1 的解。记**存留概率**（establishment probability）$\pi = 1 - q$，对右边展开到 $\pi^{2}$ 项，得到 $\pi \approx 2hs/(1 + hs)^{2} \approx 2hs$。数值上，$hs = 0.01$ 时 $\pi = 0.0197$，$hs = 0.1$ 时 $\pi = 0.176$：$hs$ 较大时，$2hs$ 会明显高估（练习 3）。

### 3.2 子代数方差与 Nₑ/N

这一论证并不依赖于泊松分布的细节。对一般的子代数分布，设每个拷贝留下的拷贝数均值为 $1 + hs$、方差为 $\sigma^{2}$，同样的展开给出

$$\pi \approx \frac{2hs}{\sigma^{2}}.$$

Wright–Fisher 群体中 $\sigma^{2} \approx 1$。一般地，若个体留下的拷贝数方差为 $V_k$（Day 031），每个拷贝按孟德尔分离以 1/2 的概率传给每个后代，则 $\sigma^{2} = (2 + V_k)/4$；由 Day 031 的 $N_e \approx 4N/(V_k + 2)$ 可知 $N_e/N \approx 1/\sigma^{2}$。于是 $\pi \approx 2hs\,N_e/N$，与扩散近似的结果一致。繁殖成功的随机性越大，有利突变越容易在稀有阶段丢失。

### 3.3 命运在稀有阶段决定

由 2.2 节的公式还可以看出，有利突变的命运主要在稀有阶段决定。$N_e = N$、$s = 0.02$ 时，一个已有 $i$ 个拷贝的突变最终固定的概率约为 $1 - e^{-si}$：1 个拷贝时为 0.02，10 个时为 0.18，50 个（即 $1/s$）时为 0.63，150 个时为 0.95。拷贝数一旦达到 $1/s$ 的数倍，选择便主导了此后的轨迹，频率近似沿 Day 025 的确定性 S 形曲线上升。Coop 讲义第 12 章也是从"所有携带者都没有留下后代"这一事件出发推导丢失概率的，可与本节对照。

### 3.4 有利突变的固定时间

有利突变一旦存留，固定所需的时间远短于中性突变。在 Day 025 的确定性模型中，加性选择使频率的对数几率每代约增加 $s/2$，因此从 $1/2N$ 上升到 $1 - 1/2N$ 约需 $(4/s)\ln(2N)$ 代。$N = 1000$、$s = 0.02$ 时，确定性递推需要 1536 代；用转移矩阵精确计算的条件固定时间却只有约 852 代。作为对照，同一群体中中性突变的条件固定时间约为 3996 代，即约 $4N$ 代（Day 030）。$s = 0.1$ 时，条件固定时间约为 242 代，确定性递推为 320 代（代码验算）。

条件固定时间短于确定性预期，原因在于取条件本身：最终固定的突变，往往在稀有阶段恰好比平均情形增长得更快，否则它多半已经丢失。有利突变的快速固定还会带动与之连锁的中性变异一起上升，这是 Day 052 将讨论的选择清除的基础。

---

## 4 Nₑs：有效中性与近中性

### 4.1 三种情形

记**标度选择系数**（scaled selection coefficient）$S = 2N_e s$（加性情形，等于 $4N_e$ 乘以杂合子的选择优势）。$N_e = N$ 时，由 2.2 节的公式，新突变的固定概率与中性突变之比为

$$\frac{u}{1/2N} \approx \frac{S}{1 - e^{-S}}.$$

这一函数把突变分为三类。$|S| \ll 1$ 时，比值接近 1：$S = 0.1$ 与 $-0.1$ 时分别为 1.05 与 0.95，突变的命运与中性突变几乎没有区别，即 Day 017 所说的**有效中性**。$|S| \gg 1$ 时，选择起主导作用：有利突变的比值约为 $S$，有害突变的比值随 $|S|$ 指数下降，$S = -10$ 时只有 $4.5 \times 10^{-4}$。$|S|$ 在 1 附近时，选择与漂变都不可忽略：$S = -1$ 的有害突变仍以中性突变 58% 的概率固定，$S = 1$ 的有利突变也只比中性突变高 58%。效应处于这一范围的有害突变称为**轻微有害突变**（slightly deleterious mutation）。

有效中性因此不是突变本身的属性，而是由突变与群体共同决定的状态。同样 $s = -0.001$ 的突变，在 $N = 100$ 的群体中（$S = -0.2$）以中性突变约 90% 的概率固定，在 $N = 10^{4}$ 的群体中（$S = -20$）固定概率只有中性突变的约 $4 \times 10^{-8}$（练习 1）。以 $|N_e s| \approx 1$ 作为有效中性的界线（Day 017）只是粗略的约定；上面的函数表明，选择的效力随 $|S|$ 连续变化。

### 4.2 替代速率与近中性理论

群体每代产生 $2N\mu$ 个新突变（$\mu$ 为每个拷贝每代的突变率），每个以 $u$ 的概率固定，替代速率为 $k = 2N\mu\,u$。$N_e = N$ 时，

$$k = \mu\,\frac{S}{1 - e^{-S}}.$$

中性时 $k = \mu$，与群体大小无关（Day 004、Day 030）。有利突变的替代速率约为 $\mu S = 2N_e s\mu$，随 $N_e$ 增大；有害突变的替代速率约为 $\mu|S|e^{-|S|}$，随 $N_e$ 迅速减小。因此，若相当一部分突变的效应落在 $|S| \approx 1$ 附近，分子进化速率就会依赖于群体大小：小群体会固定更多的轻微有害突变。这是 Ohta（1973）提出的近中性理论的核心论点（Day 004、Day 017）。同一逻辑也是 Day 016 所述漂变障碍假说的基础：当进一步改进带来的选择优势小到与 $1/N_e$ 相当时，漂变便会淹没选择（Lynch et al. 2016）。

以上推导假定各位点独立演化。连锁位点上的选择会降低局部的有效群体大小，使选择的效力进一步下降（Day 052–053）。

---

## 5 案例研究：大型哺乳动物线粒体基因中的轻微有害替换

**问题** 近中性理论预测，$N_e$ 较小的物种会积累更多轻微有害的氨基酸替换。大多数哺乳动物缺少直接的 $N_e$ 估计，检验这一预测需要一个代理变量。

**方法** Popadin 等（2007）分析了 110 种哺乳动物全部 13 个线粒体蛋白编码基因。他们以体重作为 $N_e$ 的代理，依据是体重与群体大小之间几乎普遍存在的负相关，并比较了大型与小型哺乳动物两组（各 55 种，平均体重约为 369.5 千克与 275 克）的分子进化特征。主要指标是非同义替换速率与同义替换速率之比（Ka/Ks，又记作 dN/dS；Day 072）。同义替换近似中性，以它作分母可以扣除突变率与分化时间的差异。

**结果** 大型哺乳动物的 Ka/Ks 比小型哺乳动物高约 43%；**激进氨基酸替换**（radical amino acid substitution，即改变氨基酸理化性质类别的替换）相对于保守替换的积累速率高 8%–40%，具体数值取决于氨基酸的分类方式；现生物种与重建的祖先之间的氨基酸差异高约 6%（Popadin et al. 2007）。

**意义** 第一，结果的方向符合近中性理论：在 $N_e$ 较小的谱系中，更多轻微有害的氨基酸替换逃过了**净化选择**（purifying selection）。第二，作者推测，线粒体蛋白编码基因中轻微有害突变的积累，可能是大型哺乳动物衰退或灭绝的因素之一；这一推测还需要独立的证据。第三，推断依赖于一系列假定。体重只是 $N_e$ 的间接代理，而长期 $N_e$ 由群体历史中的低谷主导（Day 031）；体重还与世代时间、代谢速率和寿命相关，这些因素可能改变突变过程或功能约束；Ka/Ks 升高也可能来自正选择，而不只是净化选择的减弱；若同义位点在较深的分歧中趋于饱和，Ks 会被低估。此外，线粒体基因组不重组，整个基因组作为一个连锁单位遗传，连锁位点之间的干扰会进一步削弱选择（Day 053）。区分这些解释，需要直接的 $N_e$ 估计、核基因的比较，以及在其他类群中的重复检验。

---

## 今日学习材料（均可免费获取）

| 类型 | 材料 | 说明 |
|---|---|---|
| 必读 | Coop，*Population and Quantitative Genetics*：[第 12 章 The Impact of Genetic Drift on Selected Alleles](https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/12%3A_The_Impact_of_Genetic_Drift_on_Selected_Alleles) | 强选择的等位基因在稀有时被漂变丢失的概率，例如选择系数为 1% 的新突变约有 98% 的概率丢失，约 25 分钟 |
| 选读 | Felsenstein，[*Theoretical Evolutionary Genetics*](https://felsenst.github.io/pgbook/pgbook.html) | 第 VII 章 Genetic drift and other evolutionary forces，约 20 分钟 |
| 精读 | Kimura（1962）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210364) | 固定概率的一般公式及其特例 |
| 选读 | Patwa & Wahl（2008）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2607448) | 有利突变固定概率研究的历史回顾 |
| 选读 | Popadin et al.（2007）：[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1948928) | 案例研究原文 |

---

## 思考与练习

1. **（计算）** 设 $N_e = N = 1000$，选择为加性。(a) 分别计算 $s = 0.01$、0.001、$-0.001$、$-0.01$ 的新突变的固定概率，以及它们与中性突变固定概率之比。(b) 同样 $s = -0.001$ 的突变，在 $N = N_e = 100$ 与 $N = N_e = 10^{4}$ 的群体中，固定概率与中性之比各是多少？(c) 若 $N = 1000$ 而 $N_e = 250$，$s = 0.01$ 的新突变的固定概率是多少？
2. **（推导）** (a) 由 $u(p) = E[u(p + \Delta p)]$ 推导后向方程及其一般解。(b) 由一般解得到加性选择下的 $u(p)$。(c) 证明 $s \to 0$ 时 $u(p) \to p$，以及 $2N_e s \gg 1$ 时 $u(1/2N) \approx sN_e/N$。(d) 为什么新突变的固定概率同时依赖于 $N$ 与 $N_e$？
3. **（计算）** (a) 求解 $1 - \pi = \exp[-(1 + hs)\pi]$，计算 $hs = 0.005$、0.01、0.05、0.1 时的存留概率，并与 $2hs$ 比较。(b) 若每个拷贝留下的拷贝数服从均值为 $1 + hs$、方差为 3 的负二项分布，存留概率是多少？与 $2hs/3$ 比较。(c) 证明 $\sigma^{2} = (2 + V_k)/4$，并说明它与 Day 031 的 $N_e/N$ 的关系。
4. **（计算）** 设 $N = N_e = 10^{4}$、$s = 0.1$。(a) 用 2.3 节的积分公式计算 $h = 1$、0.5、0.05、0 时新突变的固定概率，并分别与 $2hs$ 及隐性近似 $\sqrt{2N_e s/\pi}\,/N$ 比较。(b) 它们各是中性突变的多少倍？这一结果如何解释 Haldane 筛？(c) 对 $N = 500$，用精确的转移矩阵检验 $h = 0.5$ 与 $h = 0$ 时的扩散近似。
5. **（计算与概念）** 设同义突变为中性；非同义突变中 30% 为中性，70% 为加性的轻微有害突变，$s = -5 \times 10^{-5}$。物种 A 与物种 B 的 $N_e = N$ 分别为 $10^{4}$ 与 $10^{5}$。(a) 计算两物种中有害类别的 $S$。(b) 计算该类别的相对替代速率 $k/\mu$。(c) 计算两物种的期望 Ka/Ks。(d) 结合近中性理论与漂变障碍假说解释结果；若同时存在一部分有利突变，结论会如何变化？
6. **（文献评论）** 关于 Popadin 等（2007）：(a) 为什么用 Ka/Ks 而不是只用 Ka？(b) 以体重作为 $N_e$ 的代理有什么依据与局限？(c) 除了近中性理论，还有哪些因素可能使大型哺乳动物的线粒体 Ka/Ks 升高？(d) 什么样的补充证据能使结论更可靠？

<details>
<summary>答案要点</summary>

1. (a) $s = 0.01$：$S = 20$，$u \approx 0.00995$，为中性的 19.9 倍；$s = 0.001$：$S = 2$，$u \approx 0.00116$，2.31 倍；$s = -0.001$：$S = -2$，$u \approx 1.57 \times 10^{-4}$，0.313 倍；$s = -0.01$：$S = -20$，$u \approx 2.1 \times 10^{-11}$，约 $4.1 \times 10^{-8}$ 倍。精确的 Wright–Fisher 转移矩阵计算给出前三者为 0.00993、0.001156 与 $1.565 \times 10^{-4}$。(b) $N = 100$：$S = -0.2$，约为中性的 0.90 倍；$N = 10^{4}$：$S = -20$，约为 $4.1 \times 10^{-8}$ 倍。(c) $u = (1 - e^{-0.0025})/(1 - e^{-5}) \approx 0.0025$，即 $sN_e/N$，只有 $N_e = N$ 时的约 1/4（代码验算）。
2. (a) 展开 $E[u(p + \Delta p)] \approx u(p) + M u' + \frac{1}{2}V u''$，代入 $u(p) = E[u(p + \Delta p)]$ 即得方程。令 $y = du/dp$，则 $dy/dp = -(2M/V)y$，故 $y \propto G(p)$；再积分一次，并用 $u(0) = 0$ 与 $u(1) = 1$ 确定常数。(b) $\int_0^{p} e^{-2N_e s x}dx = (1 - e^{-2N_e s p})/(2N_e s)$，两积分之比即为所求。(c) $s \to 0$ 时 $1 - e^{-a} \approx a$，比值趋于 $p$；$p = 1/2N$ 时分子 $1 - e^{-sN_e/N} \approx sN_e/N$，而 $2N_e s \gg 1$ 时分母趋于 1。(d) 初始频率 $1/2N$ 由个体数决定，漂变相对于选择的强度由 $N_e$ 决定；等价地说，子代数方差越大，稀有突变在选择起作用之前越容易丢失。
3. (a) 存留概率依次约为 0.00993、0.0197、0.0937 与 0.176，而 $2hs$ 为 0.01、0.02、0.1 与 0.2；$hs$ 越大，$2hs$ 高估得越多。(b) 依次约为 0.00335、0.00672、0.0346 与 0.0712，而 $2hs/3$ 为 0.00333、0.00667、0.0333 与 0.0667（代码验算）。(c) 设某个体贡献 $k$ 个拷贝，其中某一特定拷贝被传递的次数服从二项分布，$k$ 次试验、成功概率 1/2。由全方差公式，方差为 $E[k]/4 + \mathrm{Var}(k)/4 = (2 + V_k)/4$。Day 031 的 $N_e \approx 4N/(V_k + 2)$ 正是 $N/\sigma^{2}$，于是 $2hs/\sigma^{2} \approx 2hs\,N_e/N$。
4. (a) $h = 1$：$u \approx 0.181$（$2hs = 0.2$）；$h = 0.5$：0.0952（0.1）；$h = 0.05$：0.0107（0.01）；$h = 0$：0.00252，与隐性近似 0.00252 一致。(b) 中性固定概率为 $5 \times 10^{-5}$，四者依次约为其 3600、1900、210 与 50 倍。有利突变能否存留主要取决于它在杂合子中的效应，隐性有利突变即使在纯合时优势很大，也很少能从单个拷贝发展起来，因此由新突变推动的适应偏向显性或部分显性的突变。(c) $N = 500$ 时，精确计算给出 $h = 0.5$ 为 0.0936、$h = 0$ 为 0.01125，扩散近似为 0.0952 与 0.01128（代码验算）。
5. (a) A：$S = 2 \times 10^{4} \times (-5 \times 10^{-5}) = -1$；B：$S = -10$。(b) A：$k/\mu = 0.582$；B：$k/\mu \approx 4.5 \times 10^{-4}$，相差约 1280 倍。(c) A：$0.3 + 0.7 \times 0.582 \approx 0.707$；B：$0.3 + 0.7 \times 0.00045 \approx 0.300$（代码验算）。(d) 群体越小，越多的轻微有害突变表现为有效中性并被固定，Ka/Ks 越高；漂变障碍假说是同一逻辑在性状改进上的推论。若同时存在有利突变，它们的替代速率随 $N_e$ 增大，会部分抵消上述趋势；因此 Ka/Ks 与 $N_e$ 的关系取决于有害与有利突变的相对比例及其效应分布。
6. (a) Ks 反映突变率与分化时间（假定同义替换中性），以它为分母可以扣除谱系之间突变率与时间的差异，Ka/Ks 才能反映选择的效力。(b) 依据是体重与种群数量之间的负相关；局限在于体重并不直接度量 $N_e$，长期 $N_e$ 还受群体历史与繁殖方式影响，而且体重与世代时间、代谢速率和寿命等相关。(c) 大型哺乳动物线粒体蛋白所受的功能约束可能不同；部分非同义替换可能是适应性的；同义位点的饱和会低估 Ks；线粒体不重组，连锁干扰的强度可能因谱系而异；物种之间的系统发育非独立性也需要考虑。(d) 由核基因多样性直接估计的 $N_e$；对核基因的同类分析；在其他类群中的重复检验；考虑系统发育关系的比较方法；以及区分正选择与净化选择减弱的分析。

</details>

---

## 关键术语

| 中文 | English | 释义 |
|---|---|---|
| 存留概率 | establishment probability | 有利新突变在稀有阶段逃脱随机丢失、进入由选择主导的增长阶段的概率；在理想的大群体中约为杂合子选择优势的 2 倍 |
| 标度选择系数 | scaled selection coefficient | 有效群体大小与选择系数之积（常写作 2Nₑs 或 4Nₑs），衡量选择相对于漂变的强度 |
| 轻微有害突变 | slightly deleterious mutation | 有害效应与有效群体大小的倒数同数量级、命运同时受选择与漂变影响的突变 |
| 净化选择 | purifying selection | 降低有害突变频率并将其清除的选择 |
| 激进氨基酸替换 | radical amino acid substitution | 使氨基酸改变为理化性质（如电荷、极性或体积）不同类别的替换；与保守替换相对 |

---

## 参考文献

- Haldane, J. B. S. (1927). A mathematical theory of natural and artificial selection, Part V: Selection and mutation. *Proceedings of the Cambridge Philosophical Society, 23*, 838–844. https://doi.org/10.1017/S0305004100015644
- Kimura, M. (1962). On the probability of fixation of mutant genes in a population. *Genetics, 47*(6), 713–719. https://doi.org/10.1093/genetics/47.6.713 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210364)］
- Lynch, M., Ackerman, M. S., Gout, J.-F., Long, H., Sung, W., Thomas, W. K., & Foster, P. L. (2016). Genetic drift, selection and the evolution of the mutation rate. *Nature Reviews Genetics, 17*(11), 704–714. https://doi.org/10.1038/nrg.2016.104
- Ohta, T. (1973). Slightly deleterious mutant substitutions in evolution. *Nature, 246*(5428), 96–98. https://doi.org/10.1038/246096a0
- Patwa, Z., & Wahl, L. M. (2008). The fixation probability of beneficial mutations. *Journal of the Royal Society Interface, 5*(28), 1279–1289. https://doi.org/10.1098/rsif.2008.0248 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2607448)］
- Popadin, K., Polishchuk, L. V., Mamirova, L., Knorre, D., & Gunbin, K. (2007). Accumulation of slightly deleterious mutations in mitochondrial protein-coding genes of large versus small mammals. *Proceedings of the National Academy of Sciences of the United States of America, 104*(33), 13390–13395. https://doi.org/10.1073/pnas.0701256104 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1948928)］

**网络资源**（访问日期 2026-12-04）

- Coop, G. (n.d.). *Population and quantitative genetics*, Chapter 12 The impact of genetic drift on selected alleles. LibreTexts. https://bio.libretexts.org/Bookshelves/Genetics/Population_and_Quantitative_Genetics_(Coop)/12%3A_The_Impact_of_Genetic_Drift_on_Selected_Alleles
- Felsenstein, J. (n.d.). *Theoretical evolutionary genetics*. https://felsenst.github.io/pgbook/pgbook.html

---

**上一讲** [Day 031 · 有效群体大小 Nₑ](day031-effective-population-size.md) ｜ **下一讲** [Day 033 · 突变–漂变平衡与中性多样性](day033-mutation-drift-equilibrium.md)
