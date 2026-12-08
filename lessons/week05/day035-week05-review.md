# Day 035 · 第 5 周复盘：遗传漂变与有效群体大小

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 5 周 ｜ **发布日期** 2026-12-07 ｜ **建议用时** 约 90 分钟
> **本周讲次** Day 029 至 Day 034
> **精读文献** Kimura（1962）

## 1 本周知识结构

```mermaid
flowchart TD
  A["有限群体的随机抽样：Wright–Fisher 与 Moran 模型<br/>Day 029"] --> B["杂合度丢失、固定概率与固定时间<br/>Day 030"]
  B --> C["有效群体大小 Nₑ<br/>Day 031"]
  C --> D["漂变与选择：固定概率与 Nₑs<br/>Day 032"]
  C --> E["漂变与突变：θ = 4Nₑμ<br/>Day 033"]
  W["第 4 周：确定性的选择模型"] --> D
  W --> F["突变与选择：平衡频率与遗传负荷<br/>Day 034"]
  D --> G["第 6 周：迁移、群体结构与近交"]
  E --> G
  F --> G
```

本周把"群体大小有限"这一事实引入群体遗传学，内容可以分为三层。第一层是**漂变本身**：Wright–Fisher 模型与 Moran 模型把漂变表述为有吸收态的马尔可夫链，由此得到中性进化的三个基准结果，即杂合度每代按比例丢失 $1/2N$、中性等位基因的固定概率等于其初始频率、新的中性突变若最终固定平均需要约 $4N$ 代；扩散近似说明，微观机制不同的模型只在时间尺度上有差别。第二层是**真实群体**：有效群体大小把性比、繁殖成功的差异与群体大小的波动概括为一个数，使理想模型的结论可以沿用到真实群体。第三层是**漂变与其他力量的平衡**：与选择相遇时，二者的相对强弱由 $N_e s$ 决定；与突变相遇时，中性多样性由 $\theta = 4N_e\mu$ 决定；突变与选择之间的平衡则给出有害等位基因的频率与遗传负荷。三组结果都是"一种力量输入或推动变异、另一种力量消除变异"的平衡。下一周加入迁移，同样的思路将用于分析群体结构。

---

## 2 核心结论

1. 在 Wright–Fisher 模型中，下一代的拷贝数服从二项分布，每代频率变化的期望为 0、方差为 $p(1 - p)/2N$；频率构成一个有吸收态的马尔可夫链，没有新变异输入时群体终将固定或丢失（Wright 1931）。Moran 模型中个体后代数的方差约为 Wright–Fisher 模型的 2 倍，漂变相当于大小减半的 Wright–Fisher 群体（Moran 1958）；在大群体中，二者按各自的时间尺度收敛到同一个扩散过程（Feller 1951）（Day 029）。
2. 杂合度每代按比例丢失 $1/2N$，$H_t \approx H_0 e^{-t/2N}$；群体内部丢失的杂合度恰好转化为重复群体之间频率方差的增长。中性等位基因最终固定的概率等于其初始频率，新突变只以 $1/2N$ 的概率固定；最终固定的新中性突变平均需要约 $4N$ 代（Kimura & Ohta 1969），最终丢失的突变平均只存在约 $2\ln(2N)$ 代（Day 030）。
3. 有效群体大小是"产生同样漂变的理想群体的大小"（Wright 1931）。近交有效大小与方差有效大小在简单情形下相同，在较复杂的情形下需要区分（Kimura & Crow 1963），群体大小变化就是一例；由序列多样性推断的通常是溯祖有效大小。两性数目不等、子代数方差大与群体大小波动都使 $N_e$ 低于 $N$，长期 $N_e$ 近似为各代大小的调和平均，由最小的几代主导。野生群体 $N_e/N$ 的全面估计平均只有 0.10–0.11（Frankham 1995），被过度捕捞的真鲷群体中 $N_e$ 比普查大小小约五个数量级（Hauser et al. 2002）（Day 031）。
4. 漂变与选择同时作用时，固定概率由 Kimura（1962）的扩散公式给出，加性选择下为 $u(p) = (1 - e^{-2N_e s p})/(1 - e^{-2N_e s})$。有利新突变的固定概率约为 $2hs\,N_e/N$，多数有利突变仍会丢失；分支过程给出同样的"约 2 倍"（Haldane 1927），有利突变的命运主要在稀有阶段决定。新突变的命运取决于它在杂合子中的效应，这是 Haldane 筛的定量依据（Day 032）。
5. 选择的效力由标度选择系数 $S = 2N_e s$ 决定：$|S| \ll 1$ 时突变有效中性，$|S| \gg 1$ 时选择起主导作用，$|S|$ 在 1 附近时二者都不可忽略。替代速率 $k = \mu S/(1 - e^{-S})$ 在中性时等于 $\mu$，轻微有害突变的替代速率随 $N_e$ 增大而下降，这是近中性理论的核心论点（Ohta 1973）；大型哺乳动物线粒体基因中较高的 Ka/Ks 与这一预测的方向一致（Popadin et al. 2007）（Day 032）。
6. 突变与漂变达到平衡时，无限等位基因模型的期望杂合度约为 $\theta/(1 + \theta)$，无限位点模型下核苷酸多样性的期望为 $\theta$。Ewens（1972）的抽样公式表明，给定样本中的等位基因数时，等位基因构成的分布与 $\theta$ 无关，由此可以构建 Ewens–Watterson 检验（Watterson 1978）。多样性丢失得快、恢复得慢，趋向平衡的速率约为 $1/2N_e + 2\mu$；在逐步突变模型下，同样 $\theta$ 的平衡杂合度较低（Ohta & Kimura 1973）（Day 033）。
7. 突变–选择平衡的频率在部分显性时约为 $\mu/hs$，完全隐性时约为 $\sqrt{\mu/s}$；平衡负荷约为 $2\mu$ 或 $\mu$，与选择系数无关（Haldane 1937；Muller 1950）。按效应相乘、以无突变基因型为参照，全基因组的平均适合度约为 $e^{-U}$；把负荷解释为个体之间相对适合度的差异，可以化解人类的突变负荷悖论（Lesecque et al. 2012）。一次加性替代的代价约为 $2\ln(1/p_0)$，与选择强度基本无关；Haldane（1957）据此推出的进化速度上限，是 Kimura（1968）提出中性理论的论据之一（Day 034）。

---

## 3 公式与模型速查

| 模型或公式 | 表达式 | 主要假设 | 出处 |
|---|---|---|---|
| Wright–Fisher 单代矩 | $E[\Delta p] = 0$，$\mathrm{Var}(\Delta p) = p(1 - p)/2N$ | $N$ 个二倍体，世代不重叠，中性 | Day 029 |
| 转移矩阵的特征值 | $\lambda_k = \prod_{j=1}^{k-1}(1 - j/2N)$，$\lambda_2 = 1 - 1/2N$ | 中性 Wright–Fisher 模型 | Day 029 |
| Moran 模型 | 每代 $\mathrm{Var}(\Delta p) \approx 2p(1 - p)/M$ | $M$ 个拷贝，$M$ 步约为一代 | Day 029 |
| 杂合度的丢失 | $H_t = H_0(1 - 1/2N)^{t} \approx H_0 e^{-t/2N}$ | 中性，无突变与迁移 | Day 030 |
| 群体间频率方差 | $\mathrm{Var}(p_t) = p_0 q_0 F_t$ | 重复群体，中性 | Day 030 |
| 中性固定概率 | $u(p_0) = p_0$；新突变为 $1/2N$ | 中性 | Day 030 |
| 平均吸收时间 | $\bar t(p) = -4N[p\ln p + (1 - p)\ln(1 - p)]$ | 扩散近似 | Day 030 |
| 新中性突变的条件时间 | $\bar t_1 \approx 4N$，$\bar t_0 \approx 2\ln(2N)$ | 扩散近似 | Day 030 |
| 两性数目不等 | $N_e = 4N_m N_f/(N_m + N_f)$ | 随机交配 | Day 031 |
| 子代数方差 | $N_e = (4N - 2)/(V_k + 2)$ | 群体大小恒定 | Day 031 |
| 群体大小波动 | $1/N_e \approx (1/t)\sum_{i} 1/N_i$ | 各代 $N_i$ 都较大 | Day 031 |
| 性染色体与线粒体 | $N_{e,X} = 9N_m N_f/(4N_m + 2N_f)$，$N_{e,Y} = N_m/2$，$N_{e,\mathrm{mt}} = N_f/2$ | XY 型性别决定 | Day 031 |
| 时间法 | $\hat N_e \approx t/(2[\hat F - 1/(2S_0) - 1/(2S_t)])$ | 封闭群体，世代不重叠 | Day 031 |
| Kimura 固定概率 | $u(p) = (1 - e^{-2N_e s p})/(1 - e^{-2N_e s})$ | 加性，弱选择，扩散近似 | Day 032 |
| 有利新突变 | $u \approx 2hs\,N_e/N$；完全隐性时 $u \approx \sqrt{2N_e s/\pi}/N$ | $2N_e s \gg 1$，$s$ 小 | Day 032 |
| 分支过程 | 存留概率 $\approx 2hs/\sigma^{2}$ | 突变稀有，子代数方差为 $\sigma^{2}$ | Day 032 |
| 替代速率 | $k = \mu S/(1 - e^{-S})$，$S = 2N_e s$ | $N_e = N$，加性，位点独立 | Day 032 |
| 无限等位基因模型 | $\hat H \approx \theta/(1 + \theta)$，$\theta = 4N_e\mu$ | 突变–漂变平衡 | Day 033 |
| Ewens 抽样公式 | $E[K_n] = \sum_{i=0}^{n-1}\theta/(\theta + i)$ | 无限等位基因模型，平衡 | Day 033 |
| 无限位点模型 | $E[\pi] = \theta$（按位点计） | 每个位点的 $\theta$ 很小 | Day 033 |
| 逐步突变模型 | $\hat H = 1 - 1/\sqrt{1 + 2\theta}$ | 每次突变改变一步 | Day 033 |
| 趋向平衡的速率 | 每代约 $1/2N_e + 2\mu$ | 无限等位基因模型 | Day 033 |
| 突变–选择平衡 | 单倍体 $\mu/s$；部分显性 $\mu/hs$；完全隐性 $\sqrt{\mu/s}$ | $\mu \ll hs$，无限大群体 | Day 034 |
| 突变负荷 | 部分显性 $L \approx 2\mu$，隐性 $L = \mu$；$\bar w \approx e^{-U}$ | 效应相乘，以无突变基因型为参照 | Day 034 |
| 选择的代价 | $D \approx 2\ln(1/p_0)$ | 加性，弱选择 | Day 034 |

---

## 4 综合练习

1. **（计算与模拟）** Buri（1956）的一组实验有 107 个重复群体，每代各由 16 个个体（8 雌 8 雄）繁殖，bw75 的初始频率为 0.5；到第 19 代，58 个群体已经固定或丢失（Day 029）。(a) 把每个群体看作理想的 Wright–Fisher 群体，分别取 $N = 16$ 与 $N_e = 9$，计算第 19 代时杂合度保留的比例，以及群体已被吸收的概率（提示：用转移矩阵计算 $\boldsymbol{\pi}_{19} = \boldsymbol{\pi}_0\mathbf{P}^{19}$）。(b) 各群体相互独立。分别在两种情形下，求第 19 代被吸收的群体数的期望与 95% 范围，并判断观察值 58 与哪一种情形相符。(c) 用 PopG（Felsenstein, n.d.）、learnPopGen（Revell 2019）的 `genetic.drift()`，例如 `genetic.drift(p0 = 0.5, Ne = 9, nrep = 107, time = 19)`，或自编程序，模拟 107 个重复群体 19 代，比较 $N = 16$ 与 $N = 9$ 时第 19 代的频率分布。
2. **（计算）** 设 $N_e = N = 100$。(a) 50 代与 200 代后，期望杂合度各保留多少？半衰期是多少代？(b) 从 $p = 0.1$ 出发，平均吸收时间、条件固定时间与条件丢失时间各是多少？验证 $\bar t = p\,\bar t_1 + (1 - p)\,\bar t_0$。(c) 一个新的中性突变最终固定的概率是多少？条件固定时间与条件丢失时间的近似值各是多少？
3. **（计算）** (a) 某繁殖群体有 50 个雄性与 150 个雌性。求常染色体、X 染色体、Y 染色体与线粒体 DNA 的有效大小，以及 X 染色体与常染色体有效大小之比。(b) 某群体连续 5 代的大小为 1000、1000、20、1000、1000。求调和平均与算术平均，并比较 5 代后杂合度保留比例的精确值与按两种平均计算的近似值。(c) $N = 200$、$V_k = 8$ 时，$N_e$ 是多少？(d) 在同一群体中相隔 5 代两次取样，每次 100 个个体，测得标准化方差 $\hat F = 0.04$。用时间法估计 $N_e$；若不扣除取样误差，估计值是多少？
4. **（模拟与计算）** 在 $N = N_e = 50$ 的理想群体中，等位基因 $A$ 的初始频率为 0.1，基因型 $AA$、$Aa$、$aa$ 的适合度为 1.05、1.025、1（即 $s = 0.05$，$h = 1/2$）。(a) 用 Kimura 公式计算 $A$ 最终固定的概率，并与中性及 $s = -0.05$ 的情形比较。(b) 模拟 100 个重复群体 500 代，统计固定的群体数，并与 (a) 比较。可用 learnPopGen 的 `drift.selection(p0 = 0.1, Ne = 50, w = c(1.05, 1.025, 1), ngen = 500, nrep = 100)`（参数 `w` 依次为 $AA$、$Aa$、$aa$ 的适合度），也可以自编程序：每代先按选择计算期望频率，再从 $2N$ 个拷贝中二项抽样。不同软件的抽样细节可能不同，使用前应查阅其文档。单次 100 个重复的模拟能否区分 Kimura 公式与精确值之间的差别？(c) 若 $A$ 是一个新突变（$p = 1/2N$），其固定概率是多少？若个体数仍为 50 而 $N_e = 25$ 呢？
5. **（计算）** 某微卫星位点的突变率设为 $\mu = 5 \times 10^{-4}$（假设值），$N_e = 1000$。(a) 求 $\theta$，以及无限等位基因模型与逐步突变模型下的平衡杂合度。(b) 按无限等位基因模型，50 个基因的样本中等位基因数的期望是多少？(c) 在另一个群体中观察到杂合度为 0.6。分别按两种模型反推 $\theta$ 与 $N_e$（$\mu$ 同上）。(d) 按无限等位基因模型，若群体在一次瓶颈后恢复到 $N_e = 1000$，杂合度与平衡值之差的半衰期约为多少代？若 $\mu = 10^{-8}$（单个核苷酸位点）呢？
6. **（计算）** 某致病等位基因的突变率为 $\mu = 2 \times 10^{-6}$，纯合子的适合度降低 $s = 0.5$。(a) 若完全隐性，求平衡频率、患者频率与平衡负荷。(b) 若杂合子的适合度降低 $hs$，$h = 0.05$，平衡频率与负荷各为多少？为什么轻微的杂合子效应会大幅降低平衡频率，负荷却只增加 1 倍？(c) 设 $U = 1.5$，按效应相乘计算平均适合度，以及维持群体大小所需的平均子女数。这一计算的哪个假定在 Lesecque 等（2012）的分析中受到挑战？(d) 一个加性有利等位基因从 $p_0 = 10^{-5}$ 起完成替代，代价约为多少？若每代至多有 10% 的选择性死亡用于这次替代，约需多少代？
7. **（计算与概念）** 设 $N_e = N$，加性选择，$s$ 依次为 $-10^{-5}$、$-10^{-3}$ 与 $+10^{-3}$。(a) 分别在 $N_e = 10^{4}$ 与 $10^{3}$ 时，求 $S = 2N_e s$ 与替代速率之比 $k/\mu$。(b) 哪些突变在两个群体中的"身份"不同？这对比较不同物种的 Ka/Ks 有什么含义？
8. **（推导）** (a) 从 $u(p) = E[u(p + \Delta p)]$ 出发推导后向方程，并对加性选择求解，得到 Kimura 公式。(b) 证明 $s \to 0$ 时 $u(p) \to p$；当 $2N_e s \gg 1$ 而 $s$ 很小时，$u(1/2N) \approx sN_e/N$。(c) 由分支过程的方程 $q = \exp[-(1 + hs)(1 - q)]$ 推导存留概率 $\pi = 1 - q \approx 2hs$，并说明 $N_e/N$ 为什么会出现在一般的结果中。
9. **（论述）** 本周的平衡都可以用"输入或推动变异的力量"与"消除变异的力量"之比来概括，例如 $\theta = 4N_e\mu$、$S = 2N_e s$ 与 $\hat q = \mu/hs$。(a) 为什么中性位点的多样性主要由 $N_e\mu$ 决定，而强有害等位基因的频率几乎与 $N_e$ 无关？(b) 若一个群体近期经历了瓶颈，本周讨论的哪些量最先偏离平衡，哪些量恢复得最慢？由时间法与由多样性估计的 $N_e$ 会有什么不同？

<details>
<summary>答案要点</summary>

1. (a) $N = 16$ 时，杂合度保留 $(1 - 1/32)^{19} \approx 0.547$，已被吸收的概率约为 0.234；$N_e = 9$ 时分别为 0.338 与 0.531（转移矩阵精确计算）。(b) $N = 16$ 时，期望约 25 个，95% 范围约 17–34 个，观察到 58 个或更多的概率约为 $6 \times 10^{-12}$；$N_e = 9$ 时，期望约 57 个，95% 范围约 47–67 个，观察值落在其中（代码验算）。以个体数作为 $N$ 会严重低估漂变，取 Buri 估计的有效大小则与观察一致（Day 031）。(c) 两种情形下，第 19 代尚未被吸收的群体在 0 与 1 之间的分布都已接近均匀；差别主要在两端：$N = 16$ 时约 23% 的群体已固定或丢失，$N = 9$ 时约 53%（转移矩阵计算）。模拟结果会有随机波动。
2. (a) 0.778 与 0.367；半衰期约 138 代，即约 $1.39N$。(b) $\bar t = 130.0$，$\bar t_1 = 379.3$，$\bar t_0 = 102.3$；$0.1 \times 379.3 + 0.9 \times 102.3 = 130.0$（代码验算）。(c) $1/2N = 0.005$；条件固定时间约 $4N = 400$ 代，条件丢失时间约 $2\ln 200 \approx 10.6$ 代（Day 030）。
3. (a) 常染色体 150，X 染色体 135，Y 染色体 25，线粒体 DNA 75；X 与常染色体之比为 0.9，高于两性数目相等时的 0.75（Day 031）。(b) 调和平均约 92.6，算术平均 804；5 代后杂合度保留比例的精确值为 0.9731，按调和平均计算为 0.9733，按算术平均计算为 0.9969。(c) $N_e = 798/10 \approx 80$。(d) 扣除取样误差后 $\hat N_e = 5/[2(0.04 - 0.01)] \approx 83$；不扣除时为 62.5，低估了 $N_e$（代码验算）。
4. (a) $u(0.1) \approx 0.396$，约为中性时（0.1）的 4 倍；$s = -0.05$ 时只有约 0.0044。(b) 转移矩阵的精确计算给出，500 代内固定的概率为 0.391，尚未被吸收的概率不到 $10^{-3}$；因此 100 个重复群体中固定数的期望约为 39，95% 范围约 30–49。300 批、每批 100 个重复的模拟中，固定数的平均值为 38.8。中性时期望约 10 个，95% 范围约 4–16（代码验算）。一次 100 个重复的模拟足以区分有利与中性，却远不足以检测 Kimura 公式与精确值之间约 1% 的相对差别。(c) $N_e = 50$ 时 $u(0.01) \approx 0.049$，接近 $2hs = 0.05$；$N_e = 25$ 时初始频率仍为 $1/2N = 0.01$，Kimura 公式给出约 0.027，近似式 $2hs\,N_e/N = 0.025$ 略偏小，因为 $2N_e s = 2.5$ 并不远大于 1（代码验算）。
5. (a) $\theta = 2$；无限等位基因模型下 $\hat H \approx 0.667$，逐步突变模型下 $1 - 1/\sqrt{5} \approx 0.553$。(b) $E[K_{50}] \approx 7.04$。(c) 无限等位基因模型：$\theta = H/(1 - H) = 1.5$，$N_e = 750$；逐步突变模型：$1 + 2\theta = 1/(1 - H)^{2}$，$\theta = 2.625$，$N_e \approx 1310$。同一观察值在两种模型下推出的 $N_e$ 相差约 1.75 倍（Day 033）。(d) 衰减速率约为 $1/2000 + 2 \times 5 \times 10^{-4} = 0.0015$，半衰期约 462 代；$\mu = 10^{-8}$ 时速率几乎只由 $1/2N_e$ 决定，半衰期约 1386 代，即约 $2N_e\ln 2$（代码验算）。
6. (a) $\hat q = \sqrt{\mu/s} = 0.002$，患者频率 $\hat q^{2} = 4 \times 10^{-6}$，负荷 $L = \mu = 2 \times 10^{-6}$。(b) $\hat q \approx \mu/hs = 8 \times 10^{-5}$（逐代递推为 $7.99 \times 10^{-5}$），负荷约为 $2\mu = 4 \times 10^{-6}$（代码验算）。有害拷贝几乎都在杂合子中，杂合子一旦受到选择，清除速度便大为加快，平衡频率因而降低 25 倍；但平衡时清除的速度必须等于突变产生的速度，负荷只取决于每次遗传死亡清除几个拷贝：隐性时一次清除两个，部分显性时一次清除一个，负荷因而只增加 1 倍（Day 034）。(c) $\bar w = e^{-1.5} \approx 0.223$，每个女性平均约需生育 $2/0.223 \approx 9.0$ 个子女。受到挑战的是"负荷对应于相对无突变基因型的绝对适合度损失"这一假定（Lesecque et al. 2012）。(d) $D \approx 2\ln(10^{5}) \approx 23.0$；约需 230 代（Haldane 1957；Day 034）。
7. (a) $N_e = 10^{4}$：$S$ 依次为 $-0.2$、$-20$、$20$，$k/\mu$ 依次约为 0.903、$4.1 \times 10^{-8}$、20.0。$N_e = 10^{3}$：$S$ 依次为 $-0.02$、$-2$、$2$，$k/\mu$ 依次约为 0.990、0.313、2.31（代码验算）。(b) $s = -10^{-5}$ 在两个群体中都近似有效中性；$s = -10^{-3}$ 在大群体中几乎不会固定，在小群体中却以中性突变约 31% 的速率固定，属于轻微有害突变；$s = +10^{-3}$ 在大群体中由选择主导，在小群体中替代速率只是中性时的约 2.3 倍。因此，$N_e$ 较小的物种预期积累更多轻微有害的替换，Ka/Ks 较高（Ohta 1973；Popadin et al. 2007）；但 Ka/Ks 升高也可能来自正选择，比较时需要区分这两种解释（Day 032）。
8. (a) 把 $E[u(p + \Delta p)]$ 在 $p$ 处展开到二阶：$u(p) \approx u(p) + M(p)u'(p) + \tfrac{1}{2}V(p)u''(p)$，弱选择时 $E[(\Delta p)^{2}] \approx V(p)$，于是 $Mu' + (V/2)u'' = 0$。加性时 $M = sp(1 - p)/2$，$V = p(1 - p)/2N_e$，方程化为 $u'' = -2N_e s\,u'$，故 $u'(p) = Ce^{-2N_e s p}$；积分并用 $u(0) = 0$、$u(1) = 1$ 定出常数，即得 Kimura 公式。(b) $s \to 0$ 时 $1 - e^{-x} \approx x$，分子约为 $2N_e s p$，分母约为 $2N_e s$，故 $u \to p$。$p = 1/2N$ 且 $2N_e s \gg 1$ 时分母接近 1；$s$ 很小时 $2N_e s p = sN_e/N$ 也很小，分子约为 $sN_e/N$，即 $u \approx sN_e/N = 2hs\,N_e/N$（$h = 1/2$）。(c) 取对数得 $\ln(1 - \pi) = -(1 + hs)\pi$；左边展开为 $-\pi - \pi^{2}/2 - \cdots$，保留到 $\pi^{2}$ 项得 $\pi^{2}/2 \approx hs\,\pi$，即 $\pi \approx 2hs$。对一般的子代数分布，展开中出现子代数的方差 $\sigma^{2}$，$\pi \approx 2hs/\sigma^{2}$；而 $\sigma^{2} \approx N/N_e$（Day 031–032），故 $\pi \approx 2hs\,N_e/N$，与 (b) 一致。
9. (a) 中性位点的多样性是突变输入与漂变丢失之间的平衡，二者的比由 $N_e\mu$ 决定（Day 033）。强有害等位基因（$N_e hs \gg 1$）被选择清除的速度远快于漂变，频率的平均值仍约为 $\mu/hs$，基本不依赖于 $N_e$（Day 034）。(b) 瓶颈中稀有等位基因最先丢失，等位基因数的下降比杂合度更明显；杂合度每代丢失 $1/2N_b$（Day 031）。恢复则很慢：杂合度向平衡值回升的速率只有约 $1/2N_e + 2\mu$（Day 033）。瓶颈期间 $|S| = 2N_e|s|$ 变小，原本受选择清除的轻微有害等位基因会表现得更接近中性（Day 032）。由时间法估计的 $N_e$ 反映取样间隔内的漂变，会显示瓶颈；由多样性估计的 $N_e$ 是溯祖时间尺度上的长期平均，对近期的瓶颈反应迟缓（Day 031）。

</details>

---

## 5 文献精读：Kimura（1962）

**出处与背景.** 本文发表于 *Genetics* 第 47 卷，全文共 7 页。按作者自己的介绍，Haldane（1927）与 Wright（1931）已经得到了有利突变固定概率的早期结果（Kimura 1962）；其中 Haldane 用分支过程得到，一个以单拷贝出现的有利突变最终存留的概率约为其杂合子选择优势的 2 倍（Day 032）。Kimura（1955）已用扩散方程求得中性漂变的精确解（Day 029）。本文的目标是把这些结果推广到一般的情形：任意初始频率、任意选择强度，并允许有效群体大小不同于实际个体数。

**研究问题.** 在有效大小为 $N_e$ 的群体中，一个初始频率为 $p$、具有给定选择优势的等位基因最终被固定的概率是多少？对一个新突变，这一概率如何依赖于 $N_e$ 与实际个体数 $N$？

**方法.** 作者把等位基因频率的变化看作扩散过程，用每代频率变化的均值 $M(p)$ 与方差 $V(p)$ 概括选择与漂变的作用。从频率 $p$ 出发、在 $t$ 代之内固定的概率 $u(p, t)$ 满足 Kolmogorov 后向方程；令 $t \to \infty$，最终固定概率满足一个常微分方程，在边界条件 $u(0) = 0$、$u(1) = 1$ 下可以解出（Day 032 第 2.1 节）。单个突变的固定概率由一般解取 $p = 1/2N$ 得到（Kimura 1962）。后向方程的思路是对第一代的变化取条件：固定概率只取决于"现在在哪里"，而与如何到达这里无关。Day 030 求平均吸收时间用的也是这一思路。

**主要结果.**
- 固定概率可以用初始频率、选择系数与有效群体大小表示，一般形式为 $u(p) = \int_0^{p} G(x)\,dx \big/ \int_0^{1} G(x)\,dx$，其中 $G(x) = \exp[-\int_0^{x} 2M(y)/V(y)\,dy]$。
- 无显性时，原文的固定概率为 $u(p) = (1 - e^{-4N_e s p})/(1 - e^{-4N_e s})$，其中 $s$ 是杂合子的选择优势；按本周的记号（杂合子的选择优势为 $s/2$），即 Day 032 的 $(1 - e^{-2N_e s p})/(1 - e^{-2N_e s})$。
- 当 $4N_e s$ 很大而 $2N_e s/N$ 很小时（原文记号），单个突变的固定概率约为 $2sN_e/N$；$N_e = N$ 时，它化为 Haldane（1927）的 $2s$。

**评价.**
- *贡献*：第一，它把一个看似需要追踪全部频率轨迹的问题，化为求解一个只依赖于 $M(p)$ 与 $V(p)$ 的常微分方程；选择的具体形式只需改写 $M(p)$，例如 Day 032 第 2.3 节对显性度的处理。第二，它把 $N_e$ 与 $N$ 区分开：新突变的初始频率由实际个体数决定，漂变的强度由有效大小决定。$N_e$ 远小于 $N$ 时（Day 031），有利突变的固定概率按比例降低（练习 4）。第三，它为分子进化的定量理论提供了基础：替代速率等于每代新突变数与固定概率之积，中性理论（Kimura 1968）与近中性理论（Ohta 1973）的定量论证都用到了这一关系（Day 030、Day 032）。Kimura 与 Ohta（1969）随后用同一扩散框架求出了最终固定所需的平均时间（Day 030）。
- *局限*：第一，扩散近似要求选择弱、群体大、每代频率变化小。$hs$ 较大时，$2hs$ 会高估存留概率：$hs = 0.1$ 时分支过程给出 0.176（Day 032）；群体极小，或少数个体产生大部分后代时，应回到离散模型（Day 029）。第二，结果假定 $N_e$ 与选择系数恒定、群体没有结构、各位点独立演化，而真实群体的大小会变化，群体往往有空间结构，连锁位点上的选择也会改变局部的有效大小（Day 036–038、Day 052–053）。
- *后续*：放宽这些假定的研究很多。Patwa 与 Wahl（2008）简要回顾了估计有利等位基因固定概率的各种数学方法的历史，可作为进一步阅读的入口。

**讨论题.**
1. 为什么新突变的初始频率由 $N$ 决定，而漂变的强度由 $N_e$ 决定？在子代数方差极大的海洋鱼类群体中（Day 031），这对有利突变的命运意味着什么？
2. 结合练习 4 与 Day 032 的数值，说明扩散近似在什么条件下准确、在什么条件下失准。
3. 若群体大小在突变出现之后持续增长或持续下降，你预期有利突变的固定概率如何变化？应当如何修改本文的方法？

---

## 6 自测清单

- [ ] 我能写出 Wright–Fisher 模型与 Moran 模型的转移概率，并解释二者漂变强度相差 2 倍的原因。
- [ ] 我能用同源相同的递推推导杂合度的丢失，并把它与重复群体间频率方差的增长联系起来。
- [ ] 我能用鞅论证与谱系论证说明中性固定概率等于初始频率，并计算平均吸收时间、条件固定时间与条件丢失时间。
- [ ] 我能区分近交、方差与溯祖有效大小，计算性比、子代数方差与群体波动对 $N_e$ 的影响，并用时间法估计 $N_e$。
- [ ] 我能由后向方程推导 Kimura 固定概率公式，用分支过程解释"约为 2 倍"，并用 $S = 2N_e s$ 判断选择的效力。
- [ ] 我能推导无限等位基因模型的平衡杂合度，解释 $\theta$、$E[K_n]$ 与 $E[\pi]$ 的含义，并说明突变模型对推断的影响。
- [ ] 我能推导突变–选择平衡的频率与 Haldane–Muller 原理，并解释突变负荷悖论与选择的代价。
- [ ] 我能用 PopG、learnPopGen 或自编程序模拟漂变与选择，并把模拟结果与解析结果对照。

---

## 参考文献

- Buri, P. (1956). Gene frequency in small populations of mutant *Drosophila*. *Evolution, 10*(4), 367–402.（DOI 未核实）
- Ewens, W. J. (1972). The sampling theory of selectively neutral alleles. *Theoretical Population Biology, 3*(1), 87–112. https://doi.org/10.1016/0040-5809(72)90035-4
- Feller, W. (1951). Diffusion processes in genetics. In *Proceedings of the Second Berkeley Symposium on Mathematical Statistics and Probability* (pp. 227–246). University of California Press.（DOI 未核实）
- Frankham, R. (1995). Effective population size/adult population size ratios in wildlife: A review. *Genetical Research, 66*(2), 95–107. https://doi.org/10.1017/S0016672300034455
- Haldane, J. B. S. (1927). A mathematical theory of natural and artificial selection, Part V: Selection and mutation. *Proceedings of the Cambridge Philosophical Society, 23*, 838–844. https://doi.org/10.1017/S0305004100015644
- Haldane, J. B. S. (1937). The effect of variation on fitness. *The American Naturalist, 71*(735), 337–349. https://doi.org/10.1086/280722
- Haldane, J. B. S. (1957). The cost of natural selection. *Journal of Genetics, 55*(3), 511–524. https://doi.org/10.1007/BF02984069
- Hauser, L., Adcock, G. J., Smith, P. J., Ramirez, J. H., & Carvalho, G. R. (2002). Loss of microsatellite diversity and low effective population size in an overexploited population of New Zealand snapper (*Pagrus auratus*). *Proceedings of the National Academy of Sciences of the United States of America, 99*(18), 11742–11747. https://doi.org/10.1073/pnas.172242899 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC129339)］
- Kimura, M. (1955). Solution of a process of random genetic drift with a continuous model. *Proceedings of the National Academy of Sciences of the United States of America, 41*(3), 144–150. https://doi.org/10.1073/pnas.41.3.144 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC528040)］
- Kimura, M. (1962). On the probability of fixation of mutant genes in a population. *Genetics, 47*(6), 713–719. https://doi.org/10.1093/genetics/47.6.713 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1210364)］
- Kimura, M. (1968). Evolutionary rate at the molecular level. *Nature, 217*(5129), 624–626. https://doi.org/10.1038/217624a0
- Kimura, M., & Crow, J. F. (1963). The measurement of effective population number. *Evolution, 17*(3), 279–288.（DOI 未核实）
- Kimura, M., & Ohta, T. (1969). The average number of generations until fixation of a mutant gene in a finite population. *Genetics, 61*(3), 763–771. https://doi.org/10.1093/genetics/61.3.763 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1212239/)］
- Lesecque, Y., Keightley, P. D., & Eyre-Walker, A. (2012). A resolution of the mutation load paradox in humans. *Genetics, 191*(4), 1321–1330. https://doi.org/10.1534/genetics.112.140343 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3416010)］
- Moran, P. A. P. (1958). Random processes in genetics. *Mathematical Proceedings of the Cambridge Philosophical Society, 54*(1), 60–71. https://doi.org/10.1017/S0305004100033193
- Muller, H. J. (1950). Our load of mutations. *American Journal of Human Genetics, 2*(2), 111–176. ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1716299)］（DOI 未核实）
- Ohta, T. (1973). Slightly deleterious mutant substitutions in evolution. *Nature, 246*(5428), 96–98. https://doi.org/10.1038/246096a0
- Ohta, T., & Kimura, M. (1973). A model of mutation appropriate to estimate the number of electrophoretically detectable alleles in a finite population. *Genetical Research, 22*(2), 201–204. https://doi.org/10.1017/S0016672300012994
- Patwa, Z., & Wahl, L. M. (2008). The fixation probability of beneficial mutations. *Journal of the Royal Society Interface, 5*(28), 1279–1289. https://doi.org/10.1098/rsif.2008.0248 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2607448)］
- Popadin, K., Polishchuk, L. V., Mamirova, L., Knorre, D., & Gunbin, K. (2007). Accumulation of slightly deleterious mutations in mitochondrial protein-coding genes of large versus small mammals. *Proceedings of the National Academy of Sciences of the United States of America, 104*(33), 13390–13395. https://doi.org/10.1073/pnas.0701256104 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1948928)］
- Revell, L. J. (2019). learnPopGen: An R package for population genetic simulation and numerical analysis. *Ecology and Evolution, 9*(14), 7896–7902. https://doi.org/10.1002/ece3.5412 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6662327/)］
- Watterson, G. A. (1978). The homozygosity test of neutrality. *Genetics, 88*(2), 405–417. https://doi.org/10.1093/genetics/88.2.405 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213809)］
- Wright, S. (1931). Evolution in Mendelian populations. *Genetics, 16*(2), 97–159. https://doi.org/10.1093/genetics/16.2.97 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1201091/)］

**网络资源**（访问日期 2026-12-07）

- Felsenstein, J. (n.d.). *PopG genetic simulation program* [Computer software]. https://felsenst.github.io/popg/popg.html
- Revell, L. J. (n.d.). *learnPopGen: Population genetic simulations & numerical analysis* [R package]. CRAN. https://cran.r-project.org/web/packages/learnPopGen/index.html

本周其余文献见 Day 029–034 各讲的参考文献，汇总于 [references.bib](../../references.bib)。

---

**下周预告** 第 6 周 · 迁移、群体结构与近交（[Day 036：基因流：岛屿模型与迁移–漂变平衡](../week06/day036-gene-flow-island-model.md)）
