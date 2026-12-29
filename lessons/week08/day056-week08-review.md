# Day 056 · 第 8 周复盘：中性理论、近中性理论与连锁选择

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 8 周 ｜ **发布日期** 2026-12-28 ｜ **建议用时** 约 90 分钟
> **本周讲次** Day 050 至 Day 055
> **精读文献** Begun 与 Aquadro（1992）

## 1 本周知识结构

```mermaid
flowchart TD
  W5["第 5 周：遗传漂变与有效群体大小"] --> A["中性理论与分子钟<br/>Day 050"]
  A --> B["近中性理论<br/>Day 051"]
  W7["第 7 周：溯祖理论"] --> C["遗传搭车与选择清除<br/>Day 052"]
  W7 --> D["背景选择与 Hill–Robertson 干扰<br/>Day 053"]
  C --> D
  B --> D
  A --> E["Lewontin 悖论<br/>Day 054"]
  C --> E
  D --> E
  D --> F["重组的进化：遗传学理论<br/>Day 055"]
  C --> G["第 10–11 周：适应的遗传学与检测选择"]
  E --> G
  F --> H["Day 148：性的进化"]
```

本周讨论同一个问题的两面：一个位点上的选择效果取决于 $2N_es$，而 $N_e$ 本身又被连锁位点上的选择改变。内容可以分为三层。第一层是**单个位点上的选择与漂变**：中性突变以突变率替代，与 $N_e$ 无关；近中性突变的选择效率随 $N_e$ 与效应分布而变（Day 050–051）。第二层是**连锁选择**：清除与背景选择改变连锁中性位点的谱系，使局部有效群体大小随重组率与受选择位点的密度变化，受选择位点之间也相互干扰（Day 052–053）；因此，第一层中的 $N_e$ 也是局部的。第三层是**基因组与物种尺度上的后果**：多样性沿基因组随重组率变化（第 5 节），多样性的种间范围远窄于普查大小（Day 054），重组本身也受到选择（Day 055）。贯穿全周的结论是：中性理论作为零模型仍不可缺少，但零模型必须包含连锁选择与人口史。

---

## 2 核心结论

1. 中性替代速率等于每代突变率，与 $N_e$ 无关；中性等位基因的频率是鞅，群体大小波动时这一结论依然成立，多样性则取决于调和平均。两物种之间的中性差异 $2\mu(\tau + 2N_A)$ 包含祖先多态；多态与替代是同一过程的两个阶段（Kimura & Ohta 1971），HKA 与 MK 检验都以此为零假设。分子钟是过度离散的（Gillespie 1984），但 $R > 1$ 不必来自选择，谱系效应与基因分化时间的随机性都能产生它；跨类群看，过度离散的程度与 $N_e$ 负相关（Bedford et al. 2008）。多数动物的适应性替代比例超过 50%，但 $\omega_a$ 与多样性无明显关系（Galtier 2016）（Day 050）。
2. 近中性理论把"中性"变为突变与群体的共同性质（Ohta 1973）。有害突变对分化的贡献随 $\sigma = 2N_e\lvert s\rvert$ 指数下降，对多态只按 $2/\sigma$ 下降，中性指数因而大于 1；伽马 DFE 下替代速率与 $\pi_N/\pi_S$ 都约正比于 $N_e^{-\beta}$，中性指数则近似与 $N_e$ 无关（Welch et al. 2008）。跨物种检验须注意回归稀释（Chen et al. 2017）；世代时间效应在非同义位点较弱（Ohta 1993）；Lynch–Conery 假说经系统发育校正后缺乏一致的支持（Whitney & Garland 2010）（Day 051）。
3. 一次硬清除中，谱系不逃逸的概率约为 $(2Ns)^{-2r/s}$，低谷的半宽 $r_{1/2} = s\ln 2/[4\ln(2Ns)]$，以碱基计主要由 $s/c$ 决定；模拟显示经典公式低估了宽度。低谷以 $2N$ 代为时间常数恢复；频谱偏向稀有变异与高频派生等位基因，强 LD 分别集中在受选择位点两侧（Kim & Nielsen 2004）。循环清除给出 $\pi/\theta = c/(c + \alpha)$。依据替换周围的低谷，经典清除在人类中似乎罕见（Hernandez et al. 2011），在拟果蝇中约 13% 的氨基酸替换引起了清除（Sattath et al. 2011）；人类的结论仍有争议（Enard et al. 2014）（Day 052）。
4. 背景选择只需要不断产生的有害突变（Charlesworth et al. 1993）。不重组时 $B = f_0 = e^{-U/(2hs)}$；重组较多时 $B \approx e^{-U/R}$，几乎与 $hs$ 无关（Hudson & Kaplan 1995；Nordborg et al. 1996）。强选择时频谱接近中性；祖先群体中的背景选择使分化也随 B 变化。Hill–Robertson 干扰降低连锁位点上的选择效率（Hill & Robertson 1966），其效应多数可以用 $N_e$ 乘以 B 预测（Charlesworth 1994），弱选择位点相互干扰时则小于预测（Charlesworth 2012）。人类常染色体的中性多样性因连锁选择降低约 19%–26%（McVicker et al. 2009）（Day 053）。
5. 多样性的种间范围远窄于普查大小（Lewontin 1974；Leffler et al. 2012；Buffalo 2021）。要压缩 $\log\pi$ 对 $\log N_c$ 的斜率，$N_e/N_c$ 或 $\mu$ 必须随 $N_c$ 系统地下降。牵引、扩张之后的非平衡与周期性瓶颈各引入一个与当前 $N$ 无关的尺度：$1/(2\lambda)$、$N_0 + t/2$ 与 $N_b/f$。连锁选择的方向正确，但现有模型的量级不足（Coop 2016；Buffalo 2021）；悖论尚无公认的解答（Charlesworth & Jensen 2022）（Day 054）。
6. 重组只能通过连锁不平衡起作用。无性群体中，Muller 棘轮的速度由 $n_0 = Ne^{-U/s}$ 决定（Haigh 1978）；$4NU_b\ln N$ 接近或大于 1 时出现克隆干扰（Gerrish & Lenski 1998）。修饰子理论有两条路线：依赖上位效应的确定性理论（Barton 1995；Kondrashov 1988），以及依赖漂变产生的负连锁不平衡的 Hill–Robertson 理论（Otto & Barton 1997；Barton & Otto 2005；Keightley & Otto 2006）。酵母实验显示，有性生殖减少克隆干扰，并阻止有害突变搭车固定（McDonald et al. 2016）（Day 055）。
7. 本周的连锁效应可以概括为：一个位点上的选择使连锁位点经历额外的随机性，局部有效群体大小因而降低（Felsenstein 1974；Charlesworth 2012）。清除、背景选择、选择位点之间的干扰、棘轮与克隆干扰是它在不同参数下的表现；其后果是中性多样性随重组率变化（第 5 节）、低重组区的选择效率下降（练习 1）以及对重组的间接选择（Day 055）。连锁选择改变的是中性位点的多样性，而不是它们的替代速率，因此与中性理论关于替代的预测并不矛盾；争论在于各种力量的相对重要性（Kern & Hahn 2018；Jensen et al. 2019）。

---

## 3 公式与模型速查

**表 1** 本周的公式与模型（符号与各讲相同）

| 模型或公式 | 表达式 | 主要假设 | 出处 |
|---|---|---|---|
| 中性替代速率 | $k = \mu$；加性选择时 $k = \mu S/(1 - e^{-S})$，$S = 2N_es$ | 每代突变率恒定；世代不重叠；单一群体或结构对称 | Day 050 |
| 种间中性差异 | $\mathrm{E}[d] = 2\mu(\tau + 2N_A)$；连锁选择下 $d = 2\mu(T + 2N_{\mathrm{anc}}B)$ | 分化之后没有基因流 | Day 050、Day 053 |
| 分子钟的离散指数 | 谱系效应 $R = 1 + c^{2}m$；祖先多态 $R = 1 + 2\mu L(2N_A)^{2}/(\tau + 2N_A)$ | $c$ 为谱系速率的变异系数，$m$ 为期望替代数 | Day 050 |
| 有害突变的两种相对贡献 | $R_D = \sigma/(e^{\sigma} - 1)$，$R_H = 2(1 - R_D)/\sigma$ | 加性；$\sigma = 2N_e\lvert s\rvert$ | Day 051 |
| 伽马 DFE 下的替代速率 | $k/\mu \approx \beta^{1+\beta}\zeta(1+\beta)\bar\sigma^{-\beta} \propto N_e^{-\beta}$ | $\bar\sigma \gg 1$；$\pi_N/\pi_S$ 有相同的标度 | Day 051 |
| 回归稀释 | $b = -\beta V_N/(V_N + V_\mu)$ | $\ln\mu$ 与 $\ln N_e$ 相互独立 | Day 051 |
| 清除的持续时间 | $(4/s)[\ln(2Ns) + \gamma]$ | 条件于固定；二倍体加性 | Day 052 |
| 不逃逸概率与半宽 | $P_{NR} \approx (2Ns)^{-2r/s}$；$r_{1/2} = s\ln 2/[4\ln(2Ns)]$ | 硬清除；实际低谷更宽 | Day 052 |
| 清除之后的恢复 | $\pi(t)/\theta = 1 - [1 - \pi(0)/\theta]e^{-t/(2N)}$ | 恒定群体；附近没有新的清除 | Day 052 |
| 循环清除 | $\pi/\theta = c/(c + \alpha)$，$\alpha = N\nu s/\ln(2Ns)$ | 清除相互独立且短暂 | Day 052 |
| 无突变类 | $f_0 = e^{-U/(2hs)}$ | 不重组；$Nf_0hs \gg 1$ | Day 053 |
| B 值 | $B = \exp\bigl(-\sum_i u_ihs/[hs + r_i(1 - hs)]^{2}\bigr)$；区域中央 $B \approx e^{-U/(2hs + R)}$ | 强选择；有害等位基因处于确定性平衡 | Day 053 |
| 牵引下的多样性 | $\pi = 4N\mu/(1 + 2N\lambda)$；与背景选择联合时 $\pi/\theta = B/(1 + 2NB\lambda)$ | 两类溯祖事件相互独立 | Day 054；练习 4 |
| 扩张之后的多样性 | $\pi(t) = 4\mu[N_1(1 - e^{-t/(2N_1)}) + N_0e^{-t/(2N_1)}]$ | 一次突然的大小变化 | Day 054 |
| 波动群体的有效大小 | $N_e \approx 1/[(1 - f)/N + f/N_b]$ | 波动周期远短于溯祖的时间尺度 | Day 054 |
| 最少突变类 | $n_0 = Ne^{-U/s}$；平衡时 $\bar w = w_0e^{-U}$ | 单倍体无性群体；效应相乘 | Day 055 |
| 克隆干扰的判据 | $NU_bu\,t_{\mathrm{sw}} \approx 4NU_b\ln N$ | $u \approx 2s$，$t_{\mathrm{sw}} \approx (2/s)\ln N$ | Day 055 |
| 连锁不平衡的衰减 | $D_{t+1} = (1 - r)D_t$ | 随机交配；没有选择 | Day 024、Day 055 |

表 2 并列了本周遇到的、能使中性多样性随重组率变化的机制，这正是第 5 节的论文需要区分的对象。

**表 2** 使中性多样性随重组率变化的机制及其印记

| 机制 | 多样性与重组率 | 分化与重组率 | 位点频谱 | 其他印记 | 出处 |
|---|---|---|---|---|---|
| 循环清除 | 正相关，由 $\alpha$ 决定 | 只通过祖先群体中的连锁选择，较弱 | 清除后偏向稀有变异与高频派生等位基因 | 替换周围的低谷；两侧各自的强 LD | Day 052 |
| 背景选择 | 正相关，由 $U/R$ 决定 | 同上 | 强选择时接近中性 | 可由重组图谱与功能元件的密度预测 | Day 053 |
| 弱选择位点之间的干扰 | 正相关 | 同上 | 偏离中性 | 低重组区的选择效率下降 | Day 053、Day 055 |
| 重组的诱变作用 | 正相关 | 与多样性同等程度地正相关 | 中性 | 多样性与分化之比不随重组率变化 | 第 5 节 |
| 人口史 | 本身不产生系统关系 | 本身不产生系统关系 | 全基因组一致地偏移 | 作用于所有区域 | Day 045、Day 054 |

---

## 4 综合练习

练习 6 用到的模拟结果见表 3（msprime 1.4.5，参数见练习 6）。

**表 3** 20 个基因座的玩具研究：多样性、分化与重组率的秩相关（每种模型 1000 项研究）

| 模型 | 分化的期望（$c$ 最低至最高） | $\rho(\pi, c)$ 均值 | 显著比例 | $\rho(d, c)$ 均值 | 显著比例 |
|---|---|---|---|---|---|
| M1 背景选择，突变率恒定 | 0.1004 至 0.1126 | 0.89 | 100% | 0.45 | 55% |
| M1′ 同 M1，每个基因座只有 0.4 kb | 0.1004 至 0.1126 | 0.76 | 99.9% | 0.22 | 16% |
| M2 无连锁选择，突变率随重组率变化 | 0.0022 至 0.0754 | 0.92 | 100% | 0.97 | 100% |
| M3 背景选择，突变率随重组率升高 10.5% | 0.0954 至 0.1182 | 0.91 | 100% | 0.70 | 97.5% |
| M4 同 M1，$T = 10^{6}$ | 0.0104 至 0.0226 | 0.90 | 100% | 0.76 | 99.7% |

π 的期望在 M3 中从 0.00035 升至 0.0132，在其余模型中都从 0.00037 升至 0.0126。"显著"指双侧 Spearman 检验 $p < 0.05$。分化的显著相关几乎都为正，只有 M1′ 中有 3 项研究显著为负。

1. **（计算）** 连锁选择与选择效率。设某物种 $N_e = 10^{6}$，新的非同义突变的有害效应服从形状参数 $\beta = 0.3$、均值 $\bar s = 0.01$ 的伽马分布（加性，$\sigma = 2N_e\lvert s\rvert$）。按 Day 053 第 3.3 节，把连锁选择近似为 $N_e$ 乘以局部的 B（练习假设）。(a) 对 $B = 0.6$ 的高重组区与 $B = 0.05$ 的低重组区，求非同义位点对分化与对多态的相对贡献 $\mathrm{E}[R_D]$ 与 $\mathrm{E}[R_H]$（即 $k_N/k_S$ 与 $\pi_N/\pi_S$），以及中性指数。(b) 两个区域的 $k_N/k_S$ 之比是多少？与 $(0.05/0.6)^{-\beta}$ 比较。(c) $s = 10^{-4}$ 的有利突变在两个区域中相对于中性突变的固定概率各是多少？若适应受突变供给的限制，两个区域的 $\omega_a$ 相差多少倍？MK 类方法估计的 α 在低重组区会怎样变化？(d) 本题的结果与 Begun 与 Aquadro（1992）的观察是同一机制的哪两个侧面？
2. **（计算）** 清除的范围、恢复与频率。设 $N = 10^{6}$。(a) 求 $s = 0.01$ 与 $s = 0.001$ 的硬清除的条件固定时间与半宽 $r_{1/2}$；在每碱基每代重组率 $c = 10^{-8}$ 与 $c = 10^{-10}$ 的区域中，半宽各相当于多少千碱基？(b) 清除结束后，多样性的亏缺减半需要多少代？经过 $2N$ 与 $4N$ 代各剩多少？(c) 在循环清除模型中取 $\alpha = 10^{-9}$，求两个区域的 $\pi/\theta$。若这一 α 全部来自 $s = 0.01$ 的清除，清除速率 ν 是多少？全部来自 $s = 0.001$ 的清除呢？在 $10^{8}$ bp 的基因组中，两种情形各平均多少代发生一次清除？(d) 能否由多样性与重组率的关系分别估计 ν 与 s？还需要什么信息？
3. **（计算与推导）** 不重组的染色体。某二倍体物种 $N = 10^{6}$，一条不重组的小染色体上每个二倍体每代新产生 U 个有害突变，杂合效应为 $hs$，效应相乘。(a) 对 $(U, hs) = (0.02, 0.005)$ 与 $(0.02, 0.0005)$，求无突变类的频率 $f_0$、无突变类的配子数 $2Nf_0$ 与 $Nf_0hs$。哪一种情形适用 Day 053 的背景选择近似？(b) 在另一种情形中会发生什么？中性多样性会高于还是低于 $f_0$ 所预测的？这与 Muller 棘轮有什么关系？(c) 在适用的情形中，按 $N_e$ 乘以 $f_0$ 的缩放，求 $s = -10^{-6}$、$s = -10^{-5}$ 与 $s = 10^{-5}$ 的突变相对于中性突变的固定概率，并与有重组时（$B \approx 1$）比较。(d) 第四染色体上多态的缺乏（Berry et al. 1991）与本题的哪种情形相容？还需要什么数据才能区分清除与背景选择？
4. **（推导与计算）** 清除与背景选择的联合作用。(a) 设背景选择使两条谱系的溯祖速率变为每代 $1/(2NB)$，循环清除另外以每代 λ 的概率使它们溯祖，两类事件相互独立。证明 $\pi/\theta = B/(1 + 2NB\lambda)$，其中 $\theta = 4N\mu$。(b) 取 $\lambda = 10^{-7}$，对 $B = 1$、0.5 与 0.05，分别求 $N = 10^{4}$、$10^{6}$、$10^{8}$ 与 $10^{10}$ 时的 $\pi/(4\mu)$。上限是多少？(c) 为什么在 $2NB\lambda \gg 1$ 时背景选择几乎不再影响多样性？这对用 B 图解释多样性有什么含义？(d) 若只靠背景选择，把普查大小相差 $10^{4}$ 倍的两个物种的多样性压缩到只相差 $10^{2}$ 倍（$\lambda = 0$，$\mu$ 与 $N_e/N_c$ 相同），两者的 B 需相差多少倍？按 $B \approx e^{-U/R}$，所需的 $U/R$ 相差多少？
5. **（计算）** 漂变产生的连锁不平衡与重组修饰子。一个有限的单倍体群体中，两个位点上的有利等位基因 A 与 B 各使适合度乘以 1.1，没有上位效应。由于漂变，四种单倍型的频率为 AB 0.05、Ab 0.45、aB 0.40、ab 0.10。(a) 求 $p_A$、$p_B$、D 与每个个体携带的有利等位基因数 k 的方差；若 $D = 0$，方差是多少？(b) 若全体个体随机交配并自由重组（$r = 0.5$），暂不考虑选择，下一代的 D、$\mathrm{Var}(k)$ 与平均适合度各是多少？把平均适合度的变化与 $r\lvert D\rvert(w_{AB} + w_{ab} - w_{Ab} - w_{aB})$ 比较。(c) 单倍体选择中平均适合度每代的相对增量为 $\mathrm{Var}(w)/\bar w^{2}$。重组前后这一增量各是多少？(d) 一个只改变重组率的修饰子等位基因为什么会因此受到间接选择？这与 Barton 与 Otto（2005）的结论有什么关系？在无限群体中又会怎样？
6. **（模拟解读）** 20 个基因座能检验什么。表 3 用玩具模型模拟 Begun 与 Aquadro（1992）的设计，参数都是示例值：20 个长 2 kb 的基因座，重组率 c 从 0 到 $3.8 \times 10^{-8}$ 等间隔分布；在物种 A 中取 20 条序列计算 π，并计算它们与姊妹物种 B 的 1 条序列之间的平均分化 d。A、B 与祖先群体的大小都是 $10^{6}$ 乘以各基因座的 B，两物种在 $T = 10^{7}$ 代前分化，$\mu = 5 \times 10^{-9}$，无限位点。B 按 Day 053 的闭式 $B = \exp[-U/(2hs + cL_R)]$ 计算，$U = 0.04$，$hs = 0.005$，$L_R = 2 \times 10^{6}$ 为基因座所在均匀区域的长度，B 从 0.018 升至 0.63。M2 中没有连锁选择，突变率与 M1 的 B 成正比，使 π 的期望与 M1 相同；M3 中突变率从 $0.95\mu$ 线性升至 $1.05\mu$。(a) 写出 M1 与 M4 中 d 的期望，并求 c 最高与最低的基因座之比。二者为什么不同？(b) 在 M1 中，一项研究发现分化与重组率显著相关的概率是多少？M1′ 中呢？"未发现显著相关"能排除什么、不能排除什么？(c) 比较 M1 与 M3。发现了显著的分化–重组率相关，能否据此断定重组有诱变作用？(d) 结合 M4 与 Day 053 练习 5，说明为什么人类与黑猩猩之间的分化–重组率相关（Hellmann et al. 2003）本身不足以证明诱变作用。与狒狒的比较为什么更有说服力？McGaugh 等（2012）用什么办法避开了另一个混淆因素？
7. **（概念）** 中性理论与连锁选择。(a) Kimura–Ohta 第 5 条原则（Day 050 第 1.1 节）是关于什么的主张？多样性与重组率的正相关与它矛盾吗？(b) 若一个区域的多样性主要由连锁选择决定，其中的同义位点是否仍可称为"中性"？它们作为 MK 检验的中性参照有什么问题？(c) Kern 与 Hahn（2018）与 Jensen 等（2019）对连锁选择的意义有何分歧？(d) 在基因组时代，中性零模型至少应当包含哪些成分？
8. **（研究设计）** 你获得某种昆虫一个群体中 50 个个体的全基因组数据、一张细尺度的重组图谱、功能注释，以及一近一远两个外类群的基因组。目标是判断多样性沿基因组的变化主要来自背景选择、清除还是突变率的变异，并估计连锁选择使全基因组的多样性降低了多少。(a) 设计分析流程，说明每一步用到本周的哪些结果。(b) 如何利用两个外类群区分"重组的诱变作用"与"祖先群体中的连锁选择"？(c) 估计得到的"没有连锁选择时的多样性"能否直接用于讨论 Lewontin 悖论？需要注意什么？

<details>
<summary>答案要点</summary>

1. (a) $\bar\sigma = 2N_eB\bar s$ 分别为 $1.2 \times 10^{4}$ 与 1000。对伽马分布作数值积分，$\mathrm{E}[R_D] \approx 0.0491$ 与 0.1035，$\mathrm{E}[R_H] \approx 0.0752$ 与 0.1579；Day 051 的渐近式 $\beta^{1+\beta}\zeta(1+\beta)\bar\sigma^{-\beta}$ 给出相同的前三位有效数字（代码验算）。中性指数在两个区域中都约为 1.53，与 Day 051 第 2.2 节的结论一致：中性指数趋于一个与 $N_e$ 无关的常数。(b) 约 2.11 倍，与 $(0.05/0.6)^{-0.3} \approx 2.107$ 相符：低重组区积累更多轻微有害替代，$\pi_N/\pi_S$ 也高约 2.1 倍。(c) $S = 2N_eBs$ 分别为 120 与 10，相对固定概率约为 120 与 10.0，$\omega_a$ 相差约 12 倍。$\omega_a$ 下降而 $\omega_{na}$ 上升，$\alpha = \omega_a/(\omega_a + \omega_{na})$ 在低重组区较低。(d) 同一个缩放 $N_e \to N_eB$ 既降低中性多样性（Begun 与 Aquadro 观察到的侧面），又降低受选择位点上的选择效率（本题）；二者都是 Hill–Robertson 效应。这一缩放只是近似：清除改变谱系的形状，弱选择位点之间的干扰也偏离它（Day 053 第 3.3 节）。
2. (a) $(4/s)[\ln(2Ns) + \gamma]$：$s = 0.01$ 时约 4192 代，$s = 0.001$ 时约 32 712 代。$r_{1/2}$ 分别为 $1.75 \times 10^{-4}$ 与 $2.28 \times 10^{-5}$；$c = 10^{-8}$ 时半宽约 17.5 kb 与 2.3 kb，$c = 10^{-10}$ 时约 1.75 Mb 与 228 kb（代码验算）。在低重组区，一次清除就能覆盖兆碱基尺度的区域；Day 052 第 2.4 节的模拟还表明，实际的低谷比公式更宽。(b) $2N\ln 2 \approx 1.39 \times 10^{6}$ 代；$2N$ 代后剩约 37%，$4N$ 代后剩约 14%。(c) $\pi/\theta$ 分别为 0.909 与 0.0909：重组率相差 100 倍，多样性相差 10 倍。$\nu = \alpha\ln(2Ns)/(Ns)$：$s = 0.01$ 时为 $9.9 \times 10^{-13}$，在 $10^{8}$ bp 中每代约 $9.9 \times 10^{-5}$ 次，约每 1.0 万代一次；$s = 0.001$ 时为 $7.6 \times 10^{-12}$，约每 1300 代一次（代码验算）。(d) 不能。多样性与重组率的关系只确定 α，即 ν 与 s 的组合（Day 052 第 4 节）。分别估计需要单次清除的印记，例如替换周围低谷的宽度（与 $s/c$ 成正比）与深度（Hernandez et al. 2011；Sattath et al. 2011），或联合利用多样性、功能注释与遗传图谱推断清除与背景选择的参数（Elyashiv et al. 2016）。
3. (a) 第一种：$f_0 = e^{-2} \approx 0.135$，中性多样性降为约 13.5%；$2Nf_0 \approx 2.7 \times 10^{5}$，$Nf_0hs \approx 677$，远大于 1，近似适用。第二种：$f_0 = e^{-20} \approx 2.1 \times 10^{-9}$，$2Nf_0 \approx 0.004$，$Nf_0hs \approx 10^{-6}$，无突变类实际上不存在（代码验算）。(b) 近似失效。突变最少的一类不断因漂变丢失，棘轮持续转动（Day 055 第 2 节）；大量弱选择的突变彼此干扰，频率远离确定性平衡，对中性多样性的降低小于 $f_0$ 所预测的（Charlesworth 2012；Day 053 第 3.3 节）。背景选择、棘轮与 Hill–Robertson 干扰在这里是同一过程的不同极限。(c) 有重组时 $2N_es$ 为 −2、−20 与 20，相对固定概率约为 0.313、$4.1 \times 10^{-8}$ 与 20.0；在这条染色体上 S 乘以 0.135，变为约 0.871、0.194 与 2.90（代码验算）。$s = -10^{-5}$ 的突变从几乎不可能固定变为接近中性的五分之一，有利突变的固定概率降为约七分之一。(d) 两种情形都预言多态明显降低，与第四染色体的观察都相容。区分清除与背景选择需要位点频谱（第一种情形下接近中性，清除之后偏向稀有变异）、多个基因座之间的一致性，以及多样性与功能元件密度的关系（表 2）。
4. (a) 两类事件独立，溯祖的总速率为 $1/(2NB) + \lambda$，$\mathrm{E}[T_2] = 2NB/(1 + 2NB\lambda)$ 代；$\pi = 2\mu\,\mathrm{E}[T_2]$，除以 $\theta = 4N\mu$ 即得。(b) $B = 1$ 时依次约为 9980、$8.33 \times 10^{5}$、$4.76 \times 10^{6}$ 与 $4.998 \times 10^{6}$；$B = 0.5$ 时约为 4995、$4.55 \times 10^{5}$、$4.55 \times 10^{6}$ 与 $4.995 \times 10^{6}$；$B = 0.05$ 时约为 500、$4.95 \times 10^{4}$、$2.50 \times 10^{6}$ 与 $4.95 \times 10^{6}$。上限都是 $1/(2\lambda) = 5 \times 10^{6}$（代码验算）。(c) $2NB\lambda \gg 1$ 时 $\pi \to 2\mu/\lambda$，与 N 和 B 都无关：谱系主要因清除而合并，背景选择对谱系时间尺度的缩放不再起作用。因此两种连锁选择的效应不能简单相乘：在清除频繁的区域，B 的差异几乎不改变多样性，若把观察到的降低全部归于背景选择，就会错估它的强度，需要联合推断两者的参数（Elyashiv et al. 2016）。这一公式本身也是近似，清除还改变谱系的形状（Day 052 第 3.2 节）。(d) 需相差 100 倍，例如 1 与 0.01；所需的 $U/R$ 相差 $\ln 100 \approx 4.6$（代码验算）。这意味着丰富物种单位图距上的有害突变率要高得多，而 Buffalo（2021）认为即使采用很强的选择参数，现有模型也不能再现观察到的关系（Day 054 第 5 节）。
5. (a) $p_A = 0.5$，$p_B = 0.45$，$D = 0.05 - 0.225 = -0.175$；$\mathrm{Var}(k) = p_A(1 - p_A) + p_B(1 - p_B) + 2D = 0.1475$，$D = 0$ 时为 0.4975。(b) $D' = -0.0875$，$\mathrm{Var}(k) = 0.3225$；四种单倍型的频率变为 0.1375、0.3625、0.3125 与 0.1875，平均适合度从 1.0955 升至 1.096375，增加 0.000875，恰为 $0.5 \times 0.175 \times (1.21 + 1 - 2.2)$（代码验算）。增量很小，因为相乘的适合度在算术尺度上只有很弱的正上位效应。(c) 重组前 $\mathrm{Var}(w)/\bar w^{2} \approx 0.00132$，重组后约为 0.00293，增加到 2.2 倍（代码验算）：重组恢复了被负 D 掩盖的适合度方差，下一轮选择的响应随之加快。(d) 修饰子的携带者产生更多 AB 与 ab，AB 的后代在随后的选择中扩散，修饰子随它们搭车上升（Day 055 第 4.1 节）。有限群体中漂变产生的 D 平均为负，因此即使没有上位效应、也没有初始的连锁不平衡，提高重组率的修饰子也受到青睐（Barton & Otto 2005）。在无限群体中，无上位效应时选择不产生 D（Day 055 练习 3），修饰子不受间接选择。
6. (a) M1：$\mathrm{E}[d] = 2\mu(T + 2N_{\mathrm{anc}}B) = 0.1 + 0.02B$，从 0.1004 升至 0.1126，比值约 1.12；M4：$0.01 + 0.02B$，从 0.0104 升至 0.0226，比值约 2.18（代码验算）。祖先多态的贡献 $4N_{\mathrm{anc}}\mu B$ 与 T 无关，分化越浅，它所占的比例越大，祖先群体中的连锁选择对分化的影响就越明显。(b) 约 55%；每个基因座只有 0.4 kb 时约 16%。M2 中几乎每项研究都发现强相关，因此"未发现相关"足以否定"多样性的变化主要来自突变率"；但它不能排除祖先群体中的连锁选择，也不能排除较弱的诱变作用。Begun 与 Aquadro 的对照是针对前一种假说的强检验，而不是"分化完全不随重组率变化"的证明。(c) 不能。M1 中突变率恒定，仍有过半的研究发现显著相关；M3 中 10.5% 的突变率差异使检出率升至 97.5%。显著的相关同时包含祖先连锁选择与突变的贡献，区分二者需要估计 $2N_{\mathrm{anc}}B$ 的作用，例如比较深浅不同的外类群。(d) 在 Day 053 练习 5 的设定中，$2N_{\mathrm{anc}}/T \approx 0.42$，B 从 1 降到 0.2 就使人类与黑猩猩之间的分化降低约 24%（代码验算），处境接近 M4。人类与狒狒的分歧深得多，祖先多态在分化中所占的比例小，祖先群体中的连锁选择只能使分化产生很弱的相关；因此，与狒狒的分化也随重组率降低（Hellmann et al. 2003），更支持突变与重组相关联。McGaugh 等（2012）则只分析近缘物种之间重组率保守的区域，以免重组图谱在物种间的差异干扰判断，结论是果蝇中的正相关来自重组对 Hill–Robertson 效应的调节，而主要不是诱变作用。
7. (a) 它是一个关于频率的主张：明确有害突变的清除与中性或极轻微有害突变的随机固定，远比明确有利突变的正选择频繁（Kimura & Ohta 1974）。多样性与重组率的正相关涉及中性位点上的多态水平，并不要求替代是适应性的：背景选择只需要有害突变（Charlesworth et al. 1993），它恰恰是第 5 条前半句所说的有害突变清除在连锁位点上的后果。只有当这一相关主要来自频繁的清除时，它才意味着许多替代是适应性的。(b) 同义突变对适合度的直接效应可能仍可忽略，但其多态水平与频谱由连锁选择塑造，不等于 $4N_e\mu$ 的平衡期望；"中性"指没有直接选择，而不是不受选择的影响。MK 检验比较同一基因的两类位点，二者经历相同的连锁选择，这在一定程度上抵消了它对多样性水平的影响；但连锁选择同时改变非同义突变的选择效率（练习 1），因此仍可能影响 α 的估计（Day 073）。(c) Kern 与 Hahn 强调适应性变异与连锁选择的普遍性，认为基因组数据已足以否定中性理论的普遍性，主张寻求更全面的理论；Jensen 等认为他们对中性理论的定义过窄，支持普遍适应性替代的证据被夸大了。分歧集中在 Day 050 第 4 节的后两个问题：替代中适应性的比例，以及多样性主要由 $N_e\mu$ 还是由连锁选择决定。(d) 至少应当包含突变率的变异、人口史与背景选择，并使用实际的重组图谱；在此基础上再检验清除与其他形式的选择。这一回答是对本周内容的综合，而非某项研究的结论。
8. (a) 一个合理的流程是：质量控制，用外类群确定祖先状态；按窗口计算 π、两个外类群的分化 d 与频谱（Day 044–045）；用 π/d 校正局部突变率之后，再检验多样性与重组率、功能元件密度的关系（第 5 节）；由重组图谱与保守元件构建 B 图（Day 053）；比较同义与非同义替换周围的多样性低谷（Day 052 第 5 节）；联合推断背景选择与清除的参数（Elyashiv et al. 2016）；用位点频谱推断人口史（Day 045），并在拟合的模型下用模拟检验各步的结论（Day 048）。(b) 祖先连锁选择对分化的影响约为 $4N_{\mathrm{anc}}\mu(1 - B)$，与分歧时间无关，在深的分化中所占的比例小；诱变作用则与分歧时间成比例地累积。若分化与重组率的相对相关在远缘外类群中与近缘外类群一样强，支持诱变作用；若只出现在近缘外类群中，支持祖先连锁选择（练习 6）。还需注意重组图谱在长时间尺度上会改变，可借鉴 McGaugh 等（2012）只用重组率保守的区域。(c) 不能直接使用。"无连锁选择时的多样性"依赖于模型及其参数：效应分布、突变率、人口史，以及清除与背景选择能否分开（练习 4）；讨论 Lewontin 悖论还需要普查大小与 $N_e/N_c$ 的估计，而这些估计本身的不确定性很大（Day 054 第 5 节；Buffalo 2021）。

</details>

---

## 5 文献精读：Begun 与 Aquadro（1992）

**出处与背景.** 本文是发表于 *Nature* 第 356 卷的一篇两页短文。此前已有两个低重组区域的报道。*yellow–achaete–scute* 区域位于 X 染色体端粒附近的低交换区，Aguadé、Miyashita 与 Langley（1989）用限制性图谱调查了其中约 106 kb，176 个位点中只有 9 个限制性位点多态；Begun 与 Aquadro（1991）发现该区域在黑腹果蝇与拟果蝇中都变异偏低，并归因于近期有利突变固定造成的搭车。Berry、Ajioka 与 Kreitman（1991）在不重组的第四染色体上测序了 *ci<sup>D</sup>* 基因座的 1.1 kb，黑腹果蝇的 10 个品系中没有多态，两物种之间的分化却约为 5%。理论方面，Kaplan、Hudson 与 Langley（1989）刚把搭车写成溯祖模型（Day 052）。

**研究问题.** 低重组区的多样性偏低是个别现象，还是全基因组的规律？若是规律，它来自突变率或功能约束的差异，还是连锁位点上的选择？

**方法.** 作者比较了分布于整个基因组的 20 个基因区域在黑腹果蝇自然群体中的核苷酸多样性与区域重组率，并以这些区域在黑腹果蝇与拟果蝇之间的分化作为对照。对照的逻辑来自 Day 050：中性替代速率等于突变率，若多样性偏低源于突变率偏低或约束更强，分化也应同样偏低。

**主要结果.**
- 核苷酸多样性与区域重组率正相关。
- 种间分化与重组率不相关，因此这一相关不能用突变率或功能约束的差异解释。
- 作者认为，相关可能来自有利突变固定时的遗传搭车；搭车似乎发生在果蝇基因组的很大一部分，可能是自然界遗传变异水平的一个主要约束（Begun & Aquadro 1992）。

**评价.**
- *贡献*：本文把两个个案变成了全基因组的模式。以分化作对照，直接用中性理论的预测排除了突变解释，是中性理论作为零模型的范例（Day 050 第 1.2 节）。两年后，Hudson（1994）的综述已把低重组区的低变异当作需要解释的普遍现象来讨论。
- *局限*：第一，相关本身不能区分搭车与背景选择（Charlesworth et al. 1993）；Hudson（1994）认为必须同时考虑二者。区分它们需要其他印记（表 2），例如 Andolfatto 与 Przeworski（2001）分析了分布于基因组的 29 个基因座，发现在非洲群体中，交换率较低的区域稀有变异较多。第二，"分化不相关"受统计功效与图谱分辨率的限制：祖先群体中的连锁选择本身就会使分化弱相关，20 个基因座未必能检出（练习 6）；Kulathinal 等（2008）在拟暗果蝇（*D. pseudoobscura*）中用细尺度图谱发现，交换率能预测多样性与种间差异，细尺度估计的预测力远强于宽尺度估计，他们认为诱变与选择两类作用都存在。第三，分化的相关也不能直接读作诱变作用。人类中低重组区与黑猩猩和狒狒的分化都较低，Hellmann 等（2003）据此认为突变与重组相关联；McGaugh 等（2012）在拟暗果蝇与 *D. miranda* 中只分析重组率保守的区域，则认为正相关来自重组对 Hill–Robertson 效应的调节，而主要不是诱变。
- *后续*：基因组数据把这一相关变成了定量模型。Elyashiv 等（2016）在黑腹果蝇中联合推断背景选择与清除的参数，可靠地预测了 1 Mb 尺度上的多样性，并认为连锁选择的影响比此前认为的更大；人类也有了 B 图（McVicker et al. 2009）。跨物种比较把问题引向 Lewontin 悖论（Corbett-Detig et al. 2015；Buffalo 2021），Cutter 与 Payseur（2013）则讨论了连锁选择的印记为何因物种而异。

**讨论题.**
1. 若只报告多样性与重组率的相关而没有分化的对照，结论弱在哪里？用 Day 050 第 2.3 节"同一过程的两个阶段"说明。
2. 本文解释为搭车，一年后出现了背景选择。用今天的数据，你会如何区分二者？
3. 由练习 6，一项 20 个基因座的研究"未发现分化与重组率相关"，能排除什么、不能排除什么？
4. 本文常被引作反对中性理论的证据。它反对的是中性理论的哪一部分（练习 7）？

---

## 6 自测清单

- [ ] 我能说明中性替代速率为什么等于突变率、与 $N_e$ 及其波动无关，并计算分化中祖先多态的贡献。
- [ ] 我能区分分子钟过度离散的中性来源与选择来源。
- [ ] 我能用 $R_D$ 与 $R_H$ 解释中性指数为什么大于 1，并写出伽马 DFE 下选择效率对 $N_e$ 的标度律。
- [ ] 我能计算一次清除的持续时间、半宽与恢复时间，以及循环清除下的多样性。
- [ ] 我能计算无突变类的频率与 B 值，并说明背景选择与清除各自的印记。
- [ ] 我能说明 Lewontin 悖论的各种候选解释如何压缩多样性的范围，以及连锁选择为什么量级不足。
- [ ] 我能说明 Muller 棘轮、Fisher–Muller 效应与重组修饰子的成立条件，并把它们归入 Hill–Robertson 干扰。
- [ ] 我能复述 Begun 与 Aquadro（1992）以分化为对照的论证，并指出它能排除什么、不能排除什么。

---

## 参考文献

- Aguadé, M., Miyashita, N., & Langley, C. H. (1989). Reduced variation in the *yellow-achaete-scute* region in natural populations of *Drosophila melanogaster*. *Genetics, 122*(3), 607–615. https://doi.org/10.1093/genetics/122.3.607 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203734)］
- Andolfatto, P., & Przeworski, M. (2001). Regions of lower crossing over harbor more rare variants in African populations of *Drosophila melanogaster*. *Genetics, 158*(2), 657–665. https://doi.org/10.1093/genetics/158.2.657 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1461661)］
- Barton, N. H. (1995). A general model for the evolution of recombination. *Genetical Research, 65*(2), 123–144. https://doi.org/10.1017/S0016672300033140
- Barton, N. H., & Otto, S. P. (2005). Evolution of recombination due to random drift. *Genetics, 169*(4), 2353–2370. https://doi.org/10.1534/genetics.104.032821
- Bedford, T., Wapinski, I., & Hartl, D. L. (2008). Overdispersion of the molecular clock varies between yeast, *Drosophila* and mammals. *Genetics, 179*(2), 977–984. https://doi.org/10.1534/genetics.108.089185 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2429890)］
- Begun, D. J., & Aquadro, C. F. (1991). Molecular population genetics of the distal portion of the X chromosome in *Drosophila*: Evidence for genetic hitchhiking of the *yellow-achaete* region. *Genetics, 129*(4), 1147–1158. https://doi.org/10.1093/genetics/129.4.1147 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204778)］
- Begun, D. J., & Aquadro, C. F. (1992). Levels of naturally occurring DNA polymorphism correlate with recombination rates in *D. melanogaster*. *Nature, 356*, 519–520. https://doi.org/10.1038/356519a0
- Berry, A. J., Ajioka, J. W., & Kreitman, M. (1991). Lack of polymorphism on the *Drosophila* fourth chromosome resulting from selection. *Genetics, 129*(4), 1111–1117. https://doi.org/10.1093/genetics/129.4.1111 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1204775)］
- Buffalo, V. (2021). Quantifying the relationship between genetic diversity and population size suggests natural selection cannot explain Lewontin's Paradox. *eLife, 10*, e67509. https://doi.org/10.7554/eLife.67509 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8486380)］
- Charlesworth, B. (1994). The effect of background selection against deleterious mutations on weakly selected, linked variants. *Genetical Research, 63*(3), 213–227. https://doi.org/10.1017/S0016672300032365
- Charlesworth, B. (2012). The effects of deleterious mutations on evolution at linked sites. *Genetics, 190*(1), 5–22. https://doi.org/10.1534/genetics.111.134288 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3249359)］
- Charlesworth, B., & Jensen, J. D. (2022). How can we resolve Lewontin's paradox? *Genome Biology and Evolution, 14*(7), evac096. https://doi.org/10.1093/gbe/evac096 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9305300)］
- Charlesworth, B., Morgan, M. T., & Charlesworth, D. (1993). The effect of deleterious mutations on neutral molecular variation. *Genetics, 134*(4), 1289–1303. https://doi.org/10.1093/genetics/134.4.1289 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205596)］
- Chen, J., Glémin, S., & Lascoux, M. (2017). Genetic diversity and the efficacy of purifying selection across plant and animal species. *Molecular Biology and Evolution, 34*(6), 1417–1428. https://doi.org/10.1093/molbev/msx088 ［[HAL 全文](https://hal.umontpellier.fr/hal-03078522)］
- Coop, G. (2016). Does linked selection explain the narrow range of genetic diversity across species? *bioRxiv*. https://doi.org/10.1101/042598
- Corbett-Detig, R. B., Hartl, D. L., & Sackton, T. B. (2015). Natural selection constrains neutral diversity across a wide range of species. *PLoS Biology, 13*(4), e1002112. https://doi.org/10.1371/journal.pbio.1002112 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4393120)］
- Cutter, A. D., & Payseur, B. A. (2013). Genomic signatures of selection at linked sites: Unifying the disparity among species. *Nature Reviews Genetics, 14*(4), 262–274. https://doi.org/10.1038/nrg3425 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4066956)］
- Elyashiv, E., Sattath, S., Hu, T. T., Strutsovsky, A., McVicker, G., Andolfatto, P., Coop, G., & Sella, G. (2016). A genomic map of the effects of linked selection in *Drosophila*. *PLoS Genetics, 12*(8), e1006130. https://doi.org/10.1371/journal.pgen.1006130 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4990265)］
- Enard, D., Messer, P. W., & Petrov, D. A. (2014). Genome-wide signals of positive selection in human evolution. *Genome Research, 24*(6), 885–895. https://doi.org/10.1101/gr.164822.113 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4032853)］
- Felsenstein, J. (1974). The evolutionary advantage of recombination. *Genetics, 78*(2), 737–756. https://doi.org/10.1093/genetics/78.2.737 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1213231)］
- Galtier, N. (2016). Adaptive protein evolution in animals and the effective population size hypothesis. *PLoS Genetics, 12*(1), e1005774. https://doi.org/10.1371/journal.pgen.1005774 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4709115)］
- Gerrish, P. J., & Lenski, R. E. (1998). The fate of competing beneficial mutations in an asexual population. *Genetica, 102/103*, 127–144. https://doi.org/10.1023/A:1017067816551
- Gillespie, J. H. (1984). The molecular clock may be an episodic clock. *Proceedings of the National Academy of Sciences of the United States of America, 81*(24), 8009–8013. https://doi.org/10.1073/pnas.81.24.8009 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC392283)］
- Haigh, J. (1978). The accumulation of deleterious genes in a population—Muller's ratchet. *Theoretical Population Biology, 14*(2), 251–267. https://doi.org/10.1016/0040-5809(78)90027-8
- Hellmann, I., Ebersberger, I., Ptak, S. E., Pääbo, S., & Przeworski, M. (2003). A neutral explanation for the correlation of diversity with recombination rates in humans. *American Journal of Human Genetics, 72*(6), 1527–1535. https://doi.org/10.1086/375657 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1180312)］
- Hernandez, R. D., Kelley, J. L., Elyashiv, E., Melton, S. C., Auton, A., McVean, G., 1000 Genomes Project, Sella, G., & Przeworski, M. (2011). Classic selective sweeps were rare in recent human evolution. *Science, 331*(6019), 920–924. https://doi.org/10.1126/science.1198878 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3669691)］
- Hill, W. G., & Robertson, A. (1966). The effect of linkage on limits to artificial selection. *Genetical Research, 8*(3), 269–294. https://doi.org/10.1017/S0016672300010156
- Hudson, R. R. (1994). How can the low levels of DNA sequence variation in regions of the *Drosophila* genome with low recombination rates be explained? *Proceedings of the National Academy of Sciences of the United States of America, 91*(15), 6815–6818. https://doi.org/10.1073/pnas.91.15.6815 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC44288)］
- Hudson, R. R., & Kaplan, N. L. (1995). Deleterious background selection with recombination. *Genetics, 141*(4), 1605–1617. https://doi.org/10.1093/genetics/141.4.1605 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1206891)］
- Jensen, J. D., Payseur, B. A., Stephan, W., Aquadro, C. F., Lynch, M., Charlesworth, D., & Charlesworth, B. (2019). The importance of the Neutral Theory in 1968 and 50 years on: A response to Kern and Hahn 2018. *Evolution, 73*(1), 111–114. https://doi.org/10.1111/evo.13650 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC6496948)］
- Kaplan, N. L., Hudson, R. R., & Langley, C. H. (1989). The "hitchhiking effect" revisited. *Genetics, 123*(4), 887–899. https://doi.org/10.1093/genetics/123.4.887 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203897)］
- Keightley, P. D., & Otto, S. P. (2006). Interference among deleterious mutations favours sex and recombination in finite populations. *Nature, 443*(7107), 89–92. https://doi.org/10.1038/nature05049
- Kern, A. D., & Hahn, M. W. (2018). The neutral theory in light of natural selection. *Molecular Biology and Evolution, 35*(6), 1366–1371. https://doi.org/10.1093/molbev/msy092 ［[作者主页 PDF](https://hahnlab.sitehost.iu.edu/Publications/KernHahn2018.pdf)］
- Kim, Y., & Nielsen, R. (2004). Linkage disequilibrium as a signature of selective sweeps. *Genetics, 167*(3), 1513–1524. https://doi.org/10.1534/genetics.103.025387 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1470945)］
- Kimura, M., & Ohta, T. (1971). Protein polymorphism as a phase of molecular evolution. *Nature, 229*(5285), 467–469. https://doi.org/10.1038/229467a0
- Kimura, M., & Ohta, T. (1974). On some principles governing molecular evolution. *Proceedings of the National Academy of Sciences of the United States of America, 71*(7), 2848–2852. https://doi.org/10.1073/pnas.71.7.2848 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC388569)］
- Kondrashov, A. S. (1988). Deleterious mutations and the evolution of sexual reproduction. *Nature, 336*(6198), 435–440. https://doi.org/10.1038/336435a0
- Kulathinal, R. J., Bennett, S. M., Fitzpatrick, C. L., & Noor, M. A. F. (2008). Fine-scale mapping of recombination rate in *Drosophila* refines its correlation to diversity and divergence. *Proceedings of the National Academy of Sciences of the United States of America, 105*(29), 10051–10056. https://doi.org/10.1073/pnas.0801848105 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2481358)］
- Leffler, E. M., Bullaughey, K., Matute, D. R., Meyer, W. K., Ségurel, L., Venkat, A., Andolfatto, P., & Przeworski, M. (2012). Revisiting an old riddle: What determines genetic diversity levels within species? *PLoS Biology, 10*(9), e1001388. https://doi.org/10.1371/journal.pbio.1001388 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3439417)］
- Lewontin, R. C. (1974). *The genetic basis of evolutionary change*. Columbia University Press.
- McDonald, M. J., Rice, D. P., & Desai, M. M. (2016). Sex speeds adaptation by altering the dynamics of molecular evolution. *Nature, 531*(7593), 233–236. https://doi.org/10.1038/nature17143 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855304)］
- McGaugh, S. E., Heil, C. S., Manzano-Winkler, B., Loewe, L., Goldstein, S., Himmel, T. L., & Noor, M. A. F. (2012). Recombination modulates how selection affects linked sites in *Drosophila*. *PLoS Biology, 10*(11), e1001422. https://doi.org/10.1371/journal.pbio.1001422 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3496668)］
- McVicker, G., Gordon, D., Davis, C., & Green, P. (2009). Widespread genomic signatures of natural selection in hominid evolution. *PLoS Genetics, 5*(5), e1000471. https://doi.org/10.1371/journal.pgen.1000471 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2669884)］
- Nordborg, M., Charlesworth, B., & Charlesworth, D. (1996). The effect of recombination on background selection. *Genetical Research, 67*(2), 159–174. https://doi.org/10.1017/S0016672300033619
- Ohta, T. (1973). Slightly deleterious mutant substitutions in evolution. *Nature, 246*(5428), 96–98. https://doi.org/10.1038/246096a0
- Ohta, T. (1993). An examination of the generation-time effect on molecular evolution. *Proceedings of the National Academy of Sciences of the United States of America, 90*(22), 10676–10680. https://doi.org/10.1073/pnas.90.22.10676 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC47840)］
- Otto, S. P., & Barton, N. H. (1997). The evolution of recombination: Removing the limits to natural selection. *Genetics, 147*(2), 879–906. https://doi.org/10.1093/genetics/147.2.879 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1208206)］
- Sattath, S., Elyashiv, E., Kolodny, O., Rinott, Y., & Sella, G. (2011). Pervasive adaptive protein evolution apparent in diversity patterns around amino acid substitutions in *Drosophila simulans*. *PLoS Genetics, 7*(2), e1001302. https://doi.org/10.1371/journal.pgen.1001302 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3037414)］
- Welch, J. J., Eyre-Walker, A., & Waxman, D. (2008). Divergence and polymorphism under the nearly neutral theory of molecular evolution. *Journal of Molecular Evolution, 67*, 418–426. https://doi.org/10.1007/s00239-008-9146-9
- Whitney, K. D., & Garland, T., Jr. (2010). Did genetic drift drive increases in genome complexity? *PLoS Genetics, 6*(8), e1001080. https://doi.org/10.1371/journal.pgen.1001080 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2928810)］

本周其余文献见 Day 050–055 各讲的参考文献，汇总于 [references.bib](../../references.bib)。

---

**下周预告** 第 9 周 · 数量遗传学（[Day 057：数量性状与多基因遗传](../week09/day057-quantitative-traits-polygenic-inheritance.md)）
