# Day 028 · 第 4 周复盘：群体遗传学基础

> **部分** 第二部分 群体遗传学 ｜ **周次** 第 4 周 ｜ **发布日期** 2026-11-30 ｜ **建议用时** 约 90 分钟
> **本周讲次** Day 022 至 Day 027
> **精读文献** Lewontin & Hubby（1966）

## 1 本周知识结构

```mermaid
flowchart TD
  A["Hardy–Weinberg 平衡：零模型<br/>Day 022"] --> B["偏离 HWE：近交、选型交配、群体结构<br/>Day 023"]
  A --> C["两位点：连锁不平衡<br/>Day 024"]
  B --> C
  A --> D["单位点选择模型<br/>Day 025"]
  D --> E["显性、超显性与低显性<br/>Day 026"]
  E --> F["频率依赖、时空异质与平衡选择<br/>Day 027"]
  F --> G["第 5 周：遗传漂变与有效群体大小"]
  C --> G
```

本周围绕三个问题展开。第一，**没有进化力量时会发生什么**：Hardy–Weinberg 原理给出单位点的零模型，偏离它的方式提示近交、群体结构或技术误差；连锁不平衡把零模型推广到两个位点，并说明位点间的关联只能逐代衰减。第二，**选择如何改变频率**：从单倍体到二倍体，从加性到显性与隐性，选择使等位基因频率沿 S 形轨迹变化，而显性度决定了新突变能否被选择"看到"。第三，**选择如何维持变异**：杂合子优势、负频率依赖选择以及时空异质的选择都可以维持多态，但它们留下的群体遗传学信号常常难以区分。这些问题都假定群体无限大；下一周将引入遗传漂变。

---

## 2 核心结论

1. 在随机交配等假设下，等位基因频率代代不变，常染色体位点一代即达到 $p^{2} : 2pq : q^{2}$ 的比例；两性频率不同或 X 连锁时需要更多世代（Hardy 1908；Weinberg 1908）。Hardy–Weinberg 原理的价值在于作为零模型：符合比例并不等于没有进化（Day 022）。
2. 近交系数 $F$ 度量杂合子相对于期望的缺失；近交、正选型交配与群体结构都会造成杂合子缺失，但影响的位点范围不同。Wahlund 效应的大小等于亚群体间频率方差的两倍（Wahlund 1928）；Hardy–Weinberg 的卡方统计量等于 $n\hat F^{2}$，检验功效有限，小样本与稀有等位基因应使用精确检验（Wigginton et al. 2005）（Day 023）。
3. 连锁不平衡可用 $D$、$D'$ 与 $r^{2}$ 度量，三者反映非随机关联的不同侧面（Slatkin 2008）。重组使 $D$ 每代按 $(1 - c)$ 衰减，不连锁的位点之间也需数代才消失；突变、漂变、群体混合、选择与选型交配都会产生连锁不平衡，其范围反映群体历史（Reich et al. 2001）（Day 024）。
4. 频率变化只取决于相对适合度。单倍体或基因选择下，等位基因频率的对数几率随时间线性增加；一个有利等位基因完成替代所需的代数约与 $1/s$ 成正比、与群体大小的对数成正比。Haldane（1924）用桦尺蛾的例子说明自然选择可以很强（Day 025）。
5. 显性度 $h$ 决定稀有等位基因的命运：稀有时 $\Delta p \approx shp$，接近固定时约与 $1 - h$ 成正比。新的有利突变偏向显性的效应称为 Haldane 筛（Haldane 1927），但它不适用于来自现存变异的适应（Orr & Betancourt 2001）（Day 026）。
6. 杂合子优势产生稳定的内部平衡 $\hat p = t/(s + t)$，代价是分离负荷；低显性产生不稳定平衡。镰状细胞多态的证据包括地理相关、个体层面的保护与模型预测（Allison 1954；Piel et al. 2010）（Day 026）。
7. 负频率依赖选择、软选择下的空间异质与时间波动都能维持多态；在频率依赖选择下，选择不一定提高平均适合度；时间波动时起作用的是几何平均适合度。平衡选择提高邻近中性位点的多样性，但其信号狭窄且易被混淆（Charlesworth 2006）（Day 027）。

---

## 3 公式与模型速查

| 模型或公式 | 表达式 | 主要假设 | 出处 |
|---|---|---|---|
| Hardy–Weinberg 比例 | $p^{2},\ 2pq,\ q^{2}$ | 随机交配，无进化力量，两性频率相同 | Day 022 |
| X 连锁平衡频率 | $\bar p = (p_m + 2p_f)/3$ | XY 系统，随机交配 | Day 022 |
| 近交下的基因型频率 | $P = p^{2} + Fpq$，$H = 2pq(1 - F)$ | $F$ 为偏离参数 | Day 023 |
| 部分自交的平衡 | $\hat F = s/(2 - s)$ | 自交率 $s$，其余随机异交 | Day 023 |
| Wahlund 效应 | $\bar H = 2\bar p\bar q - 2\sigma_p^{2}$ | 各亚群体内处于 HWE | Day 023 |
| 卡方统计量 | $X^{2} = n\hat F^{2}$ | 两个等位基因，期望数由样本频率计算 | Day 023 |
| 连锁不平衡 | $D = p_{AB} - p_A p_B$，$r^{2} = D^{2}/(p_A p_a p_B p_b)$ | — | Day 024 |
| 重组下的衰减 | $D_t = D_0(1 - c)^{t}$ | 随机交配大群体 | Day 024 |
| 漂变–重组平衡 | $E[r^{2}] \approx 1/(1 + 4N_e c)$ | Sved 的近似 | Day 024 |
| 单倍体选择 | $\ln(p_t/q_t) = \ln(p_0/q_0) + t\ln(1 + s)$ | 适合度恒定 | Day 025 |
| 二倍体选择 | $\Delta p = \frac{pq}{2\bar w}\frac{d\bar w}{dp}$ | 生存力选择，适合度恒定 | Day 025 |
| 显性度参数化 | $\Delta p = spq[h + p(1 - 2h)]/\bar w$ | $w = 1 + s,\ 1 + hs,\ 1$ | Day 026 |
| 杂合子优势平衡 | $\hat p = t/(s + t)$，负荷 $st/(s + t)$ | $w = 1 - s,\ 1,\ 1 - t$ | Day 026 |
| 负频率依赖（单倍体） | $w_A = 1 + s(p^{*} - p)$ | 线性频率依赖 | Day 027 |
| Levene 保护条件 | $cw_1 + (1 - c)w_2 > 1$ 且 $c/w_1 + (1 - c)/w_2 > 1$ | 单倍体，软选择 | Day 027 |

---

## 4 综合练习

1. **（计算）** 某位点 200 个个体的基因型为 $AA$ 25、$Aa$ 50、$aa$ 125。(a) 计算 $p$、各基因型的期望数与 $\hat F$。(b) 计算卡方统计量与 $P$ 值，并验证 $X^{2} = n\hat F^{2}$。(c) 列出至少三种可能的解释，并说明如何用其他位点的数据区分它们。
2. **（计算）** 两个大小相等的亚群体中，位点 1 上 $A$ 的频率分别为 0.1 与 0.5，位点 2 上 $B$ 的频率分别为 0.3 与 0.9，两个亚群体各自处于 Hardy–Weinberg 平衡与连锁平衡。若把它们合并为一个样本：(a) 位点 1 的观察杂合度、期望杂合度与 $F$ 各是多少？(b) 两个位点之间的 $D$ 与 $r^{2}$ 是多少？(c) 这两种信号有什么共同的来源？
3. **（计算）** (a) 两个位点之间的重组率为 0.02，50 代后 $D$ 降为原来的多少？半衰期是多少代？(b) 按 Sved 的近似，若 $c = 0.001$，有效群体大小为 1000 与 10,000 时 $E[r^{2}]$ 各是多少？这说明了什么？
4. **（计算）** 在基因选择下，$s = 0.02$。一个等位基因从 0.1% 增加到 99.9% 需要多少代？与近似 $t \approx \frac{1}{s}\ln\frac{p_t q_0}{q_t p_0}$ 的结果比较。
5. **（计算与概念）** 设 $s = 0.05$。(a) 分别取 $h = 0.1$、0.5 与 0.9，等位基因稀有时每代的相对增长率约为多少？按 $2hs$ 的近似，新突变存留的概率各约为多少？(b) 这对"适应的遗传结构"有什么预测？在什么条件下这一预测不成立？
6. **（计算）** (a) 设杂合子优势位点上 $s = t = 0.1$，求平衡频率与分离负荷。(b) 若每个位点的分离负荷为 0.01，而各位点的效应相乘，则 100 个与 1000 个这样的位点使群体的平均适合度降为最优基因型的多少？若每个位点的负荷为 0.001 呢？(c) 结合第 5 节，这一计算为什么构成对"大量多态都由杂合子优势维持"这一观点的挑战？
7. **（计算）** 一个单倍体等位基因的相对适合度在四年一个周期内依次为 1.3、0.8、1.1、0.85（相对于另一等位基因的 1）。(a) 计算算术平均与几何平均。(b) 从 0.5 出发，经过 10 个周期后频率是多少？(c) 为什么算术平均大于 1 的等位基因仍会减少？
8. **（论述）** 第 5 节的精读表明，自然群体中存在大量蛋白质多态。结合本周的模型，列举至少三类可能维持这些多态的解释，说明每一类解释作出的可检验预测，并指出本周的哪些工具可以用来检验它们。

<details>
<summary>答案要点</summary>

1. (a) $p = (50 + 50)/400 = 0.25$；期望数为 12.5、75、112.5；$\hat F = 1 - 0.25/0.375 \approx 0.333$。(b) $X^{2} \approx 22.2 = 200 \times 0.333^{2}$，$P \approx 2.4 \times 10^{-6}$（代码验算）。(c) 近交（所有位点都应表现杂合子缺失）；群体结构，即 Wahlund 效应（亚群体间频率差异大的位点缺失更明显，分亚群分析时减弱）；技术误差，如零等位基因或判型错误（只影响少数位点或少数样本）（Day 023）。
2. (a) $\bar p = 0.3$，观察杂合度 0.34，期望杂合度 0.42，缺失 0.08，等于 $2\sigma_p^{2}$；$F \approx 0.19$。(b) $D = \frac{1}{4}(0.1 - 0.5)(0.3 - 0.9) = 0.06$，$r^{2} \approx 0.071$（代码验算）。(c) 二者都来自合并了频率不同的亚群体：单位点的杂合子缺失来自频率的方差，两位点的连锁不平衡来自两个位点频率差异的协方差（Day 023–024）。
3. (a) $(0.98)^{50} \approx 0.364$；半衰期约 34.3 代。(b) $N_e = 1000$ 时约 0.20，$N_e = 10{,}000$ 时约 0.024（代码验算）：有效群体越小，漂变产生的连锁不平衡越强，延伸得越远（Day 024）。
4. 约 698 代；近似给出约 691 代，略偏小（代码验算）。
5. (a) 稀有时 $\Delta p/p \approx sh$：依次为 0.005、0.025 与 0.045；存留概率约为 0.01、0.05 与 0.09。(b) 由新突变推动的适应中，被固定的有利突变应偏向显性；但若适应来自现存变异，固定概率大体上与显性度无关，这一预测不再成立（Orr & Betancourt 2001）。
6. (a) $\hat p = 0.5$，负荷 $= 0.01/0.2 = 0.05$。(b) $0.99^{100} \approx 0.37$，$0.99^{1000} \approx 4.3 \times 10^{-5}$；负荷为 0.001 时 $0.999^{1000} \approx 0.37$（代码验算）。(c) 若成千上万个多态位点都由杂合子优势维持、且负荷相乘，群体的平均适合度相对于最优基因型将低得难以置信；这正是 Lewontin 与 Hubby 的发现所引出的难题（Lewontin 1974）。这一计算依赖于负荷相乘、以最优基因型为参照等假设，后来的讨论对这些假设本身也有争议。
7. (a) 算术平均 1.0125，几何平均约 0.993。(b) 约 0.43（代码验算）。(c) 长期频率变化取决于各年适合度的乘积，即几何平均；几何平均小于 1，等位基因便逐渐减少（Day 027）。
8. 要点示例：(1) 中性理论：多态主要是选择中性的变异在突变与漂变之间的平衡，预测多样性随有效群体大小增加，且位点频谱符合中性预期（Day 033、Day 045、Day 050）。(2) 杂合子优势或其他平衡选择：预测被选位点附近多样性升高、中等频率变异过多，有时出现跨物种多态；但要面对负荷问题（Day 026–027）。(3) 突变–选择平衡：大量轻微有害的变异在被清除之前暂时存在，预测这些变异多为稀有（Day 034）。本周的工具中，Hardy–Weinberg 比例与 $F$ 可以检查取样与群体结构，连锁不平衡与单倍型结构可以寻找平衡选择或正选择的印记，单位点选择模型可以把观察到的频率与假设的选择强度联系起来；但区分这些解释还需要下一周引入的漂变与溯祖理论。

</details>

---

## 5 文献精读：Lewontin & Hubby（1966）

**出处与背景.** 本文是 *Genetics* 第 54 卷两篇连续论文中的第二篇，第一篇（Hubby & Lewontin 1966）介绍方法，第二篇把方法用于自然群体。20 世纪中叶，群体遗传学的核心争论之一是自然群体中有多少遗传变异：经典学派认为大多数位点基本上是单态的，平衡学派则认为许多位点是多态的，并由平衡选择维持（Day 004）。在分子方法出现之前，这个问题缺乏无偏的数据。

**研究问题.** 一个典型的自然群体中，有多大比例的位点是多态的？个体在多少位点上是杂合的？

**方法.** 作者用凝胶电泳检测拟暗果蝇（*Drosophila pseudoobscura*）的酶与幼虫蛋白：编码蛋白质的等位基因若导致氨基酸电荷的改变，蛋白质在凝胶中的迁移速率就会不同。关键在于位点的选取不依赖于事先是否知道它们存在变异，因而可以把被检测的位点看作基因组位点的一个近乎无偏的样本（Charlesworth et al. 2016）。

**主要结果.** 在来自自然群体的 43 个品系中，18 个位点里有 9 个检测到等位基因变异（Hubby & Lewontin 1966）。第二篇论文据此得出结论：拟暗果蝇基因组中约 39% 的位点存在遗传变异（Lewontin & Hubby 1966）。同年，Harris（1966）在人类酶蛋白中也发现了大量多态。

**评价.**
- *贡献*：首次给出了自然群体遗传变异的近乎无偏的估计，并与 Harris（1966）一起开启了在分子水平研究自然遗传变异的现代时期（Charlesworth et al. 2016）。
- *局限*：电泳主要检测改变电荷的氨基酸替换（Charlesworth et al. 2016）；作者本人列出了方法的若干局限，并认为它只能捕获实际存在的变异中的一小部分（Lewontin & Hubby 1966）；被检测的位点数量也很有限。
- *难题*：如此丰富的变异若都由杂合子优势维持，群体将承受难以置信的遗传负荷（练习 6；Lewontin 1974）。这一难题是 Kimura（1968）提出中性理论的背景之一，也引发了此后关于多态维持机制的长期争论（Day 004、Day 050）。

**讨论题.**
1. 为什么"位点的选取不依赖于事先是否知道其变异"是这项研究最重要的设计特点？
2. 电泳低估变异的方向是什么？这会如何影响对"多态是否需要选择维持"的讨论？
3. 若今天用全基因组测序重做这项研究，你会测量哪些量，用本周与下周的哪些模型来解释？

---

## 6 自测清单

- [ ] 我能推导 Hardy–Weinberg 比例，并处理多等位基因与 X 连锁的情形。
- [ ] 我能用 $F$ 描述杂合子缺失，区分近交、选型交配、群体结构与技术误差，并选择合适的检验方法。
- [ ] 我能计算 $D$、$D'$ 与 $r^{2}$，推导重组下的衰减，并解释群体混合如何产生连锁不平衡。
- [ ] 我能推导单倍体与二倍体模型中的频率变化，并估计一次替代所需的时间。
- [ ] 我能解释显性度对频率轨迹的影响与 Haldane 筛的含义。
- [ ] 我能推导杂合子优势的平衡频率与分离负荷，并判断平衡的稳定性。
- [ ] 我能说明负频率依赖、空间异质与时间波动选择维持多态的条件，以及平衡选择的基因组印记。

---

## 参考文献

- Allison, A. C. (1954). Protection afforded by sickle-cell trait against subtertian malarial infection. *British Medical Journal, 1*(4857), 290–294. https://doi.org/10.1136/bmj.1.4857.290 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC2093356)］
- Charlesworth, B., Charlesworth, D., Coyne, J. A., & Langley, C. H. (2016). Hubby and Lewontin on protein variation in natural populations: When molecular genetics came to the rescue of population genetics. *Genetics, 203*(4), 1497–1503. https://doi.org/10.1534/genetics.115.185975 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4981259)］
- Charlesworth, D. (2006). Balancing selection and its effects on sequences in nearby genome regions. *PLoS Genetics, 2*(4), e64. https://doi.org/10.1371/journal.pgen.0020064 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1449905)］
- Haldane, J. B. S. (1924). A mathematical theory of natural and artificial selection. Part I. *Transactions of the Cambridge Philosophical Society, 23*, 19–41.（DOI 未核实）
- Haldane, J. B. S. (1927). A mathematical theory of natural and artificial selection, Part V: Selection and mutation. *Proceedings of the Cambridge Philosophical Society, 23*, 838–844. https://doi.org/10.1017/S0305004100015644
- Hardy, G. H. (1908). Mendelian proportions in a mixed population. *Science, 28*(706), 49–50. https://doi.org/10.1126/science.28.706.49
- Harris, H. (1966). Enzyme polymorphisms in man. *Proceedings of the Royal Society of London. Series B, Biological Sciences, 164*(995), 298–310. https://doi.org/10.1098/rspb.1966.0032
- Hubby, J. L., & Lewontin, R. C. (1966). A molecular approach to the study of genic heterozygosity in natural populations. I. The number of alleles at different loci in *Drosophila pseudoobscura*. *Genetics, 54*(2), 577–594. https://doi.org/10.1093/genetics/54.2.577
- Kimura, M. (1968). Evolutionary rate at the molecular level. *Nature, 217*(5129), 624–626. https://doi.org/10.1038/217624a0
- Lewontin, R. C. (1974). *The genetic basis of evolutionary change*. Columbia University Press.
- Lewontin, R. C., & Hubby, J. L. (1966). A molecular approach to the study of genic heterozygosity in natural populations. II. Amount of variation and degree of heterozygosity in natural populations of *Drosophila pseudoobscura*. *Genetics, 54*(2), 595–609. https://doi.org/10.1093/genetics/54.2.595 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1211186)］
- Orr, H. A., & Betancourt, A. J. (2001). Haldane's sieve and adaptation from the standing genetic variation. *Genetics, 157*(2), 875–884.（DOI 未核实）［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1449620)］
- Piel, F. B., Patil, A. P., Howes, R. E., Nyangiri, O. A., Gething, P. W., Williams, T. N., Weatherall, D. J., & Hay, S. I. (2010). Global distribution of the sickle cell gene and geographical confirmation of the malaria hypothesis. *Nature Communications, 1*, 104. https://doi.org/10.1038/ncomms1104
- Reich, D. E., Cargill, M., Bolk, S., Ireland, J., Sabeti, P. C., Richter, D. J., Lavery, T., Kouyoumjian, R., Farhadian, S. F., Ward, R., & Lander, E. S. (2001). Linkage disequilibrium in the human genome. *Nature, 411*(6834), 199–204. https://doi.org/10.1038/35075590
- Slatkin, M. (2008). Linkage disequilibrium — understanding the evolutionary past and mapping the medical future. *Nature Reviews Genetics, 9*(6), 477–485. https://doi.org/10.1038/nrg2361 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC5124487)］
- Wahlund, S. (1928). Zusammensetzung von Populationen und Korrelationserscheinungen vom Standpunkt der Vererbungslehre aus betrachtet. *Hereditas, 11*(1), 65–106. https://doi.org/10.1111/j.1601-5223.1928.tb02483.x
- Weinberg, W. (1908). Über den Nachweis der Vererbung beim Menschen. *Jahreshefte des Vereins für vaterländische Naturkunde in Württemberg, 64*, 369–382.
- Wigginton, J. E., Cutler, D. J., & Abecasis, G. R. (2005). A note on exact tests of Hardy-Weinberg equilibrium. *American Journal of Human Genetics, 76*(5), 887–893. https://doi.org/10.1086/429864 ［[PMC 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378)］

本周其余文献见 Day 022–027 各讲的参考文献，汇总于 [references.bib](../../references.bib)。

---

**下周预告** 第 5 周 · 遗传漂变与有效群体大小（[Day 029：遗传漂变：Wright–Fisher 与 Moran 模型](../week05/day029-genetic-drift-wright-fisher-moran.md)）
