# Offspring comparisons for the speed of biased random walk on Galton–Watson trees

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

We answer the offspring comparison question of Ben Arous, Fribergh and Sidoravicius for all biases on leafless Galton–Watson trees and find the sharp threshold for probability generating function order.

The comparison in stochastic order above parent weight one follows quickly from the geometric bounds of [ChatGPT, directed by Igor Kortchemski](https://hexagonmath.org/pdf/2611.00820v1). We determine the precise threshold for generating functions, including strict reversals with identical integer moments, and give the exact speed supremum at a fixed fractional escape statistic. The derivative result at infinite mean uses the finite-mean monotonicity theorem. The offspring comparisons and the marked-tree application are analytic.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run [algebra.py](algebra.py) with Python, SymPy and NumPy for the rational function identities, renewal checks and numerical comparisons of the first variation with the geometric marked model. See the [recorded output](algebra.txt).

## Problem and version links

[Ben Arous, Fribergh and Sidoravicius, p. 3](https://arxiv.org/pdf/1111.5865#page=3) · [Paper page](https://ghoulrabbit.github.io/galton-watson-speed-offspring-comparisons/) · [Version 1.0](https://github.com/GhoulRabbit/galton-watson-speed-offspring-comparisons/tree/v1.0) · [Citation](CITATION.cff)

Does stochastic domination of the offspring law increase the speed of biased random walk? Does comparison of probability generating functions suffice? Stochastic order gives strict inequality until both speeds vanish. For minimum offspring at least d, probability generating function order gives a uniform comparison precisely for parent weight λ ≤ d²/(2d−1). Beyond this, strict reversals occur even with all positive integer moments equal. The bias derivative is strictly negative also at infinite mean.

无叶随机树上，子代数的随机支配让游走速度严格增加，直至两者都为零。若仅比较概率生成函数，最小子代数至少为 d 时，统一保证速度排序的父边权重恰为 λ≤d²/(2d−1)。超过门槛，即使全部正整数阶矩相同也会反向。无限均值下还证明速度对父边权重的导数严格为负。

Zirun Nie. Offspring comparisons for the speed of biased random walk on Galton–Watson trees. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/galton-watson-speed-offspring-comparisons/tree/v1.0
