# 实多二次域与整数平方和

**Sums of squares in real multiquadratic fields and integral Gram matrices**

一个已经能写成整元平方和的元素，至少需要多少个平方？把表示放到更大的整数环中，最短长度会不会下降？这里从数域、整数二次型和随机矩阵三个角度研究这两个问题。

This collection brings together five paper projects, their working proofs, internal reviews and reproducible finite calculations. The English manuscripts are intermediate drafts. The five topics below describe the planned papers. Several drafts contribute to one paper.

## 五个论文方向 · Five paper projects

| 方向 | 核心问题 | 从这里开始 |
| --- | --- | --- |
| [01　无限域无界性与统一下界](directions/01-unboundedness/README.md) | 任意无限实多二次域中，固定倍数上的长度是否仍无界？ | [无界性 PDF](papers/mq-involution/mq-involution.pdf) · [统一下界 PDF](papers/mq-scaled-unbounded/mq-scaled-unbounded.pdf) |
| [02　近二次 Gram 下界与唯一表示](directions/02-gram-lower-bounds/README.md) | 整系数线性型平方和能有多长？换到更大的全实整数环后是否唯一？ | [长度下界 PDF](papers/mq-degree-growth/mq-degree-growth.pdf) · [唯一性 PDF](papers/mq-exact-length/mq-exact-length.pdf) |
| [03　整数 Gram 上界与稀疏压缩](directions/03-random-compression/README.md) | 任意可表示的整数 Gram 矩阵最多需要多少行？稀疏性或随机赋号能再省多少？ | [一般上界 PDF](papers/mq-gram-compression/mq-gram-compression.pdf) · [中文证明](research/open-directions/gram-adaptive-upper.md) · [随机上界](research/open-directions/gram-sign-upper.md) |
| [04　专化、次数极值与选域](directions/04-specialization/README.md) | 多少个域能达到同次数上界？给定无限域后还能选到哪些有限层？ | [专化 PDF](papers/mq-affine-shifts/mq-affine-shifts.pdf) · [选域 PDF](papers/mq-signed-descent/mq-signed-descent.pdf) |
| [05　恢复密度与所有无限子域](directions/05-hereditary-towers/README.md) | 恢复失败有多常见？能否构造一座塔，使其每个无限子域都有长表示？ | [密度 PDF](papers/mq-density-blocks/mq-density-blocks.pdf) · [所有无限子域 PDF](papers/mq-hereditary/mq-hereditary.pdf) |

每个方向均有英文摘要、中文导读和逐文件清单。第三篇现有一般单对数上界、[多项式高度归约补稿](papers/mq-gram-graded/mq-gram-graded.pdf)及[近二次高度的新归约](research/open-directions/gram-digit-reduction.md)（[English](research/open-directions/gram-digits-en.md)）。[固定中心与精确半径](research/open-directions/gram-fixed-template.md)（[English](research/open-directions/gram-fixed-template-en.md)）进一步缩小了要研究的矩阵范围。一般二次长度上界仍待证明。各方向共用原证明、审读与计算目录，以保留交叉引用。

## 如何读这些材料

- $\ell_K(S)$ 表示在 $\mathcal O_K$ 中写出 $S$ 所需的最少平方项数。$P(\mathcal O_K)$ 是这些长度的上确界。
- $g_{\mathbb Z}(m)$ 对应可表示的正定 $m$ 元整数二次型，计算所需整系数线性型平方的最少项数，再取上确界。
- 唯一性允许交换顺序、逐项变号和增删零项。比较表示时务必核对允许取根的整数环。
- 01 研究所有给定域。04 区分固定次数最大值与给定域中的可选子域。05 先造一座塔，再任取它的无限子域。02 的矩阵结果为 04、05 的部分加强结论提供输入。

**研究状态**　这些材料为 AI 辅助研究稿。内部审读记录、有限计算和 Git 版本均不构成独立同行评审、完整形式化证明或全球优先权认定。若发现问题，欢迎在 [Issues](https://github.com/junliang123/multiquadratic-sums-of-squares/issues) 中注明提交号、文件及定理位置。

## 核验 · Reproduction

在仓库根目录用 Python 3.10 或以上版本运行。核验工具仅依赖标准库，默认检查文件清单、SHA-256、脚本与记录的绑定及本地链接。第二条命令在临时副本中重新生成所有计算结果并比较字节。

```sh
python tools/verify.py
python tools/verify.py --rerun
```

On Windows, `py -3` can replace `python`. The checks are finite and do not certify proofs. The TeX sources are in [papers](papers). Each manuscript can be compiled from its own directory with `tectonic main.tex`.

## 版本、引用与许可

起始材料来自[原公开版本](https://github.com/junliang123/sums-of-squares-research/tree/946e952842091ae9ac6fd99af665651e9a160697/infinite-multiquadratic)，并补入第一方向的早期平方类研究。原版本的时间线保存在[历史索引](HISTORY.md)，固定到旧标签的引用仍指向对应快照。五个方向的后续更新以本仓库为准。

引用时请标明具体方向、稿件标题、版本或提交号及所用定理。请同时保留文中标明的文献来源与贡献归属。

[许可范围](LICENSE.md) · [代码 MIT](LICENSES/MIT.txt) · [论文、笔记及自有数据 CC BY 4.0](LICENSES/CC-BY-4.0.txt) · [文件清单](catalog.json) · [SHA-256](SHA256SUMS)
