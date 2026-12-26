# 右晶体串与路径切分 / Right crystal strings and path cuts

**研究草稿 · 2026-12-26**　这份 ChatGPT 生成的证明稿尚未经 Lean 形式化或外部同行评议。按原文 Remark 3.9，将占优直线路径按固定顺序拼接，两条猜想均有一般性证明稿。若只要求路径的像落在占优室内，3.8(iii) 有 $\mathfrak{sl}_2$ 反例。详见[核验说明](VALIDATION.md)和附录 A。

**Research draft.** These AI-generated proofs use the straight dominant factors of [Remark 3.9](https://arxiv.org/pdf/2611.05183#page=17). With image dominance alone, 3.8(iii) fails already in type $A_1$. The proofs await peer review and have no Lean formalization. [Proof checkpoints and exact experiments](VALIDATION.md)

这份札记讨论 Felix Röhrich 的 [Base change between canonical basis and path basis](https://arxiv.org/abs/2611.05183v1) 的 Conjectures 3.8 和 3.14。中英文稿的命题和公式编号一致。

- 中文全文在 [pdf/roehrich-zh.pdf](pdf/roehrich-zh.pdf)。
- The English text is in [pdf/roehrich-en.pdf](pdf/roehrich-en.pdf).
- 第 1 节陈述结论，说明原文图 1 中平台端点的读法。附录 A 区分 Remark 3.9 与只要求路径的像落在占优室内这两种假设。
- Section 1 states the results and specifies endpoints for the plateaus in Figure 1 of the original paper. Appendix A separates the convention of Remark 3.9 from dominance of the image alone.

## 复核顺序 / Reading guide

| 目标 / Result | 位置 / Location |
| --- | --- |
| 右串次数过滤 / Filtration by remaining degree | Proposition 2.1, Corollary 2.2 |
| 切点处的参数等式 / String parameters at a cut | Lemmas 3.1–3.2, Theorem 3.3 |
| 路径重建 / Path reconstruction | (2), Proposition 4.1, Lemma 4.2 |
| Conjectures 3.8(i),(ii) and 3.14 | §4.3, especially (26) |
| Conjecture 3.8(iii) | Lemmas 5.1–5.2, §5.2 |
| 非整权切点的算例 / Nonintegral cut in type A₂ | §6, (31)–(32) |
| 更宽解释下的结论 / Broader interpretation | Appendix A |

## 编译 / Building the notes

在完整安装的 TeX Live 中进入 tex 目录，分别运行两遍 XeLaTeX。中文稿需要 xeCJK 及 Noto CJK 或 Fandol 字体。插图已经提供。

With a full TeX Live installation, run XeLaTeX twice per language. The Chinese version needs xeCJK and either Noto CJK or Fandol fonts. The vector figure is included.

~~~sh
cd tex
xelatex -halt-on-error roehrich-zh.tex
xelatex -halt-on-error roehrich-zh.tex
xelatex -halt-on-error roehrich-en.tex
xelatex -halt-on-error roehrich-en.tex
~~~

如需重绘插图，安装 ReportLab 后在 tex 目录运行 python3 draw-cut.py。
To regenerate the figure, install ReportLab and run python3 draw-cut.py inside tex.

## 有限精确检验 / Finite exact checks

在解压后的根目录运行以下命令。Python 3.10 或更新版本即可，无需附加软件包。
Run the following command at the root of the extracted archive with Python 3.10 or later. No third-party packages are needed.

~~~sh
python3 tex/check-strings.py
~~~

脚本用 LS 路径直接构造张量积的 Cartan 分支，另用单步 Kashiwara 嵌入计算右串。对每一对标签取右因子的初方向作为 w，检查引理 3.2、定理 3.3 和引理 5.1 的相邻下降情形。有限型的六组例子枚举了相应张量积的所有标签。其余五组枚举总深度上限之内的全部标签。预期输出见 [checks.txt](checks.txt)。这些检验不参与一般性证明。

The script constructs the Cartan component from LS paths and the tensor rule. It computes right strings separately by the one-step Kashiwara embedding. For w equal to the initial direction of the right factor, it tests Lemma 3.2, Theorem 3.3 and the adjacent lowering case of Lemma 5.1. The six finite-type examples cover all labels in their chosen tensor products. The other five cover every pair up to the stated total depth. See [checks.txt](checks.txt) for the expected output. The general proofs are independent of these checks.

## 新增的矩阵元检验 / Additional matrix-entry checks

[独立程序](checks/check_a2.py)在 A₂ 型中直接计算 Laurent 多项式。它遍历最高权系数之和从 1 到 6 的所有有序非零占优分解，在 1,351 种路径模型中核对了 241,646 个指定系数，包含 4,796 个首个谷底高于全局谷底的情形。结果均符合 3.8(iii)。脚本也检验两条猜想的支撑和 Bruhat 不等式。

The additional script computes the matrix entries from the coproduct on fundamental representations. It checks the support and specified coefficients in 1,351 type A₂ path models without using the proposed right-string identities. See the [method](VALIDATION.md) and [expected counts](checks/a2-expected.txt).

~~~sh
python3 -B checks/check_a2.py
~~~
