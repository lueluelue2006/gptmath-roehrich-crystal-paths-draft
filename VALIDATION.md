# Scope and checks of the crystal-path draft

[English manuscript](pdf/roehrich-en.pdf) · [中文证明](pdf/roehrich-zh.pdf) · [Original paper, §3.4](https://arxiv.org/pdf/2611.05183#page=16)

The manuscript proposes proofs for arbitrary symmetrizable Kac–Moody type with the path convention of [Remark 3.9](https://arxiv.org/pdf/2611.05183#page=17). The work is AI-generated and has no external peer review or Lean formalization. This note records a mathematical reading and reproducibility checks on 2026-12-26. No claim of priority is made.

## The domain matters

Keep a common parametrization and a fixed list of dominant straight factors. At a flat first minimum, reflect the descent ending at its **left** endpoint for the modified raising operator and the rise starting at its **right** endpoint for the modified lowering operator. This follows the picture in [Figure 1](https://arxiv.org/pdf/2611.05183#page=13). Requiring strict decrease across the flat itself would leave the raising operator undefined there.

The definition of dominance in [§2.4](https://arxiv.org/pdf/2611.05183#page=11) concerns the image of the whole path. Within concatenations of LS paths this permits more highest paths than Remark 3.9. In type $A_1$, take three fundamental steps with signs $(+,-,+)$. Their partial heights are $0,1,0,1$, so the image is dominant. Ordinary lowering at the last minimum gives $(+,-,-)$. Together with the original path these form the entire two-element highest weight component. Modified lowering at the first minimum gives $(-,-,+)$, outside it. Thus the label required by 3.8(iii) is absent on this broader reading, even though the first rise has height one. Appendix A separates this failure from the support assertions.

## Proof checkpoints

* **Proposition 2.1.** The one-root projection has kernel $Uf_j$. The leading labels in the right-string expansion are distinct at each index. After higher indices have been eliminated, any coefficient at an unselected label would have to belong to $q\mathbb Q[q]$ and be bar invariant, so it is zero. Preservation of the divided-power Laurent form is essential here. Right differentiation of a divided power shifts the exponent by one with a power of $q_j$ as scalar, so projection does not require division by a nonunit Laurent polynomial.
* **Theorem 3.3.** Compatibility from Proposition 2.1 bounds the first tensor weight of every surviving label separately. Strict triangularity in the tensor product then permits only leading terms at the lower bound. In the forced coproduct term, $q_j^{sm}$ cancels the eigenvalue $q_j^{-sm}$. The two opposing lexicographic bounds give equality of the whole string. The [tensor product results of Bao and Wang, Theorem 2.9 and Proposition 2.11](https://arxiv.org/pdf/1403.0039#page=5) and [Kashiwara–Saito, Theorem 3.2.2](https://arxiv.org/pdf/q-alg/9606009#page=7) specify two of the key inputs.
* **Support in §§4.2–4.3.** Rational cuts suffice first. A finite Bruhat interval supplies a constant maximizing direction along a subsequence approaching any real cut. At first departure from a simple-root line, the new slope cannot equal the old one or its simple reflection. This supplies strictness after parabolic projection.
* **The coefficient in §5.** Dilation recovers the crystal labels at an integral cut. The proof reconstructs the target label at the original scale and strips equal right parameters modulo left ideals there. It never needs a claim that dilation preserves the quantum structure constants. The final coefficient comes from ordinary rank-one triangularity.

## Two separate finite tests

Run both scripts with Python 3.10+ and assertions enabled. Both use the standard library only.

~~~sh
python3 -B tex/check-strings.py
python3 -B checks/check_a2.py
~~~

[The original check](tex/check-strings.py) compares a path construction with a one-step crystal embedding. Its [expected output](checks.txt) was reproduced exactly. The 11 cases give 26,625 pairs, 10,055 Cartan pairs and 11,093 adjacent lowering moves. The affine and indefinite runs have depth bounds.

[The additional check](checks/check_a2.py) computes actual Laurent-polynomial entries in type $A_2$ independently of the right-string and cut arguments. It uses every highest weight $a\varpi_1+b\varpi_2$ with $1\le a+b\le 6$ and all ordered decompositions into nonzero dominant straight factors.

1. Work in a fixed tensor product of the two fundamental representations. Apply the standard rank-two divided-power monomials (Lusztig, *Introduction to Quantum Groups*, §14.5) to the highest tensor. Check the dimension, distinct unit pivots and positive $q$-valuation off each pivot.
2. Use the coproduct for $e_i$ and $f_i^{(n)}$. For a chosen set of $n$ lowering sites, summing over orders and dividing by the quantum factorial contributes $q^{-n(n-1)/2}$ times the original prefix weights. Eliminate pure tensor words in decreasing order over the Laurent ring. Check every nonzero coefficient for bar symmetry and positivity.
3. Match the labels to each path model using the ordinary tensor crystal rule. Check the path inequalities on every common linearity interval, the strict Bruhat conditions at departure, and the modified-root coefficient for each allowed positive $n$. The shortest coset length comes from breadth-first search in the weight orbit. In $S_3$, two elements of different lengths are always comparable.

| Check | Count |
| --- | ---: |
| Path models | 1,351 |
| Labels counted across models | 66,324 |
| Nonzero raising entries | 130,458 |
| Nonzero divided-power lowering entries | 331,116 |
| Specified coefficients in 3.8(iii) | 241,646 |
| Of these, powers above one | 138,188 |
| Of these, first minimum strictly above the global minimum | 4,796 |

[Expected output](checks/a2-expected.txt) includes the remaining counters. The same algebraic matrix entry may be tested in several path models. These counts describe finite checks and provide no certification in arbitrary type.
