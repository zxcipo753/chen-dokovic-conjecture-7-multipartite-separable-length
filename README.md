# The critical length of multipartite complex separable states

Qian Peng and Peiwei Wu  
Corresponding author — Qian Peng ([qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au))  
v1.1.2 · First released December 30, 2026 · [Repository](https://github.com/zxcipo753/chen-dokovic-conjecture-7-multipartite-separable-length) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25790024)

## Result

For a complex system of $k\ge 2$ parties with local dimensions $d_i\ge 2$, set

$$
D=\prod_i d_i,\qquad s=1+2\sum_i(d_i-1),\qquad
r=\left\lceil\frac{D^2}{s}\right\rceil .
$$

Let $\mathcal S_m$ consist of the mixtures of at most $m$ pure product states. For every positive integer $m$, this set has interior in the real affine space of trace-one Hermitian matrices exactly when $m\ge r$. This resolves [Chen and Đoković, Conjecture 3.4](https://doi.org/10.1098/rspa.2016.0350) ([Conjecture 7 in the preprint](https://arxiv.org/abs/1602.05278)). The maximum length and the interior status of the maximally mixed state are separate questions.

Theorem 1 also determines the real dimension of $\mathcal S_m$. It is $\min(ms,D^2)-1$ except for two parties of dimensions $2,L$ at $m=2L-1$, where it is $4L^2-3$. Equivalently, the projective secants of the corresponding doubled Segre products have the expected dimensions with this single family of defects.

With **signed** real coefficients the least typical Hermitian rank is $r$. In dimensions $2,L$ the largest typical rank lies between $3L-1$ and $3L$ and equals $3L-1$ for odd $L$ (with the exact even-$L$ endpoint $3L$ and a sharp operator-norm ball established in Section 9 remarks). Typical ranks refer to sets of positive measure in the whole Hermitian space.

## Manuscript and versions

[main.tex](main.tex) includes its bibliography. Use a multipass build such as `tectonic --chatter minimal main.tex` to resolve cross-references and apply black link text throughout. The [first edition](https://doi.org/10.5281/zenodo.25790025) established the interior threshold. This revision adds two remarks in Section 9 and retains the formalization of all sixteen numbered results, leaving all numbered statements unchanged.

| Sections | Argument |
| --- | --- |
| 1–2 | Identify the real dimension with the generic tangent rank minus one and develop the first variation. |
| 3 | Count the forms that obstruct simultaneous filling of several rows. |
| 4–5 | Establish the smaller interpolation bounds and fill when at least two parties have dimension greater than two. |
| 6 | Treat the remaining systems, including the square of binary factors. |
| 7 | Count relations at the lower order, use a matrix pencil for even $L$ in $(3,L)$, and compute the defect in $(2,L)$. |
| 8 | Give the finite certificates and conclude the proof of Theorem 1. |
| 9 | Deduce the interval of exact lengths, bound typical Hermitian ranks, and establish the exact even-$L$ endpoint and sharp operator-norm ball remarks. |

## Formalization

The companion Lean 4 archive for this release is deposited at the [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25790024). Its `Separable/SCOPE.md` maps all numbered results to their Lean 4 statements (excluding the two subsequent remarks in Section 9, which are proved in the manuscript). The proofs cover arbitrary physical dimensions. Of the 43 finite tangent ranks used in the argument, 36 have geometric proofs and seven use binary-field certificates lifted to characteristic zero.

## Reproduction

The Python checks below use separate modular witnesses. The Lean proofs are independent of the script. Run Python without `-O` or `-OO` because the verifier requires assertions.

Run the following from the directory containing [verify.py](verify.py) with Python 3.9 or later and assertions enabled. Only the standard library is required.

~~~sh
OMP_NUM_THREADS=1 python3 -B -W error verify.py
~~~

A successful run exits with status 0 and ends with

~~~text
Passed 14 filling ranks, 4 controls, 13 independence ranks and 16 independence lifts.
~~~

The integer tests check the bounded ranges and their exception lists. The unbounded ranges are proved in the article. Fixed seeds specify integer witnesses. A nonzero minor modulo a prime is nonzero over the rationals.

| Role in the proof | Physical dimensions |
| --- | --- |
| 14 direct filling ranks modulo 1009 and 127 | $(3,L)$ for $L=4,6,7,8,9,10$, $(4,5)$, $(4,6)$, $(2,2,L)$ for $L=2,5,6,7$, $(2,2,2,2)$, $(2,2,2,3)$ |
| 13 direct independence ranks modulo 127 | $(3,L)$ for $4\le L\le10$, $(4,5)$, $(4,6)$, $(2,3,3)$, $(2,3,4)$, $(2,2,2)$, $(2,2,4)$ |
| 16 first variations proving independence modulo 127 | $(4,14)$, $(5,7)$, $(5,13)$, $(7,7)$, $(7,8)$, $(7,10)$, $(8,8)$, $(2,2,L)$ for $8\le L\le16$ |

For the sixteen first variations the program checks maximal rank of each initial row block and injectivity of the induced map from the kernel to the cokernel. Section 8 explains the transfer to characteristic zero. Four further first variations at the filling order, for $(5,5)$, $(5,7)$, $(5,9)$ and $(2,2,17)$, serve as controls. The two checks at $(5,7)$ concern different orders.

## Integrity and citation

[SHA256SUMS.txt](SHA256SUMS.txt) lists the five public release files (`CITATION.cff`, `README.md`, `main.pdf`, `main.tex`, and `verify.py`), excluding itself and dotfiles. From the repository directory run

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

Keep the files and manifest from the same checkout. [CITATION.cff](CITATION.cff) provides the preferred article citation and software metadata. The article and verifier are distributed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework, the proof strategy, and the Lean 4 formalization scope, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript drafting.
