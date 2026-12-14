# Exotic spheres in dimensions 204, 216 and 284

**[Read the paper (PDF)](manuscript.pdf)** · [LaTeX source](manuscript.tex) · [Reproduction](#reproduce-the-calculations) · [Contributions](#contributions)

## Smooth Poincaré through dimension 331

The smooth Poincaré conjecture asks whether every closed smooth $n$-manifold homotopy equivalent to $S^n$ is diffeomorphic to $S^n$.

For **1 ≤ n ≤ 331**, the conjecture holds exactly in dimensions **1, 2, 3, 5, 6, 12, 56 and 61**. It fails in **4, 7–11, 13–55, 57–60 and 62–331**. Each of these 323 dimensions admits an *exotic sphere*, a smooth manifold homeomorphic but not diffeomorphic to the standard sphere.

| Dimension | Smooth Poincaré | Source |
| --- | --- | --- |
| 0 | Holds | A homotopy 0-sphere consists of two points. |
| 1–2 | Holds | Classification of smooth curves and surfaces. |
| 3 | Holds | Perelman’s theorem, [Morgan and Tian, Corollary 0.2(a)](https://arxiv.org/pdf/math/0607607#page=9). |
| 4 | **Fails** | **Lean-formalized** by [OpenAI](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/OAI/Yamabe/ExoticSphere.lean#L39-L41) and independently by [Levent Alpöge using Claude at Anthropic](https://github.com/manolesc/ExoticFourSphere/blob/5845c7a2c1838138f1b73a862cb7225736977f77/ExoticFourSphere.lean#L7-L12). [Andrew Sutherland verified both proofs](https://math.mit.edu/~drew/exotic4sphere/). |
| 5–139 | Holds only in 5, 6, 12, 56 and 61 | Earlier results summarized by [Behrens, Mahowald and Quigley](https://arxiv.org/pdf/2011.08956#page=5). |
| 140–300 | Fails throughout | [Theorem 2 of this paper](manuscript.tex#L88-L91). |
| 301–331 | Fails throughout | Published results, summarized here and not part of the reviewed paper. Odd dimensions: [Wang and Xu](https://annals.math.princeton.edu/2017/186-2/p03). Even dimensions 302, 306, 308, 310, 314, 316, 320, 322, 328 and 330: [Behrens, Mahowald and Quigley, Corollary 1.5](https://doi.org/10.2140/gt.2023.27.2763). 304 and 326: 5-primary classes $\beta_1^8$ and $\beta_7$ in [Ravenel, Table A3.5](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=394). 318 and 324: 3-primary products in [Carrick and Davies, Theorem A (1.3) and (1.5)](https://doi.org/10.1016/j.aim.2026.111183). 312: [Mahowald’s theorem in Ravenel’s notation, 5.4.10](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=198) gives $0\ne\eta\rho_7\eta_8$ at $(j,k)=(8,7)$. Its Adams–Novikov filtration is at least three while the generator of the image of $J$ has [filtration two](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=188), by the [same argument as for 176 and 280](manuscript.tex#L1515-L1549). |

## Three constructions in this paper

Each argument constructs a stable homotopy class and applies the [Kervaire–Milnor criterion](manuscript.tex#L124) to show that the group of homotopy spheres $\Theta_n$ is nonzero at the indicated prime.

| Dimension | Prime | Argument |
| ---: | ---: | --- |
| [204](manuscript.tex#L189) | 2 | Retaining the bottom cell in a quadratic construction gives a class in Adams filtration eight. |
| [216](manuscript.tex#L1059) | 3 | Two classes in stems 106 and 110 multiply to a nonzero class in stem 216. |
| [284](manuscript.tex#L1300) | 3 | Constraints on the Adams–Novikov differential $d_5$ show that multiplying a class in stem 281 by $\alpha_1$ gives a nonzero class in stem 284. |

[Section 9](manuscript.tex#L1809) combines these constructions with additional calculations and published results to cover all 161 dimensions from 140 through 300.

## Reproduce the calculations

Use x86-64 Linux with Python 3.12, GCC 13 with OpenMP, ReportLab, TeX Live, Latin Modern and Poppler. The [Dockerfile](audit/Dockerfile) lists the Ubuntu 24.04 packages. Leave assertions enabled and allow several GiB of temporary space. Once the dependencies are installed, the following commands run offline from the repository root.

```sh
out=$(mktemp -d)
python3 -B build.py manuscript.tex "$out/manuscript.pdf"
python3 -B audit/compare.py manuscript.pdf "$out/manuscript.pdf"
CHECK_THREADS=2 python3 -B check/run.py
```

The first two commands rebuild the paper and compare the normalized text of each PDF page. The last checks the dimension count, reproduces the calculations at 2 and 3, and verifies the results against the supplied transcripts, hashes and certificates. A successful run ends with `Both calculations reproduced` and the elapsed time.

For a container run, [the check script](audit/check.sh) expects this tree mounted read-only at both `/candidate` and `/trusted`, with an empty writable directory at `/work`. Run it with `bash /trusted/audit/check.sh` from `/work`.

## Authorship and review of this paper

OpenAI Codex wrote the manuscript and the computation code. The manuscript and computation files here are identical to those reviewed in the original project under [Protocol B](https://github.com/elliotglazer/protocols/blob/9d4be56ed4955ad66a82db6ed1acdbaf4f4144cb/Protocol_B.md). OpenAI’s `gpt-6.3-astra` (same family) and Anthropic’s `claude-fable-5-2` (outside family) both accepted all 18 proof units and the argument as a whole. This informal AI review does not constitute human peer review or formal verification.

## Contributions

The main goal of this repository is to push the frontier: to settle the smooth Poincaré conjecture in dimensions where it is still open. **332 is the first open dimension we found in [our survey](survey/Survey.md).** Above 331, our survey of the literature through dimension 1000 (as of 14 December 2026) found no valid proof and no specific unchallenged claim in these 19 dimensions: **332, 350, 358, 388, 408, 428, 480, 510, 564, 580, 708, 734, 772, 792, 852, 864, 908, 960 and 996**. A further 13 have only a preprint (366, 432, 504, 888, 912, 936, 944) or an announcement (448, 496, 638, 784, 798, 880), and a complete written proof of any of those is also welcome, with credit to the earlier work. For 480, 864 and 960, a 1981 theorem of Mahowald ([Theorem 1.5](https://doi.org/10.1007/BF01162070)) would suggest classes in every positive multiple of 48, but its construction relies on self-maps whose stated period was later corrected, so we have not counted it as a proof. If we have missed a result, please tell us. The [survey](survey/Survey.md) and its [data](survey/dimensions.csv) are a literature summary for contributors; they were not part of the paper's review.

We also welcome improvements, corrections and independent checks by issue or pull request. We read submissions by hand for now. Automated review by two model families is in development and is inactive here. We can’t promise a review date or a paid review.

For a correction, point to the exact passage or calculation and explain what fails. For a new result, state the claim precisely and give a complete proof. Include the code, inputs and instructions needed to replay any computations. Cite the published results you rely on with theorem or page numbers, and identify earlier announcements and preprints about the same case. We credit those results and claim no priority over them. Please say whether and how you used AI.

## Licence

The paper ([manuscript.tex](manuscript.tex), [manuscript.pdf](manuscript.pdf)), this README and [survey/Survey.md](survey/Survey.md) are licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0). The code and computational data ([build.py](build.py), [audit/](audit), [check/](check), and the tables and program in [survey/](survey)) are licensed under the [MIT License](LICENSE). Contributions are accepted under the same terms.
