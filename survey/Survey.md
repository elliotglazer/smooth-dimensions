# Exotic spheres in dimensions 301–1000

**14 December 2026 · Literature survey for contributors by OpenAI Codex**

**332 is the first dimension above 300 for which this search found no valid public claim.** All dimensions 301–331 follow from published results. A gap in these tables means that the search did not produce a proof or a sufficiently specific announcement. It says nothing about whether the sphere has a unique smooth structure.

| Strongest evidence found | All 700 dimensions | Among the initial 141 | Dimensions without a published argument located here |
|---|---:|---:|---|
| Resolved in the literature | 668 | 109 | |
| Preprint available | 7 | 7 | 366, 432, 504, 888, 912, 936, 944 |
| Announced, no preprint | 6 | 6 | 448, 496, 638, 784, 798, 880 |
| No claim found | 19 | 19 | **332**, 350, 358, 388, 408, 428, **480**, 510, 564, 580, 708, 734, 772, 792, 852, **864**, 908, **960**, 996 |

The three bold multiples of 48 have a historical caveat [below](#historical-caveat). Only the first tier is used as a mathematical premise.

## How to read the data

- [All dimensions](dimensions.csv) gives a preferred witness and lists additional source codes in separate columns. [Initial candidates](initial-141.csv) restricts this to the 141 dimensions in the preliminary sieve.
- [Beyond published coverage](beyond-published.csv) lists only the 32 dimensions in the last three rows above. [Evidence](evidence.csv) gives a row per recorded application, including explicit references, parameters and links. It keeps the Li–Ma–Xu announcements even where an independent published argument works.
- The first tier includes straightforward specializations of published results, such as a stable stem computation combined with the Kervaire–Milnor criterion. It does not imply that a paper explicitly states the dimension as a smooth Poincaré result. A preprint version of an already published paper may be linked as a convenient place to read a theorem.
- Keep LF line endings in the CSVs. Use `python survey.py --check` with Python 3.10 or later in this directory. Omit `--check` to regenerate all five CSVs. The program checks the arithmetic and the saved tables. These checks run offline and verify only the arithmetic and data consistency.

## Why the first gap is 332

[Wang and Xu](https://annals.math.princeton.edu/2017/186-2/p03) settle the odd dimensions here. For even dimensions between 302 and 330, [Behrens, Mahowald and Quigley, Corollary 1.5](https://doi.org/10.2140/gt.2023.27.2763) leaves exactly five cases.

| Dimension | Published witness |
|---:|---|
| 304 | At 5, $\beta_1^8$ has degree $8 \cdot 38$. See [Ravenel, Table A3.5, p. 374](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=394). The 2-primary announcement is independent. |
| 312 | At 2, $\eta \rho_7 \eta_8$ has degree $1+55+256$. Apply [Ravenel, Theorem 5.4.10](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=198) with $(j,k)=(8,7)$. See the image-of-$J$ check below. |
| 318 | At 3, $\beta_1^2\beta_{19}$ has degree $20+298$. See [Carrick and Davies, Theorem A (1.3)](https://arxiv.org/pdf/2410.02564v3#page=4) with $t=2$. |
| 324 | At 3, $\beta_1\beta_{20}$ has degree $10+314$. See [the same theorem, (1.5)](https://arxiv.org/pdf/2410.02564v3#page=4) with $t=2$. |
| 326 | At 5, $\beta_7$ has degree $48 \cdot 7 - 10$. See [Ravenel, Table A3.5, p. 374](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=394). |

At 332 the residues are 140 modulo 192 and 44 modulo 144. The two 3-primary products $\beta_5\beta_{18/7}$ and $\beta_{9/7}\beta_{14}$ have the right degree. In each case, survival of the two factors alone does not imply a nonzero product. No such inference enters the survey.

## Published inputs

**From stable stems to spheres.** Use [Kervaire and Milnor](https://doi.org/10.2307/1970128) as summarized in [BMQ, p. 2767](https://msp.org/gt/2023/27-7/gt-v27-n7-p04-p.pdf#page=7). For $n$ divisible by four a nonzero class modulo the stable image of $J$ suffices. For $n$ congruent to 2 modulo 4 one also needs zero Kervaire invariant. In even dimensions the image of $J$ is zero or of order two, and the invariant takes values in $\mathbb Z/2$. Every nonzero odd-primary stable class used here therefore gives an exotic sphere. We apply this argument only to classes in the sphere spectrum.

**The initial sieve.** BMQ Corollary 1.5 on p. 2768 supplies 53 even residue classes modulo 192. These already include every $8k+2$ residue and cover 193 of the 350 even cases. For primes $p\ge5$ and $s\ge1$, [Miller, Ravenel and Wilson, Theorem 2.12(b)](https://annals.math.princeton.edu/1977/106-3/p02) gives $\beta_s$ in degree $2(p^2-1)s-2p$. There are 16 more cases, namely $48s-10$ for $7\le s\le21$, plus 542 at 17. The first prime beyond the enumeration is 23, where even the first stem is 1010. Thus $350-193-16=141$.

**At 5.** [Ravenel, Theorem 7.6.5](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=307) and [Table A3.5, pp. 374–379](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=394) give the 5-primary stable groups outside the image of $J$. The [published book](https://doi.org/10.1090/chel/347) is the source. Page numbers follow the author's April 2026 revision of the second edition. I read the 58 selected stem rows from the six appendix pages and compared each with the corresponding printed row in Theorem 7.6.5. None was generated by extrapolating from a product pattern. The [page index](Ravenel.csv) gives both locations and the degree check for each witness. Five-primary evidence is the lead citation on 56 rows. Lee and Ravenel independently take the lead for 574 and 620. Of the 56, 54 use the appendix label and two use the chapter label.

- At 440 the discrepancy goes the other way. Use $\beta_1^3\beta_7$ on [p. 375](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=395), of degree $114+326$. The short label on p. 290 has the wrong degree. Both pages also give $\beta_1^4\beta_7\ne0$ at 478, which independently forces $\beta_1^3\beta_7\ne0$.

- In stem 824 use $\beta_1^2\beta_2\beta_{14}$, degree $76+86+662$, from [p. 296](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=316). The middle subscript in the appendix would give degree 776.
- In stem 894 use $\beta_1^{12}\beta_{10/5}$, degree $456+438$, from [p. 298](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=318). There is also a 3-primary witness.

In the 5-primary rows, `a`, `b` and `g` mean alpha, beta and gamma, and `x` carries its stem. The prefix `u` indicates Ravenel’s underlined operation. Its degree shift for index $i$ is $8i-1$. It is not multiplication by an integer. The rows use the asserted table entries directly.

**At 7 and higher primes.** [Lee and Ravenel](https://doi.org/10.1017/S0305004100072248) prove [nonvanishing of the power with exponent $p^2-p-1$](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mypapers/lee.pdf#page=1) for $p\ge7$. Every smaller positive power is nonzero too. This supplies 492 and 984 at 7 and 654 at 11, among other overlaps.

**At 3.** The stem of $\beta_{i/j}$ is $16i-4j-2$, where an omitted denominator means 1. [Belmont and Shimomura, p. 4350 and Theorem 5.1](https://doi.org/10.2140/agt.2023.23.4349) supply the following choices. Use $i=9t+s$ with $t\ge0$.

| $s$ | Allowed $j$ used here | Stem modulo 144 |
|---:|---|---|
| 1, 2, 5 | 1 | 10, 26, 74 |
| 3 | 1, 2 | 42, 38 |
| 6 | 1, 2, 3 | 90, 86, 82 |
| 9 | 1 through 8 | 138, 134, 130, 126, 122, 118, 114, 110 |

[Carrick and Davies, published October 2026](https://doi.org/10.1016/j.aim.2026.111183), give additional products. We use [Theorem A (1.3) and (1.5)](https://arxiv.org/pdf/2410.02564v3#page=4) and [Theorem B (1.8)](https://arxiv.org/pdf/2410.02564v3#page=5). The degrees used here are $10+10k$ and $82+10k$ for $1\le k\le3$, as well as $36,84,108,156,94$, each plus $144t$. In particular $156+144t$ starts at 156. The ambiguity in Theorem A concerns odd stems only. The CSV records the actual factors.

**At 2.** Write $\rho_k$ for a generator in the image of $J$ in degree $8k-1$. Use the choice of $\eta_j$ in [Mahowald, Theorem 1, pp. 23 and 26](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Dupont-Madsen.pdf#page=30). In his 1979 notation the first subscript is $k-1$. For $j=8,9$ and $1<k<2^{j-4}$ the product $\eta\rho_k\eta_j$ is nonzero in degree $2^j+8k$. See also [Ravenel, Theorem 5.4.10](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=198).

The endpoint $k=2^{j-4}$ is included in [Mahowald 1981, Lemma 4.5, p. 392](https://gdz.p.sub.uni-goettingen.de/download/pdf/PPN266833020_0177/LOG_0042.pdf#page=13) and [Theorem 1.6, p. 383](https://gdz.p.sub.uni-goettingen.de/download/pdf/PPN266833020_0177/LOG_0042.pdf#page=4), which uses $\rho_{k+1}$ with a strict bound on its parameter. At 384 take $j=8,k=16$. In Proposition 2.10 the obstruction indices are $K=8$ and $J'=15$, since $32K+8J'+9=385$. A lift would require $J'>2K-1$, whereas equality holds. The argument in Lemma 4.5 uses this obstruction independently of the self-map claimed in Theorem 1.1.

For every such product the quotient by $J$ matters. Here is the check.

1. At 2, write $I$ for the fiber of $S^0_{(2)}\to BP$. The positive stable stems are finite by [Ravenel 1.1.4 and 1.1.8](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=22), while $BP_*$ is torsion-free by [4.1.12(c)](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=128). Hence each of the three factors lifts through $I$.
2. Smashing the three lifts gives a factorization through $I^{\wedge3}$. This is the third stage of the canonical Adams resolution with $E=BP$ by [Bruner, Definition 3.5, p. 104](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/BMMS.pdf#page=112). The product has Adams–Novikov filtration at least three.
3. The target is $8m$ with $m>0$. By [Ravenel 1.1.11 and 1.1.13](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=24), the stable image of $J$ has exactly two elements. Its generator is detected in filtration two by $\alpha_1\bar\alpha_{4m}$, which is nonzero in $E_\infty$ by [5.3.7(b) and (5.3.8)](https://www.sas.rochester.edu/mth/sites/doug-ravenel/mybooks/ravenel.pdf#page=188). Thus the nonzero element of the image is outside filtration three. Mahowald's nonzero product therefore represents a nonzero class modulo $J$.

The source concerns the specific choice of $\eta_j$ in the theorem. No claim about other representatives is needed.

**A December publication.** The [journal article by Davies](https://doi.org/10.1112/blms.70579) appeared online on 10 December 2026, according to [Crossref](https://api.crossref.org/works/10.1112/blms.70579). I checked the products in [Theorem C (1.1) of the accepted author version, arXiv:2511.02324v2](https://arxiv.org/pdf/2511.02324v2#page=3). I could not access the journal text to compare versions. All 30 entries from this theorem already have independent published witnesses in this interval. The change affects the list of additional sources only.

## Public manuscripts and announcements

- [Carrick and Davies, arXiv:2506.20507v3, Theorem A, Corollary B and Table 1](https://arxiv.org/pdf/2506.20507v3#page=3). The corollary treats residues 72, 144 and 168 modulo 192. The theorem gives 48 and 120 as well. Their stated filtrations are at least six, which excludes the image of $J$. [Bobkova and Quigley, arXiv:2410.21181v3](https://arxiv.org/pdf/2410.21181v3#page=3) independently cover 120.
- [Hou, Kong and Xu, arXiv:2611.08406v1, §7.3](https://arxiv.org/pdf/2611.08406v1#page=46). The [construction on p. 53](https://arxiv.org/pdf/2611.08406v1#page=53) handles the last three rows. For $r\ge1$ it gives $\beta_{32r/j}$ in degree $192r-2j-2$ for $j=8,7,2$. For the residue 174 the image of $J$ is zero, and [Hill, Hopkins and Ravenel](https://annals.math.princeton.edu/2016/184-1/p01) exclude Kervaire invariant one throughout our interval. For 176 the beta detector belongs to chromatic filtration at least two, whereas the image-of-$J$ detector $\alpha_1\bar\alpha_{4m}$ in degree $8m$ survives in chromatic filtration one by Ravenel 5.3.6(b) and 5.3.7(b). These are distinct classes in Adams–Novikov filtration two. The paper also gives [Proposition 8.3](https://arxiv.org/pdf/2611.08406v1#page=56) at 3.
- The **first nine** rows of that table are attributed to Guchuan Li, Sihao Ma and Zhouli Xu, *Periodic families and exotic spheres in even dimensions*, [listed as in preparation](https://arxiv.org/pdf/2611.08406v1#page=61). They give residues $16,30,38,62,64,78,86,88,112$ modulo 192. The entries are recorded as announcements. [Ma’s AMS abstract of 7 November 2026](https://meetings.ams.org/math/fall2026w/meetingapp.cgi/Paper/69844) also reports an aggregate percentage. It does not specify further residues.
- [Basu and Biswas, arXiv:2610.10070v1, Theorem B](https://arxiv.org/pdf/2610.10070v1#page=3) give overlapping families of exotic spheres. The coverage of complex projective spaces by itself is insufficient evidence for the sphere of the same real dimension.

## Historical caveat

[Mahowald 1981, Theorem 1.5](https://doi.org/10.1007/BF01162070) would suggest classes in every positive multiple of 48. Its constructions use period-eight self-maps on $M(1,4)$ or $A_1$. There is a problem with those inputs. See [Behrens, Hill, Hopkins and Mahowald, p. 46](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/BHHM.pdf#page=2) and [Bhattacharya, Egger and Mahowald](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/BEM.pdf#page=1) for the actual period of 32. I have not counted the old argument as a proof. In particular the entries for 480, 864 and 960 mean that I found no **valid** public claim, with this historical assertion flagged explicitly. At 960 the degree permits a period-32 replacement, but the required nonvanishing after projection must still be justified.

## Search log

I searched the published tables and families above, the references within them, journal pages, arXiv versions, author-hosted manuscripts, public talks and the [Atlas of Spheres](https://spheres.konradvoelkel.com/open/) as a discovery aid. I looked for later work under the authors’ names and titles, exotic spheres in even dimensions, 192- and 144-periodic families, divided beta elements, nonzero products, the nilpotence order of $\beta_1$, corrections to the 5-primary calculations, and the 332-stem. I enumerated every applicable dimension for the displayed rules, checked 5-primary entries by page, and distinguished sphere stems from projective-space indices. This is a family-based search, not a separate exhaustive literature search for each of 700 integers.

I did not assume that every shift of a periodic class is nonzero. In [Behrens, Hill, Hopkins and Mahowald](https://doi.org/10.1112/jlms.12301), compare the [paragraph before Lemma 3.3](https://arxiv.org/pdf/1708.06854v4#page=11) with the [discussion of Tables 1 and 2](https://arxiv.org/pdf/1708.06854v4#page=43). Their definition permits vanishing projected iterates. I also did not count unpublished computations, plausible products, or a blanket percentage as specific results. The search may miss a consequence of an older paper, a talk without an indexed abstract, or work outside the families checked. The supplied files are a research aid and have not undergone Protocol B review.
