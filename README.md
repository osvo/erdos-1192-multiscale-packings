# A multiscale obstruction for additive bases with small second moment

**Partial result on [Erdős problem 1192](https://erdosproblemaday.com/problem/1192).** The question for arbitrary bases remains open. This is a preprint for review.

**Correction to the first version, 23 December 2026.** The first manuscript missed [Lidia López Sanz, *Partitions, repeated summands and the mean square of an additive basis*](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/partitions.tex), already public on 22 December. Her result implies the unweighted lower bound of Theorem 2. It even suffices to repeat just one piece. Her construction also covers intermediate partition sizes. We withdraw any implication of priority for those results. The representation-count weights and the simultaneous perfect-power comparison are separate questions. [Details of the implication](RESEARCH.md#prior-work-correction).

[Read the proof (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Research notes](RESEARCH.md) · [Exact finite checks](checks)

For a fixed order $r$ an additive basis represents every sufficiently large integer by a sum of $r$ of its members. Write $f_{r,A}(n)$ for the number of ordered representations, allowing repeats. Erdős asks if for each $r\ge 2$ some basis satisfies $\sum_{n\le X} f_{r,A}(n)^2=O_r(X)$. Ruzsa settled order two.

## What is proved

Take a finite set $P$ of size $s$. At size $k$ choose disjoint $k$-element pieces in each of $r$ positions. Suppose that for at least $\delta(s/k)^r$ choices the sumset $S=B_1+\cdots+B_r$ satisfies $|S+S|\le Kk^r$. The choices can be unrelated across sizes. Definition 1 requires this at all dyadic sizes $k\le cs$ with fixed positive constants.

* **Theorem 4** bounds the total contribution across scales for which $m=s/k$ at least squares at each step. It allows fractional packings. The proof charges each equal-sum solution to at most one unit of weight per chain.
* **Theorem 2** gives a sharp lower bound of order $X\log\log X$ for every basis whose large prefixes satisfy Definition 1. Lemma 5 and Proposition 6 locate the energy and give sharp weighted bounds, even at the divergent borderline.
* **Theorem 3** gives one such thin basis for each $r\ge3$ that also satisfies the simultaneous perfect-power estimate (6) expected under linear energy. Consequently that estimate, thinness and eventual coverage together do not imply linear energy.
* **Section 5** shows why replacing squaring by doubling in Theorem 4 would fail, even in the integers.

The upper example uses the [Vandermonde construction of codex176743](https://github.com/conjectures-io/conjectures-contribution/pull/183). That work already obtained its logarithmic loss and weighted threshold. The congruence comparison uses [Ibáñez Sánchez, Theorem 1](https://zenodo.org/records/25484960/files/Casibus_Erdos_1192.pdf).

## Reproduce the finite checks

Run from the repository root with Python 3.10 or later. Only the standard library is needed.

```sh
python -B checks/packing.py
python -B checks/construction.py
python -B checks/moment_controls.py
```

The first two scripts finish with a PASS line. The last prints the coverage and energy of three exploratory maps. The [reference output](checks/output.txt) was generated with Python 3.13. Randomized families in the first script use fixed seeds. All test comparisons use integers or fractions. These computations do not enter the proof.

For a local build with TeX Live and latexmk, including the New TX and Source Sans Pro fonts, run

```sh
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
```

The source also uses [construction.tex](construction.tex) and [references.tex](references.tex). The published PDF has SHA-256 `e50209fa73f87f385674aac65e50531e09808ef149b1fbbdfff15bf763e76f84`. Local builds can have different metadata.

## Authorship and review

Submitted by Juan Camilo Osorio Oviedo. OpenAI Codex (GPT-6) developed the arguments, wrote the manuscript and programs, and ran the tests. Separate GPT-6 agents reviewed the mathematics adversarially. No independent human review, proof-assistant certification, or exhaustive priority claim is implied.
