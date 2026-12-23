# A multiscale obstruction for additive bases with small second moment

**Partial results on [Erdős problem 1192](https://erdosproblemaday.com/problem/1192).** The question for arbitrary bases remains open.

[Revised paper, 11 pages](paper.pdf) · [Supplement, 5 pages](stability.pdf) · [Research notes](RESEARCH.md) · [Exact finite checks](checks)

**Correction to the first version, 23 December 2026.** The first manuscript missed [Lidia López Sanz, *Partitions, repeated summands and the mean square of an additive basis*](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/partitions.tex), in a [commit dated 22 December](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/commit/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c). Her prediction theorem implies the unweighted lower bound of Theorem 2, even with just one piece repeated. She also treated intermediate partition sizes. We withdraw any implication of priority for those results. [Details of the implication](RESEARCH.md#prior-work-correction).

For a fixed order $r$ an additive basis represents every sufficiently large integer by a sum of $r$ of its members. Write $f_{r,A}(n)$ for the number of ordered representations, allowing repeats. Erdős asks if for each $r\ge 2$ some basis satisfies $\sum_{n\le X} f_{r,A}(n)^2=O_r(X)$. Ruzsa settled order two.

## Which representation weights suffice?

Take a finite set $P$ of size $s$. At size $k$ choose disjoint $k$-element pieces in each of $r$ positions. Suppose that for at least $\delta(s/k)^r$ choices the sumset $S=B_1+\cdots+B_r$ satisfies $|S+S|\le Kk^r$. The families can be unrelated across sizes. Definition 1 requires this at all dyadic sizes $k\le cs$ in every sufficiently large prefix, with fixed positive constants.

Let $L\ge1$ be nondecreasing with $L(t)=O(t^{1/(r+1)})$ for $t\ge1$ and $t^2/L(t)$ nondecreasing on the nonnegative integers. **Theorem 2** of the [main paper](paper.pdf) gives the following criterion.

There is a basis in this class with $\sum_{n\le X}f_{r,A}(n)^2/L(f_{r,A}(n))=O(X)$ if and only if

$$
\sum_{j\ge1}\frac{1}{L(\exp(\exp j))}<\infty.
$$

When the series diverges, its partial sum through $\log\log X$ gives the sharp order of the loss. One basis achieves all the upper bounds simultaneously. For example, dividing by $\log\log(T+t)\log\log\log(T+t)$ with $T=\exp(\exp(e))$ still leaves a loss of order $\log\log\log\log X$.

* **Lemma 5 and Proposition 6** use a moment of order $2-1/(r+1)$ to locate the energy in disjoint frequency ranges. They also cover predictions with partial success, joint groupings, signs and fractional weights. The prediction framework is due to López Sanz. The penalty above is applied to each output count.
* **Theorem 3** imposes on the same thin basis the simultaneous perfect-power estimate (6) expected under linear energy for every $r\ge3$. Consequently this estimate together with thinness and eventual coverage does not imply linear energy.
* **Theorem 4** gives an alternative packing proof by sharing the weight of individual solutions across levels. **Section 5** explains why geometric spacing alone fails, even in the integers.

The upper example uses the [Vandermonde construction of codex176743](https://github.com/conjectures-io/conjectures-contribution/pull/183). That work already obtained its logarithmic loss and the threshold for a family of logarithmic weights. The congruence comparison uses [Ibáñez Sánchez, Theorem 1](https://zenodo.org/records/25484960/files/Casibus_Erdos_1192.pdf).

## A separate finite obstruction in order three

For $C=\{(t,t^2,t^3):t\in\mathbb F_q\}$ in characteristic greater than three, let $E$ be **any** set of $q$ points in $\mathbb F_q^3$. The [supplement](stability.pdf) proves that $C-C+E$ covers a fraction tending to one exactly when one vertical line contains $q-o(q)$ of the centers in $E$. A vertical line has its first two coordinates fixed.

If the third additive energy of $E$ is $O(q^3)$ and $|E|/q\to\lambda<\infty$, then

$$
1-\frac{|C-C+E|}{q^3}\ \ge\ 1-\lambda+\frac{\lambda^2}{2+4\lambda}-o(1).
$$

Thus at $\lambda=1$ at least $1/6-o(1)$ of the space is missed. Near-coverage requires $\lambda\ge(1+\sqrt7)/3$. This concerns one mixed sum. It leaves open unions of different sums and sets with larger fixed density constants.

## Reproduce the finite checks

Run from the repository root with Python 3.10 or later. Only the standard library is needed.

```sh
python -B checks/packing.py
python -B checks/construction.py
python -B checks/moment_controls.py
python -B checks/predictions.py
python -B checks/stability.py
```

Compare with the [first three outputs](checks/output.txt), the [prediction checks](checks/predictions-output.txt) and the [finite geometry checks](checks/stability-output.txt), produced using Python 3.13. The exploratory maps print coverage and energy. The four other programs finish with a PASS line. The randomized tests have fixed seeds. Comparisons use integers and fractions, including rational enclosures for fractional powers. The proofs are independent of the computations.

For a local build with TeX Live and latexmk, including the New TX and Source Sans Pro fonts, run

```sh
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build stability.tex
```

The [main source](paper.tex) includes [predictions.tex](predictions.tex), [construction.tex](construction.tex) and [references.tex](references.tex). The [supplement source](stability.tex) is standalone. Local PDF metadata can vary. The SHA-256 values of the published files are recorded in [SHA256SUMS](SHA256SUMS).

## Authorship and review

Juan Camilo Osorio Oviedo is the submitter of the first version. This revision and supplement are posted here for review. OpenAI Codex (GPT-6) developed the arguments, wrote the manuscripts and programs, and ran the tests. Separate GPT-6 agents reviewed the mathematics adversarially. No independent human review, proof-assistant certification, or exhaustive priority claim is implied.
