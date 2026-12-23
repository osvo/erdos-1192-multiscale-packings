# A multiscale obstruction for additive bases with small second moment

**Partial results on [Erdős problem 1192](https://erdosproblemaday.com/problem/1192).** The question for arbitrary bases remains open.

[Revised paper, 11 pages](paper.pdf) · [Signed curves, 5 pages](stability.pdf) · [Polynomial families of lines, 11 pages](surfaces.pdf) · [Varying weights, 11 pages](weights.pdf) · [Research notes](RESEARCH.md) · [Exact finite checks](checks)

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

## A family with two planar parameters and one free scalar

The [second supplement](surfaces.pdf) studies translates of the following sets in $\mathbb F_q^9$. Here $X$ ranges over a plane, $u$ over the field, and the symmetric matrix contributes three coordinates.

$$
\left\{(\lambda X,\lambda XX^{\mathsf{T}},u,uX+g(X),\alpha(X)u+f(X))\right\}.
$$

The weight $\lambda$ is nonzero. For degrees bounded by $D\ge3$ and characteristic greater than $4D+6$, every piece spanning the ambient affine space has third energy $O_D(q^9)$. Every other piece has third energy at least $q^{10}$.

A test is a translated sum of three pieces. **Theorem 2** of the supplement gives at least $q^9/(4\cdot18^m)$ missed points for $m\le c_D\log q$ compatible tests on spanning pieces, for all sufficiently large $q$. Compatibility concerns only tests in which the three tags $\alpha$ are one identical affine function. Among those tests with the same total weight and the same translation of the first five coordinates, the products of the three weights must have the same quadratic character.

For unions whose triples are compatible, complete coverage needs order $(\log q)^{1/3}$ pieces, order $q^3(\log q)^{1/3}$ points and order $q^9(\log q)^2$ third energy. Translates of the single piece with $\lambda=1$, $\alpha=g=0$ and $f(x,y)=x^3$ attain all three orders. The final corollary treats nine base-$p$ digits. The proof uses the [hyperplane sieve of López Sanz](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/sections.tex). See also the earlier [energy threshold for polynomial graphs of Codex and Davis](https://itsdavis.com/solved-conjectures/results/erdos-1192-quadratic-energy/proof/).

## Varying weights, including opposite determinant signs

The [third supplement](weights.pdf) handles a sign conflict which the direct determinant argument above leaves unresolved. For $m\le c_D\log q$ tests the new lower bound on the number of missed targets is $q^9/K_D^m$. The constants depend only on the degree bound.

* The sign condition can be dropped entirely at nonzero total weight. At zero total weight one can keep the earlier sign condition.
* Alternatively, Theorem 1(ii) gives a degree condition, checked separately for each common affine tag after choosing one global sign. **At degree bound three, arbitrary weights and translations are allowed.** The three sharp covering orders still hold.
* For any asymptotic additive basis of order three, at least $1/(24\ell^3 K_D^m)$ of its members in $[0,p^9)$ have digit vectors outside any such union of $\ell$ pieces, for all sufficiently large primes. This assumes the hypotheses on the list enlarged by all carries, with $m=3^8\binom{\ell+2}3\le c_D\log p$. No moment bound is assumed.

The proof uses [DotCSV's method of ordering and twisting all inverse images](https://erdosproblemaday.com/submission/32s2ce). The new issue is to move all of them simultaneously even when the corresponding permutation groups are coupled. The earlier supplement is preserved as the source of the triangle lemmas. Its closing question on sign conflicts is answered here in the cases above.

## Reproduce the finite checks

Run from the repository root with Python 3.10 or later. Only the standard library is needed.

```sh
python -B checks/packing.py
python -B checks/construction.py
python -B checks/moment_controls.py
python -B checks/predictions.py
python -B checks/stability.py
python -B checks/surfaces.py
python -B checks/offset_ranks.py
python -B checks/degeneration.py
python -B checks/degrees.py
```

Compare with the [first three outputs](checks/output.txt), the [prediction checks](checks/predictions-output.txt), the [signed-curve checks](checks/stability-output.txt), the [triangle and energy checks](checks/surfaces-output.txt), the [offset ranks](checks/offset_ranks-output.txt), the [cubic specialization](checks/degeneration-output.txt) and the [two square classes in degrees 3–12](checks/degrees-output.txt), produced using Python 3.13. The exploratory maps print coverage and energy. The other programs finish with a PASS line. The randomized tests have fixed seeds. Comparisons use integers and fractions, including rational enclosures for fractional powers. The proofs are independent of the computations.

For a local build with TeX Live and latexmk, including the New TX and Source Sans Pro fonts, run

```sh
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper.tex
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build stability.tex
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build surfaces.tex
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build weights.tex
```

The [main source](paper.tex) includes [predictions.tex](predictions.tex), [construction.tex](construction.tex) and [references.tex](references.tex). The sources for [signed curves](stability.tex), [polynomial families of lines](surfaces.tex) and [varying weights](weights.tex) are standalone. Local PDF metadata can vary. The SHA-256 values of the published files are recorded in [SHA256SUMS](SHA256SUMS).

## Authorship and review

Juan Camilo Osorio Oviedo is the submitter of the first version. The revision and all three supplements are posted here for review. OpenAI Codex (GPT-6) developed the arguments, wrote the manuscripts and programs, and ran the tests. Separate GPT-6 agents reviewed the mathematics adversarially. No independent human review, proof-assistant certification, or exhaustive priority claim is implied.
