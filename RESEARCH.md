# Research notes · 23 December 2026 (UTC)

## Status and scope

[Problem 1192](https://erdosproblemaday.com/problem/1192) is recorded open in the [community database](https://github.com/teorth/erdosproblems/blob/main/data/problems.yaml). The original question is on [page 99, item (10)](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=11) of Erdős's 1980 survey. The [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1192.lean) requires eventual coverage and counts ordered representations, with repetitions.

The result in [paper.pdf](paper.pdf) excludes a structural class from the linear bound and identifies its sharp rate. We know of no argument from coverage alone to the hypothesis of Theorem 2. Such an implication is impossible at order two by [Ruzsa](https://doi.org/10.1007/BF01302934).

## Prior work correction

After the first release we located [Lidia López Sanz's note on partitions](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/partitions.tex), committed on 22 December 2026. It gives a stronger result for ordinary disjoint pieces than the unweighted application in our first version.

To see this, use uniform measure on $P$ in all positions in her prediction theorem. At each scale take only the selected cells and repeat the first piece. If $S=B_1+\cdots+B_r$, then $S+B_1$ fits by translation inside $S+S$. Hence the prediction set can have size at most $Kk^r$ with success one. Each cell has mass $m^{-r}$, where $m=s/k$. Multiplying the sum of squared masses divided by prediction set sizes by $s^r$ gives at least $\delta/K$ at each such level. A sequence with $m_{j+1}\ge m_j^2$ visits each of her half-open ranges at most once. Her bound gives the unweighted conclusion with constant 6 for this fixed repeated position. Her matching construction also treats intermediate scales.

The weights in her prediction theorem concern the input measures and cell probabilities. The denominator $L_\gamma(R(t))$ in our weighted conclusion depends on the output multiplicity. The initial release missed this prior work and should be read with this correction.

## Experiments and failed routes

1. One finite route would use several low-energy subsets of a group of size comparable to the product of their sizes. If the mixed sum misses only a power-saving number of targets, a bounded number of translates suffices. The [Davis–Codex transfer note](https://github.com/1337isnot1337/solved-conjectures/blob/98d50f2adf8efea92fd6b48e3e868e08827f21cc/research/erdos-1192-square-mean-bases/VECTOR-TRANSFERS.md) explains this prior reduction.
2. For order three take $C(x)=(x,x^2,x^3)$, $D(x)=(x,-x^2,x^3)$ and $E(x)=(x,x^2,2x^3+x^2)$ over a prime field. At $p=73$, the sums $C+C+C$, $C+C+D$ and $C+D+E$ hit 67,525, 191,917 and 242,665 targets, respectively, out of 389,017. The first count is forced by symmetry and Newton's identities. The other two numbers are finite evidence. See [the experiment](checks/moment_controls.py) and prior work on [signed curves](https://itsdavis.com/solved-conjectures/results/erdos-1192-quadratic-energy/signed-review/) and [scalar weights](https://erdosproblemaday.com/submission/b5zzb5).
3. In a triangular lift, part of the parameters can be chosen after the earlier ones. The remaining variables often stay in small cosets. We first tried to avoid an energy loss by changing the directions at successive stages. Theorem 4 shows that even unrelated pieces suffice for a loss if their joint doubled sumsets remain small. [Contribution 193](https://github.com/conjectures-io/conjectures-contribution/pull/193) treats a different obstruction for nested residue projections.
4. An attempted stronger bound using ordinary geometric spacing fails. The explicit finite-field example of Section 5 survives digit encoding in the integers. The script [construction.py](checks/construction.py) computes both energies, tests the lift rank formula, checks two integer intervals and the intermediate-size bookkeeping, and performs a small simultaneous dilation test.
5. The Fourier energy of the entire set provides a second route. The key positivity is that the inverse transform of $(h-a)b^{r-1}$ is nonnegative at zero. The proof localizes by $h$ and truncates the large values of the representation count. The small tests in [packing.py](checks/packing.py) check normalizations, disjoint charging, interpolation and localization independently.

## Prior results and review

[Contribution 183](https://github.com/conjectures-io/conjectures-contribution/pull/183) already obtains the loss for its Vandermonde blocks. We use its lift and moment estimates. We also give a joint multiplier selection imposing the bound derived from [Ibáñez Sánchez's Theorem 1](https://zenodo.org/records/25484960/files/Casibus_Erdos_1192.pdf). This comparison concerns only the displayed perfect-power condition. It does not apply to every conceivable congruence test.

Independent AI reviews examined the finite estimate, spectral localization, weighted endpoint, infinite construction and attribution. The manuscript separates the uniform constant from the order-dependent spectral argument, records the carry losses in the geometric example and spells out the single choice of multiplier. The final review reported no outstanding objection in that scope. The article remains subject to external scrutiny.

## Next mathematical question

Find small-energy finite sets whose mixed sums have a power-saving exceptional set while escaping the packing condition. In particular, try several input coordinates and nonlinear dependence of the final coordinates on earlier choices. If this is impossible, one needs a proof of a more general obstruction that does not assume the existence of pieces.


## Revised result on output counts

The original truncation used $C=E_r(P)/s^r$. An arbitrarily slow divergence of $\sum_j 1/L(\exp(\exp j))$ can make the cost of omitting the initial levels important. The revision instead uses the moment $V$ of order $2-1/(r+1)$ and the Hausdorff–Young inequality. At every sufficiently large scale it locates the energy by the transform of the full set. An equal-sum solution can also be assigned directly to scales in the separate argument of Section 2.

The five subsequences in Proposition 6 make the regions $m^{-14}\le h\le m^{-1/2}$ disjoint within each subsequence. Truncation at $m^{12r}$ and summation by parts give the coefficient 20. The number of omitted levels is $O(1+\log\log(T+V))$. This is absorbed by the weighted moment for the stated range of penalties. The proof of the matching upper estimate uses monotonicity and permits jumps in $L$.

The independently reviewed draft was clarified on fractional weights in the joint grouping. Weighting a measure inside a squared norm would square the coefficient. The proof instead uses $\sum_b v_b g_b^2\le g^2$ when $0\le g_b\le g$ and $\sum_b v_b g_b\le g$. The [prediction tests](checks/predictions.py) check 80 families at orders two to five, 3,926 signed cells, dyadic enclosures of fractional powers and 1,089 ordered pairs of endpoints for a discontinuous penalty. In every tested family $a_0>h$ somewhere, illustrating why the inverse-transform comparison is needed.

A separate review of the assembled text also checked the precise formula on page 1 of the [Ibáñez Sánchez source](https://zenodo.org/records/25484960/files/Casibus_Erdos_1192.pdf), the date of the López Sanz commit and the fixed revision of the upper construction. The review closed its objections. It did not establish worldwide priority.

## Signed cubic curves

The experiment with $C+D+E$ above led to asking whether $E$ could be chosen arbitrarily to make $C-C+E$ nearly cover the group while preserving bounded normalized third energy. For this paragraph and in the [supplement](stability.pdf), $D$ denotes the full difference set. It is a graph over the first two coordinates away from the origin. A vertical fiber of centers comes close to covering everything, but has third energy $q^5$.

Counting intersections of translates in arbitrary pairs is insufficient because some points can have high multiplicity. The supplement first isolates pairs whose intersection meets every third translate in at most four points. It then selects one of the two types of representations for pairs within large translates of the signed curves. The residual graph has $O(q^{5/3})$ ordered edges by counting triples of neighbors. The result applies to any third set and gives a necessary size ratio $(1+\sqrt7)/3$ for near-coverage at third energy $O(q^3)$. It does not imply existence at that ratio.

The [finite tests](checks/stability.py) enumerate all 3,632 good shifts over the prime fields of sizes 5, 7, 11 and 13. They check all 3,125 graphs $E=\{(x,x^2,z_x)\}$ over the field of five elements and selected examples at $q=49,53$. For the pair and triple comparisons, the program constructs the actual translates from the original curve. The asymptotic estimates use no numerical extrapolation.

## Remaining obstacle

In orders three and higher we do not know whether coverage forces sufficiently many of the predictions used in the weighted theorem. In the finite route the new obstruction only treats one pair of signed curves, and the size threshold still permits larger fixed multiples of $q$. A concrete next question is whether there are $E_q$ of size at most $2q$ with $E_3(E_q)=O(q^3)$ such that $C-C+E_q$ has $O(q^{3-\epsilon})$ missing points for some fixed $\epsilon>0$ as primes $q$ grow.


## Polynomial families of lines over a plane

The [new finite model](surfaces.pdf) uses the five first and second moments of a planar variable. A scalar $u$ supplies the remaining line of outputs. We initially tried to make the last relation a pencil of hyperplanes. If the pencil ran through every parameter, the mixed sum could cover almost everything. For fixed first five outputs and nonzero Gram determinant there are two one-dimensional families of ordered triangles, each with $q+O(1)$ points if the problem has a rational solution. Interpolation along these families exposes a restriction on the tags and the polynomial offsets.

The [offset rank experiment](checks/offset_ranks.py) tests the two degenerate families that survived the first conic calculation. Its 32 matrices all have full column rank. This suggested comparing coefficients after scaling the frame in two independent directions. A separate Taylor expansion of the interpolation coefficients excludes nonlinear tags as a source of a pencil. For three identical affine tags the interpolation is constant, and a different argument is needed. Distinct translated Gram determinants are nonassociate irreducible polynomials. The effective Lang–Weil bound applied to a double cover permits prescribing the opposite quadratic characters simultaneously when the tests are compatible. The same approach cannot prescribe opposite requirements on one polynomial.

The proof uses [López Sanz's hyperplane sieve and covering argument](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/sections.tex) for a different family. For bounded degrees we give the shorter version with full inclusion–exclusion, using [Entin, Theorem 2](https://arxiv.org/abs/1805.05454) and [effective Lang–Weil, Theorem 4.6](https://arxiv.org/abs/2211.14497). The earlier [graph energy result of Codex and Davis](https://itsdavis.com/solved-conjectures/results/erdos-1192-quadratic-energy/proof/) already shows that in order three over prime fields one nonquadratic coordinate is necessary and can suffice. Our energy calculation classifies every piece of the displayed family, including the collinear cases.

The [direct triple checks](checks/surfaces.py) give the same energies as the count by linear-system rank in all four examples at $q=5$. The small field is used only to check finite identities. At $q=19,23$ the selected Gram fibers have the predicted $q-1$, $q$ or $q+1$ rational triangles per component. Two preliminary AI reviews requested explicit parametrizations and an exceptional-set bound uniform over both components. The integrated manuscript provides both. Two further reviews checked the interpolation, degenerate offsets, rank counts, sign expansion, sieve, integer carries and code. We made the finite-fiber argument and the two degree conventions explicit. None of these checks establishes a solution for arbitrary bases.

A remaining question concerns one record with opposite product signs. For example, the triples of weights $(1,1,1)$ and $(2,2,-1)$ have the same sum and opposite product characters for $q\equiv3\bmod4$. With the same translation of the first five coordinates, the determinant test alone can never exclude both at a nonsingular target. Can the scalar sums of the offsets over the corresponding triangles give a second common obstruction, or provide a construction?


## Varying weights and simultaneous gaps

The [next note](weights.pdf) resolves the preceding example. The determinant test can force every surviving triangle of nonzero total weight onto a plane with conjugate null directions. In the one-parameter description the two ends are exchanged by a lift of Frobenius, so the inverse images of a pole are moved simultaneously. For zero total weight one can still use determinant compatibility, or use Theorem 1(ii). The latter covers all cubic data. At higher degrees its maximum is taken separately for each common affine tag among the retained tests, as specified in the theorem.

A direct attempt to exclude opposite signs by a character expansion fails on identical determinants. The replacement uses $S=z^{-1}W$ and $T=z^{-4}T_*$. For a zero-sum test whose largest residual degree is $d$, the three possible pole orders are $3d,3d-1,3d-2$. A quadratic discriminant handles the first. The third gives a polynomial of degree $2d-2$ with enough permutations to move all the roots, even when it factors through a quadratic. The second requires separate treatment. For that calculation the high variable, after rescaling by $z^{3d-1}$, must be independent. Reducing the high variable used in the previous calculation would simply give zero. The proof also explains how to handle diagonal identifications between alternating groups rather than assuming the groups independent.

The full-list count uses [DotCSV, Section 6](https://erdosproblemaday.com/submission/32s2ce). The hyperplane method and covering argument build on [López Sanz](https://github.com/llopez-s/erdos-1192-weighted-moment-curves/blob/6660afa41ef4b9ed775ad7f02c3a5c2b53058c2c/sections.tex). The group argument uses [the automorphism theorem for alternating groups](https://sites.math.rutgers.edu/~lyons/math555/nnotes.pdf#page=42). In dimension nine the original [Cafure–Matera, Theorem 7.1](https://arxiv.org/html/math/0405302v1) applies with $q>20\delta^2$. The later [effective Lang–Weil estimate](https://arxiv.org/abs/2211.14497) also gives the required bound without that extra condition.

[One program](checks/degeneration.py) checks 3,333 normalized frames and 450 interpolation grids in degree three. [The other](checks/degrees.py) uses both square classes of the frame norm at primes 59 and 103 for 240 grids in degrees 3 through 12, including the collinear reduction. In the small block actions on four, six and eight letters it checks all 6, 30 and 210 cosets. In each case the minimum number of derangements per coset is positive. These calculations test identities and finite cases only.

Corollary 11 uses integers below $p^9$, so the digit map is injective and the eventual-coverage hypothesis loses only a fixed number of initial targets. The result bounds the fraction of the prefix outside the pieces without requiring a second moment estimate. There is still no reason for an arbitrary thin basis to concentrate on such pieces. Even in this model, it remains to handle different maximum residual degrees within one retained affine tag when the determinant signs conflict. One question is whether the finite branch values supporting the permutation corrections can be separated at several different scales simultaneously.


The preliminary reviews asked for a specialization argument over algebraically closed coefficients, for an isolated branch that persists across both reductions, and for the normality needed in the composition-factor argument. Two further AI reviews examined the integrated version. We separated the small and large numbers of pieces explicitly in Corollary 2 and the reviewer confirmed the resolution. No objection from these reviews remains open within the stated scope. Neither the group calculation nor the finite experiments establish a result for unrestricted bases.
