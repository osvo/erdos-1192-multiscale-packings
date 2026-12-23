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
