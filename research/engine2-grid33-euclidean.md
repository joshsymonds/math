# Two cuts of the full 3×3 level

**Informal argument for review, with [partial Lean checks](Grid33TwoCuts.lean).**
This addresses [Conjecture 8.1](engine2-decorrelated.md#87-where-this-leaves-the-cap-and-the-open-conjecture)
([Conjecture 4.15 in the paper](https://hexagonmath.org/pdf/2611.00149v1#page=12)).
Write $\lambda=\log_2 N$ for an alphabet of size $N\ge 2$. The proposed
bounds hold over every field, with no restriction on the number of summands.

* For the network cost $S=\sum_i 2^{c_i}$, the argument gives
  $\log_2 S\ge 9.32616\,\lambda-9.4120445$. In particular **$S>N^9$ for
  $\lambda\ge 28.86$**, which includes $N\ge 2^{29}$. This leaves
  the range $2\le N<2^{28.86}$ unresolved here. The case $N=1$ is immediate.
* For the two cuts in §8.4, the minimum sum of cheaper ranks is
  $N^{4+4\sqrt{2}+o(1)}$. The lower bound transfers to $S$. The matching
  upper bound applies only to the two-cut relaxation.

## From networks to two tensors

Let $r(T)$ be the flattening rank across row c versus rows a,b, and $s(T)$
the analogous rank across column 3 versus columns 1,2. These are
the [Srow and Scol cuts of §8.4](../lean/EthFollowup/Barriers/DecorrelatedGrid33.lean).
For the full level tensor $G$, put

$$
P_2(N)=\min_{G=R+C}\bigl(r(R)+s(C)\bigr)
=\min_{G=\sum_i T_i}\sum_i \min\{r(T_i),s(T_i)\}.
$$

Group each term by its cheaper cut and use rank subadditivity. Conversely,
$R,C$ themselves give an admissible list. A row network has $r(T_i)$ at most
the product of the two bond dimensions incident to row c, hence at most
$2^{c_i}$ under the convention of counting each bond once. The same holds
for a column network and $s$. Thus $P_2(N)\le S$.

Mark a cell by two signs. The first is $-$ in row c and $+$ elsewhere.
The second is $-$ in column 3 and $+$ elsewhere. The 18 edges of $G$
join cells in different rows and different columns. Each carries a separate
dimension-$N$ identity. Grouping by the signs at its two ends gives

| Ends | Edges | Cuts crossed |
|---|---:|---|
| $--$ to $++$ | 4 | both |
| $-+$ to $+-$ | 4 | both |
| $-+$ to $++$ | 4 | row only |
| $+-$ to $++$ | 4 | column only |
| $++$ to $++$ | 2 | neither |

For each of the two wires crossing neither cut, fix both ends to the
same label. This takes submatrices on both cuts. Conversely, restoring
those wires tensors each summand with a factor of rank one on each cut.
Hence $P_2(N)$ is unchanged. We use $G$ for the reduced tensor below.

## Price of adding the two groups

Use [Euclidean geometry in the asymptotic spectrum of tensors, Theorem 1.1](https://mathcommunity.github.io/oai-math-revised/papers/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf#page=2),
following the moving centers in [Corollary 6.2](https://mathcommunity.github.io/oai-math-revised/papers/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf#page=30).
Give each of the 32 wire ends its own position, even if two ends belong
to the same cell. Positions can coincide. Let $T$ be the sum of the 16
wire lengths. Their product has price $T\lambda$.

Take a minimizing $G=R+C$ and write $r=r(R)$, $s=s(C)$. Place the two sides of the
row cut at two row hubs distance 2 apart. A rank factorization of $R$
uses a single wire of dimension $r$ between them. Omit zero groups. Move each index to
its designated terminal by attaching a dimension-$N$ identity and
contracting at its hub. The terminal tensor still has the entries of
$R$. Do the same for $C$ with two column hubs distance 2 apart. If the
sum of the 32 travel distances is at most $M$ for each orientation, then

$$
H(R)\le 2\log_2 r+M\lambda,\qquad H(C)\le 2\log_2 s+M\lambda.
$$

Here independent wire prices add, local maps cannot increase price and
unused sites do not affect price. The two factorizations can therefore
use different hubs while their outputs have identical placements.

Let $W$ be the normalized mean width of the terminal set. In the plane
this is half the perimeter of its convex hull. Our placements have diameter
at least 2, so $W\ge 2$. On these sites $2^{H/W}$ adds on direct sums.
Local addition of blocks takes the direct sum to $R+C$. With $p=2/W$,

$$
2^{(T-M)\lambda/W}\le r^p+s^p\le 2\left(\frac{r+s}{2}\right)^p.
$$

A zero group contributes zero to the sum of powers. The second step
uses concavity for $0<p\le 1$.
We have already summed the terms within each orientation, so this is the
only addition at the terminals. Taking logs gives

$$
\log_2 P_2(N)\ge \frac{T-M}{2}\lambda-\left(\frac W2-1\right). \tag{1}
$$

This goes beyond the certificates in §8.2. Each rank supplies a different
factorization of its own group, and a common Euclidean price compares
their sum with the target.

## A finite placement

Use row hubs $(\pm1,0.875)$ and column hubs $(0.875,\pm1)$, matching
the signs above. The eight terminal sites in cyclic order are

| Site | Coordinates | Site | Coordinates |
|---|---|---|---|
| 0 | $(-7.75,-7.75)$ | 4 | $(2,2)$ |
| 1 | $(0.875,-5.68)$ | 5 | $(0.95,2.75)$ |
| 2 | $(5.32,-4.56)$ | 6 | $(-4.56,5.32)$ |
| 3 | $(2.75,0.95)$ | 7 | $(-5.68,0.875)$ |

In the order of the first four rows of the edge table, use terminal pairs
$(0,4),(6,2),(7,3),(1,5)$, respectively. The same $++$ block thus sends
indices to three different sites.

The following calculation only needs integer square roots. Multiply all
coordinates by a million. For a displacement $(x,y)$ use
$\lfloor\sqrt{x^2+y^2}\rfloor$ for a lower bound and add one for an
upper bound. In the original units this gives

| Quantity | Bound |
|---|---:|
| 16 wire lengths, rounded down | at least 178.486708 |
| 32 moves from either set of hubs, rounded up | at most 159.834388 |
| Closed tour 0 through 7 and back to 0, rounded up | at most 41.648178 |

The tour bounds the hull perimeter from above. Thus $W\le 41.648178/2$.
Substitution in (1) gives

$$
\log_2 P_2(N)\ge 9.32616\,\lambda-9.4120445.
$$

Since $0.32616\cdot 28.86>9.4120445$, this exceeds $9\lambda$ for
$\lambda\ge 28.86$. For small $N$ one can also keep the
$N^8$ bound from §8.4.

## Sharp asymptotic exponent for the two cuts

**Lower bound.** Use row hubs $(\pm1,0)$ and column hubs $(0,\pm1)$.
For $t\ge 1$ use the signs of each endpoint to give it coordinates
$(\pm t,\pm t)$, setting a coordinate to zero if its wire does not cross
that cut. The hull is a square, so $W=4t$. Summing over the four bundles,

$$
\begin{aligned}
T &= 16\sqrt{2}\,t+16t,\\
M &= 16\sqrt{(t-1)^2+t^2}+8(t-1)+8\sqrt{t^2+1}.
\end{aligned}
$$

For example, in the row placement the 16 doubly crossing ends give the
first term of $M$, the eight row-only ends give the second, and the eight
column-only ends give the third. By rationalizing the differences,
$(T-M)/2$ tends to $4\sqrt{2}+4$. Take $t=\sqrt{\lambda}$ in (1) so
the width penalty is $o(\lambda)$.

**Upper bound.** Bundle the four identities of the first type into a single
wire of dimension $N^4$ from $--$ to $++$, and the next four into another
from $-+$ to $+-$. Label these pairs $(X_+,X_-)$ and $(Y_+,Y_-)$ in
the indicated order. The row cut groups $X_+,Y_+$ together, while the
column cut groups $X_+,Y_-$ together.

Apply [Theorem 4.1 of the same paper](https://mathcommunity.github.io/oai-math-revised/papers/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf#page=17)
with both rates 1 and shift zero. It gives an ordinary sum of two tensors
with integral factorizations, valid over every field. Both wire dimensions
are $2^{n+o(n)}$ and each designated rank is at most $2^{\sqrt{2}n+o(n)}$.
For any fixed $\eta>0$ take $n=\lceil(4+\eta)\lambda\rceil$. Eventually
both dimensions exceed $N^4$. Restrict both ends of each wire to $N^4$
matching labels. These are local projections on both cuts.

Tensor each summand with all remaining identities. The four row-only wires
multiply the row rank by $N^4$ and leave the column rank unchanged. The
four column-only wires do the converse. The two unused wires cost no rank
factor. By multiplicativity of matrix rank, taking the sum of the two
rank bounds and then letting $\eta$ decrease to zero gives

$$
\lim_{N\to\infty}\frac{\log_2 P_2(N)}{\log_2 N}=4+4\sqrt{2}.
$$

A factor on the two-row side may depend jointly on both rows. The rank
factorization supplies no bound of the same size for splitting that factor
into two row tensors joined by bonds. The same issue arises for columns,
so this construction leaves the network upper bound open.

## Why (1) alone leaves a finite gap

For $N=2$, even optimizing the positions in (1) cannot reach 9. Here
is a limitation specific to this estimate with two hub pairs of length 2,
$W\ge 2$, and $M$ the larger travel total.

Write the two hub displacements as $2u,2v$ with unit $u,v$ and set
$c=|\langle u,v\rangle|$. Replace $M$ by the average of the two travel
totals, which can only improve the right side. A singly crossing wire
saves at most 1 in $T-M$ by the triangle inequality. For a doubly crossing
wire orient the row displacement as $2u$, so the column displacement is
$\pm 2v$. If the terminal displacement is $dw$ with $w$ unit, the row
travel for the two ends together is at least

$$
\lVert dw-2u\rVert\ge d-2\langle w,u\rangle+
\frac{2(1-\langle w,u\rangle^2)}{d+2}.
$$

Indeed, put $z=d-2\langle w,u\rangle$. The squared norm minus $z^2$
equals $4(1-\langle w,u\rangle^2)$, and the norm plus $z$ is at most
$2(d+2)$. If the latter sum vanishes, the correction term is zero. Apply this also to $\pm v$.
Since $d\le W$ and
$\langle w,u\rangle^2+\langle w,v\rangle^2\le 1+c$
(the largest eigenvalue of $uu^\top+vv^\top$ is $1+c$), the saving
per doubly crossing wire is at most $\lVert u\pm v\rVert-(1-c)/(W+2)$.

Let $a\ge b$ be the two lengths $\lVert u\pm v\rVert$. There are four wires of
each type. At $\lambda=1$ the right side of (1) is at most

$$
4+2(a+b)-\frac{4(1-c)}{W+2}-\frac W2+1
\le 3+c+2(a+b).
$$

The expression decreases for $W\ge 2$. Now $a^2+b^2=4$ and
$c=(a^2-b^2)/4$. Completing squares gives

$$
6-c-2(a+b)=\tfrac{14}{5}+\tfrac{11}{20}a^2-2a+
\tfrac{21}{20}b^2-2b\ge\tfrac{14}{5}-\tfrac{20}{11}-\tfrac{20}{21}>0.
$$

This leaves open other estimates, including ones using all three bonds.
Tensor powering a small decomposition also needs care. A row term tensored
with a column term need not retain either cheap cut.

## Checks and provenance

[Grid33TwoCuts.lean](Grid33TwoCuts.lean) imports the existing grid model.
It checks the grouping lemma, the four bundle counts and two discarded
edges, the concavity step, the integer distance sums, the threshold
given the price inequality, and the final scalar inequality at $N=2$.
The geometric argument, the use of Euclidean prices, the asymptotics and
the limitation as a whole are informal.

From the repository root, with the Lean dependencies installed, run

~~~sh
cd lean
lake build EthFollowup.Barriers.DecorrelatedGrid33
lake env lean ../research/Grid33TwoCuts.lean
~~~

This note grew out of AI-assisted work on [Counting Room](https://github.com/joshsymonds/counting-room).
The [earlier argument](https://github.com/joshsymonds/counting-room/blob/d32ca13490c60f6b52aad57cde55dd80d04f9b84/research/crossing/Grid.md)
uses three hubs per orientation and gives the smaller exponent $6\sqrt{2}$.
The two-cut argument above is self-contained given the cited price and
crossing results.
