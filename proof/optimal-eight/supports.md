# Enumerating the 56-point stabilizer supports

This section completes the support part of [the optimality proof](proof.md). The companion [logical-space proof](logical.md) explains all bilinear screens, the seven-coordinate enumeration and the final check of the T tensor.

## 1. Two placements of the origin

The remaining support $X\subseteq\mathbb F_2^r$ has 56 points, spans the full affine space, and sums every polynomial of degree at most three to zero modulo two. For 55 inputs it contains the origin, which is removed before using the other points as stabilizer labels. For 56 inputs the origin is outside $X$. Write $d_v$ for the number of unordered pairs in $X$ with difference $v$, for $v\ne0$.

The indicator of a unital support has degree at most $r-4$ in square-free algebraic normal form. Indeed the coefficient of the monomial on all variables except a set $I$ of size at most three is the sum of the indicator on the subcube where the variables of $I$ vanish. This is the sum on $X$ of $\prod_{i\in I}(1+x_i)$ and vanishes. Conversely this degree bound forces the sums to vanish because every monomial of degree below $r$ sums to zero on the full cube. A nonempty such support has size at least 16. One elementary proof of the general weight bound $2^{m-d}$ for nonzero polynomials of degree at most $d$ on $m$ variables is to choose a monomial of highest degree $a$. On every assignment of the other variables the resulting polynomial on these $a$ variables is nonzero, giving at least $2^{m-a}$ ones.

Consequently $r=6$ is impossible, as the complement of 56 points in the 64-point cube would be a nonempty unital support of size eight. Smaller ranks lack room. An affine hyperplane section of $X$ sums all polynomials through degree two to zero, by multiplying by the affine indicator of the section. A nonempty section therefore has size at least eight.

Project along a nonzero direction $v$ and keep just the points of odd multiplicity. The resulting support $Y$ is unital, since every degree-three test pulls back to such a test on $X$. Its size is $56-2d_v$. On at most seven variables every unital support has size divisible by four. In seven variables its indicator has degree at most three, and the individual monomials have weights divisible by four with pairwise overlaps even. These properties imply weight divisible by four for their XOR, since all terms involving three or more monomials in the integer parity expansion have coefficients divisible by four. The same argument works in smaller dimensions.

For $r=8$, it follows that all $d_v$ are even. For $r=9$ set $d_0=0$. Then $v\mapsto d_v\bmod2$ is linear. To see this, project along two independent directions $v,w$ in succession. The pair count in $Y$ along the image of $w$ is congruent to $d_w+d_{v+w}$ modulo two. Each projected pair joins two fibers and contributes the product of their cardinalities modulo two. The final size is divisible by four, so $d_v+d_w+d_{v+w}$ is even.

## 2. Why only a few projections are needed

**Nine stabilizer rows, 55 inputs.** [Section 4](proof.md) gives $d_v\ge2$ everywhere and $d_v\ge4$ for $v\in X\setminus\{0\}$. If the parity function above is nonzero, let $b$ count the points of $X$ where it equals one. There are 256 directions in this half. Their multiplicities sum to the cross-pair count $b(56-b)$. Each is odd and at least three, with at least five at the $b$ support points. This forces

$$
b(56-b)\ge768+2b,\qquad b(54-b)\ge768.
$$

The left side of the second inequality is at most $27^2=729$. Hence all multiplicities are even. Some direction must have multiplicity two because $4\cdot511>1540$. Such a direction is outside the support.

**Nine stabilizer rows, 56 inputs.** Now every multiplicity is positive. If all are even, the directions outside the support leave at most $1540-2(511-56)=630$ for the sum on $X$, below the required 708. If parity is nonzero and no direction has multiplicity two, each of the 255 nonzero even directions has multiplicity at least four. There are also 256 odd directions. Even placing all 56 support points in the more expensive half leaves at least $4(255-56)+256=1052$ for directions outside $X$. This too is impossible. Again some multiplicity is two.

**Eight stabilizer rows, both lengths.** Pick a direction of least multiplicity. The minimum is positive and even. If all values were at least six, write $d_v=6+2e_v$ for $v\ne0$. Then $\sum e_v=5$. For a nonzero linear form $a$ let $W(a)=\sum_{x\in X}(-1)^{a(x)}$ and $b=\sum_{a(v)=1}e_v$. Squaring the sum gives

$$
W(a)^2=56+2\sum_{v\ne0}d_v(-1)^{a(v)}=64-8b.
$$

Here $W(a)$ is divisible by four because the linear form has even weight on $X$. Some $a$ has $1\le b\le5$, impossible since none of $56,48,40,32,24$ is the square of a multiple of four. The minimum is two or four.

The projected support has full affine dimension $r-1$. Otherwise a hyperplane of the original cube contains all singleton fibers. At multiplicity two at most four points could be outside it, contradicting the section bound and full span. At multiplicity four the only remaining case is $r=8$, and at most eight points could lie outside it. At most $8\cdot48=384$ pairs could then cross that hyperplane, whereas the 128 crossing directions each have at least four pairs.

**Seven stabilizer rows.** These are handled directly by the [complete cubic enumeration](logical.md), without projecting.

## 3. Catalogue input and independent checks

We use exactly three published sectors from [Adam Wills's version 1 data](https://doi.org/10.6084/m9.figshare.33717319.v1). The catalogue construction is given by [Wills, Jain and Singh, Supplemental pp. 10–13](https://arxiv.org/pdf/2609.30860v2#page=10).

| Original $r$ | Multiplicity $a$ | Projected size | Affine dimension | Classes |
|---:|---:|---:|---:|---:|
| 8 | 4 | 48 | 7 | 98 |
| 8 | 2 | 52 | 7 | 188 |
| 9 | 2 | 52 | 8 | 1,321,156 |

The [catalogue checker](src/catalogue.cpp) verifies the affine dimension, cardinality and all degree-three moments of every record. It independently separates the 1,321,442 records up to affine equivalence. First, at each point it accumulates a function of the multiplicities of its differences with the other points. The multiset of those point statistics is invariant. For the 197 records in tied groups it also refines point and direction colors by counting relations $x+y=z$ between points and directions and between directions. It adds the weight spectra of linear functions after centering at each support point and an analogous statistic for pairs of those functions. The last tie is separated by also marking a second point when evaluating the linear functions. All of these are sums of deterministic functions of incidence and weights, with arithmetic modulo $2^{64}$. Unequal values prove inequivalence. Equal values always require further tests. No unresolved ties remain. Completeness of the underlying class counts remains a published input.

## 4. Lifting every possible support

In coordinates $(x,z)$ with the discarded direction in the last bit, the support consists of

* one point $(y,b_y)$ for each $y\in Y$,
* both points $(d,0),(d,1)$ for each $d$ in an $a$-element set $D$ disjoint from $Y$.

We leave the actual origin free during this description. The origin may be placed at any point of the required type after the lift. An affine change of coordinates downstairs lifts to an affine change upstairs, so one catalogue representative suffices.

The moments involving $z$ hold exactly when for every square-free monomial $M$ through degree two, including 1,

$$
\sum_{y\in Y} b_y M(y)=\sum_{d\in D} M(d)\pmod2.
$$

These are all remaining constraints because $z^j=z$ for $j>0$. On $Y$ let $C$ span the affine functions and $P=C*C$ the span of coordinatewise products, or equivalently all quadratic evaluations. The kernel of the displayed equations is $P^\perp$. The affine transformations $z\mapsto z+L(x)$ permit taking $b$ modulo $C$. Thus [lift.hpp](src/lift.hpp) enumerates one affine family over $Q=P^\perp/C$ by ordinary elimination. A quadratic vanishing on $Y$ must sum to zero on $D$. Testing this first is safe. For the 55-input case at multiplicity two the projected origin is in $Y$ because the chosen direction is outside $X$. At multiplicity four it may be in $Y$ or in $D$, and both choices of sheet at a doubled point are tested. For 56 inputs the origin cannot be in a doubled fiber.

In affine dimension seven, [affine.hpp](src/affine.hpp) finds symmetries of $Y$ by extending a partial affine basis. Every map used is verified as an invertible affine map preserving all points. Enumerating $D$ modulo these maps cannot lose a case, even if the maps generate only a subgroup. The [four-point search](src/four.hpp) explicitly visits each admissible set modulo these permutations. In dimension eight the pairs $D$ are considered directly.

For any nonzero projected direction $u$, let $\mu_u$ count pairs of $Y$ at that difference, $j_u$ count pairs joining $Y$ to $D$, and $k_u$ count unordered pairs of $D$ at that difference. The total number of pairs in the two lifted directions above $u$ is

$$
M_u=\mu_u+2j_u+4k_u.
$$

If $v$ is the selected least-multiplicity direction then $M_u\ge2a$. The difference of the two lifted counts is precisely

$$
\sum_{\{x,y\}\subset Y,\ x+y=u} (-1)^{b_x+b_y},
$$

since every pair involving a doubled fiber contributes equally to both sheets. Its absolute value can therefore be at most $M_u-2a$. [direct8.cpp](src/direct8.cpp) computes these sums using precomputed parity bits for the basis of $Q$, and enumerates every binary coefficient choice. The rank-nine case uses the weaker necessary condition $d_v\ge2$ for 55 inputs. With a proposed origin in $Y$, the total $M_u$ must then be at least six above a translated singleton and eight above a translated double, by the stronger bound at a support point.

## 5. The 55-input calculation

The necessary rank and hyperplane tests here are proved in [the logical-space argument](logical.md).

**Rank nine.** For the projected size-52 set $Y$, the logical coefficient space from nine rows loses at most two dimensions when we enforce agreement at the two doubled pairs. It projects to a physical space of dimension at least seven modulo the projected stabilizers. Indeed, a nonzero combination that becomes a stabilizer could be changed by a stabilizer so that it was supported on at most the four original sites of the two pairs. No nonzero original logical combination can have such a representative. Its indicator sums every nonconstant monomial of degree at most two in the syndrome labels to zero by the verifier moments. Adding the origin to that indicator when its weight is odd gives an even support of size at most five with vanishing moments through degree two, contradicting the weight-eight minimum. The original combination is nonzero modulo stabilizers by its identity Gram matrix.

Extend each projected row by its parity at the deleted origin in $Y$, so it lies in $P^\perp$. Modulo $C$ we lose at most one more dimension to the all-ones row. The remaining subspace in $Q$ has dimension at least six and is isotropic for every pairing from a linear function vanishing at the origin. This is the first screen in [rank9.cpp](src/rank9.cpp). It retains 4,917 supports. The multiplicity tests give 85,333 triples of support, doubled set and origin, or 26,746 support and doubled-set pairs.

In [lift9.cpp](src/lift9.cpp) the lifted quotient must have dimension at least eight. To see the rank calculation in [lift.hpp](src/lift.hpp), first take the products of the old affine rows evaluated on all 56 positions. The remaining rows of the lifted product space are $zL(x)$ for affine $L$. Their contribution to rank is at least the rank of affine evaluations on $D$, by taking differences across each doubled pair. The full contribution is computed modulo the old product rows by elimination. These reduced rows depend affinely on the bits selecting $b$. A Gray traversal updates them without omitting any choice.

After the initial consistency and dimension tests, 8,289 pairs give 13,971,200 sheet assignments. Of these, 983,759 have the required quotient dimension. Only 1,507 pass the lower bounds and parity on all direction multiplicities, and 666 retain a possible origin. The bilinear rank test on the original 56 points eliminates every one.

**Rank eight.** There are 92,235 two-point orbits. In the four-point branch the direction and quadratic conditions retain 31,764,444 sets represented by 1,702,128 orbits. The [projected section tests](src/slices.hpp) and consistency equations leave 62,441 and 230,324 orbits respectively. The direct enumeration therefore tries 2,059,796,480 and 478,185,472 sheet assignments. The four-point branch ends at the section, rank and multiplicity tests. The two-point branch leaves 1,463 lifted records and 6,122 possible marked origins. All go through the [complete logical-space search](src/exhaust.cpp) with the origin moved to the first coordinate. None supports the required output.

Together with the independent seven-row enumeration this excludes all 55-input matrices.

## 6. Competitive 56-input acceptance

The triple threshold is 236 by [Section 5 of the main proof](proof.md). Let $o$ be the projection of the proposed origin, outside $D$. Denote by $t_Y(o)$ the number of triples of distinct elements of $Y$ summing to $o$. Then

$$
3t_Y(o)=\sum_{y\in Y}\mu_{o+y} - [o\in Y](|Y|-1),\qquad \mu_0=0.
$$

The subtraction removes pairs using the point singled out in that sum. Singles-only triples contribute at most $t_Y(o)$ after lifting. Triples involving a double contribute exactly

$$
a[o\in Y] + \sum_{d\in D}\mu_{o+d}
+2\sum_{\{d,e\}\subset D}[o+d+e\in Y]
+4\sum_{\{d,e,f\}\subset D}[o+d+e+f=0].
$$

The first term uses both sites of one doubled fiber and the singleton at $o$, which necessarily lies on the opposite sheet from the origin. When the three projected points are distinct, one sheet bit is fixed by the other two. This gives the remaining factors 1, 2 and 4.

At rank nine, bound the single-double sum by the two largest $\mu$ values in $Y$, and the other double terms by four in total. The [complete scan](src/triples9.cpp) over the size-52 catalogue and all 256 possible origins has maximum upper bound **230**. No rank-nine support can compete.

At rank eight, [triples8.cpp](src/triples8.cpp) uses the displayed count for all 1,794,363 two- and four-point orbits. Only 125 orbits, with 959 possible projected origins, reach the threshold and satisfy the moment equations. For each such origin [triple-lifts.cpp](src/triple-lifts.cpp) computes the remaining single-fiber contributions exactly. The triple sheet parity is a binary linear function of $b$. Two lookup tables on disjoint blocks of the free coordinates supply its values for all triples by XOR. For each potential center sheet we require at least 236 successes. Once both choices already have too many wrong parities the assignment is discarded. A center in a singleton fiber must be on the unoccupied sheet.

Across all 143,785,984 assignment and projected-origin choices, only four pass the threshold and the minimum multiplicity tests. All four cost strictly more than the witness by the exact [integer acceptance comparison](src/compare.hpp). Its derivation is in [the logical-space argument](logical.md). This completes the 56-input comparison except for seven stabilizer rows.
