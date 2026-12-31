# Logical rows and the seven-coordinate case

This section gives the rank tests, the exhaustive seven-coordinate support procedure and the final logical-space exclusion used in the [main proof](proof.md) and the [eight- and nine-coordinate projections](supports.md).

## 1. The two logical quotients

Rows are binary vectors indexed by support points. Write $uv$ for their coordinatewise product. Dot products are binary. A logical row must be orthogonal to each product of two stabilizer rows, including a repeated row. For a stabilizer $s$ define

$$
\beta_s(u,v)=\langle s,uv\rangle .
$$

On the space of compatible single rows these forms are alternating, since $\beta_s(u,u)=\langle s,u\rangle=0$. Adding stabilizers to either argument does not change them. A compatible logical space must be totally isotropic for every $\beta_s$. This is the logical-row formulation in [Wills, Jain and Singh, Supplemental equations S12–S14](https://arxiv.org/pdf/2609.30860v2#page=9).

**55 inputs, marked point $o\in X$.** Write $C$ for the span of all affine functions on the 56-point support and $P=C*C$ for the quadratic evaluations. Extend a physical row to $o$ by its parity. Its required linear and quadratic moments put it in $P^\perp$, and it is even. Functions vanishing at $o$ in $C$ are precisely the stabilizers. Quotienting by $C$ also removes the all-ones vector, which is the sum of the nine auxiliary logical rows. Therefore an actual matrix gives a space $E$ of dimension eight in

$$
Q=P^\perp/C.
$$

The ordinary dot product $J$ on $Q$ is alternating. On the extended nine logical rows it has matrix $I+\mathbf 1\mathbf 1^T$, since each row is odd before extension. Its radical there is the all-ones combination. Hence $J$ restricts nondegenerately to $E$. Every $\beta_s$ with $s(o)=0$ vanishes on $E$, and multiplication pairings with affine functions taking value one at $o$ restrict to $J$.

For any affine hyperplane section $H$ containing $o$, the restrictions of $C$ to $H$ are self-orthogonal, by the moment equations. Representatives of $E$ are orthogonal on $H$ to these restrictions and give a nondegenerate pairing of rank eight. Thus

$$
|H|\ge 2\dim(C|_H)+8.
$$

In [slices.hpp](src/slices.hpp) a hyperplane inherited from the projection has affine evaluation rank at least the rank on its projected singleton and doubled sites, with one extra dimension when a double is present. Indeed the sheet bit distinguishes those two points. A hyperplane involving the sheet bit takes one point from each double. The remaining points are singletons for which the sheet assignment differs from an affine function. The projected labels on that hyperplane determine the sheet, so its rank is exactly their affine evaluation rank. A nonempty section with at most 18 points cannot qualify, since $h$ distinct points require affine evaluation rank at least $1+\lceil\log_2 h\rceil$.

**56 inputs, origin outside $X$.** Here let $S$ denote the linear stabilizer row space on all 56 sites. Set $P_0=S*S$ and $V=P_0^\perp/S$. The all-ones row $j$ belongs to $P_0^\perp$ by self-orthogonality of $S$. If $j\in P_0$, every candidate row is even and we reject. Otherwise its class in $V$ is nonzero. The sought eight-dimensional logical space $E\subseteq V$ has identity dot matrix in an appropriate basis, so $J|_E$ is nondegenerate. For each $s\in S$, the pairing for $1+s$ restricts to $J|_E$. On the zero set $H$ of each $s$, the stabilizer restrictions are self-orthogonal and the logical rows give a nondegenerate rank-eight pairing orthogonal to them. Necessarily $|H|\ge2\dim(S|_H)+8$.

In both cases, for an ambient space of dimension $d$ containing a totally isotropic $k$-space for a binary alternating form $A$, one must have $\operatorname{rank}A\le2(d-k)$. This follows by extending a basis of that $k$-space and displaying its zero principal block. Conversely a pairing that must be nondegenerate on an eight-space has ambient rank at least eight. The implementations in [geometry.hpp](src/geometry.hpp), [slices.hpp](src/slices.hpp) and [compare.hpp](src/compare.hpp) use these necessary conditions. The rank-nine projection to 52 points uses only the isotropic bound with $k=6$, as justified in [the projection argument](supports.md).

## 2. All cubic supports on seven binary coordinates

Every remaining rank-seven support is the set of ones of a Boolean polynomial of degree at most three on seven bits, by [the indicator argument](supports.md). We enumerate up to affine changes of variables and then try all placements of the origin. This part uses no support catalogue.

The third difference of such a polynomial is an alternating trilinear form $T$. Its 35 coefficients are the cubic coefficients on the distinct triples $i<j<k$. There are $2^{35}$ possible tensors. [cubic.hpp](src/cubic.hpp) and [cubic7.cpp](src/cubic7.cpp) certify 12 orbits under $\operatorname{GL}(7,2)$ as follows.

* For each $x$, compute the rank of $(u,v)\mapsto T(x,u,v)$. The counts at ranks 0, 2, 4 and 6 and the dimensions spanned by the $x$ at each such rank distinguish the 12 representatives.
* To count each stabilizer, fix a source basis one element at a time. With an initial part fixed pointwise, try every image of the next basis element and test extension to a full invertible map. At every step compare the ranks on the spanned vectors, zero versus nonzero contractions $T(x,y,\cdot)$, and all triples of chosen basis elements. These are necessary conditions, and the last test on a full basis is sufficient. The correspondence on spans is constructed by XOR. Each retained map is checked explicitly.
* The product of the possible image counts down this chain is the stabilizer order. Dividing $\prod_{i=0}^6(128-2^i)$ by each order and adding gives exactly **34,359,738,368**, exhausting all tensors. One map per image at each level together with the stabilizer of that level generates the whole group by coset decomposition.

For each fixed cubic representative, a translation by $h$ changes the off-diagonal quadratic coefficients by the bilinear form $T(h,\cdot,\cdot)$. Work modulo the span of these changes. A tensor symmetry $g$ acts on the remaining quadratic coefficients by pulling back the quadratic and adding the quadratic part induced by the pullback of the cubic. The coefficient of $x_i x_j$ is computed by the four values at $0,e_i,e_j,e_i+e_j$. The resulting affine transformations are used to visit every quadratic orbit in the quotient. When the cubic vanishes, every alternating quadratic polar form has an ordinary symplectic block basis, so the four possible ranks suffice.

All linear terms and both constants remain free. For the current polynomial $f$ before adding these terms, the Walsh coefficient at $a$ is $\sum_x(-1)^{f(x)+a\cdot x}$. Weight 56 is possible exactly when this coefficient is $16$ or $-16$, with the constant fixed accordingly. This gives 4,465 support records. They need only cover every orbit. Repetition is harmless.

[scout7.cpp](src/scout7.cpp) tests the inside and outside origins, using the moment-derived conditions, multiplicities and the necessary triple threshold. [center7.cpp](src/center7.cpp) translates each candidate origin to zero. It merges only after an explicit invertible linear map matching the full centered point set is found. Hashes are used to select comparisons. A bounded comparison that times out keeps the record. Thus there is no assumption that every equivalence has been recognized.

| Origin | Before centered comparisons | After score and section bounds | Retained for rank tests | Final search inputs |
|---|---:|---:|---:|---:|
| Inside, 55 inputs | 30,787 | 30,787 | 4,022 | 4,022 |
| Outside, 56 inputs | 16,301 | 9,095 | 179 | 170 |

The inside count begins after the 121,624 eligible marks have been reduced by verified affine symmetries. The outside count begins after imposing at least 236 triples.

## 3. Exact primary-score comparison

For 56 distinct nonzero syndrome labels, write $H_w$ for the number of weight-$w$ stabilizer words. The coefficient $K_t(w)$ of $x^t$ in $(1-x)^w(1+x)^{56-w}$ is the signed count of weight-$t$ patterns against that word. Hence

$$
N_t=2^{-r}\sum_w H_w K_t(w)
$$

counts weight-$t$ accepted errors. Differentiating the generating polynomial gives $K_0=1$, $K_1=56-2w$ and

$$
tK_t=(56-2w)K_{t-1}-(58-t)K_{t-2}.
$$

[compare.hpp](src/compare.hpp) uses these exact recurrences. To compare with the witness it processes $N_t-N_t^\star$ in order, multiplying the accumulated difference by 999 at each step before adding the next term. The final difference is $1000^{56}(A-A^\star)$. If an intermediate absolute value exceeds $2^{56}$, the sign is fixed since each subsequent coefficient difference is at most $2^{56}$. Signed 64-bit arithmetic suffices for the recurrence since $|K_t|\le\binom{56}{28}$. The larger sums and the truncated running comparison use signed 128-bit arithmetic. The witness stabilizer enumerator used here is separately checked in [check.py](check.py).

## 4. Complete logical-space search

[filtered.hpp](src/filtered.hpp) searches for subspaces simultaneously isotropic for the alternating forms $\beta_s$. The input basis consists of physical representative rows. On the inside branch the target in $Q$ has dimension eight. On the outside branch the all-ones class $j$ pairs to zero with every row under every $\beta_s$, so we may work modulo $j$.

There are two outside cases. If $j\in E$, the image has dimension seven. If $j\notin E$, it has dimension eight, and adjoining $j$ to the original space gives a nine-dimensional space with dot rank eight. In the latter case $j$ plus the sum of the eight original logical rows is in the radical of the whole output tensor. Indeed contraction with $j$ and contraction with that sum both give the ordinary dot product on logical rows. Products with one or two further copies of $j$ give the same equality, since the original logical rows are odd and 56 and eight are both even. These two cases exhaust the possibilities.

Here is the recursion. Suppose the remaining ambient space has dimension $d$ and the outstanding target dimension is $k$. Reject if $d<k$. If any linear combination $A$ of the alternating forms has rank greater than $2(d-k)$, reject. Among forms of even rank $2h<2k$ use one giving a small search, allowing the zero form. The desired space intersects $\operatorname{rad} A$ in dimension at least $k-h$, because its image in the nondegenerate $2h$-dimensional quotient has dimension at most $h$. Inside that radical take any subspace of dimension

$$
d-k-h+1.
$$

Its intersection with the desired space is nonzero by the dimension formula. Try every nonzero $v$ in this smaller subspace. For each, intersect the kernels of $\beta_s(v,\cdot)$ for a stabilizer basis, then quotient by $\langle v\rangle$. The code chooses representatives by setting one coordinate where $v$ equals one to zero. Restrict all forms to this common complement and recurse with $k-1$. Every possible space is represented along at least one branch. Different branches can reach the same answer.

The [additional tests](src/tensorcheck.hpp) are necessary even on partial branches. Let $F$ be the rows already chosen, including $j$ in the outside branch, and $W$ their span together with the remaining possibilities. In a valid completion the current rows have at most the permitted radical dimension in their pairing with $W$. That allowance is one in the nine-dimensional outside case and zero otherwise. The ordinary dot form on $W$ must have rank at least eight. So must the pairing with $1+s$ for every stabilizer $s$. Checking only some of these conditions on larger intermediate spaces weakens pruning without affecting coverage.

## 5. Recognizing the output and all tie-breaks

For an inside completion, adjust the eight rows by adding the 56-site all-ones row as needed to make them zero at the marked site. Then add the physical all-ones row, also zero at the mark. The resulting nine physical directions must support nine T outputs. In an outside completion simply adjoin $j$ to the seven or eight selected representatives.

On the span of these rows the physical trilinear form is $\tau(u,v,w)=\sum_i u_i v_i w_i$. A direction in the dot radical must annihilate the whole tensor when the target is T gates with that one redundant direction. The checker explicitly tests this. For a primitive coordinate $v$ of a diagonal T tensor one has

$$
\langle v,v\rangle=1,\qquad
\tau(v,x,y)=\langle v,x\rangle\langle v,y\rangle
$$

for all $x,y$. Conversely, in a genuine T basis this identity forces at most one nonzero coordinate modulo the radical, by taking two different basis vectors for $x,y$. Thus all primitives are found by testing all vectors of the small span, and one must obtain a basis modulo the radical. The checker also verifies the original odd weights and even pair and triple conditions on the selected primitives. A surviving redundant direction would require checking all lifts for the conditional-error tie-break. No such branch survives.

The seven-coordinate inside branch reaches no solution. The outside search covers 170 inputs with both dimensions, giving 340 runs. It returns 16 hits, all with eight independent logical directions and no redundant direction. Every hit has the same seven-row stabilizer space as the [witness](witness.json). [check.py](check.py) normalizes the primitive rows modulo that space, verifies the 16 distinct sets, and re-evaluates all of them by full integer error propagation. Each has exactly the same acceptance, joint error, input count and total rank. Adding stabilizer rows to a logical row has no effect on the logical sum of an accepted error. Permutations of sites, invertible changes of stabilizer basis and permutations of the logical outputs also preserve both probabilities.

[exhaust.cpp](src/exhaust.cpp) runs the same inside argument on surviving rank-eight projections. All 55-input cases fail. Together with the [projection comparison](supports.md), this proves the complete four-field optimum.
