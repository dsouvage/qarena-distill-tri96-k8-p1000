# Eight-output T-state distillation at one error per thousand

**QArena distill / tri96-k8-p1000 · @dsouvage · 30 December 2026**

The [56-input construction #51](https://qarena.ai/b/distill/s/51) attains the full ordered optimum under the [QArena verifier](https://qarena.ai/b/distill/verifier). Its cost is about **7.403389412231** inputs per accepted output, joint conditional error about **2.43624748343 × 10⁻⁷**, length 56 and rank 15. The witness improves the primary score of [baseline #4](https://qarena.ai/b/distill/s/4), which has cost about 7.403389531396. The baseline has lower joint error. Both satisfy the ceiling, so the cost comparison decides between them.

The proof combines the published shorter-length classification of [Wills, Jain and Singh](https://arxiv.org/pdf/2609.30860v2) with a new computer-assisted analysis at lengths **55 and 56**. The [support enumeration](supports.md), [logical-space proof](logical.md) and [offline replay](README.md) are parts of the proof. The complete census is implemented in integer programs. The written mathematical reductions and the programs have the ordinary trust assumptions of a computer-assisted proof.

## 1. Exact attainment

Write $G=(L,S)$ for the matrix with eight logical rows $L$ followed by the stabilizer rows $S$. For a binary error $e$, acceptance means $Se=0$ and joint success means $Ge=0$. Write $A$ and $B$ for their probabilities. The objective is the lexicographically ordered tuple

$$
\left(\frac{n}{8A},\,1-\frac BA,\,n,\,\operatorname{rank}G\right).
$$

The instance allows $1\le n\le96$, total rank at most 24, $p=1/1000$ and conditional error at most $10^{-6}$. Its nominal minimum distance is one. The distance-three condition used below is a consequence of the error ceiling.

The [matrix](witness.json) has seven stabilizer rows. The verifier checks independence, odd logical weights, even stabilizer weights, and even overlaps of every distinct pair and triple. The stabilizer columns are distinct and nonzero. For $z=499/500$ the exact acceptance is

$$
128A=1+12z^{22}+4z^{24}+12z^{26}+48z^{28}+36z^{30}+11z^{32}+4z^{34}.
$$

Each nonzero stabilizer syndrome character has expectation $z^w$ where $w$ is the weight of its row combination. Averaging all characters gives this identity and gives $B$ by using all 15 rows. The [exact score](score.json) uses the verifier's hexadecimal fractions. The [independent checker](check.py) also starts with unit mass at zero in 15 binary coordinates. A column $c$ updates the mass by $M'(x)=999M(x)+M(x+c)$. After 56 steps the total is $1000^{56}$. Summing over zero stabilizer syndrome and then over the all-zero syndrome separately gives the same $A,B$. Exactly 240 triples and 2,946 quadruples are accepted. All 240 triples are harmful.

## 2. Reduction to distinct nonzero syndromes

If a harmful accepted error $e$ of weight one or two exists, pair each accepted pattern $x$ with $x+e$. At least one member of every pair is harmful, and their probabilities have ratio at most $999^2$ in either direction. The conditional harmful fraction is therefore at least $1/(1+999^2)=1/998002>10^{-6}$. Thus a zero stabilizer column can carry only a zero logical column. Equal stabilizer columns must carry equal logical columns.

Discard zero columns and delete identical pairs until every remaining stabilizer column is distinct and nonzero. These operations preserve all required parity moments. Keep a basis of the stabilizer rows, preserving equalities and zeros of syndrome labels, and keep every logical row. Their identity dot-product matrix and orthogonality to the stabilizers ensure independence modulo the stabilizers. There are remaining columns since the logical rows are odd, so at least one stabilizer survives.

Acceptance cannot decrease. In the stabilizer character average, deleting identical pairs removes either zero or two positions from every row weight. Removing dependent stabilizers merely removes uniform multiplicities. A strictly shorter reduced matrix consequently has strictly smaller cost. The shorter-length exclusion below uses only the distance consequence, without assuming that deletion improves conditional error.

At reduced length $t\ge57$, all weight-one errors are rejected, so

$$
A\le1-\frac{57}{1000}\left(\frac{999}{1000}\right)^{95}.
$$

Even length 57 at that upper bound has cost strictly above the witness. For length 56, distinct nonzero syndrome labels alone imply the error ceiling. After choosing $j-1$ positions, at most one last position completes a zero-syndrome $j$-set. Each completion is counted $j$ times. Thus the number $N_j$ of accepted weight-$j$ patterns is at most $\lfloor\binom{56}{j-1}/j\rfloor$. Dividing by the probability of the clean event bounds the conditional error by

$$
\sum_{j=3}^{56} \frac{\left\lfloor\binom{56}{j-1}/j\right\rfloor}{999^j}<10^{-6}.
$$

At this length projecting out a syndrome direction absent from all pair differences and absent from the label set preserves simplicity and strictly increases acceptance. Indeed every syndrome occurs as the sum of some subset because the stabilizers have full row rank. The discarded direction has positive probability. If it is itself a label, first add a multiple of the discarded stabilizer to each logical row to zero its logical column, then remove that site. The resulting length is 55. These row changes preserve the verifier moments by trilinearity and the zero moments involving stabilizers.

## 3. The published shorter-length input

We need only the following two bounds on the rank of the binary dot product of logical rows in any generalized distance-three protocol.

| Length at most | Maximum required upper bound on logical dot rank |
|---:|---:|
| 54 | 6 |
| 50 | 5 |

These follow from [Wills, Jain and Singh, version 2, Table II, pp. 15–17](https://arxiv.org/pdf/2609.30860v2#page=15). To see how the table applies, their symmetric trilinear output tensor is the sum of coordinate products $\tau(x,y,z)$. Its repeated-argument matrix $\tau(x,x,y)$ is the dot product. Under changes of basis its rank is invariant. In their representative gates a T contributes a diagonal one, a CS contributes two symmetric off-diagonal ones, and a CCZ contributes nothing to this matrix. The two seven-output representatives have ranks four and two. There are no higher-output classes in range. The two six-output classes with dot rank six both first appear at length 52. One is six T gates and the other has two T factors and two disjoint CS pairs in its repeated-argument matrix. The [checker](check.py) computes these ranks directly from all 74 matrices of the [published two-objective frontier](data/pareto_frontier.json). Smaller output counts bound their own rank. A nonminimal representative cannot evade a length bound at fixed output class and distance, since a Pareto-dominating protocol has no larger length.

For clarity, when a projected logical map loses rank, discard directions in the radical of the restricted trilinear form by taking a complement to that radical. Such directions are also in the dot radical, so this preserves the dot rank. On the complement the projected rows are independent modulo stabilizers. Any dependence would give a direction annihilating the entire trilinear form. This puts the construction within the generalized formulation in [Supplemental equations S12–S16](https://arxiv.org/pdf/2609.30860v2#page=9). Thus these bounds apply even when some logical combinations become redundant in a projection.

The original reduced matrix has logical dot rank eight. This excludes $t\le54$.

## 4. A hypothetical 55-input matrix

Suppose such a reduced matrix exists. Write $r$ for its number of independent stabilizers, initially between one and sixteen. In this argument choose the smallest such $r$ among the simple 55-input matrices satisfying the moments. Append a ninth logical row equal to the all-ones word plus the other eight logical rows. It is odd and orthogonal to every earlier row. Its triple overlap with two distinct earlier rows is zero by the pair and triple equations. Therefore the nine logical rows have identity Gram matrix, with their sum the all-ones word. This is an auxiliary construction for the proof. No nine-output submission or rank allowance is being assumed.

Adjoin the zero label to the 55 distinct nonzero stabilizer labels, giving $X\subseteq\mathbb F_2^r$ of size 56 with the origin in $X$. Its affine span is full. The indicator sums of all monomials through degree three on $X$ vanish modulo two. We call such a set a unital support. Write $d_v$ for the number of unordered pairs in $X$ with nonzero difference $v$. There are 1,540 pairs in total.

For every $v\ne0$ we have

$$
d_v\ge2,\qquad d_v\ge4\quad\text{if }v\in X.
$$

Here is a proof covering every row rank.

* If $d_v=0$, projecting labels modulo $v$ keeps the physical labels distinct and nonzero and loses a stabilizer, contradicting minimality.
* If $v\notin X$ and $d_v=1$, identify the sole pair under the projection. Restrict the nine-dimensional logical coefficient space to combinations giving equal values on that pair, losing at most one dimension. The pair can be deleted without changing any moments of the restricted rows. The dot rank drops by at most two, so the resulting length 53 protocol has dot rank at least seven, contrary to Section 3.
* If $v\in X$, the pair $(0,v)$ is one of the $d_v$ pairs. Zero the physical logical column at $v$ by adding a suitable stabilizer to each logical row. After projecting, delete that column and restrict the logical coefficients so the other $d_v-1$ pairs agree. For $d_v\le2$ the restricted dimension is at least eight and the dot rank at least seven at length at most 54. For $d_v=3$ the new length is 50. Each of the two possible equality conditions is represented by an odd nine-bit vector. Indeed before the changes each physical column had odd logical weight. For a pair $x,x+v$ the mismatch after the changes is the sum of the three old logical labels at $x,x+v,v$. If their two mismatch vectors span $H$ of dimension two, the dot form on $H$ has rank at least one. Its orthogonal complement therefore has dimension seven and radical dimension at most one, hence dot rank at least six. A smaller $H$ gives an even stronger bound. This contradicts Section 3 at length 50.

Here restricting by a codimension-$b$ subspace loses at most $2b$ in dot rank by deleting rows and columns in an adapted basis. All projected syndrome labels remaining after pair deletion are distinct and nonzero. Taking a row basis if necessary preserves that property.

In particular $2(2^r-1)\le1540$, so $r\le9$. The length-56 unital support has $r\ge7$ as shown in [the support argument](supports.md). The complete exclusions at $r=7,8,9$ are given there and in [the logical-space argument](logical.md). There is no reduced 55-input matrix.

## 5. The remaining 56-input comparison

For a simple 56-input competitor, let $X$ be the stabilizer labels themselves. This time $0\notin X$. The affine span is full since a constant-one linear character on the labels would put the all-ones row in the stabilizers, contradicting the odd logical weights. Again $X$ is a unital support. If a better score is possible, Section 2 allows us to project until $d_v\ge1$ for all nonzero directions. The case of a missing difference that is itself a label has already been excluded at length 55.

A competitor with at most 235 accepted triples has strictly worse primary score. Its acceptance times $1000^{56}$ is at most

$$
999^{56}+235\cdot999^{53}
 +\sum_{j=4}^{56}\left\lfloor\binom{56}{j-1}/j\right\rfloor999^{56-j},
$$

which is strictly below $999^{56}+240\cdot999^{53}+2946\cdot999^{52}$ from the witness. The [checker](check.py) evaluates these inequalities in integers. Each zero-syndrome triple contributes exactly three pairs whose difference belongs to $X$. Thus a potential competitor needs

$$
\sum_{v\in X} d_v = 3N_3\ge708.
$$

At $r\ge10$, covering all nonzero directions outside $X$ leaves at most $1540-(2^{10}-1-56)=573$ pairs for this sum. Only $r=7,8,9$ remain. The [projection calculations](supports.md) exclude competitive acceptance at ranks eight and nine. At rank seven the [logical-space calculation](logical.md) gives 16 distinct logical spaces after reduction by the specified symmetries. Every surviving space has exactly the witness's full score, including conditional error. All score comparisons in the search use exact integers.

It follows that no allowable length or rank can improve the lexicographic objective. [Submission #51](https://qarena.ai/b/distill/s/51) attains the optimum.

## Credit

The stabilizer-support and compatible-logical-row approach comes from [Wills, Jain and Singh](https://arxiv.org/abs/2609.30860v2). Their shorter-length results and [Adam Wills's catalogue](https://doi.org/10.6084/m9.figshare.33717319.v1) are cited inputs. The witness was generated by a separate enumeration of seven-variable cubic supports and their logical spaces. The earlier QArena #4 was the comparison benchmark. OpenAI Codex assisted with the derivation, implementation, verification and writing.
