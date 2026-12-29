# Two extensions of the square-layer comparison

Work in units of the common horizontal mesh. At successive heights $z_i$, place arbitrary translates and rotations of the square lattice, with gaps $h_i=z_{i+1}-z_i>0$. First suppose the pattern repeats after finitely many layers, possibly up to a common horizontal shift. The horizontal grids need not have common periods. Use the horizontal spatial mean $M$ followed by vertical averaging over a period. Write $E$ for the mean squared distance to the set, and $H$ for the mean gap. The volume per point is $H$, so the normalized cost is $E/(3H^{2/3})$. In a cubic periodic motif this agrees by scaling with the quantity in [PC-91360](https://github.com/OpenRSI-Foundation/physics-commons/issues/13202). Below we also treat nonrepeating layers.

Set $C=(19/128)2^{2/3}$ and $p_i=h_{i-1}h_i$. We prove

1. If all $p_i\ge49/625$, then $E\ge CH^{2/3}$, with no further mean-gap hypothesis. Periodic equality is exactly BCC.
2. The same bound holds under each alternative in the following table, requiring both conditions in a row. The last two rows allow arbitrarily small adjacent gaps with no product condition.

| Minimum mean $H$ | Minimum of every $p_i$ | Further conclusion |
|---|---|---|
| $21/50$ | $49/625$ | sharp fixed-mean bound |
| $1/2$ | $1/16$ | sharp fixed-mean bound |
| $3/5$ | $51/1000$ | sharp fixed-mean bound |
| $7/10$ | $43/1000$ | sharp fixed-mean bound |
| $3/4$ | $39/1000$ | sharp fixed-mean bound |
| $19/25$ | none | strict BCC inequality |
| $4/5$ | none | sharp fixed-mean bound |

The sharp fixed-mean bound in this table is $E\ge B(H)$, where
$$
 B(h)=\begin{cases}
 (2h^6-4h^4+4h^2+1)/12 & h^2\le 1/2,\\
 1/6+h^2/12-1/(96h^2) & h^2\ge 1/2 .
 \end{cases}
$$
In the repeating case equality at fixed mean in any row asserting that bound requires constant gaps and centered offsets in one common square frame, up to isometry. The centered offset is $(1/2,1/2)$ modulo the grid. At $H=1/2$ this gives $E=19/128$ and normalized cost $19/(192\sqrt[3]2)$.

We use the vertical comparison and centered-stack calculation of [L. Eriksson, Theorem 1 and Lemma 2](https://airr.science/papers/ARR-2026-4SQZXZPTCA8TSR8N/ARR-2026-4SQZXZPTCA8TSR8N-v1.pdf). The new parts are a clip depending on the two gaps at each layer, control of the cross moment for unequal clips, and a separate treatment of clusters of close layers.

## From edges to pairs of incident gaps

Let $a_i$ be the squared horizontal distance on layer $i$. For auxiliary costs $0\le b_i\le a_i$ the vertical estimate, derived also in [the cluster proof](large.md), is
$$
 HE\ge \operatorname{avg}_i\left[\frac{h_i^3}{12}
 +\frac{h_i}{2}M(b_i+b_{i+1})-\frac{M[(b_i-b_{i+1})^2]}{4h_i}\right].
$$
Here and below the average is per layer. For the product conditions choose the clipped cost of [the horizontal lemma](horizontal.md) in each layer's own frame, with
$$
 k_i=\min(1/2,\max(13/100,p_i)),\qquad d_i=1/2-k_i.
$$
This ensures $0\le d_i\le37/100$. By the lemma the last numerator is at most $(V_{d_i}+V_{d_{i+1}})/2$. Assign half of each cubic term and each layer's own mean and variance terms to that layer. For its adjacent gaps $a,b$ write $h=(a+b)/2$, $p=ab$, $d=1/2-k(p)$. Its contribution is at least
$$
 \frac{a^3+b^3}{24}+\frac{a+b}{2} B_d-\frac{1/a+1/b}{8} V_d
 =h\big(h^2/3+K(p)\big),\qquad
 K(p)=B_d-\frac{V_d}{4p}-\frac p4 .
$$
Here $B_d=1/6-2d^3/3$ denotes a horizontal mean, distinct from the function $B(h)$.

For $p\ge13/100$, $K$ decreases strictly. In the unclamped middle region differentiation of $B_d$ and $V_d$ with respect to $k$ gives $2d^2$ and $8kd^2$, cancelling in the derivative of $K$. Thus $K'(p)=(V_d/p^2-1)/4$. The clipped difference lies in $[-k,k]$ and is strictly within that interval on a set of positive area. The formula for $K'$ also holds above $1/2$ since the clip is then fixed. As $p\le h^2$, the contribution is at least $h B(h)$ by substitution, strictly greater if $a\ne b$.

The same centered calculation with clip $k=\min(h^2,1/2)$ gives the actual cost $B(h)$ for constant spacing and centered offsets. The direct triangle integrals for a centered pair are valid through $d=1/2$. Only the comparison of arbitrary frames uses $d\le37/100$. Consecutive crossings lie between adjacent heights since the clipped costs differ by at most $h^2$. The vertical comparison is then exact. Wherever the clipping reduces a cost, both neighbors have clipped cost exactly $h^2$ lower, so the changed parabola is minimal only over a vertical interval of length zero.

## Normalized comparison

Put $g(h)=h B(h)$. The function $B(h)/h^{2/3}$ has its unique minimum at $h=1/2$. In fact, for $F(x)=B(\sqrt x)$, $3xF'(x)-F(x)$ is $(2x-1)^2(4x-1)/12$ below $x=1/2$ and $(2x-1)^2/(24x)$ above it. Hence $g(h)\ge Ch^{5/3}$.

On $49/625\le p\le13/100$ the clipping is constant, and $K$ is concave. Its two endpoint values are $89691373/1176000000$ and $468397/6000000$. Both are strictly above $2C^{3/2}/3$ by squaring. This is the maximum of $Ch^{2/3}-h^2/3$ for $h>0$. Thus the contribution on this entire interval strictly exceeds $Ch^{5/3}$. Now average and use convexity of $h^{5/3}$. The incident half-sums have mean $H$. This proves the first assertion. Periodic equality forces $a=b=h=1/2$ at every layer and equality in the horizontal lemma on every edge.

## Supporting lines for specified means

The function $g$ is strictly convex. Its second derivatives in the two ranges are $h(21h^4-20h^2+6)/3$ and $h/2-1/(48h^3)$, positive on their respective open ranges, with matching first derivatives at the join. For $T\ge21/50$ use $k=\min(T^2,1/2),\ d=1/2-k$ and write
$$
 A=g'(T)=T^2/4+B_d+V_d/(4T^2),\qquad I=TA-g(T)=T^3/6+V_d/(2T).
$$
The line $Ah-I$ supports $g$. On $p\in[p_0,13/100]$, it suffices to check
$$
 K(p)>A-(3I/2)^{2/3}.
$$
Indeed the right side is the maximum over $h>0$ of $A-I/h-h^2/3$. It decreases with $T$ since $I'=TA'$ and $I<2T^3/3$ by $V_d<T^4$. At each of the first five starting means in the table [check.py](check.py) verifies the inequality at both product endpoints by cubing. Concavity of $K$ covers the interval. Thus the average is at least $AH-I$ for **every** $T$ above the listed minimum with the given product constraint. Taking $T=H$ proves the fixed-mean assertion. Equality follows from strict convexity, the strict bound for small products and strict decrease of $K$ for larger products, followed by the horizontal lemma.

The two remaining rows follow from [a separate cluster argument](large.md). There we use a common auxiliary cost for a whole group of layers, so an arbitrarily short gap inside the group entails no inverse-gap penalty.

## Extension to nonrepeating stacks

Let the increasing heights be indexed by all integers, tend to infinity in both directions in absolute value, and satisfy $z_0=0$ and $z_n/n\to H\in(0,\infty)$ as $n\to\infty$. Define $E$ by taking the lower limit of the horizontally averaged vertical mean on $[0,z_n]$. For any bounded vertical interval, only finitely many layers can contribute, and the horizontal mean exists by uniform approximation of continuous functions of the grid phases. We claim the same lower bounds, without asserting a rigidity statement here.

Take a finite stretch of layers from 0 to $n$ and repeat it vertically with closing gap 1. In a product case, omit the first or last layer if necessary so that the retained first and last internal gaps are at least the required product threshold $p_0$. Omitting one layer at the affected end suffices since the next gap then exceeds 1. This preserves the product condition across the join. The largest of the first $n$ gaps is $o(n)$, since $h_j/j\to0$. Thus the repeated pattern has length $z_n+o(n)$ and mean gap tending to $H$.

On the retained slab the original and the repeated stacks can only differ in cost by at most $1/2$, because the nearest horizontal grid at the nearest retained height has squared horizontal cost at most $1/2$ and the nearest height is shared. Moreover outside layers cannot help where one can find a retained layer between the evaluation height and each boundary at least one unit from that boundary. The squared vertical advantage over an outside layer is then at least one. The total exceptional length is at most $2(1+\max_i h_i)$ using the retained gaps, hence $o(n)$. The closing gap has bounded integrated cost. The omitted original portions have nonnegative cost. Passing to the lower limit proves the normalized bound in the first case. For the fixed-mean results, pass to the limit in the support inequality with $T=H$ held fixed. The cluster support estimate only needs the finite mean to exceed $1/8$ for forming clusters and works for any $T\ge4/5$. Use $T=4/5$ on the strict row up to $H=4/5$. This also covers boundary means, without any uniform positive lower bound on the gaps.
