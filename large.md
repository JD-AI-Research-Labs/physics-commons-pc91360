# Large mean spacing without a lower bound on the individual gaps

Consider a stack of unit square lattices in parallel planes that repeats vertically, possibly up to a common horizontal shift. The translations and orientations in one repeat are arbitrary. No common horizontal period is needed, since the finite-phase means exist as in [the horizontal lemma](horizontal.md). Write $h_i>0$ for successive gaps, $H$ for their mean over a period, $M$ for the horizontal spatial mean, and $E$ for the mean squared distance to the stack. The volume per site is $H$.

**Claim.** With no restriction on the individual gaps,

* for $H\ge4/5$ one has the sharp fixed-mean bound
$$
 E\ \ge\ 1/6+H^2/12-1/(96H^2).
$$
Equality requires the centered stack at spacing $H$, up to isometry.
* for $H\ge19/25$ one has $E/(3H^{2/3})>19/(192\sqrt[3]{2})$.

The vertical estimate and the tangent for single layers are from L. Eriksson, *Sharp quantization and a shear transition in stacks of square lattices*, [Lemma 2 and §4](https://airr.science/papers/ARR-2026-4SQZXZPTCA8TSR8N/ARR-2026-4SQZXZPTCA8TSR8N-v1.pdf). The new step here replaces a cluster of close layers by one common auxiliary horizontal cost and distributes its internal surplus over the incident external gaps.

## The vertical estimate

Let $a_i$ be the squared horizontal distance to layer $i$. For correspondingly repeating auxiliary costs $0\le b_i\le a_i$ one has
$$
 HE\ \ge\ \operatorname{avg}_i\left[
 h_i^3/12+h_i M(b_i+b_{i+1})/2-M[(b_i-b_{i+1})^2]/(4h_i)\right],
$$
where the average is over all gaps of a period. The costs may depend on several layers. Indeed, start on each vertical line at the layer nearest in height and use its parabola $(z-z_i)^2+b_i$. To reach the minimum one cannot gain more than the sum of all positive drops across consecutive edges going away from this layer, on both sides. For each edge those drops form a triangle between the midpoint of the heights and the crossing of the two parabolas. Its area is $(b_i-b_{i+1})^2/(4h_i)$. Integration of the starting parabola and summation of the triangle areas over a period give the estimate. A common horizontal shift on repeating a period does not affect the mean.

## Cluster costs

Fix $a=1/8$. Join across every gap $h<a$. The argument for the supporting line needs only $H>a$, so at least one gap per period separates clusters. A cluster of $m$ layers uses a single field $b$ for all its layers. For $m=1$ use the original field. For $m\ge2$ use
$$
 c_m=7/(22m),\qquad b=\min(c_m,a_1,\ldots,a_m)
$$
with indices local to that cluster. Put $B_1=1/6$ and $B_m=c_m/2$ for $m\ge2$. Then $Mb\ge B_m$. Indeed, each layer covers at most a fraction $\pi s$ at squared distance below $s$, so $Mb\ge c_m-m\pi c_m^2/2\ge c_m/2$ by $\pi<22/7$.

Put $D_1=1/24$ and $D_m=13/360$ for $m\ge2$. On an external edge between clusters of sizes $m,n$ the two fields satisfy
$$
 M[(b-b')^2]\ \le\ (D_m+D_n)/2 .
$$
For two singletons this is the unclipped square comparison. For parallel grid axes the two independent coordinate contributions are $r^2(1-r)^2/3$ for the two shifts $r$ modulo one, by integrating the squared difference of the one-dimensional squared distances. Each is at most $1/48$, with equality only at $r=1/2$. For distinct grid orientations modulo square symmetry, any pair consisting of one coordinate from each frame is jointly uniform modulo one under the horizontal mean, since the two linear forms are linearly independent. Thus the mean squared difference is twice the variance, $1/45$. For two nonsingletons the bound follows from $(7/44)^2<13/360$.

For a singleton field $u$ and a cluster field $b$ with cap $c=c_m$, use $M[u^2]=7/180$ by square integration and
$$
 M[b^2-2ub]\le -cMb+2cM[(c-u)_+]
 \le -c^2/2+\pi c^3\le0 .
$$
Here $M[(c-u)_+]=\pi c^2/2$ since $c\le7/44<1/4$. This proves the mixed bound because $(D_1+D_m)/2=7/180$.

## Combining the internal and external gaps

For any $T\ge4/5$ put
$$
 A=T^2/4+1/6+1/(96T^2),\qquad I=T^3/6+1/(48T).
$$
We compare the vertical estimate to $Ah-I$ per gap. Each internal gap in a cluster of size $m$ contributes a surplus at least $I-a(A-B_m)$ because the two fields coincide. Each exterior gap $h$ contributes a surplus at least the average of $h^3/12+(B_j-A)h-D_j/(4h)+I$ over its two endpoint cluster sizes $j$. Divide the internal surplus of each cluster equally between its two ends, including both ends if there is just one cluster per period. It suffices to prove, for $h\ge a$,
$$
 P_m(T,h)=h^3/12+(B_m-A)h-D_m/(4h)+mI-(m-1)a(A-B_m)\ \ge0 .
$$
For $m=1$ the expression equals
$$
 \frac{(h-T)^2}{12hT^2}\left(T^2 h(h+2T)-1/8\right).
$$
The bracket is at least $13/1000$, with the minimum at $T=4/5,\ h=a$.

For $m\ge2$, first set $T=4/5$, so $A=13169/38400$ and $I=891/8000$. For $m=2$, direct substitution yields
$$
 P_2(T,a)>0.08,\quad P_2(T,4/5)>0.01,\quad
 \partial_hP_2(T,4/5)<0 .
$$
On $[a,4/5]$ the second derivative $h/2-D_2/(2h^3)$ is increasing. Hence the first derivative, negative at the right endpoint, can only change sign from positive to negative there, and the minimum is at an endpoint. For $h\ge4/5$ the second derivative is greater than $1/3$. At $h=1$ the value exceeds $7/10000$ and the derivative has magnitude less than $1/200$. The quadratic lower Taylor bound is therefore positive throughout.

On $[a,3/2]$, $P_3-P_2$ is decreasing and at $3/2$ equals $16409/512000>0$. For $m\ge4$ replacing $B_m$ by zero gives a lower bound increasing in $m$ since $I-aA>0$. At $m=4$ this lower bound exceeds $P_2$ by at least $2(I-aA)-B_2(3/2+a)=65497/8448000>0$. For $h\ge3/2$ all $P_m$ increase with $h$ at $T=4/5$.

Finally $I'=TA'$ and $A'>0$. For fixed $h$ the minimum in $T\ge4/5$ occurs at the left endpoint or at $h=mT-(m-1)a$. Along the latter curve the derivative with respect to $T$ equals $m\partial_hP_m>0$. Indeed $h\ge2T-a$ and
$$
 (2T-a)^2/4-A=3T^2/4-aT+a^2/4-1/6-1/(96T^2)>0
$$
by evaluation at $4/5$ and monotonicity. This proves strict positivity for nonsingletons.

## Conclusion

We obtain $HE\ge AH-I$ for every $T\ge4/5$. For $H\ge4/5$ take $T=H$ to obtain the fixed-mean bound. Equality forces all clusters to be singletons, all gaps to equal $H$, and every shift to be centered in the common grid frame. Conversely in this stack each consecutive crossing lies between the two adjacent heights since $|a_i-a_{i+1}|\le1/2<H^2$. The ordered crossings make the vertical estimate exact. The fixed-mean lower bound divided by $3H^{2/3}$ increases for $H\ge4/5$ by differentiation.

For $19/25\le H\le4/5$ use $T=4/5$. The function $AH-I-(19/128)H(2H)^{2/3}$ is concave and positive at both endpoints. Indeed $(AH-I)^3-4(19/128)^3H^5$ there equals $7335636306371/884736000000000000$ and $4668270767/110592000000000$, respectively. This proves the normalized assertion throughout.
