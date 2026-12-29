# Unequal clipping on neighboring square grids

Let $a$ be squared distance to the unit square lattice, $e=(1/2,1/2)$ and $a_*(x)=a(x-e)$. Parameterize a clipped horizontal cost as in [Eriksson, §3](https://airr.science/papers/ARR-2026-4SQZXZPTCA8TSR8N/ARR-2026-4SQZXZPTCA8TSR8N-v1.pdf) by
$$
 b_d=\min(a,a_*+k)=a-\lambda_d,\qquad
 \lambda_d(e+y)=(d-|y_1|-|y_2|)_+,\quad k=1/2-d.
$$
Use centered torus coordinates for $y$. For $0\le d\le D=37/100$ put
$$
 m_d=2d^3/3,\quad B_d=1/6-m_d,\quad
 V_d=1/24-8kd^3/3-2d^4/3,\quad
 W_d=1/90+(-2/3+d-2d^2/5)m_d+d^4/3-m_d^2 .
$$
These are respectively the mean of the clipping loss, mean clipped cost, mean squared difference from its centered translate, and variance. Indeed the diamond integrals of $\lambda_d,\lambda_d^2,a\lambda_d$ are $m_d,d^4/3,(1/2-d/2+d^2/5)m_d$, by integrating on each of four triangles. The unclipped variance is $1/90$. The difference $a-a_*$ has second moment $1/24$ and clipping truncates it to $[-k,k]$, reducing the moment by twice $2km_d+d^4/3$.

**Lemma.** For two arbitrary translates and rotations of the grids with parameters $d,f\in[0,D]$, their clipped costs satisfy
$$
 M(b_d-b_f')^2\ \le\ (V_d+V_f)/2 .
$$
Here $M$ averages the entire squared difference over the horizontal plane. Equality holds precisely for equal lattice orientations modulo square symmetry and centered relative offset. This allows different clips and goes beyond the common clipping range $d\le9/25$ in the cited Lemma 3.

## Equal orientations

Use coordinates in the common frame. At centered offset the two loss diamonds have disjoint interiors. Relative to the unclipped case their effects on the squared difference are additive, giving exactly the average of $V_d,V_f$. It suffices to prove the cross moment $M b_d(x)b_f(x-e-u)$ strictly increases from $u=0$.

Write $s=|u_1|,\ t=|u_2|$ using representatives in $[0,1/2]$. Put
$$
 P_d(s)=s^2(1/12-4d^3/3-s^2/6)+(s-1/2+d)_+^4/3,\quad
 F_{df}=(P_d+P_f)/2 .
$$
The change in cross moment equals
$$
 F_{df}(s)+F_{df}(t)+M\lambda_d(x)\lambda_f(x-e-u).
$$
For the unclipped terms, the squared difference of two shifted one-dimensional costs has mean $r^2(1-r)^2/3$ for a shift $0\le r\le1$, by integrating on the two pieces. Thus their product increases by $s^2/12-s^4/6$ in the first coordinate. For a cost paired with a clipping loss, the first-coordinate change is $m_ds^2-(s-k)_+^4/6$. Indeed integrating out the other coordinate gives weight $(d-|y_1|)_+^2$ and the correction for crossing the seam is the integral of $2(v+s-1/2)(d-v)^2$ over $1/2-s\le v\le d$ if nonempty. The other coordinate and the other clipping parameter contribute in the same way.

For each $s$, $P_d(s)$ is nonincreasing in $d$. For $s>0$ the derivative is bounded above by $s^2(-4d^2+16d^3/3)$ using $(s-k)_+^3/s^2\le4d^3$.

### Using the overlap of the two removed parts

We may interchange coordinates to take $s\ge t$. If $\min(d,f)\le0.363$, the exact check below gives $F_{D,0.363}(v)>0$ for $0<v\le1/2$, sufficient by monotonicity. Otherwise, when $s\le0.4$, the same argument applies with $F_{D,D}$ positive through $0.4$.

For larger offsets, choose $w\le\min(d,f)$. Bound the overlap term from below using two tents of height $w$. On lifting the torus integral to the plane, keep the copies with absolute center differences $(1/2-s,1/2-t)$ and $(1/2-s,1/2+t)$. These are distinct translates even at $t=0$. All other contributions are nonnegative. For either copy set
$$
 L=1-s\pm t,\qquad q=(2w-\max(w,L))_+,\qquad
 m=\max(0,\min(1-2s,1-2t,L-w)).
$$
The copy contributes at least $q^4/24+mq^3/12$.

To see this, integrate over level radii $a,b\in[0,w]$ of the two diamonds. In sum and difference coordinates these become squares with area element scaled by $1/2$ on returning to the plane. The larger of the two absolute separations is $L$, the smaller $L'$ satisfies $L-L'\ge\min(1-2s,1-2t)$. The overlap length in a coordinate of separation $l$ is $\max(0,\min(2a,2b,a+b-l))$. It is at least $z=(a+b-\max(w,L))_+$ on both coordinates. When $z>0$ the shorter separation gives at least $z+m$ since $|a-b|\le w$. Integrating $z(z+m)/2$ on the square of radii gives the stated polynomial.

If the smaller clip is at most $0.366$, use $F_{D,0.366}$ and $w=0.363$. Otherwise use $F_{D,D}$ and $w=0.366$. In both cases the sum of the two coordinate terms and the two polynomial lower bounds is positive. The verification in [check.py](check.py) uses only rational arithmetic. It splits each polynomial at its clipping knots and bounds it below by the least degree-four Bernstein coefficient on each interval. For a power coefficient $c_j$ after mapping the interval to $[0,1]$, its contribution to coefficient $i\ge j$ is $c_j\binom ij/\binom4j$, by expanding $(v+(1-v))^{4-j}$. The Bernstein basis is nonnegative and sums to one. The one-variable tests use 100 equal intervals, checking the quadratic factor at zero separately. On rectangles, take the largest $L$ for the lower bound on $q$ and the smallest $L$ and largest $s,t$ for that on $m$. Split the longer side until strict positivity is proved. The two rectangle covers have 7 and 89 leaves. The estimates work even if the rectangle includes $t>s$.

## Different orientations

For lattices that are not aligned, no frequency of squared length 1 or 2 is shared. Indeed the four integer vectors of each such length differ only by quarter turns. Frequencies of the two periodic functions contribute to the covariance only in matching pairs. This follows by uniform approximation with Fejér sums and averaging exponentials on expanding squares. The same approximation proves existence of all horizontal means here, also for continuous functions of finitely many grid phases.

Write $r=2\pi d$. The moduli of the four coefficients at squared length 1, and those of the four at squared length 2, respectively, are
$$
 z_d=\frac{\pi-r+\sin r}{2\pi^3},\qquad
 w_d=\frac{\sin r-r\cos r}{4\pi^3}.
$$
For the first use the coefficient $-1/(2\pi^2)$ of the square and integrate the translated tent with weight $(d-|y_1|)_+^2$. For the diagonal the square contributes zero. The tent is an integral of diamonds of radii $v\in[0,d]$, each contributing $v\sin(2\pi v)/\pi$ in sum and difference coordinates. The displayed expressions are nonnegative in this range.

By Parseval, the remaining variance is $R_d=W_d-4z_d^2-4w_d^2$. The absolute covariance is at most $(R_d+R_f)/2$ by Cauchy–Schwarz. The mean difference squared is bounded by $2(m_d-1/50)^2+2(m_f-1/50)^2$. Thus strict inequality in the lemma follows from
$$
 V_d/2-2W_d+4z_d^2+4w_d^2-2(m_d-1/50)^2>0 .
$$
The routine Fourier in [check.py](check.py) verifies this with margin above $343/10^6$ on 370 intervals of width $1/1000$. It bounds $\pi$ between 3.14159 and 3.14160 by the alternating series for $4(\arctan(1/2)+\arctan(1/3))$. The sine through degree seven is a lower bound and cosine through degree eight an upper bound by alternating tails. For $z$ use the right endpoint ($-r+\sin r$ decreases), bounding the sine change by the argument change. For $w$ use the left endpoint since $(\sin r-r\cos r)'=r\sin r\ge0$. Use the right endpoint for $V$ since it decreases with $d$, and bound each term of $W$ above by interval endpoints, using the negative sign of the coefficient of $m_d$. This proves the lemma.
