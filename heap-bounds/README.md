# A finite certificate for a candidate mean lower bound in binary heap construction

**Status.** Working research note with executable rational inequalities, not peer reviewed or machine-checked mathematics. The verification program is independent of the preprint's code and does not perform a search over large comparison trees. It checks the finite inequalities in this note. The probabilistic reduction, interpolation and passage to arbitrary sizes still require mathematical review. The calculation concerns **building** a heap, not sorting the keys or performing repeated deletions.

## 1. Claim, scope and provenance

There are $n$ distinct keys in uniformly random relative order. A deterministic decision tree may compare any two keys adaptively, rearrange them at no charge and output **any** labelling of the complete binary max-heap, filled from the left in its last level. The output has to work for every permutation reaching the terminal node. Let $C(n)$ be the minimum expected number of comparisons. Randomization with almost sure correctness cannot decrease this minimum: there are finitely many input permutations, so almost every fixed seed gives a correct deterministic builder.

The proposed bound is

$$
\liminf_{n\to\infty}\frac{C(n)}{n}\ \ge\ 1.37021606.
$$

For a perfect tree with $n=2^{h+1}-1$ and $h\ge13$, let $S_n$ denote the expected number of comparisons involving exactly one previously untouched key and one key that has previously won at least once and never lost, or lost at least once and never won, divided by **$n$**, not by the total number of comparisons. For any builder on these sizes, with $N$ its number of comparisons, the stronger proposed inequality is

$$
\frac{\mathbb E N}{n}\ge \frac{L_n}{n}
       +(1.37021606-1.3644364843)+0.01216297 S_n,\qquad
L_n=\sum_v \log_2 s_v ,
$$

where $s_v$ counts the subtree rooted at $v$, including $v$. We use only $S_n\ge0$ to transfer the constant to arbitrary $n$. There is no general positive lower bound on $S_n$: a builder can find the median of the first three keys, compare every remaining fresh key to that two-sided pivot and then finish by sorting.

The point of departure is [C. D. Long, *A strict gap above the information bound for binary heap construction*, 2026-12-08, v1](https://hexagonmath.org/pdf/2612.00775v1). Its Theorem 1 gives the counting coefficient plus 0.00449. We use the transcript decomposition, product ratios on heaps, the first-touch idea, level interpolation and the perfect-size transfer of §§2–7. The two kinds of charges, empirical change of density, signed quadratic and one-sided refinement build on earlier working calculations. The present verification uses a new adaptive cutoff with an explicit allowance for all higher levels, a larger signed block and a new elementary density certificate. No originality or priority claim is made. The separate [upper-bound preprint](https://hexagonmath.org/pdf/2612.00774v1) analyzes a particular family of constructions; this note does not improve its upper bound.

## 2. Information identity

Represent the keys by independent uniform labels in $(0,1)$. Write $Q_0$ for this law conditioned to satisfy the heap order in designated output positions. Its conditioning event has probability $2^{-L_n}$ by conditioning on the root maximum and recursing on the two subtrees. Given its parent's value $z$, the ratio of a root label to $z$ has distribution function $x^{s_v}$ on $[0,1]$. The ratios are independent, by induction on the two child heaps; the fictitious parent has value 1. In logarithmic coordinates $t=-\ln z$ the independent increment is exponential of rate $s_v$.

For each terminal transcript $T$ let $P_T$ be the conditional output-label law. It is uniform on the output image of the transcript cell. Entropy and divergence below are in nats. Define

$$
B=\frac1n\mathbb E\sum_{\text{queries}}(\ln 2-H(p)),\qquad
K=\frac1n\mathbb E D(P_T\Vert Q_0),
$$

where $p$ is the conditional probability of one answer and $H$ the binary entropy. As $dP_T/dQ_0=2^{-L_n}/\Pr(T)$ on this image, the entropy chain rule gives

$$
B+K=\left(\mathbb E N/n-L_n/n\right)\ln 2. \tag{1}
$$

We use $D(P\Vert Q_0)\ge \mathbb E_P\ln W-\ln\mathbb E_{Q_0}W$ for nonnegative $W$ positive $P$-almost surely. This follows by tilting $Q_0$ by $W$ and using nonnegativity of relative entropy. It holds **separately for each transcript**, so tests and mark positions can depend on $T$.

## 3. From fresh comparisons to a signed moment

Write $A$ for the expected number of comparisons of two untouched keys divided by $n$. Every key must be touched for $n>1$, since no position allows every rank. Thus the expected fraction of single-fresh queries, normalized by $n$, is $1-2A$. Set $V=\sum_i|\mathbb E[X_i\mid\mathcal F]-1/2|$ after any past history $\mathcal F$. The conditional mean of each key is a martingale, hence each unused summand has nonnegative conditional expected increment.

A fresh pair contributes $1/3$. For a fresh uniform $X$ against an old $Y$ put $\delta=\mathbb E[Y\mid\mathcal F]-1/2$, $w=\mathbb E[(Y-1/2)^2\mid\mathcal F]$, $x=2|\delta|$. Independence of $X$ gives its new expected contribution $1/4-w$ by direct integration. The two unnormalized centered means of $Y$ across outcomes are $\delta/2+w$ and $\delta/2-w$. Thus the gain of **these two summands** is

$$
1/4-w+\max(|\delta|,2w)-|\delta|
=1/4-x/4+|w-x/4|.
$$

For the full $V$ this is a lower bound, not generally an equality. For example, if the previous history ordered three old keys $Y>Z>W$, then comparison against $Y$ also gives an expected gain $1/20$ in the $Z$ summand: its prior mean is $1/2$, and its posterior means are $2/5$ and $8/15$ with probabilities $1/4,3/4$.

If $Y$ has only won, conditioning also on all other labels leaves $Y$ uniform on $[L,1]$, with $L$ the largest label it beat. For a fixed history there are no further restrictions on $Y$. Hence $\delta=\mathbb E L/2$ and

$$
w=1/12-\mathbb E L/6+\mathbb E L^2/3
\ \ge\ 1/12-|\delta|/3+4\delta^2/3 .
$$

Reflect labels for an old key that only lost. It follows that $6|w-x/4|\ge [(1-x)(1-4x)]_+/2$ in either one-sided case.

At a terminal node choose signs $\sigma_v=\pm1$ on output positions so that the conditional expected sum of $\sigma_v(X_v-1/2)$ equals the terminal $V$. Let $y=X_v-1/2$ and define

$$
f_\sigma(y)=(\sigma+a_0)y+b_0|y|+c_0 y^2+e_0,\quad
(a_0,b_0,c_0)=(.14536,-.5825,-.6056),\quad e_0=-1/4-b_0/4-c_0/12.
$$

The sign-independent part sums, in unconditional expectation, to $-n/4$ because the output is a permutation of the input. Section 5 verifies the following bound for **every** assignment of signs on perfect trees of height at least 13:

$$
\ln\mathbb E_{Q_0}\exp\left(\lambda\sum_v f_{\sigma_v}(X_v-1/2)\right)\le-\lambda mn,\qquad
\lambda=.85,\quad m=.03434187. \tag{2}
$$

By the variational inequality, $\mathbb E V_{\rm terminal}/n\le1/4-m+K/\lambda$.

Put $b(x)=((1+x)\ln(1+x)+(1-x)\ln(1-x))/2$. At a single-fresh query this is precisely the entropy deficit, since the probabilities are $1/2\pm\delta$. For $u\ge6$ set

$$
c=u\ln\cosh(3/(2u)),\qquad
c_1=\max\{-1/2+8/(u+4),\,3/8-u/32\}.
$$

The maximum of $3x/2-ub(x)$ on $[0,1]$ is $c$, by differentiation. Subtracting $[(1-x)(1-4x)]_+/2$ gives a maximum bounded by $c_1$: use $b(x)\ge x^2/2$, then maximize $-1/2+4x-(u/2+2)x^2$ below $1/4$ and $3x/2-ux^2/2$ above it. Adding gains, and observing that other queries have nonnegative entropy deficit, gives

$$
6m\le A+uB+6K/\lambda+c(1-2A-S_n)+c_1 S_n. \tag{3}
$$

## 4. Level reduction and the integration rule

At a node with root factor $W(t')\ge0$ and logarithmic parent value $t$, set $t'=t+E_s$ where $E_s$ has exponential rate $s$. The conditional product moment is the integral of $W(t')F_L(t')F_R(t')$. Suppose each child is upper bounded by a weighted geometric mean of common patterns $F_j$ with weights $a_j,b_j$ independent of the scale. Put $w_j=(a_j+b_j)/2$. Hölder bounds the parent by the geometric mean, with weights $w_j$, of the integrals of $W F_j^2$. Thus we need only patterns obtained by duplicating a single child, recursively constant on each level. Any additive count of marks is preserved **in the weighted mean**, because duplication doubles the count. The rule also applies after local Hölder interpolations. Finiteness of charged moments follows from the positive rates below.

For grid spacing $1/D$ and piecewise-constant upper factors $V_i$ on $[i/D,(i+1)/D]$ with a final constant majorant on a half-line, write $p_i$ for the upper convolution at the left endpoint. Then

$$
p_i=(1-q)V_i+qp_{i+1},\qquad q=e^{-s/D}.
$$

At interior starting points the same formula holds with the exponential of the remaining distance. The result lies between the two endpoints; store their maximum for use by the next level. If a factor $e^{dt}$ is pulled outside the moment, the new rate is $s-d$ and the integrand gains $s/(s-d)$, by the exponential density. The code always checks positivity of this rate.

## 5. The signed block

Exchanging a negative sign on a parent with a positive sign on its child increases the signed score pointwise. Such exchanges terminate since the total depth of positive signs drops. In the resulting pattern a negative root forces all signs below it negative. By §4 it suffices to examine positive levels followed by negative ones, allowing either run to be empty. On each cell the signed quadratic maximum is bounded by checking the two enclosing endpoints, zero if present, and all interior stationary points on the two half-intervals. The last cell is $t\ge5$.

The `check_signed` computation uses $D=12000$ and 14 levels, each factor multiplied by $e^{\lambda m}$ to keep numbers moderate. If $M_f=\max_{\sigma,y}f_\sigma(y)$, the maximum of every normalized block row is verified to be at most $e^{-\lambda(M_f+m)}$. Undoing the normalization makes the raw moment per 16,383-key block at most $\exp[-\lambda(16384m+M_f)]$, uniformly in the external scale. There are $(n+1)/16384$ disjoint bottom blocks, with one fewer vertices above the blocks than there are blocks. Condition on the latter and bound each of its factors by $e^{\lambda M_f}$. This proves (2).

## 6. Winners: reduction to two kinds of loads

Let $g$ be the continuous linear interpolation of the **rational** lists KNOT and G in `verify.py`, constant after the last knot 3. From the endpoints, $g(t)\le a t$ with $a=5/8$. Write $G_0(x)=\exp g(-\ln x)$. Consider any disjoint ordered pairs of output positions. The first member of each pair is a mark. Let $E$ be the event that every marked leaf exceeds its partner. If $r$ marks are internal, our claim on tall perfect heaps is

$$
\mathbb E_{Q_0}\!\left[1_E\prod_{\text{marked }v}G_0(X_v)\right]\le \exp(\eta r),\qquad \eta=0.00015. \tag{4}
$$

Condition on all internal labels. A marked leaf is uniform up to its parent $x$. If its partner is a leaf with parent $y$, its conditional factor is $x^{-1}\int_0^x G_0(w)\min(1,w/y)\,dw$. For an internal partner with value $y$ it is $x^{-1}\int_y^x G_0(w)\,dw$ for $x>y$ and zero otherwise. These factors multiply for disjoint pairs. The two bounds checked by `check_leaves` are respectively

$$
(19/25)y^{-1/3},\qquad (3/5)y^{-1/3}.
$$

To see the finite check, put $t=-\ln x$, $b=-\ln y$, and replace $G_0(e^{-s})$ by its upper step values $W_i$ with $D=1000$ and tail $s\ge5$. For each right endpoint $b=j/D$, compute both factors for $t<b$ by the convolution of rate 1 restricted up to $b$, with terminal values at $b$ equal to $\int_0^\infty W(b+u)e^{-2u}\,du$ and zero. For $t\ge b$ the internal-partner factor vanishes while the leaf-partner factor is

$$
e^{b-t}L(t),\qquad L(t)=\int_0^\infty W(t+u)e^{-2u}\,du.
$$

The endpoint recursion for $L$ uses rate 2 and $W_i/2$. Within a cell ending at $t'$, the product is a positive multiple of
$W_i e^{-t}/2+(L(t')-W_i/2)e^{t-2t'}$. This is decreasing if the second coefficient is nonpositive, convex otherwise. Thus both maxima occur at endpoints, with the constant tail covered by its left endpoint. Maxima for $t\ge b$ can be updated backward on the $b$ grid using factor $e^{-1/D}$. Between consecutive $b$ endpoints the integrals are nondecreasing in $b$, so use the right endpoint for them and the left endpoint for $e^{b/3}$. For $b\ge5$, $e^{\max g-5/3}<3/5$ suffices.

Each leaf partner causes one load of type L on its parent, a cherry (a parent of two leaves); no cherry receives more than two. Each internal partner causes one load of type I at that vertex. Distribute it equally among all cherries at or below the vertex. This can only increase the product since the cherry labels are smaller and the loads sum to one. A cherry receives at most $\sum_{j\ge1}2^{-j}=1$ from strict ancestors and at most $1-b_0'$ from itself, where $b_0'=1$ if the cherry itself is marked and 0 otherwise. This uses disjointness of the ordered pairs. Thus its conditional factor has the form

$$
G_0(x)^{b_0'}((19/25)x^{-1/3})^{d_L}((3/5)x^{-1/3})^{d_I},
\qquad (d_L,d_I)\in[0,2]\times[0,2-b_0'].
$$

At each cherry interpolate over the four corners by Hölder, keeping its mark fixed. Apply §4 above the cherries: each resulting test has identical loads and marks at every cherry, and identical internal marks at every other given level. The weighted internal mark count stays $r$. It suffices to check the zero-load and the six nonzero-load cases.

### 6.1. Nonzero loads

Set $\beta=17/20$, $s_h=2^{h+1}-1$, $d_h=\beta(s_h+1)-a$. For each nonzero corner and each cherry mark, upper bound higher internal factors by $\max(1,G_0)$. In a height-$h$ subtree factor out $e^{\nu_h t}$ from its conditional moment, where $\nu_h=2^{h-1}(d_L+d_I)/3$. For height 1 the remaining convolution uses the two rational load constants, the cherry mark factor, and rate $s_1-\nu_1$. For all higher levels use the squared child row, the internal factor and rate $s_h-\nu_h$, with the multiplier from §4. Each rate is positive since $\nu_h\le 4\cdot2^{h-1}/3$.

For $D=4000$, `check_charges` verifies that each raw height-9 conditional moment is at most $e^{d_9 t}/7$ uniformly: compare the remaining row with $e^{(d_9-\nu_9)i/D}/7$ at the left endpoint of each cell, since $d_9>\nu_9$. For $h\ge10$, $2d_{h-1}+a=d_h$, so the same bound with $d_h$ in place of $d_9$ follows by induction: the two factors $1/7$ are multiplied by $s_h/(s_h-d_h)\le2047/(2047-2048\beta+a)<7$. At the true root $t=0$, this gives at most 1 and hence at most $e^{\eta r}$.

### 6.2. Zero loads: adaptive cutoff with the upper-level budget included

For a level-homogeneous pattern on a height-$h$ subtree with $r$ marks write $M_h(t)$ for its raw conditional moment. We seek a bound on $M_h(t)e^{-art}$. When duplicating the pattern and adding a mark bit $b\in\{0,1\}$, the new count is $v=2r+b$. If both children are bounded by $Z e^{art}$ then the parent moment is at most

$$
Z^2 e^{avt}\frac{s_{h+1}}{s_{h+1}-av}.
$$

For $0\le v/s\le 1/2$, convexity gives $-\ln(1-av/s)\le c_\star v/s$ with $c_\star=-2\ln(1-a/2)$. In the program $c$ is a rational **upper** bound for $c_\star$ from 20 series terms and the geometric tail. For any mark, including one added strictly above height $h$, its total remaining logarithmic charge is at most $c\sum_{j>h}1/s_j<c/s_h$, since $s_{j+1}>2s_j$.

Suppose a height-$h$ pattern is accepted with

$$
\sup_{t\ge0}M_h(t)e^{-art}
\le \exp\{r w+\min(w,0)\},\qquad w=\eta-c/s_h. \tag{5}
$$

Indeed if a completed pattern has $P$ copies of that subtree and $J$ additional marks above them then $0\le J\le P-1$. Its log moment at $t=0$ is bounded by
$P(rw+\min(w,0))+(Pr+J)c/s_h\le(Pr+J)\eta$. The extra $\min(w,0)$ is essential when a subsequent mark might cost more than its allotted $\eta$. For zero marks the algorithm waits until $w\ge0$. With the product formula of §4, this justifies stopping a branch **for every taller tree**, not just for one finite cutoff.

A computational detail matters. Within cell $i$ we store an upper bound on $M_h(t)$ divided by the **constant** $e^{ar i/D}$, not a bound divided separately at each evaluation point. If $R$ bounds the next right endpoint in its own cell units, its value in the current units is $e^{av/D}R$. If the child row bound here is $Z_i$, the upper step value is $Z_i^2$ times 1 for $b=0$ and times $W_i e^{-a i/D}$ for $b=1$. Take the rate-$s$ convex combination of this step and that converted endpoint as the new left endpoint; store the larger of the two endpoints. This is a valid cell bound for $M_{h+1}(t)e^{-avt}$ because $t\ge i/D$. On the tail $t\ge3$ the raw step majorant is constant. The code uses positive upward-rounded products and chooses the endpoint of the interval for $e^{-s/D}$ giving the larger result.

Starting with an unmarked leaf and $D=4000$, `check_marks` branches on both possible root bits and accepts only via (5). Every branch terminates by height 12; the allowed maximum is height 13. Thus (4) holds for all perfect trees of height at least 13. This is not an inference from Monte Carlo or an extrapolation of a finite-height pattern maximum.

## 7. A second test via change of density

For a given transcript use as marks the winners of all fresh-pair comparisons, paired to the corresponding losers. These pairs are disjoint, and $E$ holds under $P_T$. For a strictly increasing piecewise-linear bijection $F:[0,1]\to[0,1]$ with positive slopes set

$$
W=1_E\prod_v F'(X_v)\prod_{v\ {\rm marked}}G_0(F(X_v)).
$$

The coordinatewise substitution $u_v=F(X_v)$ preserves every ordering and the heap region. Its Jacobian cancels the first product; hence $\mathbb E_{Q_0}W\le e^{\eta r}$. Each fresh-pair winner has density $2x$ given the earlier transcript; no assumption on its final position is needed. The expected sum of log derivatives is $n\int_0^1\ln F'(x)\,dx$ by permutation invariance. Taking expectations and using $\mathbb E r/n\le A$ yields

$$
K\ge A(\mu-\eta)-d,\qquad
\mu=\int_0^1 2xg(-\ln F(x))\,dx,\qquad d=-\int_0^1\ln F'(x)\,dx.
$$

Let $H=F^{-1}$ and write $H'=p/Z$ with $Z=\int_0^1p$. Integration by parts, using $g(0)=0$, gives

$$
\mu=\int_0^1 g'(-\ln y)\frac{H(y)^2}{y}\,dy,\qquad
d=Z^{-1}\int_0^1p\ln p-\ln Z .
$$

We use constant positive rational $p$ on $[e^{-(i+1)/400},e^{-i/400}]$ for $0\le i<1200$ and on the remaining interval down to 0. A floating-point iteration merely proposes the dyadic values. Their normalization, integrals and signs are checked from scratch using rational enclosures. The score knots align with the grid. On a cell $[l,u]$ the unnormalized CDF is $r y+b$ and its squared integral with measure $dy/y$ is

$$
r^2(u^2-l^2)/2+2rb(u-l)+b^2/400 .
$$

The last interval has zero score derivative. For the entropy, the degree-11 Taylor polynomial for $\ln(1+x)$ bounds it above for every $x>-1$ by its integral remainder $-\int_0^x t^{11}/(1+t)\,dt$. The program uses this with $p$ and $1/Z$. The resulting safe rational inequalities are

$$
\mu\ge .02740923,\qquad d\le .00033986,\qquad
K\ge kA-d_0,\quad k=.02725923,\ d_0=.00033986 .\tag{6}
$$

The proof uses a **single feasible density**. It does not rely on an optimizer, stationarity condition, contraction claim, or any conjecture about the best density.

## 8. Combination and transfer

From (3), (6), and $c<1/2$,

$$
B+K\ge
\frac{6m-c-(1-2c)d_0/k+(c-c_1)S_n}
{\max\{u,6/\lambda+(1-2c)/k\}} .
$$

Use $u=41.7678907$ and upper bound $c$ via the even series for $\cosh(3/(2u))$ through degree 10 plus the geometric majorant starting at degree 12, followed by $\ln(1+z)\le z-z^2/2+z^3/3$. This replacement is made in (3), where the multiplier $1-2A-S_n$ is nonnegative, **before** substituting (6). With $\ln 2<.693147180560$, equation (1) gives the perfect-tree assertion. The final rational check after adding the conservative counting constant has the following lower endpoints rounded down to 12 decimals: 1.370216060462 and 0.012162970122. The stated claim rounds both down again.

For perfect trees $L_n/n\to\gamma=\sum_{j\ge1}2^{-j}\log_2(2^j-1)>1.3644364843$. The lower bound uses 50 terms; logarithms on $[1,2]$ use the positive series of twice the inverse hyperbolic tangent with an explicit tail. For clarity, the transfer of the pure constant to arbitrary sizes can be obtained without claiming convergence of $S_n$. Fix $m_0$. Recursively removing the root from the nonperfect subtree of an $m_0$-heap leaves $r_0=O(\log(m_0+1))$ removed vertices and at most $r_0+1$ perfect pieces of sizes $s_j=2^{k_j}-1$. In a perfect target of size $N_0=2^k-1$ build $t=\lfloor(N_0+1)/(m_0+1)\rfloor$ independent blocks of $m_0$ keys with an optimal builder. Their intact pieces fit as bottom subtrees: each needs an aligned interval of $2^{k_j-1}$ leaves, the total fits because $\sum_j2^{k_j}\le m_0+1$, and placement in decreasing size ensures alignment. Fill remaining positions arbitrarily and sift each such vertex in bottom-up order. A sift costs at most twice its height. A perfect tree on $2^k-1$ vertices has sum of heights $2^k-1-k$ by direct counting. Hence

$$
C(N_0)\le tC(m_0)+2[N_0-k-t\sum_j(s_j-k_j)].
$$

Let $k\to\infty$, then $m_0\to\infty$. The perfect lower bound forces $C(m_0)\ge 1.37021606(m_0+1)-O(\log^2(m_0+1))$. No claim about a general-size coefficient of $S_n$ is required.

## 9. Reproduction, diagnostics and limitations

Run `python -I -B verify.py all` with Python 3.9 or newer. No nonstandard package, network, dataset, seed, optimization service or external program is required. The program has named phases `marks`, `charges`, `leaves`, `signed`, `tilt` and `combine`. Running a single phase alone does **not** certify the entire statement. Compare the output with `results.txt`.

* All grid arithmetic in the probability checks uses nonnegative directed rounding on a $2^{88}$ grid. For the exponential we evaluate $(1+x/2^{70})^{2^{70}}$ with downward-rounded squarings on a $2^{256}$ grid, checking the initial base is positive, and use the reciprocal of the lower bound at $-x$ for the upper bound. A rational number in a printed fraction is exact. Floating-point calls select a trial density and a dual multiplier, never a pass/fail inequality; a different platform still has to pass the rational checks.
* A preliminary continuous normalization inside each cell, bounding the normalized child factor independently of its actual position, did **not** resolve 1,472 branches at height 12 with $D=4000$ and trial loss .0003. This is a failure to certify, not a counterexample. The final method uses one fixed normalization per cell and the future-mark reserve in (5).
* A preliminary charged calculation absorbed $d_h$ into the integrand at every height and upper bounded the infinite tail by its starting value. Its bound was too large for the $(b_0',d_L,d_I)=(1,2,0)$ test. The final code factors out only the load power $\nu_h$ and tests the looser exponent $d_9$ against the raw block after integration.
* The signed family and winner score are trial functions, not purported optima. The numerical certificate does not prove a matching construction, settle the asymptotic constant, or certify any result for sorting networks. The assumptions most worth an independent audit are the treatment of leaf partners in (4), the global accounting of marks in (5), the change of measure in (6), and the agreement between directed rounding and the analytic inequalities.


## 10. Upper-bound comparison

The existing construction in [C. D. Long, *Building binary heaps with fewer comparisons on average*, v1, Theorem 1](https://hexagonmath.org/pdf/2612.00774v1) gives an asymptotic upper coefficient below `1.519609879019654`. Our independent arithmetic replay of its first-return recurrence is in `verify_long_upper.py`; run `python -I -B verify_long_upper.py` and compare to `long_upper_results.txt`. That replay checks finite arithmetic, not a new construction. Conditional on the lower-bound argument above passing further mathematical review, the interval is `[1.37021606, 1.519609879019654]`, of width about `0.149394` comparisons per key.

AI assistance was used for proof exploration, drafting, implementation, and independent checks. No claim of peer review, a matching upper bound, or priority is made.
