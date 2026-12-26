# False waiting times in a peakless memory experiment

**Two forward steps in a known linear viscoelastic material**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
26 December 2026 / Supporting results for review

### How many plausible ages can one stress trace suggest?

Mandal et al. [1] retrieve waiting times in a two-step protocol even when the stress does not show the usual Kovacs peak. The second step can have the *same* sign as the first. They compare normalized responses using squared errors over measured times.

We study a theoretical version with exact data, a known relaxation modulus that is a positive sum of exponentials, and equal weight per log time over the entire readout. A wide range of relaxation times is one reason to ask about this weighting. Our results do not count minima in the actual experimental data.

**Question.** With $n\ge3$ distinct rates, can there be more than $n$ strict local minima of the fitting error as a function of trial waiting time, counting the true time?

### Results

- With three or more rates the true time is uniquely identifiable, even from two exact post-step readings. There is a strictly monotone ratio decoder. Nevertheless, the squared-error landscape can contain many false minima.
- For each $n\ge3$ we construct spectra of $n$ **equal strength** modes with exactly $n$ minima. All the critical points are simple. A separate certified three-mode example needs only a factor of 100 in rates.
- If $s$ is the number of distinct pair sums of the rates after adjoining zero, then at most $\lfloor(s-1)/2\rfloor$ minima occur. This gives the conjectured bound for rates $c,2c,\ldots,nc$.
- If the ratio of largest to smallest rate is at most 1.01, there are at most two minima, irrespective of mode count. The latter result extends to continuous spectra in such a band, and the number two is sharp.

The open case concerns general spacings. We do not know whether even one extra minimum is possible beyond the equal-strength construction.

\newpage

## 1. What is fitted

Normalize the instantaneous modulus to one. After choosing a time unit let
$$
 G(t)=\sum_{i=1}^n p_i e^{-\lambda_i t},
 \quad 0<\lambda_1<\cdots<\lambda_n,\quad p_i>0,\quad \sum p_i=1 .
$$
There is no permanent elastic component. Apply one small strain step, wait $w$, then apply a second of the same sign and one fifth the amplitude, $a=1/5$. Here and below the readout starts at the **second** step. Superposition and division by the stress immediately after it give
$$
 R_w(t)=\frac{G(w+t)+aG(t)}{D(w)},\qquad D(w)=G(w)+a,\qquad t\ge0 .
$$
For a true wait $w_*>0$ consider the exact fit
$$
 E(w)=\int_0^\infty [R_w(t)-R_{w_*}(t)]^2\frac{dt}{t},
 \qquad 0<w<\infty . \tag{1}
$$
Only the trial wait varies. Neither $G$ nor the step amplitudes are adjusted. A strict local minimum means strict comparison with every other sufficiently close trial wait. Neither limiting endpoint counts. A false minimum is a positive-error one.

Each $R_w$ is strictly decreasing in readout time. At zero the difference of the two normalized responses is $O(t)$, and at infinity it is exponentially small. Derivatives in $w$ of positive order obey the same estimates locally uniformly. Scaling every rate by the same constant only rescales the waiting-time axis. The positivity and strict inequalities in the problem are essential. For one rate, normalization erases all dependence on $w$.

### A control experiment

If the instantaneous stress scale is retained, the residual before normalization is $G(w+t)-G(w_*+t)$. Its sign is fixed by $w-w_*$, and its derivative is negative. Thus over any positive finite readout window bounded away from zero its squared fit with positive weights has only the true minimum. On the full log axis the unnormalized error can diverge at zero, so that comparison uses a finite window.

\newpage

## 2. Exact identification by two readings

Subtract the single-step baseline. Then
$$
 B_w(t)=R_w(t)-G(t)=K(t,w)/D(w),\quad
 K(t,w)=G(t+w)-G(t)G(w).
$$
This covariance is positive for $t,w>0$ and at least two rates. Indeed
$$
 K(t,w)=\sum_{i<j}p_i p_j
 (e^{-\lambda_i t}-e^{-\lambda_j t})
 (e^{-\lambda_i w}-e^{-\lambda_j w}).
 \tag{2}
$$
For any $0<t_1<t_2$ and $n\ge3$, the observable
$$
 \frac{R_w(t_2)-G(t_2)}{R_w(t_1)-G(t_1)}
 =\frac{K(t_2,w)}{K(t_1,w)}
$$
is **strictly increasing** in $w$. The normalization cancels, as does the second amplitude.

To prove it, use the three row times $(0,t_1,t_2)$ and column times $(0,w_1,w_2)$ for $0<w_1<w_2$. Take the determinant of the matrix of $G$ at their pair sums. Subtraction using the upper left entry 1 identifies it with the two-by-two determinant of $K$. On the other hand, expanding the product of the two exponential matrices and the diagonal weights gives a sum over triples of rates. Each summand is the product of their three weights and two determinants of the same strict sign.

Indeed, three distinct exponentials evaluated at three ordered times have nonzero determinant: after dividing a putative vanishing combination by one exponential, differentiation and Rolle's theorem reduce to two exponentials at two times. The sign is constant on the connected ordered domain. This proves the claim. The same argument by integrating over triples applies to a compactly supported probability law with at least three support points: expand both determinants, integrate and divide by $3!$.

Consequently two exact readings identify the wait, and (1) vanishes only there. Squaring the discrepancy of the ratio itself would give no false minima. This is an exact identification result, not a recommendation to divide two small noisy signals: (2) vanishes at both ends of the waiting-time axis.

\newpage

## 3. From a trace to a finite metric

Set
$$
 P_i(w)=p_i\frac{a+e^{-\lambda_i w}}{D(w)},\qquad
 b_j(w)=\sum_{i\le j} P_i(w),\qquad q_j=\sum_{i\le j} p_i .
$$
The $P_i$ sum to 1. Put $d_j=b_j-q_j$ for $j=1,\ldots,n-1$. Then
$$
 B_w(t)=\sum_{j=1}^{n-1}d_j(w) H_j(t),\qquad
 H_j(t)=e^{-\lambda_j t}-e^{-\lambda_{j+1}t}.
$$
This is summation by parts. The logarithmic-time Gram matrix of the $H_j$ is
$$
 M_{ij}=\log\frac{(\lambda_i+\lambda_{j+1})(\lambda_{i+1}+\lambda_j)}
 {(\lambda_i+\lambda_j)(\lambda_{i+1}+\lambda_{j+1})}.
 \tag{3}
$$
Use $\int_0^\infty(e^{-rt}-e^{-st})dt/t=\log(s/r)$, obtained by integrating exponentials in their rate variable. The matrix is positive definite by linear independence, and all entries are positive. Thus
$$
 E(w)=(d(w)-d(w_*))^\top M(d(w)-d(w_*)).
$$
The entries of $d$ are positive in the interior by summing cross-group pairs as in (2), and vanish at both endpoints.

### A caution at two rates

With two rates there is just one difference coordinate, positive in the interior and zero in both limits. It has just one peak: divide $e^{-\lambda_1 w}-e^{-\lambda_2 w}$ by $D(w)$, ignoring a positive constant. Its logarithmic derivative is
$$
 -\lambda_1+\frac{\lambda_2-\lambda_1}{e^{(\lambda_2-\lambda_1)w}-1}
 -D'(w)/D(w),
$$
strictly decreasing from positive infinity to $-\lambda_1$ by log-convexity of $D$. A true wait on either flank has a second **exact** fit. This explains the restriction to at least three rates in the question.

\newpage

## 4. An upper bound by distinct rate sums

Adjoin $\lambda_0=0$ and let $\sigma_1<\cdots<\sigma_s$ be the distinct sums $\lambda_i+\lambda_j$, $0\le i\le j\le n$. Equation (3) gives
$$
 E=U/V,\qquad U\in\operatorname{span}(e^{-\sigma_j w}),\qquad
 V=D^2=\sum_{j=1}^s v_j e^{-\sigma_j w},\quad v_j>0.
$$
The constant term in $V$ is from the second strain, not a zero relaxation rate. We prove
$$
 \#\{\text{strict local minima of }E\}
 \ \le\ \left\lfloor\frac{s-1}{2}\right\rfloor
 \ \le\ \left\lfloor\frac{(n+1)(n+2)-2}{4}\right\rfloor . \tag{4}
$$

Use the basis $V,e^{-\sigma_1 w},\ldots,e^{-\sigma_{s-1}w}$ before division. Every initial Wronskian is nonzero. Expand the first column: for $k$ additional exponentials the terms indexed $j\le k$ vanish; all the others have one strict sign by the Vandermonde formula with the last rate placed first. Their coefficients $v_j$ are positive. Division of every function by $V$ rescales a Wronskian of size $k+1$ by $V^{-(k+1)}$, by triangular row operations. The first function is now 1. Expand along it to see that the ordered derivatives of the remaining ratios also have nonzero initial Wronskians.

For completeness an ordered analytic family of $r$ functions with this property has at most $r-1$ zeros, counting multiplicity, for any nonzero combination. Divide by the nonvanishing first member and differentiate; the shortened family has the same property by the preceding determinant operations. Induction and Rolle give the claim, treating a constant quotient separately.

Thus $E'$ has at most $s-2$ zeros. Between any two strict minima lies another zero, proving (4). For $\lambda_i=ic$, $c>0$, one has $s=2n+1$, giving at most $n$. This conclusion does not cover every arithmetic progression starting at an arbitrary offset.

\newpage

## 5. Making equally high intermediate states

**Theorem.** For every $n\ge3$ there are $n$ equal weights, finite positive rates and a positive true wait giving exactly $n$ strict local minima and $n-1$ local maxima, all nondegenerate. The minima other than the true one have positive error.

We first choose the relative spacings on the log-rate axis. Put $p_i=1/n$ and $q_j=j/n$. Write $r_j=q_j/(1-q_j)$, $r_0=0$, and $b=1+a$. Define positive suffix sums
$$
 S_1=(a+b r_1)^2/r_1^2,\qquad
 S_k=b^2+\frac{2ab}{r_k+r_{k-1}}\quad (2\le k\le n-1),\qquad S_n=0 .
$$
They strictly decrease. Set
$$
 \ell_j=(S_j-S_{j+1})(1+r_j)^2,\quad
 \lambda_1=1,\quad \lambda_{j+1}=\lambda_j e^{L\ell_j},
$$
where $L$ will be sufficiently large. By (3), $M/L$ tends to the diagonal matrix $H=\operatorname{diag}(\ell_j)$. Indeed each diagonal term is $L\ell_j+O(1)$ and each off-diagonal entry is at most $\log 2$, by ordering the two rate intervals.

Pretend the first $k$ modes have survival factors $e^{-\lambda_i w}=1$ and the rest have zero. Then $d$ in Section 3 is the vector $V_k$ with components
$$
 (V_k)_j=\frac{\min(q_j,q_k)-q_jq_k}{a+q_k}
 =\frac{\min(r_j,r_k)}{(1+r_j)(a+b r_k)} .
$$
Here $1\le k<n$, and $V_0=V_n=0$. These $n-1$ positive vectors are distinct. All have unit norm in $H$: the numerator of the squared norm after clearing $(a+b r_k)^2$ is
$\sum_j(S_j-S_{j+1})\min(r_j,r_k)^2$.
It starts at $(a+b r_1)^2$ for $k=1$, and its successive increments are $S_k(r_k^2-r_{k-1}^2)$, exactly those of $(a+b r_k)^2$.

\newpage

## 6. Each mode supplies a minimum

On the time scale $w=z/\lambda_k$ the survival vector converges to
$$
 (1,\ldots,1,e^{-z},0,\ldots,0),
$$
with partial entry $k$. This holds with two derivatives in $z$ on any compact subinterval of $(0,\infty)$, since powers of large rate ratios are beaten by exponential decay. With the other entries fixed this vector maps under $d$ to the straight segment from $V_k$ to $V_{k-1}$. Its parametrization is a ratio of affine functions of $e^{-z}$ with positive denominator. It moves strictly, with nonvanishing speed, since the endpoints differ.

Choose the true wait $w_*=c/\lambda_n$ for a small fixed $c>0$. The target tends to $Y=\delta V_{n-1}$ with $0<\delta<1$ arbitrarily small as $c\downarrow0$. Choose $c$ so its orthogonal projection in $H$ onto every segment lies in the **relative interior**:

- On the first segment, from 0 to $V_{n-1}$, the target itself lies inside.
- For segments between positive vertices, the projection of 0 is the midpoint since the endpoints have equal norm. There are only finitely many such segments; continuity suffices.
- On the last segment, from $V_1$ to 0, the projection coefficient on $V_1$ is $\delta\langle V_{n-1},V_1\rangle_H$, strictly between 0 and 1 by positivity and Cauchy–Schwarz.

Consequently the limiting squared distance on each time scale has a unique critical point, a simple minimum. The derivative has strict signs at both ends in the affine survival coordinate. For $E(z/\lambda_k)/L$, convergence on compact $z$ intervals with two derivatives gives a nearby simple minimum for large $L$: take a small closed interval with positive second derivative and opposite first derivative signs. These $n$ windows are disjoint. The first contains $w_*$ and every other minimum is false by Section 2.

This already forces at least $n$ minima. The next section checks for additional critical points between time scales and outside them. The order of choices is $n$, then $c$, then $L$; a boundary wait at zero is never used as data.

\newpage

## 7. No extra minima in the separated family

Let $\Phi_L(s)$ be the squared distance divided by $L$ as a function of the independent survival entries $0\le s_i\le1$. It uses $M/L$ and the actual target for that $L$. These functions converge in $C^2$ on the cube to the corresponding limiting squared distance since denominators are at least $a$. Denote partial derivatives by subscripts. Along the experiment set $b_i=\lambda_i s_i$. Then
$$
 E'/L=-\sum_i b_i\Phi_{L,i},\qquad
 E''/L=\sum_i \lambda_i b_i\Phi_{L,i}
 +\sum_{i,j} b_i b_j\Phi_{L,ij}.
$$

Take any sequence of critical points as $L\to\infty$; pass to a subsequence along which every $\lambda_i w$ has a limit in $[0,\infty]$. If one limit is finite positive, Section 6 gives just the already isolated simple minimum. If all limits are zero, $b_n$ dominates the sum and the derivative in entry $n$ has a nonzero limit by the first segment's endpoint sign. If all are infinite, $b_1$ dominates and the last segment excludes a zero similarly.

In a gap let $\lambda_k w\to0$ and $\lambda_{k+1}w\to\infty$. We approach the vertex $V_k$ in the $d$ coordinates. There
$$
 \Phi_{L,k}\to A>0,\qquad \Phi_{L,k+1}\to-B<0:
$$
moving away on either adjacent segment decreases the distance initially, by Section 6. The terms below $k$ are $o(b_k)$ and those above $k+1$ are $o(b_{k+1})$. The same dominance holds with an extra factor $\lambda_i$, since for the fast terms $r^2\exp[-(r-1)\lambda_{k+1}w]\to0$ for diverging ratios $r$. At a critical point it follows that $b_{k+1}/b_k\to A/B$. Now
$$
 (E''/L)/(\lambda_{k+1}b_{k+1})\to-B,
$$
as $b_k\sim\lambda_k\ll\lambda_{k+1}$. Thus every extra critical point is a simple maximum for all sufficiently large $L$, by contradiction along sequences. The minimum windows have opposite endpoint derivative signs, so there is exactly one maximum per gap and none outside. This proves the theorem.

\newpage

## 8. A compact three-rate test case

Take time in seconds, with
$$
 (\lambda_1,\lambda_2,\lambda_3)=(1,14,100)\ \mathrm{s}^{-1},
 \qquad (p_1,p_2,p_3)=(2,69,129)/200,\qquad
 w_*=\log(300/299)\ \mathrm{s}.
$$
The exact fit has just five critical points. The table lists rounded times and errors; the integer cells, not the rounded times, give the certificate. Errors are numerical checks from integrating the stresses directly.

| Type | Wait (s) | Error | Cell $j$ |
|:--|--:|--:|--:|
| True minimum | 0.00333890 | 0 | 16721291 |
| Maximum | 0.03890236 | 0.058638074 | 16137074 |
| False minimum | 0.36377966 | 0.001096513 | 11660908 |
| Maximum | 0.42456404 | 0.001099022 | 10973219 |
| False minimum | 0.60769455 | 0.001085374 | 9136955 |

With $z=e^{-w}$ the cell is $(j/2^{24},(j+1)/2^{24})$. The order is reversed. Each of the two false minima is over 100 times the true wait. The shallow intermediate maximum is a reason why coarse sampling can miss one.

### Root count

Let $D$ and $B_j$ be the total and first $j$ partial sums of $p_i(a+z^{\lambda_i})$; common rescaling by 200 is harmless. Set $z_*=299/300$ and
$$
 U_j=B_j-D B_j(z_*)/D(z_*),\qquad V_j=DB'_j-D'B_j
$$
where these derivatives are in $z$. By (3), $dE/dz=2U^\top M V/D^3$. The numerator apart from the factor two is a polynomial of degree at most 299. The denominator is positive, and a monotone change of independent variable preserves the type of each extremum.

\newpage

## 9. Certifying the complete list

**count.py** uses ball arithmetic for logarithms, polynomial arithmetic and sign tests. The coefficients need not be rational even though the data in $z$ are rational.

For a power polynomial with coefficients $c_j$ in degree bound $d=299$, the Bernstein coefficients on $[0,1]$ are
$$
 \beta_i=\sum_{j\le i} c_j \binom{i}{j}/\binom{d}{j}.
$$
This follows by expanding each $z^j$ after multiplication by $(z+(1-z))^{d-j}$. On a subinterval use an increasing affine coordinate $x\in[0,1]$ and the analogous coefficients. With $y=x/(1-x)$ multiply by $(1+y)^d$ to get ordinary coefficients $\binom di\beta_i$. Hence zero sign variations exclude roots; one sign variation gives exactly one simple root in the open subinterval by Descartes and opposite endpoint signs.

### Subdivision

Starting with the full row, replace neighboring coefficients by their averages repeatedly until one remains. Reading the left edge down and right edge up gives the two Bernstein rows for the subintervals split at the midpoint. This follows by conditioning the binomial average defining the polynomial on the first of two stages of coin flips: for probability $x/2$, first try with probability $x$ and retain successes with probability $1/2$. For $(1+x)/2$ always retain the first successes and give failures a second fair trial.

Every sign must be resolved, including endpoints. Prune zero-variation cells. At depth 24, every unpruned cell must have one variation and the list with endpoint signs must match **cells.json**. This proves completeness, even near $z=0,1$; the first and last interval endpoints are checked as well. The program does not accept a boundary or multiple root by rounding.

**Independent check.** At rounded stationary times, **stress.py** evaluates the original normalized stress and its trial derivative directly and integrates in $\log t$ at 52-digit working precision on $[-54,5]$. It recovers the two positive minima near 0.001096513 and 0.001085374. This finite-range quadrature is diagnostic only and does not enter the root certificate.

\newpage

## 10. A uniform narrow-band theorem

Suppose $\lambda_n/\lambda_1\le1.01$. We prove at most two strict local minima. The proof works also for any nontrivial probability measure on $[1,b]$ with $b=1.01$, after rescaling. Nontrivial means not concentrated at one point. All expectations below are over bounded intervals in rate, and all derivatives are justified by exponential decay on the readout axis.

### A positive integral representation

For $1\le r\le b$ put
$$
 h_r(t)=t e^{-rt},\qquad g_r(w)=w e^{-rw}/D(w).
$$
In (2) expand the differences by integrating over $r$ between the two rates. This gives
$$
 B_w(t)=\int h_r(t) g_s(w)\,d\nu(r,s),
$$
where $\nu$ is a finite positive measure of positive mass on $[1,b]^2$. For the discrete model add $p_i p_j$ times Lebesgue area on each square $[\lambda_i,\lambda_j]^2$, $i<j$. In general integrate over ordered rate pairs in the same way. The readout inner product in (1) satisfies
$$
 \langle h_r,h_u\rangle=\frac1{(r+u)^2}\in[1/(4b^2),1/4]. \tag{5}
$$
This near constancy is useful when two terms in the derivative of the error cancel.

Let $X=B_w$ and $Y=B_{w_*}$ in this Hilbert space. The proof has two parts:

- Outside $[1.4,2]$ any critical point has positive second derivative.
- On $[1.4,2]$ the fourth derivative $E^{(4)}$ is strictly positive, for every choice of $w_*$.

These imply at most one local maximum. Indeed, two maxima would have $E''\le0$ at both. By strict convexity of $E''$ between them, $E''<0$ in their interior, contradicting zero first derivative at both endpoints. Three strict minima would force at least two maxima. All bounds below refer to rates in these rescaled units.

\newpage

## 11. The two outer intervals

Let $m$ and $V$ be the mean and variance of the rate law with weights proportional to $p_i e^{-\lambda_i w}$ plus mass $a$ at zero. Its total before normalization is $D(w)$. Write
$$
 u_s=g'_s/g_s=1/w-s+m,\qquad
 u'_s=-1/w^2-V,\quad 0\le V\le b^2/4.
$$
Use $e^{-bw}\le G(w)\le e^{-w}$. For $0<w\le1.4$,
$$
 w u_s\ge 1-w\left(b-\frac1{1+a e^{bw}}\right)>0.35 .
$$
The lower expression decreases and the endpoint is checked directly. For $w\ge2$,
$$
 -u_s\ge 1-1/w-b/(1+a e^w)>0.09 .
$$
The right side increases. On either interval all $g'_s$ have the same nonzero sign. Set $m_0=\inf_s |u_s|$ and $v_s=g''_s/g'_s=u_s+u'_s/u_s$. Differentiating in $s$ gives
$$
 \operatorname{osc} v_s
 \le 0.01\left(1+\frac{w^{-2}+b^2/4}{m_0^2}\right).
$$
This is below 0.14 on the left and 0.64 on the right.

### At a critical point

Then $\langle X',X\rangle=\langle X',Y\rangle$, with common absolute value $H>0$. For each $Z=X,Y$ define a probability on the $(r,s)$ square by weights
$$
 |g'_s|\langle h_r,Z\rangle\,d\nu/H.
$$
The two densities have ratio at most $b^4$ in either direction. In fact (5) and positivity imply that for each $Z$ the maximum of $\langle h_r,Z\rangle$ is at most $b^2$ times its minimum. The ratio of the two weights therefore varies by at most $b^4$, and both probabilities have equal total mass.

It follows that $|\langle X'',X-Y\rangle|\le H(b^4-1)\operatorname{osc}v_s$ by subtracting the minimum of $v_s$. Also $\|X'\|^2\ge m_0 H$ by positivity. Since $b^4-1<0.041$, the latter wins on both intervals. Thus $E''/2=\|X'\|^2+\langle X'',X-Y\rangle>0$.

\newpage

## 12. A fourth derivative bound in the middle

First $0\le g_s(w_*)\le0.84$ for any wait. Up to $w_*=3$ bound it by $e^{0.03}w_* /(1+e^{w_*}/5)$. The maximum of $w/(1+e^w/5)$ is the positive root of $x e^{1+x}=5$ and is below 0.815. Beyond 3 use $5w_*e^{-w_*}\le15e^{-3}$.

For $1.4\le w\le2$, the first four derivatives of $\log g_s$ are
$$
 u_s,\quad L_1=-1/w^2-\kappa_2,\quad
 L_2=2/w^3+\kappa_3,\quad L_3=-6/w^4-\kappa_4,
$$
where $\kappa_j$ are the cumulants of the law in Section 11. Indeed differentiating $\log D(w)$ generates them with alternating signs.

To enclose them write the random rate as $I(z+\xi)$ with $I$ Bernoulli of mean $p=G/D$, independent of a centered $\xi$, $z\in[1,b]$, $|\xi|\le d=b-1$. Thus $m=pz$ and
$$
 \begin{aligned}
 \kappa_2&\in p(1-p)z^2+p[0,d^2],\\
 \kappa_3&\in p(1-p)(1-2p)z^3+[-4d^2,4d^2],\\
 \kappa_4&\in p(1-p)(1-6p(1-p))z^4+[-30d^2,30d^2].
 \end{aligned}
$$
To check the errors, expand $((I-p)z+I\xi)^j$. The term linear in $\xi$ averages to zero. The cubic error is at most $(3b+d)d^2$; the fourth central moment error at most $(6b^2+4bd+d^2)d^2$. For the fourth cumulant also subtract three variance squares, with additional error at most $3(2b^2/4+d^2)d^2$.

Finally $p\in[1/(1+a e^{bw}),1/(1+a e^w)]$ and $g_s\in wp[e^{-dw},e^{dw}]$. The two appearances of $z$ and $s$ in $u_s$ are bounded by independent intervals. No spectral mesh is used.

\newpage

## 13. Closing the band estimate

Divide successive derivatives of $g_s$ by $g_s$. With $u=u_s$ the resulting factors, starting at order 1, are
$$
 u,\quad u^2+L_1,\quad u^3+3uL_1+L_2,\quad
 u^4+6u^2L_1+3L_1^2+4uL_2+L_3 .
$$
On 100 equal closed cells covering $[1.4,2]$, **band.py** uses the preceding enclosures with ball arithmetic. If $J_i$ encloses $g_s^{(i)}$ for all active $s$ on one cell, it verifies that
$$
 3J_2 J_2+4J_1 J_3+(J_0-[0,0.84])J_4
 \quad\text{has lower endpoint greater than }0.19.
$$
The minimum computed lower endpoint was about 0.20569. Products here allow different active rates in each factor. This is the interval needed because
$$
 E^{(4)}/2=3\langle X'',X''\rangle+
 4\langle X',X'''\rangle+\langle X-Y,X^{(4)}\rangle
$$
is a double integral with that scalar combination and the same strictly positive kernel (5). This proves the strict inequality and hence the two-minimum bound.

### Sharpness and scope

For any nontrivial compact positive rate band, $w\mapsto\|B_w\|^2$ is positive inside and vanishes at both endpoints. Choose $w_c$ with negative derivative and then a true $w_*$ sufficiently near zero. By continuity $E'(w_c)<0$ and $w_*<w_c$. For fixed $w_*$ the sufficiently late derivative is positive: in the representation of Section 10 every $g_s(w)$ eventually lies below $g_s(w_*)$ and has negative derivative, uniformly, and the inner products are positive. Thus another strict minimum exists to the right of $w_c$ by analyticity, in addition to the true one. For three or more rates it is false. This proves sharpness even in arbitrarily narrow nontrivial bands. The argument does not supply a uniform separation in depth or location as the band shrinks.

This proof is for positive exponential **relaxation moduli**. A positive sum in a memory kernel of a generalized Langevin equation does not by itself make it the modulus used in (1).

\newpage

## 14. Sampling, references and limitations

The separated examples are robust as lower bounds on a sufficiently broad finite readout. Around each simple minimum choose a disjoint compact interval with a strictly positive second derivative and opposite derivative signs at its ends. On the union, truncation of the readout integral converges in $C^2$ in trial wait as the bounds tend to zero and infinity. This follows from the estimates in Section 1, also for the first two differentiated integrands. On a fixed compact readout in $\log t$, ordinary Riemann sums converge with the same two derivatives by uniform continuity. Hence all those minima persist for sufficiently broad and sufficiently finely sampled log windows. Positive-error minima stay positive by shrinking their neighborhoods first.

This gives no guarantee of the same count for a particular experimental time grid, noisy normalization or fitted modulus. Other weighting choices and nonlinearity may change the landscape. The results do not show that the reported experimental fits in [1] have spurious minima.

### Literature

1. M. Mandal, P. Acharya, M. Chakraborty, R. Mandal and S. Majumdar, [Kovacs memory without a peak in colloidal glass](https://arxiv.org/abs/2612.05461v1), especially the section on decoding and Fig. 3. The positive strain pair there is 3% and 0.6%. We import the ratio and normalization but replace the finite sum by (1) and impose a Maxwell spectrum.
2. A. Prados and J. J. Brey, [The Kovacs effect: a master equation analysis](https://arxiv.org/abs/0911.4015v2), [journal](https://doi.org/10.1088/1742-5468/2010/02/P02009), especially Section 4.2 on a single maximum. A response peak as readout time varies is different from a fit minimum as the trial wait varies.
3. M. Mandal et al., [Kovacs-like memory effect in a sheared colloidal glass: role of non-affine flows](https://doi.org/10.1039/D4SM01514B), [preprint](https://arxiv.org/abs/2501.02343v1), on two-step shear and linear response.
4. A. Degro and J. Dzubiella, [Kovacs memory in generalized Langevin dynamics: Signatures and timescales](https://arxiv.org/abs/2612.11231v1); A. Degro et al., [Memory Storage and Dissipation Select Maximal Kovacs Response](https://arxiv.org/abs/2612.26056v1). Related questions about peak delay and optimal preparation.

The sharp counting question is proposed here. The supplied results are offered for review. Equal proposer shares include guidance and computing resources; tools are recorded in the guide.
