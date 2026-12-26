# The nearest decay channel of a capillary wave

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Finite domain wave kinematics. Proposed question and results for review.*

## 1. A parent wave and two opposite twists

For deep-water capillary waves use units with dispersion $\omega(k)=|k|^{3/2}$ in two horizontal dimensions. A parent with $K=(1,0)$ can couple to daughters $p,K-p$. Their signed frequency mismatch is
$$
 F(x,y)=(x^2+y^2)^{3/4}+((1-x)^2+y^2)^{3/4}-1,\qquad p=(x,y).
 \tag{1}
$$
Use a square period cell of side $2\pi N$ for positive integer $N$. Let $\Theta=(U,V)$ be uniform on $[0,1)^2$. Allow
$$
 p=(j+\Theta)/N,\qquad j\in\mathbb Z^2.
$$
The second daughter is then in the opposite sector, since $K-p=((N,0)-j-\Theta)/N$. These are the wavevectors of two Bloch components with opposite phases $e^{\pm 2\pi i\Theta_i}$ under a period translation in direction $i$. Their product is periodic and the parent is periodic. This is an ensemble of perturbation sectors. It does not put three independently jittered modes in a strictly periodic box.

Inspect one oriented part of the decay curve:
$$
 J=[1/4,3/4],\qquad x\in J,\quad y>0.
$$
This selects comparable longitudinal components and excludes soft ends. The partner is below the axis, so we do not count an exchange of daughter labels a second time. We study detunings only; no independence of different pairs or dynamic linewidth model is assumed.

\newpage

## 2. A void probability at the level spacing

For each $x\in J$ let $h(x)>0$ solve $F(x,h(x))=0$. Write
$$
 q(x)=1/F_y(x,h(x)),\qquad \lambda=\int_J q(x)\,dx .
$$
Define the count and scaled minimum
$$
 \begin{aligned}
 X_N(w)&=\#\{p:\ x\in J,\ y>0,\ |F(x,y)|\le w/(2N^2)\},\\
 D_N&=2N^2\min_{p:\ x\in J,\ y>0}|F(x,y)|.
 \end{aligned}
$$
Both use the same shifted grid from Section 1. Use $+\infty$ for an empty minimum. The event $D_N>w$ is exactly $X_N(w)=0$.

**Question.** For every fixed $w>0$, is
$$
 \lim_{N\to\infty}\Pr_\Theta(D_N>w)=\exp(-\lambda w)\ ? \tag{2}
$$
No average in $N$, parent direction or dispersion parameter is taken. The probability involves only the two components of the common twist. A Poisson law for the full point process would suffice but is not requested.

**Results for review.** With $\mu=\lambda w$ we show
$$
 \mathbb E X_N=\mu+O_w(N^{-4}),\qquad
 \mathbb E[X_N(X_N-1)]=\mu^2+O_w(N^{-1}\log N).
 \tag{3}
$$
The geometry gives $0.35760510<\lambda<0.35760512$. We also extract the order $1/N$ correction for a class of weighted pair counts. In one explicit example its coefficient is $\pi^4/24-1$, despite the Poissonian pair limit. We give a rigorous small-cell check on the void itself, as well as numerical comparisons.

\newpage

## 3. Geometry of the resonant branch

For $t$ in a fixed neighborhood of zero write $h_t(x)$ for the positive solution at level $F=t$, and $q_t(x)=1/F_y(x,h_t(x))$. Subscripts on $h,q$ denote levels, not derivatives. We have $h=h_0$, $q=q_0$. The left side of (1) is strictly increasing in $y>0$, negative at $y=0$ and tends to infinity. Smoothness and uniform derivative bounds for $h_t,q_t$ follow by compactness. In fact
$$
 .3<h_t(x)<.4\qquad(|t|\le3/512,\ x\in J).
$$
It suffices by convexity and reflection to check $F(1/4,.3)<-3/512$ and $F(1/2,.4)>3/512$.

Away from the origin the Hessian eigenvalues for $|p|^{3/2}$ are $\tfrac34|p|^{-1/2}$ and $\tfrac32|p|^{-1/2}$. Hence
$$
 -h_t''=\frac{(1,h_t')\,\nabla^2 F\,(1,h_t')^T}{F_y}\ \ge c_0>0 .
 \tag{4}
$$
In particular the slope is strictly decreasing and the height is largest at the center. Also $|h_t'|<1$. For instance at $x\le1/2$ put $A=(x^2+y^2)^{-1/4}$ and $B=((1-x)^2+y^2)^{-1/4}$ at $y=h_t(x)$. Then $A\ge B$ and
$$
 0\le h_t'=\frac{(1-x)B-xA}{y(A+B)}\le\frac{1/2-x}{y}<1.
$$
Section 12 checks $0.507<h'(1/4)<0.508$, so the range of slopes contains $[-1/2,1/2]$ in its interior.

\newpage

## 4. Unfolding the common twist

Let $f$ be either one or a real bounded weight on $J$ as specified below. Give each point counted by $X_N(w)$ weight $f(x)$. Write $M_N(f)$ for the expected sum of weights and $P_N(f)$ for the expected sum of products over **ordered distinct** pairs. For $W=[-w/2,w/2]$,
$$
 M_N(f)=\int_W\int_J f(x)q_{u/N^2}(x)\,dx\,du
       =w\int_J f q+O_{f,w}(N^{-4}). \tag{5}
$$
Indeed summation over the first grid index and integration over $\Theta$ is $N^2$ times integration in the plane. Change vertical variable to $u=N^2F$ and use symmetry of $W$ for the linear Taylor term. All identities for thin strips hereafter hold for sufficiently large $N$ at fixed $w$.

For the second point the difference vector must be $(a,b)/N$ with $a,b$ integers. If $a=0$, no distinct second point can occur since each vertical band has length $O_w(N^{-2})$. Fix $0<|a|<N/2$, set $d=a/N$ and write $J_d=J\cap(J-d)$. A single-point overlap of endpoints at $|a|=N/2$ is negligible. Put
$$
 D(x)=h_{v/N^2}(x+d)-h_{u/N^2}(x),
 \qquad x\in J_d,\quad u,v\in W .
$$
Because $D'=d\int_0^1 h''(x+rd)\,dr+O_w(N^{-2})$, (4) gives $|D'|\asymp |d|$ uniformly. The derivative has sign opposite to $a$. The equation $D(x)=b/N$ thus has at most one solution for a prescribed $u,v,a,b$.

\newpage

## 5. The pair identity

Define
$$
 A_d(x)= f(x)f(x+d)\,q_{u/N^2}(x)q_{v/N^2}(x+d),
 \qquad S(x)=D(x)/d .
$$
Dependence on the levels and $N$ is implicit. On the slope interval $S(J_d)$ define
$$
 H_{N,a}(s)=
 \frac{A_d(x)}{|S'(x)|},\qquad x=S^{-1}(s),
$$
and take it zero elsewhere. Use the interior values at endpoints. For positive integer $k$ set
$$
 Q_k(H)=\frac1k\sum_{b\in\mathbb Z}H(b/k),\qquad
 I(H)=\int_{\mathbb R}H(s)\,ds.
$$
Then
$$
 P_N(f)=\frac1N\sum_{0<|a|<N/2}\int_{W^2}
       Q_{|a|}(H_{N,a})\,du\,dv . \tag{6}
$$

To prove this, unfold only the first point. The second is its translate for each difference index. Pass from $(x,y)$ to the two levels $u=N^2F(x,y)$, $v=N^2F(x+d,y+b/N)$. The absolute Jacobian on this band is
$$
 N^4 |D'(x)|/(q_{u/N^2}(x)q_{v/N^2}(x+d)).
$$
Invertibility on the image follows from Section 4. The contribution after unfolding is $N^{-2} A_d(x)/|D'(x)|$ at the root, or zero if absent. An endpoint equality has measure zero in $(u,v)$. Substitute $D'=dS'$ and $S(x)=b/a$, reversing the vertical index when $a<0$. This proves (6). In particular $I(H_{N,a})=\int_{J_d} A_d(x)\,dx$ is its continuum analogue.

\newpage

## 6. A hard angular window

Take $f=1$. All $S$ have derivative bounded away from zero in magnitude and bounded derivatives through order three. Indeed the unperturbed divided difference of heights has such bounds by smoothness and (4), and the perturbations after division by $d$ are $O_w(1/(N|a|))$ in these norms. The $H_{N,a}$ have uniformly bounded variation, including their two possible endpoint jumps: their suprema and interior derivatives are bounded and all supports lie in one bounded interval.

Comparing each lattice rectangle with its integral gives
$$
 |Q_k(H)-I(H)|\le \operatorname{Var}_{\mathbb R}(H)/k
$$
for these functions (here $\operatorname{Var}$ denotes total variation). Thus replacing $Q$ by $I$ in (6) costs $O_w((\log N)/N)$.

In the remaining expression integrate in $u,v$ first. With $B_N(x)=\mathbf1_J(x)\int_W q_{u/N^2}(x)\,du$, define
$$
 R_N(d)=\int_{\mathbb R} B_N(x)B_N(x+d)\,dx .
$$
The result after replacement is $N^{-1}\sum_{a\ne0}R_N(a/N)$. These correlations have uniformly bounded variation: integrate the translated variation bound against $|B_N|$. Restoring the zero term costs $O_w(1/N)$; passing to an integral costs the same. Finally
$$
 \int R_N=M_N(1)^2 .
$$
This proves (3). In particular the limiting variance is the mean. The argument uses the same two twists for the entire set of wavevectors; supplying an independent shift per column would give a different probabilistic model.

\newpage

## 7. What the two moments imply

Let $p_N(w)=\Pr(X_N(w)=0)$. Cauchy–Schwarz gives
$$
 \Pr(X_N>0)\ge\frac{(\mathbb E X_N)^2}{\mathbb E X_N^2}.
$$
The first two inclusion-exclusion bounds use
$X_N-\binom{X_N}{2}\le\mathbf1_{\{X_N>0\}}\le X_N$.
In particular, for $\mu=\lambda w$,
$$
 \begin{aligned}
 \max(0,1-\mu)&\le\liminf_N p_N(w)\\
 &\le\limsup_N p_N(w)
 \le\min\left(\frac1{1+\mu},1-\mu+\frac{\mu^2}{2}\right).
 \end{aligned}
$$
Thus the $D_N$ are asymptotically tight with no limiting mass at zero. They have the proposed short-window slope in the sense of first taking upper and lower limits in $N$ and then letting $w$ tend to zero.

The two factorial moments alone do not determine a void law. For instance at mean one both a Poisson variable and a variable equally likely to be zero or two have factorial second moment one.

**Where the argument stops.** At a crossing in Section 5, an additional daughter indexed by difference $(a',b')$ must satisfy
$$
 |F(x+a'/N,h_{u/N^2}(x)+b'/N)|\le w/(2N^2)
$$
with the same $x$ already fixed by the first two levels, and satisfy the same patch restriction. There is no third twist to integrate out. The estimates above do not control the resulting correlations of three or more near resonances.

\newpage

## 8. A finite-size correction for weighted pairs

We can identify the leading correction when $f$ is compactly supported in the interior of $J$ and belongs to $W^{2,1}(\mathbb R)$ with its continuously differentiable representative. Define on the slope axis
$$
 H(s)=\frac{f(x)^2q(x)^2}{-h''(x)},\quad x=(h')^{-1}(s)
$$
for $s\in h'(J)$ and zero elsewhere. We claim
$$
 \begin{split}
 \lim_{N\to\infty}N[P_N(f)-M_N(f)^2]
 =w^2\left[-I(H)+2\sum_{a=1}^\infty
          \big(Q_a(H)-I(H)\big)\right].
 \end{split} \tag{7}
$$
All sums of quadrature errors on this page converge absolutely. In this formula we compare to a Poisson random measure with the **same first intensity**, for which the ordered distinct-pair mean of products is exactly the squared mean weight.

For any compactly supported $G\in W^{2,1}(\mathbb R)$ the trapezoid estimate gives
$$
 |Q_k(G)-I(G)|\le k^{-2}\|G''\|_1.
$$
Indeed on a cell of length $1/k$ the variation of the first derivative bounds its deviation from the mean derivative. Integrate twice in the estimate of the interpolation error and sum the cell bounds.

For our weights the zero extensions of $H_{N,a}$ have uniformly bounded second derivatives in $L^1$. The products defining $A_d$ have uniform $W^{2,1}$ bounds by translation, the product rule and boundedness of $f,f'$ and of the smooth factors on their intervals. Both $A_d$ and its derivative vanish at the ends. The change of variables by $S$ uses bounded derivatives through order three and a uniformly bounded reciprocal derivative. These estimates are uniform also in the two levels.

\newpage

## 9. Why rational slopes enter

For fixed nonzero integer $a$, $S\to h'$ with its first two derivatives as $N\to\infty$. The slightly shortened domain contains any fixed compact subinterval of the interior for large $N$. Compact support of $f$, continuity of the factors and strict monotonicity then give $H_{N,a}\to H$ uniformly, with supports in a fixed compact interval. This convergence is uniform in $u,v\in W$.

Consequently, after multiplying the difference between (6) and its continuum replacement by $N$, dominated convergence with majorant $C/a^2$ gives precisely
$$
 2w^2\sum_{a=1}^\infty (Q_a(H)-I(H)).
$$
The continuum part again uses $R_N$ from Section 6, now with $B_N=f\int_W q_{u/N^2}\,du$ supported inside $J$. Its second derivative in the translation variable satisfies
$$
 \|R_N''\|_1\le\|B_N\|_1\|B_N''\|_1=O(1).
$$
Thus the full sum including $a=0$, divided by $N$, differs from $M_N(f)^2$ by $O(N^{-2})$. The omitted term in the scaled expression tends to
$$
 -\lim_N R_N(0)=-w^2\int_J f(x)^2 q(x)^2\,dx=-w^2 I(H).
$$
This proves (7).

For small horizontal separations $a/N$, the allowed secant slopes $b/a$ are sampled on a coarse grid even as $N$ grows. This is the origin of the residual sum. Replacing both sums by integrals without keeping the fixed-$a$ contributions would incorrectly predict only the negative correction for the missing column.

\newpage

## 10. An example with a positive correction

Let $H$ now be the probability density of a sum of four independent uniforms on $[-1/8,1/8]$. These auxiliary uniforms merely specify a deterministic weight. This density is supported on $[-1/2,1/2]$ and belongs to $C^2$. For $u=4|s|$ it equals
$$
 H(s)=\tfrac23\left[(2-u)_+^3-4(1-u)_+^3\right],
$$
as follows by convolving four interval indicators, or differencing a truncated cubic four times. Put
$$
 f(x)=q(x)^{-1}\sqrt{(-h''(x))H(h'(x))}.
$$
By Section 3 this is compactly supported in the interior. At each outer support edge the square root turns on like the distance to power $3/2$, so the second derivative is integrable and the first is continuous. This is an admissible example for (7) with exactly the indicated $H$ and $I(H)=1$.

Use the Fourier convention $e^{-2\pi i\xi s}$. The transform is
$$
 \widehat H(\xi)=\left(\frac{\sin(\pi\xi/4)}{\pi\xi/4}\right)^4 .
$$
Expanding the periodization in Fourier series gives $Q_a(H)=\sum_{m\in\mathbb Z}\widehat H(am)$. Absolute convergence follows from the fourth power decay. Hence the coefficient of $w^2$ in (7) is
$$
 -1+\frac{4\cdot4^4}{\pi^4}
 \sum_{a,m\ge1}\frac{\sin^4(\pi am/4)}{a^4m^4}.
$$
For odd $a,m$ the sine power is $1/4$; for one odd and one twice odd it is one; otherwise it vanishes. The double sum is $(1/4+2/16)(\pi^4/96)^2$. The coefficient is **$\pi^4/24-1$**, about $3.05871$.

\newpage

## 11. Computing a void without simulating phases

For $N$ divisible by four condition on $U$. Almost surely the horizontal indices are $j=N/4,\ldots,3N/4-1$. Put $t=w/(2N^2)$ and $x=(j+U)/N$. For sufficiently small $t$ this column contributes to a hit if and only if $V$ belongs to the projection of
$$
 [\,N h_{-t}(x),\,N h_t(x)\,]
$$
onto the unit circle modulo one. Therefore the void probability is the integral in $U$ of one minus the length of the union of these arcs. Wraparound must be retained.

**A rigorous check.** Take $N=16$, $w=3$, so $t=3/512$. Each unwrapped endpoint has derivative in $U$ bounded by one by Section 3. Moving an interval changes its projection by symmetric difference at most the sum of absolute endpoint displacements, by first bounding this on the line. The conditional void is thus Lipschitz with constant at most 16, regardless of how many arcs overlap. The exceptional choice of horizontal indices at $U=0$ does not affect integration.

Use $m=8192$ horizontal midpoint samples. At each sample enclose the unwrapped endpoints within one unit of the grid of step $2^{-37}$ using monotonicity and directed interval tests on (1). The script **check_void.py** computes the union length with rounded integer endpoints, splitting any wraparound. The resulting average and total error allowance are
$$
 \frac{40396935561687}{140737488355328},\qquad
 \frac{16}{4m}+\frac{16}{2^{37}},
$$
respectively, by integration of the Lipschitz bound from each midpoint and the endpoint estimate. Hence
$$
 0.2865<\Pr(D_{16}>3)<0.2876.
$$
The proposed limiting survival is about $0.3420$. A discrepancy at one size is no disproof of (2).

\newpage

## 12. Density certificate

The script **density.py** uses 130-bit real balls to enclose
$$
 \lambda=2\int_{1/4}^{1/2} q(x)\,dx
$$
on 4096 equal subintervals. Approximate heights at endpoints and midpoints are bracketed by adding and subtracting $2^{-42}$, verifying both signs of (1) independently of the guess. Monotonicity from Section 3 gives height enclosures throughout each cell.

Here are the derivative formulas for reproducing the error bound. In each summand set $a=x-i$ with $i=0,1$, $y=h(x)$, $p=h'(x)$, $R=a^2+y^2$. With $v=F_y=\tfrac32\sum yR^{-1/4}$ one has
$$
 p=-\frac{3}{2v}\sum a R^{-1/4},\qquad
 p'=-\frac{3}{2v}\sum R^{-1/4}
 \left(1+p^2-\frac{(a+yp)^2}{2R}\right).
$$
Put $T=2(a+yp)/R$, $B=2(1+p^2+yp')/R$. Along the graph,
$$
 \begin{aligned}
 v'&=\tfrac32\sum R^{-1/4}(p-yT/4),\\
 v''&=\tfrac32\sum R^{-1/4}
 \left[p'-pT/2+y(5T^2/16-B/4)\right],\\
 q''&=2(v')^2/v^3-v''/v^2 .
 \end{aligned}
$$
For cell length $l$ add $l^3\sup|q''|/24$ as a midpoint error radius. Summing gives the interval stated in Section 2. The same calculation at the left endpoint verifies the strict slope margins needed for the example. The absolute slope there is about $0.50771435$, only slightly above $1/2$.

\newpage

## 13. Independent numerical checks

**Vertical arcs.** The script **voids.py** computes conditional counts by a sweep of sorted endpoints after bisecting the detuning equation. Integrating the multiplicities over $V$ gives the conditional mean and factorial second moment as well as the void. The table uses 4096 horizontal midpoints; the script also prints the 2048-point version.
$$
 \begin{array}{c|cc|cc}
 &\multicolumn{2}{c|}{w=1}&\multicolumn{2}{c}{w=3}\\
 N&\text{void}&\text{factorial 2}&\text{void}&\text{factorial 2}\\\hline
 16&.68624&.08770&.28704&.82818\\
 32&.69490&.11132&.31980&1.00195\\
 64&.69698&.12098&.33289&1.08885\\
 128&.69922&.12518&.34109&1.12650\\
 256&.69876&.12560&.34152&1.13211\\\hline
 \text{Poisson}&.69935&.12788&.34204&1.15093
 \end{array}
$$
The approach need not be monotone. In particular the $w=1$ void at 128 is closer to the predicted value than the one at 256.

**Curve intersections.** For Section 10 and $w=1$, **crossings.py** solves for the intersections in (6) at Gauss nodes in the two detuning variables. Subtracting $(\int f q)^2$ instead of $M_N(f)^2$ changes the scaled result by $O(N^{-3})$. The resulting estimates of the coefficient are
$$
 \begin{array}{c|ccccc}
 N&32&64&128&256&512\\\hline
 &3.02035&3.00777&3.03359&3.04997&3.05521
 \end{array}
$$
These two calculations are diagnostics only. They are not used to prove any asymptotic statement.

\newpage

## 14. Relation to other questions

- E. A. Kochurin and A. O. Korotkevich, [Simulation of capillary wave kinetics in a turbulent state](https://arxiv.org/abs/2612.18493v1), Sections I–II, discuss grid effects and the continuum resonance curve. See also Y. Pan and D. K. P. Yue, [quasi-resonant kinetic equation](https://doi.org/10.1017/jfm.2017.106), and T. Singla, J.-B. Gorce and E. Falcon, [finite-system size effects](https://arxiv.org/abs/2601.09355).
- [Zenodo 22165649](https://doi.org/10.5281/zenodo.22165649), *The detuning floor of lattice capillary waves is an order statistic, not an arithmetic bound*, reports numerical statistics on a different ensemble: distinct detunings across integer triads with a growing size cutoff. We keep one parent fixed, vary a common twist and count actual daughter channels. No conclusion here concerns the untwisted minimum over all parents.
- S. Schlie, [On the randomized lattice-point count problem](https://arxiv.org/abs/2611.16769), Section 4.2, reviews related Poisson questions and the planar first and second moments of Cheng, Lebowitz and Major. See also L. Colzani, B. Gariboldi and G. Gigante, [Variance of lattice point counting in thin annuli](https://arxiv.org/abs/1807.06889), Theorem 1. Our patch is bounded by level curves of (1), not two homothetic dilates of a closed oval.
- [PC-90994](https://openrsi.foundation/openrsi-physics/commons/p/PC-090994/) asks about angular symmetry of a stationary continuum cascade. The issue here precedes any dynamical closure: does a randomly chosen sector even supply a near-resonant channel at the specified linewidth?

We propose (2) for this capillary model. The analogy with random annuli and the numerical data motivate it; neither establishes it. The literal boundary condition in a laboratory tank may differ from the opposite Bloch sectors used here.
