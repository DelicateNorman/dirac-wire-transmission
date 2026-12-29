# Transmission through a wire of random signs

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Consider a one-dimensional Dirac wire whose mass is constant within each unit cell and takes either sign with equal probability, independently in different cells. A wave at zero energy sees only the sum of the signs. At a small positive energy, the **order** of the signs matters. We calculate the leading mean transmission at the crossover where the logarithm of inverse energy grows like the square root of the length. We ask for the next term at a fixed sequence of individual energies.

## Model

Let $\xi_1,\ldots,\xi_N$ be independent fair signs and put $\xi(x)=\xi_j$ for $j-1<x<j$. For energy $E>0$ solve
$$
 M'=
 \begin{pmatrix}\xi(x)&-E\\ E&-\xi(x)\end{pmatrix} M,
 \qquad M(0)=I.
$$
With massless leads the power transmission is
$$
 T_N(E)=\frac{4}{2+\|M(N)\|_F^2}
$$
where the squared Frobenius norm sums all four squared entries. Equivalently multiply the cell exponentials in propagation order, the first cell on the right. These definitions fix all units. We take **no energy average**.

## Question

Put $N=4m^2$, $E=e^{-2m}$, and
$$
 C=\sqrt{2/\pi}
 \left(\sum_{k\in\mathbb Z}(-1)^k e^{-k^2/2}\right)
 \left(\sum_{j\in2\mathbb Z}\operatorname{sech}^2 j\right).
$$
Determine the finite limit, or prove that no finite limit exists, of
$$
 N\left(\mathbb E T_N(E)-\frac C{\sqrt N}\right)
 \quad\text{as integers }m\to\infty .
$$
A characterization permitting arbitrarily tight bounds would suffice. The square lengths fix the parity and place the half-logarithm of inverse energy exactly on an integer mass level.

\newpage

# 1. Results for review

Write $E_N=\exp(-u\sqrt N)$ with $u>0$ fixed. Set
$$
 H(u)=\sum_{k\in\mathbb Z}(-1)^k e^{-k^2u^2/2}.
$$

**Theorem 1.** For each fixed $p>0$,
$$
 \boxed{\displaystyle
 \mathbb E[T_N(E_N)^p]
 =\frac{\sqrt{2/\pi}\,H(u)}{\sqrt N}
 \sum_{j\equiv N\ (2)}\operatorname{sech}^{2p}j
 +O_{p,u}\left(\frac{(\log N)^6}{N}\right).}
 \tag{1}
$$
The sum is over all integers of the indicated parity. $H(u)$ is the probability that a standard Brownian bridge stays between $-u/2$ and $u/2$ during one time unit. In particular, the remaining expression in the question is $O((\log N)^6)$.

**Theorem 2.** For the same scaling,
$$
 \frac{-\log T_N(E_N)}{2\sqrt N}\ \Longrightarrow\ Z_1 .
 \tag{2}
$$
For a standard Brownian motion $B$ let $R_t=B_t+D_t-U_t$ be its reflection in $[-u/2,u/2]$ starting at zero. The nondecreasing continuous regulators $D,U$ start at zero and increase only at the lower and upper boundaries respectively. Then
$$
 Z_t=|R_t|+D_t+U_t .
$$
At an independent exponential time of rate $s>0$, $Z$ has an exponential law of rate $\sqrt{2s}\tanh(u\sqrt{2s}/2)$.

The two statements concern different scales. Most realizations have exponentially small transmission in $\sqrt N$. Fixed positive moments depend on the rare realizations with transmission of order one. Weak convergence in (2) alone does not give (1).

## Transfer convention

The real system is a Dirac equation. With $J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ and $D=\operatorname{diag}(1,-1)$ its Hamiltonian is $-J\partial_x+\xi JD$. For zero mass the two circular vectors $(1,\mp i)/\sqrt2$ propagate with opposite phases and opposite unit currents in this normalization. The transfer matrix is real with determinant one by the zero trace of the coefficient. In the circular basis it has entries of the form
$$
 \begin{pmatrix}\alpha&\bar\beta\\\beta&\bar\alpha\end{pmatrix},
 \qquad |\alpha|^2-|\beta|^2=1 .
$$
Eliminating the incoming amplitude from the right gives transmission $1/|\alpha|^2=4/(2+\|M\|_F^2)$.

# 2. Comparing the transfer to paths with switches

Write $L=\log N$, $b=u\sqrt N/2$ and $S(x)=\int_0^x\xi(y)\,dy$. Bounds below are for large $N$ with fixed $u$. They apply either to the whole sample or to a fixed terminal segment of integer length $n\in[N/2,N]$, with local coordinate starting at zero, $S$ reset to zero and the energy still $e^{-2b}$. Denote its transfer by $M$.

A path starts in a row $\sigma\in\{+1,-1\}$ of the diagonal part. It changes sign at $k$ ordered times $t_1,\ldots,t_k$ between zero and $n$. Its score is
$$
 \sum_{j=0}^{k}\sigma(-1)^j[S(t_{j+1})-S(t_j)]-2bk,
 \qquad t_0=0,\quad t_{k+1}=n.
 \tag{3}
$$
Use the closed simplex for maxima, including coincident times. Let $A_{\sigma,k}$ be the maximum and $A_\sigma=\max_{k\ge0} A_{\sigma,k}$. The maximum is finite and attained since the unsigned integral is at most $n$.

Expand the transfer in the off-diagonal matrix $E_N J$ about the diagonal evolution. The term of order $k$ from initial column $\sigma$ contributes only in final row $\sigma(-1)^k$. It equals the integral of the exponential of (3) over the ordered simplex, up to a single sign. This follows by successive variation of constants. The absolute sum converges since the term is bounded by $e^n(nE_N)^k/k!$. In particular cancellation within a matrix entry can occur only **between different counts of the same parity**.

\newpage

## An event of controlled oscillations

Except on a set of probability $O(N^{-5})$, all increments satisfy
$$
 |S(y)-S(x)|\le C_0\sqrt{(|y-x|+1)L}.
 \tag{4}
$$
For integer endpoints use the exponential bound for sums of fair signs and a union bound over at most $(N+1)^2$ intervals. Extend by linear interpolation, increasing $C_0$. We may also assume this for segments extracted from the whole walk.

By Cauchy's inequality the unsigned sum of the absolute increments in (3) is at most
$C_0\sqrt{(k+1)(N+k+1)L}$. Thus there is a constant $K$ depending only on $u,C_0$ such that for $k>KL$ this is at most $bk$ for all large $N$. Indeed the ratio to $\sqrt N k$ is $O(\sqrt{L/k}+\sqrt{L/N})$. The total of the corresponding absolute integrals is at most
$\sum_{k>KL} e^{-bk}N^k$, negligible even compared with $e^{-C_0\sqrt{(N+1)L}}$. The latter is a lower bound on the zero-switch exponential on (4). Hence the maximum for either starting sign has $k\le KL$.

Fix $W=C_1 L^2$ with a sufficiently large constant, say $C_1>10(K+1)$. Call a count close for $\sigma$ if $A_{\sigma,k}\ge A_\sigma-W$. Only counts up to $KL$ are close. Choose a small fixed $\gamma>0$ and put $d=\lfloor\gamma N/L\rfloor$. On (4), every interval of length at most $10d$ has absolute increment less than $b/4$ by taking $\gamma$ small.

In any maximizing path for a close count, successive switches are more than $10d$ apart. Otherwise deleting the pair saves $4b$ while losing at most $b/2$ from the walk increment. The same argument deleting just the last switch places it more than $10d$ from the right endpoint. These deletions use the maximum over both final rows. The first switch may be at zero.

\newpage

# 3. Estimating the cancellation event

**Claim.** The probability that (4) holds and some starting sign has distinct close counts of the same parity is $O_u(L^{11/2}/\sqrt N)$.

Fix two such counts and maximizing paths. The longer list has at least two more switches than the shorter. At most one switch of the longer list can be within $3d$ of each switch of the shorter list, and at most one more can be within $3d$ of zero. None is within $3d$ of the terminal point. Thus some switch of the longer list has no other switch of either list within $3d$, and has this clearance from both ends. On one side of it the signs of the paths are opposite for a distance $3d$. There is a whole grid interval $[jd,(j+1)d]$ strictly inside that stretch.

For a fixed grid interval and a specified sign there, maximize (3) for the given count subject to keeping that sign throughout the open interval and making no switch there. Switches at the endpoints can be handled by assigning them to the exterior pieces. Conditional on the exterior increments this constrained maximum is a fixed quantity plus the specified sign times the sum of the $d$ interior increments. This follows by separating the score into the three intervals, maximizing on the two exterior ones for each feasible allocation of switches, then maximizing over allocations. The allocation constraint depends only on the signs and count. An infeasible specification is discarded.

For the grid interval supplied by the two maximizing paths the constrained maxima are the original maxima. Their difference has absolute value at most $W$ and is an exterior constant plus or minus twice a sum of $d$ independent fair signs. The maximum atom of this sum is $O(d^{-1/2})$ by the central binomial estimate. Thus for any fixed specification the probability is $O((1+W)/\sqrt d)$. We have at most $O(L)$ blocks, $O(L^2)$ count pairs and a bounded number of sign specifications. The union bound proves the claim. The conditioning did not impose (4) on the interior.

## Column estimates outside that event

Suppose (4) holds and the cancellation event is absent. For $\sigma=\pm1$ let $a_\sigma$ be the Euclidean norm of the corresponding column of $M$. Then
$$
 A_\sigma-O_u(L)\ \le\ \log a_\sigma\ \le\ A_\sigma+O_u(L^2).
 \tag{5}
$$
The upper bound uses the integral bound $e^{A_{\sigma,k}}N^k$ and the tail estimate. For the lower bound choose one maximizing count and path. Vary each switch independently within one unit, taking an interval of length one on a side that stays in the time domain. The switches remain ordered and the score drops by at most $2k$ because $S$ is one-Lipschitz. Thus this term has magnitude at least $e^{A_\sigma-2k}$, also true for $k=0$. All other terms in the same entry have smaller scores by at least $W$ or belong to the negligible tail. Their total is less than half this lower bound by the choice of $C_1$. This proves (5).

\newpage

# 4. Resolving the rare transmitting samples

The event in Section 3 is already rare enough for weak convergence. To compute the mean we need one additional factor of order $N^{-1/2}$ up to logarithms. A short independent entrance segment provides it.

Write $\mathcal T(M)=4/(2+\|M\|_F^2)$ and
$D(x)=\operatorname{diag}(e^x,e^{-x})$ in the rest of the note. Multiplying $M$ on either side by $I+O(\epsilon)$ in operator norm changes $\mathcal T(M)^p$ by a relative $O_p(\epsilon)$ when $\epsilon$ is small. Indeed both Frobenius norms are within factors $1\pm C_0\epsilon$ of each other.

## Small oscillations from an endpoint

For any segment of length $n$ between one and $N$ let $s=S(n)$ and define
$$
 B_f=\max_{0\le x\le n}|S(x)|,\qquad
 B_r=\max_{0\le x\le n}|S(n)-S(x)|.
$$
If $B_f\le b-W$, then
$$
 M=D(s)(I+O(Ne^{-2W})).
 \tag{6}
$$
In fact, on separating $D(S(x))$ from the left of the evolving matrix, the remaining generator has norm at most $E_N e^{2B_f}$. The integral equation bounds the norm difference from the identity by $\exp(Ne^{-2W})-1$. Likewise, if $B_r\le b-W$,
$$
 M=(I+O(Ne^{-2W}))D(s).
 \tag{7}
$$
For (7) one can reverse the order of the cells and transpose their individual generators, which only changes the sign of the off-diagonal perturbation and uses the reversed cumulative walk.

## Conditional entrance estimate

Use $m$ temporarily for the entrance length $m=\lfloor\epsilon_0 N/L\rfloor$ with a sufficiently small fixed $\epsilon_0>0$ depending on $u$. Use $P$ for its transfer, $X$ for its sign sum, and $M,s,B_r$ for the independent **remaining** segment. Hence $S_N=X+s$ is the full sum and $MP$ the full transfer.

The chance of the entrance violating $\max |S(x)|\le b/4$ is $O(N^{-5})$ by the same exponential bound as in (4), on taking $\epsilon_0$ small. Call violation a bad entrance. Otherwise (6) applies. For fixed $M$, the column norms satisfy $a_+a_-\ge1$ by the unit determinant. Thus
$$
 \mathcal T(MD(X))^p
 =\left(\frac4{2+a_+^2e^{2X}+a_-^2e^{-2X}}\right)^p
 \le C_p(a_+a_-)^{-p}
 e^{-2p|X+\frac12\log(a_+/a_-)|}.
$$
Averaging by the maximum atom bound on $X$ yields
$$
 \mathbb E[\mathcal T(MP)^p\,1_{\{\text{good entrance}\}}\mid M]
 \le C_p m^{-1/2}(a_+a_-)^{-p}.
 \tag{8}
$$
The bound is unchanged if we condition on the entire remaining segment, and $\operatorname{sech}^{2p}(X+s)$ has the same bound without the product factor.

## Three cases for the remaining segment

Define the full reversed maximum
$$
 B_N=\max_{0\le j\le N}|S_N-S_j|,\qquad
 S_j=\xi_1+\cdots+\xi_j,\quad S_0=0.
$$
We claim
$$
 \mathbb E\left|T_N(E_N)^p-
 1_{\{B_N<b\}}\operatorname{sech}^{2p} S_N\right|
 \le C_{p,u}\frac{L^6}{N}.
 \tag{9}
$$

* If $B_r<b-W$, (6) and (7) on the good entrance give $\mathcal T(MP)^p=\operatorname{sech}^{2p}(X+s)(1+O_p(Ne^{-2W}))$. On that entrance the indicator is one unless $|S_N|\ge3b/4$, in which case the comparison term is exponentially small in $\sqrt N$. Bad entrances cost $O(N^{-5})$.

* If $|B_r-b|\le W$, the probability of this condition on the remaining segment is $O_u((1+W)/\sqrt N)$. The reversed walk has the original law. By reflection at its first visit to a positive integer $a$, the probability that its one-sided maximum is at least $a$ is $\Pr(S_n\ge a)+\Pr(S_n>a)$, where $S_n$ denotes a fresh walk of length $n$. Hence each atom of the maximum is $O(n^{-1/2})$. Apply this on both sides. The conditional bounds (8) for the two terms of (9) now give a total $O_{p,u}(L^{5/2}/N)$, plus bad entrances.

* If $B_r>b+W$ then $B_N>b$. The cancellation event in Section 3 for the remaining segment costs $O_{p,u}(m^{-1/2}L^{11/2}/\sqrt N)=O_{p,u}(L^6/N)$ by (8). Violations of (4) or bad entrances again cost $O(N^{-5})$. Otherwise a single switch at a point attaining $B_r$ improves the zero-switch score by $2(B_r-b)$ for one of the two initial signs. The two zero-switch scores sum to zero. Thus (5) gives $\log(a_+a_-)\ge2W-O_u(L)$ and (8) makes the remaining contribution negligible.

This proves (9). The entrance estimate did not use a random change in energy or cell length. It controls even a remaining segment that is exactly resonant.

\newpage

# 5. Counting confined bridges

The reversed walk has the same joint law of terminal value and absolute maximum as an ordinary walk. Write $K_0=\lceil b\rceil$ and let $p_N(x)$ be the probability of terminal value $x$. For $|j|<K_0$ the probability of ending at $j$ without reaching either boundary $\pm K_0$ is
$$
 \sum_{r\in\mathbb Z}(-1)^r p_N(j+2K_0 r).
 \tag{10}
$$
Indeed this expression satisfies the one-step recursion on the interval, vanishes at both endpoints by reflection symmetry and has a unit source at zero at time zero, using fixed $K_0$ in the recursion. Integer $b$ is handled by the strict inequality in (9).

For $j\equiv N\pmod 2$ the local estimate
$$
 p_N(j)=\sqrt{\frac{2}{\pi N}}e^{-j^2/(2N)}+O(N^{-3/2})
$$
is uniform in $j$. To see this use the integral of $\cos^N t\cos(jt)$ on $[0,\pi/2]$ multiplied by $2/\pi$. Near zero the replacement of $\cos^N t$ by $e^{-Nt^2/2}$ costs at most $C_0 Nt^4e^{-Nt^2/2}$ by the Taylor expansion of $\log\cos t$. The rest and the added Gaussian tail are exponentially small.

For $|j|\le C_p L$ truncate (10) to $|r|\le C_u\sqrt L$. The discarded part is $O(N^{-3})$ for a sufficiently large constant, by the exponential random walk bound and the analogous Gaussian estimate. In the main Gaussian sum replace $(j+2K_0r)/\sqrt N$ by $ur$, at cost $O_u((1+|j|)/\sqrt N)$ in the sum before its normalizing factor. Indeed each difference is bounded by a constant times $(|j|+|r|)(1+|r|)e^{-c_u r^2}/\sqrt N$ by the mean value theorem. The probability in (10) is therefore
$$
 \sqrt{\frac{2}{\pi N}}H(u)+O_u((1+|j|)/N).
$$
Multiplication by the summable weights $\operatorname{sech}^{2p}j$ and summation over the allowed parity gives (1) by (9), since the tails beyond $C_p L$ cost $O(N^{-3})$ on choosing $C_p$ sufficiently large. The Brownian bridge interpretation follows by the same image sum for the killed Gaussian kernel on $(-u/2,u/2)$ at duration one, divided by the free kernel at zero. The Gaussian image formula also follows by the heat equation with zero endpoint values and a unit point source.

\newpage

# 6. A limit for typical log transmission

For a continuous path $f$ on $[0,t]$ starting at zero, let $Z_t(f)$ be the supremum of the signed increment sum in (3) with cost $u$ per switch and both initial signs allowed. The two time variables in this definition are now $0$ and $t$. This is a continuous functional in the uniform norm. Indeed on every sufficiently short interval oscillations of $f$ and of all uniformly close paths are less than $u/2$. Removing consecutive switches on such an interval improves the score. Thus only bounded counts need be considered locally, and the maxima for fixed counts are Lipschitz.

By (5) applied to the full sample,
$$
 \frac{-\log T_N(E_N)}{2\sqrt N}
 =Z_1(S(N\,\cdot)/\sqrt N)+o_{\mathbb P}(1).
$$
In fact the log Frobenius norm differs from the larger log column norm by at most $(\log 2)/2$, and the transmission formula changes this by at most another bounded quantity. The invariance principle for the fair walk now gives the limit $Z_1(B)$.

## The two boundaries

For the functional just defined, let $F_\pm(t)$ be the optimum with the terminal sign prescribed and the starting sign free. Switching at the endpoint is allowed. On a straight segment with increment $d$ the update is to add $d$ to $F_+$ and subtract it from $F_-$, then raise the smaller value if necessary to keep the gap at most $u$. This follows because any profitable switch within a monotone segment can be taken at one of the ends. The initial pair is $(0,0)$ and an initial switch is unnecessary since the prior pair already has gap at most $u$.

Consequently the half-difference $R=(F_+-F_-)/2$ follows the driving increments reflected in $[-u/2,u/2]$. The half-sum is the total amount of reflection at both boundaries, so $\max(F_+,F_-)=|R|+D+U$. This holds first for piecewise linear drivers, including all intermediate times. For completeness it passes to arbitrary continuous drivers as follows.

Approximate uniformly by piecewise linear paths. The same count bound as above applies at every terminal time and to both prescribed terminal signs, since deletion of two switches preserves the final sign. Thus the two value functions converge uniformly. Both $R$ and the half-sum converge uniformly as well. The individual regulators can be recovered by adding or subtracting $R-f$ from the half-sum and dividing by two. Their continuous limits are nondecreasing and have the required supports because any compact time interval away from a given boundary has no corresponding reflection for all sufficiently close approximations. The reflected path is unique. For two solutions with the same driver the difference has bounded variation and the differential of its square is nonpositive by the boundary supports. The two regulators then agree since their supports are disjoint. This proves (2) with the stated interpretation.

## An exponential observation time

Put $a=u/2$, $r=\sqrt{2s}$ and $L_t=D_t+U_t$. For $z>0$ let $V$ be the even solution on $[-a,a]$ of
$$
 s V-\tfrac12 V''=e^{-z|x|},\qquad
 V'(a)=-z V(a),\qquad V'(-a)=z V(-a).
$$
For $r\ne z$ the solution on $[0,a]$ has the form
$$
 V(x)=\frac{2}{r^2-z^2}\left(e^{-zx}+\frac zr\sinh(rx)+c\cosh(rx)\right),
$$
where
$$
 c=-\frac{z\cosh(ra)+(z^2/r)\sinh(ra)}
              {r\sinh(ra)+z\cosh(ra)}.
$$
The derivative at zero vanishes and the even continuation is twice continuously differentiable. Applying Itô's formula to $e^{-st-zL_t}V(R_t)$ cancels the boundary terms by the two derivative conditions. The stochastic integral has zero mean since the derivative is bounded, and the expected terminal term tends to zero. Thus
$$
 \int_0^\infty e^{-st}\mathbb E e^{-z Z_t}\,dt
 =V(0)=\frac1s\,
 \frac{r\tanh(ra)}{z+r\tanh(ra)}.
$$
The formula extends to $z=r$ by continuity. Multiplying by $s$ proves the exponential-time assertion. The same exponent occurs for an inverse process related to Brownian truncated variation in [4]. The endpoint term in our transmission functional is included explicitly here.

\newpage

# 7. The scale left open

At $N=4m^2$ and $u=1$, the bridge comparison in (9) admits an extra cancellation. Since $2K_0=\sqrt N$, there is no rounding shift in (10). The terms linear in $j/\sqrt N$ cancel between $r$ and $-r$. Using the second derivative of the Gaussian kernel instead of the first gives
$$
 \mathbb E\left[1_{\{B_N<m\}}\operatorname{sech}^2 S_N\right]
 =\frac C{\sqrt N}+O(\sqrt{\log N}/N^{3/2}).
 \tag{11}
$$
Indeed the Taylor error is bounded by $C_0 j^2/N$ in the unnormalized Gaussian sum on $|j|\le C_0\log N$ after summing the Gaussian second derivative bounds, and $O(\sqrt{\log N})$ local estimates each cost $O(N^{-3/2})$. The same truncation and tail estimates used in Section 5 apply.

Thus the proposed quantity differs by $o(1)$ from
$$
 N\mathbb E\!\left[T_N(E_N)-
 1_{\{B_N<m\}}\operatorname{sech}^2 S_N\right].
$$
The one-level distinction at the walls already matters at this precision. For example replacing $B_N<m$ by $B_N\le m$ changes the normalized comparison mean by
$$
 2\sqrt{2/\pi}\,H'(1)\sum_{j\in2\mathbb Z}
 \operatorname{sech}^2 j+o(1).
$$
Indeed the new image spacing corresponds to $u=1+2/\sqrt N$ without any rounding shift, and the preceding Taylor argument is uniform in a neighbourhood of one. The derivative series converges absolutely there.

The proof of (9) leaves two effects unresolved. It replaces a layer about the wall by a probability bound and likewise bounds a set where terms in one transfer entry can cancel. Both bounds are too large for the scale of this question. Any argument based solely on the leading hard-wall approximation needs further control of these effects.

\newpage

## A one-sided improvement

On the sequence in the question we can rule out divergence to minus infinity. In fact
$$
 -O(1)\le N\left(\mathbb E T_N(E)-C/\sqrt N\right)
 \le O((\log N)^6).
 \tag{12}
$$
Let $R_i=S_N-S_{N-i}$ denote the reversed walk with linear interpolation, reusing $R$ here for discrete time. In the argument for (7) the norm of the multiplier of $D(S_N)$ is at most $\exp(A)$ with
$$
 A=\int_0^N e^{-2(m-|R(x)|)}\,dx .
$$
Thus $T_N(E)\ge e^{-2A}\operatorname{sech}^2 S_N$. On the confinement event $B_N<m$, the loss against the hard-wall value is at most $2A\operatorname{sech}^2 S_N$. By the unit bound on the absolute slope of each cell,
$$
 A\le e^2\sum_{i=0}^{N-1}e^{-2(m-|R_i|)} .
$$

Write $P_i(j,k)$ for the walk kernel killed on reaching $\pm m$. For $|j|,|k|<m$ and $a=m-|k|$,
$$
 \sum_{i\ge0}P_i(j,k)\le2a,\qquad
 \sup_{i\ge N/2} P_i(j,k)\le C_0 a/N .
$$
Indeed the expected number of visits is the piecewise linear Green function
$(m+\min(j,k))(m-\max(j,k))/m$, verified by the discrete second difference and zero endpoint values. For the other bound kill at just the endpoint nearer $k$. For $k\ge0$ the reflection formula gives
$p_i(k-j)-p_i(2m-k-j)$, with the negative case symmetric. Successive atoms two apart differ by at most $C_0/i$ uniformly, by the Fourier inversion integral with an extra factor of modulus $2|\sin t|$ and the integral of $|\cos t|^i|\sin t|$. Telescope over $a$ steps to obtain the bound.

By symmetry of the killed kernel and splitting at $N/2$ we obtain
$$
 \sum_{i=0}^N P_i(0,k)P_{N-i}(k,j)
 \le C_0 a^2/N .
$$
Multiply by $e^{-2a}\operatorname{sech}^2 j$ and sum over the two locations at each distance and over all possible endpoints. Both sums converge uniformly. The expected loss is therefore $O(1/N)$, proving (12) by (11). This argument does not control a gain in transmission on trajectories outside the interval.

\newpage

# 8. Checks at finite length

At the first two lengths of the specified sequence, summing over every sign pattern gives the following means, rounded to 15 decimal places.

| $m$ | $N$ | $\mathbb E T_N(e^{-2m})$ |
|---:|---:|---:|
| 1 | 4 | 0.235832617067157 |
| 2 | 16 | 0.059219930969182 |

The accompanying ball-arithmetic script verifies interval bounds of width $10^{-25}$ for the two means, for $C\approx0.0329110254365582$ and for the one-level change $2\sqrt{2/\pi}\,H'(1)\sum_{j\in2\mathbb Z}\operatorname{sech}^2 j\approx0.583815552112921$. In each cell the coefficient matrix $G$ satisfies $G^2=(1-E^2)I$. Thus the exact cell transfer in these examples is
$$
 I\cosh\kappa+G\,\frac{\sinh\kappa}{\kappa},
 \qquad \kappa=\sqrt{1-E^2}.
$$
For the constants the two alternating Gaussian tails are bounded by their next terms after index 40. The remaining hyperbolic-secant tail uses $\operatorname{sech}^2 x\le4e^{-2|x|}$.

An independent calculation uses the matrix exponential in the circular basis, composes all ordered pairs of half-wires and computes transmission from the complex amplitude. It also checks the dual Gaussian series
$$
 H(u)=\frac{2\sqrt{2\pi}}u
 \sum_{k\ge1,\ k\ {\rm odd}}
          \exp(-\pi^2k^2/(2u^2)),
$$
which follows from Poisson summation. Discrete propagation is compared with (10), and exhaustive choices of signs on short paths are compared with the reflection update of Section 6.

The finite examples test the energy and current conventions. The two smallest lengths alone give no reliable estimate at the scale in the question.

\newpage

# Context and sources

1. Y. Xu and S. Chu, [Zero-energy transmission statistics and low-energy crossover in a Bernoulli random-mass Dirac model](https://doi.org/10.1088/1742-5468/aebe0b), Journal of Statistical Mechanics 2026, 113302 (2026). We read the publisher's abstract. The full article was unavailable to us. It describes the Bernoulli model, the exact zero-energy transmission, a crossover length of order squared log energy, the Lyapunov exponent and the scale of node spacings. We have not verified the full range of its results.
2. S. Ryu, C. Mudry and A. Furusaki, [Crossover of conductance and local density of states in a single-channel disordered quantum wire](https://arxiv.org/abs/cond-mat/0402073v2). Section IV develops an approximate treatment of crossover distributions.
3. S. Kasturirangan, A. Kamenev and F. J. Burnell, [Two parameter scaling in the crossover from symmetry class BDI to AI](https://arxiv.org/abs/2112.09748v2). This studies transport with hopping disorder and gives numerical fits across the crossover. Our proofs use the exact Bernoulli mass transfer and individual energies.
4. P. Miłoś, [Exact representation of truncated variation of Brownian motion](https://arxiv.org/abs/1311.2415v1), Theorems 4 and 6. The reflected path and the hyperbolic tangent exponent have a precedent in truncated variation. Here both endpoint directions are free and the reflection representation is derived directly.

We have not located a determination of the term asked for here. The proof gives a leading moment law and a bound on the possible error and does not depend on a priority claim.
