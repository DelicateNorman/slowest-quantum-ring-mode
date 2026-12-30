# The slowest mode on a ring with local traps

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A stronger trap can reflect a wave back into the system. A weak trap may miss a mode with a node close by. On a large ring, how fast can one make **every** mode decay using only a few absorbing sites?

## Model and open question

For odd $N\ge\max(5,k)$, a particle on the cyclic lattice evolves by $i\dot\psi=H\psi$, with
$$
 (H\psi)_x=\psi_{x-1}+\psi_{x+1}
       -i\sum_{j=0}^{k-1}\gamma_j\mathbf1_{\{x=x_j\}}\psi_x .
$$
Use $k$ distinct sites and independently chosen positive, time-independent strengths $\gamma_j$. Set
$$
 G_k(N)=\sup_{x_j,\gamma_j}\ \min_{\lambda\in\sigma(H)}(-\operatorname{Im}\lambda).
$$
The objective measures amplitude decay. A single eigenvector loses probability at twice its amplitude rate.

**Question.** For four traps, does
$$
         \lim_{\substack{N\to\infty\\N\ {\rm odd}}} N^{15/7}G_4(N)
$$
exist? A proof or disproof suffices. Locations and strengths may depend on $N$. We do not impose a total strength constraint.

## A result for review

For every fixed $k\ge2$ and all sufficiently large odd $N$ we prove
$$
 \boxed{\displaystyle c_k N^{-2-1/(2^{k-1}-1)}
 \ \le\ G_k(N)\ \le\
 C_k N^{-2-1/(2^{k-1}-1)}} \tag{1}
$$
with $0<c_k\le C_k<\infty$. Thus for four traps the proposed normalization stays bounded and bounded away from zero. The argument does not identify a unique limiting value.

\newpage

# 1. Why use several strength scales?

On an interval between strong absorbers, a sine wave with zeros at the two ends can be long-lived. Interior traps can be placed to damp its first few harmonics. Higher harmonics can in turn nearly avoid those traps. We balance these effects by changing both strength and spacing.

For the general result put
$$
 w_j=2^{k-1-j}\ (1\le j<k),\qquad w_0=w_1,
 \qquad M=\sum_{j=1}^{k-1}w_j=2w_1-1,\qquad h=N^{-1/M}.
$$
Thus the rate in (1) has scale $h/N^2$. The lower bound uses
$$
                 \gamma_j=h^{M+1-2w_j}. \tag{2}
$$
Place $x_0=0$. The distances $x_j$ from zero will have orders $Nh^{w_j-1}$. For four traps this means

| Trap | Strength | Position scale |
|:---:|:---:|:---:|
| 0 | $1$ | $0$ |
| 1 | $1$ | $N^{4/7}$ |
| 2 | $N^{-4/7}$ | $N^{6/7}$ |
| 3 | $N^{-6/7}$ | $N$ |

A mode decaying much more slowly than $h/N^2$ must have small amplitudes at all traps. At low frequency a short interval between strong traps cannot contain the largest amplitude. The remaining long interval must support an almost standing wave, with near-zeros at weaker traps. Each successive frequency range adds one more trap at which a near-zero is necessary.

The upper bound has to work **without** any restrictions on the sizes or ordering of the strengths. A variational argument for a Hermitian matrix would not suffice here. In Section 2 we use a resolvent trace to pass from a trial wave to a slowly decaying eigenvalue even for a defective matrix. In Sections 4–6 we control all the modes for the construction (2). Constants in estimates may depend on fixed $k$.

\newpage

# 2. An approximate node test for true eigenvalues

Write $H=A-iD$ for the adjacency matrix $A$ and nonnegative diagonal matrix $D$ of losses. Every eigenpair satisfies
$$
 -\operatorname{Im}\lambda\ \|\psi\|_2^2
       =\langle\psi,D\psi\rangle . \tag{3}
$$

**Lemma 1.** Let $E$ be real and $v$ a real unit vector such that $(A-E)v$ is supported on the traps. Put
$$
 \mathcal C(v,E)=\sum_{j=0}^{k-1}
 \left[\gamma_j |v_{x_j}|^2+
       \gamma_j^{-1}|((A-E)v)_{x_j}|^2\right].
$$
If $\mathcal C(v,E)\le b$ and $b>0$ with $bN^2$ sufficiently small depending only on $k$, some eigenvalue of $H$ has width $-\operatorname{Im}\lambda\le C_k b$.

## A lower bound at small imaginary part

For $t>0$ write $R_t=(E+it-H)^{-1}$, $Y_t=tI+D$. The imaginary part of the inverse matrix gives
$$
 -\operatorname{Im}R_t= R_t^* Y_t R_t
$$
in the Hermitian matrix sense. With $u=R_b v$, weighted Cauchy–Schwarz gives
$$
 1=|\langle v,(E+ib-H)u\rangle|^2
 \le \|Y_b^{-1/2}(E-A-iY_b)v\|^2 \ \langle u,Y_b u\rangle.
$$
The real and imaginary parts in the norm separate because $v$ is real. Its square is at most $b+\mathcal C(v,E)\le2b$. Positivity therefore yields
$$
               -\operatorname{Im}\operatorname{tr}R_b\ge1/(2b). \tag{4}
$$

\newpage

## A comparison at larger imaginary part

For the free matrix let $R_t^0=(E+it-A)^{-1}$. Both resolvents have norm at most $1/t$ by the imaginary part of the defining equation. Their difference has rank at most $k$. Hence
$$
 -\operatorname{Im}\operatorname{tr} R_t
 \le 2k/t+\sum_{j=0}^{N-1}
 \frac{t}{(E-2\cos(2\pi j/N))^2+t^2}
 \le \frac{C(k+1+N\sqrt t)}t. \tag{5}
$$
For the last inequality any interval of length $s$ contains at most $C(1+N\sqrt{s})$ free eigenvalues counted with multiplicity. On $[0,\pi]$ the cosine difference over length $\ell$ is at least $1-\cos\ell\ge2\ell^2/\pi^2$. Apply this count within $t$ of $E$, then at distances between $2^j t$ and $2^{j+1}t$ with an additional weight at most $2^{-2j}$.

For the full matrix, including algebraic multiplicities,
$$
 -\operatorname{Im}\operatorname{tr} R_t
 =\sum_{\lambda}\frac{t+d_\lambda}
 {(E-\operatorname{Re}\lambda)^2+(t+d_\lambda)^2},
 \qquad d_\lambda=-\operatorname{Im}\lambda .
$$
If all $d_\lambda\ge Lb$ with $L>1$, each summand at $b$ is at most twice its value at $Lb$. By (4) and (5),
$$
               \frac1{2b}\le \frac{2C(k+1+N\sqrt{Lb})}{Lb}.
$$
Fix $L$ large enough depending on $k$ and then require $bN^2\le1/L$. This is impossible and proves the lemma.

In particular, the proof needs no bound on eigenvector conditioning. The rank enters only in comparing the two traces.

\newpage

# 3. Upper bound for arbitrary traps

Relabel the traps here in order $\gamma_0\ge\cdots\ge\gamma_{k-1}$, regardless of position, and translate $x_0$ to zero. We use the following elementary approximation. For any subset of indices $l\ge1$ and real numbers $a_l$, there exists a positive integer
$$
 q\le\prod_l \lfloor h^{-w_l}\rfloor,\qquad
      \|q a_l\|_{\mathbb R/\mathbb Z}\le 2h^{w_l}.
$$
Partition the unit cube into the indicated numbers of equal pieces in each direction. If there are $B$ boxes, two of the multiples indexed by $0,1,\ldots,B$ occupy the same box. Their index difference works. For an empty set take $q=1$.

## A strong pair exists

Suppose there is an index $j\ge1$ with $\gamma_j\ge h^{M+1-2w_j}$ and take the largest such index. Among traps $0,\dots,j$ take a longest gap, of length $L\ge N/(j+1)$ measured in bonds. Use the approximation above for all $l>j$, taking $a_l$ to be the position divided by $L$ relative to the beginning of the gap for traps inside it, and zero otherwise. We get
$$
        q\le h^{1-w_j}=o(N),
$$
since $\sum_{l>j} w_l=w_j-1$.

On this gap use $v(y)=\sqrt{2/L}\sin(\pi q y/L)$ for $0\le y\le L$ and zero elsewhere. It is a real unit vector. At $E=2\cos(\pi q/L)$, $(A-E)v$ is supported on the two end traps, with absolute entries at most $Cq/L^{3/2}$. Together their cost in Lemma 1 is at most
$$
 C_k N^{-3} h^{2-2w_j} h^{-(M+1-2w_j)}
             = C_k h/N^2 .
$$
At each interior trap the cost is at most $C_k N^{-1} h^{M+1-2w_l}h^{2w_l}= C_k h/N^2$. This proves the desired upper bound in this case.

\newpage

## At most one strong trap

If no such index exists, apply the approximation with $a_l=2x_l/N$ for all $l\ge1$. Use $\lfloor h^{-w_l}/2\rfloor$ divisions in each direction instead, changing the bound on the distances to $4h^{w_l}$. Since $\sum_{l\ge1}w_l=M$ this ensures $1\le q<N$.

Now use $v(x)=\sqrt{2/N}\sin(2\pi q x/N)$ on the full ring. The assumption that $N$ is odd guarantees the normalization since $2q$ cannot be a multiple of $N$. The wave has a node at $x_0$ and is an exact eigenvector of $A$. Its cost at each remaining trap is at most $C_k h/N^2$ by the same estimate as before. Lemma 1 completes the upper bound in (1).

# 4. Preparing the lower bound

Henceforth label the traps in increasing order of position and use the strengths (2). Choose
$$
 x_0=0,\qquad
 \tfrac1{16}Nh^{w_j-1}\le x_j\le\tfrac18Nh^{w_j-1}
                  \quad (1\le j<k). \tag{6}
$$
In particular we may take $x_1$ to be a power of two. Since $Nh^{w_1-1}=h^{-w_1}$, the interval grows. All these intervals are disjoint and ordered for large $N$.

Suppose some eigenvalue has width below $\varepsilon^2 h/N^2$, for $\varepsilon>0$ small depending only on $k$. Normalize an associated eigenvector by $\max_x|\psi_x|=1$. Equation (3) gives
$$
                    |\psi_{x_j}|\le\varepsilon h^{w_j}. \tag{7}
$$
Indeed $\gamma_j|\psi_{x_j}|^2\le\varepsilon^2h/N$ and $1/N=h^M$.

We derive simultaneous approximation conditions forced by (7). We will then choose sites satisfying none of these conditions.

\newpage

## Frequency and propagation

Lift the eigenvector periodically to the integers. If the real part of its eigenvalue is negative, replace $\psi_x$ by $(-1)^x\overline{\psi_x}$. This replaces $\lambda$ by $-\overline\lambda$ with the same loss terms. The lifted vector is now antiperiodic over length $N$. Either way the absolute endpoint bounds are unchanged.

Since $|\operatorname{Re}\lambda|\le2$ by the real part of the eigenvalue equation, we can write
$$
 \lambda=2\cos z,\qquad z=t+i\kappa,\qquad 0\le t\le\pi/2,\quad \kappa\ge0 .
$$
For instance use a root of $\rho+\rho^{-1}=\lambda$ with $|\rho|\le1$, writing $\rho=e^{iz}$. For real $\lambda$ choose the upper semicircle. Then
$$
 \cos t\,\cosh\kappa\le1,\quad \sin t\ge\tanh\kappa,\quad
 2\sin t\,\sinh\kappa<\varepsilon^2 h/N^2.
$$
It follows that $\kappa N=O(\varepsilon\sqrt h)=o(1)$. Write $m=Nt/\pi$, which is generally real.

On a free interval $[x,x+L]$ between traps, if $Lt\le\pi/4$ the absolute values of the wave throughout are bounded by a constant times the sum of its absolute endpoint values. Indeed the interpolation uses
$$
 \frac{\sin((L-y)z)}{\sin(Lz)},\qquad
 \frac{\sin(yz)}{\sin(Lz)}\qquad(0\le y\le L),
$$
with continuous limits at zero, and $\sin u/u$ is bounded away from zero on this small complex rectangle. By (7) and normalization this rules out $m\le1/4$.

At a site write $a=\psi_x$, $b=(\psi_{x+1}-a\cos z)/\sin z$ for the outgoing data. Free propagation for $l$ steps gives the incoming data
$$
 \binom{a'}{b'}=
 \begin{pmatrix}
 \cos(lz)&\sin(lz)\\ -\sin(lz)&\cos(lz)
 \end{pmatrix}\binom ab.
$$
For a trap $x_j$ the jump from incoming to outgoing $b$ is $i\gamma_j a/\sin z$ by the difference equation.

\newpage

# 5. Conditions on almost undamped waves

Choose an index $1\le i<k$ for the given frequency $m$ as follows. Use the first index in increasing order for which
$$
                  m\ge\tfrac14 h^{1-w_i}.
$$
Such an index exists since $w_{k-1}=1$. If $i\ge2$, then also $m<\tfrac14 h^{1-w_{i-1}}$. Put
$$
       D_i=N-x_{i-1},\qquad \tfrac78N\le D_i\le N.
$$
The interval $[x_{i-1},N]$ contains traps $i,\ldots,k-1$ in its interior. We claim that for some integer $q$,
$$
 \frac18 h^{1-w_i}\le q\le
 \begin{cases}
  N/2 & (i=1),\\
  h^{1-w_{i-1}} & (i\ge2),
 \end{cases}
 \qquad
 \left\|q\,\frac{x_j-x_{i-1}}{D_i}\right\|_{\mathbb R/\mathbb Z}
   \le C_k\varepsilon h^{w_j}\quad (i\le j<k). \tag{8}
$$

## A large sine coefficient

When $i\ge2$, $t x_{i-1}\le\pi/32$ by (6) and the upper bound on $m$. All the free intervals from 0 to $x_{i-1}$ have small amplitudes by interpolation. Thus in all cases a point of maximum modulus lies on the selected interval. Since the free propagation matrices on lengths at most $N$ differ from real rotations by $o(1)$ uniformly, their operator norms and inverse norms are $1+o(1)$. The jumps in $b$ at interior traps satisfy
$$
 |\Delta b_j|\le C\gamma_j\varepsilon h^{w_j}N/m
        =C\varepsilon h^{1-w_j}/m\le 4C\varepsilon,\qquad j\ge i. \tag{9}
$$
We used $|\sin z|\ge\sin t\ge 2m/N$. Propagating from the maximum in either direction across at most $k$ intervals shows that the Euclidean norm of the data at each interval end is at least $1/2$ for sufficiently small $\varepsilon$ and large $N$. Hence $|b|\ge1/3$ there by (7). This statement concerns data **inside** the selected interval. The endpoint jumps need no bound.

\newpage

## Controlling phase errors from the far end

For $j=i-1,\ldots,k-1$ let
$$
               S_j=|\sin((N-x_j)z)|.
$$
Propagate the outgoing data at $x_j$ to $N$, adding at every interior point the propagated jump vector $(0,\Delta b_l)$. The first component at the end has magnitude at most $\varepsilon h^{w_0}$. The estimate on $|b|$ and (9) therefore give
$$
         S_j\le C\varepsilon h^{w_j}
       + C\sum_{l>j} \frac{\varepsilon h^{1-w_l}}m S_l. \tag{10}
$$
Here the indices in the sum lie strictly below $k$. Starting at $k-1$ and working backwards yields
$$
         S_j\le C_k\varepsilon h^{w_j}\quad(j\ge i),
 \qquad S_{i-1}\le C_k\varepsilon h^{w_i}.
$$
Indeed after substitution each error term is bounded by $C_k\varepsilon^2 h/m$, and $h/m\le4h^{w_i}$. The last estimate loses precision at the initial point when $i>1$, but remains sufficient at every interior trap.

Since $|\sin(u+iv)|\ge|\sin u|$, $m D_i/N$ is within $C_k\varepsilon h^{w_i}$ of an integer $q$. This is positive for large $N$, since $mD_i/N\ge7/32$ and the error tends to zero. The size bounds in (8) follow from the frequency range. In the $i=1$ case $m\le N/2$ and the upper endpoint is a half-integer, so $q\le (N-1)/2$.

Similarly $m(N-x_j)/N$ is within $C_k\varepsilon h^{w_j}$ of an integer. Replace $m/N$ in this last assertion by $q/D_i$, at cost $O_k(\varepsilon h^{w_i})$ since $0\le N-x_j\le D_i$. Subtracting the result from the integer $q$ proves (8).

The factor $S_l$ in (10) is useful. An estimate using only the size of a jump can be much larger than the tolerance for a near-node at another site.

\newpage

# 6. Avoiding the simultaneous approximations

Set $\tau=C_k\varepsilon$, increasing the constant to include all of (8). Fix $x_1=u$ to be a power of two satisfying (6). Choose the remaining integer positions independently and uniformly in their intervals in (6). All bounds below are uniform for $\tau$ sufficiently small and fixed, as odd $N$ tends to infinity. We first handle all the frequency ranges with $i\ge2$.

## Lower frequency ranges

Fix $i\ge2$ and condition on $x_{i-1}$. For an eligible $q$ and an index $j\ge i$, set $R_j=Nh^{w_j-1}$. Scanning the possible values of $x_j$ in (6), the number of integers approached by $q(x_j-x_{i-1})/D_i$ is at most $C(1+q R_j/N)$. For each such integer at most $C(1+\tau h^{w_j}N/q)$ sites can work. Consequently the probability of the $j$th inequality is at most
$$
   C(1+qR_j/N)(1+\tau h^{w_j}N/q)/R_j
           \le C'\tau h^{w_j}. \tag{11}
$$
In fact $q R_j/N\ge1/8$ and
$$
          q/N\le h^{M+1-w_{i-1}}\le h^{w_1}
                    =o(h^{w_j}).
$$
These estimates absorb both integer rounding errors for every fixed $\tau>0$.

The events for $j\ge i$ are conditionally independent. For this $i$, summing over the permitted positive $q$ therefore gives total probability at most
$$
 C_k \tau^{k-i} h^{1-w_{i-1}}\prod_{j=i}^{k-1}h^{w_j}
           = C_k\tau^{k-i}. \tag{12}
$$
Here $\sum_{j=i}^{k-1}w_j=w_{i-1}-1$. The endpoint $x_{i-1}$ was arbitrary in its interval.

\newpage

## The full ring and composite lengths

For $i=1$, (8) requires $1\le q\le(N-1)/2$ and
$$
             \|qu/N\|_{\mathbb R/\mathbb Z}\le\tau h^{w_1}.
$$
Because $N$ is odd, $u$ is invertible modulo $N$. There are at most $2\tau N h^{w_1}=2\tau h^{1-w_1}$ such $q$. For $k=2$ there are none if $\tau<1/2$. Suppose $k\ge3$.

Let $p$ be the nearest integer to $qu/N$. The candidates have distinct $p$ with $1\le p<u$. Indeed $u/N\ge h^{w_1-1}/16$ exceeds $2\tau h^{w_1}$ for large $N$. We have
$$
 \left|\frac qN-\frac pu\right|\le\frac{\tau h^{w_1}}u
       \le16\tau h^{2w_1}=\frac{16\tau h}N,
 \qquad
 \left\|\frac{pN}{u}\right\|_{\mathbb R/\mathbb Z}\le16\tau h . \tag{13}
$$
Thus a successful simultaneous approximation requires
$$
            \|p x_j/u\|_{\mathbb R/\mathbb Z}
                     \le 3\tau h^{w_j},\quad j\ge2 .
$$
Let $b$ be the reduced denominator of $p/u$. It is a power of two. Each interval for $x_j$ with $j\ge2$ has many more sites than $u$, since $R_j/u\gtrsim h^{w_j-w_1}\to\infty$. In each complete block of $b$ sites the residues visit the $b$ fractions exactly once. Including a final partial block, the probability for $x_j$ is at most
$$
                   C(\tau h^{w_j}+1/b).
$$
Since $N$ is odd, at each denominator $b$ the fractions $pN/u$ for distinct reduced numerators are permuted modulo one. None is zero modulo one. The second bound in (13) implies that at most $32\tau h b$ fractions with this denominator can occur.

\newpage

For each $q$ the product of the last probability bounds over $j\ge2$ is at most
$$
       C_k\left(\tau^{k-2}h^{w_1-1}+1/b\right).
$$
Sum the first term over at most $2\tau h^{1-w_1}$ candidates. The sum of $1/b$ over all candidates is $O(\tau h\log(2u))$, using the dyadic denominators and the count per denominator in (13). Thus this range costs at most
$$
          C_k\tau^{k-1}+O_k(\tau h\log(2u)).
$$

Combining with (12) shows that for a sufficiently small fixed $\varepsilon>0$, the probability of **any** of the obstructions in (8) is strictly below one for all sufficiently large odd $N$. Hence there are locations with no eigenvalue of width below $\varepsilon^2 h/N^2$. This proves (1).

## Location choices and the supremum

The existence proof uses only a finite search for each $N$. Once a tolerance for (8) is chosen, the positions can be checked by integer or rational comparisons with powers of $N$. The theorem makes no practical estimate of the first usable size. The position scales may be very far apart and the proof needs $h$ small with $k$ fixed.

An upper bound just for these locations would leave out most possible designs. The test waves of Section 3 use only the rank of the losses, the largest gap between a selected subset of traps, and a simultaneous approximation at the remaining traps. The bound thus applies to the full supremum, even along choices where the strength ratios diverge or the order of traps by strength changes with $N$.

\newpage

# 7. If all the traps must be identical

For comparison let $G_k^{\rm eq}(N)$ impose $\gamma_j=\gamma>0$ with the common strength still optimized. For fixed $k\ge2$ and sufficiently large odd $N$,
$$
           G_k^{\rm eq}(N)\asymp N^{-2-1/(k-1)}. \tag{14}
$$
Thus the ability to set the strengths separately improves the **exponent** for every $k\ge3$.

Put $\rho=N^{-1/(k-1)}$. When $\gamma\ge 1/(N\rho)$, use the longest interval between successive traps and take its first sine mode as in Section 3. The cost is $O_k(1/(N^3\gamma))=O_k(\rho/N^2)$. Otherwise apply the full-ring argument of that section with $\lfloor1/(2\rho)\rfloor$ divisions in each coordinate. The cost is $O_k(\gamma\rho^2/N)=O_k(\rho/N^2)$. Lemma 1 gives the upper bound.

For a matching construction put traps at 0 and 1 and choose $k-2$ other sites independently and uniformly from the ring, rejecting repeated sites. Use $\gamma=1/(N\rho)$. Suppose the width is below $\varepsilon^2\rho/N^2$. As in (7) all normalized site amplitudes at traps are at most $\varepsilon\rho$. The interpolation argument gives $m>1/4$, and all jumps cost $O(\varepsilon/m)$ in the data coordinate $b$. The argument of Section 5 therefore gives $|b|\ge1/3$ on all arc ends. Each individual arc of length $l$ now has $|\sin(lz)|\le C\varepsilon\rho$ directly by its endpoint values. Adding phase errors around the ring and its subintervals gives an integer $1\le q\le (N-1)/2$ with
$$
                 \|q x_j/N\|_{\mathbb R/\mathbb Z}
                        \le C_k\varepsilon\rho
$$
at every trap. The site 1 forces $q\le C_k\varepsilon \rho N$. For an independent uniform site each event costs at most $2C_k\varepsilon\rho+\gcd(q,N)/N\le3C_k\varepsilon\rho$. Summing over $q$ gives $O_k(\varepsilon^{k-1}N\rho^{k-1})=O_k(\varepsilon^{k-1})$. Repeated sites have probability $O_k(1/N)$. A sufficiently small fixed $\varepsilon$ proves (14), including $k=2$ when there are no eligible $q$.

\newpage

# 8. Certifying a finite ring

For scale, here are exact checks at four traps of strengths $(1,1,1/16,1/64)$. Each row uses the displayed locations. If $d$ denotes the smallest amplitude width, the last column is an integer $p$ such that
$$
                   p<10^{10} d<p+1 .
$$
These are examples only. They do not give a finite-size optimum.

| $N$ | Locations | $p$ |
|---:|:---:|---:|
| 63 | $0,1,4,7$ | 1285610 |
| 127 | $0,1,7,15$ | 489980 |
| 129 | $0,2,8,16$ | 191221 |
| 181 | $0,2,10,22$ | 112285 |
| 255 | $0,2,14,31$ | 173729 |

To check a real threshold $t$, form the monic polynomial
$$
            P(y)=\det((y+it)I+H)=U(y)+iV(y)
$$
with real coefficient polynomials $U,V$. Its roots have imaginary parts $d_\lambda-t$. For each lower threshold $t=p/10^{10}$ the certificate supplies $2N$ increasing rational samples at which the signs of $(U,V)$ run cyclically through
$$
            (-,-),\quad (+,-),\quad (+,+),\quad (-,+).
$$
This forces $N$ simple real zeros of $U$ in disjoint intervals, with one simple zero of $V$ between each consecutive pair and no others, by the degree bounds $N,N-1$. At each zero $r$ of $U$, $-V(r)/U'(r)>0$ by these signs. The partial fraction expansion of $-V/U$ therefore consists of positive multiples of $1/(y-r)$. At any zero of $P$ we would have $-V/U=-i$, possible only for $\operatorname{Im}y>0$. This verifies the strict lower threshold for all modes.

For $t=(p+1)/10^{10}$ one rational sample has $UV'-U'V<0$. If all roots of $P$ lay in the closed upper half-plane, the imaginary part of $P'/P$ would be nonnegative at every real nonroot by the sum of simple fractions. The strict negative sign excludes this.

\newpage

## Exact determinant evaluation

At sample $y$ scale the matrix by $S=10^{14}$, which clears all denominators. On a path the leading determinants start at 1 and the first diagonal entry. Each next determinant equals the new diagonal entry times the preceding determinant minus $S^2$ times the one before that. For the ring subtract $S^2$ times the determinant on the path omitting the first and last sites, and add $2S^N$. Indeed the last two terms account for using the closing edge in a transposition or in a full cycle, respectively. A full cycle has positive sign for odd $N$. These evaluations and their derivatives with respect to $Sy$ use only integer arithmetic on real and imaginary parts.

A separate check diagonalizes each full complex matrix numerically. It also evaluates the full determinant and its derivative over a prime field at three test arguments per ring using a square root of $-1$ and the trace of the matrix inverse. These comparisons are diagnostics. The sign certificates prove the finite assertions.

# 9. Context and remaining question

Krapivsky, Luck and Mallick [1] analyze trapping in continuous-time walks. For a ring with one trap, Section 4.2 treats the approach to a surviving population, using the least damped even mode. Section 5 classifies configurations supporting modes with zero amplitude at all traps. Agliari, Mülken and Blumen [3] compare mean survival for periodic, clustered and random trap arrangements. We optimize the minimum width over **all** modes. Our earlier problem [2] studies the total probability captured by one time-dependent detector on the infinite line from a specified starting site.

The bounds in (1) use separate wave tests and existence by avoiding a union of near-node events. These yield different constants. For four traps the first long interval, the interval left after passing one further trap, and the full ring can all constrain the optimum. A limiting result must allow the relative spacings and the strengths to vary together. Even a sharp estimate for equal strengths would concern a different power of $N$.

1. P. L. Krapivsky, J. M. Luck and K. Mallick, [Survival of classical and quantum particles in the presence of traps](https://arxiv.org/abs/1311.6298v2), Sections 4.2 and 5.
2. X. Zhang and Z. Cui, [How much can a time-dependent point trap absorb beyond one quarter in a quantum walk?](https://github.com/OpenRSI-Foundation/physics-commons/issues/14253)
3. E. Agliari, O. Mülken and A. Blumen, [Continuous-Time Quantum Walks and Trapping](https://arxiv.org/pdf/0903.3288).

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivation, checking, computation and writing.
