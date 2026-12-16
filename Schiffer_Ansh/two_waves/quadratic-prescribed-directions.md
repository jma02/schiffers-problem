# A quadratic number of prescribed directions suffices in the plane

Let $D\subset B_R(o)$ be an arbitrary bounded nonempty planar
sound-soft obstacle. Fix $k>0$, put $S=\max(1,kR)$, and allow
any finite number of material components. All obstacles have
$C^2$ boundary and connected exterior.

**Theorem.** For every admissible $H\ne D$,
$$
 \#\{d\in\mathbb S^1:
     u_D^\infty(\hat x,d)=u_H^\infty(\hat x,d)
                  \text{ for every }\hat x\in\mathbb S^1\}
                         \le C S^2 .                              \tag{1}
$$
The constant is absolute. Thus any more than $CS^2$ distinct
directions, all chosen before the experiment, suffice against
every competitor. There is no separation condition and only $D$
has to fit in the given disk.

This removes the logarithm in the [estimate by counting angular
zeros at one point](counting-directions-at-one-point.md). It uses
the newly proved [one-wave radius bound](linear-one-wave-enclosure.md)
and Jonathan Ma's [sign argument for high angular orders](../../finite-list/one_wave_native.tex#L895).
The proof uses linear combinations of the given waves. All
coefficients can be complex, and their individual sizes need not
be controlled. No extra illuminations are used.

## 1. What has to be shown at a point of the other wall

Translate, rotate and scale so that $o=0$, $k=1$ and a farthest
point of $H$ is $x=(r,0)$. Remove constant incident phases. If
there is at least one matching direction, the radius bound gives
$r\le C_0 S^2$. We will take a large absolute constant $B$.

If $r\le BS$, both obstacles fit in a common square of side
$2(B+1)S$. On a nonempty connected region of disagreement
each matching direction supplies an independent complex Dirichlet
eigenfunction at eigenvalue one. Indeed take a component of one
exterior outside the closure of the unbounded common exterior.
Such a component exists by an open material difference. The
corresponding total fields vanish on its boundary by the native
condition and agreement in the unbounded common exterior. They
belong to $H^1_0$ there by truncating their real and imaginary
parts away from zero. A linear relation would continue throughout
the native exterior and make a sum of distinct plane waves decay
at infinity. The mean square along a ray with distinct projected
frequencies then forces every coefficient to be zero. Extension
by zero and the Dirichlet spectrum of the square bound the number
by $C_B S^2$.

Henceforth
$$
                        BS<r\le C_0 S^2 .                         \tag{2}
$$
Every matching total field of $D$ vanishes on the same real wall
arc of $H$ through $x$. This follows from Rellich's lemma on the
unbounded common exterior and connectedness of the local fluid
side meeting $|y|>r$. It holds also for their complex span.

For a solution $v$ near $x$ write
$$
 v(x+\rho(\cos\theta,\sin\theta))
              =\sum_{j\in\mathbb Z} b_j(v) J_j(\rho)e^{ij\theta},
 \qquad J_{-j}=(-1)^j J_j\quad(j\ge0).
$$
The jet through order $m$ is equivalently the vector of $2m+1$
coefficients with $|j|\le m$. Indeed the first nonzero homogeneous
term of positive degree $j$ is a harmonic polynomial with the
two coefficients of indices $\pm j$, by the Bessel series.

**The jets of solutions vanishing on the given arc span at most
$m$ complex dimensions.** The constant coefficient is zero. At
each positive order, among solutions vanishing through the previous
order, the next homogeneous term must vanish on the tangent line
by taking the limit along the arc. This leaves at most one dimension
out of two. Summing these bounds on successive kernels proves the
claim, without differentiating the arc to high order.

We will construct incident combinations whose total fields exceed
this dimension. Use the parameters
$$
 c=64S,\qquad N=16\lceil c^2\rceil,\qquad
 m=\lceil C_2 S^2\rceil,\qquad \lambda=2m/r ,
$$
where $c$ is a real radius and $C_2$ is fixed so large that
$m>2N$ and $m\ge r$. Thus $\lambda\ge2$. Use the scaled jet
$$
                  {\cal J}v=(\lambda^{-|j|}b_j(v))_{|j|\le m}.
$$
All finite vector norms below are maximum norms unless specified.
Constants may increase a finite number of times. They do not depend
on the locations or separations of the incident directions.

## 2. A translation matrix with a controlled right inverse

We first prove a fact about the regular cylindrical waves. There
are absolute constants $L,C_3$ with $L$ an integer, such that the
matrix
$$
 {\cal T}_{jl}=\lambda^{|l|-|j|}J_{l-j}(r),
 \qquad |j|\le m,\qquad 2m\le |l|\le Lm                          \tag{3}
$$
has a linear right inverse of norm at most $e^{C_3m}$.
In particular the input uses **only high orders about the origin**,
but it gives arbitrary jets at $x$.

For the proof take a row combination $v_j$ with $\max |v_j|=1$.
First suppose its maximum is attained at $j\ge0$. Put
$$
 p_j=v_j\lambda^{j-|j|},\qquad
 P(z)=\sum_{j=-m}^m p_j z^j,\qquad \alpha=r^2/(4m)\le m/4 .
$$
Thus $\max|p_j|=1$. On the positive columns the row combination
is the coefficient $g_l$ of $z^l$ in
$$
        G(z)=P(z)e^{mz-\alpha/z}.
$$
In fact $\exp((r/2)(w-w^{-1}))=\sum_{h\in\mathbb Z} J_h(r)w^h$
by the Bessel series, and we set $w=\lambda z$.

We claim some coefficient $f_l=[z^l] (P(z)e^{mz})$ for
$2m\le l\le4m$ has modulus at least $e^{-C_4m}$. For these
indices
$$
 \frac{(l+m)!}{m^{l+m}} f_l=Q(l+m),\qquad
 Q(X)=\sum_{h=0}^{2m}p_{h-m}\frac{X(X-1)\cdots(X-h+1)}{m^h}.     \tag{4}
$$
The empty product is one. The factorial prefactor is at most
$5^{5m}$. Interpolate this polynomial of degree at most $2m$
at the consecutive integers $3m,\ldots,5m$. At each integer
$0,\ldots,2m$ the sum of absolute values of the interpolation
weights is bounded by
$$
               (5m)^{2m}\frac{2^{2m}}{(2m)!}\le e^{C m}
$$
using the exact denominator $j!(2m-j)!$ at the $j$th node.
The forward differences at zero give
$p_{h-m}=m^h\Delta^h Q(0)/h!$ with $\Delta Q(t)=Q(t+1)-Q(t)$.
Here $2^h m^h/h!\le e^{2m}$. This proves the claim.

Since $P e^{mz}=G e^{\alpha/z}$, we have
$$
                     f_l=\sum_{q\ge0}\frac{\alpha^q}{q!}g_{l+q}.
$$
By the circle $|z|=2$, $|g_h|\le e^{C_5m}2^{-h}$. Choosing $L$
sufficiently large, the tail with $l+q>Lm$ has modulus at most
$e^{(C_5+1)m}2^{-Lm}< e^{-C_4m}/2$. Thus some retained column
has modulus at least $e^{-Cm}$. If the maximum of $|v_j|$ occurs
at a negative index instead, replace $(l,j)$ by $(-l,-j)$.
The sign $(-1)^{l-j}$ splits into row and column signs, so the
same proof works. The Euclidean smallest singular value on the
row space is at least $e^{-Cm}/\sqrt{2m+1}$, by the row estimate
and comparison of norms. Taking the Euclidean right inverse and
changing norms proves (3).

## 3. Realizing the matrix with prescribed plane waves

Fix an integer $J>L$ to be chosen sufficiently large and suppose
we have $2Jm+1$ distinct matching directions with angles $\gamma$.
For a linear combination $I$ of these incident waves with
coefficients $t_\gamma$ write its angular coefficients about zero as
$$
 a_l=\sum_\gamma t_\gamma (i e^{-i\gamma})^l,\qquad
 I(\rho(\cos\theta,\sin\theta))
                    =\sum_l a_l J_l(\rho)e^{il\theta}.
$$
This follows from the same generating function. At $x=(r,0)$ it gives
$$
                     b_j(I)=\sum_l J_{l-j}(r)a_l,                 \tag{5}
$$
by expanding the extra factor $e^{ir\cos\gamma}$ in the translated
plane waves.

For any vector $z=(z_j)_{|j|\le m}$ take $w$ equal to the right
inverse of (3) applied to $z$. Prescribe
$$
 a_l=\lambda^{|l|} w_l\quad(2m\le|l|\le Lm),\qquad
 a_l=0\quad\text{for all other } |l|\le Jm.                       \tag{6}
$$
This is a square invertible Vandermonde system since the nodes
$i e^{-i\gamma}$ are nonzero and distinct. Moreover
$$
        |a_l|\le e^{C(|l|+Jm)}\,\lambda^{Lm}
                         e^{C_3m}\|z\|\qquad (|l|>Jm).             \tag{7}
$$
For a proof shift the consecutive prescribed powers to start at
zero. Divide any higher monomial of degree $s$ by the monic node
polynomial of degree $q=2Jm+1$. The coefficient sum in absolute
value of the quotient is at most $\binom{s}{q}\le2^s$, by expanding
the reciprocal at infinity as a product of geometric series.
The remainder costs at most $1+2^{q+s}$. Evaluate at the nodes
and sum with the shifted weights. For the other tail reverse the
orders and use the reciprocal nodes. This proves (7). In particular
the exponential cost in (7) has an absolute coefficient independent
of $J$.

For $|l|>Jm$, $|j|\le m$, use the Bessel series bound
$|J_h(r)|\le(r/2)^h e^{r^2/(4(h+1))}/h!$ for $h=|l-j|$.
As $r\le m$, this gives
$$
   |J_{l-j}(r)|\le e^{Cm}\left(\frac{C}{J\lambda}\right)^{|l|-m}
$$
for $J$ sufficiently large. In (7) the factor $\lambda^{Lm}$
is absorbed by $\lambda^{-(|l|-m)}$ if $J>L+1$. The remaining
geometric sum of the tails in (5) is at most $\|z\|/4$ by
choosing $J$ large, since $(C/J)^{Jm-m}$ beats $e^{C'Jm}$.
Thus the combination $I=I_z$ depends linearly on $z$ and satisfies
$$
                         \|{\cal J} I_z-z\|\le\|z\|/4.             \tag{8}
$$

In the forcing collar at the reference obstacle it also satisfies
$$
 \sup_{2S\le |y|\le3S} (|I_z(y)|+|\nabla I_z(y)|)
                      \le e^{C_6m}(S/r)^{2m}\|z\|.               \tag{9}
$$
Here $J$ is now fixed. Indeed for $h=|l|\ge2m$ the Bessel series
and its derivative recurrence bound the $h$th basis function and
gradient by $e^{Cm}(C S/h)^h$ on this collar, absorbing the
derivative factor $C(1+h/S)$ in $C^h$. For (6) use
$\lambda S/h\le S/r$. For (7) use $\lambda^{Lm}\le\lambda^h$.
The resulting sum is bounded by (9) when $B$ is sufficiently
large. All constants are independent of $B$ once it exceeds
this fixed lower bound.

## 4. Discarding the low outgoing orders

Write $w_z$ for the outgoing correction for $I_z$ about $D$,
using $w_z$ for a field and $w_l$ in (6) only for matrix entries.
On the linear subspace of vectors $z$ for which the coefficients
$B_l$ in
$$
          w_z(\rho,\theta)=\sum_l B_l H^{(1)}_{|l|}(\rho)e^{il\theta}
$$
vanish for $|l|\le N$, we claim that
$$
                   \|{\cal J}w_z\|\le e^{C_7m}(S/r)^{2m}\|z\|.    \tag{10}
$$
An ordinary bound that allows $e^{C S^2\log(2S)}$ amplification
would be too large. The low-order cancellation is important here.

We explain the precise use of
[Appendix A of the native estimate](../../finite-list/one_wave_native.tex#L895).
Use its auxiliary Dirichlet problem at radius $c=64S$, replacing
its plane wave by $I_z$. With $h=|l|$ put
$$
 Z= I_z+\sum_{h>N}B_l H_h^{(1)}(c)
                       \frac{J_h(\rho)}{J_h(c)}e^{il\theta},
       \qquad v=I_z+w_z-\chi Z .
$$
The sum uses both signs of $l$. The radial cutoff $\chi$ of
that appendix is zero through $2S$ and one from $3S$ onwards.
Here the retained outgoing orders in $Z$ vanish by the choice of
subspace. The function $v$ has zero traces on the obstacle and
the reporting circle, and its forcing for $-\Delta-1$ has norm
$$
              E=\|2\nabla\chi\cdot\nabla Z+(\Delta\chi)Z\|_2 .
$$
Denote the angular Fourier coefficients of $\partial_\rho v$
at $c$ by $q_l$. The Wronskian and sign estimates of that appendix
give
$$
 q_l=0\quad(h\le N),\qquad
 B_l=\frac{\pi c}{2i}J_h(c)q_l,\qquad
 |q_l|\le2^{2\lceil c^2\rceil+h+4}E\quad(h>N).                    \tag{11}
$$
For clarity, the sign estimate uses only zero traces, the vanishing
low moments of the normal derivative and the forcing norm. It
applies separately to the real and imaginary parts. Its proof counts sign domains with Rayleigh
quotient at most two, and controls the other domains by the
forcing. It makes no assumption on the incident coefficients.

The high-order contribution to $E$ is at most $E/2$ by the
absorption estimate there. In detail, for $2S\le\rho\le3S$
the bounds on $H_h^{(1)}(c)J_h(\rho)$ and its radial derivative
are $3(\rho/c)^h/h$ and $6(\rho/c)^h/\rho$. Substitution of (11)
gives an upper bound
$2^{20}2^{2\lceil c^2\rceil}\sum_{h>N}(3/32)^h E<E/2$.
The remaining forcing involves $I_z$ only, so the cutoff
derivative estimates and (9) give
$$
             E\le e^{Cm}(S/r)^{2m}\|z\|,\qquad
        |B_l|\le E e^{Cm}(C S/h)^h\quad(h>N),                    \tag{12}
$$
the second inequality by (11) and the Bessel series. This is
where we use the appendix **before** its final estimate on
general retained Hankel orders.

On the complex bidisk $|y_1-r|,|y_2|\le r/20$ take the square
root $\rho=(y_1^2+y_2^2)^{1/2}$ near $r$. The two angular factors
$(y_1\pm i y_2)/\rho$ are bounded. The Hankel expansion at orders
zero and one and the order recurrence give
$$
             |H_h^{(1)}(\rho)|\le e^{Cr}(1+C h/r)^h.
$$
Consequently the terms in (12), including their angular factors,
are bounded in the series for $w_z$ by
$$
                E e^{Cm} [C(S/h+S/r)]^h .
$$
We may assume $S$ sufficiently large by (2) and increasing $B$.
Then the bracket is at most $1/2$ for $h>N$. This proves normal
convergence and the holomorphic bound $E e^{Cm}$ on the bidisk.

In variables $u=(y_1-r)+iy_2$, $v'=(y_1-r)-iy_2$ the pure Taylor
coefficients of degrees $j\ge1$ are
$b_j(w_z)/(2^j j!)$ and $(-1)^j b_{-j}(w_z)/(2^j j!)$, respectively,
by the regular Bessel expansion. Cauchy's estimate therefore costs
at most $j!(C/r)^j$ for each coefficient $b_{\pm j}$. Multiplying
by $\lambda^{-j}$ costs in total at most $(Cj/m)^j\le e^{Cm}$
for $j\le m$. The value at order zero is bounded directly.
This proves (10).

## 5. Comparing dimensions

Fix $B$ large enough that (10) is at most $\|z\|/4$.
The constants in (10) were fixed before this last increase of $B$.
The subspace used in Section 4 has complex dimension at least
$$
                  2m+1-(2N+1)=2m-2N>m
$$
by linearity. On it (8) and (10) imply
$$
                  \|{\cal J}(I_z+w_z)-z\|\le\|z\|/2 .
$$
Thus the jets of the total fields span more than $m$ dimensions,
contradicting the real arc bound in Section 1. There cannot have
been $2Jm+1$ distinct matching directions. Together with the
near case this proves (1). $\square$

**What worked.** The positive and negative high angular orders
together generate all the local jets, with a cost exponential in
$m$. Cancelling the low outgoing coefficients costs only $2N+1$
dimensions. The remaining scattering estimate then has the same
exponential scale, so a fixed ratio $r/S$ suffices.
The [checks](check_translated_jets.py) test the translation signs,
factorial interpolation, moment extrapolation and the dimension
count. They do not certify numerical stability for clustered
directions.

**Where this stops.** The proof uses many incident directions to
prescribe moments and discard low outgoing coefficients. Two
fixed directions alone do not provide that freedom. The theorem
does not decide whether any pair of different obstacles can match
those two directions.
