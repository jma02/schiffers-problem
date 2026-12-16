# Any two prescribed directions at every layer radius

**Theorem.** Work in the plane at $k=1$. Let $a,b$ be the radii
of the [order 1 and 20 crossing](two-prescribed-annulus.md).
Take two distinct prescribed incident directions, **including
opposite directions**. Consider the sound-soft solids

$$
                         K_n\cup A_n,\qquad W_n\cup A_n
$$

with $C^2$ boundary and connected exterior. Assume that for
$\eta_n\to0$ and $\epsilon_n\downarrow0$,

$$
 \begin{aligned}
 \overline B_{a-\eta_n}\subset K_n\subset\overline B_{a+\eta_n},
 &\qquad
 \overline B_{b-\eta_n}\subset W_n\subset\overline B_{b+\eta_n},\\
                 A_n&\subset\{c-\epsilon_n\le |x|\le c+\epsilon_n\}
 \end{aligned}
$$

for any fixed $c>b$. For all sufficiently large $n$, at least
one of the two incident waves has different full complex far fields
for the two solids, under either of the following assumptions.

1. One radial segment from $c-\epsilon_n$ to $c+\epsilon_n$
   has distance at least $w_n$ from $A_n$, where
   $\epsilon_n^2/w_n\to0$.
2. $A_n$ is any union of finitely many pairwise disjoint closed
   disks of radius $\epsilon_n$ centered on $r=c$. Their number
   can vary and their minimum gap can tend to zero at any rate.

In the second case one can more generally require disks with
the [clear tip condition](equal-disks-in-a-thin-layer.md) becoming
dense on **every** angular interval, allowing other material in
the layer. In the first case the same conclusion holds if there
is a chain of $o(1/\epsilon_n)$ applications of
[uniform doubling](planar-doubling-along-fluid-paths.md) going
in each direction between a fixed disk of the gap $a<r<b$ and
a fixed exterior disk in $r>c$. Each application enlarges a disk
to its double with the fourfold enlargement in the fluid, then
passes to a disk contained in that double. All disks must stay
in a fixed bounded set.

The [nonopposite theorem](all-radii-for-two-waves.md) already
handles directions distinct up to sign, with its proof applying
also to the stated chain condition. We prove the opposite case.
The theorem concerns a family approaching two circular walls,
with no derivative convergence required of the central walls.
It makes no assertion for arbitrary central obstacles at fixed
distance from these circles.

## 1. The two standing waves and the exterior limits

Assume matching on a subsequence for the incidences $d,-d$.
By linear combination of just those two complex fields we have
total fields $F_{1,n},F_{2,n}$ for the two real incident waves

$$
                    P_1(x)=\cos(d\cdot x),\qquad
                    P_2(x)=\sin(d\cdot x).
$$

Take total fields for the smaller obstacle. Write
$X_{j,n}=\Re F_{j,n}$ and $Y_{j,n}=\Im F_{j,n}$. They vanish
on both central walls by Rellich uniqueness. Pass to a further
subsequence with smooth convergence on compact subsets of $r>c$
by the exterior bound and complex doubling as in
[the passage argument](a-thin-layer-with-one-opening.md).
Use a superscript $+$ for these limits. Each $F_j^+-P_j$
is outgoing, since each angular coefficient remains an outgoing
Hankel multiple on every exterior circle.

Let $\|\cdot\|_n$ be the $L^2$ norm in the gap
$\Omega_n=\operatorname{int}W_n\setminus K_n$. The real eigenspace
$E$ at eigenvalue 1 in $a<r<b$ is spanned by

$$
          Z_l(r)\cos(l\theta),\quad Z_l(r)\sin(l\theta),
                           \qquad l=1,20,                       \tag{1}
$$

where $Z_l$ vanishes at $a,b$. If both radial factors are
nonzero at $c$, even one wave suffices by the
[passage](a-thin-layer-with-one-opening.md) and
[disk row](equal-disks-in-a-thin-layer.md) results, with the
same disk chain proof for the more general passage condition.
By the [no third circle theorem](no-third-circle.md) it thus
suffices to treat exactly one vanishing order $j\in\{1,20\}$.
Let $m$ be the other order. The two order-$j$ modes span
$E_0=\{u\in E:u(c,\cdot)=0\}$.

We use three consequences of the earlier proofs.

* For a sequence of real combinations with **nonzero exterior
  limit**, the [sequential doubling estimate](planar-doubling-along-fluid-paths.md)
  holds uniformly, including after real scalar rescaling. A
  bounded gap norm yields a limiting member of $E$ continued
  throughout $a<r<c$, with convergence of the norms, by the
  zero extension and compactness argument in Section 1 of
  [the nonopposite proof](all-radii-for-two-waves.md). Extraction
  of subsequences is understood. This use of the sequential
  estimate requires only that the unscaled exterior limit be
  nonzero. When both gap norms and coefficients are bounded,
  the limiting traces at $c$ agree by the local $H^1$ estimate
  there. The same trace argument works after rescaling if the
  rescaled gap norms and coefficients are bounded.
* When the unscaled exterior limit is nonzero, for the chain
  condition the gap norm $h_n$ satisfies
  $\epsilon_n|\log h_n|\to0$. Indeed the exterior disk supremum
  stays between positive constants. The fixed inner disk supremum
  is comparable to $h_n$ by the preceding compactness for the
  normalized fields and unique continuation of their unit limits.
  Applying doubling along both chains proves the claim.
  A straight passage as in the theorem gives these chains in
  $O(1+|\log w_n|+\epsilon_n/w_n)$ steps after reducing $w_n$
  to $\min(w_n,\epsilon_n)$, as in Section 5 of the passage proof.
  One may use half-radius steps to traverse in either direction.
* For disk rows we may take the centers to become dense on every
  interval. Otherwise an empty angular interval on a subsequence
  gives a straight passage. In the full row each tip has the
  required clearance by the cosine law. For either orientation
  in [the sector comparison](reciprocal-transfer-on-a-sector.md),
  the receiving-side power estimate (1) there follows from
  doubling by chaining disks toward the layer, starting from
  bounded receiving data on fixed compact sets. Its receiving
  tip estimate follows on scaling about a tip and using the
  zero data on the fixed circular cap, by Section 1 of the
  disk row proof. These arguments apply to real sequences with
  nonzero unscaled exterior limit as above.

**Exterior independence.** The four exterior real limits are
independent. Indeed decay of the corrections would leave only
a dependence of $Y_1^+,Y_2^+$. A nonzero real combination of
the standing fields would then have real outgoing correction,
which must vanish since the opposite angular orders of a real
field are conjugate and the incoming and outgoing Hankel functions
are independent. Thus a real combination $X_n$ of $X_{1,n},X_{2,n}$
has exterior limit a nonzero standing wave $P$. Its trace at $c$
has infinitely many Fourier coefficients, by the Bessel expansion
and $J_l(c)\ne0$ for large $l$.

Consequently $M_n=\|X_n\|_n\to\infty$, since any bounded
subsequence would yield a trace from (1). The limits of $X_n/M_n$
are zero outside and a unit member of $E_0$ inside. Its derivative
pointing into the inner side at $c$ is a nonzero sinusoid $z$
of order $j$ by radial uniqueness. Apply the sign conclusion of
[the sector comparison](reciprocal-transfer-on-a-sector.md)
to $X_n/M_n$ with receiving scale $1/M_n$ on the outer side.
The hypotheses follow from the three consequences above. Hence

$$
                            z(\theta)P(c,\theta)\ge0 .
$$

This is impossible. Rotating the incidence to angle zero,
$P(c,\theta)$ is a nonzero multiple of $\cos(c\cos\theta-\beta)$
for some real $\beta$. On $0<\theta<\pi$ its zeros are simple,
and there are at least four since $c>b>26$. They must coincide
there with the zeros of $z$, since at each simple zero either
factor changes sign. Four successive zeros would have equal
angular spacing from $z$ and equally spaced cosines from $P$.
The second difference at each middle angle $\theta$ is
$2(\cos h-1)\cos\theta$ for angular step $h$. It cannot be
zero at both middle angles. This proves the independence.

## 2. Choosing the two small real fields

Every unit real coefficient sequence now has, after extraction,
a nonzero exterior limit. Thus uniform doubling holds for all
real combinations by contradiction. The following choice from
[the nonopposite proof](all-radii-for-two-waves.md) now applies.

Choose two orthonormal real coefficient vectors in the four
fields which give combinations $u_{1,n},u_{2,n}$ orthogonal
on the gap to $E_0$ extended by zero. Take converging coefficient
vectors along a subsequence. Then

$$
           H_n=\max(\|u_{1,n}\|_n,\|u_{2,n}\|_n)\to0,
             \qquad u_i^+(c,\cdot)=0.                            \tag{2}
$$

Here are the details of the trace argument. The selected gap
norms are bounded, since division by a divergent one would yield
a unit element of $E_0$ orthogonal to $E_0$. Every original real
combination with bounded coefficients and bounded gap norm has
zero limiting trace, as follows.

* If some original real field has diverging gap norm along a
  subsequence, divide it by that norm. Its inner limit is a
  unit element $w$ of $E_0$ and its outer limit is zero. For any
  bounded combination as above, the limiting radial current with
  this normalized field must agree across $c$. This follows from
  weak local $H^1$ and strong local $L^2$ convergence for the zero
  extensions, as in fact 3 of the nonopposite proof. Thus its
  trace times $\partial_r w(c,\cdot)$ vanishes. The latter factor
  is a nonzero trigonometric polynomial, so the trace is zero.
* If all original fields have bounded gap norms on a subsequence,
  apply the same current argument to each traveling wave and its
  conjugate. As in Section 2 of the
  [passage proof](a-thin-layer-with-one-opening.md), a nonzero
  finite angular trace is impossible. Thus again all traces vanish.

Taking further subsequences as needed covers both possibilities.
For the selected fields the inner limits thus belong to $E_0$
and are orthogonal to it, proving (2).

Write $p_i$ for the inner trace at $c$ of the limit of
$u_{i,n}/H_n$, and $G_i=\partial_r u_i^+(c,\cdot)$. At least
one $p_i$ is nonzero, and both are of order $m$ by (1).
The $G_i$ are independent by exterior independence, zero trace
and Cauchy uniqueness. They are real analytic by (4) of the
nonopposite proof, which computes the derivative of any real
exterior combination with zero trace, including at opposite
incidence.

Apply the sign conclusion of the sector comparison to any fixed
real combination of the $u_{i,n}$, from outside to inside with
scale $H_n$. The logarithmic condition when needed follows by
applying the chain estimate to each selected field. The receiving
estimates follow from their bounded gap norms after division by
$H_n$. This gives

$$
                              p_1G_2-p_2G_1=0                   \tag{3}
$$

since every real projection with positive exterior derivative
has nonnegative inner trace. Consequently $p_1,p_2$ are independent.
Otherwise on an open arc $(G_1,G_2)$ would lie in a fixed line,
contradicting analytic independence.

We next check that **both limiting incident parts are zero**.
For either derivative with standing incident part
$L_1\cos(d\cdot x)+L_2\sin(d\cdot x)$, the Fourier coefficient
at positive order $l$ has the form

$$
        \frac{-2i}{\pi c H_l^{(1)}(c)}
          \left[i^l\exp(-il\alpha)
          \begin{cases}
          L_1,& l\ \text{even},\\
          -i L_2,& l\ \text{odd}
          \end{cases}
          +o(1)\right],                                        \tag{4}
$$

where $\alpha$ is the angle of $d$. Indeed the additional incoming
coefficient tends to zero by the Hankel growth on any fixed
exterior circle, and the zero trace eliminates the outgoing
coefficient. This is the Wronskian calculation (4) of the
nonopposite proof. Write $L_{i,k}$ for the two real amplitudes
of field $i$. In coefficient $l+m$ of (3) the negative order
$-m$ from either $p_i$ contributes only
$o(1/|H_l^{(1)}(c)|)$. Using the two parities in (4) gives

$$
              (p_1)_m L_{2,k}-(p_2)_m L_{1,k}=0,\qquad k=1,2 .
$$

The positive Fourier coefficients $(p_1)_m,(p_2)_m$ are independent
over the reals by independence of the two real order-$m$ modes.
Thus all $L_{i,k}$ vanish, as claimed.

## 3. Comparing the transmission in both directions

The limiting coefficient vectors of the selected fields now
span precisely the two imaginary standing parts. In particular
$Y_1^+,Y_2^+$ both have zero trace at $c$. Apply a fixed invertible
real two-by-two change to the selected fields so that the new
$p_1,p_2$ are $\cos(m\theta),\sin(m\theta)$ respectively, keeping
the original $H_n$ for their normalization. Use the corresponding
limiting linear combinations of the two standing waves as a
new basis also for $F_{i,n},X_{i,n},Y_{i,n},P_i$. Then in this
basis

$$
            u_i^+=Y_i^+,\qquad
            G_1+iG_2=\tau(\theta)\exp(im\theta)
$$

for a real analytic, nonzero function $\tau$ by (3). The actual
$u_{i,n}$ need only approach these combinations in coefficients.
Replacing them at finite $n$ by the limiting combinations could
destroy the small gap norm, so we keep them unchanged after the
fixed basis change.

Let $f_i$ be the distributional trace of $X_i^+$ at $c$.
It exists by the exterior doubling power bound and the Fourier
argument of Section 1 of the sector comparison. For each $i$
we will prove

$$
                 \tau f_i=Z^{(i)}
                \quad\text{off finitely many angles},             \tag{5}
$$

with $Z^{(i)}$ a trigonometric polynomial. If $\|X_{i,n}\|_n$
is bounded along a subsequence this is immediate with $f_i=0$
by the trace argument in Section 2.

In the other case pass to $M_n=\|X_{i,n}\|_n\to\infty$. The
limit of $X_{i,n}/M_n$ on the inside is a unit member of $E_0$.
Its normal derivative into the inside is a nonzero order-$j$
sinusoid $z_i$. Its exterior limit is zero. Use the reciprocity
conclusion of [the sector comparison](reciprocal-transfer-on-a-sector.md)
with the following two real sequences.

| Field | Source derivative | Receiving scale | Receiving trace |
|---|---|---|---|
| $X_{i,n}/M_n$ | $z_i$ | $1/M_n$ | $f_i$ |
| $u_{1,n}$ | $G_1$ | $H_n$ | $p_1$ |

All power, tip or logarithmic bounds were checked in Sections 1
and 2. After taking the scale limits $A,B$ as in that comparison,
we have $A+B=1$ and

$$
                           A G_1 f_i=B z_i p_1
$$

off the finitely many zeros of $z_i,G_1$. Since $z_i p_1$
is not identically zero, $A>0$. Substituting $G_1=\tau p_1$
and removing also the finitely many zeros of $p_1$ proves (5)
with $Z^{(i)}=(B/A)z_i$. The extractions for the two real
fields can be made successively, with possibly different ratios.

Finally the outgoing corrections have real boundary traces
$f_i-P_i(c,\cdot)$ because $Y_i^+$ has zero trace. Their imaginary
normal derivatives are therefore

$$
       G_i=Q(f_i-P_i(c,\cdot)),\qquad
       Q_l=\frac{2}{\pi c |H_{|l|}^{(1)}(c)|^2}.
$$

Here $Q_l$ denotes the Fourier multiplier of $Q$.
For $F=f_1+i f_2$ both conditions of the
[opposite-wave Fourier obstruction](opposite-wave-fourier-obstruction.md)
now hold by (3) and (5). This is impossible, completing the proof.

[Checks](check_standing_layer.py) test the parity separation,
the real changes of basis and the two scale factors. The conclusion
uses the analytic comparisons above, independently of the examples.

**What worked.** Both incident waves can be fixed in advance.
They first supply two real fields whose gap norms tend to zero.
If their incident parts cancel in the limit, the complementary
standing fields transmit in the other direction. Local reciprocity
then forces a Fourier identity that cannot hold even with isolated
singular boundary data.

**Where this stops.** The proof uses the two limiting circles
and the special angular spectrum in (1). Arbitrary common material
with no short chain and without the dense clear tips is not
covered, nor are arbitrary limiting central geometries.
