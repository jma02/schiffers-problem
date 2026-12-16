# Outgoing flux for a relation between the fields and their first derivatives

Let $D$ be a nonempty bounded planar sound-soft obstacle of class $C^2$ with connected exterior. Several components are allowed. Fix $k>0$ and two prescribed directions $a,b\in S^1$ with $b\ne\pm a$. Use the total fields $U_a,U_b$ and their four real and imaginary parts as in the [derivative tests](derivatives-of-the-four-real-total-fields.md). All dimensions below are real unless otherwise indicated.

**Theorem.** The span of the four real fields and their eight first partial derivatives has dimension **12 or 10** on every nonempty open patch in the exterior. In the latter case, the space of relations has dimension two. In every nonzero relation
$$
                  f_0+\partial_1 f_1+\partial_2 f_2=0,\qquad
         f_j\in\operatorname{span}_{\mathbb R}
                      \{\Re U_a,\Im U_a,\Re U_b,\Im U_b\},
                                                                    \tag{1}
$$
the three functions $f_0,f_1,f_2$ must be independent.

More precisely, in the dimension ten case there is a unique complex relation, up to a nonzero complex factor, of the form
$$
       (\nabla-\ell)\cdot Z=0,\qquad
            Z=v U_a+w U_b,\qquad v,w,\ell\in\mathbb C^2,             \tag{2}
$$
with $v,w$ independent. Use bilinear dot products and define
$$
  r=\Re\ell,\qquad s=\Im\ell,\qquad \lambda=k^2+\ell\cdot\ell,\qquad
  e=\frac{a+b}{|a+b|},\qquad c=k e\cdot a=k e\cdot b,\qquad
  A=e\cdot\ell-ic .
$$
Then
$$
 \lambda\ne0,\quad A\ne0,\quad r\ne0,\quad s\ne0,\qquad
       r\cdot\Im\left(\ell-\frac{\lambda}{A}\,e\right)>0 .         \tag{3}
$$
In particular the symbol in (2) cannot have a real common zero when evaluated on plane waves of **any** real wave vector, even off the incident circle. Such a zero would give $\ell=i\xi$ with $\xi$ real.

**Application.** Suppose a connected region of disagreement for a proposed two-wave match has a four-dimensional real Dirichlet eigenspace $X$ at $k^2$. As in [Theorem 2 of the derivative tests](derivatives-of-the-four-real-total-fields.md), the four real fields are then a basis. Thus (1) cannot hold for any nonzero triple in a subspace of $X$ of dimension at most two. Also the dimension of the span of a real basis and its first derivatives cannot be eleven or less than ten. If it is ten, the candidate $\ell$ can be computed up to conjugation from $X$ alone, as shown below. Failure of (3) for both candidates excludes the specified pair. These tests apply with any common auxiliary obstacles. Exposed transverse crossings already force dimension twelve by Section 7 of the derivative tests.

## 1. The scalar field determined by a relation

Every real relation (1) is the real part of an actual complex zero relation by separation at infinity, since the four signed directions are distinct. The coefficient vectors $v,w$ of its two first derivatives are independent over $\mathbb C$ by Section 7 of the derivative tests. There is therefore a unique $\ell$ putting that relation into (2). For any such relation, let $J$ denote rotation by $\pi/2$ and set
$$
       Y=-JZ,\qquad L=(\nabla+\ell)\cdot Y .
$$
The gradient condition for $e^{-\ell\cdot x}Y$ follows from (2). In components,
$$
       (\partial_i-\ell_i)Y_j=(\partial_j-\ell_j)Y_i,\qquad
                         (\nabla-\ell)L=-\lambda Y .              \tag{4}
$$
Indeed apply $\partial_j+\ell_j$ to the first identity and sum over $j$, using the Helmholtz equation. The scalar $L$ also satisfies that equation. By (11) of the derivative tests, on each boundary component $\Gamma$ there is a constant $c_\Gamma\ne0$ such that
$$
  Y=0,\qquad
  \partial_\nu Y=c_\Gamma e^{\ell\cdot x}\nu,\qquad
  L=c_\Gamma e^{\ell\cdot x},\qquad \nabla L=\ell L .               \tag{5}
$$
Here $\nu$ points into the fluid. The third equality uses vanishing tangential derivatives of $Y$, and the fourth uses (4). In particular $s\ne0$. Otherwise $Y$ multiplied by the phase making $c_\Gamma$ real has both imaginary components zero with zero normal derivative on that arc. Cauchy uniqueness would contradict independence of the four real rows.

## 2. Removing a possible zero of the symbol on the incident circle

If $\lambda=0$, (4) and (5) give $L=C e^{\ell\cdot x}$ with $C\ne0$ throughout the connected exterior. This field is bounded near infinity by the incident plus outgoing representation. Hence $r=0$. Comparing the finite incident sum and the decaying part shows $\ell=ik a$ or $\ell=ik b$. Interchange the indices to take the first choice.

In the decomposition $Y=y_a U_a+y_b U_b$ the constant vectors $y_a,y_b$ are independent. Separate the incident terms in the first identity of (4). It gives $y_b$ parallel to $b-a$ since $ikb-\ell=ik(b-a)$. Thus $e\cdot Y=(e\cdot y_a)U_a$ and $e\cdot y_a\ne0$. By (5),
$$
            \partial_\nu U_a=C' e^{ika\cdot x}\,e\cdot\nu
                                      \quad\text{on }\partial D .
$$
The forward far field is proportional to $\int_{\partial D} e^{-ika\cdot x}\partial_\nu U_a\,dl$ by the Dirichlet single layer representation, and hence zero by the divergence theorem. This contradicts the one-direction optical identity, as in Section 1 of the derivative tests. Thus $\lambda\ne0$.

## 3. A strictly positive outgoing flux

Write $L=L_a e^{ika\cdot x}+L_b e^{ikb\cdot x}+L^s$, with constant coefficients and outgoing $L^s$. By (4), for $j=a,b$,
$$
                        \lambda y_j=(\ell-ikj)L_j .
$$
Neither $L_j$ vanishes. If $A=0$ both $y_j$ would be orthogonal to $e$, impossible. Now form
$$
           T=(e\cdot\nabla-ic)L=A L-\lambda e\cdot Y .
$$
Both incident terms cancel. Thus $T$ is outgoing. Equations (4)–(5) give on $\Gamma$
$$
      T=A c_\Gamma e^{\ell\cdot x},\qquad
      \partial_\nu T=(q\cdot\nu)T,\qquad
                    q=\ell-\frac{\lambda}{A} e .                  \tag{6}
$$
In particular $T$ is nonzero. The imaginary part of Green's identity in the exterior truncated at a large circle, followed by the outgoing limit, gives
$$
 \begin{aligned}
   0< k\int_{S^1}|T^\infty|^2
     &=\sum_\Gamma\int_\Gamma\Im(\bar T\,\partial_\nu T)\,dl\\
     &=2|A|^2\, r\cdot\Im q\sum_\Gamma |c_\Gamma|^2
                           \int_{D_\Gamma} e^{2r\cdot x}\,dx .
 \end{aligned}                                                       \tag{7}
$$
Here the outgoing coefficient uses the convention $e^{ikR}/\sqrt R$ and $D_\Gamma$ is the solid interior of $\Gamma$. Connectedness of the exterior makes each $\Gamma$ an outer boundary of a material component. For the last equality use $\nabla e^{2r\cdot x}=2r e^{2r\cdot x}$. Strict positivity follows from Rellich uniqueness and the nonzero trace in (6). This proves (3). In particular a phase of modulus one on each wall with constant amplitude there would give zero flux, contradicting radiation.

## 4. Reading the relation space from the chamber

Associate to (2) the two affine polynomials
$$
                      P(\xi)=v\cdot(\xi-\ell),\qquad
                      Q(\xi)=w\cdot(\xi-\ell).
$$
Suppose there is a second complex relation with polynomials $\tilde P,\tilde Q$. The two scattered terms in each relation cancel, so $P\tilde Q-Q\tilde P$ vanishes on $\xi=ik\theta$ for all real unit $\theta$ where the vector of far fields is nonzero, hence on the whole circle. This polynomial has degree at most two and must be a constant multiple of $\xi\cdot\xi+k^2$, for instance by taking the five Fourier coefficients of orders $0,\pm1,\pm2$ on the circle. At $\xi=\ell$ the determinant vanishes, whereas $\ell\cdot\ell+k^2\ne0$. Thus the determinant is identically zero. The original affine polynomials are relatively prime since their linear parts are independent. Both new polynomials must be the old ones times a common constant.

The complex relations therefore have dimension one when any relation exists. Taking real parts gives exactly two real dimensions of relations, since the four real fields are independent. Moreover $Z_1,Z_2$ form a complex basis of the two total fields. The real and imaginary parts of these two entries give a real basis of their four-dimensional real span. For any nonzero complex $t$ the triple in (1) has the form
$$
    f_1=\Re(t Z_1),\qquad f_2=\Re(t Z_2),\qquad
                       f_0=-\Re(t\,\ell\cdot Z).
$$
If $f_0$ belonged to the real span of $f_1,f_2$, this basis property would give $s=0$. Thus the triple is independent.

Now let the real two-dimensional space of triples computed in $X$ be $\mathcal L$. Write $M_i:\mathcal L\to X$ for the projection onto the entry $f_i$. For a match the map
$$
        (u_1,u_2)\longmapsto M_1u_1+M_2u_2
                        \quad\text{from }\mathcal L^2\text{ to }X
$$
is invertible by the same basis property. If so, find the two real endomorphisms $B_1,B_2$ of $\mathcal L$ solving $-M_0=M_1 B_1+M_2 B_2$ by this inverse. Under the real coordinate $t\in\mathbb C$ just used these must be multiplication by $\ell_1,\ell_2$. At least one has nonreal eigenvalues. On the complexification of $\mathcal L$, extract the simultaneous eigenvalue pairs using its two eigenlines. They give exactly $\ell$ and $\bar\ell$. If the stated linear algebra conditions fail, there is no nonopposite match. Otherwise (3) tests these two candidates at the prescribed incidences.

There is also an identity for nested walls $K\Subset W$ sharing any fixed array outside $\bar W$. Take $Y,L,T$ for the smaller obstacle and suppose (2) holds. The equations extend through the rim of $W$ since it lies in the smaller obstacle's fluid. The trace of $Y$ is zero on both walls, and (5) holds on each by the same argument with the normal out of its solid. In particular the constants on these walls satisfy
$$
        \sum_{\Gamma\subset\partial W}|c_\Gamma|^2
                 \int_{D_\Gamma} e^{2r\cdot x}\,dx
         = \sum_{\Gamma\subset\partial K}|c_\Gamma|^2
                 \int_{D_\Gamma} e^{2r\cdot x}\,dx .               \tag{8}
$$
Use (7) first for the smaller and then the larger obstacle, or integrate the current of $T$ over the bounded gap and cancel the strictly positive common factor. For one component on each side this forces the outer constant to have strictly smaller magnitude. The common scaling ambiguity of $Z$ has no effect on (8).

**What worked.** A local potential imposes the exponential factor in (5). Taking the derivative along the bisector cancels the two plane waves at once. The remaining field has strictly positive outward flux, giving a sign test and excluding a purely imaginary exponent. This also handles the possibility of two distinct affine relations after the zero on the incident circle is removed separately.

**What remains.** The sign inequality alone is compatible with some exponents with nonzero real and imaginary parts. We have not constructed a scattering solution with such an exponent. An arbitrary four-dimensional eigenspace may instead have all twelve functions independent, in which case these additional restrictions on a relation do not arise. The reduction of (1) to a complex zero relation with undifferentiated terms uses nonopposite incidence.

[Finite checks](check_affine_flux.py) cover the differential identities, sign and normal conventions, and recovery of the exponent from a changed real basis.
