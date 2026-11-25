# Generic hard references from one prescribed plane wave

Fix \(N\ge2\), \(k>0\) and one incident direction \(d\). In any admissible
\(C^2\) boundary embedding chart, a residual set of sound-hard references
is identified by \(A_D(\cdot,d)\) **against every admissible hard rival**.
The same is true in the \(C^\infty\) embedding topology, with the same
\(C^2\) competitor class. This is not injectivity for all references.
There is no extra incidence, change of frequency or measured derivative.
In fact the constant boundary type can be **unknown**: on a common
residual set of shapes one pattern determines both the obstacle and
whether it is soft or hard, against all competitors of either type
(step 6).

Unlike the [soft argument](single-soft-generic.md), the field is usually
nonzero on a Neumann wall. Instead its two real gradients, *and their
brackets*, must be tangent. The main issue is controlling the necessary
derivatives of this one complex field using **real** variations of the
shape, not arbitrary complex boundary inputs.

## 1. The shape derivatives that can be tested on disjoint patches

At a smooth reference write \(\Gamma=\partial D\), \(\nu\) into the
physical exterior \(E=\mathbb R^N\setminus\bar D\), and \(u=u_D\) for
the total field. Let \(P\) send prescribed \(\partial_\nu w\) to the
outgoing homogeneous Helmholtz solution and let \(K=\gamma P\) be its
boundary trace operator (Neumann-to-Dirichlet), also denoting its kernel
relative to surface measure by \(K(x,y)\). Green's **bilinear** identity
gives transpose symmetry \(K(x,y)=K(y,x)\), not Hermitian symmetry.
For an exterior point \(p\) one has
\[
  Pg(p)=-\int_\Gamma {\cal G}(p,y)g(y)\,dS_y,\qquad
  B_h f=\operatorname{div}_\Gamma(h\nabla_\Gamma f)+k^2hf ,
\]
where \({\cal G}\) is the outgoing Neumann Green function for
\(-\Delta-k^2\). Its pole is **strictly in the open exterior**, never
on the boundary. The boundary traces in the integral are smooth.

For the base normal graph \(y\mapsto y+(s h+t l)\nu(y)\), the Eulerian
first derivative is \(v_h=P B_h u\). Indeed the derivative of the moving
Neumann trace at zero gives
\(\partial_\nu v_h=-h\partial_{\nu\nu}u+\nabla_\Gamma h\cdot\nabla_\Gamma u\);
use \(\partial_\nu u=0\) and Helmholtz. If \(h,l\) have disjoint **closed
supports**, the mixed derivative \(v_{hl}\) has data
\[
                    \partial_\nu v_{hl}=B_h v_l+B_l v_h .             \tag{1}
\]
Near \({\rm supp}\,h\) the graph and its normal do not depend on \(t\).
Thus the \(t\) derivative satisfies homogeneous Neumann there, for
every small \(s\). Differentiating that homogeneous condition in \(s\)
gives \(B_h v_l\) at the base, by exactly the preceding first-derivative
calculation. Interchange the roles near \({\rm supp}\,l\); elsewhere
there is no boundary displacement. This argument would be invalid for
overlapping supports. It accounts for the moving normal and curvature;
in particular \(v_l\) really does have homogeneous Neumann condition
near \({\rm supp}\,h\). The derivatives exist along these smooth
finite-parameter graphs: pull the problem back in a collar, truncate
with the exact radiation operator on a fixed sphere, differentiate its
invertible variational operator and use local smooth elliptic regularity.
See also [shape derivatives for scattering](https://doi.org/10.1088/1361-6420/aad34a).

## 2. Dense finite-jet control, including a moving observation point

Write \(J_p^r f=(\partial^\alpha f(p))_{|\alpha|\le r}\) in fixed
Cartesian axes. The finite-dimensional **real** target \(V_r\) consists
of complex arrays satisfying the differentiated Helmholtz equations
through order \(r-2\). Use the same target at different \(p\) by
translation. Every nonzero real covector on \(V_r\) can be written
\(\ell(J f)=\Re {\cal L}f(p)\) for a constant-coefficient complex
differential operator of order at most \(r\), not a multiple of
\(\Delta+k^2\). Indeed extend the covector to all arrays and represent
its real and imaginary coefficients this way; multiples annihilate the
whole target. Conversely all the displayed jet constraints are the
coefficient functionals of monomial multiples of \(\Delta+k^2\).

In an open set of shapes consider either a fixed \(p\in E_D\), or
\(p=p_D\) the unique simple real zero on a fixed closed coordinate
segment in \(E_D\) of a real polynomial in finitely many derivatives
of \(u_D\). In the second case require opposite endpoint signs and
a nonzero derivative of constant sign on the whole segment. These
are open conditions: local interior estimates give continuity of all
finite jets away from the boundary under small \(C^2\) changes, using
the fixed-domain variational argument. Along every smooth perturbation
family at a smooth base, \(p_D\) is smooth, and its first derivative
in direction \(l\) is integration of \(l\) against a smooth kernel.
This follows by implicit differentiation, since jets of \(P B_l u\)
at an interior point have smooth kernels after integration by parts.

**Lemma.** In every nonempty shape-open subset of either such gate there
is a smooth reference at which
\[
        L:h\longmapsto J^r_{p_D} v_h
                  \quad\text{is onto }V_r\quad(h\text{ real smooth}).
                                                                    \tag{2}
\]
This is the *instantaneous fixed-spatial-point* variation at the
selected \(p_D\), not the derivative including the motion of \(p_D\).
No uniform control or surjectivity at every shape is asserted.

Suppose no smooth point of the open subset has full rank. Choose a
smooth base of maximal rank \(R<\dim_{\mathbb R}V_r\), possible because
smooth bases are dense and the ranks take finitely many values.
Integration by parts gives \(Lh=\int Z(y)h(y)\,dS_y\) with smooth
vector kernel \(Z\). Its range is exactly the span of its point
values: smooth normalized bumps converge to each point evaluation and
the range is a finite-dimensional subspace, hence closed. Select \(R\)
points with independent values; bumps \(h_j\) with sufficiently small
disjoint supports there retain independence. **After** selecting the
points, choose a further open patch \(U\), at positive distance from
the supports, on which \(u\ne0\) (shrink the bumps if needed). The
Neumann trace condition prevents \(u\) from vanishing on any open
boundary patch, by zero Cauchy data. For \(R=0\) the basis is empty.

Fix a nonzero real covector \(\ell\) annihilating the range at this
base, and displace by \(t l\) supported in \(U\). The basis columns
of \(L_t\) obtained by the \(h_j\)'s remain independent, hence span
the range by maximality. The \(h_j\) are actual normal variations at
the displaced base since the wall is unchanged near their supports.
Project \(\ell\) orthogonally to the annihilator of those columns in
the fixed finite-dimensional coordinates, obtaining \(\ell_t\) with
\(\ell_0=\ell\). Each coefficient of \(\dot\ell_l\) is a smooth linear
integral in \(l\) on \(U\). In fact the projection depends smoothly on
the columns via their invertible Gram matrix. A column derivative
consists of \(Jv_{h_j l}\) plus the ordinary spatial jet derivative
times \(\dot p_l\). Formula (1), with the two supports at positive
separation, uses only smooth Green kernels between them, after
integration by parts. The observation point is also separated.

Let \(G(y)={\cal L}_p{\cal G}(p,y)\), with \({\cal L}\) representing
\(\ell\) at the base. The identity \(\ell Lh=0\) gives pointwise
\[
      \Re\{k^2G u-\nabla_\Gamma G\cdot\nabla_\Gamma u\}=0 .             \tag{3}
\]
The multipole \(G\) has a nonremovable singularity at \(p\). Its
scattered correction is smooth in \(y\) and the source near \(p\).
For the free singularity, if the differentiated fundamental solution
extended as a homogeneous solution through \(p\), their distributional
difference locally would be point-supported. A distribution supported
at one point is a finite sum of delta derivatives. Applying
\(-\Delta-k^2\) would make the source polynomial of \({\cal L}\)
divisible by the Helmholtz polynomial, contrary to the covector being
nonzero on compatible jets. Reflections of derivative signs for source
versus field coordinates do not affect divisibility.

Now also let \(h\) be supported in \(U\), disjointly from \(l\). At
the \(t l\) base, \(\ell_t L_t h=0\); again the geometry near \(h\)
does not move with \(t\). Differentiation gives
\[
  \ell Jv_{hl}+\ell\,(\nabla_p Jv_h)\dot p_l+\dot\ell_l Jv_h=0.
\]
The last two terms have a **single smooth bilinear kernel** in \(h,l\)
on \(U\times U\), with no dependence on how close their supports get.
Use (1) and integrate by parts once on each of the two wall patches.
Up to the common Green-formula sign, the off-diagonal kernel of the
first term is
\[
 \Re\left\{ (k^2G(x)-\nabla G(x)\cdot d_x)
            (k^2u(y)-\nabla u(y)\cdot d_y)K(x,y)
                       + (x\leftrightarrow y)\right\}.                \tag{4}
\]
Here derivatives are tangential and act on \(K\), not on coefficients
in the same parentheses. For example, holding \(x\) fixed, integrate
\(K(x,y)B_l u(y)\) to get
\(\int l(y)[k^2K(x,y)u(y)-d_y K(x,y)\cdot\nabla u(y)]\,dS_y\).
Testing arbitrarily small disjoint supports shows (4) agrees off
diagonal with a smooth function across the diagonal. This does not
assume anything about distributions supported on the diagonal itself.

## 3. The principal Neumann kernel and the point-source contradiction

At a smooth physical wall the principal symbol of \(K\) with our normal
is \(-|\xi|_g^{-1}\): it is the inverse of the elliptic exterior
Dirichlet-to-Neumann map with principal symbol \(-|\xi|_g\). Both
exterior boundary problems are uniquely solvable. Local boundary
factorization or the decaying half-space mode gives this symbol; changing
the global outgoing solution changes no local principal coefficients
([Helmholtz DtN reference](https://doi.org/10.4171/JST/399)).
For clarity its *mixed tangential* derivative in orthonormal boundary
coordinates, along \(y=x+\delta v+O(\delta^2)\), \(|v|=1\), has leading
kernel
\[
       c_N\,\delta^{-N}(I-N v\otimes v)+o(\delta^{-N}),\qquad
                          c_N\in\mathbb R\setminus\{0\}.               \tag{5}
\]
In boundary dimension \(m=N-1>1\), the Fourier kernel of
\(|\xi|^{-1}\) is a nonzero multiple of \(|x-y|^{1-m}\); when \(m=1\)
it is a nonzero multiple of \(\log|x-y|\), modulo a smooth low-frequency
cutoff locally. Differentiate once in each variable. Derivatives
falling on the smooth metric or density in the leading kernel lose
one order. The remainder symbol of order \(-2\) has order at most
zero after two differentiations, giving \(o(\delta^{-N})\) off
diagonal by dyadic Fourier estimates. Terms with fewer derivatives
in (4) are likewise lower order. Thus (5) has a **real** nonzero
coefficient even though the full outgoing operator is complex.

Define the real **tangential** symmetric tensor
\[
        S=\Re(d_\Gamma G\mathbin{\odot} d_\Gamma u),
        \qquad v\odot w=(v\otimes w+w\otimes v)/2 .
\]
Boundedness of (4) times \(\delta^N\) and (5) gives
\(\operatorname{tr}_\Gamma S-N S(v,v)=0\) for all tangent unit vectors.
Sum in an orthonormal tangent basis. Its dimension is \(N-1\), **not
\(N\)**, so \(\operatorname{tr}_\Gamma S=0\), and polarization gives
\(S=0\). This works in \(N=2\) as well. By (3) and \(k>0\) we get
\(\Re(Gu)=0\). On a smaller connected patch in \(U\), \(u\ne0\); write
\(G=i\rho\,\bar u\) with \(\rho\) real and smooth. Then
\[
                   S=-d\rho\odot \Im(\bar u\,d_\Gamma u).
\]
The second factor is nonzero on a dense subset. Otherwise on an open
smaller patch \(u=|u|e^{i\beta}\) with constant phase; the **real**
Helmholtz solution \(w=\Im(e^{-i\beta}u)\) has \(w=0\) there and
\(\partial_\nu w=0\) by the physical Neumann condition. Extending by
zero locally and continuing would give \(w=0\) throughout \(E\),
contrary to the sine incident part plus a decaying scattered field.
This does not try to exclude a general nonzero constant Dirichlet
value by Cauchy uniqueness. A zero symmetric product with a nonzero
real covector forces \(d\rho=0\), hence \(\rho\) is constant by
continuity. The field \(G-i\rho\,\bar u\) now has zero value **and**
zero normal derivative on the patch and solves Helmholtz in the
connected \(E\setminus\{p\}\). It must vanish there, contradicting
the pole. This proves (2).

## 4. From local field jets to an obstruction on a whole wall

Put \(X=\nabla\Re u,\ Y=\nabla\Im u\), and recursively set
\(V_0=Y,\ V_{j+1}=[X,V_j]=(X\cdot\nabla)V_j-(V_j\cdot\nabla)X\).
At an exterior Neumann wall patch for \(u\), all these fields are
tangent. Only the *ambient exterior* field is differentiated: the
initial \(X,Y\) are analytic in a neighborhood of the patch. Smooth
ambient fields tangent to a \(C^2\) hypersurface have a tangent
bracket (differentiate their actions on a defining function on the
surface). Iterating uses the same \(C^2\) defining function at each
step, not increasing regularity of the wall.

Use the two ordered pairs \((X,Y)\) and \((Y,X)\) separately. Wherever
the first vector \(X\ne0\), project onto its **ambient orthogonal
complement**, of dimension \(N-1\), using a local smooth frame. At
a point of a wall the rectangular matrix
\[
         M=\big[\Pi_{X^\perp}V_0,\ldots,\Pi_{X^\perp}V_{N-1}\big]
                          \quad ((N-1)\text{ rows},\ N\text{ columns})
\]
has rank at most \(N-2\): the projected tangent space has that
dimension. The extra column matters. The rank-\(a\) stratum of
\((N-1)\times N\) real matrices has codimension
\((N-1-a)(N-a)\), at least **two** for \(a\le N-2\).

The map from compatible jets of order \(N\) to \(M\) is a submersion
at every jet with \(X\ne0\), even keeping the entire real jet fixed.
Indeed \(V_j=(X\cdot\nabla)^j\nabla\Im u\) at highest derivative order
in \(\Im u\), with lower-order terms. In axes \(X=|X|e_1\), the
independent leading harmonic polynomials
\(\Im\big((x_1+i x_l)^{j+1}\big)\),
\(2\le l\le N\), give arbitrary transverse components at order
\(j+1\) and do not change earlier columns. They are the leading jets
of actual real Helmholtz germs: for a homogeneous harmonic \(H_t\),
use \(H_t(x)\sum_{s\ge0}a_s|x|^{2s}\), with \(a_0=1\),
\(a_s=-k^2 a_{s-1}/[2s(2t+N+2s-2)]\). This converges and solves the
equation; triangular elimination in increasing \(j\) proves the
assertion. In the plane \(M\) is \(1\times2\): both the perpendicular
component of \(Y\) **and** that of \([X,Y]\) must vanish, not just one.
For an exact local control take \(f=\sin(kx)/k\) and
\(g=f+2k^{-2}\sin(kx/\sqrt2)\sin(ky/\sqrt2)\) in the plane. Both
solve Helmholtz. At the origin \(\nabla f=\nabla g=e_1\), yet
\([\nabla f,\nabla g]=e_2\). The first determinant accepts the
point while the rectangular test rules out a common tangent wall
through it. This is a local field example, not a scattering collision.

For each ordering define the smaller, square determinant
\[
                  H=\det(X,V_0,\ldots,V_{N-2}).
\]
Generically \(H\not\equiv0\) in the connected physical exterior. On
the open gate \(p\in E_D\) for each fixed rational point \(p\), the
condition \(H(p)=0\) is closed with empty interior: otherwise (2)
at that point would give a finite-dimensional family submersive onto
the jets, contradicting vanishing on an open set of the nonzero jet
polynomial \(H\). Its nontriviality follows from the triangular
construction. One need only retain nonidentity; this countable test
suffices. Both gradients cannot vanish on a whole exterior wall patch:
then \(u\) is constant on a smaller connected patch. Rotate this
constant to be real and apply the same zero-Cauchy argument to the
imaginary part as in step 3, whether or not the constant is zero.
Thus for at least one ordering there is a subpatch with \(X\ne0\).

Here are the countable tests **on a wall, not just in ambient volume**.
For a nonidentically zero \(H\) vanishing on that subpatch take a point
of *minimum* vanishing order there. Some Cartesian derivative
\(q=\partial^\alpha H\) of one less order is zero on the subpatch and
has nonzero gradient at the chosen point. This uses the minimum: all
lower derivatives vanish at every point of the subpatch. Its regular
zero graph then coincides locally with the wall. A rational coordinate
segment crosses the graph with opposite endpoint signs for \(q\) and
a strict constant sign for the directional derivative; take it short
enough that \(X\ne0\) along it. Such segments, multiindices and
orderings are countable. Use these open gates and the unique crossing
\(p_D\) of each. The bad condition \(\operatorname{rank}M(p_D)\le N-2\)
is closed relative to the gate.

If it had interior, (2) would supply a smooth base in that interior
with full jet variation at its instantaneous \(p_D\). Choose finitely
many real shape parameters \(z\in\mathbb R^b\) realizing that rank.
Their normal graphs define a continuous map \(z\mapsto D_z\) through
this base at \(z=0\); the preimage of the alleged ambient-open bad
neighborhood is open and contains zero, hence contains a parameter
ball. This uses only continuity, not that the slice contains an open set
of embeddings or that kernel directions have been parameterized.
The map \((z,t)\mapsto J^N_{x(t)}u_{D_z}\), where \(x(t)\) is the
fixed line parameterization, is a submersion near this crossing:
the \(z\) derivatives at *fixed* \(t\) already span \(V_N\).
Preimages of the finitely many bad matrix-rank strata are smooth
submanifolds of codimension at least two there. Their projections to
the \(b\)-dimensional parameter ball have measure zero, since their
dimension is at most \(b-1\) (use countably many local charts).
But every nearby \(z\) in the alleged interior has its nearby bad
crossing by continuity. This contradiction proves empty interior.
This does not require a full-rank derivative *after* following the
zero \(p_D\), nor that the smaller determinant alone give codimension
two. Countable avoidance of the closed bad sets in their open gates
therefore excludes all exterior wall patches on a residual set.

## 5. Distinguish unrestricted rivals, in the two correct directions

For equal data, if \(D'\not\subset D\) an exposed patch of \(\partial D'\)
in \(E_D\) would be an exterior hard wall for \(u_D\), impossible for
these references. Hence \(D'\subset D\). For the other direction,
also restrict the **reference** to the residual set without an open
analytic boundary patch; see [the category argument](prescribed-generic.md)
and [its smooth-topology version](single-soft-generic.md). If
\(D\not\subset D'\), an exposed \(\partial D\) patch in \(E_{D'}\)
is a wall for \(u_{D'}\). The analytic scalar \(H_{D'}\) for the same
ordering as \(H_D\) is nonidentically zero: \(H_D\not\equiv0\) in the
connected \(E_D\), and on the common unbounded exterior it equals
\(H_{D'}\) by Rellich and interior differentiation. But \(H_{D'}=0\)
on this exposed wall. The minimum-order derivative argument supplies
an analytic subpatch of \(\partial D\), a contradiction. Nothing about
high boundary derivatives of \(u_{D'}\) at its *own* boundary is
being assumed. Both containments hold even for rivals of different
topology. As always the empty shape, if admitted, cannot share a
nonempty hard obstacle's plane-wave pattern (test a supporting normal
parallel to \(d\)).

## 6. A generic shape also reveals the unknown constant boundary type

The moving-point jet lemma (2) has a Dirichlet version. Here are the
changes to its proof; merely citing generic injectivity *within* the
soft class would not address a hard rival. At a smooth soft base put
\(b=\partial_\nu u\), let \(G={\cal L}_p{\cal G}_{\rm Dir}(p,\cdot)\)
and \(c=\partial_\nu G\). The pole is nonremovable by the same argument.
For a maximal deficient range take the same separated basis, real
annihilator and patch, now with \(b\ne0\) on the patch. With \(\nu\)
pointing into the exterior as before, the Dirichlet solution operator
satisfies \(P_{\rm Dir}g(p)=\int_\Gamma \partial_{\nu_y}
{\cal G}_{\rm Dir}(p,y)g(y)\,dS_y\). The first derivative is
\(-P_{\rm Dir}(hb)\); (3) is replaced by \(\Re(cb)=0\), hence \(c=i\rho\bar b\)
with real \(\rho\). For disjoint supports (1) is replaced by the
Dirichlet boundary value \(h\Lambda(lb)+l\Lambda(hb)\), where
\(\Lambda\) is Dirichlet-to-Neumann with kernel \(T\). Again the basis
and point-motion terms are smooth bilinear kernels on the working
patch. Consequently \(\Re[T(x,y)(c(x)b(y)+c(y)b(x))]\) has a smooth
off-diagonal extension through the diagonal. The imaginary part of
\(T\) is smoothing by the outgoing flux identity and transpose symmetry.
After substituting \(c=i\rho\bar b\), the remaining singularity is,
up to sign, exactly
\[
          \Re T(x,y)(\rho(x)-\rho(y))\Im(\bar b(x)b(y)).
\]
Steps 3-4 of [the Dirichlet variation proof](single-soft-generic.md)
show that \(\rho\) is constant on a smaller patch, including in the
plane where the positive-\(k\) logarithmic term is needed. Thus
\(G-i\rho\bar u\) has zero Cauchy data there, again impossible at the
pole. This proves (2) for the soft field at every fixed finite jet
order with the same *density* quantifier.

For each possible reference type we may now rule out both kinds of
exterior wall generically. The Neumann-wall test in step 4 uses only
the jet lemma, analyticity and the incident wave at infinity. In its
constant-trace test on a **putative** exterior wall, the rotated
imaginary part has zero normal derivative because the wall is required
to be Neumann, irrespective of the physical reference type. For the
Dirichlet-wall test use the simple crossing of \(\Re u\) from the soft
note: if a complex zero there persisted on an open set, apply (2)
with \(r=0\) on that gate. At a full-rank base \(v_h(p)\) spans
\(\mathbb C\) over \(\mathbb R\), but differentiating the complex zero
on the line would put all \(v_h(p)\) in the real line spanned by
\(\partial_e u(p)\), contradiction. Neither test invokes the rival's
field in a hidden pocket.

Step 5 now gives \(D'\subset D\) for either rival type. For the reverse
inclusion, a reference Neumann wall in \(E_{D'}\) yields the same
nontrivial analytic \(H_{D'}\) by equality in the common unbounded
exterior, regardless of the rival's type. A reference Dirichlet wall
there lies in the zero set of the nonidentically zero analytic
\(\Re u_{D'}\). Either would force an analytic patch of the reference
boundary. Thus \(D'=D\). Distinct constant types on this same nonempty
boundary would give both \(u=0\) and \(\partial_\nu u=0\) for the common
total field. Cauchy uniqueness would then make it zero throughout the
exterior, contradicting the incident plane wave at infinity. Intersect
the residual reference sets for the two
possible true types to get one common residual set of **nonempty**
shapes. There is no meaningful type distinction on an empty boundary.
Mixed conditions varying along the wall are not in this assertion.

## Control and remaining obstruction

`hard_jet_control.py` uses a circular obstacle in two dimensions and
one incident plane wave. For 33 real Fourier wall speeds it independently
computes the full physical first-variation map onto five complex
coordinates of the compatible second jet. The normalized real matrix
has ten singular values, the smallest 0.01581186 at orders 48 and
72. Separately it tests (1) by solving four perturbed exterior problems
with the **actual tilted Neumann normals**, not radial Neumann data.
At order 72 the mixed response errors are \(1.59\,10^{-4}\),
\(3.74\,10^{-5}\), \(7.09\,10^{-6}\) for steps 0.02, 0.01, 0.005.
This checks the disjoint-support formula; a sampled disk rank is not
the proof of the all-dimensional density lemma.

**Worked:** for a residual set, one prescribed hard plane wave suffices
against all admissible competitors; the two shape derivatives are proof
devices only. **What failed:** a single wall determinant has codimension
one, not enough to rule out a moving line crossing. Dropping the last
bracket would invalidate the argument even in 2D. Density of jet
control gives no such control at a specified exceptional reference.
No all-shape uniqueness or finite bound on an arbitrary hard one-wave
fiber follows.
