# A scalar optical test for the two atomic directions of a continued chamber state

Fix a positive wavenumber in dimension $n\ge2$. For two distinct bounded $C^2$ sound-soft obstacles with connected exteriors, let $G$ be the unbounded common exterior. Choose a native obstacle $D$ and a nonempty bounded component $C$ of $E_D\setminus\overline G$, where $E_D$ is its exterior. At a matching column the native total field $U_d$ restricts to a Dirichlet eigenfunction in $H^1_0(C)$. The usual component argument uses continuity and truncation of the positive and negative parts, so it covers crossing walls and multicomponent obstacles. A strictly nested pair gives the familiar shell. [Variational chamber construction](../finite-waves-for-arbitrary-regular-closed-solids.md)

Use probability surface measure $d\sigma$ on the direction sphere. An angular measure $g$ specifies the entire incident field $H_g(x)=\int e^{ik\omega\cdot x}dg(\omega)$. Write $S=I+F$ for the native scattering matrix in the convention where the outgoing angular data for $H_g$ alone equal $g$. Here $F$ is the *normalized* far-field operator, with the dimensional constant absorbed so $S$ is unitary on $L^2(d\sigma)$. If $Jg(\omega)=\overline{g(-\omega)}$ (reflected conjugation on measures), conjugating a physical total with input $g$ gives input $JSg$. This follows by swapping the incoming and outgoing spherical waves, with the antipodal reflection coming from the incoming stationary point of a plane wave. The smooth kernel of $F$ extends these identities from smooth inputs to finite measures. The incoming measure of a total with a Herglotz-plus-outgoing decomposition is unique. The difference of two possible incident waves would be entire and outgoing, hence zero, and Fourier uniqueness gives equality of their measures. [Scattering and reversal conventions](../../Schiffer_Ansh/scratchpad/reversed-column.md)

## The test

Let $L$ be the real vector space of real Dirichlet chamber states at $k^2$ which extend to real solutions on the connected $E_D$ having a finite-measure incident part and an outgoing remainder. The extension is unique by continuation. One may include the native zero boundary condition in this definition, provided it is verified for the supplied state. Suppose $\dim_{\mathbb R} L\le2$. The simpler sufficient hypothesis $\dim_{\mathbb R}\ker(-\Delta_C-k^2)\le2$ dispenses with computing $L$.

Suppose a nonzero known state in $L$ has incoming measure
\[
                  g=a\delta_e+\bar a\delta_{-e}+h\,d\sigma,
         \qquad a\ne0,\quad h\in C(S^{n-1}).
\]
The coefficient $a$ can be complex. The density $h$ need not be invariant under $J$, since the extended real field may have a scattered part. A match at any plane direction requires **one of two scalar equalities**.
\[
\begin{array}{c|c}
\text{possible incident direction}&\text{necessary equality}\\ \hline
 e & \|h\|_2^2+2\operatorname{Re}(a h(-e))=0\\
-e & \|h\|_2^2+2\operatorname{Re}(\bar a h(e))=0 .
\end{array}
\]
Thus a doublet with $\|h\|_2^2>2|a|\max(|h(e)|,|h(-e)|)$ excludes *every* plane direction. A strictly positive left side is sufficient for exclusion, and either sign different from zero suffices in the table. The test uses the known continuation of one real chamber state and no measured scattered column.

**Proof.** Suppose $d$ matches. The real and imaginary parts of $U_d$ lie in $L$. Indeed, with $t_d=F\delta_d$, the respective complex inputs of $U_d,\overline{U_d}$ are $\delta_d,\delta_{-d}+(Jt_d)d\sigma$. Distinct atoms force these two fields to be complex-linearly independent on the chamber by continuation and uniqueness of the incident decomposition. Their real quadratures therefore span $L$. The given real field equals $bU_d+\bar b\overline{U_d}$ first in $C$, then in all of $E_D$. Comparing atoms gives $d=e,b=a$ or $d=-e,b=\bar a$. In either case $h=\bar b Jt_d$, hence $t_d=Jh/b$. In particular a match would determine the *whole normalized* far column from this one state.

Unitarity gives $F+F^*+F^*F=0$. These operators all have smooth kernels, so taking the actual kernel diagonal at $d$ gives
\[
             2\operatorname{Re}t_d(d)+\int|t_d(\omega)|^2d\sigma(\omega)=0 .
\]
This step takes no squared norm of a delta distribution. Substitution of $Jh/b$ and multiplication by $|b|^2$ gives $\|h\|_2^2+2\operatorname{Re}(b h(-d))=0$, as claimed. If the known state is itself an entire real Herglotz wave, $Jh=h$ and the two expressions agree.

## Check on a genuine resonant pair

In the plane set $k=1$, let $A,B$ be the first two positive zeros of $J_1$, and put
\[
 v_{\epsilon,s}=J_1(r)\cos\theta+sJ_3(r)\cos3\theta+\epsilon\sin(x_1).
\]
This real entire field defines two zero curves near $r=A,B$. Divide by $\cos\theta$, using $\sin(r\cos\theta)/\cos\theta=r\,\mathrm{sinc}(r\cos\theta)$. At zero parameters the divided field has simple radial zeros for every angle. The perturbed curves are thus strictly nested analytic radial graphs with positive curvature for small parameters. The annulus at zero has an isolated Dirichlet doublet at eigenvalue one. One state stays pinned by construction. The trace of the two eigenvalues in the isolated cluster is analytic. Its $s$-derivative at zero is nonzero, proportional to
\[
 [J_0(A)^2-J_0(B)^2]\int_0^{2\pi}\sin^2\theta(2\cos2\theta-1)\,d\theta .
\]
Indeed the first state remains pinned and the Hadamard formula for the second diagonal entry uses wall velocities $4(2\cos2\theta-1)/r$ at either base radius. The integral is $-2\pi$, and $J_0(A)^2>J_0(B)^2$ follows by integrating $(J_0^2+J_0'^2)'=-2J_0'^2/r$. Thus $s=s(\epsilon)$, $s(0)=0$, preserves the exact doublet by the implicit function theorem. [Base annular spectrum and wall variation](../../Schiffer_Ansh/scratchpad/asymmetric-nodal-shell-exact-doublet.md)

In our normalization $H_{\cos(\ell\theta)d\sigma}=i^\ell J_\ell(r)\cos(\ell\theta)$. With $e=(1,0)$ the pinned state therefore has $a=\epsilon/(2i)$ and $h=-i\cos\theta+is\cos3\theta$. It vanishes on both walls and is its own physical continuation, with zero scattered field for this combined illumination. For either putative *individual* incidence the required scalar expression is
\[
                         (1+s^2)/2+\epsilon(1-s).
\]
It is positive for sufficiently small nonzero $\epsilon$, when $s(\epsilon)\to0$. Hence every individual traveling plane distinguishes the two walls at their exact double resonance, although the explicitly available state has point masses. Dilation gives examples for every prescribed $k>0$.

## Scope of the obstruction

An arbitrary chamber need not supply the specified state independently of the proposed plane. In fact, taking the real part of the very plane total under investigation simply reproduces its optical theorem. Finite dimensionality, reality, reciprocity and unitarity alone permit precisely the two-dimensional return space spanned by a pure atom and its reversely directed atom with a smooth tail. An explicit model takes the first scattering matrix from a physical disk and a second abstract unitary reciprocal matrix with analytic kernel correction. It has precisely this distributional kernel and no other single matching direction. A fixed-frequency abstract matrix need not be the scattering matrix of a second local Dirichlet obstacle. [Exact operator countermodel](../../Schiffer_Ansh/scratchpad/reversed-column.md)

The scalar test works in every dimension and for crossing as well as nested pairs because it uses only continuation in one native exterior. Obtaining the input measure of a chamber mode is already a global condition. Multiplicity above two permits the supplied state to lie outside the two forced quadratures. Neither the existence of a suitable independent state at a doublet nor exclusion of the forced plane subspace at larger multiplicity follows here. Thus this argument does not settle unrestricted one-wave uniqueness.
