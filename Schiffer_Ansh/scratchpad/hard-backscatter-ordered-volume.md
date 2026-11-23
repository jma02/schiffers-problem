# One physical backscatter reading orders nested hard obstacles at low frequency

Use the three-dimensional far-field convention \(U_J=e^{ikd\cdot x}+F_J(\omega,d)e^{ikr}/r+O(r^{-2})\). Let two fixed nonempty bounded sound-hard \(C^2\) obstacles \(K\subset D\) have connected exteriors and positive volume gap. Their walls can touch and their component counts can differ. Given an origin \(c\), define the signed point reading
\[
 B_{KD}(k,d)=-4\pi\Re\{e^{-2ikd\cdot c}[F_D(-d,d)-F_K(-d,d)]\}.
\]
Then \(B_{KD}>0\) for all sufficiently small positive \(k\), uniformly over every prescribed incidence \(d\). Each reading uses exactly the native backscattering receiver. The threshold in this general assertion may depend on the pair. [Complementary monopole-volume and calibrated-energy tests](hard-monopole-volume-and-dipole-energy.md)

## 1. Exact leading coefficient without a connecting path

Recenter at \(c=0\). For each real vector \(d\), let \(\phi_J^d=x\cdot d+\psi_J^d\) be the real static harmonic potential satisfying \(\partial_\nu\phi_J^d=0\) on the wall, with decaying \(\psi_J^d\). The correction has zero monopole since its wall datum \(-d\cdot\nu\) integrates to zero. Set \(V=|D\setminus K|\). Uniformly for unit \(d\),
\[
 \frac{B_{KD}(k,d)}{k^2}
  = V+\int_{D\setminus K}|\nabla\phi_K^d|^2+
              \int_{E_D}|\nabla(\phi_D^d-\phi_K^d)|^2+O_{K,D,c}(k^2).
 \tag{1}
\]
In particular the limiting lower bound is at least the geometric volume gap \(V>0\). This directly handles nested pairs that cannot be connected by a smooth path of hard obstacles with a fixed topology.

For a fixed shape the truncated exterior variational Neumann problem with exact sphere radiation condition is analytic at \(k=0\): at zero the static gradient form plus the positive outer static DtN term is coercive on the fixed connected truncation (Poincaré with nonempty outer trace), and its coefficients and exterior correction are analytic nearby. The constant incident value gives \(U_J(0)=1\), and differentiation of the exterior scattering boundary condition, or of the scattered field alone whose initial value is zero, gives \(U_J=1+ik\phi_J^d+O(k^2)\) on fixed compact subsets including its boundary trace. The bounds are uniform in \(d\) by holomorphic boundedness of the fixed-frequency input for \(|d|=1\).

On the real-frequency axis \(U_J(-k)=\overline{U_J(k)}\) with the outgoing kernels continued from \(k=0\). The far-field formula obtained from zero extending the physical field is
\[
 4\pi F_J(\omega,d)=-ik\int_{\partial J}(\omega\cdot\nu)
                                    e^{-ik\omega\cdot x}U_J(x)\,dS .
\]
The linear term vanishes by zero flux of constant vectors. Expanding to quadratic order, and using conjugation to bound the real remainder by \(O(k^4)\), gives
\[
 4\pi\Re F_J(\omega,d)
 =k^2[-|J|+\mathcal M_J(\omega,d)]+O(k^4),\quad
 \mathcal M_J(\omega,d)=|J|\,\omega\cdot d+
          \int_{E_J}\nabla\psi_J^\omega\cdot\nabla\psi_J^d .
\]
In fact the boundary integral of \(\psi_J^d\,\omega\cdot\nu\) equals this exterior cross-gradient integral by Green's identity. All these estimates hold on the fixed finite-dimensional sphere of directions.

To evaluate \(\mathcal M_D(d,d)-\mathcal M_K(d,d)\), write \(e=\psi_D^d-\psi_K^d\) on \(E_D\), omit superscripts, and expand its exterior gradient norm. On \(\partial D\), \(\partial_\nu e=-\partial_\nu\phi_K\). Hence
\[
 \int_{E_D}\nabla\psi_K\cdot\nabla e
 =\int_{\partial D}\psi_K\,\partial_\nu\phi_K
 =\int_{D\setminus K}\big(d\cdot\nabla\psi_K+|\nabla\psi_K|^2\big).
\]
In the second step the inner flux of \(\phi_K\) vanishes. This identity remains valid at contact by using the zero extension of the flux field \(\psi_K\nabla\phi_K\) through \(K\); its distributional divergence has no wall measure. Alternatively move the outer boundary out slightly, apply the identity there with the fixed \(\phi_K\), and take the limit of that last boundary integral. This proves the exact nonnegative difference
\[
 \mathcal M_D(d,d)-\mathcal M_K(d,d)
   =\int_{D\setminus K}|\nabla\phi_K|^2+\int_{E_D}|\nabla e|^2 .
\]
Opposite observation \(\omega=-d\) now yields (1). No pair-independent threshold on arbitrary hard geometries is implied by this expansion.

## 2. Uniform order in smooth shape classes and a finite-frequency example

For a smooth increasing path \(J_s\) of hard obstacles with outward speed \(h_s\ge0\), put \(u=e^{-ikd\cdot c}U_{J_s}^d\). The reciprocal Neumann shape formula gives, at the same single physical point receiver,
\[
 \frac{d}{ds}\big[-4\pi\Re(e^{-2ikd\cdot c}F_{J_s}(-d,d))\big]
 =\int_{\partial J_s}h_s\,\Re\!\left(k^2 u^2-\nabla_\Gamma u\cdot\nabla_\Gamma u\right).
 \tag{2}
\]
Indeed the outgoing shape derivative has Neumann datum \(\operatorname{div}_\Gamma(h_s\nabla_\Gamma U)+k^2 h_sU\). Its far field pairs with the negative reciprocal wall trace; for backscattering this is the same physical solution. Integration by parts proves (2). Thus positivity of the displayed density above \(\gamma k^2>0\) at one known smooth wall is a test, from its *single* wave, for a neighborhood of shapes with \(B_{KD}\ge\gamma' k^2V\), for any smaller \(\gamma'>0\). Take a small \(C^{2,\alpha}\) normal-graph chart there. Inclusion orders its heights pointwise and interpolation between heights has nonnegative material speed, integrating to the exact volume change.

At low frequency the centered reciprocal density divided by \(k^2\) is \(1+|\nabla_\Gamma\phi_J^d|^2+O(k^2)\) pointwise on each fixed wall. In fact the real part of \(u\) is \(1+O(k^2)\) in \(C^1\), and the imaginary part is \(k(\phi_J^d-c\cdot d)+O(k^3)\) in \(C^1\). For a compact class of regular \(C^{2,\alpha}\) geometries these bounds hold uniformly in both the wall and \(d\): use a finite cover by fixed-domain pullback charts, uniform static invertibility there and boundary \(C^1\) estimates on the compact charts. The inversion may be done first in the energy norm; local Neumann boundary estimates applied to the pulled-back Helmholtz equation give \(C^1\) Cauchy bounds uniformly on a smaller frequency disk. Thus \(B_{KD}\ge(1-Ck^2)k^2V\) for any pair connected by an increasing path in that compact regularity class. A sufficiently small regularity-bounded chart of normal graphs about any fixed smooth wall likewise works, since the reference estimates and the local pullback bounds persist in a neighborhood. These uniform statements allow arbitrarily small volume increments.

At the particular finite frequency \(kR=.5\), the centered hard sphere passes a numerical hypothesis strictly, uniformly over all \(d\). Put \(s=d\cdot\nu,\ t=kR\); its physical trace is
\[
 u(s)=\sum_{l\ge0}c_lP_l(s),\quad
 c_l=(2l+1)i^{l+1}/[t^2 h_l^{(1)\prime}(t)] .
\]
The Wronskian gives this expression. The normalized reciprocal density is \(\Re[u(s)^2-(1-s^2)u'(s)^2/t^2]\). The [160-bit interval verifier](check-hard-monopole-volume.py) evaluates degrees \(0\) through \(12\) on 512 closed angular cells. For \(l\ge13\), the logarithmic derivative recurrence gives \(|c_l|\le 2t^l/(2l-1)!!\le 2t^l/l!\) at \(t=.5\): subtract \(d_l=t h_{l-1}/h_l\) from \(l+1\), use \(|d_l|\le.5\), and use \(|t h_l|\ge(2l-1)!!/t^l\). These are the same elementary positive squared-Hankel formula and recurrence used in the [spherical guard estimate](ordered-capacity-spherical-guard.md). With \(\sup|P_l'|\le l(l+1)/2\), both majorant tails decrease by a ratio below \(1/20\) starting at degree \(13\). The verifier encloses the density from below by \(0.00953419\,k^2\) on the entire wall. Therefore every pair of ordered sufficiently \(C^{2,\alpha}\)-nearby normal graphs is distinguished by this same point receiver, with strict bound \(B_{KD}\ge .009\,k^2 V\), uniformly in \(d\).

**Sharpness of the leading coefficient one.** The static dipole trace of a sphere has tangential gradient zero at either incident pole. Take a positive analytic inward speed concentrated there, for instance \(h_\lambda=\exp[-\lambda|\nu-d|^2]\), and a sufficiently short deformation. At \(k\downarrow0\) the ratio in (2) of the derivative to \(k^2\) times the volume derivative tends to the \(h_\lambda\)-weighted average of \(1+|\nabla_\Gamma\phi^d|^2\). Let the deformation interval shrink and then \(\lambda\to\infty\). Strictly nested analytic convex sphere perturbations therefore bring the leading ratio in (1), divided by \(V\), arbitrarily close to one.

**What worked.** The physical reciprocal backscatter derivative pairs the tangential gradient with itself complex bilinearly. Its leading imaginary-valued static dipole contributes a positive real square; the pressure self-energy using a conjugate gradient has the opposite sign for this term. The exact static gap also gives a conclusion for fixed pairs of unrelated topology. The finite-size numerical example covers an open neighborhood without assigning a numerical radius to that neighborhood.
