# A 3D star-shaped one-wave radius of 0.71 and an independent audit of 5/8

Let a \(C^2\) hard obstacle lie in \(B_R(c)\subset\mathbb R^3\) and be star-shaped about \(c\in D\). At every \(0<kR\le71/100\), its physical field under the single prescribed traveling plane wave has a global phase throughout the closed exterior. Every equal-data smooth rival is contained in the true solid, even when several components have different soft or hard conditions. In particular a convex true body allows \(k\operatorname{diam}D\le(71/100)\sqrt{8/3}\). The centrally symmetric [dense-ridge examples](dense-ridge-hard-solids.md) admit every \(k\operatorname{diam}D\le1.42\) against unrestricted rivals, since their continued-germ argument supplies reverse inclusion. Two convex hard candidates coincide whenever one satisfies the stated radius bound: after the first inclusion the other has minimal enclosing radius at most \(R\).

## 1. Independent audit of the previous trace ball

The [5/8 certificate](hard-enclosing-radius-certificate.md) is sound, including its arbitrary mixed and disconnected rival class. Independent execution of its original script on 256 boxes gave \(\sup_{r\ge8R/5}|U-I|<0.534333\) and the outer real-positivity margin \(>0.0053216\). Its separate convex-distance barrier on the smaller \(kR\le3/8\) band gave a whole-closed-exterior scattered-field bound \(<0.988422\). These two statements control different regions and quantities.

With unit radius, \(q=kR\), \(v=U-1\), \(I=e^{iqd\cdot x}\), and \(T\) the outgoing sphere DtN, the weak equation is
\[
 \int_\Omega \nabla v\cdot\nabla\bar f-q^2v\bar f-\int_{S^2}(Tv)\bar f
          =q^2\int_\Omega\bar f+\int_{S^2}g\bar f ,
 \qquad g=(\partial_r-T)(I-1).
\]
Sphere integrals use area measure; subsequently divide all pairings by \(4\pi\). The Wronskian \(j_lh_l'-j_l'h_l=i/q^2\) gives
\(g_l=-i\,i^l/(qh_l(q))+\delta_{l0}(iq-1)\), in the convention \(g=\sum(2l+1)g_lP_l\). In particular \(g_0=e^{-iq}-1+iq\). The ground state \(j_0(\pi r/2)\) has outward logarithmic derivative \(-1\) on \(S^2\); on the inner wall its outward derivative relative to the exterior domain is nonnegative, since its radial derivative is negative and \(x\cdot\nu_D\ge0\). This proves the stated mass bound. The radial split, real forcing cross term, \(1/45+1/36=1/20\) squared error, and normalized spherical addition formula all have the displayed factors. The certificate's real and imaginary Hankel reciprocals agree with the sign of \(g_0\). Its interval products, reciprocals, square roots and tail additions round outwards. Although \(qh_l(q)\) is singular or formally undefined at \(q=0\), the implemented formulas factor out \(q^l/(2l-1)!!\) and extend continuously there. The zero endpoint only closes the numerical interval for the positive-frequency theorem.

Inside the measurement sphere \(r=L\), \(p(r)=\cos(qr)>0\) supplies a strictly positive bulk term in the ground-state identity, with nonnegative inner-wall normal derivative. The real field has positive trace at \(L\). Its negative part vanishes there, so the ground-state test, strong minimum principle, and Hopf's lemma give strict positivity including the true hard wall. The inner region is connected: every exterior point on a star-center ray can move outward to the free spherical collar. The exterior lift \(qd\cdot x+\operatorname{Arg}(1+e^{-iqd\cdot x}(U-I))\) and the interior right-half-plane lift agree up to a single multiple of \(2\pi\) on the connected sphere. The current comparison gives inclusion, with a soft rival having zero current because its field vanishes on that wall. In the extra convex-distance barrier the outer normal of the exterior points against increasing distance at the obstacle, giving \(\partial_{\nu_\Omega}b=q\) with the needed sign. Maximizing the rotated real scattered field proves the modulus estimate.

For the Jung reduction the minimal enclosing center of a convex body lies in the convex hull of its contact points, which belongs to the closed body. The four-point weighted distance identity gives \(R^2\le3\operatorname{diam}(D)^2/8\). The center need not be assumed an interior point: move it a vanishing distance into the convex body, where it is a star center, and enlarge the radius by that distance and a further arbitrarily small amount for strict containment. Positive certificate margins and local uniform convergence of the infinite sums preserve the inequalities in a neighborhood of the endpoint. For centered symmetric bodies the equality \(R=\operatorname{diam}(D)/2\) follows by antipodal pairing.

**What worked.** Independent integer and variational checks reproduce both of the original thresholds. **Where it stops.** The shape-independent coercivity estimate contains information about the real loading and the constant trace that the original full complex sphere ball does not use separately.

## 2. Test the constant function and the zero-mean real field

Use the notation of the base proof, \(T=-\Gamma+i\Sigma\), with real multipliers \(\gamma_l\) and \(\sigma_l=1/(q|h_l(q)|^2)\ge0\). Let \(Y=(\nabla v,v|_{S^2})\), with squared norm \((\int|\nabla v|^2+\int\bar v\Gamma v)/(4\pi)\). Set \(G=g+q^2/6,\ \beta=1-4q^2/3.14159^2\), and
\[
 n(f)^2=\sum_l(2l+1)|f_l|^2/\gamma_l,\quad
 H^2=n(G)^2+q^4/20+(q^2/3)n(\Re G),\quad B_0=H/(2\beta).
\]
The base completed square gives \(\|Y\|\le H/\beta\). For the full trace its center is \(G_l/(2\beta\gamma_l)\), with radius \(B=B_0+q^2/(12\beta)\). For the imaginary trace alone the center is \(z_l=\Im G_l/(2\beta\gamma_l)\) with the smaller radius \(B_0\): the omitted shape-dependent center displacement is entirely real.

Let \(v_0\) be the actual average trace. The constant variational test gives \((1-iq)v_0=g_0+q^2m_0+q^2\int_\Omega v/(4\pi)\), where \(0\le m_0=|\Omega|/(4\pi)\le1/3\). The same radial fundamental theorem of calculus as in the base proof gives \(\int_\Omega v/(4\pi)=v_0/6+\langle E,Y\rangle\), with real \(E=(-A\hat r,\Gamma^{-1}(m-1/6))\) of norm at most \(1/\sqrt{20}\) (using the linear-in-\(Y\) pairing here). Therefore define
\[
 D_0=1-iq-q^2/6,\qquad v_*={G_0}/{D_0},\qquad
 \delta_0=\frac{q^2}{|D_0|}\left(\frac16+\frac H{\beta\sqrt{20}}\right).
\]
Then \(|v_0-v_*|\le\delta_0\). This estimate is uniform down to \(q=0\).

Set \(S=\Re v-\Re v_0\), whose spherical trace has zero mean. The ground state \(j_0(ar)\), \(a=37/20=1.85\), proves real coercivity \(\beta_h=1-q^2/a^2\) in the same \(Y\)-norm on this subspace. Its required outer Robin coefficient is \(1-a\cot a<1.6\): put \(x=a-\pi/2<0.28\), use \(\tan x\le x/(1-x^2/2)\). The degree-one coefficient \(\gamma_1=2-q^2/(1+q^2)>1.6\) in the test band. For \(l\ge2\), the positive squared-modulus coefficients of the base proof obey \(p b_p\le b_{p-1}\), so \(\gamma_l\ge l+1-q^2>\gamma_1\). Also \(\sigma_1=q^3/(1+q^2)\) and \(\sigma_l\le\sigma_1\) for \(l\ge2\): the factored representation bounds \(\sigma_l\le q^{2l+1}/((2l-1)!!)^2\le q^5/9\). These inequalities include their limiting values at zero.

For zero-trace-mean real tests, the real problem for \(S\) has volume loading \(q^2(1+\Re v_0)\) and outer loading \(\Re G-\Sigma\Im v_b\) in the nonconstant modes. The subtractive sign follows from \(-Tv=\Gamma v-i\Sigma v\) on the left side. Terms of degree zero in the boundary loading pair to zero. Let
\[
 R_l=\Re G_l-\sigma_l z_l\quad(l\ge1),\quad R_0=0,\quad
 d_s=(\sigma_1/\gamma_1)B_0,\quad
 b_x=q^2(|1+\Re v_*|+\delta_0),\quad e_b=b_x/(6\sqrt{\gamma_1}).
\]
The unknown radiation loading \(\Sigma(\Im v_b-z)\) in the nonconstant modes has dual norm at most \(d_s\). After radially splitting the real volume loading, its joint gradient and boundary error has squared norm at most \(b_x^2/45+e_b^2\). Here the subtraction \(m-1/6\) remains allowed because the tested boundary trace has zero mean, while projection removes its constant mode before weighting by \(\Gamma^{-1}\). Only its boundary part pairs with the known loading \(R\), giving cross term at most \(2e_b n(R)\). Complete the real coercive square, keeping the unknown radiation error by the triangle inequality in its norm and projected center. The nonconstant real trace has center \(R_l/(2\beta_h\gamma_l)\) and radius
\[
 B_R=\frac{\sqrt{n(R)^2+b_x^2/45+e_b^2+2e_b n(R)}+e_b+2d_s}{2\beta_h}.
\]
The imaginary trace retains \(z_l,B_0\) from the full complex estimate.

**What worked.** Testing the constant function recovers the monopole. Subtracting that exact constant before the real variational test eliminates its radiation coupling entirely, even for a nonzonal unknown wall. **Where it stops.** The remaining real boundary forcing depends on the unknown shape through its radial moments; a scalar bound still discards their angular dependence.

## 3. Integer bounds on the one measurement sphere

Put \(L=7/5,\ t_l=h_l(Lq)/h_l(q),\ I_l=i^l j_l(q)-\delta_{l0}\), so the scattered trace is \(v_b-I_b\) in these conventions. On every \(r\ge L\), \(|h_l(rq)/h_l(q)|\le |t_l|\). Use \(\tilde c_0=v_*-I_0,\ \tilde c_l=G_l/(2\beta\gamma_l)-I_l\) for \(l\ge1\). The full complex bound is
\[
 U_{\rm out}=\delta_0/L+\sum_{l\ge0}(2l+1)|\tilde c_l|\,|t_l|
                  +B\left(\sum_{l\ge1}(2l+1)|t_l|^2/\gamma_l\right)^{1/2}.
\]
For positivity on \(r=L\), use \(c_0=\tilde c_0,\ c_l=R_l/(2\beta_h\gamma_l)+iz_l-I_l\) for \(l\ge1\). Real spherical harmonic bases allow independent real and imaginary trace-error estimates. Since \(|P_l(\mu)|\le1\), uniformly on the sphere
\[
 \Re U\ge \cos(Lq)+\Re(c_0t_0)-\sum_{l\ge1}(2l+1)|\Re(c_lt_l)|-\delta_0/L
  -B_R\left(\sum_{l\ge1}(2l+1)(\Re t_l)^2/\gamma_l\right)^{1/2}
  -B_0\left(\sum_{l\ge1}(2l+1)(\Im t_l)^2/\gamma_l\right)^{1/2}.
\]
In particular the positivity test uses the small imaginary part of the actual radial propagation multiplier on this sphere. The complex outer bound deliberately handles all larger radii separately.

The [integer certificate](hard_radius_split_certificate.py) uses elementary interval arithmetic and Hankel polynomial coefficients from [the base script](small_hard_certificate.py). The two nonconstant kernel tails are each bounded by \(3\sum_{l\ge19}(2l+1)L^{-2l-2}\), since \(Lq\le0.994\). For \(l\ge19\) we have \(|G_l|,|I_l|\le1/l!\), \(0<\beta,\beta_h\) both exceeding \(0.79\), \(\gamma_l\ge1\) and \(\sigma_l\le q\). Hence \(|R_l|\le2/l!\), \(|c_l|,|\tilde c_l|\le4/l!\). The omitted tails of \(n(G)^2,n(\Re G)^2,n(R)^2\) and either center sum are each below \(10^{-12}\) by the geometric ratio from \(l=19\). The real constant term is kept with its sign. All trigonometric arguments used by the source run fall in \([0,1]\).

Running 1,024 rational boxes of the full interval \([0,71/100]\) at integer scale \(10^{24}\) gave an upper numerator of \(863462262632125848925815\) for \(U_{\rm out}\). The real lower numerator is \(11039083044935089261936\). Thus \(\sup_{r\ge L}|U-I|<0.863463\) and \(\min_{r=L}\Re U>0.011039\). The positive lifting and inclusion proof of Experiment 1 applies since \(Lq<\pi/2\). Local uniform convergence, including of the real kernel sum, extends the strict inequalities to a neighborhood of the endpoint when an enclosing sphere or a minimal center is approximated.

**What worked.** The improved radius holds for every physical direction and every admissible star-shaped true obstacle in the ball, without a probabilistic choice. The [floating-point search](hard_radius_angle_search.py) was used to select \(L\) and its output is not an input to the integer decisions. **Where it stops.** For a general analytic true wall this remains an inclusion theorem against an unrestricted smaller competitor. The test does not give a whole-closed-exterior bound on \(|U-I|\) at the larger radius.
