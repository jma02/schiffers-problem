# A model that attains the logarithmic small-pressure area

The [logarithmic area estimate](226-modulus-area.md) exploits the small amount of pressure that can lie in a hidden chamber far from the native obstacle. Can the same estimates save a power of the native size? Even enforcing outgoing radiation, a single traveling incident plane, the exact optical identity and the correct radial propagation still permits a region of area \(c m^3/\log m\) on which the total pressure is uniformly below \(m^{-1/4}\). Here \(m\) is the angular order cutoff used in the area estimate. The example concerns a field model. It does not exhibit a closed zero wall, a Dirichlet obstacle or two matching candidates.

Scale \(k=1\) and take
\[
 U_m=e^{ix_1}+\sum_{n=-m}^{m}i^{|n|}B_n H_{|n|}^{(1)}(r)e^{in\theta}.
\]
At unit frequency the plane has regular coefficients \(i^{|n|}\), so the normalized optical identity is \(\sum_n(|B_n|^2+\Re B_n)=0\). We will satisfy this identity term by term. Choose a small \(\tau>0\). Let \(K_\tau(x)=(2\pi\tau)^{-1/2}\exp[-x^2/(2\tau)]\) and \(f=K_\tau*\mathbf1_{[-1/2,1/2]}\) on the real line. Take, for \(|n|\le m\),
\[
 B_n=-\tfrac12 f(n/m)+\tfrac i2(-1)^n
              \sqrt{\,2f(n/m)-f(n/m)^2\,}.
\]
Indeed \(0\le f\le1\), \(|B_n|^2=f(n/m)/2=-\Re B_n\), and \(\sum |B_n|^2=O(m)\). In particular the same finite angular cutoff and energy bound are in force.

## Propagation in the forward direction

Use \(r=m^2t,\ \theta=Y/(tm)\) and \(|Y|\le1/4,\ \tau\le t\le2\tau\). Suppose \(t\le1\) and \(mt\ge4\). On multiplying by the conjugate incident phase, the [radial Hankel estimate](192-angular-shadow.md) gives
\[
 e^{-ix_1}U_m
 =1+\frac{2}{\sqrt{2\pi i t}}\frac1m
       \sum_{n=-m}^m B_n e^{i(Y+n/m)^2/(2t)}
           +O\big(m^{-2}t^{-7/2}\big).                             \tag{1}
\]
Use the principal square root. For each low order, after removal of \(\sqrt r\), the radial approximation error is \(O(m^2/r^2+m^4/r^3)\), and \(\sum |B_n|/\sqrt r=O(t^{-1/2})\). The common phase \(e^{-i/(8r)}\) can be replaced by one. The error in \(r(1-\cos\theta)=Y^2/(2t)+O(m^{-2}t^{-3})\) has the same final bound. The factors \(i^{|n|}\) cancel the order-dependent outgoing phases.

On \([-1,1]\) both \(f\) and \(\sqrt{2f-f^2}\) have total variation at most two. This follows from symmetry and monotonicity for \(v\ge0\). The phase in (1) has variation \(O(1/t)\). Thus the Riemann-sum error for its product with \(f\) is \(O(1/(mt))\). Pairing consecutive terms gives the same bound for the entire alternating sum divided by \(m\), including a possible end term. Extending the resulting integral from \([-1,1]\) to \(\mathbb R\) costs \(O(t^{-1/2}e^{-c/\tau})\) after its normalization: the initial \(f\) is the convolution of an interval of length one with a Gaussian of variance \(\tau\), and the discarded Gaussian tails start at distance \(1/2\). We obtain
\[
 e^{-ix_1}U_m
   =1-(K_{\tau+it}*\mathbf1_{[-1/2,1/2]})(Y)
         +O\big(m^{-1}t^{-3/2}+m^{-2}t^{-7/2}
                         +t^{-1/2}e^{-c/\tau}\big).                \tag{2}
\]
For the convolution identity, the free kernel \(e^{iv^2/(2t)}/\sqrt{2\pi it}\) acting on \(K_\tau\) gives \(K_{\tau+it}\), by completing the Gaussian square; the sign of \(v\) in (1) is immaterial since \(f\) is even. The complex Gaussian integrates to one. For \(|Y|\le1/4\), the missing portion of its integral starts at distance \(1/4\). Since \(\Re(1/(\tau+it))\ge1/(5\tau)\), its absolute tail is \(O(e^{-c'/\tau})\) uniformly over these times.

Now take \(\tau=c_0/\log m\), with \(c_0>0\) small compared with the absolute exponents above. For all sufficiently large \(m\), (2) gives \(|U_m|\le m^{-1/4}\) on the entire indicated rectangle. The polar area element in these coordinates is \(m^3\,dt\,dY\), so its physical area is \(m^3\tau/2\). Both the radial propagation and the optical identity hold for the same outgoing coefficients throughout. Shrinking the upper bound for the *actual hidden set* further remains possible. It requires a way to distinguish a region of small pressure from a chamber bounded by exact zeros, or further constraints specific to sound-soft scatterers.

As a numerical cross-check, take \(\tau=0.025/\log m\) and evaluate the exact Hankel expansion on 9 radii and 33 transverse positions. At \(m=512,2048,8192\) the largest sampled pressures are \(0.02914,0.01909,0.01255\), respectively. The largest residual in the individual optical identities is \(2.3\cdot10^{-16}\) or less. These samples illustrate the analytic estimate above. [Reproduce the calculation](227-forward-cancellation.py)
