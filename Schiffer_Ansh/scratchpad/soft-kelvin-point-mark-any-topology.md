# An explicit analytic marker around any prescribed point of a three-dimensional wall

This experiment removes the topological restriction from the **definition and geometry of a self-returning marker**. Its estimate for the physical continued field on a general curved wall remains unresolved. The [torus theorem](soft-arbitrary-analytic-torus-self-return.md) proves that further estimate on embedded tori using global periodic coordinates.

Let \(D\) be a bounded admissible solid with real-analytic walls and let \(p\) be any boundary point with outward unit normal \(\nu\). Choose \(c=p-\delta\nu\) in its interior normal collar with \(\delta>0\) so small that \(p\) is its unique nearest true-wall point. Use dimensionless Kelvin coordinates \(Y=\delta(x-c)/|x-c|^2\) and choose any unit tangent \(e\) at \(p\). Set \(w=Y\cdot\nu+iY\cdot e\), \(z=Y\cdot(\nu\times e)\). The inverted physical exterior lies in \(|Y|<1\), except that its closure meets \(|Y|=1\) precisely at the image \((w,z)=(1,0)\) of \(p\). Put
\[
       F_m(w,z)=(w-\epsilon w^m,z),\qquad \epsilon=m^{-P}.
\]
Map the original complete wall by inversion, \(F_m\), and inverse inversion. The new surface is real analytic and has the same topology. On \(|w|\le1\) the complex map differs from the identity in derivative by at most \(m\epsilon\), and its Lipschitz estimate on the convex disk gives injectivity. Its only zero on this disk is zero. Since the inverted compact wall is separated from the origin, the final inverse is regular there. The marked wall converges to the original wall in every fixed specific \(C^r\) norm with \(r<P\). The puncture at infinity causes no geometric difficulty since \(F_m(0,0)=(0,0)\).

At \((w,z)=(e^u,0)\) the physical meridian coordinate is \(e^u-\epsilon e^{mu}\). It begins at \(1-\epsilon\), moves beyond that value for small positive \(u\), has one positive maximum where \(m\epsilon e^{(m-1)u}=1\), and returns to \(1-\epsilon\) before
\[
 T=((P-1)\log m+\log\log m+\log A)/m
\]
for any fixed \(A>2P\) and all large \(m\). Indeed \(e^T-\epsilon e^{mT}=1+T+O(T^2)-A\log m/m<1-\epsilon\). The path stays within \(O(T)\) of the marked wall point, starts toward the actual solid by transversality of the nearest-point normal, and comes back to exactly the same physical point. Thus no global wall angle or circle action is needed for this geometry. This construction works just as well for a boundary sphere or a boundary of genus greater than one. In particular the lack of a global submersive circle coordinate is a limitation of the torus proof, not a topological prohibition of such paths.

In inverted physical coordinates, after the ordinary three-dimensional Kelvin multiplication, the physical wave locally satisfies \(\Delta_{w,z}v+k^2\delta^2|Y|^{-4}v=0\). For its pullback \(W=v(F_m(w,z))\) the equation is
\[
 \Delta_w W+|1-m\epsilon w^{m-1}|^2\left(\partial_z^2 W+
            k^2\delta^2 |F_m(w,z)|^{-4}W\right)=0.
\]
It is an analytic chain-rule identity through the fold and regular near the entire proposed return. The true outer physical data give zero Dirichlet trace on the *old* inverted wall. That wall is tangent to the plane \(\Re w=1\) at \((1,0)\), but is generally curved nearby. The equation has both meridional derivatives of order two with coefficient one; the longitudinal coefficient is real nonnegative and can vanish at the fold.

If the pulled physical solution could be continued along this path with \(W(e^u,0)/u\) uniformly close to its nonzero native conormal scale, a strictly buried rival would be excluded by exactly the first-hit argument of the torus theorem. The Fourier estimate on a full flat periodic cylinder does not provide this here. A curved-wall flattening \(s\mapsto s-s_{\rm wall}(\theta,z)\) introduces in particular \(|F'_m|^2(\partial_z s_{\rm wall})^2 W_{ss}\) and mixed terms. Both first derivatives of the wall graph vanish at the mark, but control at a point does not bound the complex neighborhood needed for an elliptic Cauchy continuation. Uniform estimates also need to account for variation of the incident conormal with \((k,d)\). This is the outstanding step on a general analytic wall.

**What worked.** Putting the Kelvin center a normal distance inside the desired boundary point creates a bounded true exterior and a unique contact with its supporting sphere. A polynomial in a fixed complex planar projection remains uniformly small on that entire exterior and produces an explicit real return through a critical point. The marker and the transformed PDE are globally compatible with any original surface topology.

**Where it stops.** The real return geometry alone does not force the continued physical value to stay nonzero. No unrestricted spherical or arbitrary-genus identification theorem follows from this experiment.
