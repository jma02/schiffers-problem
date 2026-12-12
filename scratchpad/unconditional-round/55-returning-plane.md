# A sum rule for the depths of candidate wall contacts on a ray

Fix one incident plane \(e^{ikd\cdot x}\) and its calibrated far field \(F\), with scattered wave \(w(r\omega)=r^{-p}e^{ikr}(F(\omega)+O(r^{-1}))\), \(p=(n-1)/2\). Let \(C\) be any compact convex carrier of the measured outgoing germ, so that \(w\) has a single-valued Helmholtz continuation outside \(C\). One may use the least such carrier, which is determined by the data, or the convex hull of a specified reference obstacle. Set \(U=e^{ikd\cdot x}+w\) there. All quantities below use this one measurement and its analytic continuation. [Least convex carrier and its field](../when-the-convex-continuation-carrier-is-common-material.md)

## Exact sum in the incident direction

Choose \(b>h_C(d)=\max_{a\in C}a\cdot d\), \(y\in d^\perp\), and any \(\ell>0\). Write
\[
 f(z)=e^{-ikz}U(y+zd),\qquad a=F(d),\qquad
 L(\zeta)=\begin{cases}
 a(\ell+\zeta)^{-1/2}-\tfrac12a^2(\ell+\zeta)^{-1},&n=2,\\
 a(\ell+\zeta)^{-1},&n=3,\\
 0,&n\ge4.
 \end{cases}
\]
Take the square root positive on the positive real axis. The integral below is absolutely convergent and independent of \(\ell\). All zeros in the open half-plane, including nonreal zeros, enter with their multiplicities.
\[
 \boxed{\quad J_y(b):=\frac1{2\pi}\int_{\mathbb R}
    \big[\log|f(b+is)|-\Re L(is)\big]ds
       =\sum_{f(z)=0,\ \Re z>b}(\Re z-b).\quad}               \tag{1}
\]
In particular \(J_y\) is a nonnegative, convex, decreasing, locally piecewise-linear function of \(b>h_C(d)\). Its slope jumps give the real coordinates and multiplicities summed over complex zeros at each coordinate.

For any realizing closed solid \(D\), let \(s_D(y)\) be its last point coordinate on the line \(y+\mathbb R d\), whenever the line meets \(D\). If \(s_D(y)>b\), then
\[
                        s_D(y)-b\le J_y(b).                    \tag{2}
\]
The branch on the open ray beyond this point is the native total of \(D\), by agreement near infinity followed by continuation along the ray. Its boundary value at the endpoint is zero. If \(C=\operatorname{conv}K\) for a reference obstacle \(K\subset D\) with the same data, \(U_K\) vanishes on the entire outer wall in the half-space. All its intersections with the line at depths \(s>b\) contribute to (1), each with its holomorphic zero multiplicity. For arbitrary candidates one can combine distinct certified last-contact coordinates on the same line in the single sum. A coincident coordinate is counted once unless additional multiplicity is proved. Densely many intersections on one bounded forward segment would contradict discreteness of the zeros.

**When the sum identifies a whole wall component.** Suppose a verified candidate has a smooth front graph \(s=s_*(y)>b\) over an open transverse patch \(P\). Here front means the last intersection of that candidate on each full line. Suppose the count \(-J_y'(b+)\) equals one for every \(y\in P\). Then every other admissible candidate either contains the whole material component of this graph, or misses the entire open region \(\{y+sd:y\in P,\ s>b\}\), if the graph lies on a single component. Indeed a candidate entering that region has an interior ball there by regular closedness. On the open projection of this ball each of its last hits must equal \(s_*(y)\), since the verified point already accounts for the unique zero. This gives a common open graph patch with the same fluid side. The upper rays reach infinity free of both solids, so the exposed-patch lemma identifies their whole material components. Thus a count made before naming the rival excludes all its material from the region if it omits the verified component. [Exposed-patch lemma and proof](../../finite-list/finite_list.tex#L374)

**Complex continuation along the line.** Enclose \(C\) in a smooth bounded domain lying strictly behind the plane \(x\cdot d=b\). Green representation of the continued outgoing field on its boundary supplies single and double layers. For a source point \(x_0=t d+v\), their complex distance is the square root with positive real part of
\[
                     (z-t)^2+|y-v|^2 .
\]
It is holomorphic on a neighborhood of the closed right half-plane \(\Re z\ge b\), since \(t<b\) with uniform clearance. At large \(|z|\) there the root is \(z-t+O(1/z)\) uniformly in \(x_0\). The outgoing Hankel expansion and its first derivative hold uniformly in this sector. In particular
\[
              f(b+\zeta)=1+a\zeta^{-p}+O(|\zeta|^{-p-1})
                \qquad(\Re\zeta\ge0,\ |\zeta|\longrightarrow\infty).    \tag{3}
\]
Indeed each source contributes its forward far coefficient at order \(\zeta^{-p}\), with the same phase as on the real forward ray. This also follows by identifying the uniform leading coefficient on the real ray. The incident and outgoing longitudinal exponential factors agree in this direction. [Hankel large-argument and derivative expansions](https://dlmf.nist.gov/10.17)

Consequently \(f\) has only finitely many zeros in the closed half-plane. Put \(g(\zeta)=f(b+\zeta)e^{-L(\zeta)}\). Its logarithm chosen near infinity is \(O(|\zeta|^{-1-\epsilon})\) for some \(\epsilon>0\), by (3) and the quadratic term in the logarithm when \(n=2\). Remove its zeros \(z=b+\alpha\) with \(\Re\alpha>0\) using the finite product \(B(\zeta)=\prod(\zeta-\alpha)/(\zeta+\bar\alpha)\). Then \(|B(is)|=1\), and the harmonic function \(\log|g/B|\) has the half-plane Poisson representation with boundary values \(\log|g(is)|\). For a zero on the boundary one may first move \(b\) slightly, then pass to the limit. Local holomorphic factorization at the finitely many boundary zeros gives convergence of the logarithms in local \(L^1(ds)\); (3) gives uniform integrable tails after subtraction by \(L\). Evaluate the Poisson representation at real \(R\to+\infty\), multiply by \(R\), and use dominated convergence. The \(g\)-term tends to zero and \(-R\log|B(R)|\to2\sum\Re\alpha\). This proves (1).

## A weighted bound in every direction

For any unit \(e\), choose \(b>h_C(e)\), \(y\perp e\), and put \(f_e(z)=e^{-ikd\cdot(y+ze)}U(y+ze)\). Choose \(r>0\) with \(f_e(b+r)\ne0\). Let \(s_j>b\) be distinct certified real zero coordinates on this line, for instance last wall contacts of candidates, counted with any certified multiplicities. Then
\[
 \sum_j\log\frac{r^2+(s_j-b)^2}{|r^2-(s_j-b)^2|}
 \ \le\ \frac1\pi\int_{\mathbb R}
 \frac{r^2\log|f_e(b+\sqrt{it})|}{r^4+t^2}\,dt
              -\log|f_e(b+r)| .                                \tag{4}
\]
The square root has nonnegative real part. Thus two rays in the complexified longitudinal coordinate suffice for an upper bound on real wall contacts in any chosen direction, including a direction separating the convex hulls of an unordered pair. A single contact consumes the displayed strictly positive summand. All the selected contacts share the same bound, regardless of the geometry behind the plane.

For the proof the same source representation now gives a scattered-to-incident ratio bounded on \(z=b+\zeta\), \(|\arg\zeta|\le\pi/4\), by a constant times \(\exp[k(1-d\cdot e)|\Im\zeta|]\). Hence \(G(\xi)=e^{-q\sqrt\xi} f_e(b+\sqrt\xi)\) is bounded and analytic on \(\Re\xi>0\) for any real \(q>k(1-d\cdot e)\). Remove from \(G\) the finite Blaschke factors at the specified positive zeros \(\xi_j=(s_j-b)^2\). The quotient remains bounded analytic, by the maximum principle for finite Blaschke division. Its logarithmic modulus at \(r^2\) is bounded above by the Poisson average of its boundary logarithm. This is the subharmonic Poisson inequality for a nonzero bounded analytic function, obtained from disk Jensen after moving the evaluation point to the origin. The boundary log is integrable with this weight. The Poisson average of \(\Re\sqrt{it}\) is \(r\), as follows either by direct integration or the Poisson formula for the sublinear harmonic function \(\Re\sqrt\xi\). The auxiliary damping cancels exactly, yielding (4).

## A physical sharpness check on the forward ray

For a three-dimensional soft ball of radius \(A\), use its center as origin, \(y=0\) and \(b=A/2\). For all sufficiently small \(x=kA>0\), the only zero of the forward axial trace in \(\Re z>A/2\) is the simple zero at the physical wall \(z=A\). Thus \(J_0(A/2)=A/2\), with equality in (2). This uses the exact traveling plane and its true outgoing field.

To verify the assertion, set \(u=A/z\). Axial evaluation of the sound-soft spherical expansion gives
\[
 f(z)=1-e^{-ikz}\sum_{j\ge0}(2j+1)i^j
             \frac{j_j(x)}{h_j^{(1)}(x)}h_j^{(1)}(kz).
\]
Here \(j_j,h_j^{(1)}\) denote the spherical Bessel and outgoing Hankel functions. For \(|u|\le2\), the series in \(u\) converges uniformly and equals \(1-u+O(x)\). The order-zero term being subtracted is \(u e^{-ix}\sin(x)/x\). For the tail, the exact outgoing polynomial in \(1/(kz)\), after stripping \(e^{ikz}/(kz)\) and unit phases, has coefficients \(c_{jm}=(j+m)!/[2^m m!(j-m)!]\). Their largest-degree coefficient is \(c_{jj}=(2j-1)!!\), and \(c_{jm}/c_{jj}\le1/(j-m)!\). At real small \(x\) this gives \(|h_j^{(1)}(x)|\ge (2j-1)!!/(2x^{j+1})\), since the lower terms have total relative magnitude at most \(e^x-1\). The regular Bessel series gives \(|j_j(x)|\le Cx^j/(2j+1)!!\) uniformly in \(j\). Combining the estimates bounds the \(j\)-th tail term on \(|u|\le2\) by \(C(2x)^j/(2j-1)!!\). The series provides the required continuation, including at \(u=0\). The right half-plane becomes \(|u-1|<1\). On its bounding circle \(|1-u|=1\), so Rouché's theorem gives exactly one zero with multiplicity. The Dirichlet condition supplies \(u=1\). The asymptotic at complex infinity for (1) also follows directly from this axial series. [Spherical Hankel finite expansions](https://dlmf.nist.gov/10.49#i)

The single-zero conclusion persists for all transverse \(y\) in a neighborhood of zero with the same \(b=A/2\). The spherical expansion above converges normally in real-space value on compact subsets of \(r>0\) by the same factorial bounds and \(|P_j(\cos\theta)|\le1\), so the center alone is a convex carrier. Apply the compact layer representation on a smaller sphere inside \(b\). It gives continuity in \(y\), locally uniformly for bounded complex \(z\) in the closed half-plane, and the uniform limit one at infinity for \(y\) in a compact neighborhood. There were no zeros on the guard line at \(y=0\) by the strict Rouché estimate. A large half-disk and the argument principle now give the same zero count for every sufficiently small \(y\). The real zero is at \(s_*(y)=\sqrt{A^2-|y|^2}\). The whole-component alternative above therefore applies on an open forward cylinder.

The exact forward coefficient removes the nonintegrable tails of one longitudinal log-modulus integral. Existing high-frequency support estimates use real-plane observations and compare across wavenumbers. Equations (1) and (4) apply at one prescribed frequency, and their input requires analytic continuation of exact data. They bound exposed depths and can reject a candidate or a proposed simultaneous pair of contacts. The sphere attains a positive depth exactly. The estimates give no general contradiction when two proposed walls fit within the same budgets. [Real-plane support and growth estimate](../exterior-plane-growth-at-fixed-pair-matches.md)
