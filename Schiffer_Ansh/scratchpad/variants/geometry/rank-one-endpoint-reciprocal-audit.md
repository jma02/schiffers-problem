# One rank-one endpoint statistic, three reciprocal probes, and sharp two-point stability

Let \(K\Subset D\) be soft, \(d\) the single plane wave, \(\Gamma=\partial D\), \(\eta=\partial_\nu U_D(d)\), \(g=U_K|_\Gamma=M_K\eta\), and \(\Delta=F_D-F_K=-B_K\eta\). The Hermitian product is linear in its first entry. In the three-dimensional outgoing normalization, denote by \({\cal P}_D\) the outer-wall linear receiver \(-4\pi b(d)+2ik\int b\overline{F_D}\). Green's identity for \(\Delta\) with exterior trace \(-g\), and radiative flux, give
\[
 a={\cal P}_D(\Delta)=\langle g,\eta\rangle,
 \qquad\Im a=k\|\Delta\|_2^2.
\]
The first Born change of the Hermitian rank-one coating \(Qf=\eta\langle f,\eta\rangle\) is \(B=a\Delta\). Hence \({\cal P}_D(B)=a^2\), and \(a\) is the unique square root of strictly positive imaginary part whenever \(B\ne0\). If \(B=0\), \(\Delta=0\). Such a coating can be nonreciprocal for a complex conormal, although it is positive semidefinite. The same statistic is computable from the actual uncoated \(F_K\) and the chosen known \(F_D\); in that use it does not supply additional information.

## Three positive real reciprocal probes suffice

Write \(\eta=u+iv\) with real wall functions \(u,v\). For \(\xi\in\{u,v,u+v\}\) use the real rank-one coating \(Q_\xi f=\xi\langle f,\xi\rangle\), and let \(b_\xi\) be its first Born column. Set \(s_\xi=\int_\Gamma \xi g\). Then \(b_\xi=-s_\xi B_K\xi\), with exterior trace \(f_\xi=-s_\xi M_K\xi\). Reciprocity of the Green kernel gives \(\int\eta M_K\xi=\int\xi M_K\eta=s_\xi\). The ordinary exterior bilinear representation \(4\pi w^\infty(-d)=\int_\Gamma w\,\partial_\nu U_D(d)\) for an outgoing field yields
\[
 s_\xi^2=-\int_\Gamma\eta f_\xi=-4\pi b_\xi(-d).
\]
Thus the three backscatter readings give \(s_u^2,s_v^2,(s_u+s_v)^2\), determining \((s_u,s_v)\) up to one simultaneous sign unless both vanish. The sign is fixed by \(\Im(s_u-i s_v)=\Im a>0\). If both vanish then \(a=0\) and the desired difference is zero. If \(u,v\) are independent and the difference is nonzero, at least two independent members of \(u,v,u+v\) have nonzero \(s\). For each, \(B_K\xi=-b_\xi/s_\xi\), so linear algebra gives \(B_K\eta\) and the full \(\Delta\). If the real and imaginary conormal functions are proportional, just one nonzero real profile in that span suffices. No measured Cauchy continuation is needed for this procedure. These three derivative columns describe three additional coatings on the same radiation problem; they are not readings supplied by the original unmodified scattering configuration.

The third profile is material for a general passive algebra. In the normalized model \(k=Z=1, C=A\), take diagonal \(A\) with entries \(z_j=(x_j-i)^{-1}\) at \(x=(1,-1,2,-2)\), \(u=(1,1,1,1)^T\), \(v=(-7/5,7/5,0,0)^T\), and \(\eta=u+iv\). The matrices \(A\) and \(A'\) exchanging its final two entries are both reciprocal with \(\Im A=A^*A\). Here \(u^TAu=7i/5\), \(u^TAv=-7/5\), so \(s_u=0\) for both. The vector \(Av\) and scalar \(s_v\) coincide. Thus the two real probes \(uu^T,vv^T\) have identical complete first Born columns, although \(A\eta\ne A'\eta\). This is a matrix test, not a claim that two geometric obstacles realize it.

## Only backward scalar measurements are required for the discrepancy norm

Write \(c_\xi=-4\pi b_\xi(-d)\). No other receiver directions enter
\[
 Z=(1+i)c_u+(-1+i)c_v-i c_{u+v}=a^2,\qquad
 \|\Delta\|_2^4=\frac{|Z|-\Re Z}{2k^2}.
\]
If only the equality decision is required, \(c_u=c_v=0\) is already necessary and sufficient. If the original full column is available, \(s_u-i s_v={\cal P}_D(\Delta)\) and \(s_u+i s_v=-4\pi\Delta(-d)\) are already known. The extra observations in the three-profile experiment are therefore conceptually distinct from computing a synthetic statistic using the unmodified full column.

For independent \(u,v\), three real positive semidefinite coating forms are minimal for *linear synthesis* of \(a^2\) from backward scalar derivatives for arbitrary source coordinates. In fact the real and imaginary parts of \((u-iv)(u-iv)^T\) span a two-dimensional real space; every nonzero member is congruent on that span to \(\left(\begin{smallmatrix}p&r\\r&-p\end{smallmatrix}\right)\) and is indefinite. Two real positive semidefinite forms therefore cannot span those two parts.

Even nonlinear recovery of the norm from the two particular backward squares \(c_u,c_v\) can fail in the general reciprocal passive algebra. With \(u=e_1,v=e_2\) take the two complex symmetric compressions
\[
 M_1=\epsilon\begin{pmatrix}i&0\\0&3i\end{pmatrix},\qquad
 M_2=\epsilon\begin{pmatrix}i&-2\\-2&i\end{pmatrix},\qquad 0<\epsilon<1/5.
\]
Then \((s_u,s_v)=(i\epsilon,-3\epsilon)\) and \((-i\epsilon,-3\epsilon)\), so the two squares agree, but \(\Im(\eta^*M\eta)\) is \(4\epsilon\) or \(2\epsilon\). These compressions admit exact finite-dimensional dilations with \(\Im A=A^*A\) and real reciprocity. First use a real orthogonal matrix to diagonalize each displayed compression. Every eigenvalue \(x+iy\) lies strictly inside \(\Im z\ge|z|^2\). Dilate it to a two-dimensional real-orthogonal conjugate of a diagonal matrix with entries \(\pm\sqrt{y(1-y)}+iy\), choosing the rotation so that its upper left corner is \(x+iy\). The resulting normal operator is complex symmetric and has the required optical identity. The first two fixed input coordinates still yield precisely the displayed compressions, while the squared norms of the full outputs differ. This is an algebraic obstruction for the two individual backward observations.

## Two-point modulus of continuity for the rank-one inverse

For two possible endpoints \(X,X'\), set \(Y=aX-a'X'\), where \(a={\cal P}_D(X),a'={\cal P}_D(X')\), and \(d_0=\|X-X'\|_2\). Write \(r=\max(\|X\|_2,\|X'\|_2)\), interchanging the two names so that \(\|X\|_2=r\). If \(r>0\), both \(|a|\) and \(|a+a'|\) exceed or equal \(kr^2\) by the optical identities. Since \((a+a')(a-a')={\cal P}_D(Y)\),
\[
 d_0\le \frac{\|Y\|_2}{kr^2}+\frac{|{\cal P}_D(Y)|}{k^2r^3}.
\]
Using \(r\ge d_0/2\) gives \(d_0^4\le (4/k)\|Y\|_2 d_0+8|{\cal P}_D(Y)|/k^2\). In particular
\[
 \|X-X'\|_2\le(8\|Y\|_2/k)^{1/3}+(16|{\cal P}_D(Y)|/k^2)^{1/4}.
\]
The scalar on the right uses the observed forward value in addition to the angular norm; no uniform boundedness of point evaluation on \(L^2\) was assumed. Relative to zero alone one has the stronger \(\|X\|_2\le(\|aX\|_2/k)^{1/3}\).

The general two-point exponent \(1/4\) cannot improve using the optical identities alone. In \(\mathbb C^2\) take \(k=1\), \({\cal P}(X)=X_1\), and for small \(r>0\) put
\[
 a=(1+i)r^2,\quad b=(-1+i)r^2,\quad w=\sqrt{r^2-2r^4},\quad X=(a,w),\quad X'=(b,aw/b).
\]
Both satisfy the exact optical law \(\Im {\cal P}(X)=\|X\|_2^2=r^2\). Their difference has norm asymptotic to \(\sqrt2\,r\), while \(aX-bX'=(4ir^4,0)\). Each optical pair can also be realized algebraically as the first column of a reciprocal normalized passive model: \((1+2ia,2iw)\) has unit norm, and any such unit vector \((u_1,u_2)\) with \(u_2\ne0\) is the first column of the symmetric unitary matrix with second column \((u_2,-\bar u_1 u_2/\bar u_2)\). Taking \(A=(S-I)/(2i)\) gives \(\Im A=A^*A\). The construction for \(X'\) is identical. This proves algebraic sharpness, not sharpness among genuine local geometric obstacles. A separated confocal channel has the additional fact that its entire endpoint is a scalar multiple of its optical coordinate, improving the exponent to [one third](../../one-born-confocal-cusp-and-matrix-obstruction.md).

**What worked.** Exact single-wave flux selects the correct square-root sign. Bilinear reciprocity additionally turns three real physical first derivatives at backward observation into the relative sign information needed to replace the complex rank-one coating.

**What failed.** Keeping only the two separate real profiles can suppress one of the necessary inputs. Without a known one-dimensional separated channel, the optical identity allows differences of size \(r\) to map to vectors of size \(r^4\).
