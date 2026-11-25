# An inverse-distance gradient at the other endpoint of the quadratic oval

For the true planar solid with wall \(f(t)=t+t^2/K,\ |t|=1,\ K>4\), let \(e=-1/K\). Its physical total field has a single-valued continuation \(U\) outside \([e,0]\). For every positive frequency and every prescribed real traveling plane wave,
\[
                  0<\limsup_{r\downarrow0}r|\nabla U(e-r)|<\infty .
\]
This yields a constraint on an entirely unrestricted equal-data \(C^2\) rival: its closed solid meets the **strict** real ray \((-\infty,e)\). In conjunction with the positive-ray test, its diameter is strictly greater than \(1/K\). For a convex rival the whole data-determined segment belongs to its interior once the direct mark \(0\) is known to lie in that interior. Similarities transport the rays, endpoint and gradient assertion. [Least convex carrier and positive-ray test](even-dimensional-wall-monodromy.md)

Use the outward real coordinate based at \(e\), so the segment is on the nonpositive axis and the physical left ray above is now the positive axis. As in the [endpoint determination](quadratic-oval-endpoint-growth.md), the native complexified total is single-valued on the product of the two right half-planes in characteristic coordinates \(z,w\). The quadratic wall has two reciprocal analytic Schwarz branches through the origin. Their common native zero identities follow by continuing the unit-circle seed along real parameter values, with both coordinates in these half-planes. Their derivatives at the endpoint are \(\lambda=p^{-2}>1\) and \(\lambda^{-1}\), where \(p=(-K+\sqrt{K^2-4})/2\). Linearize the two inverse branches by one real holomorphic coordinate \(\psi\), where \(\psi(0)=0,\ \psi'(0)=1\), so their graphs have the form \((z,w)=(\psi(r),\psi(\lambda^{\pm1}r))\). This follows by Koenigs linearization of the contracting branch. Only positive small real parameters are needed below.

Put \(\ell=\tfrac12\log\lambda\) and define
\[
     v(\tau,x)=U\big(\psi(e^{\tau+x}),\psi(e^{\tau-x})\big),
             \qquad |x|\le\ell,\quad \tau\le\tau_0 .
\]
Here \(\tau_0\) is fixed sufficiently negative. The two wall identities give homogeneous Dirichlet conditions at \(x=\pm\ell\). The characteristic Helmholtz equation becomes the genuine one-dimensional wave equation with decaying potential
\[
 v_{\tau\tau}-v_{xx}+P(\tau,x)v=0,\qquad
 P=k^2e^{2\tau}\psi'(e^{\tau+x})\psi'(e^{\tau-x}).
\]
Uniformly on the interval, \(P\) and \(P_x\) are \(O(e^{2\tau})\). The Cauchy data of \(v\) cannot both vanish identically at any fixed time. Otherwise wave uniqueness would make \(U=0\) on an open set of the two independent real characteristic parameters. Holomorphic identity then gives a zero physical exterior total, contrary to the traveling plane plus decaying scattered wave.

Write \(\mathcal H=H^1_0(-\ell,\ell)\times L^2(-\ell,\ell)\) with norm squared \(\|v_x\|_2^2+\|v_\tau\|_2^2\). Integration of the energy identity, Poincaré's inequality and the integrability of \(P\) bound this squared norm above and strictly below as \(\tau\to-\infty\), since its absolute derivative is at most \(C e^{2\tau}\) times the norm squared. For the free Dirichlet wave group \(S_0(\tau)\), the vector
\[
                         S_0(-\tau)(v,v_\tau)
\]
therefore converges to nonzero data \(g\). More precisely, its time derivative is \(S_0(-\tau)(0,-P v)\). The source has norm \(O(e^{2\tau})\) even in \(\mathcal D=(H^2\cap H^1_0)\times H^1_0\), because \(P v\) vanishes at the endpoints and \(P_x,v_x\) have the bounds just proved. The data of \(v\) at finite \(\tau\) belong to \(\mathcal D\) by analyticity and the wall traces. The free group is isometric in its generator graph norm there, as is seen directly in the Dirichlet sine basis. Integration from \(-\infty\) gives
\[
                 \|(v,v_\tau)-S_0(\tau)g\|_{\mathcal D}
                                      =O(e^{2\tau}).
\]
In particular \(v_\tau(\tau,0),v_x(\tau,0)\) differ by \(O(e^{2\tau})\) from the corresponding derivatives of a nonzero free wave, by the one-dimensional Sobolev inequality.

Every such free wave is periodic in \(\tau\) with period \(4\ell\). Its time derivative and spatial derivative cannot both vanish for all times at \(x=0\). In the Dirichlet basis \(\sin(n\pi(x+\ell)/(2\ell))\), time differentiation there sees all odd modes, and spatial differentiation sees all even modes. Orthogonality of their distinct temporal frequencies implies zero data if both derivatives vanish identically. Thus the limsup of the sum of their magnitudes is strictly positive and finite. On the physical diagonal \(x=0\), these two derivatives equal \(e^\tau\psi'(e^\tau)\) times \(U_z+U_w\) and \(U_z-U_w\), respectively. They are the two physical gradient components up to multiplication of the second by \(i\). Since the physical distance is \(\psi(e^\tau)\sim e^\tau\), the gradient assertion follows.

If a rival missed the entire strict left ray, that ray would stay in its fluid and the two fields would coincide along it by continuation from infinity. The rival gradient is bounded near its endpoint if that endpoint is in the fluid or on its \(C^2\) Dirichlet boundary. If the endpoint is in the solid's interior, the ray already meets the solid. These alternatives prove the strict hit. Combined with the interior status of the direct endpoint, it also gives \([e,0]\subset\operatorname{int}(\operatorname{conv} B)\) for **every** equal-data rival \(B\): the convex hull contains the cone from a small disk about zero to a point strictly to the left of \(e\). [Direct endpoint in every rival](quadratic-oval-unrestricted-rival-marks.md)
