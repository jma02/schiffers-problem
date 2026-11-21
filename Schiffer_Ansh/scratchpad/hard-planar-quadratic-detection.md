# Quadratic detection of every invisible planar Neumann displacement

Take any smooth planar sound-hard obstacle and one prescribed traveling plane wave at any \(k>0\). Let \(F\) be the full complex far-field map in normal graph coordinates. For every nonzero smooth real speed \(h\) in its first derivative kernel,

\[
 D^2F[h,h]\notin \operatorname{ran}(DF)
\]

where the range here is the actual range on smooth displacement fields. Consequently every smooth path with nonzero initial normal velocity changes the datum at first or second order, whatever its normal acceleration. No closed-range estimate in the measured far-field norm is used.

## 1. The first-order invisible direction changes the curvature of the complex trace

On each component on which \(h\not\equiv0\), use the [exact first-order classification](hard-planar-shape-kernel.md): the trace satisfies \(E=[U_s,U_{ss}]-k^2W=0\), \(W=[U,U_s]\ne0\), and \(h=C/W\), \(C\ne0\). For a smooth deformation with this velocity the Eulerian field derivative \(u'\) vanishes in the entire exterior by Rellich. At time zero choose a parametrization of material wall points with normal velocity \(h\nu\) and no tangential velocity. The material derivative of the wall trace is then \(\dot U=u'+h\partial_\nu u=0\).

Set \(\ell=\langle\partial_s\nu,T\rangle\) and \(\gamma=\ell h\), so the first variation of the line element is \(\partial_t ds=\gamma\,ds\). Commuting arclength differentiation with material differentiation gives

\[
 \dot U_s=-\gamma U_s,\qquad \dot U_{ss}=-2\gamma U_{ss}-\gamma_s U_s,\qquad
 \dot W=-\gamma W.
\]

Thus on the exceptional component

\[
 \dot E=-2k^2\gamma W=-2k^2 C\ell . \tag{1}
\]

The normal curvature factor \(\ell\) is nonzero somewhere on every closed planar component. In particular a normal graph path with initial speed \(C_j/W_j\) on *each* exceptional component, \(C_j\ne0\), and zero speed on the other components, leaves all of these exceptional conditions simultaneously at every sufficiently small nonzero parameter. The other components remain nonexceptional, by the closedness argument in section 3.

## 2. Acceleration cannot cancel the measured second derivative

Along any smooth path, let \(v_t\) be its instantaneous normal speed on the current boundary and \(w_t\) the Eulerian first derivative of its physical solution there, an outgoing Helmholtz solution. Its Neumann trace is

\[
 B_t=(v_t (U_t)_s)_s+k^2 v_tU_t\,,\qquad [(U_t)_s,B_t]=v_t E_t .
\]

This identity uses only the speed normal to the current wall, regardless of how the moving wall is parametrized. At time zero \(w_0=0\) and \(B_0=0\). The Eulerian derivative \(z\) of \(w_t\) there solves the outgoing homogeneous Helmholtz equation and has far field \(d^2F/dt^2\). Differentiating the moving conormal trace \(\partial_{\nu_t}w_t\) at zero gives exactly \(\partial_\nu z\): the terms from varying the normal and the evaluation point involve only the identically zero field \(w_0\) and its spatial derivatives. Hence

\[
 [U_s,\partial_\nu z]=h\dot E=-2k^2\ell h^2W \tag{2}
\]

on every active component. The unknown derivative of \(v_t\) drops out because \(E_0=0\). Equation (2) is nonzero at a curved point of that component. If the measured second derivative vanished, Rellich would make \(z\equiv0\), a contradiction. Taking a graph path with arbitrary second height derivative \(g\) gives the initial range assertion via \(d^2F/dt^2=D^2F[h,h]+DF[g]\).

If the reference is specified and the full second-order column is available, exterior continuation determines \(z\). On every curved subarc the initial invisible coefficient has the same recovered square

\[
 C^2=-\frac{W}{2k^2\ell}[U_s,\partial_\nu z].
\]

## 3. The nonexceptional condition persists

A component with \(E\not\equiv0\) retains a nonzero witness under \(C^2\) trace and metric convergence. For the remaining case \(E\equiv0\) with a zero of \(W\), the trace itself has no zero by the [distinct-orders argument](hard-planar-shape-kernel.md). Such a zero of \(W\) at \(s=0\) must have \(U'=0\): wherever \(U'\ne0\), the relation \(E=0\) gives \(U''+k^2U=A(s)U'\) with smooth real \(A\) and \(W'=AW\); vanishing identically on an arc is excluded for the physical current.

Rotate \(U=x+iy\) so \(x(0)>0=y(0)\). The vanishing order \(n\ge2\) of \(y\) is finite. Divide \(x'y''-y'x''=k^2(xy'-yx')\) by \(y'\) on a punctured interval and pass to zero using \(y''/y'\sim(n-1)/s\) and \(y/y'\sim s/n\). This yields \((n-2)x''(0)=k^2x(0)>0\). Thus \(n\ge3\), \(x''(0)>0\), and the tangent \(U'\) points nearly radially inward just before zero and nearly radially outward just after.

If regular exceptional traces approximated this one, pass to a subsequence with the same current sign and conjugate if necessary to make it positive. At fixed nearby points on the two sides the derivative of the limiting trace is nonzero; choosing the points sufficiently close, \(\arg U'_j-\arg U_j\in(0,\pi)\) is near \(\pi\) on the left and near zero on the right. The trace itself stays close to the positive real number \(x(0)\) throughout this short interval, so it admits a single argument of small variation there, uniformly in \(j\). The prescribed continuous argument of \(U'_j\), obtained by adding these two arguments, would decrease between the endpoints. Yet its derivative is \(k^2W_j/|U'_j|^2>0\) everywhere. This contradiction proves persistence.

Consequently first-derivative injectivity is open among smooth reference shapes in the stated graph topology, and dense by the explicit normal directions of section 1. Every sufficiently small nonzero member of that path has the nonlinear local uniqueness from the companion note.

**What worked.** A first-order invisible motion leaves the material field trace unchanged. It still changes the arclength metric, multiplying the two determinants in the shape equation by different factors. Curvature makes that discrepancy visible at second order independently of acceleration. **Where it stops.** A quadratic signature measures the square of the invisible coefficient. This result alone does not rule out two distinct nearby shapes on opposite sides of an exceptional reference with the same nonreference datum.
