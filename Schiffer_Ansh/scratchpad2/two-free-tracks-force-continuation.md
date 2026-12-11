# Two free characteristic zero tracks force analytic continuation at almost every access

Consider two independent holomorphic solutions \(U=(U_1,U_2)^T\) of \(U_{zw}=-pU\), \(p=k^2/4>0\), reached on the same continued branch. This result concerns a possible **maximal continuation boundary**, which need not be a physical wall and need have no regularity. Neither its shape nor any limiting trace of \(U\) is prescribed.

Let \(z=\Phi(\xi)\) be a locally univalent characteristic chart on the unit disk with
\[
                           \int_{\mathbb D}|\Phi'|^2<\infty .
\]
A univalent chart with bounded image suffices. In the other variable work on a fixed bounded simply connected free patch \(W\) with finite intrinsic diameter and smooth boundary. Assume \(U\) is holomorphic on the disk times a neighborhood of \(\overline W\) in these coordinates. Let \(T_1,T_2\) be nonconstant holomorphic functions of \(\xi\) taking values in a fixed compact subset of \(W\), with \(T_1\not\equiv T_2\), such that
\[
                         U(\Phi(\xi),T_j(\xi))=0,\qquad j=1,2.
\]
Then **along almost every radius, the two solution germs extend holomorphically in the physical variable \(z\) through the limiting value of \(\Phi\)**, on a full disk times every smaller \(w\)-patch in \(W\). Both zero tracks also extend in that variable. Thus on a genuine continuation barrier of positive angular measure in such a chart, two simultaneous compact free tracks of the stated kind are impossible.

The free patch may also be a simply connected region on a covering surface with a locally univalent \(w\)-coordinate, a finite intrinsic path bound and compact closure in the surface. In that case the tracks must have nonidentical projected coordinates. Use the same integrals against \(dw\) on the lifted paths. Compact interior evaluation takes place in ordinary coordinate disks.

## The field bound costs only the length of the first projection

Write a prime for differentiation in the physical \(z\)-coordinate and put \(F=U_w\), taking values in the Banach space of vectors holomorphic in \(W\) and continuous on its closure with the sup norm. Then
\[
            U(w)=\int_{T_1}^w F(q)\,dq,\qquad
            F'(w)=-p \int_{T_1}^w F(q)\,dq .                         \tag{1}
\]
For clarity the \(z\) argument is suppressed. The integral is bounded in this norm uniformly for allowable \(T_1\). Along a radius in the disk the norm of \(F\) is bounded by \(C\exp(C L(\theta))\), where \(L(\theta)=\int_0^1|\Phi'(r e^{i\theta})|\,dr\). This is Gronwall's inequality for (1), without a derivative of either track. By the area assumption and Cauchy–Schwarz away from the center, \(L\in L^2(d\theta)\). Thus for almost every radius \(z\) has a finite limit, and \(F\) has a norm limit by integrating (1). The bounded tracks have finite radial limits by Fatou, remaining in the given compact set. All interior \(w\)-derivatives of \(F\) have limits there by Cauchy's formula.

Any nonzero holomorphic scalar expression polynomial in these evaluations and tracks has nonzero radial limits almost everywhere. Indeed its positive log is bounded by \(C(1+L(\theta))\). Jensen's formula gives a uniform upper bound on the integral of the negative log as the radius tends to 1, after removing any finite zero order at the center. Fatou gives the assertion. This also applies to nonidentically zero quotients of such expressions after clearing denominators.

## A closed differential system, including collinear conormals

Put \(V_j=F(T_j)\), let \(a_j\) be the second component of \(V_j\), and \(e_j=(V_j)_1/a_j\). Neither \(a_j\) vanishes identically. Otherwise \(U_2\) has zero value and transverse derivative along a noncharacteristic open part of a nonconstant track, forcing it to vanish identically. The same argument with \(U_1-c U_2\) shows \(e_j\) is nonconstant. Work meromorphically before selecting ordinary endpoints. Differentiating \(\int_{T_1}^{T_2}F=0\) yields
\[
        V_2 T_2'- V_1 T_1'=p\int_{T_1}^{T_2}U(w)\,dw .                \tag{2}
\]
If the two vectors are generically independent, (2) gives both track derivatives. Otherwise \(e_1=e_2=e\). Equation (1) gives \(F'(T_j)=0\), where the prime is a partial derivative before evaluation. Hence
\[
        e'=\lambda_j a_j T_j',\qquad
        \lambda_j=\frac{(\partial_w F_1)(T_j)-e(\partial_w F_2)(T_j)}
                         {a_j^2}.
\]
The two \(\lambda_j\) are not identically zero, since \(e\) is nonconstant. If \(\lambda_1-\lambda_2\not\equiv0\), the equality of these derivatives and the second component of (2) give the required invertible system. In the remaining case \(a_1 T_1'=a_2 T_2'\), so (2) gives \(\int_{T_1}^{T_2}U=0\) identically. Differentiate this last equality. The endpoint values are zero and the derivative of \(U(w)\) by (1) is \(-V_1 T_1'-p\int_{T_1}^w U(q)\,dq\). Consequently
\[
      (T_2-T_1) a_1 T_1'
                  =-p\int_{T_1}^{T_2}(T_2-w)U_2(w)\,dw ,
           \qquad a_2 T_2'=a_1 T_1' .
\]
This also gives both derivatives. In all three cases the denominators used have finite nonzero limits along almost every radius by the preceding log estimate. No actual wall Cauchy data were used.

Together with (1) these formulas are an autonomous holomorphic ODE in \(z\) for \((F,T_1,T_2)\) near the limiting state. Primitive operators are bounded, and evaluations of all finite \(w\)-jets are holomorphic on the chosen compact interior neighborhoods. Holomorphic ODE existence gives a solution on a full disk about the limiting \(z\). This solution coincides with the original on the final portion of the rectifiable radial projection, by Lipschitz uniqueness integrated back along that finite-length path from the common limiting state. Local holomorphic identity gives equality of the germs, even if the projected path was not simple. Formula (1) recovers the asserted continuation of \(U\).

**Limit.** A single complex zero track at a nonphysical boundary does not give (2). This argument requires the two tracks on one common characteristic chart with the same solution branch. The existence of two disjoint real wall ovals has not been shown to imply that access. The [physical-wall argument](finite-wall-free-characteristic.md) uses the prescribed physical zero trace as an extra relation when only one remote free zero is given.
