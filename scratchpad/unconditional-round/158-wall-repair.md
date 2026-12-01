# The current direction on one oblique ray determines the planar far field

Fix one unit incident plane \(p=e^{ikd\cdot x}\), \(k>0\). In the plane choose a unit observation direction \(\omega\ne\pm d\) for which the true scattered far field \(F(\omega)\ne0\). The **unoriented physical current direction** on the far part of the single ray \(r\omega\) determines the entire complex angular pattern \(F\). It suffices to know the line at the discrete ranges
\[
            r_n=\frac{2\pi n}{3k(1-d\cdot\omega)},\qquad n\ge n_0 .       \tag{1}
\]
Alternatively any open segment of that ray beyond a common reporting ball suffices, by real analyticity along the remaining ray. This uses physical observations in clear fluid and imposes no continuation of the director inside the material. For each nonempty soft obstacle, all but finitely many ray angles qualify: its real analytic far field is not identically zero, by Rellich and the nowhere-zero incident trace. The earlier [open-patch result](34-phase-carrier.md) uses two spatial dimensions of current directions.

Write \(U=p+w\), \(\tau=R\omega\) for counterclockwise rotation, \(\kappa=k(1-d\cdot\omega)\), and use the normalization
\[
 w=e^{ikr}r^{-1/2}A,\quad \nabla w=e^{ikr}r^{-1/2}B,
 \qquad A\sim\sum_{j\ge0}a_j(\omega)r^{-j},\quad a_0=F .
\]
Uniform finite-order asymptotics, including angular and radial derivatives, follow by integrating the differentiated outgoing Hankel expansion over a fixed enclosing circle. Only asymptotic expansions to arbitrary finite order are used. [Hankel expansion and derivatives](https://dlmf.nist.gov/10.17)

The exact current on the ray and its coefficients satisfy
\[
 \begin{split}
 J&=kd+r^{-1/2}\Re(e^{i\kappa r}Z)+r^{-1}W,\qquad
 Z=kd\,A-iB,\qquad W=\Im(\bar A B),\\
 Z_0&=k(d+\omega)F,\\
 Z_j&=k(d+\omega)a_j+i(j-\tfrac12)\omega a_{j-1}-i\tau a'_{j-1}\quad(j\ge1).
 \end{split}                                                        \tag{2}
\]
The prime differentiates in angular arclength on the unit circle. These relations follow by differentiating the expression for \(w\) in polar coordinates. In particular \(Z_0,\ldots,Z_j\) recover \(a_0,\dots,a_j\) and \(a'_0,\dots,a'_{j-1}\): pair \(Z_j\) first with \(\omega\), using \(1+d\cdot\omega>0\), then with \(\tau\). They also recover all \(W\)-coefficients through order \(j\), since \(B=i(Z-kdA)\).

Suppose two physical totals have parallel currents at (1). Their wedge vanishes there. At each odd half-power of \(r^{-1}\) its coefficient contains only the harmonics \(\pm1\) of \(\kappa r\); at each integer power it contains only \(0,\pm2\). The three equally spaced phases in (1) recover each such trigonometric polynomial separately by the three-point discrete Fourier transform. More explicitly take the limit successively after multiplying by the next half-power, on each of the three residue classes of \(n\). Induction gives zero for every coefficient as a full trigonometric polynomial. At order \(r^{-1/2}\), \(d\wedge(Z_{2,0}-Z_{1,0})=0\). By (2) and \(d\wedge\omega\ne0\), both leading far fields agree at \(\omega\).

Suppose the coefficients of \(Z_1,Z_2\) agree below index \(j\ge1\), and put \(D_j=Z_{2,j}-Z_{1,j}\). Their \(W\)-coefficients also agree below \(j\). The first harmonic at \(r^{-j-1/2}\) therefore gives \(d\wedge D_j=0\). The second harmonic at \(r^{-j-1}\) gives \(Z_0\wedge D_j=0\): it comes exclusively from the product of the two positive-frequency terms in (2), with interior pairs of matching lower indices canceling by antisymmetry. Since \(Z_0=k(d+\omega)F(\omega)\), the two wedge conditions force \(D_j=0\). This completes the induction.

The radial Helmholtz equation gives
\[
 2ik(j+1)a_{j+1}=[\partial_\vartheta^2+(j+\tfrac12)^2]a_j.
\]
Consequently \(a_j\) and \(a'_j\) determine, successively, all even and odd angular derivatives of \(F\) at the chosen ray. Real analyticity gives equality on the entire circle. This is an exact-data conclusion, with no finite-sampling or noise bound. On the incident axis a reflection-symmetric true obstacle already gives purely axial current wherever it is nonzero, so the oblique-ray restriction matters.

**Which shapes does this identify?** The ray argument recovers precisely the full-column geometric candidate list. The archive proves that a true disk is unique against arbitrary bounded \(C^2\) soft rivals with connected exterior at every \(k>0\): its punctured-plane pressure has no joint zero arcs except its native circle. In that proof holomorphic angular traces exclude any nonconstant-radius arc and the high circular modes cannot vanish on two radii. Thus the disk is a physical all-frequency example for the ray criterion at every qualifying ray. The separate elliptic-coordinate theorem gives the same implication for a true ellipse. These shape conclusions depend on those full-column results. [Disk proof](../../Schiffer_Ansh/scratchpad/soft-disk-angular-fibers.md) · [Ellipse proof](../../Schiffer_Ansh/scratchpad/soft-ellipse-all-k.md)

There is also a nonsymmetric example at **any prescribed** \(k\): dilate the explicitly certified cubic oval at reference frequency 16 by the length factor \(16/k\). The change of variables \(x=(16/k)y\) sends its entire scattering problem back to the certified problem, and commutes with comparison against every admissible rival. The reference oval itself is certified on an open band around 16. This scaling gives a family indexed by the prescribed frequency. [Asymmetric reference and its verified range](../../Schiffer_Ansh/scratchpad/cubic-every-direction-all-rivals.md)
