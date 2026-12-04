# Quantitative ninth-eigenfrequency bounds for a disk with missing material

Let \(B\) be the planar unit disk, \(t=j_{1,2}\), and \(\Omega\subset B\) any open set. In each row below, either of the two geometric conditions suffices to give \(\sqrt{\lambda_9(\Omega)}>t+g\). Areas are in squared unit-disk radii, so the entire disk has area \(\pi\).

| Frequency gain \(g\) | A disk of this radius is missing from \(\Omega\) | Total missing area \(\lvert B\setminus\Omega\rvert\) |
|---:|---:|---:|
| \(10^{-8}\) | 0.035 | at least 0.030 |
| \(10^{-7}\) | 0.050 | at least 0.056 |
| \(5\times10^{-6}\) | 0.100 | at least 0.179 |

The missing disk may be placed anywhere inside \(B\). The area condition allows arbitrarily many pieces of any shape. Consequently a chamber in \(B\) supplying nine independent one-wave eigenvalue trials can reach \(t+10^{-8}\) only if it fills over \(99.04\%\) of \(B\) and every omitted ball has radius below \(0.035\). The statement rescales by multiplying frequencies by the enclosing radius, dividing lengths by that radius and dividing areas by its square. The boundary-sign and burial hypotheses that produce nine trials are given in the [one-wave endpoint argument](disk-dipole-endpoint.md).

There is also a location restriction even for arbitrarily thin connected sets. For the gains in the three rows, every compact connected subset of \(B\setminus\Omega\) of diameter at least \(0.000006\) must lie within distance \(0.017,0.030,0.080\), respectively, of one common set consisting of a diameter, the circle \(r=j_{1,1}/t\), and the outer circle. Only the diameter orientation can vary from chamber to chamber. This conclusion assumes nine trial directions at the indicated frequency.

## Project a trial onto the disk dipoles

The disk has eight strict lower modes at \(\mu=t^2\), followed by the two disk dipoles \(J_1(tr)\cos\theta,J_1(tr)\sin\theta\). The next frequency exceeds 7.58, by the certified disk spectrum. Let \(G=7.58^2-\mu\). If \(\lambda_9(\Omega)\le(t+g)^2=\mu+\delta\), take a unit vector \(v\) in the zero-extended nine-dimensional trial space orthogonal to those eight strict lower disk modes. Its orthogonal disk expansion is \(v=z+e\), with \(z\) a dipole and \(e\) in modes above the dipoles. Then
\[
\|e\|_2^2\le\delta/G,\qquad \|z\|_2^2\ge1-\delta/G.
\]
On \(K=B\setminus\Omega\) one has \(v=0\) almost everywhere. Thus the normalized dipole \(\phi=z/\|z\|_2\) obeys the necessary bound
\[
 \int_K|\phi|^2\le\frac{\delta}{G-\delta}.
\]
All possible real normalized dipoles differ by a rotation; the dipole has squared norm \(N=\pi J_0(t)^2/2\) before normalization.

## Experiment 1. Arbitrarily located missing ball

Rotate its center to \(c=(\rho,0)\), \(0\le\rho\le1-q\), where \(q\) is the ball radius. The cosine and sine dipoles are orthogonal on \(B_q(c)\) by reflection about the horizontal axis. It suffices to bound their separate masses from below. In polar coordinates \(c+s(\cos\psi,\sin\psi)\), the angular Fourier coefficients of the translated complex dipole are \(J_{1-n}(t\rho)J_n(ts)\), \(n\in\mathbb Z\), by the Bessel addition theorem. This formula also follows by multiplying the two plane-wave Fourier series and integrating over incidence angle. [NIST DLMF §10.23(ii)](https://dlmf.nist.gov/10.23#ii)

Write \(b_n=J_n(t\rho)\) and
\[
 I_n=\int_0^q J_n(ts)^2s\,ds
 =\tfrac12q^2\big[J_n(tq)^2-J_{n-1}(tq)J_{n+1}(tq)\big].
\]
Retaining only the constant, first, and second angular terms in Parseval gives lower bounds for the two unnormalized masses:
\[
 M_{\cos}\ge\pi\{2I_0 b_1^2+I_1(b_0-b_2)^2+I_2(b_1-b_3)^2\},\qquad
 M_{\sin}\ge\pi\{I_1(b_0+b_2)^2+I_2(b_1+b_3)^2\}.
\]
The second angular term remains positive near the order-one radial zero where the first sine term vanishes. The checker encloses \(b_0,\ldots,b_3\) on 1000 center-radius boxes using midpoint Arb values and the integer-order bound \(|J_n'|\le1\). For the three rows it yields normalized mass lower bounds \(3.2427\times10^{-8},3.4081\times10^{-7},2.0316\times10^{-5}\), respectively. The required upper bounds \(\delta/(G-\delta)\) are below \(1.704\times10^{-8},1.704\times10^{-7},8.517\times10^{-6}\).

## Experiment 2. Total missing area

For a level \(\sigma>0\), let \(A_\sigma=|\{x\in B:|\phi(x)|\le\sigma\}|\). This is independent of the dipole orientation. If \(A=|K|\) then
\[
 \int_K|\phi|^2\ge \sigma^2(A-A_\sigma).
\]
At radius \(r\), the angular measure of that sublevel set equals \(4\arcsin\big(\min\{1,\sigma\sqrt N/|J_1(tr)|\}\big)\), with the value \(2\pi\) at radial zeros. Integrate this against \(r\,dr\) using 4000 radial boxes, a lower bound on the Bessel amplitude on each box, and the exact radial weight of each box. At the respective levels \(0.0015,0.003,0.01\) the resulting upper bounds for \(A_\sigma+\delta/[\sigma^2(G-\delta)]\) are \(0.029411,0.055076,0.178680\). Each is strictly below the stated area threshold.

## Experiment 3. Localization of arbitrarily thin connected material

Use the same normalized dipole \(\phi\) for the entire chamber. Its extension is Lipschitz with constant at most \(t/(2\sqrt N)<10\). Indeed the first angular Fourier coefficient of the incident plane-wave representation of \(J_1(tr)\cos\theta\) is its average against the corresponding incidence cosine, up to unit complex phase. A directional derivative costs \(t\) times an average of the product of two incidence cosines, bounded by \(t/2\) using Cauchy–Schwarz. The sine dipole has the rotated representation.

The rescaled spectral error \(\eta=e/\|z\|_2\) satisfies
\[
 \int_B|\nabla\eta|^2\le E
 =\frac{\delta(1+\mu/G)}{1-\delta/G},
 \qquad \eta=-\phi\quad\text{quasi-everywhere on }B\setminus\Omega .
\]
Consequently the relative Dirichlet capacity of **all** omitted material in \(\{|\phi|\ge v\}\) is at most \(E/v^2\), using \(|\eta|/v\) in the capacity definition. This controls collectively even components of arbitrarily small diameter.

For a pointwise bound, put \(\ell=3\times10^{-6}\) and fix a point \(x\) of a compact connected omitted set of diameter at least \(2\ell\). Its distance function \(y\mapsto|x-y|\) takes every value in \([0,\ell]\). There exists a probability measure \(\sigma\) on the portion within distance \(\ell\) whose pushforward by this distance function is uniform on \([0,\ell]\): choose material points at successively finer equally spaced radii and take a weakly convergent subsequence of their empirical measures. The reverse triangle inequality and the explicit unit-disk Green kernel give
\[
 \iint G_B(z,w)\,d\sigma(z)d\sigma(w)
 \le\frac1{2\pi}\iint\log\frac{2}{|z-w|}\,d\sigma(z)d\sigma(w)
 \le\frac{\log(2/\ell)+3/2}{2\pi}=H .
\]
The constant \(3/2\) is \(\int_0^1\int_0^1-\log|s-u|\,ds\,du\). Finite Green energy gives the Dirichlet dual bound \(\left|\int\eta\,d\sigma\right|^2\le H\int|\nabla\eta|^2\), by pairing with the Green potential and Cauchy–Schwarz. In particular \(\sigma\) charges no sets of zero capacity. Since \(\eta=-\phi\) on its support quasi-everywhere and \(\phi\) is Lipschitz,
\[
 |\phi(x)|\le10\ell+\sqrt{EH}.
\]
For the three gains this upper bound is below \(0.00156,0.00485,0.03411\), respectively.

Rotate the common dipole to the sine direction and let \(a=j_{1,1}/t\). A point at least \(d\) from its diameter and the two circles satisfies \(|y|\ge d\), with \(r\in[d,a-d]\cup[a+d,1-d]\). There its absolute dipole value is at least \(d|J_1(tr)|/(r\sqrt N)\). Cover both radial intervals by 2000 boxes each and use \(|J_1'|\le1\) at their midpoints. For \(d=0.017,0.030,0.080\) the respective lower bounds exceed \(0.001631,0.005193,0.038443\), all strictly above the permitted upper values. This proves the common localization for all these omitted continua.

**Reproduction.** Run the following with Python-FLINT 0.9.0. It includes all eigenvalue counts, translations, threshold comparisons, areas and continuum tubes. [Validated checker](dipole_hole_gap_check.py)

~~~sh
python -B scratchpad2/dipole_hole_gap_check.py
~~~

**What worked.** A fixed-energy projection controls both dipole mass and capacity lost to missing material. The translated second Fourier coefficient, the distribution of dipole amplitudes and a Green energy bound give separate criteria for round inclusions, for total area and for arbitrarily thin continua.

**What remains.** Long thin obstacles can follow dipole nodal curves and have arbitrarily small inradius and area. The estimates force such components into the stated common narrow band and leave their possible transmission across the dipole interfaces unresolved.
