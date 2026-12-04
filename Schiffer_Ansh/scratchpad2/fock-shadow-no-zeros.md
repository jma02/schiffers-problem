# A lower bound for the Fock function on the whole shadow half-line

Use the Domínguez–Graham–Smyshlyaev normalization of the Fock function \(\Psi\). Write \(-a_j\) for the negative zeros of \(\operatorname{Ai}\), in order of increasing modulus, and \(b_j=1/|\operatorname{Ai}'(-a_j)|\). For every real \(s>0\),
\[
 |\Psi(-s)|\ >\ \frac{4\pi}{\sqrt3}\,(0.029)b_1
                 \exp[-(\sqrt3/2)a_1s] .
\]
In particular the transition profile stays nonzero on all compact shadow intervals. The exponential agrees with the first creeping-ray decay rate, and the lower bound holds at every intermediate parameter. [Fock integral and shadow asymptotic, (5.3) and (5.5)](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16)

Put \(\beta=s e^{-i\pi/6}\). After changing integration variable to \(t=e^{2\pi i/3}z\), the integrand at \(\tau=-s\) is \(e^{\beta t}/\operatorname{Ai}(t)\), times a unit constant. Move the contour to the imaginary axis and close to its left. For fixed \(s\) the exponential factor costs at most \(e^{sR}\) on an arc of radius \(R\). Outside a fixed small angular neighborhood of the negative axis the reciprocal Airy function gives \(O(R^{1/4}e^{-c R^{3/2}})\) on this left semicircle. Near the negative axis \(\Re(\beta t)\le-c_sR\). On radii \(2R^{3/2}/3+\pi/4\in\pi(\mathbb Z+1/2)\) the two-term real-axis Airy expansion and its complex uniform version bound \(|1/\operatorname{Ai}(t)|\) by \(C R^{1/4}\) on the remaining arc. More explicitly, for \(t=-R e^{iu}\) the complex sine in that expansion grows like \(\exp[cR^{3/2}|u|]\) when \(|u|\ge R^{-3/2}\), and has real phase within \(O(R^{-3/2})\) of an extremum otherwise. The asymptotic remainder is \(O(R^{-3/2})\) times the corresponding exponential bound, in the same normalization. These estimates also allow the preliminary contour deformation inside the two open decay sectors. [Airy asymptotics](https://dlmf.nist.gov/9.7) · [Zero-parameter contour](fock-zero-parameter-residues.md)

Since \(\operatorname{Ai}'(-a_j)\) alternates in sign starting positive, the residue theorem gives
\[
 |\Psi(-s)|=2\pi e^{-a_1\Re\beta}
 \left|\sum_{j\ge1}(-1)^{j+1}b_j e^{-\beta(a_j-a_1)}\right|.
\]
The series converges absolutely for \(s>0\), using \(a_j\asymp j^{2/3}\). The sequence \(b_j\) decreases strictly to zero by the Airy ODE and derivative asymptotic, as shown in the [zero-parameter proof](fock-zero-parameter-residues.md).

Let \(H(t)=\sum_{a_j-a_1\le t}(-1)^{j+1} b_j\) for \(t\ge0\). Its values lie between \(m=b_1-b_2\) and \(M=b_1\). Integration by parts writes the sum in the modulus as \(\beta\int_0^\infty e^{-\beta t}H(t)\,dt\), including its atom at zero. With \(x=t\Re\beta\), the real part of the integral after multiplying by \(\Re\beta\) is bounded below by
\[
 \begin{aligned}
 \int_0^\infty e^{-x}\cos(x/\sqrt3) H(x/\Re\beta)\,dx
 &\ge m\int_{\cos(x/\sqrt3)>0}e^{-x}\cos(x/\sqrt3)\,dx
      -M\int_{\pi\sqrt3/2}^\infty e^{-x}\,dx \\
 &\ge 3m/4-M e^{-\pi\sqrt3/2}.
 \end{aligned}
\]
The full cosine integral equals \(3/4\). The first two certified Airy derivatives give \(m/M>0.12688221\) and \(3m/(4M)-e^{-\pi\sqrt3/2}>0.02933293\). Finally \(|\beta|/\Re\beta=2/\sqrt3\). [192-bit Arb verifier](fock-shadow-residue-check.py)

**What worked.** The alternating residues control the cumulative sum uniformly, including near zero where a bound by the sum of absolute residues would diverge. The sign of the real part persists after the complex Laplace tilt because its first negative cosine lobe starts far enough into the exponentially weighted tail.
