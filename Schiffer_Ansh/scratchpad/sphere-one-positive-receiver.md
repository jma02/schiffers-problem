# A single nonnegative receiver determines a sphere's radius and soft or hard label

For a sphere in three dimensions with known center, send one plane wave \(e^{ik d\cdot x}\) at any fixed \(k>0\). Measure the single complex scalar
\[
 L=\frac{k}{4\pi i}\int_{S^2}(1-d\cdot\omega)\,F(\omega,d)\,d\omega ,
\]
with the sphere center as phase origin and \(F\) the coefficient of \(e^{ikr}/r\). The weight \(1-d\cdot\omega\) is real and nonnegative. This one reading determines both the unbounded radius \(a>0\) and its uniform boundary condition, sound-soft or sound-hard. If the type is supplied, the magnitude \(|L|\) alone suffices. An all-radius analytic inverse follows from the exact partial waves below.

## Two radial degrees in one physical scalar

Let \(z=ka\). The usual spherical Bessel and outgoing Hankel functions are denoted by \(j_n,h_n=j_n+i y_n\), with positive outgoing time convention. Orthogonality of the zonal harmonics aligned with \(d\) makes \(L=T_0-T_1\). For the soft sphere \(T_n=j_n(z)/h_n(z)\); for the hard sphere \(T_n=j_n'(z)/h_n'(z)\). This follows equivalently by inserting \(F=(i/k)\sum_{n\ge0}(2n+1)T_n P_n(d\cdot\omega)\) and integrating \(P_0-P_1\) against it. The [spherical Hankel definitions](https://dlmf.nist.gov/10.47) and [explicit half-integer formulas](https://dlmf.nist.gov/10.49) give
\[
 h_0=-i e^{iz}/z,\qquad h_1=-(1+i/z)e^{iz}/z,\qquad
 h_0'=(1+i/z)e^{iz}/z,\qquad
 h_1'=[2/z+i(2/z^2-1)]e^{iz}/z.
\]
Using \(T=\frac12(1+\bar h/h)\) for the corresponding outgoing quantity,
\[
 L_D(z)=-\frac{e^{-2iz}}{1+i/z},\qquad
 L_N(z)=\frac{-i e^{-2iz}}{(1+i/z)[2/z+i(2/z^2-1)]}.
\]
In particular
\[
 |L_D(z)|=\frac{z}{\sqrt{1+z^2}},\qquad
 |L_N(z)|=\frac{z^3}{\sqrt{(1+z^2)(z^4+4)}}.
\]
The squared reciprocal hard magnitude is \(1+z^{-2}+4z^{-4}+4z^{-6}\). Thus both magnitudes increase strictly from 0 to 1. Each individual spherical partial-wave coefficient would wrap around its eigenphase circle infinitely often.

## A closed phase test resolves the two possible labels

Put \(s=|L|\in(0,1)\). The possible soft scaled radius is \(x=s/\sqrt{1-s^2}\). Equating the two magnitude formulas gives exactly one possible hard radius \(y>0\) via
\[
 x=\frac{y^3}{y^2+2}.
\]
Its right side is strictly increasing from zero to infinity. Substitution into the complex formulas yields
\[
 \frac{L_N(y)}{L_D(x)}=
 e^{-2i(y-x)}
 \frac{-y^2-2+iy^3}{3y^2-2+i(4y-y^3)}
 =\exp\!\left\{2i\left[\arctan y-\frac{2y}{y^2+2}\right]\right\}.
\]
The rational factor equals \((1+iy)/(1-iy)\) by multiplication. The bracket starts at zero, tends to \(\pi/2\), and its derivative is \(y^2(3y^2+2)/[(1+y^2)(y^2+2)^2]>0\). Thus the two candidates cannot give the same complex reading. Their distance at equal magnitude is exactly
\[
 2s\sin\!\left(\arctan y-\frac{2y}{y^2+2}\right)>0 .
\]
For instance the hard sphere \(ka=1\) and the soft sphere \(ka=1/3\) give the same magnitude \(1/\sqrt{10}\) and phases differing by \(\pi/2-4/3\), about \(0.23746\) radians. This is an exact phaseless ambiguity and an exact complex separation on strictly nested spheres.

**What worked.** Subtraction of the monopole and dipole terms is implemented by a nonnegative weight on the actual receiver directions. The common radial oscillation has modulus one, and the rational remainder gives a one-to-one radius dependence for each type. The leftover phase resolves the unknown label.

**What failed.** The magnitude ranges \((0,1)\) of the soft and hard families agree. The center must be known to apply this weight in the correct phase frame. When the center differs from the laboratory origin, the far-field data must first receive its known direction-dependent translation correction.
