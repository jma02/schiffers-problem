# Sound-soft wall-current test on a sphere

For a unit incident wavenumber and a radius \(a\) sound-soft sphere in three dimensions, let \(q=\partial_\nu U\), \(J=\Im(\bar q\nabla_\Gamma q)\), and \(d\) be the incident direction. We tested the wall representation of the measured momentum tensor \(T=\int_\Gamma\operatorname{sym}(\nu\otimes J)=k^3\int_{S^2}(\theta\theta^t-dd^t)|F|^2\) and the force identity from the same incident column. The partial waves of \(q\) and \(F\) are formed separately and integrated by Gauss–Legendre quadrature. Sphere symmetry gives \(T_{xx}=T_{yy}=-T_{zz}/2\) with \(d\) along the \(z\) axis. [Tensor proof](plane-wave-wall-momentum-tensors.md) · [Earlier soft tensor](even-angular-flux-of-a-shell.md) · [Reproducible calculation](soft-conormal-current-sphere.py)

| \(ka\) | \(T_{zz}\) | \(T_{xx}\) | \(\int_\Gamma |J|/(2|T_{zz}|)\) |
|---:|---:|---:|---:|
| 0.25 | −0.51307532 | 0.25653766 | 29.6017 |
| 1 | −6.4867314 | 3.2433657 | 3.34904 |
| 2 | −18.1718967 | 9.08594834 | 2.10368 |
| \(\pi\) | −36.1881029 | 18.0940514 | 1.75834 |
| 6.3 | −113.820177 | 56.9100885 | 1.47604 |

**What worked.** The independently formed far-field and boundary expressions agree at all five sizes, including the sphere's first interior Dirichlet resonance. The inequality \(2|T_{zz}|\le\int |J|\) follows directly from \(J\perp\nu\) and \(|(\nu\cdot d)(J\cdot d)|\le|J|/2\). Here the inequality is strict in each numerical trial.

**What remains.** The ratio depends strongly on electrical size. The sphere experiment does not supply a geometry-independent improvement on the factor two.
