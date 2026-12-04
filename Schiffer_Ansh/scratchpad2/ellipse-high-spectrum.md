# The Dirichlet count of a full 2:1 ellipse up to its twelfth resonance

Write \(E=\{x^2+4y^2<1\}\), with semiaxes 1 and 1/2, area \(\pi/2\), and a contained disk of radius 1/2. The eleventh frequency exceeds \(10.572\), the ninth lies in \((9.9771,9.9772)\), and the simple tenth has the sharper enclosure
\[
                   10.407811916<\sqrt{\lambda_{10}(E)}<10.407811918.
\]
Consequently there are exactly eight eigenvalues strictly below \(k^2\) for \(9.17019\le k\le9.9771\). There are at most ten eigenvalues at or below \(k^2\) throughout \([10.40,10.42]\), and exactly ten above the tenth frequency in this interval. This counts the actual ellipse modes with multiplicity. It does not require a small-area or small-core hypothesis.

## Experiment 1. Use symmetry-dependent spectral ceilings

On the fixed unit disk \((X,Y)=(x,2y)\), the operator is \(L=-\partial_X^2-4\partial_Y^2\). For a polynomial trial \(v=(1-X^2-Y^2)P\) of prescribed reflection parity, let \(t=\langle v,Lv\rangle/\|v\|^2\) and \(b=\|(L-t)v\|^2/\|v\|^2\). The spectral theorem in this parity sector puts at least one spectral value in \([t-\sqrt b,t+\sqrt b]\). The code evaluates both numbers as exact rational numbers using even disk moments. For each asserted frequency bracket \((l,h)\), it checks \(l^2<t<h^2\) and \(b<\min\{(t-l^2)^2,(h^2-t)^2\}\) in rational arithmetic. The code only needs the standard Python library to verify the stored integer trial coefficients. [Exact verifier](ellipse-high-spectrum.py) · [Integer polynomial trials](ellipse-high-trials.json)

Zero extension from the ellipse to the circumscribed rectangle preserves each of its four parity sectors. The rectangle modes have frequencies \(\pi\sqrt{p^2/4+q^2}\). Even parity in \(x\) or \(y\) selects odd \(p\) or \(q\), respectively. A separate cutoff in each sector bounds the number of ellipse spectral values there with multiplicity. The following disjoint quasimode brackets attain each bound, so each encloses one simple sector eigenvalue and no others occur below that cutoff. The eigenfrequency intervals in different sectors below 11.2 also have disjoint closures.

| Parity in \((x,y)\) | Cutoff | Number of rectangle modes below cutoff | Certified ellipse frequency intervals below cutoff |
|---|---:|---:|---|
| even, even | 12.25 | 6 | (3.77,3.79), (6.33,6.34), (9.131,9.135), (9.9771,9.9772), (12.027,12.033), (12.225,12.226) |
| even, odd | 11.8 | 3 | (6.85,6.86), (9.17016,9.17019), (11.682,11.686) |
| odd, even | 11.2 | 4 | (5.01,5.02), (7.714,7.715), (10.572,10.574), (11.078,11.079) |
| odd, odd | 11.2 | 2 | (7.98,7.99), (10.4077,10.4079) |

To tighten the tenth bracket, in the odd–odd subspace the interval of **eigenvalue** values \((65,125)\) contains only the target \(\lambda\). The above sector count excludes any third eigenvalue below \(11.2^2>125\), and the first is below 65. Integrate the nonnegative functions \((s-\lambda)(s-125)\) and \((s-65)(s-\lambda)\) over the spectral measure of the normalized trial. Their nonnegativity on the sector spectrum gives
\[
                 t-b/(125-t)\le\lambda\le t+b/(t-65).
\]
Rational verification gives the narrower enclosure at the top. The resulting first twelve full ellipse modes below 11.2, in increasing order, belong to sectors EE, OE, EE, EO, OE, OO, EE, EO, EE, OO, OE, OE.

**What worked.** Each reflection sector has a frequency gap between successive outer rectangle levels in which its own true mode count catches up. Those gaps occur at different cutoffs. A single common enclosing-rectangle count misses several levels of the accuracy needed for the high sign-count tests. **What failed.** Degree-eight Rayleigh values gave safe upper bounds but misplaced the eleventh mode by 0.35 in frequency. They gave no lower bound or guarantee of ordered enumeration. The exact residual plus disjoint interval argument supplies both.

## Experiment 2. An alternative upper count using tests outside the ellipse

Let \(R\) denote the containing rectangle, work in one parity sector, and fix \(\mu\) outside the rectangle spectrum. Test functions \(f_i\) supported in \(R\setminus\bar E\) produce trial fields \(g_i=(-\Delta_R-\mu)^{-1}f_i\). For the shifted energy form \(Q_\mu\), every zero extension from \(H^1_0(E)\) is \(Q_\mu\)-orthogonal to all \(g_i\) because \(Q_\mu(g_i,v)=\langle f_i,v\rangle=0\). Thus a strictly negative \(r\)-dimensional subspace of the matrix \(G_{ij}=\langle f_i,(-\Delta_R-\mu)^{-1}f_j\rangle\) implies \(N_E(\mu)\le N_R(\mu)-r\), including modes equal to \(\mu\) in the counts. This follows by adding its negative trial vectors to the zero-extended low ellipse eigenspace, preserving nonpositive shifted energy and increasing dimension by \(r\).

Choose disjoint normalized characteristic functions of grid squares outside the disk in the rescaled quadrant, with the rectangle basis normalized in that quadrant. Their coefficients are products of exact elementary sine integrals. After computing modes with \(p,q\le P\), the omitted portion of \(G\) is positive and bounded above as a form by \((I-C C^*)/[\pi^2(P+1)^2/4-\mu]\), where \(C\) is the retained Fourier coefficient matrix. On a 12-by-12 quadrant grid at \(k=9.5\), an exploratory computation removes one spurious rectangle mode, apparently recovering the sharper total count eight. A 28-by-28 grid at \(k=10.1\) removes four and recovers nine in the same floating-point experiment. At \(k=10.55\) the latter grid only recovers the bound eleven, with ten true levels below according to the independent rational proof. [Exploration code](ellipse-exterior-moments.py)

**What worked.** Compactly supported exterior tests turn the missing rectangle corner areas into explicit gains in spectral counting and make no use of a polynomial eigenmode approximation. **Where it stops.** This matrix calculation used floating-point arithmetic and did not certify its observed negative eigenvalues. Finer tests are needed near the eleventh resonance. All final counts above rest instead on the rational proof in Experiment 1.
