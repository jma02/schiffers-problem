# One-wave uniqueness above the tenth disk mode for a class with measured outer size and bounded host area

Let \(B\) be the filled unit disk. There is \(\delta>0\) such that every filled \(C^2\) Jordan obstacle \(W\) in the plane satisfying
\[
             d_H(W,B)<\delta,\qquad |W|\le 0.983\pi
\]
is identifiable from one prescribed plane wave and its complete complex far field at every \(7.274\le k\le7.275\), for every incident direction. Competitors are arbitrary admissible sound-soft obstacles, including disconnected material. The area condition is imposed on the **true host**. The Hausdorff radius is qualitative. For a disk of radius \(R\), replace \(k\) by \(kR\), the spatial radius by \(\delta R\), and \(\pi\) by \(\pi R^2\).

The smaller host-area bound \(|W|\le0.874\pi\) gives the same conclusion on **the entire interval \(0<k\le7.275\)** for a common \(\delta>0\). The two cutoffs have different frequency coverage.

## Experiment 1. Certify the isolated band and an analytic host above its tenth eigenvalue

If a scalar projection of the disk pressure has \(m\) strict sign changes on the incident half-circle, disk reflection supplies \(2m\) alternating signs on the full boundary. The [folded-wall stability theorem](hausdorff-one-wave-near-disk.md) puts every equal-data rival in the true host, propagates touching into identity, and transfers the cyclic order of strict pressure signs to nearby hosts. These conclusions are uniform on a compact frequency-and-direction family: take a converging subsequence if they fail. A strictly buried rival \(K\) would consequently require at least \(m+1\) sign domains in \(W^\circ\setminus K\), all at energy \(k^2\). Faber–Krahn gives the necessary bound
\[
             |W|-|K|\ \ge\ (m+1)\pi j_{0,1}^2/k^2 .
\]
It suffices that the right side be strictly greater than the proposed upper bound for \(|W|\). This argument uses the exact measured physical conormal, through the strong signs transferred in conformal boundary order. It allows \(K\) to have any number of components.

The [Arb checker](disk_higher_threshold_check.py) certifies \(m=8\) for every \(k\in[7.274,7.275]\), using a single closed frequency box and one common phase and sample list chosen by the [atlas routine](disk_frequency_atlas_check.py). It bounds each sample using its frequency derivative, the analytic second-derivative bound and the infinite Fourier tail. Since \(j_{0,1}>2.4048\),
\[
             9(2.4048/7.275)^2>0.98340.
\]
This proves the stated \(0.983\pi\) result. Even without the host-area bound, the same argument implies that every *distinct* rival has area \(<0.017\pi\) on this band for a sufficiently small Hausdorff radius. Indeed \(|W|\le\pi(1+\delta)^2\), and the positive margin above \(0.98340\) absorbs a sufficiently small \(\delta\).

For a concrete analytic sequence define the star-shaped host \(W_N\) by
\[
                 \rho_N(\theta)=0.99+0.01\cos N\theta,\qquad N\in\mathbb N .
\]
Then \(B_{0.98}\subset W_N\subset B\). Its area is
\(\frac12\int_0^{2\pi}\rho_N^2=\pi(0.99^2+0.01^2/2)=0.98015\pi\).
For any \(r e^{i\theta}\in B\) choose a maximum angle \(\varphi=2\pi l/N\) within \(\pi/N\) of \(\theta\). The point \(r e^{i\varphi}\) belongs to \(W_N\), with distance \(2r|\sin((\theta-\varphi)/2)|\le\pi/N\). Hence \(d_H(W_N,B)\le\pi/N\). For all sufficiently large \(N\), each of these analytic walls is identified against all rivals throughout the stated closed frequency band. A numerical lower cutoff on \(N\) is not provided.

The checker verifies that the unit disk has exactly ten Dirichlet eigenvalues strictly below both \((0.98\cdot7.274)^2\) and \(7.275^2\); neither endpoint is an eigenvalue. Scaling and the two disk inclusions therefore give
\[
             \lambda_{10}(W_N)<k^2<\lambda_{11}(W_N)
                 \qquad(7.274\le k\le7.275).
\]
Thus the scattering statement here reaches above the actual host's tenth eigenvalue.

**What worked.** Filled-set Hausdorff convergence transfers exterior access and boundary sign order. Keeping the physical host area gives a stronger exclusion than using the enclosing unit disk's area. The analytic family exhibits both the area deficit and a large inscribed disk. **What failed.** Upper inclusion alone only controls area by \(\pi(1+\delta)^2\) and leaves room for small rivals. The full-area disk neighborhood remains outside this area proof.

## Experiment 2. Test the gap between the earlier atlas and the new band

The first [frequency atlas](disk-frequency-atlas.md) certifies seven half-circle changes on \([6.35,7.02]\). The new checker continues this count to every point of \([7.02,7.274]\) with eight closed frequency boxes. At the most demanding right endpoint,
\[
               8(2.4048/7.274)^2>0.87438 .
\]
For \(|W|\le0.874\pi\), eight nodal domains through this whole gap and nine on the final band exclude every rival. Compactness gives one common shape neighborhood across these bands and the earlier low-frequency atlas, including the uniform small-frequency capacity bound that covers \(k\downarrow0\).

For the larger \(0.983\pi\) cutoff, already at \(k=7.02\), \(8(2.405/7.02)^2<0.94\) and the verified strict upper root bound \(j_{0,1}<2.405\) applies. Thus eight domains do not exhaust the allowed host area there. For that larger class the available results cover the original continuous band through \(j_{1,2}\) and a qualitative distance beyond it, as well as the separate closed interval \([7.274,7.275]\). A separate [continuation proof](dipole-explicit-unrestricted-gap.md) now supplies an explicit lower bound for that width, far smaller than the intervening frequency interval. Coverage of the intervening frequencies is not established for the \(0.983\pi\) class by these bounds. [Endpoint improvement](disk-dipole-endpoint.md)

**What worked.** The stricter \(0.874\pi\) condition connects all the certified frequency boxes. **What failed.** Using the eight-cell count at \(7.02\) cannot supply a continuous band at \(0.983\pi\).

## Experiment 3. Check every higher spectral threshold up to \(k=12\)

For the unrestricted Hausdorff class, the second dipole compactness proof uses a disk eigenfunction forced to survive by min–max saturation. Suppose a frequency \(t\) is a disk Dirichlet threshold, and the largest pressure half-circle reversal count at \(t\) is \(m\). The straightforward construction gives \(m+1\) nodal trials and one independent physical quadrature, hence \(m+2\) trials. It forces at least one disk threshold mode to survive if this trial number exceeds the strict lower disk count \(N_<(t)\).

| \(t\), approximately | angular order | maximum \(m\) over all projections | \(m+2\) trials | \(N_<(t)\) |
|---:|---:|---:|---:|---:|
| 7.58834243 | 4 | 8 | 10 | 10 |
| 8.41724414 | 2 | 8 | 10 | 12 |
| 8.65372791 | 0 | 9 | 11 | 14 |
| 8.77148382 | 5 | 9 | 11 | 15 |
| 9.76102313 | 3 | 10 | 12 | 17 |
| 9.93610952 | 6 | 10 | 12 | 19 |
| 10.17346814 | 1 | 10 | 12 | 21 |
| 11.06470949 | 4 | 11 | 13 | 23 |
| 11.08637002 | 7 | 11 | 13 | 25 |
| 11.61984117 | 2 | 11 | 13 | 27 |
| 11.79153444 | 0 | 11 | 13 | 29 |

The [checker](disk_higher_threshold_check.py) brackets all eleven roots by rational endpoints less than \(10^{-17}\) apart. It accounts for every threshold on \([7.02,12]\) by checking the total endpoint count change and the multiplicity of each detected root. At each bracket, it proves that the complex disk pressure is nonzero, that its phase is strictly monotone on the open half-circle, and bounds the total drop between two consecutive integer multiples of \(\pi\). These are the phase-determinant and branch-safe angle checks of the [original obstruction](disk-frequency-atlas.md), now run on the entire root enclosure. To vary \(k\), enclose each finite coefficient by its midpoint value plus its modulus-derivative bound \(\sup|\partial_k c_n|\) times the frequency half-width. This is the derivative bound on the complex coefficient, as in the [all-projection check](disk-dipole-endpoint-audit.md). The right-endpoint tail uniformly bounds the infinite remainder. If the verified drop is between \(l\pi\) and \((l+1)\pi\), the exact maximum is \(l+1\). A tangent endpoint contributes one zero of order two on the full circle and does not increase the ray maximum.

At each listed threshold the checker also verifies \((m+1)(2.405)^2<t^2\). Thus the ordinary nodal Faber–Krahn bound using the full unit area does not remedy the shortage. These are negative results about the indicated comparison at those eleven exact frequencies. The table does not test every real frequency between them and imposes no upper bound on what other joint-quadrature tests could detect.

**What worked.** Certifying the pressure winding and radial spectrum distinguishes a genuine lack of trials from a missed narrow phase interval. **What failed.** Already at the next threshold the favorable count equals the strict lower count. There is no dimension left after imposing orthogonality to those modes, so the earlier threshold proof cannot simply be repeated.
