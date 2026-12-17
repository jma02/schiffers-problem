# Rotating the fields through a common layer

In the planar sound-soft problem scale lengths so $k=1$. Let $a,b$ be the [annulus crossing of angular orders 1 and 20](two-prescribed-annulus.md), and put
$$
             p=b^2/a=34.470972330965\ldots .
$$
Consider the two configurations
$$
                        K_n\cup A_n,\qquad W_n\cup A_n
$$
with bounded $C^2$ solids, connected exteriors, and central inclusions
$$
 \overline B_{a-\eta_n}\subset K_n\subset\overline B_{a+\eta_n},
 \qquad \overline B_{b-\eta_n}\subset W_n\subset\overline B_{b+\eta_n},
                    \qquad \eta_n\downarrow0 .
$$
Use closed solids here. The common material lies in $||x|-p|\le\epsilon_n$, with $\epsilon_n\downarrow0$, and is invariant under rotation by $2\pi/m$ about the origin. **Neither central solid has to have any symmetry.** There is no relation between the two small parameters, no lower bound on any opening and no upper bound on the number of components.

**Theorem.** For all sufficiently large indices, every single incident plane wave distinguishes the two solids by its complete complex far field if
$$
                   m\in\{12,14,16\}\quad\text{or}\quad m\ge18 .     \tag{1}
$$
For the following additional orders, two prescribed waves suffice under the indicated condition on their angle $\delta$. The directions can vary with the index. Put $x=|\cos(m\delta/2)|$.

| Rotation order $m$ | Sufficient range of $x$ |
|---|---|
| 6 | $[0,0.04]$ |
| 7 | $[0,0.01]$ |
| 8 | $[0,0.06]$ |
| 9 | $[0,0.55]$ |
| 10 | $[0,0.06]$ |
| 11 | $[0,0.18]$ |
| 13 | $[0,0.75]$ |
| 15 | $[0,0.70]$ |
| 17 | $[0,0.01]\cup[0.25,0.95]$ |

In particular opposite directions suffice for **every odd order $m\ge7$**, and also for the even orders in (1). At $m=10$ antipodal incidence gives $x=1$, outside the certified interval. No necessity is claimed for these ranges.

## 1. A positive exterior combination

For an angle $\beta$ let $g_\beta(\theta)$ denote the radial derivative at $r=p$ of the total field of the sound-soft disk of radius $p$ with incident direction $\beta$. Write
$$
       \mathcal A_m f(\theta)
                   =\frac1m\sum_{h=0}^{m-1} f(\theta+2\pi h/m).
$$
For one incident direction use $\mathcal A_m g_\beta$. For two use
$\mathcal A_m(g_{\beta_1}+g_{\beta_2})/2$. Suppose that after multiplication by a fixed complex scalar the real part of this function is **strictly positive everywhere**. We show why this gives the exclusion. In taking limits we can first pass to fixed $m$ and limiting directions, or to $m\to\infty$, where $\mathcal A_m$ is replaced in the limit by the full angular mean. It suffices to have positivity in this limit.

Assume otherwise that the full patterns match along a sequence. For each measured direction let $U_{i,n}$ be the total field of the smaller configuration, $\Omega_n=\operatorname{int} W_n\setminus K_n$, and $h_{i,n}=\|U_{i,n}\|_{L^2(\Omega_n)}>0$. Both central walls are zero walls of these fields by Rellich's lemma and the boundary condition. Use the following conclusions of [Sections 1–2 of the thin layer proof](a-thin-layer-with-one-opening.md).

* On compact subsets of $r>p$ the fields converge smoothly to the total fields of the disk of radius $p$.
* On compact subsets of $a<r<p$, $U_{i,n}/h_{i,n}$ converge smoothly after extraction to nonzero combinations with complex coefficients of
$$
        Z_1(r)\cos\theta,\quad Z_1(r)\sin\theta,\quad
        Z_{20}(r)\cos(20\theta),\quad Z_{20}(r)\sin(20\theta).
$$
Here $Z_l$ is a nonzero real radial factor vanishing at $a,b$. Both $Z_1(p)$ and $Z_{20}(p)$ are nonzero by the interval check in Section 2. The thin layer result uses no opening for these two conclusions. For varying directions, rotate each one to a fixed direction in applying it, then rotate back along converging angles.

Let $h_n=\max_i h_{i,n}$. After extraction the ratios $h_{i,n}/h_n$ converge, one of them to one. Apply $\mathcal A_m$ to the actual fields as in the proposed positive combination and take the real projection. This is permitted throughout a fixed narrow annulus about $p$, because rotations preserve all material there. It requires no illumination from an additional direction. At the outside the limit vanishes at $p$ with strictly positive radial derivative. On the inside, after division by $h_n$, its limiting value at $p$ has mean zero.

We can arrange that the latter value is nonzero as a function. If it vanishes identically, add a sufficiently small fixed real multiple of the real or imaginary part of the **unaveraged** field attaining $h_n$, choosing a part nonzero at $p$ in the normalized inner limit. The outer derivative remains strictly positive and the inner mean remains zero. The argument works also for $m\to\infty$ because averaging does not increase the uniform error on a circle, and all positive orders of a fixed trigonometric polynomial eventually average to zero.

Call the resulting real fields $w_n$. For all sufficiently small fixed $l>0$, and then all sufficiently large $n$, we have
$$
 \begin{array}{ll}
 w_n>0 & (r=p+l),\\
 w_n/h_n\le-\gamma & (r=p-l,\ \theta\in I),\\
 |w_n|/h_n+|\partial_r w_n|/h_n\le C & (r=p-l).
 \end{array}                                                       \tag{2}
$$
Here $I$ is a fixed angular interval of positive length on which the limiting inner trace is strictly negative. The constants are independent of small $l$ by smoothness of the limiting radial formulas up to $p$.

Let $v_n=(-w_n/h_n)_+$ in the annulus $p-l<r<p+l$, extended by zero in the common material. Testing its equation on the negative part gives
$$
      \int (|\nabla v_n|^2-v_n^2)
          =\int_{r=p-l} v_n\partial_r(w_n/h_n)\,dS=O(1).
$$
The integral on the left is over the annulus. The outer trace vanishes and all material has zero trace. Radial integration from $p+l$ gives $\|v_n\|_2^2\le C_1l^2\|\partial_r v_n\|_2^2$, while (2) gives $\|\partial_r v_n\|_2^2\ge (p-l)\gamma^2 |I|/(2l)$. Taking $l$ small gives a contradiction. This uses an outer sign on the *entire* circle. A sign on one arc would leave flux from both angular sides.

## 2. Verifying positivity

Normalize the disk pressure by its nonzero mean. The [disk formula in the thin layer proof](a-thin-layer-with-one-opening.md) gives its coefficients at orders $\pm l$ for incidence zero as
$$
          g_l=i^l\frac{H^{(1)}_0(p)}{H^{(1)}_l(p)},\qquad l\ge0.
$$
The rotation average keeps exactly the multiples of $m$. For two directions choose the angle origin at their bisector. After shifting the angular variable by half a period if the cosine in the definition of $x$ is negative, the average to be tested becomes
$$
            1+2\sum_{j\ge1}g_{jm}T_j(x)\cos(j\phi),                 \tag{3}
$$
where $T_j(\cos t)=\cos(jt)$ and $\phi$ is $m$ times the shifted angular variable. For a single wave take $x=1$. At $m\to\infty$ the limit is the constant one.

Here are details of the [interval certificate](check_rotation_averages.py). It imports the [crossing enclosure](check_center_value.py) and checks the nonzero radial determinants
$$
   |\Im(\overline{H_l^{(1)}(a)}H_l^{(1)}(p))|>10^{-3},\qquad l=1,20 .
$$
It evaluates orders through 80 at a point $q$ within $10^{-18}$ of $p$. In $34<r<35$ the first-order Bessel system for $(H_l^{(1)},(H_l^{(1)})')$ has maximum row sum at most seven for those orders. At $q$ the derivative modulus is at most four times the value modulus, as checked. Thus the error of using $q$ instead of $p$ is at most $4(e^{7\cdot 10^{-18}}-1)$ times the value modulus. We include a relative allowance of $10^{-15}$ in each component. The modulus of the quotient of successive Hankel values at orders 80 and 79 exceeds four, and $160/p-1/4>4$. The three-term recurrence then keeps each subsequent quotient above four in modulus. The two-sided tail beyond order 80 is less than $10^{-18}$.

* For $m\ge40$ the sum of all nonconstant moduli in (3) is below $0.42$.
* For $18\le m<40$ and $x=1$, project perpendicular to $g_m$ in the complex plane so that the constant projects positively. The first nonconstant term disappears. The calculation verifies that $|\Im g_m|/|g_m|$ exceeds the sum of all the remaining nonconstant coefficient moduli.
* For the table and the three smaller orders in (1), the script subdivides the specified $x$ intervals, including singleton intervals. A floating-point step suggests a real projection $A\Re+B\Im$ with integer $A,B$. The proof of positivity uses only interval bounds. On each subinterval with midpoint $x_0$ and half-length $h$, put $d_j=2(A\Re g_{jm}+B\Im g_{jm})$ for $jm\le80$. Evaluate the truncated projected sum with $x=x_0$ at the 129 angles $i\pi/128$ for $0\le i\le128$. All lower bounds exceed
$$
     (|A|+|B|)10^{-18}
          +\left(h+\frac{\pi^2}{8\cdot128^2}\right)
                            \sum_{jm\le80}j^2|d_j| .
$$
Indeed $|T'_j|\le j^2$ by the sine quotient formula, and the sum on the right also bounds the second angular derivative. Linear interpolation and evenness cover every angle.

This completes the proof. $\square$

**What worked.** Rotation acts on the solutions only in the narrow annulus. It produces a strictly positive exterior combination even for layers with extremely poor transmission. Adding a small amount of an original field prevents cancellation of the inner limit. No lower bound on its absolute size is needed.

**Limits.** A real projection of the average need not have one sign for small rotation orders. Failure of this particular test gives no matching pair. The central inclusions and layer assumptions are essential to the convergence statements used here.
