# How many simultaneous singular points can the exterior have?

The [winding test](winding-of-the-four-field-determinant.md) forces a loss of rank in certain regions where two planar obstacles disagree. We test whether such points can be excluded or uniformly bounded by the behavior of the incident waves at infinity. Even for one fixed obstacle the count can be arbitrarily large. The growth rate and its location follow from two measured patterns.

Use a fixed nonempty bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior. Scale to wavenumber one. Choose orthonormal coordinates and prescribe
$$
     d_\pm=(\pm c,\delta),\qquad c=\sqrt{1-\delta^2},
                 \qquad 0<\delta\ll1 .
$$
Use $U_\pm$ for the total fields, normalized by incident waves $e^{i(\pm cx+\delta y)}$. Write $f$ for the real column of these two complex fields, and put
$$
     r=\sqrt{x^2+y^2},\quad (x,y)=r(\cos\theta,\sin\theta),\quad
     R=\delta^2 r,\qquad
     Q=\det(f,f_x,f_y,f_{xx}-i f_{xy}).
$$
Count points where $\operatorname{rank}(f,f_x,f_y)\le2$. At such a point two independent real combinations of the four fields have simultaneous singular zeros. All statements concern a single obstacle. A competitor is not required.

For the limiting opposite waves denote by $F_\pm(\theta)$ the far fields in the convention $w_\pm(r,\theta)=r^{-1/2}e^{ir}(F_\pm(\theta)+O(1/r))$ for their scattered parts. Define the functions
$$
  b_-(\theta)=\frac{|\sin\theta|}{2}\big||F_+|-|F_-|\big|,\qquad
  b_+(\theta)=\frac{|\sin\theta|}{2}(|F_+|+|F_-|).
$$

**Theorem.**

1. All points of rank at most two are in $r\le C_D\delta^{-2}$ for small $\delta$. Every limit $(R,\theta)$ of such points with $\delta\to0$ and $R>0$ satisfies
$$
                     b_-(\theta)\le\sqrt R\le b_+(\theta).         \tag{1}
$$
2. In any closed rectangle $B$ of positive area in $(R,\theta)$ contained in the **strict** part of (1), the number $N_\delta(B)$ of these points satisfies
$$
      \lim_{\delta\to0}\delta^4 N_\delta(B)
               =\frac1{\pi^2}\int_B R|\sin\theta|\,dR\,d\theta .   \tag{2}
$$
Use a single angular chart on the rectangle. All counted points there have rank two for small $\delta$ and are simple zeros of $Q$ of index $-1$. In the same rectangle the zeros of $Q$ with rank three are all simple of index $+1$ and satisfy exactly the same limit (2).
3. Every point of the strict region is a limit of both types. In particular each fixed obstacle has at least $c_D\delta^{-4}$ distinct rank-two points, and its largest radius of a point of rank at most two, understood as a supremum, satisfies
$$
        \lim_{\delta\to0}\delta^2 \sup r=\max_\theta b_+(\theta)^2.
                                                                    \tag{3}
$$

One may use the measured patterns at $d_\pm$ in place of the limiting patterns in (1) with an $o(1)$ tolerance. The theorem describes the obstruction to a *global* count in the exterior. The points at distances comparable with $\delta^{-2}$ need not belong to a region of disagreement.

## 1. Two independent phases

Take as the new complex pair
$$
      \left((U_++U_-)/2,\ (U_+-U_-)/(2i)\right)^t .
$$
This is a constant invertible real change of the four rows using the real parts followed by the imaginary parts. At a given point rotate every complex pair in the columns, **after differentiation**, by multiplication by $e^{-i\delta y}$. This operation preserves rank and real determinants. Denote the resulting columns for $f,f_x,f_y,f_{xx}+f,f_{xy}$ by $P_0,P_x,P_y,H,K$. We may add $f$ to the last second derivative column in (1) of the winding test. With $s=\sin\theta$, $b=\cos\theta$ let
$$
       \mathcal Q=\det(P_0,P_x,P_y,sH-bK)
                       -i\det(P_0,P_x,P_y,bH+sK).
$$
This is $Q$ times a nonzero real constant and $s-ib$. The simple zeros and their indices agree.

Use the two phases
$$
       t=r-\delta y,\qquad \xi=cx,\qquad
       T=(\cos\xi,\sin\xi)^t,\qquad T'=(-\sin\xi,\cos\xi)^t .
$$
The real top two entries of $P_0,P_x$ form the matrix $(T,cT')+O(r^{-1/2})$, invertible uniformly for $r$ large. The bottom two entries of these columns are $O(r^{-1/2})$. Denote by $[L]$ the bottom two entries of a column $L$ after subtracting the combination of $P_0,P_x$ that kills its top two entries.

Set
$$
       A=\left(\frac{F_++F_-}{2},\frac{F_+-F_-}{2i}\right)^t,\qquad
       V(t)=\Im(e^{it} A),\qquad J(t)=\Re(e^{it} A).
$$
Here the dependence of $A,V,J$ on $\theta$ is understood, and $J'= -V$ in the variable $t$. Uniformly for $R$ in compact subsets of $(0,\infty)$,
$$
 \begin{aligned}
        \sqrt r [P_y]&=s J+\sqrt R\, T+o(1),\\
        \sqrt r [sH-bK]&=s V-b\sqrt R\, T'+o(1),\\
        \sqrt r [bH+sK]&=s\sqrt R\, T'+o(1).                       \tag{4}
 \end{aligned}
$$
The remainders tend to zero also in first spatial derivatives. To check this, the rotated incident terms in the five columns are $T,cT',i\delta T,\delta^2 T,i\delta cT'$ respectively. The scattered field has the usual outgoing expansion with its successive derivatives to order three obtained to leading order by multipliers $ib,is$ in the two coordinate directions. These estimates follow by differentiating Green's representation on a fixed enclosing circle and using [the Hankel expansions and their derivatives](https://dlmf.nist.gov/10.17). They are uniform here since the incident waves converge smoothly on that circle and on the fixed obstacle, so the scattered Cauchy data on the circle converge by continuity of the direct problem. Thus in the bottom two entries the leading scattered contributions to $\sqrt r P_y,\sqrt r H,\sqrt r K$ are $sJ,s^2 V,-bsV$. Subtracting the first two columns to cancel the top entries costs $o(1)$ in the scaled bottom entries and their derivatives. For the first of (4), the error tends to zero also for $r\to\infty$ without an upper bound on $R$, since the incident $P_y$ has zero top entries exactly.

Rank loss here is equivalent to $[P_y]=0$. Thus the uniform $O(r^{-1/2})$ bounds before scaling give $\delta\le C/\sqrt r$ at such points. Moreover
$$
                  J_1+iJ_2=\tfrac12
                   (e^{it}F_+ + e^{-it}\overline{F_-}).           \tag{5}
$$
The possible values of $|sJ|$ fill precisely the interval in (1). This proves part 1.

## 2. The eight zeros in a period square

Freeze $R,\theta$ in the strict region of (1), and write $\lambda=\sqrt R$. In particular $s\ne0$, $\lambda>0$, and $F_+ F_-\ne0$. In the two phase variables modulo $2\pi$, put
$$
   G=sJ+\lambda T,\qquad
   q=\det(G,s V-b\lambda T')-i s\lambda\det(G,T').                 \tag{6}
$$
Here $\det$ is the real two by two determinant. Up to the nonzero determinant of the top two by two matrix, (4) gives (6) as the leading expression for $r\mathcal Q$.

First $G=0$ occurs precisely at the four phases $t$ satisfying $|sJ|=\lambda$, each with the unique $T=-sJ/\lambda$. There are exactly four because (5) gives a sinusoid of frequency two for $|J|^2$ and the level is strictly between its extrema. The derivative of $|J|^2$ there is $-2J\cdot V\ne0$. The differential of $G$ has columns $-sV,\lambda T'$, so is invertible. The two columns $sV-b\lambda T',s\lambda T'$ are independent for the same reason. Thus $q$ has a simple zero there too.

For $G\ne0$, $q=0$ is equivalent to
$$
                  s T\cdot J+\lambda=0,\qquad T\cdot V=0.         \tag{7}
$$
Indeed $\det(G,T')=G\cdot T$ and the remaining real determinant then tests $T\cdot V$. The first equation has zero $t$ derivative and nonzero $\xi$ derivative at the solution, since $G$ is a nonzero multiple of $T'$. The second has $t$ derivative $-\lambda/s$. Hence all these zeros are simple.

There are exactly four such solutions. The determinant $D=\det(J,V)$ is constant in $t$ since $J'=-V$, $V'=J$. Let $m,M$ be the minimum and maximum of $|J|$. Then $|D|=mM$, by writing $J$ as a real matrix times $(\cos t,\sin t)^t$ and using its singular values. If $D\ne0$, (7) requires
$$
                         |V|=|sD|/\lambda ,
$$
strictly between $m$ and $M$. This gives four phases, each with one choice of the sign of the unit perpendicular to $V$. None has $G=0$ since that would imply $J\cdot V=0$ at an intermediate level of $|J|$. If $D=0$, $J,V$ lie in one fixed line, and (7) requires $V=0$. At the two such phases $|J|=M$, giving two possibilities for $T$ each. Again $G\ne0$.

## 3. Persistence and counting

In the strict region the change of variables $(x,y)\mapsto(t,\xi)$ has Jacobian $-c(s-\delta)$ bounded away from zero on compact subsets for small $\delta$. It is one-to-one on the sector of any rectangle under consideration, slightly enlarged within the strict region. In fact $\xi$ fixes $x$ and $r-\delta y$ is strictly monotone in $y$ on the corresponding side where $s-\delta$ has fixed sign and $s$ is bounded away from zero. The inverse derivatives are uniformly bounded. The parameters $R,\theta$ have derivatives $O(\delta^2)$ with respect to the phase variables there. Thus (4) gives convergence in $C^1$ on any fixed-size phase square to the frozen formulas at a point of the square, uniformly over the rectangle. The same statement holds for $r\mathcal Q$ divided by the top determinant.

The eight zeros just found are simple and uniformly separated for parameters in a compact subrectangle of the strict region. Cut each phase circle at values avoiding their coordinates for one fixed parameter, and shrink a parameter neighborhood until the cuts have positive clearance for all eight roots. Cover the given rectangle with such neighborhoods and subdivide it into finitely many smaller rectangles, each lying in one such neighborhood. Tile the phase image of each smaller rectangle by translates of its chosen $2\pi$ square. For each full square, uniform $C^1$ convergence gives exactly eight zeros of $\mathcal Q$. For detail, use small disjoint disks around the frozen zeros where the differential is close to the invertible central differential. This gives injectivity there, and nonzero boundary degree gives existence. On the remaining compact set the frozen function is bounded away from zero. The four zeros near $G=0$ are precisely the four simultaneous zeros of $[P_y]$, by the same argument applied to the vector equation, since each such zero gives $\mathcal Q=0$. At the other four the rank is three.

For the index signs, the rank-three zeros have positive index by [Section 1 of the winding proof](winding-of-the-four-field-determinant.md#1-interior-signs). At a rank-two point $f$ and $f_x$ are independent. Rotate the spatial axes so that the derivative in the second direction is a multiple of $f$. The derivative calculation in that section shows that a simple determinant zero then has index $-1$. The factors in $\mathcal Q$ have zero local winding.

The number of squares touching an edge of a subrectangle is $O(\delta^{-2})$, by the length of its phase image. Each such square contains at most eight zeros by the same argument on a slightly larger neighborhood. Here one can take an enlargement by a fixed distance in $(R,\theta)$ before counting, so the inverse in phase coordinates covers all needed squares for small $\delta$. Equivalently the scaled phase map $(R,\theta)\mapsto (R(1-\delta\sin\theta),c R\cos\theta)$ has nonsingular limit on each enlarged rectangle. Thus the count of either type equals four times the phase area divided by $4\pi^2$, up to $O(\delta^{-2})$. The area in phase coordinates is
$$
                  \delta^{-4}\int_B c|s-\delta|\,R\,dR\,d\theta .
$$
This proves (2).

Neither limiting pattern vanishes identically, by Rellich's lemma and the nonzero incident trace. Both are real analytic in angle by the exterior representation. The strict region is therefore nonempty and approaches the maximum of $b_+^2$ arbitrarily closely. Parts 1–2 prove (3) and the other assertions. $\square$

**What worked.** A common phase rotation after differentiation separates the small transverse derivative of the two incident planes from the two scattered waves. At distances of order $\delta^{-2}$ two independent phases vary on unit scales. Each period square contributes four zeros of each index, including when the ellipse traced by $J$ has collapsed to a line.

**What did not suffice.** The total signed index misses this growth completely at leading order. Counting all simultaneous singular points in the unbounded exterior cannot give a direction-independent bound, even at fixed shape and frequency. This result does not show that any of these zeros lie inside a bounded disagreement region. The [checks](check_near_opposite_points.py) evaluate the phase equations and compare with separated disk solutions using outgoing Hankel series.
