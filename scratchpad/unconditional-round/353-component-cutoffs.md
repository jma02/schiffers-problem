# 353. Counting matches at variable component cutoffs

## Verdict

Paper proofs with independently reproduced finite arithmetic. These results refine the count inside one measured list. They allow multiple matches. Nothing here assumes one candidate is contained in every other candidate.

## Statements

Fix dimension $n\ge 2$, one wavenumber $k>0$, one incident plane wave and its full complex far field. Use all nonempty sound-soft compact solids with connected exterior, one-sided $C^{1,\mathrm{Dini}}$ walls and material equal to the closure of its interior. Alternatively use closures of the bounded open $C^2$ class. Take attainable data. A bounded chamber is a bounded connected component of the exterior set where the total field is nonzero. Let $h$ be the greatest bounded chamber count of an inclusion-minimal candidate in the entire list. Let $L_s$ count candidates with at most $s$ material components, $r=L_1$, $q=h-r$, and $B(n,j)=\sum_{i=0}^j\binom ni$.

1. [Fixed cutoffs](../../finite-list/all_component_savings.tex) give $s!L_s\le (h+c_s)^s/2-(h+c_s-3r)_+^s/6$ for every $s\ge3$, where $c_3=3$ and $c_s=2s$ for $s\ge4$. Thus $L_3\le\lfloor(h+3)^3/12\rfloor$. At $h=50$ this is 12,406, compared with 13,912 from the earlier crossing formula and 20,876 from the binary code. At small budgets take the minimum with those earlier bounds.
2. [Uniform cutoffs](../../finite-list/uniform_component_count.tex) give an absolute integer $C$ such that $L_s\le B(h+C,s)/2$ for every $s\ge2$. At $s\ge4$ subtract $B(\max(0,h+C-4r),s)/10$. In particular $\limsup L_s/B(h,s)\le 1/2$ along any sequence with $h\to\infty$ and $2\le s=o(h)$. This argument gives no numerical value for $C$.
3. [Connected choices](../../finite-list/connected_choices.tex) separates out candidates having no whole component which could match by itself. Let $U_s$ be their count at cutoff $s$. If any exist then $q\ge0$, and $4U_2\le(q+3)^2$, $3s!U_s\le(q+2s)^s$ for $s\ge3$. For all lists $L_s\le U_s+rB(q+1,s-1)$ at every positive cutoff. At $r=h+1$ every candidate is connected.

## Why the estimates hold

Use the complete list inside an enclosure. Any fixed material is separated from the variable region, retained by every match inside, and cannot realize the data alone. Count chambers inside the variable region at each global minimum in the enclosure. This local budget makes the comparison stable under freezing a minimal choice elsewhere. A smaller matching assembly would shrink one of its minimal fillings. The maximal chamber counts in disjoint regions can thus be attained together.

At a crossing of $t$ distinct whole components, each candidate either contains one of those components or avoids the crossing. The latter family spends at least $2t-1$ chambers. In the group containing a specific component $P$, fixing that component reduces the cutoff by one. If $P$ can match by itself, every piece extending it can be added separately. A cover avoiding $P$ must hit the $r-1$ other connected choices and each single addition by its own label. If $P$ cannot match alone, a nonempty residual filling is required. Induct on that residual list after freezing a minimal filling on the $P$ side. Keeping track of the connected count distinguishes the two cases.

The papers count auxiliary labels of weight one to model optional genuine pieces. When separated regions both require material, their exact counts convolve. At cutoff three the weighted square bound and subtraction of the double-counted connected pairs suffice. The general comparison uses the Abel identity and seven exact polynomial bounds. The uniform proof instead assumes a sequence of failing shifts. Pascal's identity forces the cutoff divided by the shifted budget to tend to zero. At a crossing, convexity of the binomial partial sum pays for the owner groups. At a product, appending auxiliary labels to the earlier profiles bounds the larger region uniformly. For a single required carrier, a separate estimate controls arbitrarily large auxiliary counts.

For the third bound, include every genuine singleton rival in the comparison. A candidate having no singleton component cannot even contain a singleton as a proper subset. Otherwise the singleton fits inside one component and permits the empty choice in all the others. Restoring that whole component produces a singleton in the candidate. Thus all $r$ singleton rivals must use different labels in the exterior reference cover. Further inside an owner group, keep the rivals still inside its filled union. They either make the owner itself a singleton or allow its empty filling. In the latter case, remove that owner and count the residual list against the original singleton choices. This is why the effective budget is $q$ even with hidden rivals.

## Verification

Independent review covered the geometric reductions, low cutoffs, large weights, the limit where almost every label is auxiliary, and the selection of a failing sequence. Separate reconstructions of the owner charge and the product estimate use the separated filling argument and the optional-label operation on a single profile, respectively.

Run §make check-profiles§. The [Bernstein checker](../../verification/check_product_bernstein.py) uses exact integer expansion and rational comparison for cutoffs 5 through 11. Independent rational interpolation recovered the same maxima. The largest is $21/16$, below $4/3$ by $1/48$. The [second checker](../../verification/check_abel_product.py) independently covers cutoffs 5 through 59 with 80,394 dyadic rectangles. Both permit the weaker cubic shift four used in the product calculation. Review also tested 182,908 crossing and 5,676 restoration cases for the power comparison and over a million free crossings for the uniform comparison. Only the two exact product checks and the earlier graph and profile controls are part of the Make target. The limiting and geometric deductions in these three notes are paper proofs.

## Failure modes

A group with an empty residual filling cannot use the comparison for a required nonempty region. Likewise one cannot subtract all $r$ rival labels afresh inside each successor. Some rivals have already been charged in an earlier crossing, while a hidden rival can survive inside the owner enclosure. A power bound with a shift proportional to the cutoff loses its asymptotic saving once the square of the cutoff is large relative to $h$. This is why the uniform theorem uses discrete differences.

## Consequences and limits

The full connected count controls the number of single additions at every singleton. Combining the two estimates as functions of $r/h$ gives a strict improvement below $1/2$ in the normalized leading coefficient for every fixed $s\ge4$. Neither the sharp coefficient nor physical realizability of the extremal comparisons is established. The most useful remaining tests are to couple the single-addition counts across the two- and three-piece lists, and to retain all connected rivals even when there is no component cutoff.
