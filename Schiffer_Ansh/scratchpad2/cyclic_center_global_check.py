"""Certify the disk's longitudinal symmetry-center test on [-1.1,1.1].

For the true centered unit disk at k=10, retain the boundary Fourier modes
through order 64. The normalized correlation term is one quarter of the
periodic mean; its conjugate factor extends using reflected conjugate
Fourier coefficients. Both factors have the same modulus bound on a complex
strip. Pairing phi with alpha-phi makes the real-axis integral real.

At t=0 the residual vanishes exactly by the disk optical identity. Small
positive rotations have a larger derivative there than the half-turn, whose
small central slope gives a weaker interval test. A signed derivative in a
central neighborhood and interval evaluations outside it prove the reported
gains. This checker concerns center identification for the disk column.
"""
from flint import acb, arb, ctx


def main():
    ctx.prec = 140
    k = arb(10)
    cutoff = 64
    grid = 256
    limit = arb(11) / 10
    strip = arb(1) / 2
    h = [acb(k.bessel_j(n), k.bessel_y(n)) for n in range(cutoff + 1)]
    c = [4*acb(0, 1)*z.real/z for z in h]
    gain = 2*cutoff/k - 1
    assert h[-1].imag < h[-2].imag < 0 and gain > 1
    tail = 8 / ((gain-1)*abs(h[-1].imag))
    # Dirichlet disk coefficients obey |J_n(k)|<=1 (integral representation).
    sup_real = sum((1 if n == 0 else 2)*abs(v) for n,v in enumerate(c))
    sup_strip = sum((1 if n == 0 else 2)*abs(v)*(strip*n).exp()
                    for n,v in enumerate(c))
    # For a normalized periodic integral, the alias error on N trapezoid
    # nodes is bounded by 2*M/(exp(strip*N)-1). Here the factor is 1/4.
    strip_exp = (2*k*limit*strip.sinh()).exp()
    alias = sup_strip**2*strip_exp / (2*((strip*grid).exp()-1))
    trunc = (2*sup_real+tail)*tail/4
    value_error = trunc + alias + tail
    slope_error = 2*k*(trunc + strip.cosh()*alias + tail)
    assert value_error < arb("1e-30") and slope_error < arb("1e-29")

    pi = arb.pi()
    values = []
    circle = []
    for j in range(grid):
        angle = 2*pi*j/grid
        circle.append((angle.cos(),angle.sin()))
        values.append(c[0]+2*sum(c[n]*(n*angle).cos()
                                  for n in range(1,cutoff+1)))
    # Reciprocity phases in the transverse coordinate are irrationally
    # related at pi/4, pi/2. Disk evenness makes both data ratios one.
    for j in (4,8):
        magnitude = abs(values[grid//2+j*grid//32])-tail
        assert magnitude > 1
        print("Reciprocal sample, angle pi +",j,"*2pi/32, modulus >",float(magnitude.lower()))

    def build_residual(rotation):
        j = rotation*grid//32
        ca,sa = circle[j]
        lambdas = [k*(x*(1-ca)-y*sa) for x,y in circle]
        coeff = [w.conjugate()*values[(i-j)%grid]/(4*grid)
                 for i,w in enumerate(values)]
        freq, back = k*(1-ca), values[j]

        def residual(t,derivative=False):
            leading = back*acb(0,-t*freq).exp()
            acc = arb(0)
            for w,l in zip(coeff,lambdas):
                z = w*acb(0,-t*l).exp()
                acc += l*z.imag if derivative else z.real
            if derivative:
                return acc + freq*leading.real + arb(0,slope_error)
            return acc-leading.imag+arb(0,value_error)
        return residual

    # At t=0 the optical identity follows from Im(c_n)=|c_n|^2/4.
    def cover(rotations,central,gap,opposite_sign=False):
        residuals = [build_residual(m) for m in rotations]
        dz = residuals[0]((-central).union(central),derivative=True)
        assert dz < -gap
        todo = [(-limit,-central,0),(central,limit,0)]
        used = [0]*len(rotations)
        deepest = 0
        margin = arb(1000)
        while todo:
            lo,hi,level = todo.pop()
            interval = lo.union(hi)
            for j,residual in enumerate(residuals):
                v = residual(interval)
                if opposite_sign:
                    z = v+gap*interval
                    separation = z if hi<0 else -z
                else:
                    separation = abs(v)-gap*abs(interval)
                if separation>0:
                    used[j] += 1
                    deepest = max(deepest,level)
                    margin = margin.min(separation)
                    break
            else:
                assert level < 22, (lo,hi)
                mid=(lo+hi)/2
                todo.extend(((lo,mid,level+1),(mid,hi,level+1)))
        print("Angle indices",rotations,"central derivative",dz.str(8),
              "gain",gap.str(4),"interval counts",used,"maximum depth",deepest,
              "outer margin >",float(margin.lower()),flush=True)

    cover((1,),arb(1)/10,arb(9),opposite_sign=True)
    cover((2,4),arb(1)/100,arb(7))
    cover((4,8),arb(1)/1000,arb(1)/100)


if __name__=="__main__":
    main()
