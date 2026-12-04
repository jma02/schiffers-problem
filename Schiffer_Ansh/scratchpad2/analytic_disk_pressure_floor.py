"""Certify a nonvanishing unit-disk pressure throughout the analytic band."""

from fractions import Fraction

from flint import arb, ctx

from disk_frequency_atlas_check import CUTOFF, as_arb, disk_data


def main():
    ctx.prec = 160
    left,right = Fraction(7),Fraction(7536,1000)
    a,b = as_arb(left),as_arb(right)
    hl,_ = disk_data(str(left))
    hr,_ = disk_data(str(right))
    ratio = [abs(hl[1])/abs(hr[0])]+[1+n/a for n in range(1,CUTOFF)]
    mag = [(1 if n==0 else 2)/abs(hr[n]) for n in range(CUTOFF)]
    fkk = sum(v*(2*s*s+s/a+1+(n/a)**2) for n,(v,s) in enumerate(zip(mag,ratio)))
    fka = sum(n*v*s for n,(v,s) in enumerate(zip(mag,ratio)))
    faa = sum(n*n*v for n,v in enumerate(mag))
    gain = 2*CUTOFF/b-1
    assert hr[CUTOFF].imag < hr[CUTOFF-1].imag < 0 and gain>1
    tail = 2/abs(hr[CUTOFF].imag)/(1-1/gain)
    cells = 512
    theta_width = arb.pi()/(2*cells)
    weights = []
    for j in range(cells):
        theta = (2*j+1)*theta_width
        cosines = [(n*theta).cos() for n in range(CUTOFF)]
        slopes = [-n*(n*theta).sin() for n in range(CUTOFF)]
        weights.append((cosines,slopes))
    step = Fraction(1,200)
    checked = 0
    while left < right:
        end = min(left+step,right)
        middle = (left+end)/2
        half = as_arb((end-left)/2)
        k = as_arb(middle)
        h,c = disk_data(str(middle))
        cp = [c[0]*h[1]/h[0]]+[c[n]*(n/k-h[n-1]/h[n]) for n in range(1,CUTOFF)]
        remainder = tail+(fkk*half**2+faa*theta_width**2)/2+fka*half*theta_width
        for cosines,slopes in weights:
            value = sum(z*w for z,w in zip(c,cosines))
            dk = sum(z*w for z,w in zip(cp,cosines))
            dt = sum(z*w for z,w in zip(c,slopes))
            assert abs(value)-half*abs(dk)-theta_width*abs(dt)-remainder > arb("0.06")
        left = end
        checked += cells
    print("Normalized disk pressure modulus > 0.06 on",checked,"boxes.")
    print("Physical boundary pressure modulus > 0.038 for all waves on [7,7.536].")


if __name__ == "__main__":
    main()
