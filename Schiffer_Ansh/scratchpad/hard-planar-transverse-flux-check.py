"""Compare the measured transverse flux and the hard-wall integral on actual disks."""
from cmath import exp
from math import cos, pi, sin, sqrt
from hard_disk_test import j, y, derivative


def check(a, k=1.0, order=35, nodes=384):
    z = k*a
    trace, far = [], []
    for n in range(order+1):
        dj = derivative(j, n, z)
        dh = complex(dj, derivative(y, n, z))
        multiplicity = 1 if n == 0 else 2
        trace.append(multiplicity * 1j**n * 2j/(pi*z*dh))
        far.append(-multiplicity*sqrt(2/(pi*k))*exp(-1j*pi/4)*dj/dh)
    left = right = 0.0
    for i in range(nodes):
        angle = 2*pi*i/nodes
        co = [cos(n*angle) for n in range(order+1)]
        si = [sin(n*angle) for n in range(order+1)]
        f = sum(c*t for c,t in zip(trace,co))
        fs = sum(-n/a*si[n]*trace[n] for n in range(order+1))
        fss = sum(-(n/a)**2*co[n]*trace[n] for n in range(order+1))
        angular = sum(c*t for c,t in zip(far,co))
        current = (k*k*f.conjugate()*fs - fs.conjugate()*fss).imag
        left += a*sin(angle)*cos(angle)*current
        right += k**3*sin(angle)**2*abs(angular)**2
    left *= 2*pi/nodes
    right *= 2*pi/nodes
    assert right > 0
    assert abs(left-right) < 1e-10*max(right,1e-7), (left,right)
    print(f"ka={z:.6g} wall={left:.10g} radiation={right:.10g}")


if __name__ == "__main__":
    for radius in [0.1, 0.5, 1, 2, 3.8317059702075125, 6.3, 10]:
        check(radius)
