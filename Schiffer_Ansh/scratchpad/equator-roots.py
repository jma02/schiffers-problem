"""Deterministic equatorial soft-sphere zero search in (ka,kr/ka)."""
import math
import numpy as np


def j_orders(x, count):
    values = [0.0, 1.0]
    for n in range(count + 44, 0, -1):
        values.append((2*n+1)*values[-1]/x - values[-2])
    js = np.array(values[::-1][:count])
    j0, j1 = np.sin(x)/x, np.sin(x)/x**2 - np.cos(x)/x
    normalization = j0/js[0] if abs(j0)>abs(j1) else j1/js[1]
    return js*normalization


def equatorial_field(x, ratio):
    ratio = np.asarray(ratio)
    y = x*ratio
    count = int(x + 12*math.sqrt(x)+25)
    js = j_orders(x, count)
    hx_prev = -1j * np.exp(1j*x) / x
    hy_prev = -1j * np.exp(1j*y) / y
    hx = -(1+1j/x)*np.exp(1j*x)/x
    hy = -(1+1j/y)*np.exp(1j*y)/y
    field = 1 - js[0]*hy_prev/hx_prev
    weight = 1.0
    for l in range(2, count):
        hx_prev, hx = hx, (2*l-1)*hx/x - hx_prev
        hy_prev, hy = hy, (2*l-1)*hy/y - hy_prev
        if l % 2 == 0:
            weight *= (l-1)/l
            field -= (2*l+1)*weight*js[l]*hy/hx
    return field


def locate(x, ratio):
    point = np.array([x, ratio])
    for it in range(12):
        value = equatorial_field(*point)
        if abs(value) < 1e-12:
            break
        partials = []
        for step in np.diag([1e-5, 1e-6]):
            derivative = (equatorial_field(*(point+step))
                          - equatorial_field(*(point-step)))/(2*np.max(step))
            partials.append([derivative.real, derivative.imag])
        point -= np.linalg.solve(np.array(partials).T,[value.real, value.imag])
    return point, abs(equatorial_field(*point))


def search(ratios):
    sizes = np.linspace(5,35,301)
    fields = np.stack([equatorial_field(x, ratios) for x in sizes])
    q = np.stack([fields[:-1,:-1], fields[1:,:-1],
                  fields[1:,1:], fields[:-1,1:]])
    winding = np.sum(np.angle(np.roll(q,-1,axis=0)*q.conj()),axis=0)/(2*np.pi)
    for i,j in np.argwhere(abs(winding) > .5):
        point, residual = locate((sizes[i]+sizes[i+1])/2, (ratios[j]+ratios[j+1])/2)
        print(f'x={point[0]:.13f}   y/x={point[1]:.13f}   abs(U)={residual:.2g}')
    for xi in [5., 10., 20., 30.]:
        values = equatorial_field(xi, ratios)
        print(f'x={xi:g}, Im extrema {values.imag.min():.3g} {values.imag.max():.3g}')


if __name__=='__main__':
    search(np.linspace(.35,.985,256))
    search(np.linspace(1.015,4,480))
