"""Explore and certify counts of Dirichlet eigenvalues on the filled 2:1 ellipse."""
import importlib.util
from pathlib import Path
from fractions import Fraction as F
import sys
import json

data_file=Path(__file__).with_name('ellipse-high-trials.json')

base = Path(__file__).with_name('ellipse-transverse-spectrum.py')
spec = importlib.util.spec_from_file_location('polynomial', base)
polynomial = importlib.util.module_from_spec(spec)
spec.loader.exec_module(polynomial)


def ritz(degree, thresholds):
    import numpy as np
    approximations = []
    counts = [0] * len(thresholds)
    for a in range(2):
        for b in range(2):
            basis = [polynomial.basis(i, j) for i in range(a, degree+1, 2)
                     for j in range(b, degree+1-i, 2)]
            mass = [[polynomial.inner(p, q) for q in basis] for p in basis]
            stiffness = [[polynomial.inner(polynomial.operator(p), q) for q in basis]
                         for p in basis]
            for t, k in enumerate(thresholds):
                signs = polynomial.inertia([[s-k*k*m for s, m in zip(srow,mrow)]
                                            for srow,mrow in zip(stiffness, mass)])
                counts[t] += signs.count(-1)
            chol = np.linalg.cholesky(np.array(mass, dtype=float))
            tmp = np.linalg.solve(chol, np.array(stiffness, dtype=float))
            converted = np.linalg.solve(chol, tmp.T)
            values = np.linalg.eigvalsh((converted + converted.T) / 2)
            approximations.extend((float(np.sqrt(v)), a, b) for v in values[:8])
    return sorted(approximations), counts


def powers(degree,a,b):
    return [(i,j) for i in range(a,degree+1,2) for j in range(b,degree+1-i,2)]


def choose(degree,a,b,orders):
    import numpy as np
    basis=[polynomial.basis(i,j) for i,j in powers(degree,a,b)]
    mass=np.array([[float(polynomial.inner(p,q)) for q in basis] for p in basis])
    stiff=np.array([[float(polynomial.inner(polynomial.operator(p),q)) for q in basis] for p in basis])
    chol=np.linalg.cholesky(mass)
    tmp=np.linalg.solve(chol,stiff)
    conv=np.linalg.solve(chol,tmp.T)
    _, vecs=np.linalg.eigh((conv+conv.T)/2)
    for order in orders:
        v=np.linalg.solve(chol.T,vecs[:,order-1])
        coeff=[int(round(x/max(abs(v))*10**13)) for x in v]
        yield dict(a=a,b=b,degree=degree,order=order,coeff=coeff)


def enclose(record):
    psi={}
    for (i,j),c in zip(powers(record['degree'],record['a'],record['b']),record['coeff'],strict=True):
        polynomial.add_scaled(psi,polynomial.basis(i,j),c)
    lp=polynomial.operator(psi)
    norm=polynomial.inner(psi,psi)
    mean=polynomial.inner(lp,psi)/norm
    res=polynomial.add_scaled(lp.copy(),psi,-mean)
    var=polynomial.inner(res,res)/norm
    return mean, var


def generate(degree):
    sectors=[(0,0,[1,2,3,4,5,6]),(0,1,[1,2,3]),(1,0,[1,2,3,4]),(1,1,[1,2])]
    data=[r for (a,b,orders) in sectors for r in choose(degree,a,b,orders)]
    data_file.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')


def verify():
    records=json.loads(data_file.read_text(encoding='utf8'))
    # Each pair encloses a distinct sector frequency by the residual test.
    bands={
        (0,0): [('3.77','3.79'),('6.33','6.34'),('9.131','9.135'),
                ('9.9771','9.9772'),('12.027','12.033'),('12.225','12.226')],
        (0,1): [('6.85','6.86'),('9.17016','9.17019'),('11.682','11.686')],
        (1,0): [('5.01','5.02'),('7.714','7.715'),('10.572','10.574'),('11.078','11.079')],
        (1,1): [('7.98','7.99'),('10.4077','10.4079')],
    }
    ceilings={(0,0):'12.25',(0,1):'11.8',(1,0):'11.2',(1,1):'11.2'}
    seen=set()
    for r in records:
        a,b,i=r['a'],r['b'],r['order']
        assert (a,b,i) not in seen
        seen.add((a,b,i))
        v,var=enclose(r)
        lower,upper=map(F,bands[a,b][i-1])
        assert lower**2<v<upper**2
        assert (v-lower**2)**2>var and (upper**2-v)**2>var
        print('sector',a,b,'has eigenfrequency in',float(lower),float(upper))
        if (a,b,i)==(1,1,2):
            # Unique spectral value between shifted-energy levels 65 and 125.
            lo,hi=v-var/(125-v),v+var/(v-65)
            assert F('10.407811916')**2<lo and hi<F('10.407811918')**2
            print('Kato-Temple tenth-frequency enclosure: (10.407811916, 10.407811918)')
    assert len(seen)==sum(map(len,bands.values()))
    pi_lo,pi_hi=F(333,106),F(355,113)
    for ab,values in bands.items():
        cap=F(ceilings[ab])
        assert all(F(x[1])<F(y[0]) for x,y in zip(values,values[1:]))
        assert F(values[-1][1])<cap
        a,b=ab
        count=0
        for p in range(1+a,22,2):
            for q in range(1+b,16,2):
                freq=F(p*p,4)+q*q
                if freq*pi_hi**2 < cap**2:
                    count+=1
                else:
                    assert freq*pi_lo**2 > cap**2
        assert pi_lo*22/2>cap and pi_lo*16>cap
        assert count==len(values)
        print('sector',a,b,'rectangle capacity below',float(cap),'is exactly',count)


if __name__ == '__main__':
    if len(sys.argv)==1:
        verify()
        sys.exit()
    if sys.argv[1]=='generate':
        generate(int(sys.argv[2]))
        sys.exit()
    thresholds = [F(x) for x in sys.argv[1:]]
    values, counts = ritz(8, thresholds)
    for i, (k,a,b) in enumerate(values[:18], 1):
        print(f'{i:2d} k <= {k:10.6f} parity x={a} y={b} (rounded exploratory Ritz value)')
    for k,c in zip(thresholds,counts):
        print('exact rational trial count below', k, 'is at least', c)
