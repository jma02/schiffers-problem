"""Check rotational error in the frozen trial before borrowing symmetric grid neighbors."""
import runpy
from pathlib import Path

D=runpy.run_path(str(Path(__file__).with_name('trilobe-67-full-inner-cube.py')))
arb,k,N,M,C,scale,H=[D[s] for s in ('arb','k','N','M','C','scale','hankel')]

def bound():
    b=list(map(abs,H(k*arb(22)/25,N+1)))
    defects=[sum((abs(C['cos'][n][m]+C['sin'][n][m]) if (n-m)%3 else 0)
                  +(abs(C['cos'][n][m]-C['sin'][n][m]) if (n+m)%3 else 0)
                 for m in range(M+1))/2 for n in range(N+1)]
    return sum(k/2*(b[abs(n-1)]+b[n+1])*abs(scale[n])*e for n,e in enumerate(defects))

if __name__=='__main__':
    q=bound()
    print("uniform rotational-deletion error",q,flush=True)
    assert q<arb(1)/100000
