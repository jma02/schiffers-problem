"""Exact truncated-series tests modulo a prime. Uses the standard library."""
from itertools import permutations

P = 1000000007
L = 28
zero = [0]*L
one = [1]+zero[1:]
p,b,k,ell = 3,7,5,11
c = p*b*k
S = [0,1,2,-1]+zero[4:]
B = [b,0,3,-7,5]+zero[5:]
h = [1,3,5,9]
q = [[i+1,4-i,i*i+1,3*i]+zero[4:] for i in range(4)]

def mul(u,v):
    out = zero[:]
    for i,x in enumerate(u):
        if x:
            for j,y in enumerate(v[:L-i]):
                out[i+j]+=x*y
    return [a%P for a in out]

def div(u,v):
    out = zero[:]
    inv = pow(v[0],-1,P)
    for i,x in enumerate(u):
        out[i] = ((x-sum(out[i-j]*v[j] for j in range(1,i+1)))*inv)%P
    return out

def change(f,g,m):
    return [(x+m*y)%P for x,y in zip(f,g)]

def derivative(i,f):
    return [((h[i]-1+j)*x)%P for j,x in enumerate(f)]

def integrate(f,tau,i):
    # Solve y+tau*(D+h_i-1)y = tau*z*f directly, degree by degree.
    rhs = mul(tau,[0]+f[:-1])
    out = zero[:]
    for j in range(L):
        out[j] = (rhs[j]-sum(tau[j-t]*(h[i]-1+t)*out[t]
                             for t in range(j)))%P
    return out

def trace(f,tau,i,W):
    out = f[:]
    coeff = one[:]
    for j in range(1,L):
        f = integrate(f,tau,i)
        if not any(f):
            break
        coeff = [(-p*x*pow(j,-1,P))%P for x in mul(W,coeff)]
        out = change(out,mul(coeff,f),1)
    return out

def solve(f,tau,i,W):
    x = f
    for j in range(L):
        error = change(f,trace(x,tau,i,W),-1)
        if not any(error):
            return x
        x = change(x,error,1)
    raise AssertionError("triangular solve")

def ratios(tau,kappa):
    return [div(trace(solve(mul(u,kappa),tau,i,S),tau,i,B),u)
            for i,u in enumerate(q)]

def recover(tau,K1):
    return div(trace(solve(mul(q[0],K1),tau,0,B),tau,0,S),q[0])

def det(cols):
    out = zero[:]
    for perm in permutations(range(len(cols))):
        sign = (-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
        term = one
        for j,i in enumerate(perm):
            term=mul(term,cols[j][i])
        out=change(out,term,sign)
    return out

Dq = [q]
for m in range(1,4):
    Dq.append([derivative(i,u) for i,u in enumerate(Dq[-1])])

for s in [1,2,3,5]:
    tau = zero[:]
    tau[s:s+4] = [ell,4,7,1]
    kappa = [k,8,1,9]+zero[4:]
    K = ratios(tau,kappa)
    assert recover(tau,K[0]) == kappa
    A = [mul(u,v) for u,v in zip(q,K)]
    for m in range(1,4):
        quotient=div(det(Dq[:m]+[A]),det(Dq[:m+1]))
        order = 1+(m+1)*s
        assert not any(quotient[:order])
        assert quotient[order] == ((-1)**(m+1)*c*ell**(m+1))%P
    for j in [1,2,4,7]:
        delta=13
        other=tau[:]
        other[s+j]+=delta
        Knew=ratios(other,recover(other,K[0]))
        assert Knew[0]==K[0]
        for i in (1,2,3):
            diff=change(Knew[i],K[i],-1)
            order=1+2*s+j
            assert not any(diff[:order])
            assert diff[order] == (2*c*ell*(h[i]-h[0])*delta)%P
    print("s =",s,"determinants and reconstruction passed")

# A nonconstant bounded rational symbol acting on z^j times z^X.
for X in (17,35,100):
    for j in range(7):
        R=lambda n: (3*n+1)*pow(n+5,-1,P)%P
        B0=lambda n: 13*pow(n+3,-1,P)%P
        # (R(D) z^j B0(D)) z^X
        shifted=R(X+j)*B0(X)%P
        direct=(3*(X+j)+1)*B0(X)*pow(X+j+5,-1,P)%P
        assert shifted==direct
print("Shift check passed")
