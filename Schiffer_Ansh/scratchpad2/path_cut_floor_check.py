"""Exact rectangular nodal-cut counts for pairs of the same index and path."""
from fractions import Fraction


def experiment(p, deficiency):
    eps=Fraction(1,2*p)
    assert 8*(deficiency+1)**2<5*p*p
    for t,loss in [(deficiency+eps,1),(deficiency+1-eps,0)]:
        aspect_squared=(p*p-t*t)/3
        assert p*p-8*aspect_squared<0
        assert t.denominator>1
        full=p+int(t)
        after=[]
        for j in range(1,p):
            left=j*t/p; right=(p-j)*t/p
            assert left.denominator>1 and right.denominator>1
            after.append(j+int(left)+(p-j)+int(right))
        assert all(full-i==loss for i in after)
        cut_all=p*(1+int(t/p))
        assert full-cut_all==deficiency
        print('p =',p,'t =',t,'aspect squared =',aspect_squared,
              'full =',full,'counts after any one cut =',set(after),
              'all cuts =',cut_all)


if __name__=='__main__':
    for p,r in [(7,2),(13,7),(41,21),(101,63)]:
        experiment(p,r)
