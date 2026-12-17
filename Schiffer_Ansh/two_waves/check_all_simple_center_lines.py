"""Discrete angle checks in units pi/n. Uses standard Python."""
from itertools import combinations

def examine(n):
    count=0
    cases=set()
    def group(x):
        return frozenset([x%N,(-x)%N])
    N=2*n
    for a,b in combinations(range(n),2):
        signed={a,b,a+n,b+n}
        sets={group(x) for x in signed}
        if a!=0 and a+b!=n:
            continue
        mirror=(a+b==n)
        assert len(sets)==2 if mirror else len(sets)>=3
        for s in range(N):
            def distance(x):
                return min((x-s)%N,(s-x)%N)
            keep=[g for g in sets if s not in g]
            omitted=len(keep)!=len(sets)
            assert keep
            p=min(distance(x) for g in keep for x in g)
            assert 0<p<n
            if s%n==0:
                if mirror:
                    first=[x for x in signed if distance(x)==p]
                    assert len(first)==2 and group(first[0])==group(first[1])
                    assert 2*p<n and (first[0]-first[1])%n!=0
                    assert min(distance(x) for x in group(first[0]+n))>p
                    cases.add("two reflected lines on diagonal")
                else:
                    assert group(s+n) in keep
                    assert all(distance(x)<n for sign in (0,n)
                               for x in group(b+sign))
                    cases.add("one real line on diagonal")
            elif omitted:
                assert len(group(s))==2
                if len(keep)==1:
                    assert mirror and group(s)<=signed
                    cases.add("choose inner inversion")
                else:
                    cases.add("single saddle")
            else:
                assert all(len({distance(x) for x in g})==len(g)
                           for g in keep)
                near=[x for g in keep for x in g if distance(x)==p]
                if len(near)==len(keep):
                    assert mirror and len(near)==2 and set(near)<=signed
                    assert sum(near)%N==2*s%N
                    assert 2*p<n
                    cases.add("two horizontal poles")
                else:
                    cases.add("regular comparison")
            count+=1
    return count,cases

if __name__=="__main__":
    runs=[examine(n) for n in range(4,49)]
    cases=set.union(*(c for _,c in runs))
    assert len(cases)==6
    print(sum(i for i,_ in runs),"configurations passed,",len(cases),"cases.")
