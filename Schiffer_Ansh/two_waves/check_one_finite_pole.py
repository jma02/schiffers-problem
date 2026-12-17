"""Finite checks for mixed puncture pairs and prescribed exits."""
from fractions import Fraction as F
from itertools import product


def count(weight, order):
    q = (order-1)//weight
    return (q+1)*order - weight*q*(q+1)//2


for n in (1,2,7,20,100,1000):
    w = 1 + F(1,16*(2*n+1))
    assert (F(4*n,2*n+1)+2)*w*w < 4
    for genus in (1,2,4,20,200):
        N = 500*(2*n+1)*(genus+1)
        b = int(2*w*N)
        a = int(w*N)
        diag = sum(count(2*n+1,b-2*j) for j in range(n))
        assert 2*diag+8*count(2,a) < (2*N+1-genus)**2
        assert b>2*N and a>N
for b in range(1,40):
    for weight in range(1,9):
        assert count(weight,b)==sum(b-j for j in range(0,b,weight))


def reduce_word(word):
    result = []
    for letter in word:
        if result and result[-1]==letter:
            result.pop()
        else:
            result.append(letter)
    return tuple(result)


def complete(start,m):
    for length in range(1,5):
        for extra in product(range(m),repeat=length):
            word = start+extra
            if len(word)%2==0 and word[0]!=word[-1] and word==reduce_word(word):
                return word
    raise AssertionError(start)


for m in range(2,6):
    for length in range(1,5):
        for pole in product(range(m),repeat=length):
            if reduce_word(pole)!=pole:
                continue
            for c in range(m):
                back = c==pole[-1]
                start = ((pole[0]+1)%m,) if back else pole+(c,)
                word = complete(start,m)
                route = reduce_word(word*10+word[::-1]*3)
                assert route[:len(start)]==start
                assert reduce_word(pole[::-1]+route)[0]==c
print("Both dimension counts and all tested reflection exits passed.")
