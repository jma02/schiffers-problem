"""Finite checks on the continuation with a fixed pair of lists."""
from itertools import product
from math import sqrt,log

def reduce_word(word):
    stack=[]
    for letter in word:
        if stack and stack[-1]==letter:
            stack.pop()
        else:
            stack.append(letter)
    return tuple(stack)

for n in range(1,7):
    for word in product(range(3), repeat=n):
        back=word[::-1]
        loop=back+(0,1,2,2,1,0)+word
        assert reduce_word(loop)==()
        assert reduce_word(word+loop*3)==reduce_word(word)
        assert reduce_word(word+loop*3+back)==()

def segment(u,v):
    return [u+(v-u)*j/200 for j in range(201)]

for sign in (-1,1):
    for imag in (-9,0,9):
        offset=sign*2000+1j*imag
        start=-100j
        end=-130j
        period=sign*27
        for n in range(20):
            # Tile counters are unchanged by each of these excursions.
            for delta in (0,80+20j,-34-91j,period):
                assert abs(start+offset+delta)>1500
            offset+=period
        for t in segment(start,start-offset):
            assert t.imag<=-90 and (t+offset).imag<=-90
        for s in segment(start,19+40j)+segment(19+40j,end):
            assert abs(s-offset)>1500
            assert (s-offset).imag < .05*abs(s-offset)
        for r in (130,500,1000,1e6):
            assert (end-1j*r-offset).imag < -90

for R in (1e3,1e5,1e7):
    T=log(R)-1j*(R+log(R))
    S=-2*log(R)-1j*(R-log(R))
    gap=abs(T)+abs(S)+(T+S).imag
    assert 0 <= gap < 4*log(R)**2/R
    for j in range(201):
        r=j*abs(T)/200
        lhs=2*sqrt(max(0,abs(T)-r)*abs(S))
        assert lhs <= abs(T)+abs(S)-r+1e-7
print("Empty walks, winding signs, both chart switches and direct exponent bounds passed.")
