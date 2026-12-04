"""Combine the overlapping coarse checks and the targeted fine checks on the 6.7 host."""
import ast
from pathlib import Path
import re
import runpy

base=Path(__file__).resolve().parent
cube=runpy.run_path(str(base/"trilobe-67-full-inner-cube.py"))
arb,pi,nt,ns,nd=[cube[s] for s in ("arb","pi","nt","ns","nd")]
symmetry=runpy.run_path(str(base/"trilobe-67-symmetry-defect.py"))["bound"]()
step=[pi/n for n in (nt,ns,nd)]
maxsecants=[arb(0) for _ in step]
covered=set()
centers=set()
for i in range(8):
    text=(base/f"trilobe-67-cube-{i}.log").read_text()
    lo=max(0,48*i-1);hi=min(384,48*(i+1)+1)
    s=re.search(r"theta "+str(hi)+r" min signed corner ([^ ]+) max three secants (\[[^\]]+\])",text)
    assert s,(lo,hi)
    line=text[text.index("physical lower bound"):].splitlines()[0]
    margin=arb(line.split()[-1])
    for l,w in enumerate(ast.literal_eval(s.group(2))):
        maxsecants[l]=max(maxsecants[l],arb(w))
    centers.update(range(max(0,lo+1),min(384,hi-1)+1))
    if lo==0: centers.add(0)
    if hi==384:centers.add(384)
    if margin>arb(1)/1000000:covered.update(range(lo,hi))
assert centers==set(range(385))
for i,lim in enumerate([1250,250,1250]):
    assert maxsecants[i]+8*symmetry/step[i]**2+arb(1)/1000<lim
print("maximum reduced-grid secants plus rotation errors",
      [float((x+8*symmetry/h**2).upper()) for x,h in zip(maxsecants,step)])
total=0
for lo,hi in [(288,312),(312,336),(336,360),(360,384),(382,384)]:
    text=(base/f"trilobe-67-refine-{lo}.log").read_text()
    assert re.search(r"theta cell "+str(hi-1)+r" ",text)
    passed=re.search(r"PASS native margin ([^ ]+) total refined (\d+)",text)
    assert passed and arb(passed.group(1))>0
    if lo<382:total+=int(passed.group(2))
    # The last two cells have a supplementary genuine unreduced stencil.
    covered.update(range(lo,min(382,hi) if lo==360 else hi))
assert covered==set(range(384))
native,_,_=cube["D"]["check_envelopes"](arb(121)/10**15)
print("152064000 coarse boxes, refined",total,"exact-sector terminal repeat passed.")
print("native divided pressure exceeds",float((arb(462)/10**6-native).lower()))
assert arb(462)/10**6-native>arb(46)/100000
