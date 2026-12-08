"""Exact cone transfer for a mixed five-mode enclosure."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
from fractions import Fraction as F
from importlib import import_module
from io import StringIO
from itertools import combinations
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
old = import_module("327-enclosure-replay")
wall = old.trial.wall
MID, HIGH = F(947,400), F(296,125)
FINE, RELAXED, PRIOR = F(4105,4096),F(513,512),F(33,32)
SCALES = (RELAXED, RELAXED, RELAXED, F(129,128), RELAXED, RELAXED, RELAXED)
BASE = tuple(tuple(map(F,row)) for row in wall.FACETS)
MIXED = tuple((u,v,c*s) for (u,v,c),s in zip(BASE,SCALES))
OUTER = tuple((u,sign*v,c*PRIOR) for u,v,c in BASE
              for sign in ((1,-1) if v else (1,)))
PAD = F(1,2**20)


def cone(rows,j):
    u,v,c=rows[j]
    return [(c*x-b*u,c*y-b*v,F(0)) for i,(x,y,b) in enumerate(rows) if i!=j]


def physical_region(i,j):
    # Upper normals suffice at y >= 0. The finite prior makes this set bounded.
    u,v,c=MIXED[j]
    return [*OUTER,(0,-1,F(0)),*cone(BASE,i),*cone(MIXED,j),(-u,-v,-c)]


def vertices(rows):
    result=set()
    for (a,b,c),(p,q,r) in combinations(rows,2):
        det=a*q-b*p
        if not det:continue
        x,y=(c*q-b*r)/det,(a*r-c*p)/det
        if all(ux*x+uy*y <= h for ux,uy,h in rows):
            result.add((x,y))
    return result


def transitions():
    return [(i,j) for j in range(len(BASE)) if SCALES[j]<PRIOR
            for i in range(len(BASE)) if SCALES[i]>SCALES[j] and vertices(physical_region(i,j))]


def applicable_records(radius):
    tasks = wall.panels()
    records = []
    for row in old.records():
        native, height, panel = row[:3]
        level, face = tasks[panel][:2]
        limit = SCALES[face] if level >= 2 else max(old.allowed_scales)
        if native >= radius and height <= limit:
            records.append(row)
    return records


def unrecorded_eighths(radius):
    records=applicable_records(radius)
    remaining={}
    for panel in range(len(wall.panels())):
        eighths=set()
        for _,_,p,strip,parts,*_ in records:
            if p==panel:
                eighths.update(range(8*strip//parts,8*(strip+1)//parts))
        gap=set(range(8))-eighths
        if gap:
            remaining[panel]=gap
    return remaining


def checked_float(x):
    value=float(x)
    assert F(value)==x
    return value


def support(task):
    radius,i,j=task
    wall.RADIUS=wall.previous.RADIUS=radius
    wall.previous.configure(True)
    facet=tuple(map(checked_float,MIXED[j]))
    # Closed geometric conditions must survive strict interval guard predicates.
    rows=physical_region(i,j)[:-1]
    if i==j:
        assert i==3 and wall.panels()[85]==(3,3,2,3)
        # The central half of original panel 85. The reverse facet inequality
        # is redundant with the contact threshold; retain it for exact replay.
        rows=physical_region(i,j)+[(-1,0,-F(9,4)),(1,0,F(11,4))]
    guards=[tuple(map(checked_float,(u,v,c+PAD))) for u,v,c in rows]
    with redirect_stdout(StringIO()) as out:
        wall.previous.base.proof.certify_support(radius,facet,guards,max_depth=18)
    levels=re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved",out.getvalue())
    assert levels and levels[-1][2]=="0"
    return sum(int(v[1]) for v in levels),int(levels[-1][0])


def verify_spectrum():
    assert all(h*h>HIGH**2*(u*u+v*v) for u,v,h in MIXED)
    counts=wall.spectrum.count(MIXED,F(1,30),F(1))
    assert counts==([3,2],50822)
    print("Mixed polygon: [3,2] at mesh 1/30 on 50,822 upper cells.",flush=True)


def verify_prior_guards():
    wall.RADIUS = wall.previous.RADIUS = HIGH
    old.trial.check_guards()


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--from-scratch",action="store_true",
                        help="also recompute the enclosing disk guards and all applicable panel records")
    parser.add_argument("--spectrum",action="store_true",help="only check the five-mode count")
    parser.add_argument("--geometry",action="store_true",help="only check the cone transitions and record coverage")
    args=parser.parse_args()
    if args.jobs<1:parser.error("--jobs must be positive")
    if args.spectrum:
        verify_spectrum()
        sys.exit()
    pairs=transitions()
    assert pairs==[(3,1),(3,2)]
    missing=unrecorded_eighths(MID)
    assert set(missing)<={85} and missing.get(85,set())<=set(range(2,6))
    assert all(wall.panels()[panel][0] >= 2 for panel in unrecorded_eighths(HIGH))
    print("Only possible missing original-cone eighths:",missing,flush=True)
    print("All new cone transitions:",pairs,flush=True)
    if args.geometry:sys.exit()
    wall.previous.base.proof.w.wall.verify_constants()
    expected={(HIGH,3,1):(243,5),(HIGH,3,2):(2376,8),(MID,3,3):(263,7)}
    with ProcessPoolExecutor(args.jobs if args.from_scratch else min(4,args.jobs)) as pool:
        spectrum=pool.submit(verify_spectrum)
        futures={pool.submit(support,task):task for task in expected}
        if args.from_scratch:
            guards=pool.submit(verify_prior_guards)
            inherited=[pool.submit(old.replay,row) for row in applicable_records(MID)]
        for job in as_completed(futures):
            task=futures[job]
            counts=job.result()
            assert counts==expected[task],(task,counts)
            print(f"PASS {task[0]}, cone {task[1]} to {task[2]}: {counts[0]} boxes, depth {counts[1]}.",flush=True)
        spectrum.result()
        if args.from_scratch:
            guards.result()
            total=sum(job.result() for job in as_completed(inherited))
            print(f"Recomputed {len(inherited)} inherited panel records on {total} boxes.",flush=True)
    print("At most two one-wave candidates at true radius 947/400.",flush=True)
