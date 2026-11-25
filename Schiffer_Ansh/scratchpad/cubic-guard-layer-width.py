"""Certify that five interior radial guard loops suffice on the k=16 oval."""
import importlib.util
from pathlib import Path

here=Path(__file__).resolve().parent
module="certify-cubic-exterior-network.py"
path=next(p for p in (here/module,here/".worktrees"/"audit"/module) if p.is_file())
spec=importlib.util.spec_from_file_location("verified",path)
v=importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


def main():
    nodes=v.angular_nodes(2048)
    min_sample=min(abs(v.wall(u)).lower() for u in nodes)
    speed=2+v.arb(".32")+2*v.arb(".16")+3*v.arb(".045")
    acc=2+v.arb(".32")+4*v.arb(".16")+9*v.arb(".045")
    jerk=2+v.arb(".32")+8*v.arb(".16")+27*v.arb(".045")
    a,b,c=v.a
    halfcell=v.pi/2048
    support=v.arb(10)
    curvature=v.arb(10)
    for u in nodes:
        z=v.wall(u)
        dz=v.ii*(2*u-a/u-2*b/u**2-3*c/u**3)
        ddz=-2*u-a/u-4*b/u**2-9*c/u**3
        h=((z.conjugate()*dz).imag-v.arb("2.525")*acc*halfcell)/(abs(dz)+acc*halfcell)
        support=support.min(h)
        curvature=curvature.min((dz.conjugate()*ddz).imag-speed*jerk*halfcell)
    assert support>v.arb("1.5") and curvature>2
    print("minimum support >",float(support.lower()),"curvature numerator >",float(curvature.lower()))
    min_radius=min_sample-v.pi*speed/2048
    assert min_radius>v.arb("1.6")
    width=(v.arb("2.7")-v.arb("1.6"))/6
    eigen=(v.pi/width)**2-1/(4*v.arb("1.6")**2)
    assert eigen>293
    print("minimum wall radius >",float(min_radius.lower()),"band eigenvalue >",float(eigen.lower()))


if __name__=="__main__":
    main()
