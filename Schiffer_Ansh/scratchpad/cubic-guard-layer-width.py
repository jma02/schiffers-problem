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
    min_radius=min_sample-v.pi*speed/2048
    assert min_radius>v.arb("1.6")
    width=(v.arb("2.7")-v.arb("1.6"))/6
    eigen=(v.pi/width)**2-1/(4*v.arb("1.6")**2)
    assert eigen>293
    print("minimum wall radius >",float(min_radius.lower()),"band eigenvalue >",float(eigen.lower()))


if __name__=="__main__":
    main()
