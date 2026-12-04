"""Validate the trial-independent constants on r=1+t*cos(3theta), k=8."""
from flint import acb, arb, ctx


def barrier():
    lower, upper = arb(87)/100, arb(113)/100
    speed = (upper**2+(arb(39)/100)**2).sqrt()
    beta = lower / (1+(arb(39)/100/lower)**2).sqrt()
    length = 2*arb.pi()*speed
    assert beta > arb(".79") and length < arb("7.52")
    P0 = 2*(arb(1)/2+8*upper)/beta*length.sqrt()
    P1 = (2*upper/beta+(upper/beta).sqrt())*length.sqrt()/lower
    assert P0 < 67 and P1 < 13
    H = acb((arb(1)/2).bessel_j(0),(arb(1)/2).bessel_y(0))
    Hp = acb((arb(1)/2).bessel_j(1),(arb(1)/2).bessel_y(1))
    assert abs(H)**2+abs(Hp)**2 < 4
    sigma=(1+(arb(39)/100/lower)**2).sqrt()
    delta=arb(1)/10
    assert sigma<arb("1.10") and delta*8/sigma>arb(1)/2
    lap=1/lower+arb("1.17")/lower**2
    Hface=delta-5*delta**2
    assert 10-lap-64*Hface>4
    M0=4*length+P0*length.sqrt()/2
    M1=P1*length.sqrt()/2
    radial=[(M0+1)/Hface+16,M1/Hface,1/(4*lower**2)]
    normal=[sigma*radial[0],sigma*radial[1]+1/lower,sigma*radial[2]]
    assert all(x<y for x,y in zip(radial,[2443,349,arb(".331")]))
    assert all(x<y for x,y in zip(normal,[2677,384,arb(".362")]))
    print("radial constants",*[x.str(8) for x in radial])
    print("normal constants",*[x.str(8) for x in normal])


def strip(theta_width,parameter_width):
    k=arb(8)
    half=arb(".06")
    eta=half*(1+parameter_width.cosh())*(3*theta_width).cosh()
    q=k*(1-eta)
    assert q>0
    start=2*(k*eta).exp()+2/(arb.pi()*q)
    B=[start,start]
    cutoff=112
    for n in range(1,cutoff+1):
        B.append(2*n*B[-1]/q+B[-2])
    radial_factor=1-half+half*parameter_width.cosh()
    value=arb(0)
    derivative=arb(0)
    for n in range(cutoff+1):
        den=abs(acb(k.bessel_j(n),k.bessel_y(n)))
        factor=radial_factor**n*(n*theta_width).exp()/den
        value=value.max(B[n]*factor)
        slope=B[1] if n==0 else (B[n-1]+B[n+1])/2
        derivative=derivative.max(k*slope*factor)
    print("strip",theta_width.str(4),parameter_width.str(4),
          "basis value",value.str(8),"radial derivative",derivative.str(8))
    return value,derivative


if __name__=="__main__":
    ctx.prec=120
    barrier()
    value,derivative=strip(arb(1)/2,arb(0))
    assert value<arb("4.03e44") and derivative<arb("6.30e46")
    value,derivative=strip(arb(0),arb(2))
    assert value<arb("9.48e27") and derivative<arb("1.49e30")
