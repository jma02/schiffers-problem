"""Outward-rounded constants for the one-sided planar wall-trace test."""

from flint import arb, ctx


def a(value):
    return arb(str(value))


def main():
    ctx.prec = 150
    k = a(2000)
    grad_eta = a('1.5') / a('.08') + a('1.5') / a('.17')
    lap_eta = (6 / a('.08') ** 2 + 6 / a('.17') ** 2
               + a('1.5') / (a('1.03') * a('.17'))
               + 2 * (a('1.5') / a('.08')) * (a('1.5') / a('.17')))
    assert grad_eta < 28 and lap_eta < 1500
    source_load = (5 * arb.pi()).sqrt() * (3 + a('6.75') / k)
    multiplier = 2 * (25 + (5 + a('.5') / k) ** 2).sqrt()
    native_energy = source_load * multiplier + a('1.2') * arb.pi().sqrt()
    assert native_energy < 228
    source = a('1.2') * arb.pi().sqrt() * 228 * (56 + 1500 / k)
    assert source < 35000

    slope = a('.59') / (1 - a('.59') ** 2).sqrt()
    assert slope < a('.732')
    re_distance = (a('.05') ** 2 - (a('.732') * a('.05')) ** 2).sqrt()
    assert re_distance > a('.034')
    decay = min((1 - a('.732')) * a('.05') - a('1.5') * a('.05') ** 2,
                a('1.5') * (a('.095') ** 2 - a('.05') ** 2))
    assert decay >= a('.00964')
    wave = (2 / arb.pi()).sqrt() / 4
    wall_mass = 2 * (-a(1)).exp() / a('1.5').sqrt()
    assert wave < a('.2') and wall_mass > a('.60')
    analytic = (a('.29') * wave / (a('.034').sqrt() * a('.60'))
                * 35000 * k * (-a('.00964') * k).exp())
    assert analytic < a('.16')
    gradient = wave / a('.05').sqrt() * (1 + 1 / (2 * k * a('.05')))
    wall_replacement = 35000 * 2 * a('1e-6') * gradient
    assert wall_replacement < a('.064')

    # The separate large-k bound only uses convexity, secants and one BV integration.
    rough = a('.001')
    min_circle = (1 - a('.62') ** 2).sqrt()
    radial_error = rough * (2 + rough) / (
        min_circle + ((1 - rough) ** 2 - a('.62') ** 2).sqrt())
    assert radial_error < a('.0013')
    assert a('.62') / min_circle + 2 * radial_error / a('.05') < a('.86')
    assert a('.4') - 2 * radial_error / a('.05') > 0
    speed = (1 + a('.86') ** 2).sqrt()
    variation = speed ** 2 * a('.12') / a('.10') + a('.86')
    amplitude = wave / a('.10').sqrt()
    amplitude_var = wave * speed * a('.12') / (2 * a('.10') ** a('1.5'))
    bv = (((2 * amplitude + amplitude_var) / a('.14')
           + amplitude * variation / a('.14') ** 2) / a('.12') * 35000)
    assert bv < a('3.3e7')
    print('Volume-source factor at k>=2000', source)
    print('Gaussian term at k=2000', analytic)
    print('Wall replacement term', wall_replacement)
    print('BV numerator for uniform rough walls', bv)
    print('At k=5e15', bv / a('5e15').sqrt())

    # Additional near-grazing probes and a fixed inball for a tighter host squeeze.
    small_delta = a('1e-6')
    min_r = 1-small_delta
    assert (min_r**2-a('.018')**2).sqrt()-a('.99961') > a('.00022')
    step = a('.003')
    height_err = small_delta*(2+small_delta)/(
        (min_r**2-a('.021')**2).sqrt() + (1-a('.021')**2).sqrt())
    assert a('.003') - 2*height_err/step > a('.002')
    assert a('.021')/(1-a('.021')**2).sqrt() + 2*height_err/step < a('.023')
    cutoff_g = a('1.5')/a('.0001') + a('1.5')/a('.17')
    cutoff_l = (6/a('.0001')**2 + 6/a('.17')**2 + a('1.5')/(a('1.03')*a('.17'))
                + 2*(a('1.5')/a('.0001'))*(a('1.5')/a('.17')))
    src_grazing = a('1.2')*arb.pi().sqrt()*228*(2*cutoff_g+cutoff_l/a('1e6'))
    assert src_grazing < a('1.5e7')
    rho, interval = a('.00022'), a('.012')
    speed_g = (1+a('.023')**2).sqrt()
    var_g = speed_g**2*interval/rho + a('.023')
    phase_lower = a('.002')*rho/a('2.21')
    assert phase_lower > a('1.9e-7')
    amp_g = wave / rho.sqrt()
    avar_g = wave * speed_g * interval / (2*rho**a('1.5'))
    grazing = a('1.5e7')/interval*((2*amp_g+avar_g)/phase_lower
                                      + amp_g*var_g/phase_lower**2)
    assert grazing < a('3e25')
    assert ((a('1.0001')**2-a('.9995')**2)+a('.0005')**2).sqrt() < a('.035')
    assert 1-a('.114')/a('.25')*(1+a('1.0001')) > a('.057')
    print('Near-grazing BV numerator for the fixed inball', grazing)


if __name__ == '__main__':
    main()
