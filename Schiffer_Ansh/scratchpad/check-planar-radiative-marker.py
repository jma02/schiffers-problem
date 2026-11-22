"""Nonlinear small-k total-field comparison for the asymmetric Laurent marker."""
import numpy as np


def measured_second_spin(k, n=128, sign=1):
    a = 1.0
    c2, c4 = sign*(.07+.04j), sign*(-.017+.013j)
    d = np.exp(.58j)
    theta = 2*np.pi*np.arange(n)/n
    t = np.exp(1j*theta)
    z = a*t+c2*t**-2+c4*t**-4
    speed = abs(a*t-2*c2*t**-2-4*c4*t**-4)
    chord = abs(t[:,None]-t[None,:])
    distance = abs(z[:,None]-z[None,:])
    np.fill_diagonal(chord,1.)
    distortion = distance/chord
    np.fill_diagonal(distortion,speed)
    z2 = (k*distance/2)**2
    term = np.ones_like(z2)
    j0 = term.copy()
    remainder = np.zeros_like(z2)
    harmonic = 0.
    for j in range(1,13):
        term *= -z2/j**2
        harmonic += 1/j
        j0 += term
        remainder += harmonic*term
    smooth = (-(np.log(k/2)+np.euler_gamma+np.log(distortion))*j0 + remainder)/(2*np.pi)+.25j*j0
    modes = np.abs(np.fft.fftfreq(n)*n)
    multipliers = np.zeros(n)
    multipliers[1:] = 1/(4*np.pi*modes[1:])
    singular = np.fft.ifft(multipliers).real
    distance_index = np.arange(n)[:,None]-np.arange(n)[None,:]
    system = singular[distance_index]*j0+smooth/n
    incident = np.exp(1j*k*(np.conj(d)*z).real)
    charge = np.linalg.solve(system,incident)
    receivers = np.exp(-1j*k*(t.conj()[:,None]*z[None,:]).real)
    amplitudes = receivers@charge/n
    spin = np.mean(t**2*np.log(abs(amplitudes)))
    predicted = np.pi*a*a*c2*d.conjugate()/8
    return spin/k**3,predicted


if __name__ == "__main__":
    for k in [.16,.08,.04,.02,.01,.005]:
        plus, prediction = measured_second_spin(k)
        minus, _ = measured_second_spin(k,sign=-1)
        estimate = (plus-minus)/2
        relative = abs(estimate/prediction-1)
        print(f"k={k:.3f}  spin/k^3={estimate:.10f}  prediction={prediction:.10f}  relative error={relative:.5g}")
    assert relative < .03
    doubled,_ = measured_second_spin(.02,256)
    coarse,_ = measured_second_spin(.02,128)
    assert abs(doubled-coarse) < 3e-9
