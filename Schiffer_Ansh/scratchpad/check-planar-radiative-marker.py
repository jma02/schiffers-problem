"""Nonlinear small-k total-field comparison for the asymmetric Laurent marker."""
import numpy as np


def solve(k, n=128, sign=1, three_points=False, parameters=None):
    a, c2 = (1.,sign*(.07+.04j)) if parameters is None else (parameters[0],parameters[1]+1j*parameters[2])
    c4 = sign*(-.017+.013j) if not three_points else 0j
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
    if three_points:
        senses = d*np.array([1,-1,1j],dtype=complex)
        return abs(np.exp(-1j*k*(senses.conj()[:,None]*z[None,:]).real)@charge/n)
    receivers = np.exp(-1j*k*(t.conj()[:,None]*z[None,:]).real)
    amplitudes = receivers@charge/n
    spin = np.mean(t**2*np.log(abs(amplitudes)))
    predicted = np.pi*a*a*c2*d.conjugate()/8
    return spin/k**3,predicted


if __name__ == "__main__":
    for k in [.16,.08,.04,.02,.01,.005]:
        plus, prediction = solve(k)
        minus, _ = solve(k,sign=-1)
        estimate = (plus-minus)/2
        relative = abs(estimate/prediction-1)
        print(f"k={k:.3f}  spin/k^3={estimate:.10f}  prediction={prediction:.10f}  relative error={relative:.5g}")
    assert relative < .03
    doubled,_ = solve(.02,256)
    coarse,_ = solve(.02,128)
    assert abs(doubled-coarse) < 3e-9
    for k in [.005,.002,.001,.0005]:
        amplitude = solve(k,three_points=True)
        L = np.log(2/k)-np.euler_gamma
        loga = L-np.sqrt((2*np.pi/amplitude[0])**2-(np.pi/2)**2)
        a = np.exp(loga)
        drift = k**2*a**2*(L-loga)
        h1,h2 = (np.log(amplitude[1:]/amplitude[0])+drift*np.array([2,1]))*4/(np.pi*k**3*a**2)
        cdbar3 = h1/2-1j*(h2+h1/2)
        c2 = cdbar3*np.exp(3j*.58)
        print(f"three individual magnitudes at k={k:.4g}: leading inverse a={a:.10f}, c2={c2:.7f}")
    # An actual nonlinear local inversion, using exclusively the three fixed readings.
    k = .1
    target = np.log(solve(k,192,three_points=True))
    parameters = np.array([1.02,.03,.02])
    def readings(p):
        return np.log(solve(k,96,three_points=True,parameters=p))
    for _ in range(5):
        current = readings(parameters)
        step = 1e-5*np.eye(3)
        jacobian = np.column_stack([(readings(parameters+h)-readings(parameters-h))/(2e-5) for h in step])
        parameters += np.linalg.solve(jacobian,target-current)
    print("nonlinear three-magnitude inverse at k=.1:",parameters)
    assert np.linalg.norm(parameters-[1,.07,.04]) < 1e-7
