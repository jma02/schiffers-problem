"""Fourier enclosures for the rotating shape form at epsilon=.01."""

from math import factorial

from counterexample_exponential_end_access import BOX, C, iv, num, q_coeffs


def product(a, b):
    terms = {}
    for m, x in a.items():
        for n, y in b.items():
            terms[m+n] = terms.get(m+n, 0) + x*y
    return terms


def support(a):
    return {m: x/(1-m*m) for m, x in a.items() if abs(m) != 1}


def sqrt(x):
    return iv.sqrt(x)


def symmetric_norm(xx, xy, yy):
    return abs((xx+yy)/2) + sqrt(((xx-yy)/2)**2+xy**2)


def main():
    q = q_coeffs()
    norm_q = num(".192")
    rho = {0: C(1)}
    term = {0: C(1)}
    for i in range(1, 9):
        term = product(term, q)
        for m, x in term.items():
            rho[m] = rho.get(m, 0) + x/factorial(i)
    tail = iv.exp(norm_q)*norm_q**9/factorial(9)
    # D = rho * L(rho*g), L omits +/-1. Its Wiener error is bounded
    # uniformly for the four unit control directions, each of norm <=3.
    error = 3*tail*(2*iv.exp(norm_q)+tail)
    assert error < num("3e-11")
    functions = []
    errors = []
    for j, amp, sine, target in [
        (2, -3, False, (".16", "0", "-.16")),
        (2, -3, True, ("0", ".16", "0")),
        (1, 1, False, ("0", "0", "0")),
        (1, 1, True, ("0", "0", "0")),
    ]:
        coeff = C(0, -num(amp)/2) if sine else C(num(amp)/2)
        g = {j: coeff, -j: C(coeff.real, -coeff.imag)}
        D = product(rho, support(product(rho, g)))
        functions.append(D)
        zero = D[0].real + BOX * error
        two = D[2] + C(BOX * error, BOX * error)
        xx, xy, yy = map(num, target)
        Mxx = num(".32")*(zero+two.real)
        Mxy = -num(".32")*two.imag
        Myy = num(".32")*(zero-two.real)
        errors.append(symmetric_norm(Mxx-xx, Mxy-xy, Myy-yy).b)

    def gram(i,j):
        x, y = functions[i], functions[j]
        result = sum((a*C(y[n].real,-y[n].imag)).real for n,a in x.items() if n in y)
        # Each exact factor has Wiener norm <= 3 exp(2*.192).
        return result + BOX*error*(6*iv.exp(2*norm_q)+error)

    def pair_norm(i):
        return sqrt(max(gram(i,i).b, gram(i+1,i+1).b) + abs(gram(i,i+1)).b)

    L2 = pair_norm(0) + num(".216")*pair_norm(2)
    model = sqrt(errors[0]**2+errors[1]**2)+num(".216")*sqrt(errors[2]**2+errors[3]**2)
    assert L2 < num(".829") and model < num(".027")
    print("Normalized L2 norm of the combined support/curvature weight <", float(L2.b))
    print("Operator error of disk-gradient model from the rotating matrix <", float(model.b))


if __name__ == "__main__":
    main()
