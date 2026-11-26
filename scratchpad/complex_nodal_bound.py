"""Spot-check of the Hankel bound used in Theorem 3 of complex-nodal-curves.md:
|H_n(z)| <= sqrt(2/(pi|z|)) e^{-Im z} 2^{n-1/2} [1 + 2^{2n-1}(n-1)!/(sqrt(pi)(2|z|)^{n-1/2})], n>=1,
|H_0(z)| <= sqrt(2/(pi|z|)) e^{-Im z} / sqrt(min(1,cos arg z)),  |arg z| < pi/2.
Run: python -I complex_nodal_bound.py"""
import mpmath as mp
mp.mp.dps = 40
worst = 0
for rho in [0.3, 1, 3, 10, 40]:
    for th in [-1.5, -1.0, -0.3, 0, 0.5, 1.2, 1.55]:
        z = rho * mp.exp(1j * th)
        for n in range(0, 40):
            h = abs(mp.hankel1(n, z))
            base = mp.sqrt(2 / (mp.pi * rho)) * mp.exp(-mp.im(z))
            if n == 0:
                b = base / mp.sqrt(min(1, mp.cos(th)))
            else:
                b = base * 2 ** (n - 0.5) * (1 + 2 ** (2 * n - 1) * mp.factorial(n - 1) / (mp.sqrt(mp.pi) * (2 * rho) ** (n - 0.5)))
            worst = max(worst, h / b)
print("max |H_n|/bound over grid (must be <= 1):", mp.nstr(worst, 6))
