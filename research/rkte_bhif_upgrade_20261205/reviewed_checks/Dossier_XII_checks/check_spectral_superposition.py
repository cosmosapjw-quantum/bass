"""L6. What the bolometric line of sight does not carry: the spectrum of a superposition of
blackbodies (dossier Volume XII, Section 8).

Thomson scattering mixes photons from directions with different temperatures. For a
temperature field T(e) = T0 (1 + Theta(e)) the mixed spectrum is
    <B(x; T)> = B(x; T0) + <Theta> G(x) + <Theta^2> [G(x) + Y(x)/2] + O(Theta^3),
G = x^4 e^x/(e^x-1)^2 (temperature shift), Y = G (x coth(x/2) - 4) (y-distortion), so a
second-order y = <Theta^2>/2 and a temperature shift <Theta> + <Theta^2> appear, while the
bolometric intensity is exactly <(1+Theta)^4>. Claims
 (a) the coefficients of G and Y fitted to the exact average are <Theta> + <Theta^2> and
     <Theta^2>/2 up to O(Theta^3);
 (b) the bolometric mean equals <(1+Theta)^4> to the accuracy of the frequency quadrature.
For an anisotropic background with Theta of order 0.1 the y-type error of a bolometric (Mode A
or H) prediction at fixed frequency is of order 5e-3; Mode B carries it exactly.
"""
import numpy as np

x = np.linspace(0.05, 15, 600)
G = x ** 4 * np.exp(x) / np.expm1(x) ** 2
Y = G * (x / np.tanh(x / 2) - 4)
B0 = x ** 3 / np.expm1(x)
rng = np.random.default_rng(11)
ok = True
for sig in (1e-3, 1e-2, 3e-2):
    th = sig * rng.standard_normal(20000)
    th -= th.mean()                                            # <Theta> = 0 exactly in the sample
    m2 = np.mean(th ** 2)
    avg = np.mean(x[None, :] ** 3 / np.expm1(x[None, :] / (1 + th[:, None])), axis=0)
    A = np.c_[G, Y]
    cG, cY = np.linalg.lstsq(A, avg - B0, rcond=None)[0]
    bol_exact = np.mean((1 + th) ** 4)
    xb = np.geomspace(1e-7, 90, 20000)                         # wide grid for the frequency integral
    avgb = np.mean(xb[None, :] ** 3 / np.expm1(xb[None, :] / (1 + th[::20, None])), axis=0)
    bol_num = np.trapezoid(avgb, xb) / (np.pi ** 4 / 15)
    bol_exact = np.mean((1 + th[::20]) ** 4)
    print(f"(a) sigma = {sig:.0e}: fitted (G, Y) = ({cG:.4e}, {cY:.4e}); predicted ({m2:.4e}, {m2 / 2:.4e}); "
          f"relative deviation ({abs(cG / m2 - 1):.1e}, {abs(cY / (m2 / 2) - 1):.1e})")
    print(f"(b) bolometric mean / <(1+Theta)^4> - 1 = {bol_num / bol_exact - 1:.1e}")
    ok &= abs(cG / m2 - 1) < 10 * sig + 1e-3 and abs(cY / (m2 / 2) - 1) < 10 * sig + 1e-3
    ok &= abs(bol_num / bol_exact - 1) < 1e-5
print("L6", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
