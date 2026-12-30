#!/usr/bin/env python3
"""Numerical and symbolic controls for the paper on light. Units: mass of the hole = 1, kappa = 1/4.
Floating point, no error bounds: these are controls, no step of the proofs uses them.
Every test prints a CHECK line. The last line is RESULT ALL CHECKS PASSED, or the program ends with exit code 1."""
import sys, time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.special import lambertw
FAIL = []; t0 = time.time()
def result(name, ok, text):
    print("CHECK %-30s %s  %s" % (name, "passed" if ok else "FAILED", text), flush=True)
    if not ok: FAIL.append(name)
def x_of_r(r): return r + 2*np.log(r/2 - 1)
def r_of_x(x):
    x = np.asarray(x, float); big = x > 600
    w = np.where(big, 0., lambertw(np.exp(np.minimum(x, 600)/2 - 1)).real)
    return 2*(1 + w)
# ---------------------------------------------------------------- modes
# s = 0: light, potential f l(l+1)/r^2.  s = 1: scalar field, potential f (l(l+1)/r^2 + 2/r^3)
def regular(l, a, z, s=0, n=70):
    # h(r) with (f h')' - 2 i a h' - (lam/r^2 + 2 s/r^3) h = 0, h(2) = 1, as a power series in z = r - 2 (radius 2)
    # times r^3: r^2 z h'' + 2 r h' - 2 i a r^3 h' - (lam r + 2 s) h = 0, r = 2 + z
    lam = l*(l+1); c = [1.+0j]
    get = lambda k: c[k] if 0 <= k < len(c) else 0.
    for m in range(n):   # coefficient of z^m
        low = (4*m*(m-1)*get(m) + (m-1)*(m-2)*get(m-1)          # r^2 z h'': 4 z + 4 z^2 + z^3
               + 2*m*get(m)                                      # 2 r h' = 4 h' + 2 z h'
               - 2j*a*(12*m*get(m) + 6*(m-1)*get(m-1) + (m-2)*get(m-2))   # r^3 = 8 + 12 z + 6 z^2 + z^3
               - (2*lam + 2*s)*get(m) - lam*get(m-1))
        c.append(-low/((m+1)*(4*m + 4 - 16j*a)))
    c = np.array(c); k = np.arange(len(c))
    return np.sum(c*z**k), np.sum(k[1:]*c[1:]*z**(k[1:]-1))
def jost(l, a, r, s=0):
    # outgoing solution psi = e^{iax} sum c_n r^-n at large r: value and x-derivative
    lam = l*(l+1); c = [1.+0j]
    for n in range(1, 13):
        c.append(((n*(n-1) - lam)*c[n-1] - (2*(n-1)**2 - 2 + 2*s)*(c[n-2] if n > 1 else 0))/(2j*a*n))
    f = 1 - 2/r; x = x_of_r(r); e = np.exp(1j*a*x)
    S = sum(q*r**-n for n, q in enumerate(c)); dS = sum(-n*q*r**(-n-1) for n, q in enumerate(c))
    return e*S, e*(1j*a*S + f*dS)
def wave(l, a, x0, x1, y0, s=0, rtol=1e-10):
    lam = l*(l+1)
    def rhs(x, y):
        r = 2 + np.exp(y[4]); f = 1 - 2/r; q = f*(lam/r**2 + 2*s/r**3) - a*a
        return [y[2], y[3], q*y[0], q*y[1], 1/r]        # y[4] = ln(r-2), derivative f/(r-2) = 1/r
    ly = np.log(y0[2] - 2)
    o = solve_ivp(rhs, (x0, x1), [y0[0].real, y0[0].imag, y0[1].real, y0[1].imag, ly], method="DOP853", rtol=rtol, atol=1e-30)
    y = o.y[:, -1]
    return y[0] + 1j*y[1], y[2] + 1j*y[3], 2 + np.exp(y[4])
def gamma_A(l, a, s=0):
    """Method A. Start at the horizon with a wave that falls in, amplitude 1, integrate OUTWARDS. Gamma = 1/|A_in|^2: no difference of large numbers."""
    r0 = 2.5; h, dh = regular(l, a, r0 - 2, s); x0 = x_of_r(r0); f = 1 - 2/r0
    e = np.exp(-1j*a*x0); psi = e*h; dpsi = e*(-1j*a*h + f*dh)
    R = max(60., 40./a); psi, dpsi, R = wave(l, a, x0, x_of_r(R), (psi, dpsi, r0), s)
    o, do = jost(l, a, R, s); i, di = np.conj(o), np.conj(do); W = i*do - di*o   # Wronskian 2 i a
    Ain = (psi*do - dpsi*o)/W; Aout = (i*dpsi - di*psi)/W
    return 1/abs(Ain)**2, abs(abs(Ain)**2 - abs(Aout)**2 - 1)/abs(Ain)**2, abs(W/(2j*a) - 1)
def gamma_B(l, avec, h=0.02):
    """Method B. Start far outside with an outgoing wave, amplitude 1, go INWARDS with exact transfer matrices for a potential that is constant on small steps (a fixed grid, no adaptive solver)."""
    lam = l*(l+1); out = []
    for a in avec:
        R = max(60., 40./a); xb = x_of_r(R); xs = -45.
        psi, dpsi = jost(l, a, R)
        # steps grow far outside, where the potential is flat
        edges = [xb]; 
        while edges[-1] > xs: edges.append(edges[-1] - h*max(1., abs(edges[-1])/25))
        E = np.array(edges); mid = (E[1:] + E[:-1])/2; d = E[:-1] - E[1:]; r = r_of_x(mid); q = np.sqrt((lam*(1 - 2/r)/r**2 - a*a) + 0j)
        ch = np.cosh(q*d); sh = np.sinh(q*d)
        for k in range(len(d)):
            psi, dpsi = ch[k]*psi - sh[k]/q[k]*dpsi, -q[k]*sh[k]*psi + ch[k]*dpsi
        A = (psi + dpsi/(1j*a))/2           # amplitude of e^{iax} at the horizon
        out.append(1/abs(A)**2)
    return np.array(out)
# ---------------------------------------------------------------- 1. luminosity of light
def nodes(n):
    x, w = np.polynomial.legendre.leggauss(n); lo, hi = 0.005, 1.0
    b = np.array([0.0, .13, .25, .38, .55, 1.])*(hi - lo) + lo; X = []; Wt = []
    for p, q in zip(b[:-1], b[1:]): X += list((q-p)/2*x + (q+p)/2); Wt += list((q-p)/2*w)
    return np.array(X), np.array(Wt)
def rate(l, n, beta=8*np.pi, s=0, method="A"):
    X, Wt = nodes(n); err = 0.
    if method == "A":
        res = [gamma_A(l, a, s) for a in X]; G = np.array([q[0] for q in res]); err = max(q[1] for q in res)
    else: G = gamma_B(l, X)
    return 2*(2*l+1)/(2*np.pi)*np.sum(Wt*X*G/np.expm1(beta*X)), err
P8 = [rate(l, 8) for l in (1, 2, 3, 4)]; P6 = [rate(l, 6) for l in (1, 2, 3, 4)]; B = [rate(l, 6, method="B")[0] for l in (1, 2)]
tot = sum(p[0] for p in P8); dq = [abs(p[0] - q[0])/tot for p, q in zip(P8, P6)]; dm = [abs(b/p[0] - 1) for b, p in zip(B, P6)]
result("photon luminosity", abs(tot/3.364e-5 - 1) < 2e-3 and max(p[1] for p in P8) < 1e-7 and max(dq) < 1e-4 and max(dm) < 1e-4 and P8[3][0] < 1e-9,
       "l=1 %.3e, l=2 %.2e, l=3 %.1e, l=4 %.0e, sum %.3e; change with the grid, relative to the sum, %s, difference between the methods (l=1,2) %s, error of |A_in|^2-|A_out|^2=1 relative to |A_in|^2 at most %.0e; Page 1976: 17 percent of 2e-4 = 3.4e-5"
       % (P8[0][0], P8[1][0], P8[2][0], P8[3][0], tot, ["%.0e" % q for q in dq], ["%.0e" % q for q in dm], max(p[1] for p in P8)))
low = gamma_A(1, 0.003)[0]/(64/9*0.003**4)
result("low frequency, l=1", abs(low - 1) < 0.03, "Gamma_1/((64/9) a^4) = %.4f at a = 0.003 (static solution r^2/4 matched to the spherical Bessel function gives 1)" % low)
wt = rate(1, 6, beta=4*np.pi)[0]; ws = sum(rate(l, 6, s=1)[0] for l in (1, 2))
result("controls that must fail", abs(wt/tot - 1) > 0.5 and abs(ws/tot - 1) > 0.3, "temperature doubled: %.2e; potential of the scalar field instead of l(l+1)/r^2: %.2e" % (wt, ws))
print("time %.0f s" % (time.time() - t0), flush=True)
# ---------------------------------------------------------------- 2. the monotone quantity r^2 q = lam|h|^2 - r^2 f |h'|^2
rng = np.random.default_rng(1); worst = [9., 9., 0]; ctrl = 0; dmin = 9.
def path(l, a, r1, n=60):
    r0 = 2.05 if r1 > 2 else 1.95; h, dh = regular(l, a, r0 - 2); lam = l*(l+1)
    F = lambda r, y: [y[1], (-(2/r**2)*y[1] + 2j*a*y[1] + lam*y[0]/r**2)/(1 - 2/r)]
    o = solve_ivp(F, (r0, r1), [h, dh], t_eval=np.linspace(r0, r1, n), method="DOP853", rtol=1e-10, atol=1e-12)
    return o.t, o.y[0], lam*abs(o.y[0])**2 - o.t**2*(1 - 2/o.t)*abs(o.y[1])**2
for _ in range(60):
    l = int(rng.integers(1, 9)); a = float(rng.uniform(-2, 2))
    r, h, q = path(l, a, 3.); dmin = min(dmin, np.min(np.diff(q))/q[-1]); worst[0] = min(worst[0], np.min(abs(h)))
    r, h, q = path(l, a, 1.0); dmin = min(dmin, -np.max(np.diff(q))/abs(q[0])); worst[2] = max(worst[2], np.max(abs(h)))
    r, h, q = path(l, a, 6.); m = r > 3; ctrl += np.max(np.diff(q[m])) < 0
result("monotone quantity", dmin > -1e-8 and worst[0] > 1 - 1e-9 and worst[2] < 1 + 1e-9 and ctrl == 60,
       "60 random (l, a): |h| >= |h(2)| on 2<r<3 (smallest ratio %.6f), |h| <= |h(2)| on 1<r<2 (largest %.6f); control: outside r = 3 the quantity decreases in %d of 60 cases" % (worst[0], worst[2], ctrl))
# ---------------------------------------------------------------- 3. what falls in through r = rho in Unruh's state (thermal part)
def infall(rho):
    fin = fout = 0.
    for l in (1, 2):
        X, Wt = nodes(6)
        for a, w in zip(X, Wt):
            R = max(400., 60./a); o, do = jost(l, a, R); p, dp, rr = wave(l, a, x_of_r(R), x_of_r(rho), (o, do, R), rtol=1e-11)
            al = abs((-1j*a*p - dp)/2)**2; be = abs((-1j*a*p + dp)/2)**2
            p, dp, rr = wave(l, a, x_of_r(rho), -40., (p, dp, rr)); A = (p + dp/(1j*a))/2
            k = 2*(2*l+1)/(2*np.pi)*w/a/np.expm1(8*np.pi*a)/abs(A)**2; fin += k*be; fout += k*al
    return fin, fout
r1, r2 = infall(25.), infall(100.)
result("infall in Unruh's state", abs((r2[1] - r2[0])/tot - 1) < 5e-3 and 150 < r1[0]/r2[0] < 300,
       "thermal part, l<=2: F_in/F_out = %.0e at rho=25, %.0e at rho=100 (ratio of F_in %.0f, 256 for a law rho^-4); F_out-F_in = %.3e" % (r1[0]/r1[1], r2[0]/r2[1], r1[0]/r2[0], r2[1] - r2[0]))
# ---------------------------------------------------------------- 4. one-forms on the sphere as functions on SO(3)
ok = True; bad = 0
for l in range(0, 7):
    m = np.arange(-l, l+1); up = np.diag(np.sqrt(l*(l+1) - m[:-1]*(m[:-1]+1.)), -1); L1 = (up + up.T)/2; L2 = (up - up.T)/2j; L3 = np.diag(m)
    H = L1@L1 + L2@L2 + L3@L3/2 + np.eye(2*l+1)/2; ev = H.diagonal().real; off = abs(H - np.diag(H.diagonal())).max()
    for k, e in zip(m, ev):
        if abs(k) == 1: ok &= abs(e - l*(l+1)) < 1e-12 and off < 1e-12
        else: bad += abs(e - l*(l+1)) < 1e-12
result("weight one on SO(3)", ok and bad == 0, "L1^2+L2^2+L3^2/2+1/2 = l(l+1) on weight +-1, l = 1..6; control: false for every other weight")
# ---------------------------------------------------------------- 5. Maxwell's equations on -C du dv + r^2 dOmega^2, C and r arbitrary functions of (u,v)
u, v, th, ph = X4 = sp.symbols("u v theta phi", positive=True)
C = sp.Function("C")(u, v); r = sp.Function("r")(u, v); p = sp.Function("p")(u, v)
def maxwell(l, kind, extra=0):
    Y = sp.legendre(l, sp.cos(th)); lam = sp.Integer(l*(l+1)); D = sp.diff(Y, th); F = sp.zeros(4)
    if kind == "even": F[0, 2] = sp.diff(p, u)*D; F[1, 2] = -sp.diff(p, v)*D; F[0, 1] = -lam*C*p*Y/(2*r**2)
    else: F[0, 3] = sp.diff(p, u)*sp.sin(th)*D; F[1, 3] = sp.diff(p, v)*sp.sin(th)*D; F[2, 3] = -lam*p*Y*sp.sin(th)
    F = F - F.T; g = sp.Matrix([[0, -C/2, 0, 0], [-C/2, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]]); gi = g.inv(); vol = C*r**2*sp.sin(th)/2
    eq = -(lam*C/(4*r**2) + extra)*p                      # the wave equation: p_uv = eq
    use = lambda e: sp.simplify(sp.expand(e.subs(sp.Derivative(p, u, v), eq).doit()))
    dF = [use(sp.diff(F[j, k], X4[i]) + sp.diff(F[k, i], X4[j]) + sp.diff(F[i, j], X4[k])) for i, j, k in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))]
    Fu = gi*F*gi.T; dsF = [use(sum(sp.diff(vol*Fu[i, j], X4[i]) for i in range(4))) for j in range(4)]
    F2 = sum(F[i, j]*Fu[i, j] for i in range(4) for j in range(4)); T = (F*gi*F.T - g*F2/4)
    I = lambda e: sp.simplify(sp.integrate(sp.simplify(e*r**2*sp.sin(th)), (th, 0, sp.pi)))
    N = lam*sp.integrate(Y**2*sp.sin(th), (th, 0, sp.pi))
    tens = [sp.simplify(I(T[0, 0]) - N*sp.diff(p, u)**2), sp.simplify(I(T[1, 1]) - N*sp.diff(p, v)**2), sp.simplify(I(T[0, 1]) - N*lam*C*p**2/(4*r**2))]
    return all(q == 0 for q in dF + dsF), all(q == 0 for q in tens)
good = [maxwell(l, k) for l in (1, 2) for k in ("even", "odd")]; wrong = [maxwell(1, k, sp.diff(r, u, v)/r)[0] for k in ("even", "odd")]
result("reduction of Maxwell", all(a and b for a, b in good) and not any(wrong), "l = 1, 2, both parities, symbolic: field equations and the three components of T as squares; control: with the term r_uv/r of the scalar field false")
# ---------------------------------------------------------------- 6. the trace of the equation
def ricci(g):
    gi = g.inv(); R4 = range(4)
    G = [[[sum(gi[i, m]*(sp.diff(g[m, j], X4[k]) + sp.diff(g[m, k], X4[j]) - sp.diff(g[j, k], X4[m])) for m in R4)/2 for k in R4] for j in R4] for i in R4]
    Ric = sp.Matrix(4, 4, lambda j, k: sum(sp.diff(G[i][j][k], X4[i]) - sp.diff(G[i][j][i], X4[k]) + sum(G[i][i][m]*G[m][j][k] - G[i][k][m]*G[m][j][i] for m in R4) for i in R4))
    return sp.simplify(sum(gi[i, j]*Ric[i, j] for i in R4 for j in R4))
R = ricci(sp.Matrix([[0, -C/2, 0, 0], [-C/2, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]]))
form = 4*sp.diff(sp.log(C), u, v)/C + 16*sp.diff(r, u, v)/(r*C) + 8*sp.diff(r, u)*sp.diff(r, v)/(C*r**2) + 2/r**2
a1, a2, S, Q, K = sp.symbols("a1 a2 S Q K")   # S = R^2, Q = Ric^2, K = Riem^2;  C^2 = K - 2Q + S/3
sol = sp.solve(sp.Poly(a1*(K - 2*Q + S/3) + a2*(Q - S/3) - (-sp.Rational(5, 72)*S + sp.Rational(11, 45)*Q - sp.Rational(13, 360)*K), S, Q, K).coeffs(), [a1, a2], dict=True)
result("trace of the equation", sp.simplify(R - form) == 0 and len(sol) == 1, "scalar curvature of -C du dv + r^2 dOmega^2, exact; anomaly of light = a1 C^2 + a2 (Ric^2 - R^2/3) + a3 Box R with 8 pi^2 a1 = %s, 8 pi^2 a2 = %s" % (sol[0][a1], sol[0][a2]))
print("time %.0f s" % (time.time() - t0))
print("RESULT ALL CHECKS PASSED" if not FAIL else "FAILED: " + ", ".join(FAIL)); sys.exit(1 if FAIL else 0)
