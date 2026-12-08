"""Exact symbolic checks of the algebraic identities in Z. He, 'An algebraic enumeration of
201-avoiding ascent sequences' (Zenodo 10.5281/zenodo.24668628, v1.0, 2026-11-30).
Equation numbers refer to that preprint. Notation as there: u marks the slack s, v marks the
number k of active labels below the maximum, z marks length."""
import sympy as sp

z, u, v, lam = sp.symbols('z u v lambda')
A, B, H, G = sp.symbols('A B H G')
a = 1 - z
d = z**2 - 3*z + 1
h = z**2 - z + 1
q = 1/a
results = []

def check(name, expr):
    ok = sp.simplify(sp.together(expr)) == 0
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}")
    assert ok, name

def zero_mod_K(name, expr, K):
    """expr (rational in u, v, z) vanishes on K(u,v) = 0: numerator is divisible by K as a polynomial in u."""
    num = sp.numer(sp.together(expr))
    rem = sp.rem(sp.Poly(sp.expand(num), u), sp.Poly(sp.expand(K), u))
    ok = sp.simplify(rem.as_expr()) == 0
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}")
    assert ok, name

# (2), (3): B = zv/(1-v) (H - T), A = z + zA + zuB + zv/(u-v) (uT - vG), with T = A + B
T = sp.Symbol('T')
eq2 = B - z*v/(1 - v)*(H - T)
eq3 = A - (z + z*A + z*u*B + z*v/(u - v)*(u*T - v*G))
sol = sp.solve([eq2.subs(A, T - B), eq3.subs(A, T - B)], [T, B], dict=True)[0]
Tsol = sol[T]
K = a*(1 - v)*(u - v) + z*v*(u - v)*(a + z*u) - z*u*v*(1 - v)
rhs4 = z*(1 - v)*(u - v) + z*v*(u - v)*(a + z*u)*H - z*v**2*(1 - v)*G
check("(4): eliminating A, B from (2), (3) gives K T = RHS of (4)", K*Tsol - rhs4)

# separation identity before (5)
check("identity (u-v)(a+zu)(av-1) - z u^2 (v-1) = -K", (u - v)*(a + z*u)*(a*v - 1) - z*u**2*(v - 1) + K)

# (5): on K = 0, RHS(4) * (av-1)/(zv(1-v)) equals  (au + 1 - av - u/v) - (z u^2 H + v(av-1) G)
zero_mod_K("(5): z u^2 H + v(av-1) G = au + 1 - av - u/v on K = 0 (given RHS(4) = 0)",
           rhs4*(a*v - 1)/(z*v*(1 - v)) - ((a*u + 1 - a*v - u/v) - (z*u**2*H + v*(a*v - 1)*G)), K)

# u/v = f(u) + g(v) on K = 0
f = a/(z**2*u**2) - d/(z**2*u)
g = -a/(z**2*v**2) + h/(z**2*v) + 1/(a*v - 1) - a/z
zero_mod_K("separation u/v = f(u) + g(v) on K = 0", u/v - f - g, K)

# I(u) = J(v) on K = 0, given (5)
I = z*u**2*H - a*u + f
J = 1 - a*v - g - v*(a*v - 1)*G
Hsol = sp.solve(sp.Eq(z*u**2*H + v*(a*v - 1)*G, a*u + 1 - a*v - u/v), H)[0]
zero_mod_K("I(u) = J(v) on K = 0 (using (5))", (I - J).subs(H, Hsol), K)

# (6), (7): I0(u) = J0(v) on K = 0
I0 = z**3*u**2/a - z*h*u/a + a/(z*u**2) - d/(z*u) + a**3/(z*(a + z*u)**2) - a*h/(z*(a + z*u)) - 1/(u - 1)
J0 = z*a*v**2 + (z**2 - z - 1)*v + a/(z*v**2) - h/(z*v) + z/(a*(v - 1)**2) - d/(a*(v - 1)) - z/(a*v - 1) + 1
zero_mod_K("(6)=(7): I0(u) = J0(v) on K = 0", I0 - J0, K)

# kernel specialisations used in Section 3
check("K(u,v) at z = 0 is (1-v)(u-v)", K.subs(z, 0) - (1 - v)*(u - v))
check("K(u,1) = z(u-1)(a+zu)", K.subs(v, 1) - z*(u - 1)*(a + z*u))
check("K(1,v) = a(v-1)^2", K.subs(u, 1) - a*(v - 1)**2)

# (8): J(1) = 2/z + z - 2 + z G(1)   (G(1) = T(1,1))
check("(8): J(1) = 2/z + z - 2 + z G(1)", J.subs(v, 1) - (2/z + z - 2 + z*G))
# J'(1) in terms of G(1) = G, G'(1) = Gp
Gf = sp.Function('Gf')
Jfun = 1 - a*v - g - v*(a*v - 1)*Gf(v)
Jp1 = sp.diff(Jfun, v).subs(v, 1).doit()
Gp = sp.Symbol('Gp')
Jp1 = Jp1.subs(sp.Subs(sp.Derivative(Gf(v), v), v, 1), Gp).subs(sp.Derivative(Gf(v), v).subs(v, 1), Gp).subs(Gf(1), G)
check("J'(1) = z - (1-2z) G(1) + z G'(1)  [used in check.py]", Jp1 - (z - (1 - 2*z)*G + z*Gp))

# (9): D = J0 - zJ, its form, and its values
Dv = J0 - z*J
D9 = z*a*v**2 - v + z/(a*(v - 1)**2) - d/(a*(v - 1)) + z*v*(a*v - 1)*G
check("(9): J0(v) - zJ(v) = z a v^2 - v + z/(a(v-1)^2) - d/(a(v-1)) + z v (av-1) G(v)", Dv - D9)
G0 = z/a
check("(9) at v=0 with G(0) = z/a: D(0) = a", D9.subs(v, 0) - a)
G0p = sp.Symbol('G0p')
D9f = z*a*v**2 - v + z/(a*(v - 1)**2) - d/(a*(v - 1)) + z*v*(a*v - 1)*Gf(v)
Dp0 = sp.diff(D9f, v).subs(v, 0).doit()
Dp0 = Dp0.subs(sp.Subs(sp.Derivative(Gf(v), v), v, 0), G0p).subs(Gf(0), G0)
check("(9): D'(0) = 0 (G(0) = z/a; the G'(0) term has factor v(av-1))", Dp0)
check("(9): D(q) = a at q = 1/a", D9.subs(v, q) - a)
check("z + d = a^2 and 2z + d - z^2 = a and a - d = z(1 + a)", (z + d - a**2) + (2*z + d - z**2 - a)**2 + (a - d - z*(1 + a))**2)

# leading pole of P(v) = J(v) - J(1) at v = 0 is a/(z^2 v^2)
Pv = J - (2/z + z - 2 + z*Gf(1))
lead = sp.limit(sp.together((Pv*v**2).subs(Gf(v), G).subs(Gf(1), G)), v, 0)
check("leading coefficient of P(v) at v = 0 is a/z^2", lead - a/z**2)

# Section 4: final substitution
Q = z**6 - 235*z**5 + 1430*z**4 - 1695*z**3 + 270*z**2 + 229*z + 1
W = (z**12 + 510*z**11 - 14631*z**10 + 80090*z**9 - 218058*z**8 + 316290*z**7 - 253239*z**6
     + 131562*z**5 - 70998*z**4 + 37950*z**3 - 8955*z**2 - 522*z + 1)
Y = sp.Symbol('Y')
PGK = 4*(z - 1)**3*Y**3 - 3*(z - 1)*h*Q*Y + W
y1 = (z**4 + 26*z**3 - 45*z**2 + 18*z + 1)/(12*(z - 1)*z**3)
S1 = (z**4 - 10*z**3 + 27*z**2 - 18*z + 1)/(4*z*(z - 1))
C = -PGK.subs(Y, 2*z*(S1 - 3*lam))/(216*z*a)
check("S1/3 = 3a + z^2 y1", S1/3 - (3*a + z**2*y1))
F = sp.Symbol('F')
M = 3*a + z**2*F
Yd = 12*z**3*(F - y1)
check("M = z J(1) + a = 3a + z^2 F  (with G(1) = F - 1)", z*(2/z + z - 2 + z*(F - 1)) + a - M)
check("S1 - 2M = S1/3 - Y/(6z) with Y = 12 z^3 (F - y1)", (S1 - 2*M) - (S1/3 - Yd/(6*z)))
check("C(z, S1 - 2M) = -PGK(z, Y)/(216 z a)", C.subs(lam, S1 - 2*M) + PGK.subs(Y, Yd)/(216*z*a))
check("PGK(0, Y) = -(Y - 1)(2Y + 1)^2", PGK.subs(z, 0) + (Y - 1)*(2*Y + 1)**2)
check("d/dY PGK(0, Y) at Y = 1 is -9", sp.diff(PGK, Y).subs({z: 0, Y: 1}) + 9)
check("PGK has no Y^2 term", sp.expand(PGK).coeff(Y, 2))
check("y1 = -1/(12 z^3) + O(z^-2)", sp.limit(y1*z**3, z, 0) + sp.Rational(1, 12))

# (12): Disc_v(N0 - lam D0) = z^11 (z-1)^11 C^3
D0 = z*a*v**2*(v - 1)**2*(a*v - 1)
N0 = sp.cancel(D0*J0)
p = sp.Poly(sp.expand(N0 - lam*D0), v)
print("deg_v(N0 - lam D0) =", p.degree(), " leading coeff =", sp.factor(p.LC()))
disc = sp.discriminant(p.as_expr(), v)
check("(12): Disc_v(N0 - lam D0) = z^11 (z-1)^11 C(z,lam)^3", sp.expand(disc - z**11*(z - 1)**11*sp.cancel(C)**3))

# facts used in the review of Section 4 (He's proof leaves them implicit)
check("[lambda^3] C(z, lambda) = -4 z^2 a^2, so C has exact degree 3 in lambda",
      sp.Poly(sp.cancel(C*216*z*a), lam).coeff_monomial(lam**3)/(216*z*a) + 4*z**2*a**2)
tau, y = sp.symbols('tau y', positive=True)
J0t = sp.together(J0.subs({z: tau**2, v: 1 + tau*y}))
lead_J0 = sp.limit(sp.simplify(J0t*tau), tau, 0)
check("J0(1 + tau y) = tau^-1 (-y - 1/y) + O(1) with z = tau^2 (critical points y = +-1)", lead_J0 - (-y - 1/y))
S1t = sp.limit(sp.simplify(S1.subs(z, tau**2)*tau**2), tau, 0)
check("S1 = -(1/4) tau^-2 + O(tau^-1), so S1 - 2M differs from lambda_+- = -+2/tau + O(1)", S1t + sp.Rational(1, 4))

# numerical illustration of (11) at z = 1/100: the critical points of J0 near v = 1 +- sqrt(z),
# their critical values lambda_+-, and M = 3a + z^2 F computed from the OEIS A202062 data field
import mpmath as mpm
mpm.mp.dps = 40
zr = sp.Rational(1, 100)
numJ0p = sp.Poly(sp.numer(sp.together(sp.diff(J0, v).subs(z, zr))), v)
roots = [complex(r) for r in numJ0p.nroots(n=30)]
crit = sorted([r.real for r in roots if abs(r.imag) < 1e-20 and abs(abs(r.real - 1) - 0.1) < 0.05])
J0n = sp.lambdify(v, J0.subs(z, zr), 'mpmath')
Cn = sp.lambdify(lam, sp.cancel(C).subs(z, zr), 'mpmath')
lams = [J0n(mpm.mpf(c)) for c in crit]
A202062 = [1, 1, 2, 5, 15, 52, 201, 843, 3764, 17659, 86245, 435492, 2261769, 12033165, 65369590,
           361661809, 2033429427, 11597912588, 67004252081, 391599609911, 2312726369640,
           13789161819383, 82932744795049, 502777950712812, 3070529443569777, 18879637374473465,
           116815588935673706, 727011479685559453]
z0 = mpm.mpf(1)/100
Mnum = 3*(1 - z0) + z0**2*sum(c*z0**n for n, c in enumerate(A202062))
print("z = 1/100: critical points of J0 near 1 -+ 0.1:", [round(c, 10) for c in crit])
print("  lambda_-, lambda_+ =", [mpm.nstr(l, 12) for l in lams], "  both roots of C(z, .) (|C| < 1e-20):", all(abs(Cn(l)) < mpm.mpf(10)**-20 for l in lams))
print("  (lambda_+ + lambda_-)/2 =", mpm.nstr((lams[0] + lams[1])/2, 12), "  M from A202062 data =", mpm.nstr(Mnum, 12))
okn = len(crit) == 2 and all(abs(Cn(l)) < mpm.mpf(10)**-20 for l in lams) and abs((lams[0] + lams[1])/2 - Mnum) < mpm.mpf(10)**-12
results.append(("numerical (11) at z = 1/100", okn)); print(f"{'PASS' if okn else 'FAIL'}  numerical (11): (lambda_+ + lambda_-)/2 = M at z = 1/100")
assert okn

print(f"\n{sum(ok for _, ok in results)} of {len(results)} symbolic checks passed.")
