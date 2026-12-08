PASS  (4): eliminating A, B from (2), (3) gives K T = RHS of (4)
PASS  identity (u-v)(a+zu)(av-1) - z u^2 (v-1) = -K
PASS  (5): z u^2 H + v(av-1) G = au + 1 - av - u/v on K = 0 (given RHS(4) = 0)
PASS  separation u/v = f(u) + g(v) on K = 0
PASS  I(u) = J(v) on K = 0 (using (5))
PASS  (6)=(7): I0(u) = J0(v) on K = 0
PASS  K(u,v) at z = 0 is (1-v)(u-v)
PASS  K(u,1) = z(u-1)(a+zu)
PASS  K(1,v) = a(v-1)^2
PASS  (8): J(1) = 2/z + z - 2 + z G(1)
PASS  J'(1) = z - (1-2z) G(1) + z G'(1)  [used in check.py]
PASS  (9): J0(v) - zJ(v) = z a v^2 - v + z/(a(v-1)^2) - d/(a(v-1)) + z v (av-1) G(v)
PASS  (9) at v=0 with G(0) = z/a: D(0) = a
PASS  (9): D'(0) = 0 (G(0) = z/a; the G'(0) term has factor v(av-1))
PASS  (9): D(q) = a at q = 1/a
PASS  z + d = a^2 and 2z + d - z^2 = a and a - d = z(1 + a)
PASS  leading coefficient of P(v) at v = 0 is a/z^2
PASS  S1/3 = 3a + z^2 y1
PASS  M = z J(1) + a = 3a + z^2 F  (with G(1) = F - 1)
PASS  S1 - 2M = S1/3 - Y/(6z) with Y = 12 z^3 (F - y1)
PASS  C(z, S1 - 2M) = -PGK(z, Y)/(216 z a)
PASS  PGK(0, Y) = -(Y - 1)(2Y + 1)^2
PASS  d/dY PGK(0, Y) at Y = 1 is -9
PASS  PGK has no Y^2 term
PASS  y1 = -1/(12 z^3) + O(z^-2)
deg_v(N0 - lam D0) = 7  leading coeff = -z**2*(z - 1)**3
PASS  (12): Disc_v(N0 - lam D0) = z^11 (z-1)^11 C(z,lam)^3
PASS  [lambda^3] C(z, lambda) = -4 z^2 a^2, so C has exact degree 3 in lambda
PASS  J0(1 + tau y) = tau^-1 (-y - 1/y) + O(1) with z = tau^2 (critical points y = +-1)
PASS  S1 = -(1/4) tau^-2 + O(tau^-1), so S1 - 2M differs from lambda_+- = -+2/tau + O(1)
z = 1/100: critical points of J0 near 1 -+ 0.1: [0.9086712614, 1.1117412648]
  lambda_-, lambda_+ = ['23.0698421093', '-17.1296400683']   both roots of C(z, .) (|C| < 1e-20): True
  (lambda_+ + lambda_-)/2 = 2.97010102052   M from A202062 data = 2.97010102052
PASS  numerical (11): (lambda_+ + lambda_-)/2 = M at z = 1/100

30 of 30 symbolic checks passed.
