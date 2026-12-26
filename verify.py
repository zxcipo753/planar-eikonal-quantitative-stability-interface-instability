#!/usr/bin/env python3
"""Lightweight exact companion checks. No sampling of functions or PDE claims."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
import sympy as S

if not __debug__:
    raise RuntimeError("Run without -O to enable assertions")


def equal(expr, target=0):
    result = S.cancel(expr - target)
    assert result == 0, result


def circle_zero(expr, *pairs):
    """Exact reduction by separate monic circle relations."""
    poly = S.cancel(expr).as_numer_denom()[0]
    for x, y in pairs:
        poly = S.rem(poly.expand(), y*y + x*x - 1, y)
    equal(poly)


def fluxes():
    x, y, a, b, c, s = S.symbols("x y a b c s")
    f = S.Rational(4, 3)
    p = S.Matrix([x, y])
    n = S.Matrix([c, s])
    rot = S.Matrix([[c, -s], [s, c]])

    def F(v):
        X, Y = v
        return S.Matrix([[f*X**3, 2*Y - f*Y**3],
                         [-f*Y**3, 2*X - f*X**3]])

    def dt(expr):
        return -y*S.diff(expr, x) + x*S.diff(expr, y)

    direct = rot * F(rot.T*p)[:, 0]
    via_pair = F(p) * S.Matrix([c*c-s*s, 2*c*s])
    for value in direct-via_pair:
        circle_zero(value, (x, y), (c, s))
    for j, coefficient in enumerate([-4*x*y, 2*(x*x-y*y)]):
        for value in F(p)[:, j].applyfunc(dt)-coefficient*p:
            circle_zero(value, (x, y))
    left = rot*S.Matrix([-a, b])
    right = rot*S.Matrix([a, b])
    jump = (F(right)-F(left)).T*n
    for value in jump-(2*a)**3/S.Integer(3)*S.Matrix([c*c-s*s, 2*c*s]):
        circle_zero(value, (a, b), (c, s))
    det = (F(p)-F(S.Matrix([a, b]))).det()
    d2 = (x-a)**2+(y-b)**2
    circle_zero(det - S.Rational(2, 3)*d2**2*(1-d2/6), (x, y), (a, b))
    equal((c*c-s*s-1)**2+(2*c*s)**2-4*s*s, (c*c+s*s-1)*(c*c+s*s-1))
    circle_zero((1+c*c-s*s)**2+(2*c*s)**2-4*c*c, (c,s))
    print("PASS  rotations, entropy coefficients, jump, determinant and polar defect")


def cone():
    w, v, r, z = S.symbols("w v r z", real=True)
    f = S.Rational(4, 3)
    radial = f*(1+w**3)
    tangent = -f*v**3
    circle_zero((-1-w)*radial-v*tangent+w*(2+2*w)**2/3, (w, v))
    angle_derivative = v*S.diff(tangent, w)-w*S.diff(tangent, v)
    P = 1+3*w-2*w**3
    circle_zero(radial+angle_derivative-f*P, (w, v))
    equal(P, -3*(1+w)+2*(2-w)*(1+w)**2)
    # The larger radius is multiplied by four at every iteration.
    assert 3*Q(1,24) == Q(1,8) and 4*Q(1,8) < 1
    # For the disk family c=(1-cos(alpha))/2, joining radius at least 1/8.
    equal(4*(1-z)-(1-(2*z*z-1)), 2*(1-z)**2)
    equal((2*r)*S.Rational(8, 3), 16*r/3)
    print("PASS  moving frame, fourth-moment contraction, absorption and disk identities")


def polygon():
    y = S.symbols("y")
    A, B = 1-y*y/4, 1+y*y/8
    equal(A*A+y*y, (2-A)**2)
    equal((3-B)**2+y*y, (1+B)**2)
    # Intersection parameters and visibility for several rational perturbations.
    H = Q(1, 4)
    for m in (7, 12, 22, 41):
        t = Q(1, 2**m)
        def top(x):
            return min(H, abs(x-1)+t, abs(x+2))
        def inside(x, y):
            return -Q(7, 2) < x < Q(7, 2) and -top(-x) < y < top(x)
        for x in (Q(-7, 2), -2-H, -2, -2+H, -1-H+t, -1, -1+H-t,
                  1-H+t, 1, 1+H-t, 2-H, 2, 2+H, Q(7, 2)):
            assert H <= top(x)+top(-x) <= 2*H
        for Y in (t/2, t, 2*t, H):
            for X in (1-Y**2/4, 1+Y**2/8):
                assert not inside(X, Y) or Y < 2*t
        for center in (0, 3):
            for dx in (-Q(1, 16), Q(1, 16)):
                for dy in (-Q(1, 16), 0, Q(1, 16)):
                    if center == 0 and dy > 0:
                        continue
                    start = center+dx
                    slope = (t/2-dy)/(2-start)
                    assert abs(slope) < 1
                    # Check every relevant breakpoint of the piecewise linear graphs.
                    for X in (start, Q(2), 1-H+t, 1, 1+H-t, 2-H, 2+H):
                        if min(start, 2) <= X <= max(start, 2):
                            Y = dy + (X-start)*slope
                            assert inside(X, Y) and inside(-X, -Y)
    left = (Q(9,8)+Q(1,16))/(Q(5,2)+Q(1,16))
    right = (Q(15,8)-Q(1,16))/(Q(5,2)-Q(1,16))
    assert left == Q(19,41) < Q(2,3) < right == Q(29,39)
    print("PASS  joining equations, rational polygon tests and smooth clearances")


def calibrated():
    # Horizontal response inversion. A is half the jump, T^2 = 1-A^2.
    z, A, b, s = S.symbols("z A b s")
    R = (z*z-b*b)**2
    g = S.cancel(R-(1-z*z)*R.diff(z)/(3*z))
    g_at = S.expand(g).subs(z*z,1-A*A)
    equal((A**3*(1-A*A-b*b)**2/3).diff(A), A*A*g_at)
    # Odd primitives before the smooth bump correction.
    a = S.symbols("a")
    da = (s*s-a*a)*(s*s-a*a/5)
    db = (z*z-b*b)*(1-z*z-a*a/5)
    circle_zero(da+db, (a,b), (z,s))
    equal(S.integrate(da, (s,0,a)))
    circle_zero(db.diff(z).subs(z,b)-8*b*a*a/5, (a,b))
    # The first tilt derivative of [H].n in the convex order.
    T, w, h = S.symbols("T w h")
    AA = S.integrate(da, (s,0,s))
    BB = S.integrate(db, (z,0,z))
    def pairing(sign):
        x = T*S.cos(w)+sign*h*S.sin(w)
        y = -T*S.sin(w)+sign*h*S.cos(w)
        return AA.subs(s,y)*S.sin(w)+BB.subs(z,x)*S.cos(w)
    equal((pairing(1)-pairing(-1)).diff(w).subs(w,0),
          2*(AA.subs(s,h)+h*db.subs(z,T)))
    # Two branches of the cubic angular interaction integral.
    u, v = S.symbols("u v", real=True)
    half = S.pi/2
    f = (u-v)*S.sin(v)
    equal(S.integrate(f,(v,0,u)), u-S.sin(u))
    equal(S.integrate(f,(v,0,half))-S.integrate(f,(v,half,u)), u+S.sin(u)-2)
    # Parameters for the sign tails and their second and 5/2 moments.
    tau_d, tau_r = Q(1,8), Q(3,4)
    assert Q(1,2)-3*tau_d == tau_d and -3*tau_r == tau_r-3 == -Q(9,4)
    split = tau_d/Q(9,4)
    assert 2*split == tau_d-split/4 == Q(1,9)
    assert Q(5,2) > Q(9,4)
    print("PASS  horizontal response, stationary tilt, angular interaction and tails")


def walls():
    h, Y, t = S.symbols("h Y t", positive=True)
    k = 8*h
    s, B = 2*k/(1+k*k), (1-k*k)/(1+k*k)
    equal(s*s+B*B, 1)
    equal((1-B)/s, k)
    equal(s/(1+B), k)
    V = -B*Y-S.Rational(3,4)*(1-B)+s*t
    equal((V+Y).subs({Y:S.Rational(1,2), t:h/2}), -24*h**2/(1+64*h**2))
    equal((V+Y).subs(Y, S.Rational(3,4)-t/k))
    equal(((V+Y).diff(Y))**2 + s**2, 2*(1-B))
    # On the stated range the derivative comparison follows after squaring.
    equal((1+64*h*h)**2-(1+h*h)*(1-64*h*h)**2, h*h*(255+128*h*h-4096*h**4))
    a = h/2
    primitive = a*Y/S.sqrt(Y*Y+a*a)
    equal(S.diff(primitive, Y), a**3/(Y*Y+a*a)**S.Rational(3,2))
    equal(S.simplify(2*primitive.subs(Y,S.Rational(1,2))), h/S.sqrt(1+h*h))
    equal((h/4)*s/(1-B), S.Rational(1,32))
    equal(s*s+(1+B)**2, 2*(1+B))
    equal(4*s*s/(s*s+(1+B)**2), 4*k*k/(1+k*k))
    equal(2*s*s/(s*s+(1+B)**2), 1-B)
    # Sum the wall costs and the first absolute directional moment.
    A2 = 1+k*k
    upper, lower = 8*k*k/(3*A2), 8/(3*A2)
    vertical = (2*s)**3/3*A2/(2*k)
    equal(upper+lower,S.Rational(8,3))
    equal(vertical,32*k*k/(3*A2**2))
    equal(upper*2+lower*2*k, 16*k*(1+k)/(3*A2))
    equal(2*(upper+lower*k*k)/A2,vertical)
    for N in (64, 128, 256, 1024, 8192):
        x = Q(2,N)
        K = 8*x
        Sx = 2*K/(1+K*K)
        Bx = (1-K*K)/(1+K*K)
        assert 24/(1+64*x*x) > Q(1,4)
        assert 0 < Bx and Bx*Bx*(1+x*x) < 1
        assert Q(3,4)-x/(2*K) == Q(11,16)
        assert 15*x <= Sx <= 16*x
        assert x*Sx/(4*(1+Bx)) == 2*x*x
    print("PASS  clamped joins, cell integral, transition monotonicity and tilt scale")


def regularity():
    c, s, t, k, u, H = S.symbols("c s t k u H")
    p = S.Matrix([c, s])
    v = S.Matrix([-s, c])
    M = k*v*v.T
    F = S.eye(2)+t*M
    circle_zero(F.det() - (1+t*k), (c,s))
    circle_zero(S.trace(M.T*M)-k*k, (c,s))
    for entry in M*F - (1+t*k)*M:
        circle_zero(entry, (c,s))
    for entry in F*p-p:
        equal(entry)
    # X=t+H tan(theta(t)), f'(t)=sin(theta(t)), u=f(t)+H/cos(theta(t)).
    # Here u denotes the formal angular derivative theta'(t).
    Xt = 1 + H*u/(c*c)
    Ut = s + H*u*s/(c*c)
    equal(Ut-s*Xt)
    circle_zero(1/c-s*s/c-c,(c,s))
    for j in range(1, 11):
        count = (Q(1,2)**(j+2))/(2*Q(1,2)**(j*j+j+4))
        assert count.denominator == 1
    print("PASS  rank-one flow, slope transport and tooth counts")


def quadrant_and_saddle():
    X, Y, a, b, c, t, Y0, r, rp = S.symbols("X Y a b c t Y0 r rp")
    L = X*Y/(a*X+b*Y)
    T = b*Y-a*(X-c)
    def directional(f):
        return b*f.diff(X)+a*f.diff(Y)
    equal(directional(T))
    equal(directional(L*T), T*((a*X)**2+(b*Y)**2)/(a*X+b*Y)**2)
    equal(2*directional(L)-1, (a*X-b*Y)**2/(a*X+b*Y)**2)
    equal(b*L.diff(X), (b*Y)**2/(a*X+b*Y)**2)
    equal(a*L.diff(Y), (a*X)**2/(a*X+b*Y)**2)
    ell, strip, cap = Q(1,8), Q(1,16), Q(1,24)
    assert min(Q(1,2)-2*ell,ell) == ell
    assert Q(4,7)*ell-strip/7 == strip
    assert ell-cap == 2*cap == Q(1,12)
    # Smooth profiles and the derivative of their paired wall densities.
    A = (1+r*r)**(-S.Rational(1,2))
    B = A*r
    equal(A*A+B*B, 1)
    equal(A.diff(r)*rp*(-Y0/r)-B.diff(r)*rp*Y0)
    equal(B**3+A**3*(r+t*rp), B+t*B.diff(r)*rp)
    # Parameter stationarity also covers constant intercepts.
    s, h, ds, dh = S.symbols("s h ds dh", positive=True)
    u = s/S.sqrt(s*s+h*h)
    v = h/S.sqrt(s*s+h*h)
    def derivative(f):
        return f.diff(s)*ds + f.diff(h)*dh
    equal(derivative(u)*(-s*Y/h)-derivative(v)*Y)
    # Floor selection of cells for some nonconstant target fractions.
    for N in (2,3,7,19,100,103):
        total = Q(0)
        count = 0
        for k in range(N):
            total += Q((k*k+1) % 12,11)
            new = int(total)
            assert new-count in (0,1) and 0 <= total-new < 1
            count = new
    print("PASS  angular test, convex and cap powers, intercepts and cell counts")


def marks_and_fold():
    """Check polynomial identities, not compactness or measure disintegration."""
    z, b, a = S.symbols("z b a", real=True)
    W = S.Rational(4,3)*((z-b)*z**3-(1-z*z)**2)
    equal(W-W.subs(z,b)-W.diff(z).subs(z,b)*(z-b),
          S.Rational(4,3)*(z-b)**2*(2-b*(z+2*b)))
    h, t, eta, base = S.symbols("h t eta base", real=True)
    s = 2*h/(1+h*h)
    delta = h*s
    equal((1-delta)**2+s*s,1)
    equal(delta**2+s*s,2*delta)
    plane = (1-delta)*eta+s*t-delta/4
    equal((plane-eta).subs(eta, -S.Rational(1,4)+t/h))
    lo = eta-2*a*a*(eta-base)
    equal((plane-lo).subs(eta, base+(delta*(S.Rational(1,4)+base)-s*t)/(2*a*a-delta)))
    assert -Q(3,16)+Q(1,4)>Q(1,32) and -Q(5,32)<-Q(1,8)
    assert Q(1,4)+Q(1,8)==Q(3,8)<Q(1,2)
    # Horizontal, vertical atomic and vertical continuous masses.
    c, k, v = S.symbols("c k v", positive=True)
    circle_zero(k**3+c*c*k+1-k-1,(c,k))
    circle_zero((c+k*k/c)**2-(1+(k/c)**2),(c,k))
    equal(S.diff(S.sqrt(1-v*v)/v,v),-1/(v**2*S.sqrt(1-v*v)))
    equal(S.diff(-S.sqrt(1-v*v),v),v/S.sqrt(1-v*v))
    # Cutoff majorants for the two orders and the limiting sharpness tests.
    tau = S.symbols("tau", positive=True)
    equal(8*S.integrate(v, (v,0,2*tau)),16*tau**2)
    equal(8*S.integrate(v*v, (v,0,2*tau)),64*tau**3/3)
    equal((1-S.sqrt(1-tau**2))*(1+S.sqrt(1-tau**2)),tau**2)
    equal((1-(1-tau**2/4))**S.Rational(3,2),tau**3/8)
    # Direct moment test for g(z)=z^(2j), with t=sqrt(1-s^2).
    # For a vertical mark s, V_g(s)=3*s^(2j)/(2j+3).
    for j in range(7):
        H = 3*S.integrate(v**2*(1-v**2)**j,(v,0,k))
        V = S.Rational(3,2*j+3)*(c**(2*j+2)*k+
                                S.integrate((1-v*v)**j,(v,k,1)))
        circle_zero(H+V-H.subs(k,1),(c,k))
    print("PASS  affine height test, oblique seams, joint masses, tails and seven moments")


def convex_geometry():
    """Angular integration, powers and the parallel-polygon cost ratio."""
    a, x, t = S.symbols("a x t", positive=True)
    l = S.Rational(1,2)+t
    b = 1/(2*l)
    equal(1-b**2,4*t*(1+t)/(1+2*t)**2)
    # Integral above the unit support on half of the protruding sector.
    equal(S.integrate(S.cos(x)-S.cos(a),(x,0,a)), S.sin(a)-a*S.cos(a))
    assert S.limit((S.sin(a)-a*S.cos(a))/a**3,a,0)==Q(1,3)
    assert Q(2,3)+1 == Q(5,3)
    assert Q(3,2)*Q(2,3)==1 and Q(3,2)*Q(5,3)==Q(5,2)
    # Velocity along a vertex bisector and derivative of the scalar comparison.
    equal(S.trigsimp((1+S.tan(a)**2)*S.cos(a)**2),1)
    f = 3*(S.sin(a)-a*S.cos(a))-S.sin(a)**3
    equal(f.diff(a),3*S.sin(a)*(a-S.sin(a)*S.cos(a)))
    equal(S.trigsimp((a-S.sin(a)*S.cos(a)).diff(a)-2*S.sin(a)**2))
    ratio = S.Rational(4,3)*S.sin(a)**3/(S.sin(a)-a*S.cos(a))
    assert S.limit(ratio,a,0)==4
    assert S.limit(ratio,a,S.pi/2)==Q(4,3)
    equal(S.trigsimp(S.sin(a)**3-(S.sin(a)-a*S.cos(a))
                     -S.cos(a)*(a-S.sin(a)*S.cos(a))))
    print("PASS  two-disk support, convex powers and inner polygon cost ratio")


if __name__ == "__main__":
    for group in (fluxes, cone, polygon, calibrated, walls, regularity,
                  quadrant_and_saddle, marks_and_fold, convex_geometry):
        group()
    print("All nine groups passed. Analytic estimates are not machine-certified.")

