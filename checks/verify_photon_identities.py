"""Exact algebra checks for the connected static-photon-surface proof.

These checks verify identities, not the geometric or analytic existence theorems.
Run with Python 3 and SymPy. No numerical approximations are used.
"""
import sympy as s

x, lam, R = s.symbols('x lam R', positive=True)
z = 1 - x**2
a = 1 / (x * z**2)
b = 8 / z**3
alpha = 6 * x / z

# For a trace-free symmetric Hessian T and v=grad(N):
# |v tensor v - |v|^2 g/3|^2 = 2|v|^4/3.
assert s.simplify(a/x + s.diff(a, x) + b - 2*a*alpha) == 0
assert s.simplify(s.diff(b, x) - 2*a*alpha**2*s.Rational(2, 3)) == 0

# Direct matrix check of the completed square.
t11, t22, t12, t13, t23 = s.symbols('t11 t22 t12 t13 t23', real=True)
v1, v2, v3 = s.symbols('v1 v2 v3', real=True)
T = s.Matrix([[t11,t12,t13],[t12,t22,t23],[t13,t23,-t11-t22]])
v = s.Matrix([v1,v2,v3])
W = (v.T*v)[0]
Q = v*v.T - W*s.eye(3)/3
norm = lambda M: s.trace(M.T*M)
assert s.expand(norm(Q) - s.Rational(2,3)*W**2) == 0
assert s.expand(s.trace(T.T*Q) - (v.T*T*v)[0]) == 0

# The two concavity calculations used in Jensen's inequality.
h = x*(1-3*x**2)/z**3
k = ((1+3*x)/(1+x))**2
assert s.simplify(s.diff(h,x,2) + 12*x**3*(5+3*x**2)/z**5) == 0
assert s.simplify(s.diff(k,x) - 4*(1+3*x)/(1+x)**3) == 0
assert s.simplify(s.diff(k,x,2) + 24*x/(1+x)**4) == 0
assert s.simplify(h.subs(x, 1/s.sqrt(3))) == 0
assert s.simplify(k.subs(x, 1/s.sqrt(3)) - 3) == 0

# The integrated boundary flux. Integration by parts sends
# -2 lam (1-x^2)^(-2) Delta_Sigma N to
# +8 lam x (1-x^2)^(-3) |D_Sigma N|^2.
grad_coeff = 2*lam*s.diff(z**-2,x) + 8*lam*x/z**3
assert s.simplify(grad_coeff - 16*lam*x/z**3) == 0
mass_coeff = -4*lam**3*x/z**2 + 8*lam**3*x**3/z**3
assert s.simplify(mass_coeff + 4*lam**3*h) == 0

# Conformal mean curvature and its scale-invariant integral density.
phi = (1+x)/2
Hplus = phi**-2 * (2*lam + 4*lam*x/(1+x))
assert s.simplify(Hplus**2 * phi**4 - 4*lam**2*k) == 0

# Optical index integrand: 2 f'^2 - Ric_h(gamma',gamma') f^2
# with f=exp(-u), Ric_h(gamma',gamma')=2u''-2u'^2.
up, upp, ff = s.symbols('up upp ff', real=True)
bulk = 2*(-up*ff)**2 - (2*upp-2*up**2)*ff**2
total_derivative = -2*(upp*ff**2 - 2*up**2*ff**2)
assert s.expand(bulk-total_derivative) == 0

# Endpoint cancellation, with radial normals pointing into the AF ends.
n0, n1, d0, d1, H0, H1 = s.symbols('n0 n1 d0 d1 H0 H1', nonzero=True)
index_ends = -2*(d1/n1**2+d0/n0**2) - (n0*H0-2*d0)/n0**2 - (n1*H1-2*d1)/n1**2
assert s.simplify(index_ends + H0/n0 + H1/n1) == 0

# Recovery of Schwarzschild in isotropic coordinates.
N0 = 1/s.sqrt(3)
w0 = s.simplify(2/(1+N0))
bratio = s.simplify(w0-1)
assert s.simplify(w0-(3-s.sqrt(3))) == 0
assert s.simplify(bratio-(2-s.sqrt(3))) == 0
m = 2*bratio*R
r_areal = R*w0**2
assert s.simplify(r_areal-3*m) == 0

print('PASS: all exact algebra identities and constants checked.')
print('Scope: symbolic algebra only; geometric lemmas and the cited rigidity theorem require mathematical review.')

# Hirsch--Miao--Tam (5.6) with p=2 and ADM mass zero.
# The capacity term vanishes; the remaining function is increasing in W>=0
# because each of its square roots is increasing. Check its value at W=1.
Wplus = s.symbols('Wplus', nonnegative=True)
a_HMT = (s.Integer(3)-2)/(2-1)
hmt = a_HMT**2/(1+2*a_HMT)**2 * (
    s.sqrt(Wplus) + s.sqrt(Wplus + (1+2*a_HMT)/a_HMT**2))**2
assert s.simplify(hmt.subs(Wplus, 1)-1) == 0
print('PASS: the zero-mass boundary inequality is saturated at Wplus=1.')
