from sympy import Matrix, symbols, exp, sqrt, simplify, zeros
t = symbols("t", real=True)
T = Matrix([[1,t],[0,1]])
A = Matrix([[-1,4],[0,-1]])
G = Matrix.diag(exp(t),2)
Ay = T.inv()*A*T - T.inv()*T.diff(t)
Gy = T.T*G*T
def form(g,a):
    return g.diff(t) + a.T*g + g*a
delta = (form(Gy,Ay)-T.T*form(G,A)*T).applyfunc(simplify)
assert delta == zeros(2)
direction=Matrix([1,1])/sqrt(2)
v=(t*A).exp()*direction
d=simplify((v.T*v)[0].diff(t).subs(t,0))
assert d==2
print("Congruence difference",delta)
print("Eigenvalues of A",A.eigenvals())
print("Symmetric part",((A+A.T)/2).eigenvals())
print("Instantaneous norm-squared derivative",d)
