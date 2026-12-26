"""Algebra checks only. This file is separate from the proof."""
import sympy as S
l,x,y,c,k,s,t,u,w,d,j,b=S.symbols('l x y c k s t u w d j b')
a=l-1
T=lambda s:s/(l+s)
D=lambda x,y:a+x+y-x*y
P=lambda y:y*(a+y)-a*c*(1-y)
F=lambda x,y:(x*y-c*(x+y-x*y))/D(x,y)
def eq(name,z):
 z=S.cancel(z)
 assert z==0,(name,z)
 print(name,'OK')
eq('root recursion kernel',D(T(s),y)-(1-T(s))*(a+y+s))
eq('forward rerooting',t/(a+T(s)+t)-(l+s)*T(t)/(a+T(t)+s))
eq('upward rerooting',l*T(t)/t/(a+T(t)+s)-(1-T(s))/(a+T(s)+t))
eq('kernel derivative',S.diff(F(x,y),x)-P(y)/D(x,y)**2)
eq('kernel exchange',S.diff(T(s),s)/D(T(s),y)**2-1/l/(a+y+s)**2)
eq('sign threshold',P(1-l/d).subs(c,(d-1)*(d-l)/d/a))
eq('barrier',S.diff(T(s),s)*(s-d+l)-d/(l+s)*(T(s)-(1-l/d)))
eq('symmetrization',2*l*(x*y-c*(x+y-x*y))+(1-x)*P(y)+(1-y)*P(x)-D(x,y)*(x+y-2*c))
H=(a*u*w-c*(u+w-(1+l)*u*w))/(1-l*u*w)
eq('transformed kernel',F(a*u/(1-u),a*w/(1-w))-H)
eq('transformed coefficients', H+c*w-u*(a*w-c*(1-w)*(1-l*w))/(1-l*u*w))
eq('moment bound',a*b*(1+l)/(a+2*b)/(2*l-(1+l)*b*(1+l)/(a+2*b))-b*(1+l)/(2*l-a*b))
# U_j=u, U_(j-1)=(j-1)*l*u/(j-u), -a*l*U_jprime=(j*a-l+u)*u.
eq('adjacent geometric lengths',(j*a-l+u)*u-(j-1)*((j-1)*l*u/(j-u)-u)-u*(1-u)*((j-1)*a-1+u)/(j-u))
A=1-(1-b)*a/(2*b)+(1-b)*(2+b)*a*a/(12*b*b)
eq('at bias one',S.diff(S.cancel(a*A/(2*l-(1+l)*A)),l).subs(l,1)+(1-b)*(1+2*b)/6)
# Compare the signed variation formula with the explicit derivative in a marked unary model.
# Even without interchanging infinite sums one can use truncation as a numerical check.
import numpy as np
for l,b in [(1.01,.02),(1.1,.25),(1.7,.3),(2,.7)]:
 a=l-1
 n=np.arange(1,round(50/b)+2,dtype=float)
 q=(1-b)**(n-1); p=b*q; y=l**(-n); x=a*y/(1-y)
 U=x*n
 A=p@U; Ap=(p*(1/b-(n-1)/(1-b)))@U
 den=2*l-(1+l)*A
 v=a*A/den
 dvdB=2*a*l*Ap/den**2
 Z=b*den/(a*l)
 P=x*(a+x)-a*v*(1-x)
 M=np.zeros_like(x);M[0]=P[0]
 for i in range(1,len(n)):M[i]=P[i]+(1-x[i])**2/l*M[i-1]
 # perturbation +delta_inf -delta_1
 dvvar=2/(l*Z)*np.sum(p*M*((1/(a+x[:,None]+x[None,:]))@p))
 print('marked test',l,b,dvdB,dvvar,abs(dvvar-dvdB))
 assert abs(dvvar-dvdB)<2e-10
print('Algebra and marked-model comparisons passed')
m,m2=S.symbols('m m2')
l=S.symbols('l'); a=l-1
A=1-(m-1)*a/2+(m2-1)*a*a/12
eq('renewal derivative at one',S.diff(S.cancel(a*A/(2*l-(1+l)*A)),l).subs(l,1)-(m2-3*m*m+2)/(6*m*m))
z=S.symbols('z')
g=S.Function('g')(z)
p=1-(1-z)*g
eq('renewal summation identity',(p.diff(z)-p*g)/(1-z)-g*g+g.diff(z))
assert S.Rational(407,8)-3*S.Rational(27,8)**2+2>0
for j in (2,3,4,5):
 for i in range(1,11):
  l=S.Rational(i,5)
  if l==1:continue
  q=sum(l**r for r in range(j))
  u=j/q
  x=(1-u)*((j-1)*(l-1)-1+u)
  assert x>0
print('Renewal spot checks passed')
