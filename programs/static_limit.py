"""N_0(0,m)/m^2 for l = 0 from static solutions only (Runge-Kutta, no numpy), hole (0.7, 1, 2.2), against the limit m -> 0 in closed form.
Floating point, no error bounds."""
import cmath, math, sys
rm,rp,rc=0.7,1.0,2.2; ro=-(rm+rp+rc); k3=1/(rm*rm+rp*rp+rc*rc+rm*rp+rm*rc+rp*rc)
F=lambda r:-k3*(r-ro)*(r-rm)*(r-rp)*(r-rc)
kp=k3*(rp-ro)*(rp-rm)*(rc-rp)/(2*rp**2); km=k3*(rm-ro)*(rp-rm)*(rc-rm)/(2*rm**2); kc=k3*(rc-ro)*(rc-rm)*(rc-rp)/(2*rc**2)
def rk(path,dpath,n,p,q,m,t0,t1):
    h=(t1-t0)/n; t=t0
    def g(t,p,q):
        r=path(t); d=dpath(t); return q/F(r)*d, m*r*r*p*d
    for i in range(n):
        a=g(t,p,q); b=g(t+h/2,p+h/2*a[0],q+h/2*a[1]); c=g(t+h/2,p+h/2*b[0],q+h/2*b[1]); e=g(t+h,p+h*c[0],q+h*c[1])
        p+=h/6*(a[0]+2*b[0]+2*c[0]+e[0]); q+=h/6*(a[1]+2*b[1]+2*c[1]+e[1]); t+=h
    return p,q
def start(m,ri,Fp,e): # regular at ri: p=1+c1 e, q=m r^2 e
    c1=m*ri*ri/Fp; return 1+c1*e, m*ri*ri*e+m*(ri+ri*ri*c1/2)*e*e
r2,r1=1.6,0.4; V=[]
for m in (0.0005,0.001,0.002,0.005,0.01,0.02,0.04,0.08):
    e=1e-6
    p,q=start(m,rc,-2*kc*rc**2,-e)
    p,q=rk(lambda t:rc-math.exp(t),lambda t:-math.exp(t),300,p,q,m,math.log(e),math.log(rc-r2))
    c,R=(r1+r2)/2,(r2-r1)/2
    p,q=rk(lambda t:c+R*cmath.exp(1j*t),lambda t:1j*R*cmath.exp(1j*t),400,p,q,m,0.,math.pi)
    j=(p.conjugate()*q).imag/rc**2
    p,q=start(m,rp,2*kp*rp**2,-e); h=rp-rm
    pt=lambda t:rm+h/(1+math.exp(-t)); dp=lambda t:h*math.exp(-t)/(1+math.exp(-t))**2
    p,q=rk(pt,dp,500,p,q,m,math.log(h/e-1),-16.)
    a2=(q/(rm*rp)/2)**2
    A=kc/math.pi*a2/m**2; B=kp*km/(4*math.pi**2)*2*j/m**2
    print("m=%.4f  term a2: %.5e  term j: %.5e  N0/m^2: %.5e"%(m,A,B,A+B)); V.append(A+B)
G=lambda r:(rc**3-r**3)/3
X=kc/math.pi*(rp**3-rm**3)**2/(36*rp**2*rm**2); Y=(kp*G(rm)**2/rm**2-km*G(rp)**2/rp**2)/(4*math.pi*rc**2); E=2*V[0]-V[1]
print("closed form m->0: %.5e %.5e sum %.5e  extrapolated from the two smallest m: %.5e"%(X,Y,X+Y,E))
ok=abs(E/(X+Y)-1)<1e-3
print('RESULT static limit: '+('agrees with the closed form' if ok else 'DOES NOT AGREE')); sys.exit(0 if ok else 1)
