# Distributed under the Boost Software License, Version 1.0.
"""Outer impact solution for a translating sphere. Scale length with R, velocity with V."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq, minimize_scalar
R=.0262
U,V=21.32*np.array([np.cos(np.radians(31.9)),np.sin(np.radians(31.9))])
q=U/V
unit=1000*R**3*V
def ms(h):return 1000*R*h/V
def H(a):return (1-(1-a*a)*np.arctanh(a)/a)/2 if a>1.e-4 else a*a/3+a**4/15
def g(w):
    # H'(s)/s and (d/ds)(H'(s)/s)/s at w=s^2
    a=np.sqrt(np.maximum(w,.0001))
    u=np.arctanh(a)
    A=((a*a+1)*u-a)/(2*a**3)
    B=(2*a*u+2*a*a/(1-a*a))/(2*a**4)-3*A/a**2
    return (np.where(w<.0001,2/3+w*(4/15+w*6/35),A),
            np.where(w<.0001,8/15+w*(24/35+w*16/21),B))
def G(a):return g(a*a)[0]
critical=brentq(lambda a:q*a*G(a)-1,0,.98)
limit=H(critical)
def aof(h):return brentq(lambda a:H(a)-h,0,.99999999,xtol=1.e-14)
def quad(n):
    x,w=roots_legendre(n)
    return (x+1)*.5,w*.5
def radial(a,n,parabola=False):
    # B/a is a regular integration variable at the contact line.
    b,wt=quad(n)
    B=a*b[:,None]
    r=np.sqrt(a*a-B*B)
    if parabola:return r,B,2*B/3,-2/(3*B),2/3,wt
    y,w=quad(32)
    k,j=g(r*r+(B*y)**2)
    L=B*(k@w)[:,None]
    D=B*(j@w)[:,None]-G(a)/B
    return r,B,L,D,G(a),wt
def force(a,n,parabola=False):
    r,B,L,D,ga,wt=radial(a,n,parabola)
    x=r*np.cos(np.pi*(np.arange(2*n)+.5)/(2*n))
    weight=2*np.pi*a*B*wt[:,None]/x.shape[1]
    slope=1 if parabola else 1/np.sqrt(1-r*r)
    out=[]
    for Q in (q,0):
        p=(2/np.pi)*((1/ga+2*Q*x)/B-Q**2*(L+x*x*D))
        # MLM surface pressure for a constant velocity.
        dr=(2/np.pi)*(r/B-Q*x*(L/r+r*D))
        dt=(2/np.pi)*Q*L*np.sqrt(1-(x/r)**2)
        m=p-.5*(1+dr*dr+dt*dt-((dr-Q*x/r)*r*slope)**2/(1+(r*slope)**2))
        for law in [p,np.maximum(0,p),np.maximum(0,m)]:
            out.extend([(law*x*slope*weight).sum(),(law*weight).sum()])
    return np.array(out).reshape(6,2)
def sign(a,Q=q):
    # Minimize pressure numerator B*pi*p/2. For each radius the angular dependence is quadratic.
    y,w=quad(64)
    def minrad(r):
        b=np.sqrt(a*a-r*r)
        k,j=g(r*r+(b*y)**2)
        l=b*b*(k@w)
        d=b*b*(j@w)-G(a)
        x=-r if d>=0 else max(-r,1/(Q*d))
        return 1/G(a)+2*Q*x-Q**2*(l+x*x*d)
    return min(minrad(0),minrad(a),minimize_scalar(minrad,bounds=(0,a),method='bounded').fun)
def integrals(h):
    # Miloh's two different approximations for horizontal + vertical and vertical alone.
    def k(p):return h**(1+p)/(1+p)
    c=16*np.sqrt(2)/(9*np.pi)*k(1.5)-23/(9*np.pi**2)*k(2)
    z=4*np.sqrt(2)/np.pi*k(.5)-1.19*k(1)-1.05*k(1.5)
    v=5.5*k(.5)-4.19*k(1)-4.26*k(1.5)
    base=4*np.sqrt(3)*h**1.5
    return {'flatMiloh':np.pi*np.array([q*c,(z-q*q*c)/2]),'verticalMiloh':np.pi*np.array([0,v/2]),
            'parabola':base*np.array([.8*q*h,1])}
def emit(rows,label,t,p,prev,valid):
    b,z=p*unit
    d=(p-prev)*unit
    rows.append(dict(model=label,ms=t,h=t*V/(R*1000),Ix_Ns=-b,Iz_Ns=z,tilt=np.degrees(np.arctan2(b,z)),dIx_Ns=-d[0],dIz_Ns=d[1],intervalTilt=np.degrees(np.arctan2(*d)),status=valid))
def run(n,nt):
    x,w=quad(nt)
    rows=[]
    total=np.zeros((6,2))
    t0=0.
    neg=H(brentq(sign,.01,critical))
    for j in range(1,16):
        t=j*.1
        h=t*V/(R*1000)
        h0=t0*V/(R*1000)
        for key,p in integrals(h).items():
            lim={'flatMiloh':.3,'parabola':.75/q**2,'verticalMiloh':.2}[key]
            emit(rows,key,t,p,integrals(h0)[key],'extrapolation' if h>lim else 'small-depth')
        if h<.49:
            prev=total.copy()
            a0,a1=aof(h0),aof(h)
            for a,da in zip(a0+(a1-a0)*x,w*(a1-a0)):
                total+=force(a,n)*a*G(a)*da
            assert np.isclose(total[3,1],4*a1**3/3,rtol=1.e-8)
            for i,key in enumerate(['sphere','positive','mlm','vSphere','vPositive','vMlm']):
                valid='small-depth'
                if i<3 and h>neg:valid='negative outer pressure'
                if i<3 and h>=limit:valid='turnover breakdown'
                emit(rows,key,t,total[i],prev[i],valid)
        t0=t
    return rows
if __name__=='__main__':
    Path('report').mkdir(exist_ok=True)
    print('U V q scale delay',U,V,q,unit,2/V,flush=True)
    print('breakdown ms sphere',critical,limit,ms(limit),'parabola',ms(.75/q**2),'flat Miloh',ms(.3),'negative sphere',ms(H(brentq(sign,.01,critical))),flush=True)
    for a in [.05,.25,.5,.75]:
        y=force(a,48,True)[0]
        np.testing.assert_allclose(y,[8*q*a**3/3,6*a],rtol=1e-10)
    r0=run(48,10)
    r=run(112,20)
    for row,s in zip(r,r0):
        row.update({name+'Diff':abs(row[name]-s[name]) for name in ['Ix_Ns','Iz_Ns','tilt']})
        if row['model'] in ('sphere','positive','mlm','vMlm','verticalMiloh','parabola','flatMiloh') and round(row['ms']*10) in (1,2,3,5,10,15):
            print(row['model'],round(row['ms'],3),*(round(row[k]*sc,5) for k,sc in [('Ix_Ns',1000),('Iz_Ns',1000),('tilt',1),('tiltDiff',1)]))
    with open('report/q6-reference.csv','w') as stream:
        out=csv.DictWriter(stream,fieldnames=r[0]);out.writeheader();out.writerows(r)
