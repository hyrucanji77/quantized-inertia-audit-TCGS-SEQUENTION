"""Reproduce the supported-carrier calculation in sections 12 and 15.4.
All scalars are SI. Uses Python 3.9+ standard library only. No instrument data.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from pathlib import Path
from decimal import Decimal as D, localcontext
from math import cos, pi, fsum, sqrt, isclose
import json

def response(x,z,b,q):
    # x,z are components of the total force per reference mass.
    # Find the positive root by bisection, then align with the force.
    g=(x*x+z*z).sqrt()
    assert g>0 and b>=0
    lo,hi=g,g+q
    for _ in range(165):
        mid=(lo+hi)/2
        if mid*(1-q/(mid+b))>g:hi=mid
        else:lo=mid
    a=(hi+lo)/2
    return x*a/g,z*a/g

def check_scale(theta):
    A=D('9.8')
    q=2*D(299792458)**2/theta
    bound=q/(4*A-q)
    cases=[]
    for b in [D(0),q,A/10,A,10*A,100*A]:
        g=A*(1-q/(A+b))
        chiL=1/(1-q*b/(A+b)**2)
        chiT=1/(1-q/(A+b))
        assert 0<=chiL-1<=bound+D('1e-48')
        assert abs(chiL-1-bound)<D('1e-48') if b==A else chiL-1<bound
        assert chiL==1 if b==0 else chiL>1
        delta=((g+b+q)**2-4*q*b).sqrt()
        assert abs((1+(g+b+q)/delta)/2-chiL)<D('1e-47')
        assert abs(response(D(0),g,b,q)[1]-A)<D('1e-47')
        step=D('1e-11')
        xp=response(step,g,b,q)
        xm=response(-step,g,b,q)
        zp=response(D(0),g+step,b,q)
        zm=response(D(0),g-step,b,q)
        slopes=[(zp[1]-zm[1])/(2*step),(xp[0]-xm[0])/(2*step)]
        assert xp[1]==xm[1] and zp[0]==zm[0]==0
        err=max(abs(slopes[0]-chiL),abs(slopes[1]-chiT))
        assert err<D('1e-32')
        cases.append(dict(b=float(b),force_per_mass_base=float(g),
                          longitudinal_excess=float(chiL-1),transverse_excess=float(chiT-1),
                          max_abs_finite_difference_error=float(err)))
    assert max(cases,key=lambda x:x['longitudinal_excess'])['b']==9.8
    return dict(theta_m=float(theta),a_Q=float(q),A_over_a_Q=float(A/q),
                longitudinal_max=float(bound),cases=cases)

def harmonics():
    A=9.8
    v=1e-4
    n=4096
    def change(x):
        # Rationalized change to avoid subtracting two nearly equal numbers.
        return x*x/(sqrt(A*A+x*x)+A)
    phases=[2*pi*j/n for j in range(n)]
    def coefficient(freq):
        return (2 if freq else 1)*fsum(change(v*cos(t))*cos(freq*t) for t in phases)/n
    dc,first,second=map(coefficient,range(3))
    leading=v*v/(4*A)
    for a in [dc,second]:assert isclose(a,leading,rel_tol=5e-11)
    assert abs(first)<1e-24
    assert isclose(change(v)/change(v/2),4,rel_tol=5e-11)
    # Add synchronous vertical leakage and recover its first harmonic.
    def tilted(t):
        x=v*cos(t)
        d=x*1e-6
        return d+x*x/(sqrt((A+d)**2+x*x)+A+d)
    leak=2*fsum(tilted(t)*cos(t) for t in phases)/n
    assert isclose(leak,v*1e-6,rel_tol=1e-10)
    return dict(peak_acceleration=v,samples=n,leading_change=leading,
                exact_dc=dc,first_harmonic=first,second_harmonic=second,
                vertical_leakage_fraction=1e-6,first_harmonic_with_leakage=leak)

def check():
    with localcontext() as ctx:
        ctx.prec=55
        data=[check_scale(D(t)) for t in ('8.8e26','2.7e26')]
    return dict(A=9.8,units='SI',susceptibility='Normalized by multiplying by m. Illustrative isotropic extension only.',
                scales=data,geometry=harmonics(),status='PASS')

if __name__=='__main__':
    file=Path(__file__).resolve().parents[1]/'results/bridge_support_checks.json'
    data=check()
    file.write_text(json.dumps(data,indent=2)+'\n')
    print(data['status'],data['geometry'])
