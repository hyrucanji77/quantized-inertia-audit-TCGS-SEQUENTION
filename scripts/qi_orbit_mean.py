"""Section 9.3. Central values, no uncertainty model or QI orbit fit.
ICRS directions and parallaxes at 1991.25 from Kervella et al. (2017) Table 2.
Inner solution from Kervella et al. (2016) Tables 1 and A.1. Sightline sign
checked against Akeson et al. (2021), Figure 5. Python 3.9+ standard library.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from math import sin,cos,radians,degrees,pi,acos,atan2,sqrt,hypot,fsum
from pathlib import Path
import json

def dot(x,y):return fsum(a*b for a,b in zip(x,y))
def norm(x):return sqrt(dot(x,x))
def unit(x):return tuple(a/norm(x) for a in x)
def combine(s,x,t,y):return tuple(s*a+t*b for a,b in zip(x,y))
def sight(ra,dec):
    return (cos(ra)*cos(dec),sin(ra)*cos(dec),sin(dec))

ra=radians(15*(14+39/60+40.2068/3600))
dec=-radians(60+50/60+13.673/3600)
raP=radians(15*(14+29/60+47.7474/3600))
decP=-radians(62+40/60+52.868/3600)
sAB,sP=sight(ra,dec),sight(raP,decP)
east=(-sin(ra),cos(ra),0)
north=(-cos(ra)*sin(dec),-sin(ra)*sin(dec),cos(dec))
frame=(east,north,sAB)
sep=combine(1000/768.77,sP,-1000/747.17,sAB)
n=tuple(dot(unit(sep),v) for v in frame)
O,w,i=map(radians,[205.064,232.006,79.320])
e=.5208
period=79.929
def sky(angle):
    return (sin(O)*cos(angle)+cos(O)*sin(angle)*cos(i),
            cos(O)*cos(angle)-sin(O)*sin(angle)*cos(i),
            sin(angle)*sin(i))
p=sky(w)
q=sky(w+pi/2)
def eccentric(M):
    E=M
    for _ in range(10):E-=(E-e*sin(E)-M)/(1-e*cos(E))
    assert abs(E-e*sin(E)-M)<3e-15
    return E
def radius(E):
    return combine(cos(E)-e,p,sqrt(1-e*e)*sin(E),q)
def at(year):return eccentric((year-1955.604)*2*pi/period)
def radial(year):
    E=at(year)
    v=combine(-sin(E),p,sqrt(1-e*e)*cos(E),q)
    # Line-of-sight velocity (away positive), in units of 2 pi a / P.
    return v[2]/(1-e*cos(E))

def check():
    for v in (p,q,n):assert abs(norm(v)-1)<1e-13
    assert abs(dot(p,q))<1e-13
    x,y,z=radius(at(2014.5426))
    pa=degrees(atan2(x,y))%360
    rho=17.592*hypot(x,y)
    assert abs(pa-282.91)<.15 and abs(rho-4.208)<.01
    years=[2008,2010,2012,2014,2016]
    rv=list(map(radial,years))
    assert all(b<a for a,b in zip(rv,rv[1:]))
    A,B,P=1.1055,.9373,.1221
    M=A+B+P
    c,k=(A-B)/M,P/M
    h=e*c
    cosine=dot(p,n)
    mean=combine(-h,p,-k,n)
    analytic=sqrt(h*h+k*k+2*h*k*cosine)
    assert abs(norm(mean)-analytic)<1e-14
    # Cross-check dot product in the original ICRS frame.
    p_icrs=tuple(fsum(p[j]*frame[j][l] for j in range(3)) for l in range(3))
    assert abs(dot(unit(sep),p_icrs)-cosine)<1e-14
    # Time quadrature of the leading acceleration vectors, not their magnitudes.
    N=8192
    samples=[combine(c,unit(radius(eccentric(2*pi*(j+.5)/N))),-k,n) for j in range(N)]
    vector=tuple(fsum(v[j] for v in samples)/N for j in range(3))
    assert norm(combine(1,mean,-1,vector))<1e-13
    assert abs(k-h)<analytic<h+k and round(analytic,5)==.06876
    assert round(degrees(acos(cosine)),1)==91.1
    return dict(epoch=1991.25,components=['east','north','away'],separation_pc=norm(sep),
                outer_direction=n,inner_periapsis=p,cosine=cosine,angle_deg=degrees(acos(cosine)),
                relative_PA_deg_2014_5426=pa,separation_arcsec_2014_5426=rho,
                years=years,relative_RV_units_2pi_a_over_period=rv,
                h=h,k=k,orientation_envelope=[abs(k-h),k+h],mean_vector_units_aQ=mean,
                norm_of_mean=analytic,numerical_norm_of_mean=norm(vector),
                mean_of_norms=fsum(norm(v) for v in samples)/N,time_samples=N,
                assumption='Leading order in separation ratio, fixed outer direction and Keplerian inner motion.',
                status='PASS')
if __name__=='__main__':
    file=Path(__file__).resolve().parents[1]/'results/qi_orbit_mean.json'
    data=check()
    file.write_text(json.dumps(data,indent=2)+'\n')
    print(data['status'],data['norm_of_mean'],data['mean_of_norms'])
