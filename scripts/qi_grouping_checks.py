"""Test the alpha Cen grouping calculation in section 9.3. Python 3.9+.
Masses from Table 1 of arXiv:1611.03495v3, orbit from Table 1 of
arXiv:1610.06079v1. All acceleration ratios are in units of a_Q.
This tests the conditional componentwise prescription, without fitting an orbit.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from math import cos, sin, sqrt, pi, fsum, isclose
from pathlib import Path
import json

mA,mB,mP,mAB = 1.1055,0.9373,0.1221,2.0429
M=mA+mB+mP
period,e=79.929,0.5208
lumped=(mAB-mP)/(mAB+mP)
inner,outer=(mA-mB)/M,mP/M
floor=(mA-mB-mP)/M
def unit(z):
    assert abs(z)>0
    return z/abs(z)

def resolved(u,eps):
    # Complex numbers are Cartesian vectors in the plane of the three positions.
    # Outer distance = 1, outer direction = +x, AB barycentre at the origin.
    a,b,p=-eps*mB/(mA+mB)*u,eps*mA/(mA+mB)*u,1+0j
    def force(x,y,m,n):
        return m*n*(y-x)/abs(y-x)**3
    ab=force(a,b,mA,mB)
    ap=force(a,p,mA,mP)
    bp=force(b,p,mB,mP)
    return (mA*unit(ab+ap)+mB*unit(bp-ab)+mP*unit(-ap-bp))/M

def test():
    assert isclose(inner-outer,floor,abs_tol=1e-14) and floor>0
    assert [round(x,5) for x in (inner,outer,floor,inner+outer,-e*inner)]==[.07769,.05640,.02129,.13409,-.04046]
    assert round(lumped,4)==.8872 and round(lumped/outer,2)==15.73
    # Vary the mutual angle, with no claim about the actual orbital phases.
    scans=[]
    for eps in (.04,.02,.01,.005,.0025,.00125):
        diffs=[]; norms=[]
        for j in range(721):
            theta=pi*j/720
            u=complex(cos(theta),sin(theta))
            actual=resolved(u,eps)
            assert floor-1e-14<=abs(actual)<=1+1e-14
            norms.append(abs(actual))
            diffs.append(abs(actual-(inner*u-outer)))
        scans.append(dict(epsilon=eps,minimum=min(norms),maximum=max(norms),
                          max_vector_error=max(diffs),error_over_eps_squared=max(diffs)/eps**2))
    ratios=[a['max_vector_error']/b['max_vector_error'] for a,b in zip(scans,scans[1:])]
    assert all(3.9<x<4.1 for x in ratios)
    # Independent quadrature at uniformly spaced times by solving Kepler's equation.
    n=8192; vectors=[]
    for k in range(n):
        mean=2*pi*(k+.5)/n
        E=mean
        for _ in range(10):
            E-=(E-e*sin(E)-mean)/(1-e*cos(E))
        assert abs(E-e*sin(E)-mean)<3e-15
        vectors.append(unit(complex(cos(E)-e,sqrt(1-e*e)*sin(E))))
    avg=complex(fsum(z.real for z in vectors),fsum(z.imag for z in vectors))/n
    assert abs(avg+e)<1e-13
    return dict(masses_solar=dict(A=mA,B=mB,P=mP,AB_printed=mAB),resolved_mass=M,
        lumped_along_AB_to_P=lumped,resolved_along_A_to_B=inner,resolved_along_AB_to_P=-outer,
        lumped_over_proxima_term_only=lumped/outer,exact_lower_bound=floor,
        leading_orientation_envelope=[inner-outer,inner+outer],
        keplerian_reference=dict(period_years=period,eccentricity=e,uniform_time_samples=n,
        mean_inner_periapsis_axis=avg.real*inner,mean_inner_transverse=avg.imag*inner,
        analytic_mean_periapsis_axis=-e*inner),samples_per_epsilon=721,full_force_scans=scans,
        error_ratios_on_halving_epsilon=ratios,scope='Prescribed b=0 response per star. Illustrative geometry only.')
if __name__=='__main__':
    result=test()
    file=Path(__file__).resolve().parents[1]/'results/qi_grouping_checks.json'
    file.write_text(json.dumps(result,indent=2)+'\n')
    print(file.name, 'PASS',result['error_ratios_on_halving_epsilon'])
