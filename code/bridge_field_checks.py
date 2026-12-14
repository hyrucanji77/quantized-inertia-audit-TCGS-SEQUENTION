"""Check the matched AQUAL and QUMOND external-field predictions in section 15.4.
Uses dimensionless units. Only the Python standard library is needed.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from math import sqrt, log, exp, isclose
from pathlib import Path
import json
def main():
    # Newtonian acceleration in units of a*. Each inverse solves g_N=g mu(g).
    inverse=[lambda x:(x+sqrt(x*x+4*x))/2, lambda x:sqrt(x*x+x)]
    mu=[lambda y:y/(1+y),lambda y:2*y/(1+sqrt(1+4*y*y))]
    dt=1.e-5
    def slope(f,x):
        return (log(f(x*exp(dt)))-log(f(x*exp(-dt))))/(2*dt)
    def close(x,y):return isclose(x,y,abs_tol=2e-9,rel_tol=2e-9)
    rows=[]
    for j,g in enumerate(inverse):
        for x in [1e-5,.01,.1,1,3,100,1e4]:
            y=g(x)
            assert close(y*mu[j](y),x)
            L=slope(mu[j],y)
            K=slope(lambda z:g(z)/z,x)
            S=slope(lambda scale:scale*g(x/scale),1.)
            # Evaluate the radial derivatives of both monopole potentials.
            def ratio(phi):
                def radial(st):
                    return (phi(1+dt,st)-phi(1-dt,st))/(2*dt)
                return radial(1.)/radial(0.)
            RA=ratio(lambda r,st:-1/(mu[j](y)*r*sqrt(1+L*st**2)))
            RQ=ratio(lambda r,st:-(y/x)*(1+K*st**2/2)/r)
            assert close(K,-S) and close(S,L/(1+L))
            assert close(1-RA**2,S) and close(1-RQ**2,S-S*S/4)
            rows.append(dict(map_index=j+1,y_N=x,L=L,K=K,S=S,R_AQUAL=RA,R_QUMOND=RQ))
    assert close(1/sqrt(2),sqrt(1-.5)) and close(1-.5/2,.75)
    result=dict(status='PASS',step=dt,tolerance=2e-9,L_one=[1/sqrt(2),.75],rows=rows)
    f=Path(__file__).resolve().parents[1]/'results'/'bridge_field_checks.json'
    f.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS',len(rows),'matched points')
if __name__=='__main__':main()
