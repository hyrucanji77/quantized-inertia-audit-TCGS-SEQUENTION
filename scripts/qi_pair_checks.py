"""Dimensionless checks for the aligned two-body extensions in sections 9.3–9.4.
Only the Python standard library is required. Run with assertions enabled.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from math import sqrt, isclose
from pathlib import Path
import json
def check():
    close=lambda x,y: isclose(x,y,abs_tol=2e-12,rel_tol=2e-12)
    cases=[]
    for m1,m2 in [(1,1),(2.0429,0.1221),(0.1221,2.0429),(1,.66),(1,.1)]:
        for F in [0.0001,.1,1,10,1000]:
            for b in [0.,1.]:
                # Unit acceleration scale. Solve the component law by bisection.
                def root(m):
                    lo,hi=0.,1+2*F/m
                    for _ in range(96):
                        x=(lo+hi)/2
                        if x*(1-1/(x+b))>F/m: hi=x
                        else: lo=x
                    return (hi+lo)/2
                a1,a2=root(m1),root(m2)
                pdot=m1*a1-m2*a2
                rhs=m1-m2 if b==0 else F*(sqrt(1+4*m1/F)-sqrt(1+4*m2/F))/2
                assert close(pdot,rhs)
                if b==0:
                    assert close((a1+a2)-F*(1/m1+1/m2),2.)
                    q=min(m1,m2)/max(m1,m2)
                    assert close(abs(pdot)/(m1+m2),(1-q)/(1+q))
                cases.append(dict(m1=m1,m2=m2,F=F,b=b,pdot=pdot,analytic=rhs))
    # Eq. 13 and printed Eq. 14 of arXiv:1610.06787v1, in units hbar=c=1.
    m1,ell1,ell2=5.,4.,2.
    dm13=1/ell1-1/ell2
    dm14=1/ell2-1/ell1
    assert m1+1/ell1==m1+dm13+1/ell2 and dm14==-dm13 and dm13<0
    return dict(status='PASS',n=len(cases),proxima_mass_ratio_factor=(2.0429-.1221)/(2.0429+.1221),
                preprint_eq13_dm=dm13,preprint_eq14_dm=dm14,cases=cases)
if __name__=='__main__':
    data=check()
    path=Path(__file__).resolve().parents[1]/'results'/'qi_pair_checks.json'
    path.write_text(json.dumps(data,indent=2)+'\n')
    print(data['status'],data['n'],data['proxima_mass_ratio_factor'])
