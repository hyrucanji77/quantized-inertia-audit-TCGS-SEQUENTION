"""Section 15.4 capacity checks. These are hypotheses about observable ranks.
No device response, covariance, power or observed signal is inferred.
Copyright 2026 Henry Arellano-Peña. CC BY 4.0.
"""
from fractions import Fraction
from pathlib import Path
import json

def counts(channels,affine=False,extra=0):
    # One fixed visible 3 x 3 rank-two bridge. For the affine example assume
    # three identifiable common intercept directions independent of the slopes.
    D_br=2*(3+3-2)+(3 if affine else 0)
    D_ind=channels*(3*3+(3 if affine else 0))
    D_tot=D_br+extra
    rho=Fraction(D_tot,D_ind)
    return dict(channels=channels,affine=affine,additional_visible_dimensions=extra,
                D_tot=D_tot,D_ind=D_ind,ratio=str(rho),passes=rho<=Fraction(1,4))

def test():
    assert next(c for c in range(1,20) if counts(c)['passes'])==4
    assert not counts(2)['passes'] and not counts(3)['passes']
    assert counts(4)['ratio']=='2/9' and counts(4)['passes']
    assert counts(4,extra=1)['passes'] and not counts(4,extra=2)['passes']
    assert counts(4,True)['ratio']=='11/48' and counts(4,True)['passes']
    assert not counts(3,True)['passes']
    return dict(rho_max='1/4',derivative_only=[counts(c) for c in (2,3,4)],
                nuisance_examples=[counts(4,extra=i) for i in (1,2)],
                affine=[counts(c,True) for c in (2,3,4)],
                withheld_carriers_counted=0,free_fall_atom_channel_counted=False,
                qualification='The four carriers and separate transfer carrier require independent physical validation.')
if __name__=='__main__':
    file=Path(__file__).resolve().parents[1]/'results/bridge_portfolio_checks.json'
    file.write_text(json.dumps(test(),indent=2)+'\n')
    print(file.name,'PASS')
