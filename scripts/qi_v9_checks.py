"""Independent scalar and catalogue checks for the v9 audit. Standard library only.
Run from any directory. No MCMC, population fit, catalogue query or network access.
Copyright 2026 Henry Arellano-Peña, CC BY 4.0. Sources are listed in inputs/README.md.
"""
from pathlib import Path
from math import sqrt, log10, hypot, cos, radians, isclose, fsum, exp, log
from statistics import median
from collections import Counter
import json, csv

ROOT = Path(__file__).resolve().parents[1]
I = ROOT / 'inputs'
R = ROOT / 'results'
R.mkdir(exist_ok=True)
p = json.loads((I/'qi_v9.json').read_text())
tol = p['relative_tolerance']
def check(x,y,atol=0):
    if not isclose(x,y,abs_tol=atol,rel_tol=tol):
        raise AssertionError((x,y,atol))
def read(name):
    with (I/name).open(newline='') as f:
        return list(csv.DictReader(f))
def key(x):
    return x['gaia_a'],x['gaia_b']
c=p['c_m_per_s']
theta=p['theta_later_m']
aq=2*c*c/theta
out={'aQ_m_s2':{str(t):2*c*c/t for t in p['theta_m']},
     'tolerances':{'relative':tol,'km_s_rounded_tables':p['display_rounding_tolerance_km_s']}}
# g and gbar are in units of aQ. Test both forward and inverse relations.
def roots(x):
    return ((x+sqrt(x*x+4*x))/2, sqrt(x*x+x))
maps=[]
for j in range(-80,81):
    x=10**(j/10)
    g,h=roots(x)
    check(g*g,x*(g+1));check(h*h,x*(x+1))
    check(g*g/(1+g),x);check(2*h*h/(1+hypot(1,2*h)),x)
    check(g/x,0.5+sqrt(0.25+1/x));check(h/x,sqrt(1+1/x))
    if j in [-80,-20,0,20,80]:
        maps.append(dict(x=x,acceleration_ratios=[g/x,h/x],speed_ratios=[sqrt(g/x),sqrt(h/x)],
            excesses_in_aQ=[2/(sqrt(1+4/x)+1),1/(sqrt(1+1/x)+1)]))
check(roots(1)[0],(1+sqrt(5))/2);check(roots(1)[1],sqrt(2))
out['transition_161_cases_selected']=maps
# Recover component and relative speeds by solving the component force law.
GM=p['G_SI']*p['test_mass_per_star_kg']
circ=[]
for ex in p['gN_log10_SI']:
    gn=10**ex
    d=sqrt(2*GM/gn)
    u=GM/d
    v2=u+hypot(u,sqrt(8*GM*c*c/theta))
    a=v2/(2*d)
    check(a*a/(a+aq),GM/d**2)
    ratio=v2/(2*u)
    check(ratio,(1+sqrt(1+8*aq/gn))/2)
    check(ratio*(ratio-1),2*aq/gn)
    circ.append(dict(log10_gN_SI=ex,d_m=d,v_relative_m_s=sqrt(v2),
                gamma_circ=ratio,Gamma_circ=0.5*log10(ratio)))
out['circular_equal_mass_boundary_values']=circ
gam=[]
for n,m,lo,hi in p['gamma_rows_N_median_minus_plus']:
    val=10**(2*m)
    check(log10(sqrt(val)),m)
    gam.append(dict(N=n,Gamma=m,gamma=val,
                    approximate_half_widths_from_rounded_95p4_bounds=[(val-10**(2*(m-2*lo)))/2,(10**(2*(m+2*hi))-val)/2],subtract_if_endpoint_mapped=val-10**(2*(m-lo)),
                    add_if_endpoint_mapped=10**(2*(m+hi))-val,
                    note='Endpoint transforms only. The authors halve the distances to formal bounds.'))
assert [round(v,2) for v in gam[0]['approximate_half_widths_from_rounded_95p4_bounds']]==[.14,.24]
out['Gamma_conversions']=gam
pairs=[]
for i,ma,mb,s,vp,vr,v,ve,raw,cor,sraw,scor in p['pairs']:
    vcalc=hypot(vp,vr)
    vmax=sqrt(2*p['GM_sun_nominal_m3_s2']*(ma+mb)/(1000*s*p['au_m']))/1000
    for x,y in [(v,vcalc),(ve,vmax)]:check(x,y,p['display_rounding_tolerance_km_s'])
    pairs.append(dict(id=i,v_from_components_km_s=vcalc,escape_upper_km_s=vmax,
            eta_s_from_rounded_inputs=v/vmax,min_mass_multiplier_at_s=(v/vmax)**2,
            raw_plus_atmosphere_km_s=raw+cor,remaining_shift_km_s=vr-raw-cor,
            sigma_quadrature_km_s=hypot(sraw,scor)))
out['escape_checks']=pairs
def shapes(z):
    return [1,1+z,sqrt(p['omega_m']*(1+z)**3+1-p['omega_m'])]
out['shape_order']=['constant','1+z','H(z)/H(0)']
out['redshift']=[]
for z in p['redshifts']:
    f=shapes(z);v=[x**.25 for x in f]
    check(v[1]**4,1+z);check(2*c*c/(theta/(1+z)),aq*f[1])
    out['redshift'].append(dict(z=z,scale=f,deep_fixed_mass_speed=v,fixed_speed_delta_log10_mass=-log10(1+z)))
# Same weights, same four points, one free amplitude, no local anchor.
bins=p['alcock_table1_z_a_lower_upper_1e-10_SI']
fits=[]
for j in range(3):
    wxy=[(4/(lo+hi)**2,shapes(z)[j],y) for z,y,lo,hi in bins]
    denom=fsum(w*x*x for w,x,y in wxy)
    A=fsum(w*x*y for w,x,y in wxy)/denom
    chi=fsum(w*(y-A*x)**2 for w,x,y in wxy)
    check(fsum(w*x*(y-A*x) for w,x,y in wxy),0,2e-12)
    fits.append(dict(A_in_1e_minus10_SI=A,conditional_sigma_A=1/sqrt(denom),
            chi2_3df=chi,chi2_if_errors_divided_by_1p96=chi*1.96**2))
out['illustrative_shape_fits']=fits
# The derivative is taken before the matching of the argument. Invert each law
# directly at fixed input. Independently evaluate the monopole from A inverse.
checks=[]
for y in [.1,1,1.8,10]:
    for j,(mu,L) in enumerate([(y/(1+y),1/(1+y)),(2*y/(1+hypot(1,2*y)),1/hypot(1,2*y))]):
        b=y*mu
        def logg(t):return log(exp(t)*roots(b/exp(t))[j])
        h=1e-4
        D=(logg(-2*h)-8*logg(-h)+8*logg(h)-logg(2*h))/(12*h)
        A=[mu,mu,mu*(1+L)]
        def gr(k):return 1/sqrt(A[0]*A[1]*A[2])/sqrt(1/A[k])
        r=gr(0)/gr(2)
        check(r,1/sqrt(1+L));check(D,L/(1+L),1e-10);check(D,1-r*r,1e-10)
        checks.append(dict(map=j+1,y=y,S_numerical=D,R_matrix=r,residual=D+r*r-1))
out['geometry_control']={'abs_tol':1e-10,'log_step':1e-4,'checks':checks}
# Gaia IDs are strings. No membership decision based on velocities.
tab=read('chae_table2_crosswalk.csv')
J={key(t):t for t in tab}
V={k for k,t in J.items() if not t['v2_merits'].startswith('None')}
C={k for k,t in J.items() if not t['journal_merits'].startswith('None')}
S=read('st_public_inputs_subset.csv')
B={key(t) for t in S}
assert len(J)==len(tab)==75 and len(V)==len(C)==len(B)==len(S)==36 and B<=J.keys()
def ids(ks):return sorted(int(J[k]['journal_id']) for k in ks)
assert ids(B-C)==[4,6,28,75] and ids(C-B)==[25,38,45,72]
assert ids(B-V)==[4,6,28] and ids(V-B)==[25,38,45]
assert ids(V-C)==[75] and ids(C-V)==[72]
logs=[float(J[k]['log10_gN_SI']) for k in C]
merit1={k for k in C if '1' in J[k]['journal_merits']}
low={k for k in C if float(J[k]['log10_gN_SI'])< -9.5}
assert len(merit1)==10 and len(low)==25 and len(merit1&low)==6
assert max(logs)==-9.12 and min(logs)==-10.99
out['membership']={'clean_by_primary_RV':dict(Counter(J[k]['journal_rv_source'] for k in C)),
 'journal_log_range':[min(logs),max(logs)],'N_below_minus9p5':len(low),
 'journal_merit1':ids(merit1),'journal_low_merit1':ids(merit1&low),
 'public_vs_journal':[len(B&C),ids(B-C),ids(C-B)],'public_vs_v2':[len(B&V),ids(B-V),ids(V-B)],
 'comparison_field_order':['common_count','public_only','comparison_only']}
rows=[]
for row in S:
    k=key(row)
    a,b=[float(row['parallax_'+z]) for z in 'ab']
    d=500*(1/a+1/b)
    sd=hypot(*[500*float(row['parallax_error_'+z])/float(row['parallax_'+z])**2 for z in 'ab'])
    ra,da,rb,db=[radians(float(row[x])) for x in ['ra_a','dec_a','ra_b','dec_b']]
    theta_s=hypot((rb-ra)*cos((da+db)/2),db-da)
    s=d*theta_s
    frac=max(.05,sd/s)
    check(sd/d,theta_s*sd/s)
    rows.append(dict(id=J[k]['journal_id'],journal=int(k in C),preprint_v2=int(k in V),
       D_pc=d,sigma_D_pc=sd,angle_rad=theta_s,s_pc=s,
       code_fraction=frac,distance_only_fraction=sd/d,default_mass_count=sum(not row['mass_'+z] for z in 'ab')))
with (R/'qi_v9_separations.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
fr=[x['code_fraction'] for x in rows]
fd=[x['distance_only_fraction'] for x in rows]
assert sum(x>1 for x in fr)==24
check(median(fr),1.87614531766,1e-9);check(median(fd),0.000880992481714,1e-13)
out['released_code_check']={'N':len(fr),'code_fraction_median':median(fr),'code_gt_one':sum(x>1 for x in fr),
  'distance_only_fraction_median':median(fd),'missing_mass_fields':sum(x['default_mass_count'] for x in rows)}
# In the geometric branch R=I and true anomaly zero give a unit vector along x.
# Sightline (sqrt(3)/2,1/2,0) projects it to half length, despite deprojection factor 1.
check(sqrt(1-(sqrt(3)/2)**2),.5)
out['projection_example']={'geometric_denominator':1,'projected_to_input_ratio':.5}
out['status']='PASS'
(R/'qi_v9_checks.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print(json.dumps(out,indent=2))
