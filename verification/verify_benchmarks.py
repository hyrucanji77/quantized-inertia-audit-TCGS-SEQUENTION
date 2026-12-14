"""Run from a full copy of v13 with Python 3, NumPy and Matplotlib.
The published results stay read-only. All execution takes place in a temporary tree.
"""
from pathlib import Path
import tempfile, shutil, json, hashlib, os, sys, subprocess
import numpy as np
root=Path(__file__).resolve().parents[1]
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def load(f):return json.loads(f.read_text())
def validate(rerun):
    record={}
    prefix='bridge_'
    for n in ['qi_scalar_cassini_check','bridge_partial_local_design','bridge_four_channel_design']:
        p=Path('results')/(n+'.json')
        assert sha(root/p)==sha(rerun/p)
        record[n]={'byte_identical':True,'sha256':sha(root/p)}
    for n in ['synthetic_results','partial_local_results','portfolio_ranks','four_channel_results']:
        p=Path('results')/('bridge_'+n+'.json')
        a=load(root/p); b=load(rerun/p);result={'metadata_only':{}}
        if 'software' in b:
            result['metadata_only']['software']={'archived':a.pop('software'),'regenerated':b.pop('software')}
            assert sha(root/('code/bridge_'+n.replace('results','demo')+'.py'))==b['script_sha256']
        if n in ['synthetic_results','portfolio_ranks']:
            k='checks' if n=='portfolio_ranks' else 'two_channel_portfolio_rank_checks'
            for rank in ['14','18']:
                x=a[k][rank]['gaussian_numerical_check'];y=b[k][rank]['gaussian_numerical_check']
                assert x['numerical_rank']==y['numerical_rank']
                diffs={}
                for f in ['singular_values','rank_tolerance','smallest_retained_singular_value','largest_discarded_singular_value']:
                    u=x.pop(f);v=y.pop(f)
                    if u is None or v is None: assert u==v
                    else:
                        diff=float(np.max(np.abs(np.array(u)-np.array(v))))
                        assert diff<=1e-13,(n,rank,f,diff)
                        diffs[f]=diff
                result['rank_'+rank]={'rank':x['numerical_rank'],'absolute_differences':diffs}
        if n=='four_channel_results':
            assert a['script_sha256']==b.pop('frozen_script_sha256')==sha(root/'verification/bridge_four_channel_generating_v8.py')
            assert b['frozen_design_sha256']==sha(root/'results/bridge_four_channel_design.json')
            for k in ['script_sha256','simulation_started_utc','simulation_completed_utc']:
                result['metadata_only'][k]={'archived':a.pop(k),'regenerated':b.pop(k)}
            regen=b.pop('fixed_design_regeneration_check')
            assert regen['saved_arrays_used_for_simulation']
            result['array_validation']=regen
            samples=b['per_replicate_statistics']
            assert samples==a['per_replicate_statistics']
            assert b['threshold']==np.quantile(samples['threshold_sample']['common_physical_T'],0.95,method='linear')
            for phase,expected in [('null_evaluation',118),('alternative_evaluation',2500)]:
                vals=samples[phase]['common_physical_T']
                count=sum(x>b['threshold'] for x in vals)
                assert (count,len(vals))==(expected,2500)
                result[phase]={'rejections':count,'N':len(vals)}
            result['verified_replicate_arrays']=sum(len(t) for t in samples.values())
        assert a==b,(n,[k for k in a.keys()|b.keys() if a.get(k)!=b.get(k)])
        if 'threshold' in a or 'MC_threshold' in a:result.update(threshold=a.get('threshold',a.get('MC_threshold')),all_replicate_statistics_identical=True)
        if n!='portfolio_ranks':
            if n=='synthetic_results':
                d=a['design_verification']
                num,den=d['identifiable_rank_2_variety_dimension'],d['independent_kernel_capacity']
                assert (num,den,d['capacity_gate_passes'])==(8,27,False)
            elif n=='partial_local_results':
                d=a['verification']
                num,den=d['generic_visible_rank_2_dimension'],a['configuration']['channels']*d['channel_projector_rank']**2
                assert (num,den)==(16,27)
            else:
                d=a['design_verification']
                num,den=d['common_bridge_visible_capacity'],d['conditional_independent_kernel_capacity']
                assert (num,den,d['capacity_gate_passes'])==(8,36,True)
            result['capacity']={'visible':num,'conditional_independent':den,'ratio':num/den,'passes_0p25':num/den<=0.25}
        record[n]=result
    record['status']='PASS'
    (root/'verification/benchmark_comparison.json').write_text(json.dumps(record,indent=2)+'\n')
    print('PASS. All saved simulation statistics reproduced.')
if __name__=='__main__':
    if len(sys.argv)>1:validate(Path(sys.argv[1]))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)
            for d in ['scripts','code','figures','results']:shutil.copytree(root/d,dest/d)
            for p in (dest/'results').glob('*.json'):
                if not p.name.endswith('_design.json'):p.unlink()
            for p in (dest/'figures').glob('*.pdf'):p.unlink()
            env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLBACKEND='Agg')
            for name in ['scripts/qi_scalar_response.py','scripts/qi_capacitor_scaling.py','scripts/qi_scalar_cassini_check.py',
                         'code/bridge_synthetic_demo.py','code/bridge_partial_local_demo.py','code/bridge_four_channel_demo.py']:
                if name.startswith('code/bridge_') and 'synthetic' not in name:
                    subprocess.run([sys.executable,name,'--design-only'],check=True,cwd=dest,env=env)
                subprocess.run([sys.executable,name],check=True,cwd=dest,env=env)
            assert len(list((dest/'figures').glob('*.pdf')))==5
            validate(dest)
