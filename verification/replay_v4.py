"""Recompute the original three-channel summary without touching either archived run."""
import tempfile,os,subprocess,sys,shutil,json,hashlib
from pathlib import Path
from math import isclose
here=Path(__file__).resolve().parent
def read(f):return json.loads(f.read_text())
with tempfile.TemporaryDirectory() as tmp:
    work=Path(tmp)/'code'
    work.mkdir()
    script=here/'v4'/'bridge_synthetic_demo.py'
    shutil.copyfile(script,work/script.name)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLBACKEND='Agg')
    subprocess.run([sys.executable,str(work/script.name)],cwd=tmp,env=env,check=True,stdout=subprocess.DEVNULL)
    baseline=here/'v4'/'bridge_synthetic_results.json'
    a=read(baseline)
    c=read(work/baseline.name)
    assert c.keys()==a.keys()
    assert all(isclose(c[k],a[k],rel_tol=1e-12,abs_tol=1e-13) for k in a)
    d=read(here.parent/'results'/baseline.name)
    null=d['statistic_arrays']['evaluation_null']
    count=sum(v>d['threshold'] for v in null)
    assert a['empirical_size']==c['empirical_size']==129/2500 and (count,len(null))==(128,2500)
    result={'status':'PASS','v4':{'sha256':hashlib.sha256(script.read_bytes()).hexdigest(),
      'identical_summary_bytes':baseline.read_bytes()==(work/baseline.name).read_bytes(),
      'null_count':129,'n':2500,'size':c['empirical_size'],'threshold':c['threshold']},
      'current':{'experiment':d['configuration']['experiment_id'],'sha256':d['script_sha256'],
      'null_count':count,'n':len(null),'size':count/len(null),'threshold':d['threshold']}}
    (here/'three_channel_history.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
