"""Verify frozen inputs and cross-check the distributed evidence snapshot."""
from pathlib import Path
import hashlib,json,collections
import numpy as np
root=Path(__file__).resolve().parent
rows=json.loads((root/'manifest.json').read_text())
provenance=json.loads((root/'data/provenance.json').read_text())
assert len(rows)==106==provenance['cases']
assert len({r['id'] for r in rows})==106
checked=0
for r in rows:
    for name,want in r['input_hashes'].items():
        path=root/r['input']/name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==want,str(path)
        checked+=1
assert hashlib.sha256((root/'solver/SWEshockFoam.C').read_bytes()).hexdigest()==provenance['solver_sha256']
m=json.loads((root/'data/measurements.json').read_text())
assert set(m)=={r['id'] for r in rows}
for r in rows:
    v=m[r['id']]
    assert v['h_min']>0 and abs(v['time']-r['time'])<1e-8,r['id']
    assert v['n_cells']==r['nx']*r['ny'],r['id']
with np.load(root/'data/figure_data.npz') as data:
    for name in data.files:
        assert np.isfinite(data[name]).all(),name
smoke=root/'generated/analysis/measurements.json'
matched=[]
if smoke.exists():
    fresh=json.loads(smoke.read_text())
    for rid,v in fresh.items():
        for key in ['L1_h','h_error','hu_error','TV_h','h_min','h_max']:
            if key in v and key in m[rid]:
                assert abs(v[key]-m[rid][key])<1e-12,(rid,key)
        matched.append(rid)
print(json.dumps(dict(cases=len(rows),groups=dict(collections.Counter(r['group'] for r in rows)),
    hashed_inputs=checked,solver_hash='verified',finite_snapshot='verified',smoke_matching=matched),indent=2))
