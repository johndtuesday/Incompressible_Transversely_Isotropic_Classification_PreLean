"""Repeat the two-dimensional grid integrations and check the recorded diagnostics."""
from solve import study,examples
import multiprocessing as mp
from pathlib import Path
import math
def parse(report):
    rows={}
    for line in report.strip().splitlines():
        k,n,*words=line.split()
        rows[k,int(n)]={a:float(b) for a,b in (w.split('=') for w in words)}
    return rows
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    ref=parse((root/'checks/numerical.txt').read_text())
    with mp.Pool(4) as pool:
        now=parse('\n'.join(pool.map(study,examples)))
    assert ref.keys()==now.keys()
    for key,r in now.items():
        assert r.keys()==ref[key].keys()
        for variable,value in r.items():
            assert math.isfinite(value)
            assert math.isclose(value,ref[key][variable],rel_tol=5.e-5,abs_tol=5.e-12),(key,variable,value)
    for name in examples:
        a,b,c=(now[name,n] for n in (32,64,128))
        if name=='shear':
            assert c['shear_err']<2.18e-7 and c['shear_err']<b['shear_err']<a['shear_err']
        else:
            assert c['rms_res']<b['rms_res']<a['rms_res']
            assert c['pathdiff']<b['pathdiff']
        assert c['max_unit']<3.e-16 and c['min_margin']>.16 and c['max_relative_entropy']<1.3e-8
        print(name,'passes on all three grids')
    assert abs(now['cells',128]['ratio']-6.0918)<.0001
    print('All recorded numerical diagnostics reproduced within their tolerances.')
