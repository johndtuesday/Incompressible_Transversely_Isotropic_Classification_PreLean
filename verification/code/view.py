"""Make the disk comparison. All numerical quantities are stored locally."""
import base64,json
from samples import *
root=Path(__file__).resolve().parents[1]
def pack(U):
    assert abs(U).max()<6.55
    return base64.b64encode(np.rint(U*5000).astype('<i2').tobytes()).decode()
def encode(key,folder):
    d=read(key,folder)
    if key in ['normal','cells']:verify(d,key)
    P,N,D,V=[d[s] for s in ('P','N','D','V')]
    # Full precision paths in memory, 65 matching sections in the viewer.
    step=(len(P)-1)//64
    assert len(P[::step])==len(V)==len(D)==65
    return dict(count=P.shape[-1],P=pack(P[::step]),N=pack(N[::step]),
                field=pack(V[:,:2]),color=pack(D))
if __name__=='__main__':
    import sys
    folder=sys.argv[1] if len(sys.argv)>1 else None
    payload={k:encode(k,folder) for k in ['normal','cells','shear','cross']}
    tmpl=(root/'code/fibers.template').read_text()
    (root/'offline/Fibers.html').write_text(tmpl.replace('__DATA__',json.dumps(payload)))
