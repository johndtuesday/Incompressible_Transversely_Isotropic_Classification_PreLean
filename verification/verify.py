"""Reproduce the symbolic and paired-view checks."""
import subprocess,sys
from pathlib import Path
base=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Run the checks with Python assertions enabled.')
for name in ['identities','atlas_checks','cartesian','sheet','branches','geometry','rows','euler','saddle','twist','shear','compatibility','round_audit','three','axis_audit','orbits','exceptional','cone_checks','links','one','disk_audit','review_links','comparisons','continuation','paired']:
    call=['code/layouts.py','--check'] if name=='paired' else ['code/'+name+'.py']
    result=subprocess.run([sys.executable,'-B',*call],cwd=base,check=True,
                          stdout=subprocess.PIPE,text=True)
    print(result.stdout,end='',flush=True)
    if result.stdout.strip()!=(base/('checks/'+name+'.txt')).read_text().strip():
        raise ValueError('Expected results differ for '+name)
print('Reproduced twenty-four groups of algebraic checks and the six paired-view checks.')
