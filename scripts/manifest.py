"""Check tracked release payloads using only the standard library."""
from pathlib import Path
import hashlib
import sys

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / 'SHA256SUMS'

def digest(file):
    with file.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def verify():
    listed=set()
    for row in FILE.read_text(encoding='utf-8').splitlines():
        wanted,name=row.split('  ',1)
        file=ROOT/name
        if (not file.resolve().is_relative_to(ROOT) or name in listed or file.is_symlink()
                or not file.is_file() or digest(file)!=wanted):
            raise SystemExit(f'Check failed for {name}')
        listed.add(name)
    if 'README.md' not in listed or 'release/Transverse_Isotropy.pdf' not in listed:
        raise SystemExit('Incomplete manifest')
    print(f'Checked {len(listed)} SHA-256 entries.')

def refresh():
    import subprocess
    names=subprocess.check_output(['git','ls-files','-z'],cwd=ROOT).decode('utf-8').split('\0')
    if 'README.md' not in names:
        raise SystemExit('Run this in a checkout after staging all intended paths.')
    lines=[digest(ROOT/n)+'  '+n+'\n' for n in sorted(names) if n and n!='SHA256SUMS']
    FILE.write_bytes(''.join(lines).encode('utf-8'))
    verify()

if __name__=='__main__':
    if sys.argv[1:]==['--refresh']:
        refresh()
    elif sys.argv[1:]:
        raise SystemExit('Run manifest.py with no arguments or --refresh')
    else:
        verify()
