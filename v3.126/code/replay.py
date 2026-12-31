"""Repeat the eleven verification logs. Use --quick to skip direct126 only."""
import limit
from pathlib import Path
import subprocess, sys
root=Path(__file__).resolve().parents[1]
assert sys.argv[1:] in ([],['--quick'])
names=['cubics122','poles126','identities126','real126','eliminate126','special126',
       'half126','negative126','documents','pdf_check','direct126']
if sys.argv[1:]:
    names.pop()
for key in names:
    out=subprocess.check_output([sys.executable,'-B',str(root/'code'/(key+'.py'))],cwd=root)
    log=(root/'results'/(key+'.log')).read_bytes()
    assert out.replace(b'\r\n',b'\n')==log.replace(b'\r\n',b'\n'),key
    print(key,'OK',flush=True)
print('Matched',len(names),'verification logs.')
