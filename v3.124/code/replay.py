from pathlib import Path
import subprocess,sys,limit
root=Path(__file__).resolve().parents[1]
for key in ['check124','audit124','scale124','documents','negative','pdf_check']:
 out=subprocess.check_output([sys.executable,'-B',str(root/'code'/(key+'.py'))],cwd=root)
 assert out.replace(b'\r\n',b'\n')==(root/'results'/(key+'.log')).read_bytes().replace(b'\r\n',b'\n')
 print(key,'OK',flush=True)
