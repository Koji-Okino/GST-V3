from pathlib import Path
import subprocess,sys,limit
root=Path(__file__).resolve().parents[1]
for key in ['check125','audit125','compare125','reflected125','axes125','constant125','zero125','documents','negative','pdf_check']:
 out=subprocess.check_output([sys.executable,'-B',str(root/'code'/(key+'.py'))],cwd=root)
 assert out.replace(b'\r\n',b'\n')==(root/'results'/(key+'.log')).read_bytes().replace(b'\r\n',b'\n')
 print(key,'OK',flush=True)
