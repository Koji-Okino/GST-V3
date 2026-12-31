"""Run four positive and eight negative controls in a temporary copy."""
import limit
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree
from subprocess import run
import sys
ROOT=Path(__file__).resolve().parents[1]
def runcheck(tree,command):
    return run([sys.executable,'-B','code/'+command+'.py'],cwd=tree,capture_output=True).returncode
tests=[
 ('wrong sign in R0','boundary',{'code/boundary.py':('assert expand(R+l*Z)','assert expand(R-l*Z)')}),
 ('old vanishing on arc','boundary',{'code/boundary.py':('assert (l*Z).subs(point)==2','assert (l*Z).subs(point)==0')}),
 ('dimension five','boundary',{'code/boundary.py':('assert len(hit)==4','assert len(hit)==5')}),
 ('wrong factor in n-l','alternative',{'code/alternative.py':('n-l-(p-1)','n-l-(p+1)')}),
 ('old equation in both sources','documents',{f:(r'rZ=0,\qquad Y_0Z=rQz,\qquad \ell Z=2(h-r)z^2',r'rZ=Y_0Z=\ell Z=0') for f in ['paper.tex','PROOF_ja.md']}),
 ('mismatched display','documents',{'PROOF_ja.md':(r'\ell Z=2(h-r)z^2',r'\ell Z=2hz^2')}),
 ('wrong DOI','documents',{'ZENODO.md':('25476397','25476398')}),
 ('changed PDF record','pdf_check',{'results/pdf_check.json':('e809a0bd0cef','e809a0bd0ced')})
]
with TemporaryDirectory() as tmp:
 root=Path(tmp)/'copy'
 copytree(ROOT,root)
 for cmd in ['boundary','alternative','documents','pdf_check']:
    assert runcheck(root,cmd)==0,cmd
    print('Pass on unchanged',cmd,flush=True)
 for key,cmd,edits in tests:
    for fn,(a,b) in edits.items():
        s=(root/fn).read_text(encoding='utf-8')
        assert s.count(a)==1,fn
        (root/fn).write_text(s.replace(a,b),encoding='utf-8',newline='\n')
    assert runcheck(root,cmd)!=0,key
    print('Caught',key,flush=True)
    for fn in edits:(root/fn).write_bytes((ROOT/fn).read_bytes())
