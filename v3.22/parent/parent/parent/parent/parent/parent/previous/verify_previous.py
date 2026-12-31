"""Run the three v3.14 checks supporting the finite theorem used here."""
from instance import *
import subprocess,zipfile
def main():
    with (ROOT/'SOURCES.csv').open(newline='',encoding='utf-8') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len({r['source'] for r in rows})==30
    paths={p.relative_to(ROOT).as_posix() for p in (ROOT/'previous').rglob('*')
           if p.is_file() and '__pycache__' not in p.parts}
    assert paths=={r['v315_path'] for r in rows}
    for r in rows:
        assert r['v315_path']=='previous/'+r['source']
        assert sha((ROOT/r['v315_path']).read_bytes())==r['sha256']
    if sys.argv[1:]:
        if len(sys.argv)!=2:raise SystemExit('Use [path/to/GST_v3.14.zip]')
        z=Path(sys.argv[1])
        assert sha(z.read_bytes())=='f8f91ebf8f78eaacdcde6337035e778563d3fdb2a7c85f85a366e5486327821b'
        with zipfile.ZipFile(z) as f:
            for r in rows:
                assert f.read(r['source'])==(ROOT/r['v315_path']).read_bytes()
            assert json.loads(f.read('reproduction/inputs_before.json'))=={r['source']:r['sha256'] for r in rows}
        print('PASS v3.14 release archive and 30 source files',flush=True)
    for name in ('verify_counts.py','verify_proof.py','verify_lower.py'):
        subprocess.run([sys.executable,'-B',name],cwd=ROOT/'previous',check=True)
    print('PASS v3.14 finite checks')
if __name__=='__main__':main()
