"""Recompute and compare the exact arithmetic and signed-order logs."""
import limit
from pathlib import Path
import subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
def check(program,log,*args):
    output=subprocess.check_output([sys.executable,"-B","code/"+program+".py",*args],cwd=ROOT)
    ref=(ROOT/"results"/(log+".log")).read_bytes()
    if output.replace(b'\r\n',b'\n')!=ref:
        raise SystemExit("Unexpected result for "+program+"\n"+output.decode())
    print(program+".py reproduced "+log+".log",flush=True)
if __name__=='__main__':
    check("identities","identities")
    check("singular","singular")
    check("fibres","path")
    for name in ["moment","second"]:
        check(name,name,"data/survivors.txt","data/moments.jsonl")
    check("catalogue","catalogue")
    check("negative","negative")
    print("All exact checks passed. Excluded 702 of 872 signed orders. Retained 170.")
