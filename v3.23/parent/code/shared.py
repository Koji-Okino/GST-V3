"""Shared v3.22 conventions. All path, position and row indices start at zero."""
import sys, json, resource
from pathlib import Path
ROOT22=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT22/'parent/code'))
from transform import *
CASES={'III':(571,443,448,9,18,16,33), 'II':(584,443,447,7,4,3,18)}
def output(name,obj):
    raw=(json.dumps(obj,sort_keys=True,indent=2)+'\n').encode()
    if '--write' in sys.argv:
        (ROOT22/name).write_bytes(raw)
    assert raw==(ROOT22/name).read_bytes(), name
    print('PASS',name,flush=True)
def saved(name):
    return json.loads((ROOT22/name).read_bytes())
