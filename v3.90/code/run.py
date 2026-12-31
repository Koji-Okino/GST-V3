"""Check the supplied input and output tables and run the algebra checks."""
import sys
from pathlib import Path
import subprocess
import platform
import resource
if not __debug__:raise RuntimeError("Run without optimization")
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27_500_000_000) if x>=0),hard))
import sympy
base=Path(__file__).resolve().parent
print("Python",platform.python_version(),"SymPy",sympy.__version__)
for job in ('verify','normal','audit132','check24','check8','extra','orbits','end','coefficients'):
    print('\n'+job+'.py',flush=True)
    subprocess.run([sys.executable,'-B',str(base/(job+'.py'))],check=True)
print('\nAll discrete and symbolic checks passed.')
