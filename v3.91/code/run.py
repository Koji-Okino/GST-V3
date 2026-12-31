"""Regenerate and compare all mathematical tables under the memory ceiling."""
import platform
from pathlib import Path
import resource
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS, (min(x for x in (soft, hard, 27_500_000_000) if x>=0), hard))
print("Python", platform.python_version())
for name in ('four','verify','independent','crosscheck','coverage'):
    print('\n'+name+'.py',flush=True)
    subprocess.run([sys.executable,'-B',str(Path(__file__).with_name(name+'.py'))],check=True)
print('\nAll mathematical tables reproduced.')
