"""Full transcript, beta=H and semigroup membership by addition."""
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from runpy import run_path
here = Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
expected = '0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1'
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / ('betaH.exe' if os.name == 'nt' else 'betaH')
    subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++17', '-O3',
                    str(here / 'betaH200.cpp'), '-o', str(exe)], check=True)
    digest = sha256()
    count = 0
    with subprocess.Popen([str(exe)], stdout=subprocess.PIPE, stderr=subprocess.PIPE) as proc:
        for block in iter(lambda: proc.stdout.read(1 << 16), b''):
            count += block.count(b'\n')
            digest.update(block)
        diagnostics = proc.stderr.read().decode('utf-8', errors='replace')
        if proc.wait():
            raise SystemExit(diagnostics or 'beta=H computation failed')
    if count != 241439 or digest.hexdigest() != expected:
        raise SystemExit('Transcript mismatch: %d lines, %s' % (count, digest.hexdigest()))
    print(diagnostics.strip())
    print('Full transcript SHA-256:', digest.hexdigest())
