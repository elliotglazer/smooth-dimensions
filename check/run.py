"""Reproduce both mathematical computations and the coverage check on Linux."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import platform
import resource
import subprocess
import sys
import time

base = Path(__file__).resolve().parent

def main():
    started = time.monotonic()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit("Assertions must be enabled")
    print("System", platform.system(), platform.machine(), platform.python_version(), flush=True)
    with TemporaryDirectory(prefix='exotic-spheres-') as d:
        root = Path(d)
        subprocess.run([sys.executable, '-B', base/'coverage.py'], cwd=root, check=True)
        subprocess.run(['g++', '-std=c++20', '-O3', '-Wall', '-Wextra', '-pedantic',
                        base/'ext/check.cpp', '-o', 'check'], cwd=root, check=True)
        data = subprocess.check_output(['./check'], cwd=root)
        print(data.decode(), end='', flush=True)
        print('Ext transcript', sha256(data).hexdigest(), flush=True)
        if data != (base/'ext/expected.txt').read_bytes():
            raise ValueError('Different mod-two calculation')
        bp=root/'bp'
        bp.mkdir()
        subprocess.run([sys.executable, '-B', base/'bp/run.py'], cwd=bp, check=True)
    print("Peak KiB", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    print("Both calculations reproduced, seconds", round(time.monotonic()-started, 1))

if __name__ == '__main__':
    main()
