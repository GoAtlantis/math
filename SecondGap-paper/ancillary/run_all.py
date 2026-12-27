"""Offline reproduction of the companion checks. Python 3.10+, standard library."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
DIGEST = 'e985428a16223275faf7219a88f86d4f203e60e23f2177de0df0abe2ace4027b'
PROGRAMS = ('verify.py', 'integer_check.py', 'geometry_check.py',
            'compare_expansions.py', 'low_order.py', 'audit.py', 'orbit_test.py')


def distinct(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError('Duplicate key in the certificate.')
    return result


def check_tree(value):
    if isinstance(value, dict):
        for x in value.values():
            check_tree(x)
    elif isinstance(value, list):
        for x in value:
            check_tree(x)
    elif type(value) is not int and value != 'd':
        raise ValueError('Every leaf must be an integer or the metric symbol.')


def main():
    if not __debug__ or sys.version_info[:2] < (3, 10):
        raise SystemExit('Use Python 3.10 or newer without -O or -OO.')
    raw = (ROOT/'certificate.json').read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError('The data are not the certificate specified in the paper.')
    check_tree(json.loads(raw, object_pairs_hook=distinct))
    print('Certificate SHA-256', DIGEST, flush=True)
    for name in PROGRAMS:
        print('\n---', name, '---', flush=True)
        subprocess.run([sys.executable, '-I', '-B', str(ROOT/name)],
                       cwd=ROOT, check=True)
    print('\nPASS: all seven checks completed.', flush=True)


if __name__ == '__main__':
    main()

