#!/usr/bin/env python3
"""Runs every check of this repository that needs Python only (3.8 or later, standard library).
usage: python3 check.py          The last line is PASS or FAIL. Lean and the simulation are not run here (see README.md)."""
import hashlib, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here); bad = []
env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONIOENCODING='utf-8')
start = lambda *c: subprocess.Popen([sys.executable, *c], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, universal_newlines=True, encoding='utf-8')

print('== files against SHA256SUMS'); count = 0
for line in open('SHA256SUMS', encoding='utf-8'):
    want, name = line.split(None, 1); name = name.strip(); count += 1
    try: got = hashlib.sha256(open(name, 'rb').read()).hexdigest()
    except OSError: got = 'missing'
    if got != want: print('differs or missing:', name); bad.append(name)
print(count, 'files read')

jobs = [(c, start(*c)) for c in (['checks/exact.py', '3', '6', '7'], ['checks/second.py', '5', '6', '4'], ['checks/fast.py'], ['checks/cli.py'], ['example/shuffle_runs.py'])]
for c, job in jobs:
    out = job.communicate()[0]; print('\n== ' + ' '.join(c) + '\n' + out.rstrip())
    if job.returncode: bad.append(c[0])

print('\n== example/expected.txt')
E = 'example/'; plain = [E + 'tree.nwk', E + 'site_A.txt', E + 'site_B.txt']; weighted = [E + 'tree.nwk', E + 'site_A_abundance.txt', E + 'site_B_abundance.txt']
out = ''
for args in (plain, plain + ['--null', 'independent'], weighted):
    out += '$ python3 betamntd_exact.py ' + ' '.join(args) + '\n' + start('betamntd_exact.py', *args).communicate()[0] + '\n'
if '--write' in sys.argv: open('example/expected.txt', 'w', encoding='utf-8').write(out)
# Keep the original numerical reference. Only the two labels changed in 1.0.1.
expected = open('example/expected.txt', encoding='utf-8').read()
expected = expected.replace('Compared with the path lengths of this tree, mean and sd are each off by at most',
                            'Approximate branch-rounding bound for mean and sd is')
expected = expected.replace('and the standardised value lies between',
                            'with approximate score limits (positive true sd)')
if out == expected: print('the three example commands agree with the reference using current labels')
else: print(out + 'differs from the recorded output'); bad.append('example')

print('\nLean file: not checked here (optional, see README.md)')
print('FAIL: ' + ', '.join(bad) if bad else 'PASS'); sys.exit(1 if bad else 0)
