"""Run the finite certificates; fail on unexpected values or disabled assertions.
Run from any directory with Python 3.13 and the pinned requirements installed.
No claim of formal verification of the analytic argument is made.
"""
from pathlib import Path
from fractions import Fraction as Q
import ast
import os
import re
import subprocess
import sys

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
if os.environ.get('PYTHONOPTIMIZE', '') not in ('', '0'):
    raise RuntimeError('Unset PYTHONOPTIMIZE')
BASE = Path(__file__).resolve().parent
OUT = BASE.parent / 'verification-output'
OUT.mkdir(exist_ok=True)

def run(name):
    proc = subprocess.run([sys.executable, str(BASE / f'{name}.py')],
                          cwd=BASE, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, check=False)
    (OUT / f'{name}.txt').write_text(proc.stdout, encoding='utf-8')
    print(proc.stdout, end='', flush=True)
    proc.check_returncode()
    return proc.stdout

def endpoints():
    q = 8192
    large = (1+Q(1,90*q)+Q(1,q**4))*(Q(976,1000)+Q(4,q)+Q(1,90))+Q(12,q)
    assert large < Q(99,100)
    q = 32; N = q**5
    assert Q(1,200)-Q(6,N)-Q(8,5*q**2)-Q(1,q**3) > Q(1,1000)
    q = 1024
    assert 1-Q(1,q**4)-Q(12,q) > Q(98,100)
    assert 1-Q(30*32,q-1) > Q(6,100)
    assert Q(98,100)*Q(6,100) > Q(1,10000)
    assert 2*Q(11,10)**3+Q(44,10*32) < 5
    print('PASS: rational endpoints of analytic bounds',flush=True)

if __name__ == '__main__':
    endpoints()
    expected = [937866,964331,975141,957450,957506,964499,961997,960129]
    s = run('verify')
    assert int(re.search(r'minorant coefficient minimum (\d+)', s)[1]) >= 0
    assert re.search(r'^weight 999998$',s,re.M)
    rows = [(int(m),int(v)) for m,v in re.findall(r'^(\d+) upper bound rounded up in millionths (\d+)$',s,re.M)]
    assert rows == list(zip(range(5,13),expected))
    assert all(v < 990000 for m,v in rows)
    s = run('small')
    exact = list(map(int,re.findall(r'^exact minimum T\(1,b\) (\d+)$',s,re.M)))
    assert exact == [18,954]
    for m,n in enumerate(exact,1):
        assert n*1000 > 2**(5*m)
    rows = re.findall(r'^m (\d+) W histogram .*? bound T/N (\S+) origin T (\[[^\]]+\])$',s,re.M)
    assert [int(m) for m,_,_ in rows] == [1,2,3,4]
    for m,ratio,counts in rows:
        m=int(m); N=2**(5*m)
        counts=ast.literal_eval(counts)
        assert len(counts)==(1 if m%2 else 3)
        assert sum(counts)//(1 if m%2 else 3)==N-2
        assert all(v*10000>N for v in counts)
        if m>=3:
            assert Q(ratio)>Q(1,1000)
    assert [Q(r) for m,r,_ in rows if int(m)>=3]==[Q(18827,524288),Q(6826773,268435456)]
    s=run('origin')
    rows=re.findall(r'^(\d+) delta (\d+) logB (\d+) cubes (\d+) T lower (\d+)$',s,re.M)
    for m,expected_exponents,expected_total in [(6,[1],478980),(8,[1,3,5,7,9,11],125988960)]:
        r=[tuple(map(int,row)) for row in rows if int(row[0])==m]
        assert [j for _,_,j,_,_ in r]==expected_exponents
        total=0
        for _,_,_,count,bound in r:
            total+=3*(5*m//2)*count
            assert bound==total
        assert total==expected_total and total*10000>2**(5*m)
    s=run('recheck_middle')
    assert list(map(int,re.findall(r'upper ceil/1e6 (\d+)',s)))==expected
    assert 'ALL INDEPENDENT CHECKS PASSED' in s
    print('PASS: all finite certificates and rational endpoints',flush=True)
