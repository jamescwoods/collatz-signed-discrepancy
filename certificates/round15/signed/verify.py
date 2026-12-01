"""Replay signed finite certificates. --cf also reconstructs all 114 medium/long CF height rows."""
from pathlib import Path
import tempfile, subprocess, sys
here=Path(__file__).resolve().parent
def run(cmd, ref=None):
    b=subprocess.check_output(list(map(str,cmd)),text=True)
    if ref is not None: assert b.strip()==(here/ref).read_text().strip()
    if ref not in ('long-band-data.txt','short-band-data.txt'):print(b,end='')
def main():
    if not __debug__: raise ValueError('Python assertions required')
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'sieve'
        run(['g++','-std=c++17','-O3',here/'minimum.cpp','-o',exe]);run([exe],'minimum.out')
        for stem in ('finite','controls'):
            run([sys.executable,here/(stem+'.py')],stem+'.out')
        if '--cf' in sys.argv:
            run([sys.executable,here/'cf7.py','--top','262144'],'short-band-data.txt')
            run(['g++','-O2','-std=c++17',here/'classical_long.cpp','-o',exe,'-lgmpxx','-l:libmpfr.so.6','-lgmp'])
            run([exe,262144,33554432],'long-band-data.txt')
            print('All 114 two-sided CF certificates regenerated.')
if __name__=='__main__': main()
