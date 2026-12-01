"""Recheck the low-period joins. --full-cf also regenerates the large directed CF data."""
from pathlib import Path
from fractions import Fraction as F
from contextlib import redirect_stdout
import sys,io,subprocess,tempfile
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent))
import small_width,small_five,cf7

def main():
    import classical_tiny
    bound,row=classical_tiny.upper_on_cycle_minimum(16384)
    assert (bound,row)==(285820186,(15601,24727))
    live,direct=classical_tiny.certify_descents(bound)
    assert (live,direct)==(2115,9224083)
    print('classical reduced m<2^14: x_min cap',bound,'direct odd starts',direct,'all descend, excluding trivial 1')
    small_width.main()
    small_five.small_wide();small_five.tiny_sparse();small_five.small_sparse(F(1,5))
    print('small positive cycles returned: 2 binary (1,17); 3 in bounded-mean replay (1,13,17)')
    # 2^2.32<5 verifies the long multiplier-five cost conversion.
    assert 2**232<5**100
    last=262144; min_gap=2**30
    for line in (HERE/'five-long-bands.txt').read_text().splitlines()[1:]:
        j,u,b,ell,gap=map(int,line.split())
        assert j==last and u>j and u<b<=u+600 and ell==((u+b+3)*100+231)//232
        assert gap==j-ell-(ell+1).bit_length() and gap>0
        min_gap=min(min_gap,gap);last=u
    assert last==2**22;print('q5 last endpoint log2 m',last,'minimum long-join bits',min_gap)
    if '--full-cf' in sys.argv:
        out=io.StringIO()
        with redirect_stdout(out):cf7.main(262144)
        assert out.getvalue().strip()==(HERE/'short-band-data.txt').read_text().strip()
        print('q3 small/medium CF block heights independently regenerated')
        small_five.cf_check()
        with tempfile.TemporaryDirectory() as tmp:
            for name,end,data in [('classical_long',2**25,'long-band-data.txt'),('five_long',2**22,'five-long-bands.txt')]:
                exe=Path(tmp)/name
                subprocess.run(['g++','-O2','-std=c++17',str(HERE/(name+'.cpp')),'-o',str(exe),'-lgmpxx','-l:libmpfr.so.6','-lgmp'],check=True)
                val=subprocess.check_output([str(exe),'262144',str(end)],text=True)
                assert val.strip()==(HERE/data).read_text().strip()
                print(name,'all long CF bands regenerated',end,flush=True)
if __name__=='__main__':main()
