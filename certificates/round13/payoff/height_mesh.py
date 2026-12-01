import tempfile, subprocess, pathlib,sys
HERE=pathlib.Path(__file__).resolve().parent
def lut_text():
    def lower(a,b):
        s=1<<56;t=(a-b)*s//(a+b);p=t;v=0
        for k in range(18):v+=p//(2*k+1);p=(p*t//s)*t//s
        return 2*v*(1<<27)//s
    return '\n'.join(map(str,[lower(2,1)]+[lower(8192+i,8192) for i in range(8192)]))
if __name__=='__main__':
 from finite_height import bands
 with tempfile.TemporaryDirectory() as td:
    path=pathlib.Path(td);(path/'lut').write_text(lut_text());e=path/'mesh'
    (path/'bands').write_text(''.join(f"{a.numerator} {a.denominator} {b.numerator} {b.denominator}\n" for a,b in bands(800)))
    subprocess.run(['g++','-std=c++17','-O3',str(HERE/'height_mesh.cpp'),'-o',str(e)],check=True)
    subprocess.run([str(e),str(path/'lut'),str(path/'bands')],check=True)
