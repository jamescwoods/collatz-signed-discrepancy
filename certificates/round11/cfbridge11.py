"""Rebuild the large finite certificate from a directed log interval, then test every proposed fraction."""
import os
import subprocess
import tempfile
from pathlib import Path
def main():
    assert 3**50>2**79
    src=Path(__file__).with_suffix('.cpp')
    with tempfile.TemporaryDirectory() as temp:
        binary=Path(temp)/'bridge'
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O2',str(src),'-lgmpxx','-lgmp','-l:libmpfr.so.6','-o',str(binary)],check=True)
        subprocess.run([str(binary),'262144','33554432'],check=True)
if __name__=='__main__':main()
