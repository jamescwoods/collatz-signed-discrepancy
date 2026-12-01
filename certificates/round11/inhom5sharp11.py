"""Second rational weight certificate for the four-number form. See inhomfive11.md."""
from fractions import Fraction as F
import inhomfive11 as a

def main():
 old=a.P,a.W,a.B
 try:
  a.P=a.old.POL+[[-140,3],[96768,-4640,55],[12384,-592,7],[8880,-424,5],[107280,-5145,61]]
  a.W=[F(x,10**9) for x in [431158357,579503798,378564643,338948002,20837040,20270621,671537,14179,154540,143824,8548]]
  a.B=sum(len(p)-1 for p in a.P)
  results=a.profile()
  targets={8000:(21420,F('14.5591')),100000:(1146200,F('14.5540')),1000000:(11638500,F('14.5537')),None:(4110,F('21.094'))}
  for key,(pref,mu) in results.items():
   K,ex=targets[key]
   assert pref<=K and mu<ex
  a.small()
 finally:a.P,a.W,a.B=old
if __name__=='__main__': main()
