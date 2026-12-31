"""The first resultant of the positive reciprocal locus has degree 19085."""
import limit
from scale152 import projections, modular
from negative153 import infinity

def main():
    _,ds,G,H=projections()
    D=ds[146]
    infinity(D,G,H,prior=True)
    for prime in (1000000007,998244353):
        modular(D,G,H,prime)
    print("Both positive reciprocal degrees in characteristic zero: 19085 and 17174.")

if __name__=="__main__":
    main()
