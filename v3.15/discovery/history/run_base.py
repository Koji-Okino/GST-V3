from footprint import *
if __name__=='__main__':
 for i,q in enumerate(probes()):
    prime(q,ALL-q,'B'+str(i),100)
