from basics import *
def sets(name):
  return [set(a[0]) for a in json.load(open(D/(name+'.json')))]
def go():
 for j in range(29):
    if not (D/f'B{j}.json').is_file():continue
    vals=sets('B'+str(j))
    if j in H:
        p=[(a,b)for a,b in combinations(range(len(vals)),2) if vals[a]&vals[b]<=H[j]]
        used=sorted(set().union(*p))
        print('doubled',j,len(p),len(used),str(p)[:200],used[:20])
    else:print(j,len(vals),[sorted(v) for v in vals][:4])
if __name__=='__main__':go()
