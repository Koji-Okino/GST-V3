"""Build a maximum-retention cover by adding one of eight records."""
import argparse
from instance import *

def build(j, six=False):
    d=load('data/reuse.json')
    if j not in d['best_new_records']:
        raise ValueError('Use one of the eight new record IDs')
    old=load('previous/upstream/records72.json')
    ids=[i for i in d['old_ids_retained'] if not (six and i==20)]
    rows=[old[i] for i in ids]+[ROWS[j]]
    return dict(retained_v313_ids=ids,added_v315_id=j,records=rows,
                total_violations=sum(len(r['removed']) for r in rows))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('new_id',type=int,choices=LISTS['J62a'])
    p.add_argument('--six',action='store_true')
    o=p.parse_args()
    print(json.dumps(build(o.new_id,o.six)))
