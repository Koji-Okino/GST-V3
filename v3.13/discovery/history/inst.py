from enumhits import *
D=json.load(open('release/upstream/classification.json'))['cells']
print(38)
for x in sorted(B):
 print(sum(1<<i for i in D[x]['vertices']),D[x]['lower_bits'])
