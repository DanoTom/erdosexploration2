import sys
# sub_of.py cellsfile path0 outfile path : "path:h;h;.." for a node of the tree in outfile
cf,p0,raw,p=sys.argv[1:5]
base=next(l.strip().split(':')[1] for l in open(cf) if l.startswith(p0+':'))
S={}
for l in open(raw,errors='replace'):
    t=l.split()
    if len(t)>2 and t[0]=='S': S[t[1]]=t[2]
print(p+':'+';'.join([base]+[S[p[:j]] for j in range(len(p0),len(p))]))
