import sys
# prune.py trimmed_in out : drop splits below which nothing was closed
L=open(sys.argv[1]).read().split('\n')[:-1]; S={};K=set()
for l in L:
    t=l.split(' ',2)
    if t[0]=='S': S[t[1]]=l
    if t[0] in('L','T','E','X'): K.add(t[1])
ch=True
while ch:
    ch=False
    for p in list(S):
        if all(p+c not in S and p+c not in K for c in '01'): del S[p]; ch=True
keep=set(S.values()); open(sys.argv[2],'w').write('\n'.join(l for l in L if not l.startswith('S ') or l in keep)+'\n')
