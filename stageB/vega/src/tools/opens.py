import sys
raw=sys.argv[1]; S=set();L=set()
for l in open(raw,errors='replace'):
    t=l.split()
    if len(t)>1 and t[0]=='S': S.add(t[1])
    if len(t)>1 and t[0] in('L','T','E','X'): L.add(t[1])
o=[s+c for s in S for c in '01' if s+c not in S and s+c not in L]
print(*sorted(o,key=len))
