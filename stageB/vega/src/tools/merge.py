import sys,os,glob,lzma
# merge.py path out.xz : closed leaves of L2/path.trim plus the finished continuations in L3
p,o=sys.argv[1:3]; S={};K={};head=None
def rd(f):
    global head
    L=(lzma.open(f,'rt') if f.endswith('.xz') else open(f)).read().split('\n'); i=1
    while L[i].startswith('g '): i+=1
    head=L[:i] if head is None or i>len(head) else head; b=None; pth=None
    for l in L[i:]:
        if b is not None:
            b.append(l)
            if l=='e': K[pth]=b; b=None
            continue
        t=l.split()
        if not t or t[0]=='END': continue
        if t[0]=='S': S[t[1]]=l
        elif t[0]=='E': K[t[1]]=[l]
        else: b=[l]; pth=t[1]
for d in ['L2/%s.trim'%p,'L2/%s.out.xz'%p]: 
    if os.path.exists(d): rd(d)
fin=[]
for d in ('L3','L4','L5','L6','L7','L8','L10','L11'):
    for f in sorted(glob.glob('%s/%s*.out'%(d,p))):
        cell=os.path.basename(f)[:-4]
        if any(cell.startswith(x) for x in fin): continue      # already closed by an earlier run
        if os.path.exists(f[:-4]+'.done'): rd(f); fin.append(cell)
        elif os.path.exists(f[:-4]+'.trim'): rd(f[:-4]+'.trim')
R=[];miss=[]
def go(q):
    if q in S: R.append(S[q]); go(q+'0'); go(q+'1')
    elif q in K: R.extend(K[q])
    else: miss.append(q)
go(p)
if o=='LIST':     # the open nodes with their split history, largest first
    base=next(l.strip().split(':')[1] for l in open('cells_final.txt') if l.startswith(p+':'))
    for q in sorted(miss,key=len): print(q+':'+';'.join([base]+[S[q[:j]].split()[2] for j in range(len(p),len(q))]))
    sys.exit(0)
if miss: print(p,'missing',len(miss),miss[:5]); sys.exit(1)
lzma.open(o,'wt').write('\n'.join(head+R+['END done=1'])+'\n'); print(p,'complete',sum(l[:2] in('L ','T ','E ','X ') for l in R),'leaves',sum(l[:2]=='E ' for l in R),'empty')
