import sys
# trim.py in out : keep only complete records (a leaf ends with a line "e")
L=open(sys.argv[1],errors='replace').read().split('\n')[:-1]; out=[]; buf=None
for l in L:
    if buf is not None:
        buf.append(l)
        if l=='e': out+=buf; buf=None
        continue
    t=l.split(' ',2)
    if t[0] in('L','T','X'): buf=[l]
    elif t[0]=='END': continue
    else: out.append(l)
open(sys.argv[2],'w').write('\n'.join(out)+'\n')
