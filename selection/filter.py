import yaml,sys
from collections import Counter
P=yaml.safe_load(open(sys.argv[1]))
ok={"open","falsifiable","verifiable","decidable"}
print(len(P), Counter(p.get('informal_status',{}).get('state') for p in P))
print(Counter(p.get('formal_status',{}).get('state') for p in P))
S=[p for p in P if p.get('formal_status',{}).get('state')=="unformalized" and p.get('informal_status',{}).get('state') in ok]
print("filtered",len(S), Counter(p['informal_status']['state'] for p in S))
img=[3,7,18,19,20,28,30,32,39,40,41,50,52,64,66,77,78,86,89,99,101,104,107,114,120,128,132,138,142,159,161,165,241,470,500,552,564,588,593,604,634,647,661,671,687,710,711,712,713]
def pz(p): return p.get('prize','no')
prize=[p for p in S if pz(p) not in('no',None,'')]
print("with prize",len(prize))
for p in prize:
    f=p.get('forum',{}) or {}
    print(p['number'],pz(p),p['informal_status']['state'],p['status']['state'],p.get('formalized',{}).get('state'),'img' if int(p['number']) in img else '--',f,p['tags'],p.get('oeis'),(p.get('comments') or '')[:100])
sn={int(p['number']) for p in S}
print("image not in filter:",[n for n in img if n not in sn])
for n in img:
    if n not in sn:
        p=[q for q in P if q['number']==str(n)][0]; print(n,p['status'],p.get('formal_status'))
