import sys,re,html,json
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
t=open(sys.argv[3]).read(); hd,_=json.JSONDecoder().raw_decode(t[t.index('{'):])
out=[]
for n,st,pr,posts,cl,tags in rows:
    s=open(f"{sys.argv[2]}/p{n}.html",errors='replace').read()
    subs=len(re.findall(r'claimed: (\w+)',s))
    tx=html.unescape(re.sub(r'<[^>]+>',' ',s)); tx=re.sub(r'\s+',' ',tx)
    m=re.search(r'Asks (.*?)Our one-line summary',tx); summ=m.group(1)[:200] if m else ''
    new=re.findall(r'(New(?:er public claim)?,? [^:]{0,40}\d{4}\)?:.{0,160})',tx)
    closed=('CLOSED' in tx)
    h=hd.get(n,{}); natt=len(h.get('attacks',[]))
    out.append(dict(n=int(n),st=st,pr=pr,posts=int(posts),cl=int(cl),subs=subs,closed=closed,new=new[:1],summ=summ,tags=tags,hunter=natt,llm=h.get('llm_status')))
json.dump(out,open(sys.argv[4],'w'))
import collections
print('subs==0:',sum(o['subs']==0 for o in out),' closed:',sum(o['closed'] for o in out),' new-notes:',sum(bool(o['new']) for o in out))
