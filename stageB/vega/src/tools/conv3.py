"""conv3.py PATH SHARDS LOG : second stage of conv2 in parallel, with a saved result per leaf (C9/r-*.json); run again to resume"""
import sys,os,subprocess,lzma,json,time
from multiprocessing import Pool
p,n,log=sys.argv[1],int(sys.argv[2]),sys.argv[3]; W='C9'; t0=time.time()
def direct(q):
    out=f'{W}/r-{q}.json'
    if os.path.exists(out) or os.path.exists(f'{W}/d-{q}.no'): return q,0,0
    g=f'{W}/d-{q}.jl.xz'; z=subprocess.run(['python3','exactify_lift.py','lift2.txt','cells_final.txt',p,f'{W}/m-{p}.xz',g,q],capture_output=True,text=True).stdout
    if 'complete' in z and 'FAIL' not in z:
        with lzma.open(g,'rt') as f: rec=[l for l in f if json.loads(l).get('p')==q and 'D' in json.loads(l)]
        assert len(rec)==1; json.dump(rec,open(out+'.t','w')); os.replace(out+'.t',out); return q,1,time.time()-t0
    open(f'{W}/d-{q}.no','w').write(z); return q,-1,time.time()-t0
def job(q):
    out=f'{W}/r-{q}.json'
    if os.path.exists(out): return q,0,0
    rec=[]; todo=[(q,'cells_final.txt',p,f'{W}/m-{p}.txt')]; r=0
    while todo:
        r+=1; new=[]
        if r>14: return q,-1,time.time()-t0
        for x,c,pp,m in todo:
            s=subprocess.run(['python3','sub_of.py',c,pp,m,x],capture_output=True,text=True).stdout.strip(); cf=f'{W}/s-{x}.sub'; open(cf,'w').write(s+'\n'); o=f'{W}/s-{x}.out'
            if os.path.exists(o): os.remove(o)
            subprocess.run(['./vl14','lift2.txt','1000000','3000',o,'25','0.004','0','1','sub:'+s],env=dict(os.environ,SPLIT0='1',EXT='1e-12',SB='16',SBLOOK='6',SBPIV='150'),capture_output=True,text=True)
            T=open(o).read()
            if 'done=1' not in T.split('END')[-1]: return q,-2,time.time()-t0
            with lzma.open(o+'.xz','wt') as f: f.write(T)
            g=f'{W}/s-{x}.jl.xz'; z=subprocess.run(['python3','exactify_lift.py','lift2.txt',cf,x,o+'.xz',g],capture_output=True,text=True).stdout
            with lzma.open(g,'rt') as f: rec+=[l for l in f if l.strip()]
            new+=[(l.split()[2],cf,x,o) for l in z.split('\n') if l.startswith('FAIL')]
        todo=new
    json.dump(rec,open(out+'.t','w')); os.replace(out+'.t',out); return q,len(rec),time.time()-t0
if __name__=='__main__':
    open(f'{W}/m-{p}.txt','w').write(lzma.open(f'{W}/m-{p}.xz','rt').read())
    rec=[]
    for i in range(n):
        with lzma.open(f'{W}/c-{p}.{i}.xz','rt') as f: rec+=[l for l in f if l.strip()]
    leaves=[l.split()[1] for l in open(f'{W}/m-{p}.txt') if l[:2] in('L ','T ','X ')]; have={json.loads(l)['p'] for l in rec}; bad=[q for q in leaves if q not in have]; print('records',len(rec),'to redo',len(bad),flush=True); k=0; ko=[]
    with Pool(4) as P:
        for q,m,t in P.imap_unordered(direct,bad): print('direct',q[len(p):],m,'%.0fs'%t,flush=True)
        bad2=[q for q in bad if not os.path.exists(f'{W}/r-{q}.json')]; print('left',len(bad2),flush=True)
        for q,m,t in P.imap_unordered(job,bad2):
            k+=1; print(k,q[len(p):],m,'%.0fs'%t,flush=True)
            if m<0: ko.append(q)
    assert not ko,ko
    for q in bad: rec+=json.load(open(f'{W}/r-{q}.json'))
    with lzma.open(f'{W}/part-{p}.jsonl.xz','wt',preset=6) as f: f.writelines(rec)
    os.replace(f'{W}/part-{p}.jsonl.xz',f'certF/part-{p}.jsonl.xz'); print('installed',p,len(rec),'records %.0fs'%(time.time()-t0),flush=True)
