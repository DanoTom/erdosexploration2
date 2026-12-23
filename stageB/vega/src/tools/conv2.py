"""conv2.py PATH [shards] : merge the pieces of a part, convert in parallel, search again (one split deeper) the leaves without exact solution, install in certF"""
import sys,os,subprocess,lzma,json,time
p=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 2; W='C9'; os.makedirs(W,exist_ok=True); t0=time.time()
r=subprocess.run(['python3','merge.py',p,f'{W}/m-{p}.xz'],capture_output=True,text=True); print(r.stdout.strip()[:150],flush=True)
if ' complete ' not in r.stdout: sys.exit(1)
def conv(cells,path,src,tag,n):
    """returns (records, failed leaves)"""
    Q=[subprocess.Popen(['nice','-n','3','python3','exactify2.py','lift2.txt',cells,path,src,f'{W}/{tag}.{i}.xz'],env=dict(os.environ,SHARD=f'{i}/{n}'),stdout=subprocess.PIPE,text=True) for i in range(n)]; bad=[]; rec=[]
    for q in Q:
        o=q.communicate()[0]
        for l in o.split('\n'):
            if l.startswith('FAIL'): bad.append(l.split()[2]); print('  '+l[:200],flush=True)
            elif l and q.returncode not in(0,1): print(o[-500:])
    for i in range(n):
        with lzma.open(f'{W}/{tag}.{i}.xz','rt') as f: rec+=[l for l in f if l.strip()]
    return rec,bad
rec,bad=conv('cells_final.txt',p,f'{W}/m-{p}.xz',f'c-{p}',n); print('converted',len(rec),'failed',len(bad),'%.0fs'%(time.time()-t0),flush=True)
open(f'{W}/m-{p}.txt','w').write(lzma.open(f'{W}/m-{p}.xz','rt').read()); src=('cells_final.txt',p,f'{W}/m-{p}.txt'); rounds=0; todo=[(q,)+src for q in bad]
while todo and rounds<6:
    rounds+=1; new=[]
    for q,c,pp,m in todo:
        s=subprocess.run(['python3','sub_of.py',c,pp,m,q],capture_output=True,text=True).stdout.strip(); cf=f'{W}/s-{q}.sub'; open(cf,'w').write(s+'\n'); o=f'{W}/s-{q}.out'
        if os.path.exists(o): os.remove(o)
        r=subprocess.run(['./vl14','lift2.txt','1000000','3000',o,'25','0.004','0','1','sub:'+s],env=dict(os.environ,SPLIT0='1',EXT='2e-14',SB='16',SBLOOK='6',SBPIV='150'),capture_output=True,text=True)
        T=open(o).read(); assert 'done=1' in T.split('END')[-1],'open '+q
        with lzma.open(o+'.xz','wt') as f: f.write(T)
        rr,b2=conv(cf,q,o+'.xz',f's-{q}',1); rec+=rr; new+=[(x,cf,q,o) for x in b2]; print('  again',q[len(p):],'records',len(rr),'failed',len(b2),'%.0fs'%(time.time()-t0),flush=True)
    todo=new
assert not todo
with lzma.open(f'{W}/part-{p}.jsonl.xz','wt',preset=6) as f: f.writelines(rec)
os.replace(f'{W}/part-{p}.jsonl.xz',f'certF/part-{p}.jsonl.xz'); print('installed',p,len(rec),'records %.0fs'%(time.time()-t0),flush=True)
