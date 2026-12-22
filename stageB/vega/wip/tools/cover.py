# every cell of cells_final must be covered: finished parts, or closed leaves / open cells in the L* folders
import os,subprocess
P=[l.split(':')[0] for l in open('cells_final.txt')]
for p in P:
    if os.path.exists('certF/part-%s.jsonl.xz'%p): continue
    r=subprocess.run(['python3','merge.py',p,'/dev/null'],capture_output=True,text=True); print(r.stdout.strip()[:200])
