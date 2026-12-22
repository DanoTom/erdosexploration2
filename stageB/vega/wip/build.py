import sys,re
D='/home/user/erdosexploration2/DRAFT_PROOF.md'
leaves,empty,parts,tamper=sys.argv[1:5]
r=lambda f:open(f).read()
prop=r('prop17.md').replace('@@LEAVES@@',leaves).replace('@@EMPTY@@',empty).replace('@@PARTS@@',parts).replace('@@TAMPER@@',tamper).rstrip()
mid=r('mid.md').rstrip()+'\n\n'
doc=r('head.md')+r('cor3.md')+r('mid1.md')+mid+r('sec10.md').replace('@@PROP17@@',prop).rstrip()+'\n\n'+r('tail.md')
doc=doc.replace('(Section 10)','(Section 11)') if False else doc
assert '@@' not in doc
open(D,'w').write(doc); print(len(doc),'chars'); print([l for l in doc.split('\n') if l.startswith('## ')])
