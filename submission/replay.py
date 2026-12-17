"Two phases; see proof.md A.4."
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,30,276]
parts=[[455383991940272069816479607236955,1044004711401279651991415479521580,612784587225255813246849204,20377712762292702274458681047,10960299164692783511677035139,103284385605152860119621480,7952501132591159736703566571,2608994421483381446084344389,34490138944656773697859005],[315727524059022731378743100812160,2181773130931767410352382524410496,1165059828950284586756188928,4608996478050980619655561216,222575898789649059929483136,27054107405519897693952000,223700836427993808479478912,90359264642505888525617664,8833368152782205365566720]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
if i==0:
    u,q=net['flip'](net['flip'].__globals__['LAW'])
    check(u==179045105815975555580 and q>F(85139,10**9))
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('59721708193/500000000000'),F('21353611/250000000000')))
m=F(85139,10**9)
check(F(data['C_up'])-m<c and max(F(1,2)-F(data['mu_lo'])-m,F(data['mu_hi'])+m-F(1,2))<b)
decl=json.loads((root/'bound.json').read_bytes())
val=dict(numerator=str(q.numerator),denominator=str(q.denominator))
check(decl['projection']['coefficient']==decl['guarantee']['leading']['coefficient']==val)
ledger=runpy.run_path(str(root/'gain.py'))['semantic']
results=[ledger(k,c*10**20,b*10**20) for k in (0,1)]
for item in results:
    check(F(item['coefficient'])==q==1+(F(1,2)-b)/c+F(item['saving'])/3)
    check(F(item['local_reserve'])==F(1,10**10))
print(json.dumps(dict(phase=req['phase'],verified_rows=lim,subtotal=actual,
required_other_subtotal=parts[1-i],combined_sums=sums,cut=data,ledger=results,flip_sum=str(u) if i==0 else 'checked in first')))
