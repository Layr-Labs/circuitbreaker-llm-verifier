"Two phases; see proof.md A.4."
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,32,276]
parts=[[483174716393385765165692917011675,1140099824462985491755780895371692,640287982802885164185346356,20435850757646974508126102871,10960783109022992271424279427,103296994899726552510390120,7965579076767116343969395435,2609302200236111115159994565,34490278624751785613859645],[287936799605909036029529791037440,2085678017870061570588017108560384,1137556433372655235817691776,4550858482696708385988139392,222091954459440300182238848,27041498110946205303183360,210622892252037201213650048,90051485889776219449967488,8833228472687193449566080]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
if i==0:
    u,q=net['flip'](net['flip'].__globals__['LAW'])
    check(u==178465780377985076798 and q>F(84864,10**9))
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('59721845693/500000000000'),F('21284861/250000000000')))
m=F(84864,10**9)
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
