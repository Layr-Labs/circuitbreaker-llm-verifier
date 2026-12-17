"Two phases; proof.md A.4."
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
 if not test:raise ValueError("certificate mismatch")
edges=[-96,26,276]
parts=[[396640392947811461241083218017115,855348727838226811576168063122348,558144599318799391107675316,20257461850651024961167974999,10959343301002227058623902979,103263054215297905755348840,7922532381643130131968734443,2608358072993110207138560709,34489864858954012468302269],[374471123051483339954139490032000,2370429114494820250767629940809728,1219699816856741008895362816,4729247389692657932946267264,223531762480205512982615296,27075438795374852058224640,253669587376023413214311040,90995613132777127471401344,8833642238484966595123456]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
if i==0:
 u,q=net['flip'](net['flip'].__globals__['LAW'])
 check(u==180951414242631114471 and q>F(86046,10**9))
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k]for k in('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('59721254693/500000000000'),F('21580361/250000000000')))
m=F(86046,10**9)
check(F(data['C_up'])-m<c and max(F(1,2)-F(data['mu_lo'])-m,F(data['mu_hi'])+m-F(1,2))<b)
decl=json.loads((root/'bound.json').read_bytes())
val=dict(numerator=str(q.numerator),denominator=str(q.denominator))
check(decl['projection']['coefficient']==decl['guarantee']['leading']['coefficient']==val)
ledger=runpy.run_path(str(root/'gain.py'))['semantic']
results=[ledger(k,c*10**20,b*10**20)for k in(0,1)]
for item in results:
 check(F(item['coefficient'])==q==1+(F(1,2)-b)/c+F(item['saving'])/3)
 check(F(item['local_reserve'])==F(1,10**10))
print(json.dumps(dict(phase=req['phase'],verified_rows=lim,subtotal=actual,
required_other_subtotal=parts[1-i],combined_sums=sums,cut=data,ledger=results,flip_sum=str(u)if i==0 else'checked in first')))
