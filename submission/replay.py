"""Each invocation verifies one disjoint half of the integral and both local inequalities."""
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,52,276]
parts=[[681197935755410725605869386802614, 2050165071937943874743459752784426, 1003177964660565704965512520, 21084407505380424425814113532, 10989828491586423026759813169, 100326254322632913799205580, 8098738288884387198124959566, 2634674859936553742298988544, 34404456546344126543506114], [89913896756637911531480406724352, 1175612772151446545196896802384384, 938416004738661361809249536, 4077888592990413429609259776, 226046000627074667146853632, 32023061556352499499171840, 117741906610706960719348480, 159988419332861599892648704, 8818750594529767260007424]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('933817729/7812500000'),F('304739/1000000000000')))
check(F(data['C_up'])<c and F(data['d_mu'])<b)
decl=json.loads((root/'bound.json').read_bytes())
val=dict(numerator=str(q.numerator),denominator=str(q.denominator))
check(decl['projection']['coefficient']==decl['guarantee']['leading']['coefficient']==val)
ledger=runpy.run_path(str(root/'gain.py'))['semantic']
results=[ledger(k,c*10**20,b*10**20) for k in (0,1)]
for item in results:
    check(F(item['coefficient'])==q==1+(F(1,2)-b)/c+F(item['saving'])/3)
    check(F(item['local_reserve'])==F(1,10**10))
print(json.dumps(dict(phase=req['phase'],verified_rows=lim,subtotal=actual,
    required_other_subtotal=parts[1-i],combined_sums=sums,cut=data,ledger=results)))
