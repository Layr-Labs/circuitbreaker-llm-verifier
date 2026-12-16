"""Each invocation verifies one disjoint half of the integral and both local inequalities."""
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,52,276]
parts=[[681197936262852578607316176364160, 2050165177551938638920691882068108, 1002434017956013526582723888, 20999444844736054839648924649, 6193894886206754888641692385, 90057979521161065625270040, 8089635963000827819259413295, 2586588710371177673516187802, 32825780576665501697776266], [89913895689685221248519729640960, 1175612772149153607563678947988224, 937013142732574760926277376, 4068864286982264313254954496, 225190055958802640775004672, 27843294378767380191429120, 116608513321358988247638784, 157887604201420711443054080, 8795048896033042129349120]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('14941078369/125000000000'),F('63427/200000000000')))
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
