"""Each invocation verifies one disjoint half of the integral and both local inequalities."""
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,52,276]
parts=[[681197936263393792721740797613616, 2050165177551941174182144281888456, 1002434881219315223608528200, 20999549719101934973223938937, 6213372687561506406842433941, 331682813720712081170729280, 8089636100807105986314395935, 2836832177819569450009872219, 26267431252074953637594128], [89913895767126441480993027931904, 1175612772149223331881219900187136, 937088363089849364543812352, 4070213786168089942590214656, 238585989583346691061896704, 58398648734213231558192640, 116610551325381600245926912, 337537257518669493948252416, 7041207216588988039027968]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('119529076127/1000000000000'),F('317147/1000000000000')))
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
