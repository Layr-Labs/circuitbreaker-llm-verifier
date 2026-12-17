"Each phase checks half the integral and both ledgers; first also checks flip."
import json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
root=Path('/snapshot/files')
if not root.is_dir():root=Path(__file__).resolve().parent
def check(test):
    if not test:raise ValueError("certificate mismatch")
edges=[-96,52,276]
parts=[[681197798656033609665605946176475,2050165070945415514495077081488556,912644344492716874720125364,20976196287943037755913723095,10983768917533875874449089283,103550362607926501256978280,8071437814053670679594249579,2619940742555678860122828357,34492218683800064965722045],[89913717343261191529616761872640,1175612771387631547848720922443520,865200071682823525282912768,4010512952400645138200519168,199106145948556697157428992,26788130402746256556595200,104764154965482865588795904,79412943570208474487133696,8831288413638914097703680]]
req=json.load(sys.stdin)
i=['first','second'].index(req['phase'])
lim=edges[i:i+2]
net=runpy.run_path(str(root/'cut_cert.py'))
actual,=net['groups']([lim])
check(actual==parts[i])
if i==0:
    u,q=net['flip'](net['flip'].__globals__['LAW'])
    check(u==21416005696185951224 and q>F(81470,10**9))
sums=[x+y for x,y in zip(*parts,strict=True)]
data=net['finish'](sums)
c,b,q=map(F,[data[k] for k in ('c_cert','b_cert','L_plus_d')])
check((c,b)==(F('59723542693/500000000000'),F('20436361/250000000000')))
m=F(81470,10**9)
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
