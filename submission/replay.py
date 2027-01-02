'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='dd0d0af7b4bfa779d461733ba02d45c36cc44f985cd1a9a51925517399d1047a'
SELF='c37d9a0a75ec7d6513af953688f1db6564eb9e5e839e95b47baaf63560edd327'
ROWS=((-84,-30),(-30,264))
PARTS=[[502591101672463908303724544, 482351622410600007034363904, 6687390445136823651721216, 0, 8727787399844747580350464, 463005457307531182080, 156206340100814374010880, 15894470021962160507305984, 88611803293296463872], [45335440393009495327921310784363, 45265177133162183296864644579806, 222419418844486236134473151, 3362676130238809340816782248, 1655511931867276796606021440, 801939028064009356030511520, 3467121378593841325156443119, 1221111640533486729162748464, 19491758361581748589271948], [136311557850726910895308210047376, 251041110098368701805122381357088, 646067845813977627533064752, 8093031527075438882995575296, 75130541755275338162664448, 5707939548385525828136624640, 5339557122738393101346358256, 296100430838886504893184, 3900018962149914937653248], [314701120570119652378478224772096, 889791303039442104149133480061696, 1664010572388810207510589440, 0, 39371273424110938669739008, 776824882019008165066383360, 878699291137340911890290432, 27453019298804426905622528, 46909915235743925599232], [274874781254826308360655160448000, 2035043015079215380926245484276736, 2076994165704329262243918080, 0, 303766144110069523990955008, 1889179061229217142600417280, 820400082712581004632776704, 417994188738566259800726528, 1190115484423231120962048]]
UNIT=10**174
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 raw=(ROOT/'replay.py').read_bytes();require(sha256(raw.replace(SELF.encode(),b'')).hexdigest()==SELF,'self binding');files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==10 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'ten sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(list(map(sum,zip(PARTS[0],PARTS[1]))));S=loss(list(map(sum,zip(PARTS[2],PARTS[3]))))
  A,C,L,X,G,H,O,V,P,B,Z=bounds;R=1596000*N/2500000+159000*S/5000000;T=612081*S/1250000
  Z=Z*786/817;B=B*786/817+Z
  bounds=[A,C+O-R+Z,C+O+L+G-R-T+B,C+V+X+G-R-T+B,C+V+X+H-R-T+B,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in [list(map(sum,zip(PARTS[0],PARTS[1]))),list(map(sum,zip(PARTS[2],PARTS[3])))]])
 part=list(s['groups']([[(-84,-30)],[(-30,0),(0,12),(12,33),(33,264)]][index],law));require(part==(PARTS[1:]if index else PARTS[:1]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('499280577089733/1000000000000000'),F('124820575135431/250000000000000'),F('239111699795227/2000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<F(1,2)-x-(a+3*b+5*(f-b)+7*(g-f)+13*(z-g))<=F(1,UNIT) and F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(119292925178178462970804382251831103691241452431130957375914127414832017102210421629770649790556029170309426322442276229413712978349040506080083747549935258955022808156575438,UNIT),'cut');score=1+F(1,2)/cap+F(4992476133333333333,10**20);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
 convention='uniform-np-full-b2-actual-length-all-lengths-v1',
 family='The fixed total norm-one predicate in proof.md §A.',
 theorem='The fixed family satisfies the eventual full-B2 bound.',
 projection=dict(kind='finite',**coords),guarantee=dict(kind='eventual_lower_bound',
 leading=leading,remainder=dict(kind='explicit',terms=[]))),'declaration');logs=[s['semantic'](i,cap*10**20,0,1)for i in range(2)]
 for i,data in enumerate(logs):
  require(data==dict(checks=(8825,274)[i],local_reserve='1/100000000000000000000',
 saving='1497742839/10000000000',semantic_increment='4992476133333333333/100000000000000000000',
 coefficient=str(score)),'ledger')
 return dict(**result,cut=cut,cap=str(cap),coefficient=str(score),ledgers=logs,all_passed=True)
if __name__=='__main__':
 if len(sys.argv)==1:request=json.load(sys.stdin,object_pairs_hook=unique);require(type(request)is dict and request.keys()=={'phase'},'request');phase=request['phase']
 else:require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage');phase=sys.argv[2]
 print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))