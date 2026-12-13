import gc;gc.disable()
from fractions import Fraction as F
from math import isqrt
S=1<<50;H=4096
def up(n,d):return-(-n//d)
def pi():
 def atan(x):
  v=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(20))
  return v,v+x**41/41
 a,b=atan(F(1,5));c,d=atan(F(1,239));return 16*a-4*d,16*b-4*c
PI=pi()
class Gaussian:
 tables={}
 __slots__=('q','dg','log','p','cum','dens','err','tail')
 def __init__(self,q,logs=26):
  if q not in(1,2)or not 12<=logs<=29:raise ValueError('CDF parameters')
  self.log=logs;self.p=1<<logs;self.q=q;self.dg=S//self.p;self.tail=1
  cached=self.tables.get(q)
  if cached is not None:
   self.cum,self.dens,self.err=cached
   return
  precision=1<<100
  scale_ratio=precision//S
  def exp_interval(x):
   lower=1-x+x*x/2-x**3/6
   upper=lower+x**4/24
   return lower.numerator*precision//lower.denominator,up(upper.numerator*precision,upper.denominator)
  def scaled_sqrt(x):
   return isqrt(precision*precision*x.numerator//x.denominator)
  exp_lo,exp_hi=exp_interval(F(1,4*H*H*q))
  base_lo,base_hi=exp_interval(F(2,H*H*q))
  lo=scaled_sqrt(1/(q*PI[1]))*exp_lo//precision
  hi=up((1+scaled_sqrt(1/(q*PI[0])))*exp_hi,precision)
  ratio_lo,ratio_hi=base_lo,base_hi
  c=[(S//2,S//2)];density=[]
  for _ in range(8*H):
   f,g=lo//scale_ratio,up(hi,scale_ratio)
   h,i=c[-1]
   c.append((h+f//H,i+up(g,H)))
   density.append((f,g))
   lo,hi=lo*ratio_lo//precision,up(hi*ratio_hi,precision)
   ratio_lo,ratio_hi=ratio_lo*base_lo//precision,up(ratio_hi*base_hi,precision)
  self.cum,self.dens=tuple(c),tuple(density)
  self.err=up(8*S,12*H*H)+up(S,H*H)
  self.tables[q]=(self.cum,self.dens,self.err)
 def __call__(self,n,d,side=0):
  if d<=0:raise ValueError('CDF positive denominator')
  flip=n<0
  if flip:n,side=-n,-side
  if n>=8*d:a,b=self.p-1,self.p
  else:
   k,l=divmod(n*H,d);a,b=self.cum[k];f,g=self.dens[k]
   if side<=0:a=max(0,(a+f*l//(d*H)-self.err)//self.dg)
   if side>=0:b=min(self.p,up(b+up(g*l,d*H)+self.err,self.dg))
  if side:
   v=b if side>0 else a
   return self.p-v if flip else v
  return(self.p-b,self.p-a)if flip else(a,b)
from struct import Struct
from operator import add,itemgetter,mul,sub as difference
from bisect import bisect_left
from itertools import chain
import sys
LQ=14;WSCALE=11264;Q=1<<LQ
A_WEIGHT,T_WEIGHT=F(28,57),F(41,57)
def integral_weights(*xs):
 from math import lcm
 xs=tuple(F(x)for x in xs)
 den=lcm(*(x.denominator for x in xs))
 return(den,*(int(x*den)for x in xs))
def need(t,name):
 if not t:raise ArithmeticError(name)
def ceil(n,d):return-((-n)//d)
def packed_arithmetic(size):
 from ctypes import CDLL,addressof,c_char_p,c_long,c_void_p,create_string_buffer,memset
 layout=Struct(f'<{size}Q')
 def pack(values):
  return int.from_bytes(layout.pack(*values),'little')
 width=16*size
 def python_product(a,b):
  return(a*b).to_bytes(width,'little')
 def python_merge(a,b,c,d,z=b'',window=None):
  return(a*b+c*d-int.from_bytes(z,'little')).to_bytes(width,'little')
 try:
  gmp=CDLL('libgmp.so.10')
  mul=getattr(gmp,'__gmpn_mul')
  mul.argtypes=(c_void_p,c_char_p,c_long,c_char_p,c_long)
  mul.restype=c_long
  add=getattr(gmp,'__gmpn_add_n')
  add.argtypes=(c_void_p,c_void_p,c_void_p,c_long)
  add.restype=c_long
  sub=getattr(gmp,'__gmpn_sub_n')
  sub.argtypes=add.argtypes
  sub.restype=c_long
 except(OSError,AttributeError):
  return pack,python_product,python_merge
 first=create_string_buffer(width)
 second=create_string_buffer(width)
 def compact(value):
  if type(value)is bytes:
   high=(len(value.rstrip(b"\0"))+7)//8
   raw=value[:8*high]
  else:
   high=(value.bit_length()+63)//64
   raw=value.to_bytes(8*high,'little')
  if not high or raw[0]:return 0,high,raw
  low=(len(raw)-len(raw.lstrip(b"\0")))//8
  return low,high-low,raw[8*low:]
 def one(output,left,right,window=None):
  memset(output,0,width)
  if not left or not right:return
  lo,n,a=compact(left);hi,m,b=compact(right)
  if not n or not m:return
  if window:
   l,h=window
   i=max(lo,l-hi-m+1);j=min(lo+n,h-hi)
   k=max(hi,l-lo-n+1);v=min(hi+m,h-lo)
   if i>=j or k>=v:return
   a,b=a[8*(i-lo):8*(j-lo)],b[8*(k-hi):8*(v-hi)]
   lo,hi,n,m=i,k,j-i,v-k
  if n<m:n,m,a,b=m,n,b,a
  mul(addressof(output)+8*(lo+hi),a,n,b,m)
 def product(a,b):
  one(first,a,b)
  return first.raw
 def merge(a,b,c,d,z=b'',window=None):
  one(first,a,b,window)
  one(second,c,d,window)
  x,y=first,second
  count=2*size
  if window:
   l,h=window;start=8*l;count=h-l
   x,y=addressof(first)+start,addressof(second)+start
   if z:z=z[start:8*h]
  if add(x,x,y,count):
   raise ArithmeticError('packed product addition overflow')
  need(not z or not sub(x,x,z,count),'packed subtraction')
  return first.raw
 lane=create_string_buffer(width//2)
 def subtract(a,b):
  need(not sub(lane,a,b,size),'packed lane borrow')
  return lane.raw
 merge.subtract=subtract
 a=pack([0,1]+[2]*(size-2))
 b=pack([0,0,3]+[0]*(size-3))
 c=pack([1]+[0]*(size-1))
 if(product(a,b)!=python_product(a,b)or
 merge(a,b,c,c)!=python_merge(a,b,c,c)or
 merge(a,b,c,c,product(c,c))!=python_product(a,b)):
  raise ArithmeticError('pinned GMP limb layout')
 return pack,product,merge
def runs(indices):
 i=0
 blocks=[]
 while i<len(indices):
  if i+1==len(indices):
   blocks.append(slice(indices[i],indices[i]+1,1))
   break
  stride=indices[i+1]-indices[i]
  j=i+2
  while j<len(indices)and indices[j]-indices[j-1]==stride:
   j+=1
  blocks.append(slice(indices[i],indices[j-1]+1,stride))
  i=j
 return tuple(blocks)
def coefficients(raw,blocks):
 view=memoryview(raw).cast('Q')
 return chain.from_iterable(view[s]for s in blocks)
def packed_row(indices,weights,sentinel,offset=0):
 stop=len(indices)
 while stop and indices[stop-1]==sentinel:stop-=1
 width=8*(len(indices)-stop)
 pad=bytes(8*offset)
 suffix=weights[stop:]
 high=Struct(f'<{len(suffix)}Q').pack(*(v*Q for v in suffix))
 def render(raw,size):return raw.ljust(size,b"\0")if size else int.from_bytes(raw,'little')
 if len(suffix)==len(indices):
  value=int.from_bytes(pad+high,'little')
  def const(table,size=0):
   v=table[sentinel];r=value if v==Q else value*v//Q
   return r.to_bytes(size,'little')if size else r
  return const
 pack=Struct(f'<{stop}Q').pack
 if stop==1:
  index=indices[0];weight=weights[0]
  def work(table):return pack(weight*table[index])
 else:
  take=itemgetter(*indices[:stop])
  weight=weights[:stop]
  def work(table):return pack(*map(mul,weight,take(table)))
 if not width:
  return lambda table,size=0:render(pad+work(table),size)
 def form(table,size=0):
  raw=pad+work(table)
  v=table[sentinel]
  if not v:return render(raw,size)
  if v!=Q:return render(raw+Struct(f'<{len(suffix)}Q').pack(*(p*v for p in suffix)),size)
  return render(raw+high,size)
 return form
def symmetric_axis(inner,outer,stride):
 pos=list(range(inner+1))+list(range(inner+stride,outer+1,stride))
 if pos[-1]!=outer:
  pos.append(outer)
 return tuple([-i for i in pos[:0:-1]]+pos)
from functools import lru_cache
EXP11=(1,11,110,990,7920,55440,332640,1663200,6652800,19958400,39916800,39916800)
@lru_cache(None)
def elow(x):
 y=x/256
 need(abs(y)<=F(1,2),'Taylor lower')
 numerator,denominator=y.numerator,y.denominator
 polynomial=EXP11[0]
 power=1
 for coefficient in EXP11[1:]:
  power*=denominator
  polynomial=polynomial*numerator+coefficient*power
 need(polynomial>0,'positive Taylor')
 u=(polynomial<<80)//(EXP11[-1]*power)
 for _ in range(8):
  u=(u*u)>>80
 return F(u,1<<80)
def jensenrows(d,mode,N,K,scale,substeps,normal=1<<40):
 a,t=A_WEIGHT,T_WEIGHT;h=F(1,d)
 def atan(z,n):return sum((-1)**i*z**(2*i+1)/(2*i+1)for i in range(n))
 piU=16*atan(F(1,5),15)-4*atan(F(1,239),14);fpi=F(564189583547756,10**15)
 if not(fpi*fpi*piU<1 and piU<F(22,7)):raise ArithmeticError('pi')
 v=h/(a if mode=='A' else 2*a*a*t);f=[];g=[]
 for i in range(-N,N+1):
  x=(i-F(1,2))*h
  ef=x*x/(2*a*a if mode=='A' else 2*a*a*t*t);eg=ef if mode=='A' else x*x/(4*a**4)
  f.append(int(scale*elow(-ef)));g.append(int(scale*elow(-eg)))
 norm=[int(normal*v*fpi*elow((i*substeps*h)**2/(a*a if mode=='A' else 2*a*a)-v*v/12))for i in K]
 return f,g,norm
def weights(d,mode,N,K,substeps):return jensenrows(d,mode,N,K,WSCALE,substeps)
class Transfer:
 def __init__(self,d,yd,main_design,aux_design,contrast_design,Nm,Na,T,substeps=2):
  self.core=45;self.middle=80
  self.d=d;self.yd=yd;self.T=T;self.Nm=Nm;self.Na=Na
  self.main=M=symmetric_axis(*main_design)
  self.aux=A=symmetric_axis(*aux_design)
  self.y_axis=Y=symmetric_axis(*contrast_design)
  cd=d*substeps
  self.msize=len(M)*len(Y)
  self.asize=len(A)*len(Y)
  def sample(axis,v):
   i=bisect_left(axis,v)
   return i,axis[min(i,len(axis)-1)]
  pin_cdf=Gaussian(1,26)
  a,t=A_WEIGHT,T_WEIGHT
  ell,delta=2*a*a*t,t-a
  pinned_threshold=F(T,40000)
  gamma=delta/t
  beta=(a*a-t*t-a*t)/(-a*t)
  aden,u0,u1=integral_weights(F(yd,cd),gamma*F(yd,d))
  sden,s0,s1,s2=integral_weights(F(yd,cd)/t,gamma*F(yd,d),t)
  oden,o0,o1,o2=integral_weights(F(yd,cd)*beta/(2*a),F(yd,d),a)
  y_lo,y_hi=Y[0],Y[-1]
  y_lookup=tuple(bisect_left(Y,j)for j in range(y_lo,y_hi+1))
  ids=tuple(range(max(self.msize,self.asize)+1))
  self.monotone_main=[]
  self.aux_reads=[]
  def setup(isaux,N,nodes):
   f,g,norm=weights(cd,'A' if isaux else 'M',N,nodes,substeps)
   tc=2*N+1
   pack,prod,merge=packed_arithmetic(tc)
   total=prod(pack(f),pack(g))
   scale=substeps*(2 if isaux else 1)
   digits=[2*N+1+scale*v for v in nodes]
   need(0<=digits[0]<=digits[-1]<2*tc-1,'output digit')
   parts=runs(digits)
   limb_bound=max(memoryview(total).cast('Q'))
   need(sys.byteorder=="little" and(2*N+1)*WSCALE*WSCALE<2**64
   and Q*Q*limb_bound<2**64,"no carry")
   if not isaux:self.main_limb_bound=limb_bound
   B=list(coefficients(total,parts))
   need(all(0<=s*r<=WSCALE*WSCALE*(1<<40)for s,r in zip(B,norm)),'Gaussian lower')
   plan=[]
   full=pack(c*Q for c in f)
   pack_even,half_product,half_merge=packed_arithmetic((tc+1)//2)
   odd_layout=Struct(f'<{tc//2}Q')
   def pack_odd(values):
    return int.from_bytes(odd_layout.pack(*values),'little')
   half_width=16*((tc+1)//2)
   reduced_parts=runs([j//2 for j in digits])
   even_full=pack_even(c*Q for c in f[::2])
   odd_full=pack_odd(c*Q for c in f[1::2])
   if isaux:
    quarter_size=(tc+3)//4
    _,_,quarter_merge=packed_arithmetic(quarter_size)
    quarter_width=16*quarter_size
    quarter_weights=[f[r::4]for r in range(4)]
    quarter_full=[int.from_bytes(Struct(f'<{len(ws)}Q').pack(*(w*Q for w in ws)),'little')
                  for ws in quarter_weights]
    self.byte_full=[x.to_bytes(8*quarter_size,'little')for x in quarter_full]if hasattr(quarter_merge,'subtract')else None
    quarter_parts=runs([digit//4 for digit in digits])
    residue=(2*N+1)%4
   k_axis=range(-N,N+1)
   if isaux:
    locations=[]
    for k in k_axis:
     ip,i=sample(M,ceil(d*k,cd))
     dy=ceil(u0*k-u1*i,aden)
     locations.append((ip,dy))
   else:
    ray_locations=[]
    aux_locations=[]
    for k in k_axis:
     ip,i=sample(M,ceil(t.denominator*d*k,t.numerator*cd))
     ray_locations.append((ip,s0*k-s1*i))
     zp,z=sample(A,ceil(a.denominator*d*k,2*a.numerator*cd))
     aux_locations.append((zp,o0*k-o1*z))
   def shifted(locations,axis,scale,den):
    n=len(axis);end=n*len(Y)
    x,ratios=zip(*locations)
    grid=[ids[i:i+n]+(end,)for i in range(0,end,n)]+[(end,)*(n+1)]
    a=(scale*Y[0]+min(ratios))//den
    b=(scale*Y[-1]+max(ratios))//den+2
    base=[grid[y_lookup[j-y_lo]if y_lo<=j<=y_hi else len(Y)*int(j>y_hi)]for j in range(a,b)]
    shifts={}
    for j in Y:
     whole,frac=divmod(scale*j,den);whole-=a
     v=shifts.get(frac)
     if v is None:shifts[frac]=v=[ceil(w+frac,den)for w in ratios]
     yield [base[whole+w][k]for k,w in zip(x,v)]
   main_rows=zip(shifted(ray_locations,M,s2,sden),shifted(aux_locations,A,o2,oden))if not isaux else None
   aux_rows=shifted(locations,M,1,1)if isaux else None
   for j in Y:
    if isaux:
     od=next(aux_rows)
     plan.append([packed_row(od[r::4],quarter_weights[r],self.msize)for r in range(4)])
    else:
     od,pd=next(main_rows)
     fe,fo=(packed_row(od[r::2],f[r::2],self.msize)for r in range(2))
     shift=(pinned_threshold-F(j,yd))/delta
     vcrit=shift*ell
     scaled=vcrit*cd
     active_at=max(0,min(tc,scaled.numerator//scaled.denominator+1+N))
     g_active=g[active_at:]
     def mk_pack(parity):
      start=active_at+((active_at&1)^parity)
      return packed_row(pd[start::2],g[start::2],self.asize,start//2)
     ge,go=mk_pack(0),mk_pack(1)
     w=[0]*active_at+g_active
     anti=[v*Q for v in g[:active_at]]+[0]*len(g_active)
     vbin=ceil(scaled.numerator,scaled.denominator)
     corrections=[];mono=True
     if-N<=vbin<=N and F(vbin-1,cd)<vcrit<F(vbin,cd):
      end=F(vbin-1,cd)/ell;low_den=t.numerator*d*shift.denominator;high_den=t.numerator*d*end.denominator
      low_shift=t.numerator*d*shift.numerator;high_shift=t.numerator*d*end.numerator
      for at,parent in enumerate(nodes):
       sb=substeps*parent+1-vbin
       if not-N<=sb<=N:continue
       lower=t.denominator*parent*shift.denominator-low_shift;upper=t.denominator*parent*end.denominator-high_shift
       mass=max(0,pin_cdf(upper,high_den,-1)-pin_cdf(lower,low_den,1))
       if mass:
        weight=mass*WSCALE*WSCALE<<14
        corrections.append((at,od[sb+N],pd[vbin+N],weight))
        mono&=weight<=f[sb+N]*g[vbin+N]*norm[at]
     self.monotone_main.append(mono)
     self.aux_reads.append({i//len(A)for i in chain(pd[active_at:],(g for _,_,g,_ in corrections))
                            if i<self.asize})
     on_e=pack_even(v*Q for v in w[::2]);on_o=pack_odd(v*Q for v in w[1::2])
     off_e=pack_even(anti[::2]);off_o=pack_odd(anti[1::2])
     plan.append((fe,fo,ge,go,on_e,on_o,off_e,off_o,corrections))
   total_weighted=[base*Q*Q*factor for base,factor in zip(B,norm)]
   if isaux:
    return(plan,quarter_merge,quarter_width,quarter_full,norm,[2*r for r in norm],total_weighted,quarter_parts,len(nodes),residue)
   g_even=pack_even(c*Q for c in g[::2])
   g_odd=pack_odd(c*Q for c in g[1::2])
   return(plan,pack_even,pack_odd,half_merge,half_width,even_full,odd_full,norm,total_weighted,reduced_parts,len(nodes),f[::2],f[1::2],g_even,g_odd)
  self.A=setup(True,Na,A)
  self.M=setup(False,Nm,M)
 def apply_aux(self,m,p,plus=False,only=None):
  rows,merge,width,full,norm,twonorm,total_weighted,parts,cnt,residue=self.A
  outm=[];outp=[];both=[]
  fneg,fpos=(m+[0],p+[Q])if only is None else(m,p)
  limb_shift=2*10+40+LQ
  need(WSCALE==11<<10,'split denominator')
  size=width//2 if self.byte_full else 0
  diff=merge.subtract if size else difference
  full=self.byte_full if size else full
  window=(parts[0].start,parts[-1].stop)
  def square_half(a,z=b''):
   if residue==1:
    r=bytes(8)+a[2]if size else a[2]<<64
    return merge(a[0],a[1],r,a[3],z,window)
   return merge(a[0],a[3],a[1],a[2],z,window)
  for idx in range(len(rows))if only is None else(only,):
   gets=rows[idx]
   fm=[get(fneg,size)for get in gets]
   fp=[get(fpos,size)for get in gets]
   neg=list(map(diff,full,fp))
   pos=list(map(diff,full,fm))
   fzero=list(map(diff,neg,fm))
   neutral=square_half(fzero)
   ac=square_half(neg,neutral)
   bc=square_half(pos,neutral)
   if plus:
    dp=coefficients(square_half(fp),parts)
    both.extend([Q-(((total-y*r)>>limb_shift)//121)for y,r,total in zip(dp,twonorm,total_weighted)])
   ma=coefficients(ac,parts);po=coefficients(bc,parts)
   outm.extend([((x*r)>>limb_shift)//121 for x,r in zip(ma,twonorm)])
   outp.extend([Q-(((total-y*r)>>limb_shift)//121)for y,r,total in zip(po,twonorm,total_weighted)])
  need(min(outm,default=0)>=0 and max(map(add,outm,outp),default=0)<=Q,'auxiliary tail')
  return(outm,outp,both)if plus else(outm,outp)
 def reuse(self,idx,round_number):
  y=abs(self.y_axis[idx])
  interval=1 if 100*y<=self.yd*self.core else 2 if 100*y<=self.yd*self.middle else 4
  return(round_number+y)%interval!=0
 def apply_main(self,m,p,n,u,only=None,raw=False,cache=None,packed=False):
  rows,pack_even,pack_odd,merge,width,full_e,full_o,norm,total_weighted,parts,cnt,fw_e,fw_o,g_even,g_odd=self.M
  outm=[];outp=[]
  fneg,fpos=(m+[0],p+[Q])if only is None else(m,p)
  gn,gp=(n+[0],u+[Q])if only is None else(n,u)
  limb_shift=2*10+40+LQ
  need(WSCALE==11<<10,'split denominator')
  window=None if raw else(parts[0].start,parts[-1].stop)
  def odd_product(ae,ao,be,bo,z=b''):return merge(ae,bo,ao,be,z,window)
  for idx in range(len(rows))if only is None else(only,):
   fe,fo,ge,go,on_e,on_o,off_e,off_o,corrections=rows[idx]
   if not(on_e or on_o or corrections):
    fp_e=fe(fpos)
    fp_o=fo(fpos)
    neg=odd_product(full_e-fp_e,full_o-fp_o,off_e,off_o)
    terms=coefficients(neg,parts)
    if raw:
     outm.extend(x*r for x,r in zip(terms,norm))
     outp.extend(total_weighted)
    else:
     outm.extend(((x*r)>>limb_shift)//121 for x,r in zip(terms,norm))
     outp.extend(Q-((x>>limb_shift)//121)for x in total_weighted)
    continue
   if cache is not None:
    left=(idx,id(fneg),id(fpos));right=(idx,id(gn),id(gp))
    fs,gs=cache
    fv=fs.get(left);gv=gs.get(right)
   else:
    fv=gv=None
   if fv is None:
    fv=(fe(fneg),fo(fneg),
    fe(fpos),fo(fpos))
    if cache is not None:fs[left]=fv
   if gv is None:
    gv=ge(gn),go(gn),ge(gp),go(gp)
    if cache is not None:gs[right]=gv
   fm_e,fm_o,fp_e,fp_o=fv
   gm_e,gm_o,gp_e,gp_o=gv
   zero=odd_product(full_e-fm_e-fp_e,full_o-fm_o-fp_o,on_e-gm_e-gp_e,on_o-gm_o-gp_o)
   ac=odd_product(full_e-fp_e,full_o-fp_o,g_even-gp_e,g_odd-gp_o,zero)
   bc=odd_product(full_e-fm_e,full_o-fm_o,on_e-gm_e,on_o-gm_o,zero)
   ma=coefficients(ac,parts);po=coefficients(bc,parts)
   if not corrections and not raw:
    outm.extend([((x*r)>>limb_shift)//121 for x,r in zip(ma,norm)])
    outp.extend([Q-(((total-y*r)>>limb_shift)//121)for y,r,total in zip(po,norm,total_weighted)])
    continue
   lower=[x*r for x,r in zip(ma,norm)]
   nonpos=[total-y*r for y,r,total in zip(po,norm,total_weighted)]
   if corrections:
    gi=corrections[0][2]
    gm,gp0=gn[gi],gp[gi]
    gzero=Q-gm-gp0
    qc=Q-gm
    for at,fi,_,mass in corrections:
     fm,fp=fneg[fi],fpos[fi]
     lower[at]+=((Q-fp)*qc-fm*gzero)*mass
     nonpos[at]+=(fp*gzero+(Q-fm)*gp0)*mass
   if packed:return lower+nonpos,int.from_bytes(ac,'little'),int.from_bytes(bc,'little')
   if raw:
    outm.extend(lower)
    outp.extend(nonpos)
   else:
    outm.extend([(x>>limb_shift)//121 for x in lower])
    outp.extend([Q-((x>>limb_shift)//121)for x in nonpos])
  if raw:return outm+outp
  need(min(outm,default=0)>=0 and max(map(add,outm,outp),default=0)<=Q,'main tail simplex')
  return outm,outp
 def advance(self,m,p,layers):
  m=m+[0];p=p+[Q]
  msize=len(self.main);asize=len(self.aux)
  order=[i for step in range(layers)for i in range(len(self.y_axis))if not self.reuse(i,step)]
  live=set()
  work=[]
  for i in reversed(order):
   live.update(self.aux_reads[i])
   work.append(i in live)
   live.discard(i)
  n=[0]*(self.asize+1);u=[Q]*(self.asize+1)
  for i in live:
   a=i*asize;b=a+asize
   n[a:b],u[a:b]=self.apply_aux(m,p,only=i)
  ready=set()
  for i,needed in zip(order,reversed(work)):
   if needed:
    a=i*asize;b=a+asize
    n[a:b],u[a:b]=self.apply_aux(m,p,only=i)
   a=i*msize;b=a+msize
   mm,pp=self.apply_main(m,p,n,u,only=i)
   if i not in ready:
    nm=[x if x>y else y for x,y in zip(mm,m[a:b])]
    np=[x if x<y else y for x,y in zip(pp,p[a:b])]
    if self.monotone_main[i]and nm==mm and np==pp:ready.add(i)
    mm,pp=nm,np
   m[a:b]=mm;p[a:b]=pp
  return m[:-1],p[:-1]
def root(s,m,p,hh=800,hu=800):
 from fractions import Fraction as F
 m=m+[0];positive=p+[Q]
 C=Gaussian(2,26)
 S0=1<<26
 grid=40000
 extent=4*grid
 def mass(left,right):
  return max(0,C(right,grid)[0]-C(left,grid)[1])
 def points(step):
  return list(range(0,2*grid,step))+list(range(2*grid,extent,2*step))+[extent]
 ux=points(hu)
 rx=points(hh)
 xs=sorted(set(rx+[-x for x in rx]+[s.T]))
 wr=[mass(a,b)for a,b in zip(xs,xs[1:])]
 wu=[2*mass(a,b)for a,b in zip(ux,ux[1:])]
 mr=S0-sum(wr)
 mu=S0-sum(wu)
 need(min(wr+wu+[mr,mu])>=0,'root mass')
 wedge,ar,pr,pu=integral_weights(A_WEIGHT/2,A_WEIGHT+T_WEIGHT/2,T_WEIGHT/2)
 den=wedge*grid
 columns=len(s.aux)
 x_min=s.aux[0]
 y_max=s.y_axis[-1]
 full=(Q,Q,Q)
 @lru_cache(None)
 def load_row(row):
  n,u,b=s.apply_aux(m,positive,plus=True,only=row)
  return [(min(pair,pos,Q-neg),min(pos,Q-neg),Q-neg)for neg,pos,pair in zip(n,u,b)]
 d_factor=ar*s.d
 x_selection={}
 for r in xs[1:]:
  for v in ux[1:]:
   d=r+v
   if d not in x_selection:
    x_selection[d]=bisect_left(s.aux,-(-d*d_factor//den))
  for v in ux[:-1]:
   d=r-v
   if d not in x_selection:
    x_selection[d]=bisect_left(s.aux,-(-d*d_factor//den))
 def line(rv,pv):
  ix=x_selection[rv]
  if ix==columns:
   return full
  y=-(-(pv*s.d-s.aux[ix]*den)*s.yd//(den*s.d))
  if y>y_max:
   return full
  row=bisect_left(s.y_axis,y)
  row=min(len(s.y_axis)-1,((row+5)//6)*6)
  return load_row(row)[ix]
 full_pay=2*Q*Q
 tot=mr*S0*full_pay
 intervals=[(a,b,w)for a,b,w in zip(ux,ux[1:],wu)if w]
 for r,rw in zip(xs[1:],wr):
  if not rw:
   continue
  p=pr*r
  q=mu*full_pay
  if r>s.T:
   for low,high,w in intervals:
    A,B,C0=line(r+high,p+pu*high)
    D,E,F0=line(r-low,p-pu*low)
    pay=2*(C0*E+B*F0-B*E)+A*(Q-F0)+(Q-C0)*D
    q+=w*pay
  else:
   for low,high,w in intervals:
    A,_,_=line(r+high,p+pu*high)
    D,_,_=line(r-low,p-pu*low)
    q+=w*Q*(A+D)
  tot+=rw*q
 return ceil(tot,2*Q*S0*S0)
from itertools import combinations_with_replacement,product
def truth_controls():
 v=list(combinations_with_replacement((-1,0,1),2));g=[0,0,1,1,2,3];sg=lambda x:(x>0)-(x<0)
 for b,i,j in product((0,1),range(6),range(6)):
  z=v[i]+v[j];M=bool(b and sg(z[0]+z[1])+sg(z[2]+z[3])>0)
  e=[z[k]+sg(z[k^1]+(sg(z[k^2]+z[k^3])if b else-1))>0 for k in range(4)]
  u,vv=g[i],g[j];pay=(int(u==3)+int(vv==3))if not b else 2*int(u>=1 and vv>=1 and max(u,vv)>=2)+int(min(u,vv)==0 and max(u,vv)==3)
  if pay!=int(M+e[0]+e[1]>=2)+int(M+e[2]+e[3]>=2):raise ValueError('wrong root quotient')
def literal_minimum_controls():
 from itertools import product
 tr=(-1,0,1);bb=(0,1);sg=lambda x:(x>0)-(x<0)
 split=lambda a,b,c:int(not a==b==c)
 for x,y in product(tr,repeat=2):
  c=[min(split(k,i,j)-x*i-y*j for i,j in product(bb,repeat=2))for k in bb]
  if c[0]-c[1]!=sg(x+y):raise ValueError('literal NAE recurrence')
 for b in bb:
  cand=[x for x in product(bb,repeat=5)if b or not x[4]]
  for z in product(tr,repeat=4):
   vals=[split(x[0],x[1],x[4])+split(x[2],x[3],x[4])-sum(v*w for v,w in zip(z,x))for x in cand]
   lit=tuple(min(x[j]for x,c in zip(cand,vals)if c==min(vals))for j in range(5))
   e=[int(z[i]+sg(z[i^1]+(sg(z[i^2]+z[i^3])if b else-1))>0)for i in range(4)]
   m=int(bool(b and sg(z[0]+z[1])+sg(z[2]+z[3])>0))
   if lit!=(*e,m):raise ValueError('literal root minimizer')
def line_step(conv,v,negative):
 rows,_,_,merge,_,le,lo,norm,tot,parts,cnt,*_=conv.M
 if v is not None:v=v+[Q if negative else 0]
 out=[];shift=60+LQ
 window=(parts[0].start,parts[-1].stop)
 zero=[0]*cnt;miss=[Q-((x>>shift)//121)for x in tot]
 for fe,fo,_,_,oe,oo,ne,no,c in rows:
  e,o=(ne,no)if negative else(oe,oo)
  if not(e or o or c):
   out.extend(zero if negative else miss)
   continue
  a,b=(le,lo)if v is None else(le-fe(v),lo-fo(v))
  xs=coefficients(merge(a,o,b,e,window=window),parts)
  if c:
   xs=[x*r for x,r in zip(xs,norm)]
   for at,fi,_,mass in c:xs[at]+=((mass if negative else -mass)<<LQ)*(Q if v is None else Q-v[fi])
  else:xs=(x*r for x,r in zip(xs,norm))
  out.extend(((x>>shift)//121 for x in xs)if negative else
             (Q-(((z-x)>>shift)//121)for x,z in zip(xs,tot)))
 return out
def collar_start(conv,k):
 m=[0]*conv.msize;p=[Q]*conv.msize
 # Each line tail changes only when its opposite tail changes.
 for t in range(k):
  if t%2:m=list(map(max,m,line_step(conv,p,True)))
  else:p=list(map(min,p,line_step(conv,m if t else None,False)))
  need(all(0<=x<=Q-y and y<=Q for x,y in zip(m,p)),'line tail simplex')
 return m,p
from array import array
from hashlib import sha256
CAP_NUMERATOR=12227985960501985609
SCORE='2351489041669603278906593419/458549473518824460337500000'
DIGESTS=('a7c6f5ba22d7181ac23cee3924dc700e690f12283df9faed88e84318fb472878','1fb9f63eecbea98a2944c83be1ba68da51403cd9ed43b392bce5472569fe1e5a')
KNOTS=((r'''[-mKPI\6|{P6OchL` K%t}E9wva?:X\8n0jYJ":E.lE8-#.:o`FUha!#9!tsr0IH2a1mAj/atxe{TJ&C#m0|*$(=i4MeB5v,*Uez4scfTtlT2ae.6P="4w`.<,0hUP~QFP/\PB\a-8|7Q=9|ov7}s4P8"=ebg*Hl0VLy=1c^;@oToBhI=f@,&E6?D&:u%*"x$qS1f:aCI=\F ^DRM1gcfC=VpI-V(r,X:OmWU(  4zD.PhD $aqb0$G_,H=lV^Kkb!9'BhxzY\e"Ev.W-W *r`2w4YQw7)0Q=3 mm!-{6zl5D&@Nj)8GV`\9-1x5)C$ARA#+,iv"]%RHKrrTg8Fov<#9`[naU6W4p7Ll,,=Bf1SEE> v*?0.,NPa4)c0Z2W>CNMX%!WVf4v|KF"ZXg~m'M-=[R )s+B>?|(oJ\eH'WBR($^DvcKS(G5e<2:"zl95w!-gJ4avY\T:+?bobSs@$JT_fM[R&BaC-+Xi?ps`74?ghpq%uPVi<au\V^leD8+5!5Akr6ao2xb`|<z{ZJ!9fs&LW^=YMZog$=:"ad0GYw'eM}JFar5Ql~=]S-YtQKn{evLZ\S: 5BqE*GzZ-lC<2`x!Hjw%ymckv`?`fkN*Q_)R{lJ293h`q+^L=7dP)Rn}=A'e8n72M~6qf"[YTf%#K-vh/(3H~)l0Ta3ihuB3hXJ[v<zWhyEBnIO,y^_ZOKyO5=KGCI=r5~d|8>/!;f1-,=4PG2--|@HI&Sq5yB|Rz[=*\x1)VXy,iX[^|qtjr[/t~)YbX($41%i)p`<)^17vb*Hl=FXE]4G>^=8,aN8t.B>gh~j.LW<pKEa3"%0id}gXM-6\#"A^{l.?+\`t[ <[ni{h%"[:7Mkn;[gh}:c,yukLul?PDh`9h7_E=45y>@LaeD\##8v]our8FSK5ani?}dDvL;s1+:b\Hq7aY)nJkqWqknr=UHz+r)Z~]G7L;Na{FWMA+(CCA`KxRGz:EjxME:)sWg%6-n`wGC]bXDQN#-),E{XP`\qq,:)pd%>][y8]B%o'~W:u|H`t7S}EK?zi;JcE5NW`D-Aygd#y4Ls_wE8mNzoRBqi^r={FC^ea)Nli)JfpHBZo6X8{_YMq 4lf+!rqvP`c&exFsyM9y$#"JR1E`Dq;;571qlGu.8%!01TH\mQw3_%86|/y<1FstQKz(IE8>UI2xonHU)ikPOBB];l@'x6YJ'"VHZx9/]plR|!yNZ,Xe~_%DTG\jc91Kk\!$OQQO'86?`QS}5[xG}$iC[e?:ZzvgkiVx2g63]Mp0@|mqPJ1+nZH>IkQ/OC uT=3:.l!k?%I0|V,[e@D;Fb]`e&<>l:3NWNuXiGO!la\m{[:>Kd3%--1EEz,wRc4;hr:(}n%n/pvrSOR:Ip{xgH,+*k)[J-! Xn-&%W;P#,%n^*R.C:8G[v~g`ZNTMWO~e{|2F<G9ka>yukQfa)vNWziHE^K9eK|x~+:TB[G}TxfLTiRo1!|]G7)(d_dSD{{<*;r'rk}jDDvL(brLM6 z4f?G[w*zILL3{*" =TD4"T-f@nrv}-JF3S6TI+u#@0j=>`{}c4tW?nee`pq,VrJD9~=I;^e[j [~]v|dfLMUK2/JAKR1"VQ{IpE}'a4y0fUb,oY{hX1:&lJYme2# s_L28.uS$-}G3r<|8r\~u#@4::lfzfl(>"m/`^%VM!%|jJ,{%>$wvwH'=4W7!<4mFVBL\vq}cS&BT*I%yYfg~Q1Zw?}3_y"ri".f!m^I`,#xh$ W/;,yOo&kRZm\Z.2PqL#`)D,`"/7:$?+]&cXSxD}V]~{YUcC'I%Py&*DISyX$%G`2XGFk/l~x\^L20;>pV=&&}:RIZyo]6!z96AFJ!<cyH;1:M"v%~06N! !q3A:e}!DIV%Qs+8c#WnaJ8JMWyyiaJal=JKTye=Tvn'cqJhP'l]DX0rnT LaX4bt\tFkG` M4Cnl7X<FwV-\h`@}8{.+Z&}>0Qs:[(Fhrl[wQL'YnQrbz-3;PoCgeA@!c7BQ}X4Rn3QKLehX<y+)%9yVm{yI^}:oWEW~Ys1d+_gPW*.q$IIkGvY^lBPU\p\PL<[,Oi+#[;y78U:"=E)|epLgW) \e9+6d<ZYVe6)q^lA@;=r%D/Bgn0"(CXhjC#M\mmJb*(8QGWJr3M1vz,>Q=H&~D^#TB"S&sRZ2~FKb^n8}d,#I6gCvd?Xt4=x=:tGTjulby^>VB&RM&dN}]@\1}t4so-1;%{MMEFKI0gy"s(E`AIjD"awKKv!y0rSc@@GyS}4[H\KF&wb3.1^tbRuFm Npc@FQF*kE+{qlAXQ5fo3+IMpOo!0fiBw0N!=K;\Em%|$*QAs.|XzhTSSdh\pHv6#zuvY:<a?eWlB!A`pR[YcY<aw(:^\k6iu:izft+eprcWA64qs~0&0TjN=}\gHk'5Ui;tVjiKu=buRCc(JFDmmE{ZB{gi4n6C`fS5O"i~?]a+U3g=D)FOu='KG/?(e oo!lGql[@>yQ2gg&9T#~ty6*<-dc*4PIdQM_[p57`3$ito 8KA+u![D!IO5$zZ\OdMa]yL4G&\yU~\bk~&q`}aiO<uM)|I`a\$`#+"4s01YJ4{(~bi{C)#;$_K.1~x+][n]"w"m1vD.+[Pl*}jyJ/IuzU4"eC`}):Ttpa{BY&Whf o840/74k)k*j#~$Y6lYKvV{g% )'Ng^,mQvwpSV*@Z{3.3?5ME]ybg8l=Hv'OiT^X^N!}cTWhnUcH~\^d.1%ws6(P4.fuZ^pi F?g$@/oAW&>?l+..+<4g@:Z],qqC|5G# #b:5_/$m+XPN$ga{oP\-&[ D<6lI%(.E,n8Pq44a'zkGb}~Yf^iJP]'OxpHKdV4;x>WU',Z8;n/aLmNr*W?tT|Gt-7iGDn\>-.t9G$p%*aKstv3n-Oq0Rad(nTw^oWKuA+4W{X-]|-vU,B/Qo.``_mPHq /VEC$uNL0fwCyU*p%WvF<`5&td%+:!Lh|4 ^n/."S/A1<0ZRF1|BK9_O {[VWi^5".,uQg67Ya5DqTFR6tk.|gM}RB*8IbI*@f%?Y}9kDmOu$*-6>b3KbeX,u%Ve0<3343#pHNA*C[CQ@TJk2m)?c:,Lj[4<\}+t)2A)T]x 5PMd HVU$V)8?eSAfb^q0`^{U'!{,;3Wf+J8Du0k#;=>)KDl3FJ1k?TS92\A~w6uQI6$UYV Hp}o,5 (st@."0%CW2Ay"xemn&kaW`U"zR^t0UpD8#Uyeds4JNDHca2^+,4TWzA4B6>Y|)BNznC>N'qrA^C\Kz?is89x$rY>S#YIf;<=QY $Y4:=]<csV/Zx5b"V%cg@&@QkSB>0.`&->\l|m[MEMA( V;@e Yo Q|?3w?h(."[dQcsk+mtz33FEe<)sSM6uQ-9~c6,Nb!XBK'.>sty~KP[f:WE9N[]Pb@'&:'.n<nj]pWC}?k+4\xS !/T6>{]V"k/jX(|&T&N%7}%A~.Q>f^":Nksg@u1ErW8A3! ~[8ILI/naX@cFG&S3U`>*:e]3_-#a;f*d;Y#asLa%49> !E&&zD?I\b. \c\Gql2F[1.L4mKAc}*&vyRi3JRg[j+I)%jQM+aj<Q:: *;+*Wz7ny^28X<&!"U%} u|y#y"::;DrPN{Y5ss`(N<%v'D8EX{q}xM}qp&O";''(UjEOX(1_n6aJ7b "hwpA0e-T6u(w?.|9J]p6z0JC$Q ={l,M>/0-8=^pVvN.%%SANzGCw9f0N/3n(q!0ht]lhxY8Z-aGlD)s\Lw@d!sYb1RU?xj kI=Yf4X{E6 ;83@I3JnU^%H/EpZ5wYPoVfkCKxH+'}Onm6+NFfPgi!yTkI[lrr40B3c1K?|_+-%6K"cOE/LAuKsini|_~vWhH]WzJ#Y|0WScZ>ei@GTT<vA1kjoZ2YK;r%o/O(|WSIE7Cw00hhkMT.][H^TwitIZI5VDWnbQ8/b*/xa'uk$}_+%ALN0HY\T*&_O3dQ 8'@\PN]SV6.bPc|O" 6bXCTJ80B25218[_}g=)lR.^6'A1ZqOG4Elw\]E;~2BHR,ALL<m]&vJELNN+{LxvnnX,FFz'L 0[G>T&GtsYf%M(;y3-=/iG:W+aEuE371,a#7yhz\+ob}75]R{kMs6f(ZS!AJF=j\7-*!wm@q'%a]6hkJU0;@(8<f6#/4=LBg0G~^jz0V0!mN0E5+ZIhE21rZ?WR@Q86~$Uj='mi?'qiXO%i#.Y<O[S!4=%3ncDJJ2pg5wVDtU7g2/m:)=RLnICj\-oGE_e]mE5)_;*P-8-XLBY{DX;WnJB3hJ#*0[FCr`Caf0R *#55@fqe*fS4h"-y&RMU|^>Dk6"nW%%MF$TEaH+UvbwG? ;GjTS=x%[4C(TFth@2b^?QL#Iq|x*fp*74wRdJs'1*@?MPK{V18DJ[VO_|tJY1`[i&17x~a3"PTVzKz*nJ8DhCXn/fwBb(H,u KfV5TcwH|=]Pe>c_bxGvI*'(4(jr81VyP`Dvu=|UxNUM-]BC,~D+d5cu=58:9WD5~G$2 +,@CC"@2\PSI"xR'bWEv}a~^~u-=n@ Wg-pTVKi#\}cj\qqG<Z0a4Zy>-.e%!~_.ap6kP4^OuI2p==d0X9WV6DP|[L%'1V|y9$tcz59D;}SeEM+@5bnWd9!4j`(u4%8An#AKo_H_8glbk|8z)oml\KrYz,Rl02>t~7."XLkYSN@hUdJ!GU#cJ>}IPP?+zs^nF=P2DfGu8>Y,Sk;udcRm6"\OfT~],x6<H'Vt[CJ67"L0Y`]~:$\KoR~!Rg1DsDM&Xr_CBT'7%*K2k)z>j34 ,zR'l<kPRkgx:!jRl@L|Y,KPvQDd\"op(@5Pl1!.o.= xYKd$ **/SwEh8g`~6dOLG47`L*(]~!T>fiOG&T~:5pU?JnQ<f<=e_KYJ$V/#Wl&0)4/L#9lt4><K49h]Gw1*k&pX.?Z^z9zjm"0i>YOpfp\l(@"PgXT).=ot[r:Z$ZT%(s"k%e~MZ9^:K.I05P%uLPyd@9s&'Usi8\;+qY<7U%>`J<l08;:H@,Q/Z>W l}RiR2[3vR:N{()|:[zW3?4nh]&}f!a`t_-u !($}7_ikXWDqxg?[_?(u,xAfJ4pu}S-2;B1WMkng`&0+oQSaj<J0EgzUt<II][@@/Z!aeasEm3ziP?A>MO$P@?P~,v&4jqNh0TOE<uaDO0IV_/D`A~[GLH>t[O3q6_E BiHsnArBc|bw# W;jO|&05a+#l_8k^wDzWeS{%jlO@%8ntrbth7MPDwhVa|vLY5jFg},#r$V0G${qhAWH<YKGkxyg$)6>z>}[4_abXs6E^vPETk=+{u8R+x ,jz"Gli.%&&wxRSyer:"`4eh8%k8p!P5A7Z^\[z'h~`%"iXo<=7z*BJTL+onG)%/6\:x$^fJEkrb+2-_gE)v28`XrALO*6bIvM%w*Ye4-K,VFur+/M#)#Iz@nx+-SE0vVs%{Ho!Z*%tBe$+Q.7C(Z"`-IO*p.;$OpdD!QXo8K6dFn"%$H<82 Qab^!rGN[?;>FffRY:L*~8D|@^9mi}@Sl8pw%xRt>Th@9p5IMN|9w1UT9iOKO/gd{)"0_R~~Ll\pwsHTy|WTE45\lM?o&tp.d2Vho/d,*>!<<*z%WY9#kG@@FG2Jj@YV<+Sp{myZM$F]ZAm@y7F!,iOn)gj|:&LsD#9q1AYq3nMXWOBRpN:!&xXc1#;#^@{7!fr Hz=DgnWNhvSUWz#B]Hl`$e"[v5e6s[GNQF>8Q_JK);{p.o&$8fOT TZ)kE3=513CQW29160(<l2gU:x"XPFT<;N[Qk"j{}>.I|4>{C$MX`RTqk&.gyLQR,(Fu<@4wdbq |B~=XUd28?k[h[_Uq 7r6"BSNqL^%u#N[gT"hTCKGv?=q*T{y)^5EV+EI$#'X{~CZa,X1exB%|`A2h%Kh:s]i^~+VA=@)+4%v-|.O5b&u==Q;EvwP+SbXe=X`H"3lb}57ov5Aa7CGp&sSytg0}GK>}4AJTQ-|Hc\=G02*fmIgGq@eJPFa_ZI.c=N*z'qjx /M0Vg1f-H>u;4:Jees ef?_}+zxdIW-BYonkgWqP?@lo}g7N3Gz.L&bB97G4Fw<3.m5DTd;l)amrF-t zib3<g!^w.M 1S"sz+I8.>/:/OAWg%OWfizAEN? ^Kl(';}~.cVM"KAfz`rx?YHyJI0M2l5W0]9VU8%E<95(},mpNr'teMA 2(sDZ]](4XDEP;0rdo5!ov bZ{ly]K{:Xl='69KNk=`'@U{d}0#`eoumW_}9`\B Y4S.}8T(@;m!+c,Qa|3QL(G<85g*=s9["k}UCUaKn'ua,IqsH}$\kr.b ZgOgX\j,i/*~PY`O<_q98d3wI:a.wn8iE|LI"V9<G%5[:*tfRT~RPuf8)IY233Q[(gw1S\)SI^.OUtt]}.>AljU1A3pDh=%GfrWUoVcR8')b(UUhw[fbb=.jc)`'1H?zQXhrh~A>sG^\[NF_^lHf6`_@I#*'93wGy/yB`Cy<$c6s&]f@1b!_(wB:oz~aKLc_s1Jl/hg%>\q*R+teo>g$h?n-teNLVLcax1!l7{Hx/2n[a]vZDT=SRkOB$[,mT.EU$e+_&i u4;(<'2S?zakd!6=U0QJ{qM"``2nEW:;pt;GS!neh7=!SD1<LU`?!:zC_Q~=a\T657VO:.)m:Va0qjx)E+-y{^fe>fD2%QO+MC])Hk2)WoaiXdI*=a#T,w1v=;W(7O|eR5?$)L}SUyq#Uy#\cB&-3P&cfUysD#g<IMgge9XssOe/dzRTM~Z<"^BX|/}VTAdX.D7Z8(wV@WFh*o8bb^RRXmB5thHEhYAv@w G}X&`Vo/>:4b/rV@TII:n#af</Q]UQdeehs|zX,<fSl'GLF.$m4"m5yv1wGeut*;8ck?iJr'5MDM@R8jS0H%/4A RBy<|'r:(rcD+\!'''[:-1]),(r'''!%49\JE=TcljD?BR9&w:!!.e&q4yL}cak(jh{[:G<,F|4c_JQc2Pk6mk/Qa.ND2b*/_2j+I-7zKscQX_z;/5upK/OerlyErL&g}-A+'YT~gw*coM;j*419x~XX;l!Oh]{1#kZ{TtE>J\q7J6@[**6HYoVp7xE${.{dmWO\[[A_=zz~4C'unUpz*?CDD[Olle;\|(._X'=!QV&b qYQ(*+BiI -3DZdXWw}j8f`JHqCD ,W4.}=$n!3ik>^['Q!8!5 D[9X}hY);n4j;]m6U~HFM{Ytu*?d"Lcsp3^^#-8fAb`puFE=;-H.IdVzMy(JCkLXj`JlYT4PCV#)lloV|r:E]J[ol;pJ%=A}w\^d0!5/%FNo<jk/0gOkP|XpyDy5bv&'XhM`Z/E?b7HdOJ8qU)JEC]b37[5I> s<7~?}SMyL1sQlNVh9$8N>bmua"CJn1lNi9bsD]kIBj4#/O+K@;3%XJ>.KsM#)sa* k.Dkvtgv;Tf)U8yK\VS-IR~V:PNEPa0eW ^]}F>4P5heq|6P^*w@$,[\Z].Rx"r@{KgQ6VB-`:oVqHbi`<'Z#WfkLrtGK+OC'6q0(x+y85H"snZNfLa2QcEsW_~9z+hzo|dHFUH*x(gTHTdQ~~MI\#?(qt#U_1~M/@Ugxpwp;*3}gEyw,|ex``&PHQ[$09;SE227`d8<_)!-csULPAsxp$ESWTa<eU_:x+()If s^XhM:| U:OeS3//DT/-<${J#H.nFr:-Uz?Q3ba0ttFjg-S;|16"C`L>P${wC|#MceQl;yj(Q"pXKgK<~JK02I3#D!A<;YoQ)?o|/CK{&OQ(Ox9h%mg}]Oj+-U~3^Q+^I-8+W$y="Bo~4#3\i=2q)|;l$wyP~Q'g#rff^1\.v`}jii_HSy-*W-=.Y#!_7E-0cy#=\#7gM|QW.?w@yala#1aL}9oSE)W@VC",]3.@rwsOd7523d:p?)g9YgjM][j4L>cB'g4bSeQR:PgD1d#T^(KJ@u3~5i\P6=gPRE>NaN^2nBbZ/ b mK`aif./4pO,}KkM.~@ufDPZ0#EK RRp]0]8-Abyw;8`JV~V<kh"HCO0blo!Y9pnG%=e%Z,2W-1Un9j8^S8etRO6]!x<Tq+&_h~UX/kJWD#/\Su*w%sODx(u<N~$]yQH9*=y.a(@)\U=<ttc4h6~T4q]$>Aj@p:7|va,)ySHQ?=UL=U7_^g5nT}7_a/$Y9>Hyl>9@"7taQ.6\x<uHd^M4W[_^h M`5lGw'FEgZc|\ntoic@1#?MxuZ8:Z`8jh!/OWY0L]v-t`?qW-`]GVXzSVH>K/"gc,[y#Wc_o9^9%[8&j3G4k-LQt!>v5RbckLX<A1~X%s1jh3&90g&?$g[ZnMx*+:F6Mfgwi"A<8m7+XLSZlv/qD_D?MEMD,L1],A`'>|3H!X *bA -E2i?/\(iP1?zg7]t&")nXBS!{z{cg$D6>'EW&$nvrf1g PmGCd{i*IUhy\C? 4}T:SAC)4h3^ms,I"/2#Zu6Z'G~;Plr4-ANj]?lp-P*y/L@P_:e]5*SSgssmO*P#XsTRwoM:55e#hT1Yf*3uP9l:kn3f/n&0O>Nm32YQi2XdH37o#T,I8?=#-cuZ@hS9Q[].Bq;/G0$E>.p")~B1Wj=8W=)ICJ_;@&lGob\-L`a9 P{EfmntsJbST[i290\\p5sv(kH`r:D7$7s>1?4^T7qOH{V'bH2E5L0.-%T07-??Dol^Z3xWm5%u>,1V.Z_e$"09=\?NsvMX@WK'E<Gyv#^k[2/nJj?;t3)LQ_3W(CyQTW818SA63](ru->Wjf)L'{SSjW f~$#?iB:L7EwMZ!)_Xcf`e8(2k&:rQ#g=(~lv6km2M7r*gVA-KrKc^ayxqoe%`p=k$c4GG~MfB42;d>js6MOBMoxzILLI%VRVy?kT8j0ffF.n|SdF~h%4gQ4Mx:d]n"iFRFHd1^]$wAND?"$H,K~*__!gk}!T_Ae/ssMing*eBEO/UeyC0a]90O@ULY*]P<EX;4k'&*)V#wR|kM{xJ7MVFB`3@9-c_Ldn>`/XZ8N-]$X:Us[54`M6QSQ'1N:'*`*'SaPogy/29_7'fl'o$m+gK+,TMxf$F.)<|RQ\A_3UM >ShTaoz4`BwsT#!qBGp?RkmzK!a%@KFO+)].<O)5.Z-Ic6\O\-TWhr5%x;Fw'a&"N7?:.8)*0Rnj4k94NF9B,b9G"(O~C?Bj19nTU3[np};zraH'9`<J1t|H$=0J`#Ju"-1r,M</lY]K65WrQ!eP7Pm&zwq@a~J&S[asLCe?";haX,S4.RUo-hQ}bqB.9Va`teR#|>QnaLkiEmv+Knz~XNiWCn)%dXC:HUL4!:\_[K tf#3_I%wWpS}`E{=Nl+^uQXJy;k[r%:5G"|:?E2L_yjC)2}!`54Iln*wm@BbnT+8+Uo5RdOBY]i?e`+dY?&wuPIA[NrOARKO%E|ch&N4,U Fq#oXMBSl'xiN$]' n0Vq(i[S8WO6oi-VkdHTT9*<s<Qg_p<:a,_&2F#Lslb{(2*@B^&(?tS1=BH9OVASsj3.TK(N-)wH=[[Dudqx-:.CY!G"Q!/,FCUOD?QMwpRjn,3A:dmt7ZQ[@RUT{I2eU3"p?]#;"hSZA)[|>:4!'o!-<BezOkxYB^3GQ?oG=/mvt}c`T2A +]!&`!]k@$*p-X3ai'$uj)\8wHXEUI~8O=lP**="&xlN]X2geIZ0vwJl^x8L]3s)wrm*FK*/*sy;*f?"FFJEzdO$e^*r#JHQbK:dqYs~aJ9NZ3<69G0!4f1E0D-$TKw~@/i}_3b00*y)/w#EE|h.S%=5^{*M;LO-ys*=LT4>{WGqg!uLl6O6d\1&x:POE{T_i5g4)`(oi^#ti<P@]56Ojq2ZqpaRY$Sh<3SUJS_]j!T-).O4EhoRa02[>oL8mxvZtAIKB$!byrhmJCmkKA#o//UUg9RWVF:3rx+Fy=%-/>4<'v@qLv#u>d$:sKn~re*R>:.E!Qm+2b1g)GS="aAwg4tDa"yt*?'64^yd@T)^]Z;.7vu8sDhKN+]BIJZi;P?YcA46]6DSq4H-2k/Q9~~y!lj\^*VtBgR?:#6mm@3H>@=,FBn&'6>YI`E33^bF?b$IXwh+TIwxa\+N'4W>/VZsS\;20k&u\h$KEdf(zmH]*> 0{cEB}J`q\wibPPTPDY35q5k:Ch&rB0'H'Xk@vRaNknC%qoI,B0Gqp1GuktC9W[;=5jU)CKTuC^ _l!}=,&J`:*\bX!{,v|P(MHJj^JWY^k\Ix}=S};$gO^MRf@i7x5Te|*igxp3@A="Bc26}5J`TW8xV`uBfh.G]P.u?j=+O>BPdeq/2ER<9]l8x#"W,9U Y>u$#n{uN3`cL{{fC:%9S&*6e>2./qt6mlWNRT1Qs.&)(@QY/$eM`\rW<#K$$^>C7b/k:rkq""F@g86=GwL/+h;NYf7;[G]e?qhH=bAj~.I2(LQ?>aL5BV8VafaE2Ik3go6T4L]}Ak41"\i\_h0_LR}2\T~=+b$6kbJx:SX6BAWUim0R!Kw*`>_hH:4`O.NI6n?1N{6E,q%+Au<#OYG.*s%]ksm@B{)>,Ge}#GXND(Z"=B7`b11ZRHy,!S|2*.I]W-J,r+^;r^R4.oFyd]{A"5)Hur4~z.3KK|=EN>oFof}7@'C]/f2`u4M[SJFcEH~m[fT<u&97"AG-_W3h>$W&m\`ztWV^ZIE2;r80c'&IDG*O=3%_8g0mU87bmh8SOA0NAE<W[BLYFz2@)De0UjjGf"*0q?&vJ7TLt.k."twFh8lU`ZsqW=hb-@:7Y^zB1f?Yk=|Vf<>j%;xGPjh& *%B.Bmb&I}Q"mAYn4+y@UcC2h|xg?HM' _tm;ZaKr%(%dBI`W`UE>)w7@WWk]1NP$=oK!_8?\xa.^y-D_M6/>rz{t-5 U"/<JJn1=n:&ak8aNzJcRZw}@"/`C5E*]>BVUV 0\HPCd+=AUb+3DN dtbO7kUYA:}m?NGN*A8\0<1ho BA&wCp!XZG9A-2F}JW^t_!&lXE{c0xgz|;;RMEHV}wGE{#Y3B,Yam"FWu3$ga`&5U[{\5pgmIHg4BRS_3V "/0^847XcKgC#G7<-E?^Tcl"@<u)WU0g;#lh0@9mV4q1m-C& ];[@K+{:oyw"WxG%:}M-x[g/pcm4jM|`'N042|u88U29]&m/,Lm?OqcGA69pX<=H+rVfuds5bqVJt}'oV1Gl"OkqSYt3qc;6ruQ4J'@|_T88)|n+zb]OnVB0OCm`=Wek;S`gxTko"LmLB;b/$Kq[BXIxRIo,*>l ON]#5 kp{(}X= 0P~Y~q+}w>K4Q2{dRI#&s)z,2QDgOf_Y1}1hL5Fo$} ~NH*h}){8D},*Hu3q}6AS"3%`oW@OB>g[#TrtZ@GZ,~$Xdaji)g/;O!lt*xeu_2f)CC=}]o)M22auBiN^/rNCvdxM3M'~rDjDF'Bv..)D_!&x+}o~x,>kvoCQ]V%-S\KsFQhZ{+mmsL>d+Jn%[ TG]PlO&JKw=L|Ovc0,fL,%x/W[r?Bvh>qlwS&n((L>=9Euj\J|dytfyx P&JFd#(Y*LO 7yANA))qYuGZSTRvoj8t#iYfdL$/o@33q*~xQ=},M+Z \h^."wk:`XwzI=tkXF /GC.xb8z/H!]2D%GFE|6<bZ_pIhJe*jR6?a? N>tk,z7[Ze_y;G3w'es2*"#^*?'.,sn"0M&6D1}A}o\vjCcyZo,]{1P9?^VLWFG|9-y|`zhjFL\d`f@--vVO7:$Ic5sDj"Qq05Kz\naC[kX(p0L`:mv'jG+~stMt,{pjf)U|zX0+xua\$Jhm?s%AfQH$jj63;L]<DKr<(g Ab!Tn P4Y+Of]EF%ZypsQT 6WO9->X5#.{"zyxl_J}Bs#`qK[~`+{_rZA t=3is,RiNm+MZ G|X;uWh*Ff)l.?KV.:$r J<FtW"2D8?Y6C<;'5%Qb7!>-Kl=^shGm+2htiqv!bU|KwmG$_T ] Q^_zdazhUH^]Sb:+`({SVMts{fg)ey<+8sn1uk1C$N(G~'?"i0|\oK%\e5\No^4y(v}Qa.-zQ0)bw-p|YhPn8G>N`(i@0'j}B{-j61x|_!ol,E<B-a$?UanKH[_QgEE0k\g&1_Dbp@-"t0v'<k.T$Y/wbi6Y}F[8e!8un%6,fuNE#6A]+=+zF)F|A`Q]-Eo8tL{.5Vf_KLN5$Utz[*E2A_')-%O,F6i9OpWrUhUY5y IXwDy5`]w1jjFFLh*EHJq;;i.AI>u]D(/`km.'YE{|!A34GTD`.ZMuU4lbkz+1 O/JxBJ-U=D!Vjf+vH^pDG2^M}3%'W<nmm%%qG25-y4`6Z.c0c4Xyv<9oeXD{\>gk=9.R]r#}l9I,}\u6w}l<i&q8-W}/9M{sNmdj"xhTR?_1q30`$6#pLP<jsU4U[`P0E0 q@NL%QJYK\w#`&UO`T[QteNLuS_9$) hWjNb@28Ua"Umr[ceQw?<qX!_T>:X{_bb1OSZm_R#<Rdca`4XD|6`+jZrQ;c5>Cn0G5oTa3v%O", Gy%x?PKO&~+~v4mc@dfD,8;Wy(+"g)!ioTlXUqtD7*V6~e]3<ydM*Q:BN,N<DK-[?.cPLJ?j0'8?+SE;-rSLSOv'y{Ve~$lE`50Gi@^PCv~GF_7vehQ _JORtR*xyQ@WJFYFFL|U$Njx-0K\@HzZZ-1BRq=$GA=~@!:%,25~L{?_(#g*(bSZZj-d(Unp0lqwW(w~wZ0<39nQEsbo3.s+aK@tlD%0!i'=|I""PhOq'9Ra)eH=*?'6]|dy)U5ui9I'D!o4OmZ"@-yA!@v5"lE;1Cw,T@)2Q)vD|SY`kFd^rDvsjkt)Wsh/4W|yr`=gmWqPI*BcgD(?(_7cOuZb nKZPi4S"fI8T4Kp$4p[7T1*sAoI!^t(<*o^&S+#7Y*N'iH&Zi7Z*1-\P|$N].e==gV`,Yt`<A6@+#mEeGswtq!h*tZ&n8i',`, #o/rwZs!n=`/?2ibfvMnu$<MYWP4V"${9t,OL-4uwvnM4Wuiud$Zkx~'<PEe3)o'z2lCl]XbOG,=\63vbnPKI*;)Wetg*yc&cEQKMw9DUHU+6;=lXUC^`W-K$WFLzW%xaEU2JXtB]mx[sTb"vS@%%-(#1L8gUotSGS8~mVCXh'7Ugk_WN,d`\w"]/zY5 0?8\}/c=MSU@iJScfm*&+>T}v?<cVEmlyT-RFXsrXqJ4qJ~4hM0m'dKYD^rXo`SlV3g:*D_6l"u/P|-J[bQN>|Gqkn@i92|W\6.iQ)cO-rj~#t1OUSPQe!j5g!9d_,eh{]~<)0O+TxL',|E};kM8$KE+%l*eQQ9(CUl)~iGa#/-LsB#`|E+EU,y0x0Q}[W">|R1lM0JZJhP=Qg?ThA[~[}l.vJYy1p{{2x'~$Dg J,6ix`P$QpM<:UhNdx,0)*G3dUMM&%cq=ae7$E8C%",C3n:}wq.6!ZfPGy8rdDhu+Q^yt]]bRjfr=ro=P-^(u\ob\MaGZn~vVB=ih@_)fWg aecm^U-4f2*26@+gp'V]=4%&DBdn8b<&Hjj:7*96B+pj}m8}LO5bviBc"H3IPvX<D67`]$uva-*VWAZLEpU+>~-@>q~Tp\<X3\^x,3ctkx<'kh:Wc9%S(`6A&iyl%:w.igtqj(fq>\U1U1hb1A2Q)KC*c35!0$=NmRsv|0!; H6J6nr2Se5;LWpy=l #R\{f;?)h@WA\ksS!r/!$Pmx#[YfX#ZgR30'2G737vfAuTpj _vux}v`\QC6L:i[2RU:.HU1R.tdLHoiH3'e3W3poAFz-1TfI^qzus,jqVl%r,JEh1zo1eCu?-nx< {]TtkNzzll$u/O$+FeOfT{t1ajby"T&#0?ig$uYn/M39Nw!4d-wBU3<:yfmU<J5g21`xYEc0h-M7+'1{(kRSfGf+$*Z ^u!'''[:-1]))
COLLAR_DEPTH=3
PREFIX_DEPTH=10
PATH_DEN=121<<(20+40+LQ)
PATH_SPLITS=12
PATH_LAYERS=3*PATH_DEN*Q*8**PATH_SPLITS
GRID_STEP=1250
ROOT_UPPER=8158
def positive(a,b,c,d,left):
 if min(a,b,c,d)>0:return True
 h=a+3*b+3*c+d
 if min(a,h,d)<=0 or not left:return False
 return positive(8*a,4*(a+b),2*(a+2*b+c),h,left-1)and positive(h,2*(b+2*c+d),4*(c+d),8*d,left-1)
def auxiliary_path_tables(conv,laws):
 rows,merge,width,full,norm,twonorm,total_weighted,parts,cnt,residue=conv.A
 shift=20+40+LQ
 def square(a):
  raw=merge(a[0],a[1],a[2]<<64,a[3])if residue==1 else merge(a[0],a[3],a[1],a[2])
  return int.from_bytes(raw,'little')
 def append(out,A,B,c,factors):
  ma=coefficients((A-c).to_bytes(width,'little'),parts)
  po=coefficients((B-c).to_bytes(width,'little'),parts)
  m=[((x*r)>>shift)//121 for x,r in zip(ma,factors)]
  p=[Q-(((total-y*r)>>shift)//121)for y,r,total in zip(po,factors,total_weighted)]
  need(all(0<=x<=Q-y and y<=Q for x,y in zip(m,p)),'auxiliary tail')
  out[0].extend(m)
  out[1].extend(p)
 squares=[(array('H'),array('H'))for _ in laws]
 crosses=[(array('H'),array('H'))for _ in laws[1:]]
 inputs=[(m+[0],p+[Q])for m,p in laws]
 used=set().union(*conv.aux_reads)
 empty=([0]*cnt,[Q]*cnt)
 for row,gets in enumerate(rows):
  if row not in used:
   for m,p in squares+crosses:
    m.extend(empty[0]);p.extend(empty[1])
   continue
  prev=None
  for i,(m,p)in enumerate(inputs):
   fm=[get(m)for get in gets]
   fp=[get(p)for get in gets]
   neg=[v-q for v,q in zip(full,fp)]
   pos=[v-q for v,q in zip(full,fm)]
   zero=[v-q for v,q in zip(neg,fm)]
   lanes=(neg,pos,zero)
   products=tuple(map(square,lanes))
   append(squares[i],*products,twonorm)
   if prev is not None:
    earlier,earlier_products=prev
    cross=tuple(square(tuple(map(add,a,b)))-aa-bb
    for a,b,aa,bb in zip(earlier,lanes,earlier_products,products))
    append(crosses[i-1],*cross,norm)
   prev=lanes,products
 for m,p in squares+crosses:
  m.append(0)
  p.append(Q)
 return squares,crosses
def path_probes(conv,row,left,right,la,mid,ra,cache,product,jlo,jpo):
 rows,_,_,merge,width,full_e,full_o,norm,_,parts,_,_,_,g_even,g_odd=conv.M
 _,_,ge,go,on_e,on_o,_,_,corrections=rows[row]
 fs,gs=cache
 f0=fs[row,id(left[0]),id(left[1])]
 f1=fs[row,id(right[0]),id(right[1])]
 g0=gs[row,id(la[0]),id(la[1])]
 g1=gs[row,id(ra[0]),id(ra[1])]
 gb=(ge(mid[0]),go(mid[0]),ge(mid[1]),go(mid[1]))
 df=tuple(b-a for a,b in zip(f0,f1))
 h=tuple(a-2*b+c for a,b,c in zip(g0,gb,g1))
 f=tuple(a+b for a,b in zip(f1,df))
 g=tuple(a+4*(c-b)for a,b,c in zip(g0,gb,g1))
 def odd(ae,ao,be,bo):
  neg0=(ae<0)!=(bo<0);neg1=(ao<0)!=(be<0)
  if neg0==neg1:
   v=int.from_bytes(merge(abs(ae),abs(bo),abs(ao),abs(be)),'little')
   return -v if neg0 else v
  a=int.from_bytes(product(abs(ae),abs(bo)),'little')
  b=int.from_bytes(product(abs(ao),abs(be)),'little')
  return b-a if neg0 else a-b
 def lanes(f,g,scale):
  fm_e,fm_o,fp_e,fp_o=f
  gm_e,gm_o,gp_e,gp_o=g
  m_e,m_o=scale*full_e-fp_e,scale*full_o-fp_o
  q_e,q_o=scale*on_e-gm_e,scale*on_o-gm_o
  z=odd(m_e-fm_e,m_o-fm_o,q_e-gp_e,q_o-gp_o)
  lo=odd(m_e,m_o,scale*g_even-gp_e,scale*g_odd-gp_o)-z
  po=odd(scale*full_e-fm_e,scale*full_o-fm_o,q_e,q_o)-z
  return lo,po
 def read(value):
  raw=memoryview(value.to_bytes(width,'little',signed=True)).cast('q')
  return (raw[d]+(raw[d-1]<0)for s in parts for d in range(s.start,s.stop,s.step))
 d0,d1=lanes(df,h,0)
 e0,e1=lanes(f,g,1)
 dm=[v*n for v,n in zip(read(d0),norm)]
 dp=[-v*n for v,n in zip(read(d1),norm)]
 em=[v*n for v,n in zip(read(e0-jlo),norm)]
 ep=[-v*n for v,n in zip(read(e1-jpo),norm)]
 if corrections:
  gi=corrections[0][2]
  gm,gp=ra[0][gi],ra[1][gi]
  hm,hp=gm+la[0][gi]-2*mid[0][gi],gp+la[1][gi]-2*mid[1][gi]
  ym,yp=la[0][gi]+4*(gm-mid[0][gi]),la[1][gi]+4*(gp-mid[1][gi])
  gz,yz,hz=Q-gm-gp,Q-ym-yp,-hm-hp
  for at,fi,_,mass in corrections:
   fm,fp=right[0][fi],right[1][fi]
   dx,dy=fm-left[0][fi],fp-left[1][fi]
   dm[at]+=(dy*hm-dx*hz)*mass
   dp[at]+=(dy*hz-dx*hp)*mass
   em[at]+=((Q-fp-dy)*(Q-ym)-(fm+dx)*yz-(Q-fp)*(Q-gm)+fm*gz)*mass
   ep[at]+=((fp+dy)*yz+(Q-fm-dx)*yp-fp*gz-(Q-fm)*gp)*mass
 return dm+dp,em+ep
def path_difference_bound(left,right):
 return max(max(abs(a:=x-y),abs(b:=p-q),abs(a+b))
            for x,p,y,q in zip(*left,*right))
def path_second_difference_bound(left,middle,right):
 return max(max(abs(a:=x+y-2*z),abs(b:=p+q-2*r),abs(a+b))
            for x,p,z,r,y,q in zip(*left,*middle,*right))
def path_verify(conv,*laws):
 squares,crosses=auxiliary_path_tables(conv,laws)
 main=[(m+[0],p+[Q])for m,p in laws]
 moved=0
 den=[PATH_DEN*x for x in range(3*Q+1)]
 M=conv.apply_main
 W=len(conv.main)
 _,product,_=packed_arithmetic(conv.Nm+1)
 for left,right,la,mid,ra in zip(main,main[1:],squares,crosses,squares[1:]):
  f=path_difference_bound(left,right)
  g=path_difference_bound(la,ra)
  h=path_second_difference_bound(la,mid,ra)
  t=g+2*h
  need(2*conv.main_limb_bound*max(Q*(f+t)+f*t,f*h)<(1<<63)-1,'signed path carry')
 for row,(_,_,_,_,on_e,on_o,_,_,corrections) in enumerate(conv.M[0]):
  start=row*W;end=start+W
  slices=[m[start:end]+[Q-x for x in p[start:end]]for m,p in laws]
  cache=({},{})
  last=None
  for i,(a,b)in enumerate(zip(slices,slices[1:])):
   if not any(x<y for x,y in zip(a,b)):
    last=None
    continue
   left,right=main[i:i+2]
   la,ra=squares[i:i+2]
   mid=crosses[i]
   A=M(*left,*la,only=row,raw=True,cache=cache)if last is None else last
   if not(on_e or on_o or corrections):
    J=M(*right,*ra,only=row,raw=True,cache=cache)
    last=J
    for x,y,aa,jj in zip(a,b,A,J):
     if x<y:
      moved+=1
      need(aa>den[x] and jj>den[y],'affine pinned')
    continue
   J,jlo,jpo=M(*right,*ra,only=row,raw=True,cache=cache,packed=True)
   last=J
   D,E=path_probes(conv,row,left,right,la,mid,ra,cache,product,jlo,jpo)
   for x,y,aa,jj,dd,ee in zip(a,b,A,J,D,E):
    if x>=y:continue
    moved+=1
    z=(aa+5*jj-ee)//2
    a0,b0,c0,d0=aa-den[x],z+aa-jj+2*dd-den[2*x+y],z+dd-den[x+2*y],jj-den[y]
    if a0<=0 or b0<=0 or c0<=0 or d0<=0:
     need(positive(3*a0,b0,c0,3*d0,PATH_SPLITS),'continuation')
 return moved
@lru_cache(None)
def open_module(name):
 from pathlib import Path
 from runpy import run_path
 directory=Path(__file__).resolve().parent
 if(directory/'files'/'moments.py').is_file():
  directory=directory/'files'
 return run_path(str(directory/name))
def transfer():
 return Transfer(306,306,(159,367,5),(171,389,5),(196,484,5),789,966,-14650)
def decode(conv,n):
 energy=open_module('energy.py')
 data=open_module('moments.py')
 if n==0:
  fixes=energy['FIRST_CORRECTIONS']+data['FIRST_CORRECTIONS_TAIL']
  m,p=energy['decode_signed'](conv,Q,KNOTS[n],fixes)
 else:
  m,p=energy['predict_endpoint'](conv,Q,KNOTS[n],data['LAST_CORRECTIONS'],8,8,0)
 need(sha256(array('H',m+p).tobytes()).hexdigest()==DIGESTS[n],'packed endpoint')
 return m,p
def exact_energy():
 moments,gain,energy=(open_module(name)for name in('moments.py','gain.py','energy.py'))
 need(energy['THRESHOLD']==gain['T']==F(-293,800),'threshold')
 rows,initial_energy=moments['compute']()
 cost=energy['energy'](rows,initial_energy,moments,gain,sum(FLOORS))

 need(cost['energy_upper_1e20']==CAP_NUMERATOR,'strict energy')
 majority=energy['initial'](rows,moments,gain)
 return{'directed_energy':cost,'directed_initial_majority':majority}
def entropy_part(part):
 e=open_module('gain.py')['semantic'](part,CAP_NUMERATOR)
 need(e["checks"]==(48222,18948)[part]and e['coefficient']==SCORE,'entropy partition')
 return e
FLOORS=(F(3541879970299611593539851799523,10**35),F(2175857679905626104916691518563,10**35),F(9479849696849877,2**72),F(53833494733450607,2**73))
def adjacent_floors():
 gain=open_module('gain.py')
 early,late,ne,nl=gain['adjacent_floor']()
 c_run=gain['adjacent_floor'](bridge=True)
 m_run=gain['adjacent_floor'](bridge='matching')
 need((ne,nl)==(4041, 13598),'adjacent repair')
 need((early,late,c_run,m_run)==FLOORS,'center and bridge floors')
 return{'adjacent_floors_checked':4}
def four_node():
 en,ga=open_module('energy.py'),open_module('gain.py')
 return{'four_node_charts':ga['eight'](en['odd_orthant']),'eight_site_tail_floor_2e80':en['check_tail8'](ga)}
def prefix_evidence():
 conv=transfer()
 start=conv.advance(*collar_start(conv,COLLAR_DEPTH),PREFIX_DEPTH)
 count=path_verify(conv,start,decode(conv,0))
 del conv,start
 return{'prefix_sha256':DIGESTS[0],'prefix_depth':PREFIX_DEPTH,'collar_depth':COLLAR_DEPTH,
 'path_layers':PATH_LAYERS,'checked_moving_pairs':count,
 'semantic':[entropy_part(0)],**adjacent_floors(),'required_followup':{'phase':'terminal'}}
def graph_terminal():
 conv=transfer()
 tables=[decode(conv,i)for i in range(len(DIGESTS))]
 count=path_verify(conv,*tables)
 truth_controls()
 literal_minimum_controls()
 upper=root(conv,*tables[-1],GRID_STEP,GRID_STEP)
 need(upper==ROOT_UPPER and 2*upper<Q,'terminal majority')
 depth=len(DIGESTS)*PATH_LAYERS+PREFIX_DEPTH*len(conv.y_axis)+COLLAR_DEPTH
 return{'terminal_upper_num':upper,'terminal_upper_den':Q,'prefix_sha256':DIGESTS[0],
 'endpoint_sha256':list(DIGESTS),'prefix_depth':PREFIX_DEPTH,'collar_depth':COLLAR_DEPTH,
 'depth':depth,'continuation_pairs':count,
 'root_truth_controls':72,'literal_root_minima':162,'literal_NAE_controls':9}
def terminal_evidence():
 graph=graph_terminal()
 return dict(graph,threshold='-293/800',graph_cap=str(F(CAP_NUMERATOR,10**20)),
 coefficient=SCORE,semantic=[entropy_part(1)],**four_node(),**exact_energy())
def run(request):
 if request=={'phase':'prefix'}:
  return prefix_evidence()
 if request=={'phase':'terminal'}:
  return terminal_evidence()
 raise ValueError('expected the declared prefix or terminal phase')
if __name__=='__main__':
 import json
 print(json.dumps(run(json.loads(sys.stdin.read())),sort_keys=True))
