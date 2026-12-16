"""Exact finite calculations for geometry.md section 7 and walks.md sections 6-7."""
import json
from array import array
import sys
from fractions import Fraction as Q
from itertools import product

if __name__ == "__main__":
    request = json.load(sys.stdin)
    if request != {}:
        raise ValueError("expected empty input object")
if not __debug__:
    raise RuntimeError("Run without -O")
assert __debug__
K=15                    # orientation and matched-pair cutoff
NMAX=20                 # total of segment lengths after pair reductions
CUT=39                  # pruning parameter, affects only retained lower mass
BITS=58
U=1<<BITS
r=Q("0.3518")
lam=3*r/((1-r)*(2-r))
assert 0<r<1 and lam>0 and lam*(1+2*(r/2)**2)==3*(1+lam)*r/2
hold=(1+r/2)/(3*(1+lam)-3*lam*r/2)
assert hold==(1-r)/3
g=9*lam/((1+2*lam)*(1-hold))
assert g==81*r/((r+1)*(r+2)**2)
S=range(3)
V=(0,50,79)
FLIP=set("""
01210 02101 021012 0210120 0210121 1201202 1210121 1212102 2101212 01012012
01012121 01201201 01201202 01210120 01212101 01212102 02101212 02102101
02102102 02121021 12101212 12102102 010120120 010120121 010121210 010121212
010210101 010210212 012012012 012012120 012012121 012021020 012121012
020210201 021010120 021021012 101201212 101202102 120210102 201201212
201202102 202101012 212101212 0101012020 0101201212 0101202101 0101202102
0102101012 0120121212 0120210101 0120210102 0120210212 0121201202 0121212102
0201212012 0201212121 0202101021 0202102012 0202102121 0210101201 0210101202
0210201201 0210201202 0210212102 1010210202 1012101201 1012101202 1021010121
1021210102 1210101202 2012101202
""".split())
assert len(FLIP)==71 and max(map(len,FLIP))==10
LOW=bytearray([0]+[(i&-i).bit_length()-1 for i in range(1,1<<16)])

B=Q(62,1000)
mult=Q(1467775,1000000)
def check_pole():
    from fractions import Fraction as F
    b,m=F(62,1000),mult
    r,a,g=1-b,F(1,3)-b,F(2,3)
    h=m*b*r
    z=g*h
    A,B,C,D=[F(i,10**7) for i in (1373168,8626857,1403273,5609715)]
    G=a+(r-a)*C-g*D/2
    H=g-g*C+(r-a-g/2)*D
    T=-a+(r+a)*C+g*D/2
    R=-g+g*C+(r+a+g/2)*D
    Q=[z-G+(r-z)*A,-H+(r-z)*B,h-T,
       2*G-r*(A+C),2*H-r*(B+D),2*T-r*C,2*R-r*D]
    assert z<r*b and h+r*r*(1/(6*r)+g/(1-2*b))<r
    assert G>=abs(T) and H>=abs(R) and G+H==r
    assert Q[0]>max(-Q[2],g*Q[2]) and Q[1]>0
    assert Q[3]>abs(Q[5]) and Q[4]>abs(Q[6])
    assert abs(A-B/2)<1 and C+D<1
    M=[[-r+z,0,0,r,0,0,0],[0,-r+z,0,0,r,0,0],[0,0,-r+h,0,0,r,0],
       [r,0,0,-g,g/2,0,0],[0,r,0,g,-g/2,0,0],
       [0,0,r,0,0,-r-a,-g/2],[0,0,0,0,0,-g,-r-a-g/2]]
    Z=[list(map(F,u))+[q] for u,q in zip(M,Q)]
    for i in range(7):
        Z[i]=[v/Z[i][i] for v in Z[i]]
        for j in range(7):
            if j!=i:Z[j]=[x-Z[j][i]*y for x,y in zip(Z[j],Z[i])]
    t=[u[-1] for u in Z]
    assert [sum(a*d for a,d in zip(u,t)) for u in M]==Q
    score=sum(Q[i]*t[i]/(2 if i in (1,4,6) else 1) for i in range(7))
    assert score>F(1,10**8)
    assert min(A,B,C,D)>0
    # Coefficients in the aggregate identity in geometry.md section 7, by coordinate.
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v,strict=True))
    for v in range(14):
        xi,xg,xh,xt,wi,wg,wh,wt,wr,yi,yg,yh,yt,yr=[F(j==v) for j in range(14)]
        for l in (0,F(1,71)):
            X,Y,W=[xg,xh,xt,0],[yg,yh,yt,yr],[wg,wh,wt,wr]
            px=[a*yg+g*yh,g*yg/2+(a+g/2)*yh,-a*yt-g*yr,-g*yt/2-(a+g/2)*yr]
            dx=xi+yi-2*wi
            dl=r*dx-dot([G,H,T,R],[u+v-2*w for u,v,w in zip(X,Y,W)])
            cx,cy=[A,B,0,0],[C,D,C,D]
            ua=(r+l-z)*dot(cx,X)-r*dot(cx,W)
            vc=(r+l)*dot(cy,Y)-r*dot(cy,W)-dot(cy,px)
            ex=(r+l)*xi-z*xg-h*xt-r*wi
            ey=(r+l)*yi-dot(Y,[a,g,-a,-g])-r*wi
            assert dl+ua+vc-ex-ey-dot(Q,X[:3]+W)==l*(dot(cx,X)+dot(cy,Y)-xi-yi)
    return b,score



scales=list(map(Q,(".98162",".96320",".95408",".94917",".94544")))
c=mult*B/(1-B)
def scale(n):
    return scales[min(n,len(scales))-1]
def base(n):
    return (1-r)*r**(n-1)
L=len(scales)
def law(nu):
    return [1/(2*a-a*a/(1-B)+Q(2,3)*a*c*nu) for a in scales]
def norm(w,p,tail):
    return sum(w[i-1]*p(i) for i in range(1,L))+w[-1]*tail**(L-1)
nu=Q(".97374046115806")
w=law(nu)
kappa=1/norm(w,base,r)
assert min(w)>0 and min(scales)>0 and max(scales)<1 and 0<nu<kappa*norm([x*y for x,y in zip(scales,w)],base,r)
def lower(n):
    return Q(int(U*kappa*w[min(n,L)-1]*base(n)),U)
def upper_p(n):
    return Q(int(U*kappa*w[min(n,L)-1]*base(n))+1,U)
mu=sum(i*upper_p(i) for i in range(1,L))+kappa*w[-1]*r**(L-1)*(L-1+1/(1-r))
mu=Q(int(U*mu)+1,U)

def mantissa(i):
    # 28-bit lower bound on log2(1+i/2048), in integer units
    if i==2048:return 1<<28
    a=(2048+i)<<43
    k=0
    for _ in range(28):
        a=a*a>>54
        d=a>>55
        a>>=d
        k=k*2+d
    return k
logs=[mantissa(i) for i in range(2049)]
_price_dl=[logs[u+1]-logs[u] for u in range(2048)]
_price_base=[((BITS-k)<<28)-logs[u] for k in range(BITS+1) for u in range(2048)]
def price(x):
    # Upper code price by linear interpolation under the concave log
    k=x.bit_length()-1
    a=(x<<35)>>k
    j=a>>24
    u=j-2048
    return ((BITS-k)<<28)-logs[u]-(((logs[u+1]-logs[u])*(a&16777215))>>24)

def std(path):
    a=[(-1)**i*(V[int(j)]-V[int(k)]) for i,(k,j) in enumerate(zip(path,path[1:]))]
    t=(len(a)-1)//2
    x=sum(a) or a[t]+a[-1-t]
    assert x
    return int(x<0)^int(min(path,path[::-1]) in FLIP)


def path_of(i,p,n):
    w=[i]
    for j in reversed(range(n)):
        w.append((w[-1]+1+(p>>j&1))%3)
    return ''.join(map(str,w))



def tables():
    T=[None]+[[bytearray(1<<n) for i in S] for n in range(1,K+1)]
    rev=[[0]]
    for n in range(1,K+1):
        rev.append(array("I", [v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
    def fill(i,j,q,n,d):
        if n:
            T[n][i][q]=int(d<0) if n>9 and d else std(path_of(i,q,n))
        if n<K:
            for x in range(2):
                u=(j+1+x)%3
                fill(i,u,q*2+x,n+1,d+(1-2*(n&1))*(V[u]-V[j]))
    for i in S:
        fill(i,i,0,0,0)
    for n in range(1,K+1):
        for i in S:
            for q,s in enumerate(T[n][i]):
                assert s==(n&1)^T[n][(i+n+q.bit_count())%3][((1<<n)-1)^rev[n][q]]
    return T,rev

def single_weights(T):
    # Correlations indexed by the two lengths and the overlap class.
    corr={}
    for i in S:
        tally=[None]
        for n in range(1,K+1):
            t=[None]*(n+1)
            t[n]=[1-2*x for x in T[n][i]]
            for k in range(n-1,-1,-1):
                v=t[k+1]
                from operator import add as _add
                t[k]=list(map(_add,v[0::2],v[1::2]))
            tally.append(t)
        for n,m in product(range(1,K+1),repeat=2):
            h=min(n,m)
            from operator import mul as _mul
            p=[2*sum(map(_mul,tally[n][j],tally[m][j])) for j in range(h+1)]
            l=[Q(-p[0],2<<n+m),Q(p[h],2<<n+m-h)]
            l.extend(Q(p[j]-p[j+1],1<<n+m-j) for j in range(h))
            for j,q in enumerate(l):
                corr[n,m,j]=corr.get((n,m,j),Q(0))+q/3
    lo,hi=min(corr.values()),max(corr.values())
    assert lo==-Q(2,3) and hi==1
    # Two long words have zero averaged correlation after the copies are merged.
    # Retain every length pair through 35 for the arithmetic.
    n0=35
    p=[Q(0)]+[lower(i) for i in range(1,n0+1)]
    a=[Q(0)]*(2*n0+1)
    for n,m in product(range(1,n0+1),repeat=2):
        h=min(n,m)
        vals=[(n+m,Q(1,2)),(abs(n-m),Q(1,2<<h))]
        vals.extend((n+m-2*j-1,Q(1,4<<j)) for j in range(h))
        assert sum(u for k,u in vals)==1
        assert sum(u*corr.get((n,m,j),0) for j,(k,u) in enumerate(vals))==0
        for j,(k,u) in enumerate(vals):
            if k:
                a[k]+=scale(n)*scale(m)*c*p[n]*p[m]*u*(Q(2,3)+corr.get((n,m,j),0))
    assert all(x>=0 for x in a)
    # All omitted pairs, including dyadic rounding, cost at most 5c/3 in mass
    # and (5c/3)(n+m) in first moment per pair.
    low=1-B+sum(a)
    high=low+5*c/3*(1-sum(p)**2)
    mean=sum(i*x for i,x in enumerate(a))
    mean+=5*c/3*(2*mu-2*sum(p)*sum(i*x for i,x in enumerate(p)))
    assert 0<low<high and high-low<Q(1,10**13)
    return a,1/high,1/low,mean,lo,hi

def excess(N,a,t,T,mean):
    # Lower mass coefficients of the bivariate run recursion collapsed by
    # total internal length. Use upper means and lower survival probabilities.
    p=[Q(0)]+[lower(i) for i in range(1,N+1)]
    m=[Q(0)]
    f=[Q(0)]
    h=[Q(0)]
    for n in range(1,N+1):
        m.append(t*((Q(1,3)-B)*sum(p[j]*p[n-j] for j in range(1,n))+a[n]))
        f.append((2*t*p[n]+2*m[n]+sum(m[j]*f[n-j] for j in range(1,n)))/3)
        h.append((2*p[n]+sum(p[j]*f[n-j] for j in range(1,n)))/3)
    lam=1-2*t/3
    m1=T*((Q(1,3)-B)*2*mu+mean)
    f1=(2*T*mu/3+m1)/(1-lam/3)
    h1=mu+f1/3
    def tail(mu,law):
        return mu-sum(j*law[j] for j in range(1,N+1))
    # Use upper bounds on the short coefficients to obtain a lower
    # bound on the truncated mean E[min(J,N)] by the survival formula.
    pu=[Q(0)]+[upper_p(i) for i in range(1,N+1)]
    omitted=(1/t-1/T)+Q(1,U)
    mm,fu,hu=[Q(0)],[Q(0)],[Q(0)]
    for n in range(1,N+1):
        mm.append(T*((Q(1,3)-B)*sum(pu[j]*pu[n-j] for j in range(1,n))+a[n]+omitted))
        fu.append((2*T*pu[n]+2*mm[n]+sum(mm[j]*fu[n-j] for j in range(1,n)))/3)
        hu.append((2*pu[n]+sum(pu[j]*fu[n-j] for j in range(1,n)))/3)
    def plus(total,y):
        return total-N+sum((N-j)*y[j] for j in range(1,N))
    d,e=plus(f1,fu),plus(h1,hu)
    assert 0<d<tail(f1,f) and 0<e<tail(h1,h)
    return (d+T*e)/(1+t)

def verify(N):
    T,rev=tables()
    a,t,tmax,mean,lo,hi=single_weights(T)
    # Shorten denominators outwards for the scalar recurrence.
    t=Q((t*U)//1,U)
    tmax=Q(-((-tmax*U)//1),U)
    a=[Q((x*U)//1,U) for x in a]
    mean=Q(-((-mean*U)//1),U)
    gain=g*kappa*t
    charge=21
    tail=excess(charge,a,t,tmax,mean)
    missing=[]
    total=words(N,T,rev,a,t)
    H=Q(0)
    assert 3**200<2**317
    num,den=3*tmax.denominator,tmax.numerator+tmax.denominator
    for _ri,row in enumerate(total):
        xs=[(num*b)//den for b in filter(None,row)]
        kept=sum(xs)
        priced=0
        _pb=_price_base; _pd=_price_dl
        for x in xs:
            if x:
                kk=x.bit_length()-1
                aa=(x<<35)>>kk
                uu=(aa>>24)-2048
                priced+=x*(_pb[(kk<<11)|uu]-((_pd[uu]*(aa&16777215))>>24))
        d=U-kept
        assert 0<d<U
        missing.append(-(-d*10**12//U))
        H+=Q(priced+d*price(d),U<<28)
        H+=Q(d*(charge+3),U)+Q(317,200)*tail
        total[_ri]=None
    rate=(1+tmax)/3*(1+H/3)
    return gain,rate,dict(
        max_abs_corr_min=str(lo), max_abs_corr_max=str(hi),
        gain_floor_trillionths=gain*10**12//1,
        t_floor_trillionths=t*10**12//1,
        tail_ceiling_trillionths=-(-tail*10**12//1),
        missing_mass_ceilings_trillionths=missing,
        rate_ceiling_trillionths=-(-rate*10**12//1))

def words(N,T,rev,a,t):
    # Graded submeasure recursion.  Bins for a grade are built once and
    # sorted by decreasing mass, so each pruning floor is a prefix; signed
    # keys store twice the word bits.  Discarding nonnegative terms is
    # safe, and the total coefficient blocks+rr+ty is split as
    # floor((blocks+rr)*y/U)+floor(ty*y/U), rounding down, so every
    # retained mass is a lower bound as in walks.md section 7.
    low=LOW
    assert N>K
    shift=BITS
    P=[0]+[int(U*lower(n)/(3<<n)) for n in range(1,N+1)]
    rr=[0]+[int(U*t*a[n]/(3<<n)) for n in range(1,N+1)]
    ty=[int(x*t) for x in P]
    total=[array('Q',[0])*(4<<N) for _ in S]
    masks=[(1<<n)-1 for n in range(N+1)]
    for n in range(K+1,N):
        rev.append(array("I", [v for x in rev[-1] for v in (x,x+(1<<(n-1)))]))
    blocks=[[0]*(2<<K) for i in S]
    # T stores the signs. A path of length k and bit pattern q uses
    # sentinel key (1<<k)|q. Matched signs become canonical after joining.
    sign_q=[None]+[[[[q for q,s in enumerate(T[l][j]) if s==sgn]
                      for sgn in (0,1)] for j in S] for l in range(1,K+1)]
    for n in range(1,K+1):
        for i in S:
            block=blocks[i]
            for k in range(1,n):
                l=n-k
                mass=int(t*(1-3*B)*P[k]*P[l]/U)
                rv=rev[l]
                mask=masks[min(k,l)]
                for p,sgn in enumerate(T[k][i],1<<k):
                    j=(i+k+p.bit_count()-1)%3
                    a0=sgn^(1-k%2)
                    base=p<<l
                    for q in sign_q[l][j][1-a0]:
                        block[base|q]+=mass
                    for q in sign_q[l][j][a0]:
                        same=mask^((p^rv[q])&mask)
                        if same:
                            d=low[same]
                            e=l-d-1
                            key=(((p>>d)^1)<<e)|(q&masks[e])
                        elif k>l:
                            key=p>>l
                        else:
                            assert l>k
                            key=(1<<(l-k))|(q&masks[l-k])
                        block[key]+=mass
    del sign_q
    blocks=[array('Q',row) for row in blocks]
    # Bins per grade: [color][first sign] list of
    # (word length, [(mass, 2q, reversed q)] sorted by decreasing mass,
    #  negated masses for bisect).
    bins_by_grade=[None]*N
    M2cache={}
    for n in range(1,N+1):
        fs=[array('Q',[0])*(4<<n) for _ in S] if n<N else [None]*3
        if n<=K:
            v=ty[n]
            for i in S:
                tab,f=total[i],fs[i]
                for p,sign in enumerate(T[n][i],1<<n):
                    b=blocks[i][p]+rr[n]
                    key=p*2+sign
                    tab[key]+=2*(b+2*v)//3
                    f[key]=2*(b+v)//3
        for k in range(1,min(n,K+1)):
            raw=bins_by_grade[n-k]
            tyk=ty[k]
            floor=3<<(shift-CUT+2*k+(k-4)//3-2+(1 if n<=16 else 0)) if n>12 else 0
            bins=[]
            for j in S:
                bj=([],[])
                for sign in (0,1):
                    out=bj[sign]
                    for m,entries in raw[j][sign]:
                        cnt=len(entries[2])
                        if floor:
                            lo,hi=0,cnt
                            yv0=entries[2]
                            while lo<hi:
                                mid=(lo+hi)//2
                                if yv0[mid]>=floor: lo=mid+1
                                else: hi=mid
                            cnt=lo
                        if cnt:
                            yv=entries[2][:cnt]
                            out.append((m,yv,entries[0][:cnt],entries[1][:cnt],
                                        array('Q',[tyk*y>>shift for y in yv])))
                bins.append(bj)
            if not any(a or b for a,b in bins):
                continue
            last=n==N
            for i in S:
                tab,f=total[i],fs[i]
                for p,sgn in enumerate(T[k][i],1<<k):
                    j=(i+k+p.bit_count()-1)%3
                    b=blocks[i][p]+rr[k]
                    a0=sgn^(1-k%2)
                    for m,ys,q2s,rvs,sys_ in bins[j][1-a0]:
                        base=((p*2)<<m)+sgn
                        if last:
                            for y,q2,rv,sy in zip(ys,q2s,rvs,sys_):
                                tab[base+q2]+=(b*y>>shift)+sy
                        else:
                            for y,q2,rv,sy in zip(ys,q2s,rvs,sys_):
                                key=base+q2
                                u=b*y>>shift
                                tab[key]+=u+sy
                                f[key]+=u
                    for m,ys,q2s,rvs,sys_ in bins[j][a0]:
                        mask=masks[k if k<m else m]
                        h=k if k<m else m
                        A=[((((p>>d)^1)<<(m-d-1))*2+sgn) for d in range(h)]
                        M2=M2cache.get((m,h))
                        if M2 is None:
                            M2=M2cache[(m,h)]=[masks[m-d-1]<<1 for d in range(h)]
                        if k>m:
                            tail=(p>>m)*2+sgn
                            tmask=0
                        elif k==m:
                            tail=2
                            tmask=0
                        else:
                            tail=(1<<(m-k+1))+(a0^(k&1))
                            tmask=masks[m-k]<<1
                        if last:
                            for y,q2,rv,sy in zip(ys,q2s,rvs,sys_):
                                same=mask^((p^rv)&mask)
                                if same:
                                    d=low[same]
                                    key=A[d]|(q2&M2[d])
                                else:
                                    key=tail|(q2&tmask)
                                tab[key]+=(b*y>>shift)+sy
                        else:
                            for y,q2,rv,sy in zip(ys,q2s,rvs,sys_):
                                same=mask^((p^rv)&mask)
                                if same:
                                    d=low[same]
                                    key=A[d]|(q2&M2[d])
                                else:
                                    key=tail|(q2&tmask)
                                u=b*y>>shift
                                tab[key]+=u+sy
                                f[key]+=u
        if n>=16:
            bins_by_grade[n-15]=None
        if n<N:
            threshold=1<<(shift+2-CUT+(1 if n<=15 else 0))
            rows=[]
            for f in fs:
                groups=[{},{}]
                for key,y in enumerate(f):
                    if y>=threshold:
                        m=key.bit_length()-2
                        q=(key>>1)^(1<<m)
                        entry=groups[key&1].get(m)
                        if entry is None:
                            entry=groups[key&1][m]=[]
                        entry.append((y,q*2,rev[m][q]))
                for sign in (0,1):
                    built=[]
                    for m,entries in groups[sign].items():
                        entries.sort(reverse=True)
                        built.append((m,(array('I',[e[1] for e in entries]),
                                         array('I',[e[2] for e in entries]),
                                         array('Q',[e[0] for e in entries]))))
                    groups[sign]=built
                rows.append(groups)
            bins_by_grade[n]=rows
            del fs
    return total

if __name__=="__main__":
    beta,score=check_pole()
    assert beta==B
    gain,rate,result=verify(NMAX)
    energy=Q("3.8730013546")
    entropy=Q("3.48536204")
    circuit=Q(".3513812")
    gamma=Q(".8999126")
    eps=Q(1,10**8)
    assert gain>energy and rate<entropy<gamma*energy
    assert gamma*(3*circuit*((1+eps)/(1-eps))**2)**2<1
    assert circuit==Q(3513812,10000000) and gamma==Q(8999126,10000000)
    result.update(
        all_passed=True, certified_c="3513812/10000000", certified_gamma="8999126/10000000",
        pole_score_floor_trillionths=score*10**12//1, flip_count=len(FLIP),
        scope="Finite pole, trace and length parameters, orientation correlations, "
              "run subprobabilities, entropy and strict arithmetic comparisons. "
              "Universal geometric and circuit arguments are in the proof files.")
    print(json.dumps(result, sort_keys=True))
