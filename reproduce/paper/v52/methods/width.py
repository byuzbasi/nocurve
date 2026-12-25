from fractions import Fraction
from math import fsum,isfinite
nan=float("nan")
def measure(a,isolated):
    # Indices within a window start at zero. A tied run uses its lower middle index.
    h=max(a); i=a.index(h); j=i
    while j+1<len(a) and a[j+1]==h:j+=1
    p=(i+j)//2
    count=a.count(h)
    status="constant" if count==len(a) else "boundary" if h in (a[0],a[-1]) else "ok"
    base=0.0 if isolated else max(min(a[:p+1]),min(a[p:]))
    initial=[p,h,status,count>1,count>j-i+1]
    if status!='ok' or h<=base:
        return initial+[nan,"unresolved_maximum" if status!='ok' else 'nonpositive_height',nan,nan,nan,nan,'']
    level=base+(h-base)*.5
    # Evaluate level - ordinate by cancellation-safe addition. The width is
    # the sum of distances from the apex rather than two large grid coordinates.
    def double_delta(x):return fsum([h,-x,base,-x])
    def arm(step,legacy=False):
        j=p+step
        while 0<=j<len(a):
            below=(a[j]<level) if legacy else (double_delta(a[j])>0)
            if below:
                inner=a[j-step]
                part=(inner-level)/(inner-a[j]) if legacy else -double_delta(inner)/(2*(inner-a[j]))
                assert 0<=part<=1
                return j,abs(j-p)-1+part
            j+=step
        return -1,nan
    l,x=arm(-1);r,y=arm(1)
    ol,ox=arm(-1,True);orr,oy=arm(1,True)
    status="ok" if min(l,r)>=0 else 'missing_both' if max(l,r)<0 else 'missing_left' if l<0 else 'missing_right'
    width=x+y
    flags=[]
    if level==h or level==base:flags.append('level_endpoint')
    if (ol,orr)!=(l,r):flags.append('bracket')
    if ox+oy==0:flags.append('old_zero')
    if abs(width-(ox+oy))>1e-11:flags.append('width_delta')
    if status=='ok':
        assert isfinite(width) and width>0 and x<=p and y<=len(a)-1-p
        if flags:
            # Cross-check flagged interpolations with exact rational arithmetic.
            half=(Fraction(h)+Fraction(base))/2
            def exact(j,step):
                v=Fraction(a[j-step])
                assert Fraction(a[j])<half<=v
                return abs(j-p)-1+(v-half)/(v-Fraction(a[j]))
            assert abs(float(exact(l,-1)+exact(r,1))-width)<1e-11
    return initial+[width,status,base,h-base,x,y,'+'.join(flags)]
