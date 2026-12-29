"""Rational bounds for the horizontal estimate and the spacing endpoints."""
from fractions import Fraction as Q
from math import comb, factorial

half = Q(1, 2)
D = Q(37, 100)
split = Q(363, 1000)
mid = Q(366, 1000)
cut = Q(2, 5)


def bernstein(coeff, l, r):
    # Coefficients in the ordinary power basis, constant term first.
    n = len(coeff)-1
    change = [(r-l)**j * sum(coeff[i]*comb(i,j)*l**(i-j)
                             for i in range(j,n+1)) for j in range(n+1)]
    return [sum(change[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1))
            for k in range(n+1)]


def power(d, active):
    k = half-d
    a = [Q(0), Q(0), Q(1,12)-4*d**3/3, Q(0), -Q(1,6)]
    if active:
        a = [x+Q(comb(4,j),3)*(-k)**(4-j) for j,x in enumerate(a)]
    return a


def floor_f(d,e,l,r):
    ks = sorted(set([l,r]+[half-z for z in (d,e) if l<half-z<r]))
    bounds = []
    for a,b in zip(ks,ks[1:]):
        p,q = [power(z, a>=half-z) for z in (d,e)]
        bounds.append(min(bernstein([(x+y)/2 for x,y in zip(p,q)],a,b)))
    return min(bounds)


def near_origin(d,e,right):
    for i in range(100):
        a,b = right*i/100,right*(i+1)/100
        if not i:
            assert b<half-max(d,e)
            assert Q(1,12)-4*D**3/3-b*b/6>0
        else:
            assert floor_f(d,e,a,b)>0


def piece(q,m):
    return q**4/24+m*q**3/12


def aligned(d,e,w):
    # s>=2/5, 0<=t<=1/2. Keep the two nearest images in the t coordinate.
    todo=[(cut,half,Q(0),half)]
    certified=0
    while todo:
        a,b,c,f=todo.pop()
        lower = floor_f(d,e,a,b)+floor_f(d,e,c,f)
        for l,h in [(1-b-f,1-a-c),(1-b+c,1-a+f)]:
            q=max(Q(0),2*w-max(w,h))
            m=max(Q(0),min(1-2*b,1-2*f,l-w))
            lower+=piece(q,m)
        if lower>0:
            certified+=1
            continue
        assert max(b-a,f-c)>Q(1,10000000)
        if b-a>f-c:
            v=(a+b)/2
            todo.extend(((a,v,c,f),(v,b,c,f)))
        else:
            v=(c+f)/2
            todo.extend(((a,b,c,v),(a,b,v,f)))
    return certified


def trig(x,cosine):
    # Lower sine to degree 7 or upper cosine to degree 8.
    return sum((-1)**i*x**(2*i+1-int(cosine))/factorial(2*i+1-int(cosine))
               for i in range(4+int(cosine)))


def Fourier():
    lo,hi=Q(314159,100000),Q(314160,100000)
    def atan(y,N):
        return sum((-1)**i*y**(2*i+1)/(2*i+1) for i in range(N))
    bounds = [4*(atan(half,n)+atan(Q(1,3),n)) for n in (10,11)]
    assert lo<bounds[0]<bounds[1]<hi
    n=370
    minimum=1
    for i in range(n):
        l,r=D*i/n,D*(i+1)/n
        x=2*lo*l
        # sin at 2*pi*r via a Lipschitz bound, and sin(x)-x cos(x) is increasing.
        y=2*lo*r
        z=(lo-2*hi*r+trig(y,False)-2*(hi-lo)*r)/(2*hi**3)
        w=max(0,(trig(x,False)-x*trig(x,True))/(4*hi**3))
        assert z>0
        m,M=2*l**3/3,2*r**3/3
        W=Q(1,90)+(-Q(2,3)+r-2*r*r/5)*m+r**4/3-m*m
        V=Q(1,24)-8*(half-r)*r**3/3-2*r**4/3
        err=V/2-2*W+4*z*z+4*w*w-2*max((m-Q(1,50))**2,(M-Q(1,50))**2)
        minimum=min(minimum,err)
    assert minimum>0
    print("nonaligned intervals and margin in millionths (floor)", n, minimum*10**6//1)


def spacing():
    B=Q(1,6)-2*D**3/3
    k=half-D
    V=Q(1,24)-8*k*D**3/3-2*D**4/3
    for p in (Q(49,625),k):
        z=B-V/(4*p)-p/4
        assert z>0 and z*z>Q(16,9)*Q(19,128)**3
        print("product", p, "intercept", z)


def tangent_thresholds():
    for T,p in [(Q(21,50),Q(49,625)),(half,Q(1,16)),(Q(3,5),Q(51,1000)),
                (Q(7,10),Q(43,1000)),(Q(3,4),Q(39,1000))]:
        d=half-min(T*T,half)
        V=Q(1,24)-8*(half-d)*d**3/3-2*d**4/3
        A=T*T/4+Q(1,6)-2*d**3/3+V/(4*T*T)
        I=T**3/6+V/(2*T)
        for t in (p,Q(13,100)):
            K=Q(66449,500000)-Q(1741883,150000000)/(4*t)-t/4
            assert I>0 and (A-K)**3<(3*I/2)**2
        print("sharp from mean", T, "with products at least", p)


def cluster_endpoints():
    a,T=Q(1,8),Q(4,5)
    A=T*T/4+Q(1,6)+1/(96*T*T)
    I=T**3/6+1/(48*T)
    def B(m):
        return Q(7,44*m)
    D2=Q(13,360)
    def P(m,h):
        return h**3/12+(B(m)-A)*h-D2/(4*h)+m*I-(m-1)*a*(A-B(m))
    def grad(h):
        return h*h/4+B(2)-A+D2/(4*h*h)
    assert (A,I)==(Q(13169,38400),Q(891,8000))
    assert T*T*a*(a+2*T)-Q(1,8)==Q(13,1000)
    assert P(2,a)>Q(8,100) and P(2,T)>Q(1,100) and grad(T)<0
    assert T/2-D2/(2*T**3)>Q(1,3)
    assert P(2,Q(1))>Q(7,10000) and abs(grad(Q(1)))<Q(1,200)
    assert P(3,Q(3,2))-P(2,Q(3,2))==Q(16409,512000)
    assert 2*(I-a*A)-B(2)*(Q(3,2)+a)==Q(65497,8448000)
    assert Q(9,16)>A and (2*T-a)**2/4>A
    margins=[(A*h-I)**3-4*Q(19,128)**3*h**5 for h in (Q(19,25),T)]
    assert min(margins)>0
    print("cluster endpoint margins", *margins)


if __name__=="__main__":
    near_origin(D,split,half)
    near_origin(D,D,cut)
    print("aligned boxes",aligned(D,mid,split),aligned(D,D,mid))
    Fourier()
    spacing()
    tangent_thresholds()
    cluster_endpoints()
