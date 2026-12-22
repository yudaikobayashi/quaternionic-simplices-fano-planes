# EXACT check: 28-point tight simplex in HP^3 = orbit of G=3^{1+2}_- (order 27) + one fixed point. Arithmetic in K=Q(zeta_9, sqrt2).
from fractions import Fraction as F
import cmath,itertools,os
class E:   # sum_{i<6,j<2} c[i][j] z^i r^j , z=zeta9, z^6=-z^3-1, r=sqrt2
    def __init__(s,c): s.c=c
    def __add__(a,b): b=C(b);return E([x+y for x,y in zip(a.c,b.c)])
    __radd__=__add__
    def __neg__(a): return E([-x for x in a.c])
    def __sub__(a,b): return a+(-C(b))
    def __mul__(a,b):
        b=C(b);p=[[F(0)]*2 for _ in range(11)]
        for i in range(12):
            if a.c[i]:
                for j in range(12):
                    if b.c[j]:
                        v=a.c[i]*b.c[j];k=i%2+j%2
                        p[i//2+j//2][k%2]+=v*(2 if k==2 else 1)
        for k in range(10,5,-1):
            for t in range(2): p[k-3][t]-=p[k][t];p[k-6][t]-=p[k][t]
        return E([p[i][j] for i in range(6) for j in range(2)])
    __rmul__=__mul__
    def conj(a):
        r=C(0)
        for i in range(6):
            for j in range(2):
                if a.c[2*i+j]: r=r+zp(-i)*E([F(0)]*j+[a.c[2*i+j]]+[F(0)]*(11-j))
        return r
    def __eq__(a,b): return a.c==C(b).c
    def num(a): return sum(float(a.c[2*i+j])*cmath.exp(2j*cmath.pi*i/9)*2**(j/2) for i in range(6) for j in range(2))
def C(x): return x if isinstance(x,E) else E([F(x)]+[F(0)]*11)
def zp(k):
    k%=9;c=[F(0)]*12
    if k<6: c[2*k]=F(1);return E(c)
    c[2*(k-3)]-=1;c[2*(k-6)]-=1;return E(c)
r2=E([F(0),F(1)]+[F(0)]*10);a1=zp(1)+zp(-1);a2=zp(2)+zp(-2)
i3=zp(3)*2+1          # i sqrt3
B=[x*y for x in (C(1),a1,a2) for y in (C(1),r2)];         # real part basis (1,r2,a1,a1r2,a2,a2r2)
I=[x*y*i3 for x in (C(1),a1,a2) for y in (C(1),r2)]        # i*(sqrt3, sqrt6)*...
def lin(re,im,D): 
    s=C(0)
    for x,b in zip(re,B): s=s+b*F(x)
    for x,b in zip(im,I): s=s+b*F(x)
    return s*F(1,D)
def build(data):
    A0,A1,A2,G0,G1,G2=data       # conj(a0)a_c , conj(a0)b_c/g
    A=[A0,A1,A2];G=[G0,G1,G2];return A,G
def run():
    dat=eval(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'orbit-27-data.txt')).read());V=[]
    for re,im in dat:
        s=C(0)
        for (p,q),b in zip(re,B): s=s+b*F(p,q)
        for (p,q),b in zip(im,I): s=s+b*F(p,q)
        V.append(s)
    A,G=V[:3],V[3:]
    # vectors a_c=A[c]/sqrt(A0), b_c=g G[c]/sqrt(A0), g=sqrt(21)/2, A0>0
    assert A[0]==A[0].conj() and A[0].num().real>0
    A0=A[0];g2=F(21,4)
    ip=lambda u,v:sum((x.conj()*y for x,y in zip(u,v)),C(0))
    aa,bb,abp=ip(A,A),ip(G,G),ip(A,G)
    assert aa==A0*F(7,2) and bb*g2==A0*F(7,2) and abp==A0   # |a|^2=|b|^2=7/2, a*b=g
    bad=0;n=0
    for k in range(9):
        for l in range(3):
            if (k,l)==(0,0): continue
            # M = D^k S^l on C^3, D=diag(z,z^4,z^7), (S v)_{c+1}=v_c ; fourth coordinate: omega^k
            M=lambda v:[zp(k*(1+3*c))*v[(c-l)%3] for c in range(3)]
            al=ip(A,M(A));be=(ip(G,M(G))*g2).conj();t=zp(3*k)*2
            u=al+be+t*A0
            ga=ip(A,M(G))-ip(G,M(A)).conj()   # times g
            tot=u*u.conj()+ga*ga.conj()*g2
            n+=1;bad+=not(tot==A0*A0*18)
    print('group elements checked',n,'failures',bad)
    print('A',[x.num() for x in A],'G',[x.num() for x in G])
if __name__=='__main__': run()
