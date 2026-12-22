# EXACT: 28 points in HP^3 = orbits (7+21) of 7:3 of x=(sqrt3,1,1,1)/sqrt6, y=(sqrt3, 1+2s j, 1-s j, -1+s j)/sqrt18, s=sqrt2;
# generators diag(1,z,z^2,z^4), z=exp(2 pi i/7), and the cyclic shift of the last three coordinates.
# integers in Z[z,s]; sqrt3 only occurs as 3=sqrt3^2.
import itertools
class R:
    def __init__(s,c): s.c=tuple(c)     # 7x2 coefficients of z^i s^j, reduced by sum z^i=0
    @staticmethod
    def red(l): return R([l[2*i+j]-l[12+j] for i in range(7) for j in range(2)])
    def __add__(a,b): return R.red([x+y for x,y in zip(a.c,b.c)])
    def __neg__(a): return R([-x for x in a.c])
    def __sub__(a,b): return a+(-b)
    def __mul__(a,b):
        l=[0]*14
        for i in range(14):
            for j in range(14):
                if a.c[i] and b.c[j]:
                    k=i%2+j%2;l[2*((i//2+j//2)%7)+k%2]+=a.c[i]*b.c[j]*(2 if k==2 else 1)
        return R.red(l)
    def conj(a): return R.red([a.c[2*((-i)%7)+j] for i in range(7) for j in range(2)])
    def __eq__(a,b): return a.c==b.c
def n(m,s=0,k=0): l=[0]*14;l[2*(k%7)]=m;l[2*(k%7)+1]=s;return R.red(l)
# point = (coordinate0 flag, [(a_c,b_c)]) meaning sqrt3 at coordinate 0 and a_c+b_c j; norm2 6 or 18
E=(1,2,4)
def act(k,l,v): return [(n(1,0,E[c]*k)*v[(c-l)%3][0], n(1,0,E[c]*k)*v[(c-l)%3][1]) for c in range(3)]
x=[(n(1),n(0))]*3;y=[(n(1),n(0,2)),(n(1),n(0,-1)),(n(-1),n(0,1))]
P=[(6,act(k,0,x)) for k in range(7)]+[(18,act(k,l,y)) for l in range(3) for k in range(7)]
def abs2(u,v):
    p=n(3);q=n(0)
    for (a,b),(c,d) in zip(u,v):       # conj(a+bj)(c+dj) = (abar c + b dbar) + (abar d - b cbar) j
        p=p+a.conj()*c+b*d.conj();q=q+a.conj()*d-b*c.conj()
    return p*p.conj()+q*q.conj()
bad=0;cnt=0
for (s,u) in P: assert abs2(u,u)==n(s*s)
for (s,u),(t,v) in itertools.combinations(P,2):
    r=abs2(u,v); cnt+=1; bad+=not (r*n(9)==n(2*s*t))
print('pairs',cnt,'failures',bad)
