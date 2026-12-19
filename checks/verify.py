#!/usr/bin/env python3
"""AMI-012 exact finite checks. Python 3.10+ standard library only.

These checks do not prove the analytic, height, or algebraic-independence
claims. They read no files, use no network, and accept no private input.
"""
from fractions import Fraction as F
from math import comb, factorial, gcd, lcm
from random import Random
import json

def signed_jumps():
    cases = coefficients = 0
    for q in range(2, 17):
        for Q in range(2*q+1, 3*q+7):
            if gcd(q,Q)!=1:
                continue
            for sig in (-1,1):
                a=(-sig*pow(Q,-1,q))%q
                assert 0<a<q
                for y in (F(1,3), F(2,5), F(7,9)):
                    theta=F(a,q)+F(sig,q)/(Q+q*y)
                    assert 0<theta<1
                    observed=[]
                    for n in range(1, 6*Q+5*q+1):
                        # Rational stand-ins are used only below/away from
                        # integral equality in the irrational gap argument.
                        if n%theta.denominator==0:
                            continue
                        base=n*a//q-int(sig<0 and n%q==0)
                        expect=0
                        for b in range(1,n//Q+1):
                            d0=n-b*Q
                            if not d0%q and (d0//q)*y.denominator>b*y.numerator:
                                expect+=sig
                        actual=n*theta.numerator//theta.denominator-base
                        assert actual==expect,(a,q,Q,y,sig,n,actual,expect)
                        if actual:
                            observed.append(n)
                        coefficients+=1
                    assert observed[0]==Q+q and observed[1]>=Q+2*q
                    cases+=1
    return dict(cases=cases,coefficients=coefficients)

def bezout(a,b):
    r,s=a,b; x0,x1=1,0; y0,y1=0,1
    while s:
        k,r,s=r//s,s,r%s
        x0,x1=x1,x0-k*x1; y0,y1=y1,y0-k*y1
    assert r==1 and a*x0+b*y0==1
    return x0,y0

def finite_isolation():
    count=0
    for q in range(2,13):
        for Q in range(q+1,q+13):
            if gcd(q,Q)!=1:
                continue
            a,b=bezout(q,Q)
            for e in range(1,9):
                for family in ((1,2,3),(2,4,6),(3,5),(2,3,4,6),(1,5,7)):
                    M=e*lcm(*family)
                    for k in family:
                        for phase in range(e):
                            U0=k*phase; V0=k
                            J=(b*U0+q*V0-1)%M+1
                            P=J+(a*U0-Q*V0-J-1)%M+1
                            U=q*P+Q*J; V=-b*P+a*J
                            assert 1<=J<=M and J<P<=J+M
                            assert (U-U0)%M==(V-V0)%M==0
                            assert P%k==J%k==0 and U//k%e==phase
                            assert all(k%other==0 for other in family
                                       if P%other==J%other==0)
                            count+=1
    return count

def poly_numerator(M,R,L,J,q,v,coeff):
    def layer(p):
        return sum(a*(J*v+p*q)**r for r,a in enumerate(coeff[p%M]))
    Pminus=next(p for p in range(L,L-M,-1) if any(coeff[p%M]))
    Pplus=next(p for p in range(L+1,L+M+1) if any(coeff[p%M]))
    D=M*(R+1)+Pminus
    sign=(-1)**R
    def forward(n):
        return sum((-1)**j*comb(R+1,j)*layer(n-j*M)
                   for j in range(R+2) if n-j*M>L)
    def backward(n):
        return sign*sum((-1)**j*comb(R+1,j)*layer(L-(n-j*M))
                        for j in range(R+2) if n-j*M>=0)
    vals=[forward(n) for n in range(D+1)]
    assert not any(vals[:Pplus])
    assert vals[-1]==sign*layer(Pminus)
    for n in range(M*(R+1)+L+2*M+2):
        target=M*(R+1)+L-n
        assert backward(n)==(vals[target] if 0<=target<=D else 0)
    assert not any(forward(n) for n in range(D+1,D+2*M+2))
    return vals[Pplus:],D,Pminus

def det(mat):
    A=[list(map(F,row)) for row in mat]; n=len(A)
    prod=F(1)
    for j in range(n):
        r=next((k for k in range(j,n) if A[k][j]),None)
        if r is None:
            return F(0)
        if r!=j:
            A[j],A[r]=A[r],A[j]; prod=-prod
        pivot=A[j][j];prod*=pivot
        for r in range(j+1,n):
            if A[r][j]:
                s=A[r][j]/pivot
                for k in range(j+1,n):
                    A[r][k]-=s*A[j][k]
                A[r][j]=0
    return prod

def resultant_at(a,b,W):
    D=len(a)-1; assert D==len(b)-1 and D>0
    rows=[]
    for g in (a[::-1],[b[j]*W**j for j in range(D+1)]):
        for i in range(D):
            rows.append([0]*i+g+[0]*(D-1-i))
    return det(rows)

def reverse_and_resultants():
    rng=Random(20261219); rays=0
    for L in range(6):
        for M in range(2,9):
            for R in range(1,4):
                coeff=[[rng.randrange(-2,3) for _ in range(R+1)] for _ in range(M)]
                if all(all(a==0 for a in p) for p in coeff):
                    coeff[0][0]=1
                for q in (3,7):
                    v=29
                    poly,D,Pm=poly_numerator(M,R,L,2,q,v,coeff)
                    assert D>=1 and Pm<=L
                    rays+=1
    lead=0
    for D in range(1,5):
        for _ in range(6):
            a=[rng.randrange(-2,3) for _ in range(D)]+[rng.choice((-2,-1,1,2))]
            b=[rng.randrange(-2,3) for _ in range(D)]+[rng.choice((-2,-1,1,2))]
            vals=[resultant_at(a,b,w) for w in range(D*D+2)]
            for _ in range(D*D):
                vals=[v-u for u,v in zip(vals,vals[1:])]
            assert vals[0]==vals[1]==factorial(D*D)*(a[-1]*b[-1])**D
            lead+=1
    # One formal negative-exceptional ray, not a proof of the root-scale lemma.
    # First edge is (ell,r)=(1,1),(2,2); lambda=-2.
    ntr=0
    for q in (5,7,9):
        for Y in (F(2),F(3),F(5)):
            v=Y-2*q+1/Y
            a,_,Pm=poly_numerator(2,2,0,1,q,v,[[0,0,-1],[0,1,0]])
            assert Pm==0
            if resultant_at(a,a,Y**-2)!=0:
                ntr+=1
    assert ntr>0
    return dict(reverse_cases=rays,top_resultant_cases=lead,
                reciprocal_model_nonzero=ntr,reciprocal_model_total=9)

def inv_windows():
    checked=0
    for c in (3,5,7,9,11):
        for h in range(5,11):
            M=2**h; q=M*M; u0=(-pow(c,-1,M))%M
            for v in range(0,M,max(1,M//17)):
                t=(c*c*v+c*((c*u0+1)//M))%M
                p=c+M*t; s=u0+M*v
                assert 0<p<q and 0<s<q and (p*s+1)%q==0
                assert q%M==0 and (2*h)<=q # q=2^(2h) divides 2^q.
                checked+=1
    return checked

def fib_mod(n,m):
    if n==0:
        return 0,1
    a,b=fib_mod(n//2,m)
    c=a*(2*b-a)%m; d=(a*a+b*b)%m
    return (d,(c+d)%m) if n%2 else (c,d)

def lucas_mod(n,m):
    a,b=fib_mod(n,m)
    return (2*b-a)%m

def convergent(digits):
    p,prev_p,q,prev_q=0,1,1,0
    for a in digits:
        assert a>0
        p,prev_p,q,prev_q=a*p+prev_p,p,a*q+prev_q,q
    return p,q,prev_p,prev_q

def lucas():
    cases=0
    for j in range(1,10):
        for nu in range(2,12):
            H,M=2**nu,5**j;q=H*M
            u=lucas_mod(q,q)
            assert u%H==H-1 and u%M==2
            p=(-pow(u,-1,q))%q
            assert p%H==1 and p%M==(-pow(2,-1,M))%M
            assert (p*u+1)%q==0
            cases+=1
    w=[1,5,1,2]
    p,q,prev_p,s=convergent(w)
    assert (p,q,prev_p,s)==(17,20,6,7) and prev_p*q-p*s==1
    n0,n1=2,1
    for i in range(q):
        n0,n1=n1,n0+n1
    assert n0==15127
    negative=0
    for k in (0,1,3,7):
        Q=n0-k*q
        assert Q%q==s
        digit=(Q-s)//q
        P,Q1,p1,q1=convergent(w+[digit])
        assert Q1==Q and (p1,q1)==(p,q) and P*q-p*Q==1
        negative+=1
    P,Q,_,_=convergent(w+[756])
    lo=F(P+p,Q+q);hi=F(P,Q)
    j,b,nu=14,5188008442,74325143
    M=5**j
    assert gcd(b,M)==1 and (b*pow(2,nu+1,M)+3)%M==0
    # Check strict nested margins without creating the huge denominator or L_q.
    slack=F(2,M*2**100)
    assert lo<F(b,M)-slack<F(b,M)+slack<hi
    return dict(CRT_cases=cases,actual_adjacent_profiles=negative,
                symbolic_nested_window=True,first_pair=[q,n0])

def main():
    report={'signed_full_ray':signed_jumps(),
            'unimodular_isolation':finite_isolation(),
            'reverse_and_resultants':reverse_and_resultants(),
            'dyadic_inverse_samples':inv_windows(),
            'lucas':lucas()}
    print(json.dumps(report,indent=2,sort_keys=True))
    print('All exact finite checks passed.')

if __name__=='__main__':
    main()
