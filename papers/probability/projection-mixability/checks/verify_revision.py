"""Numerical stress tests of the new results, independent of the plotting code.

The two variational bounds are analytic. The integrals in this file are
floating-point quadratures, not certified numerical enclosures. Output is
JSON so model units and normalisations remain explicit.
"""
from pathlib import Path
import json
import math
import sys

import numpy as np
import scipy
from scipy import special, sparse, optimize
from exact_menus import menus, directions, E, OUT
from certified_constants import certified

HERE=Path(__file__).resolve().parent


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def raw_lp(relative=False):
    # Full ordered-tuple LP in the actual portfolio coordinates. Impose
    # the three marginals separately, without exchangeability assumptions.
    e=np.array(E,float)
    z=np.array(directions(),float)
    x=np.vstack((9*e,-6*e,np.zeros(3),3*e+z,3*e-z))
    x=x@np.array([[1,4,-2],[1,-2,4],[1,-2,-2]],float).T
    prob=np.r_[1/15,1/15,4/15,np.full(18,1/30)]
    from fractions import Fraction
    if relative:
        # Read the final expanded book coordinates. Do not use auxiliary
        # labels, D, the stated covariance, or a common-index coupling.
        data=json.loads((HERE/"relative_example.json").read_text(encoding="utf8"))
        x=np.array([[float(Fraction(u)) for u in z["book"]] for z in data["states"]])
        prob=np.array([float(Fraction(z["probability"])) for z in data["states"]])
    size=len(prob)
    centered=x-prob@x
    idx=np.indices((size,)*3).reshape(3,-1)
    s=centered[idx].sum(axis=0)
    count=len(s)
    ae=sparse.csr_matrix((np.ones(3*count),
           ((idx+size*np.arange(3)[:,None]).ravel(),np.tile(np.arange(count),3))),
           shape=(3*size,count+1))
    rhs=np.tile(prob,3)
    obj=np.r_[np.zeros(count),1.]
    cert=data if relative else json.loads(OUT.read_text(encoding="utf8"))
    stats=[]
    for name,items in menus():
        pfull=np.array([w for w,_,b in items],float)
        scales=np.array([b for w,_,b in items],float)
        if relative:
            scales=3*((pfull@centered.T)**2@prob)
        all_pay=(pfull@s.T)**2/scales[:,None]
        for j in range(len(items)+1):
            pay=all_pay[np.arange(1,len(items)+1)!=j]
            au=np.column_stack((pay,-np.ones(len(pay))))
            result=optimize.linprog(obj,A_ub=au,b_ub=np.zeros(len(pay)),
                    A_eq=ae,b_eq=rhs,bounds=(0,None),method="highs",
                    options={"dual_feasibility_tolerance":1.e-9,
                             "primal_feasibility_tolerance":1.e-9})
            require(result.success,result.message)
            expected=float(Fraction(cert[name]["tests"][j]["value"]))
            dual=rhs@result.eqlin.marginals
            slack=obj-ae.T@result.eqlin.marginals-au.T@result.ineqlin.marginals
            error=max(abs(dual-result.fun),abs(result.fun-expected),
                      np.max(np.abs(ae@result.x-rhs)),np.max(au@result.x),
                      -np.min(slack),np.max(result.ineqlin.marginals),
                      -np.min(result.x))
            require(error<1.e-8,("unrestricted LP",name,j,error))
            stats.append({"menu":name,"deleted":j,"objective":result.fun,"error":error})
    return stats


def radial_rule(k,eps,m):
    # Law P(R<=r)=r^k. Split at geometrically spaced multiples of epsilon.
    # Use a Jacobi rule on the first piece and Legendre on the others.
    tail=min(eps/2,1.)
    x,w=special.roots_jacobi(m,0,k-1)
    rr=[tail*(x+1)/2]
    ww=[w/w.sum()*tail**k]
    x,w=special.roots_legendre(m)
    while tail<1:
        a,b=tail,min(1.,3*tail)
        y=(x+1)*(b-a)/2+a
        rr.append(y)
        ww.append(w*((b-a)/2)*k*y**(k-1))
        tail=b
    return np.concatenate(rr)[:,None],np.concatenate(ww)[:,None]


def tilt(d,k,eps,sign=1,m=22,ang=36):
    # H=diag(h1,h2,...,h2), tr H=0 and ||H||_F=1.
    # The sign/permutation symmetries from the angular example make the
    # corresponding g(Q) the menu optimum. A single polar angle suffices.
    r,w=radial_rule(k,eps,m)
    c=float(d)
    h1=sign*math.sqrt((d-1)/d)
    h2=-h1/(d-1)
    q1,q2=1/d+eps*h1,1/d+eps*h2
    x,p=special.roots_jacobi(ang,(d-3)/2,-.5)
    u1,u2=np.sqrt((1+x)/2)[None,:],np.sqrt((1-x)/2)[None,:]
    weights=w*(p/p.sum())[None,:]
    require(abs(weights.sum()-1)<3.e-13,"quadrature")
    # Relaxed nearest point on the sphere. The stationary equation is
    # (Q-lambda I)z=Qy with 0 <= lambda < qmin. It is a global minimum
    # since Q-lambda I is positive definite. Solve for qmin-lambda.
    qmin=min(q1,q2)
    lo=np.zeros_like(weights)
    hi=lo+qmin
    for _ in range(66):
        mid=(lo+hi)*.5
        z1=q1*r*u1/(mid+(q1-qmin))
        z2=q2*r*u2/(mid+(q2-qmin))
        outside=(z1*z1+z2*z2)>1
        lo=np.where(outside,mid,lo)
        hi=np.where(outside,hi,mid)
    require(np.max(abs(z1*z1+z2*z2-1))<2.e-9,"sphere normalisation")

    def gain(a,b):
        # Gain over the aligned plan. Use tangent increments to avoid
        # subtracting objective values which coincide to first order.
        l1,l2=a-u1,b-u2
        change=r*(l1*l1+l2*l2)/d + eps*(2*(1-r)*(h1*u1*l1+h2*u2*l2)
                                         + h1*l1*l1+h2*l2*l2)
        return -change

    relaxed=gain(z1,z2)
    # Feasible angular push. For large radii it follows the first-order
    # optimum. For small radii use the uniformly safe move in the proof.
    cap=min(.125,.98*(c**(1/d)-1)/(c**(1/d)+1))
    t=d*eps*(1-r)/r
    t=np.where(t<=cap,t,cap*eps*(1-r)/(r+eps))
    a,b=(1-t*h1)*u1,(1-t*h2)*u2
    norm=np.hypot(a,b)
    feasible=gain(a/norm,b/norm)
    require(((1+cap)/(1-cap))**d<=c,"domination")
    require(np.min(relaxed-feasible)>-1.e-11 and np.min(feasible)>-1.e-11,
            "order of gains")
    v0=2/(d*(k+1)*(k+2))  # v_* divided by the row probability q
    lower=float(np.sum(feasible*weights)/v0)
    upper=float(np.sum(relaxed*weights)/v0)
    if k>1:
        scale=eps**2*(d*d/(d+2))*(k+2)/(k-1)
    elif k==1:
        scale=eps**2*math.log(1/eps)
    else:
        scale=eps**(1+k)
    return dict(d=d,k=k,epsilon=eps,sign=sign,lower=lower,upper=upper,
                lower_over_scale=lower/scale,upper_over_scale=upper/scale)


def sensitivity():
    out=[]
    for d,k in [(2,2),(3,3),(5,5),(8,8),(3,2.5),(3,1.),(3,.5)]:
        for sign in [-1,1]:
            rows=[tilt(d,k,eps/d,sign) for eps in [1.e-2,1.e-3,1.e-4,1.e-5,1.e-6]]
            a=rows[-1]
            if k>1:
                require(max(abs(a[key]-1) for key in
                           ('lower_over_scale','upper_over_scale'))<.002,
                        ("quadratic",a))
            else:
                for key in ['lower_over_scale','upper_over_scale']:
                    require(.65<a[key]/rows[-2][key]<1.35,("nonquadratic",a))
            out.extend(rows)
    return out


def projection_tests():
    """LP checks of tilted rank-one images. Do not restrict couplings."""
    out=[]
    for n in [3,4]:
        for tilt in [1/3, .49, 2/3, .83, 1.]:
            for c in [1.,1.4]:
                # Even a non-antipodal matching is allowed by the LP.
                m=n-2
                q=2/(1+c)
                a=np.array([-.81,-.09,.09,.81])
                b=np.array([-.95,-.42,.42,.95])
                ax=np.array([.18,.32,.32,.18])
                bx=np.array([.35,.15,.15,.35])
                states=np.r_[(6*m+3)*tilt+a,-6*tilt,3*tilt+b,0.]
                probs=np.r_[q*ax,m*q,c*q*bx,m*(1-q)]/n
                keep=probs>0
                states,probs=states[keep],probs[keep]
                size=len(states)
                idx=np.indices((size,)*n,dtype=np.int32).reshape(n,-1)
                cols=idx.shape[1]
                residual=np.abs(states[idx].sum(axis=0)-n*(probs@states))
                lhs=sparse.csr_matrix((np.ones(n*cols),
                    ((idx+size*np.arange(n)[:,None]).ravel(),np.tile(np.arange(cols),n))),
                    shape=(n*size,cols))
                for exponent in [1,2]:
                    sol=optimize.linprog(residual**exponent,A_eq=lhs,
                            b_eq=np.tile(probs,n),method="highs")
                    cap=optimize.linprog(abs(a[:,None]-b[None,:]).ravel()**exponent,
                            A_eq=np.repeat(np.eye(4),4,axis=1),b_eq=ax,
                            A_ub=np.tile(np.eye(4),(1,4)),b_ub=c*bx,method="highs")
                    require(sol.success and cap.success,"tilt LP")
                    require(1.e-10<sol.fun<=q*cap.fun+1.e-9,"zero test")
                    if tilt>=2/3:
                        require(abs(sol.fun-q*cap.fun)<1.e-9,"tilt equality")
                    out.append(dict(n=n,tilt=tilt,c=c,power=exponent,
                                    minimum=sol.fun,cap_value=q*cap.fun))
    return out


def linear_counterexample():
    from scipy.integrate import quad
    r=lambda u: math.sqrt(max(0.,1-(1-u)**(2/3)))
    s=lambda u: math.sqrt(u*(2-u))
    change=lambda u: u+.125 if .25<=u<.375 else (u-.125 if .375<=u<.5 else u)
    def moment(move,power):
        return quad(lambda u: abs(s(change(u) if move else u)-r(u))**power,
                    0,1,points=[.25,.375,.5],epsabs=1.e-13,epsrel=1.e-13)[0]
    require(s(.25)>r(.5),"linear sign")
    first=[moment(a,1) for a in (False,True)]
    base,alt=[moment(a,2) for a in (False,True)]
    # Integral of cos(2 theta) on its positive sectors, divided by 2 pi.
    plus=(alt+base)/4+(alt-base)/(2*math.pi)
    minus=(alt+base)/4-(alt-base)/(2*math.pi)
    require(max(abs(x-math.pi/16) for x in first)<2.e-12 and plus>minus,"linear swap")
    return dict(first=first,variance_1=plus,variance_2=minus)


def curves():
    import csv
    from scipy.integrate import quad
    # Generic quantiles on the z=cos(theta) scale in dimension three.
    # V1 is also integrated after changing variable to radius.
    rows=[]
    err=0.
    for i in range(251):
        c=1+i/100
        v1=4*max(3-2*c,0)**3.5/(105*c*(1+c))
        rmax=math.sqrt(max(3-2*c,0))
        alt=quad(lambda x:3*(1-x*x)*((3*x-x**3)/(2*c)-x)**2/(1+c),
                 0,rmax,epsabs=1.e-14)[0]
        err=max(err,abs(alt-v1))
        z0=min(1.,(math.sqrt(4*c-3)-1)/2)
        def v2integrand(z):
            u=(1-z)*(1+z+z*z)
            r=math.sqrt((1-z)*(1+z))
            s=math.sqrt(u*(2-u/c)/c)
            return (s-r)**2*3*z*z/(1+c)
        v2=quad(v2integrand,z0,1,epsabs=1.e-14,epsrel=1.e-12)[0]
        v3=1/(15*(1+c))
        require(0<=v1<=v2<=v3 and (v1>0)==(i<50) and (v2>0)==(i<200),
                "rank ordering")
        rows.append([f"{c:.2f}",*(format(v,".13g") for v in [v1,v2,v3])])
    require(err<1.e-13,"rank one formula")
    with (HERE/"risk_d3.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["c","V1","V2","V3"])
        w.writerows(rows)
    return {"rows":len(rows),"rank_one_max_error":err}


def radial_cross_check(cert):
    # No optimal cutoff is placed into the uniform angular grid.
    # Convert angular cells to gains and sort by gain per unit of mass.
    from scipy.integrate import quad
    ans={}
    for d,tgt in cert["appendix_b"].items():
        step=np.pi/(2*4096)
        grid=np.arange(4097)*step
        nodes,w=special.roots_legendre(8)
        t=np.sin(grid[:-1,None]+(nodes+1)*step/2)
        prob=t**(d-2)*w
        prob/=prob.sum()
        a=(t*prob).sum()
        b=(t*t*prob).sum()
        mass=prob.sum(axis=1)
        H=lambda x:1-2*x/a+x*x/b

        def ratio(score):
            order=np.argsort(-score)
            return float(2/d*np.max(np.cumsum((score*mass)[order])/
                                  (1+np.cumsum(mass[order]))))

        low=ratio((prob*H(t)).sum(axis=1)/mass)
        edges=H(np.sin(grid))
        high=ratio(np.maximum(edges[:-1],edges[1:]))
        target=np.mean(list(map(float,tgt["sharp"])))
        require(low-1.e-13<=target<=high+1.e-13,"free angular grid")
        rho,c=[np.mean(list(map(float,tgt[key]))) for key in ["rho","c"]]
        def f(theta, power):
            x=rho*math.sin(theta)
            return 2*c*math.sqrt(1-rho*rho)*x**(d-1)*(1-x)**power/(np.pi*(1-x*x))
        norm,moment=(quad(f,0,np.pi/2,args=(p,),epsabs=1.e-12)[0] for p in (0,2))
        require(abs(norm-1)<1.e-9 and abs(2*moment/(d*(1+c))-target)<1.e-10,
                "density lift")
        ans[d]=dict(grid_lower=low,grid_upper=high,density_mass=norm,
                    lifted_optimum=2*moment/(d*(1+c)))
    return ans


def onset():
    # d=k+2 admits F(r)=r^k and an exact squared crossing radius.
    # Evaluate the rescaled integral against the limiting beta density.
    ans=[]
    for k in [1,2,5,11,31]:
        for p in [1.,1.5,2.,3.7]:
            y,w=special.roots_jacobi(72,p,(k+p)/2-1)
            y=(1+y)/2
            ratios=[]
            for eps in [1.e-3,1.e-5,1.e-7]:
                t=np.expm1(np.log1p(eps*(1-y)/(1-eps))/k)
                ratios.append(float(np.average(
                    (1-eps*(k+2)*y/k)*(k*t/(eps*(1-y)))**p, weights=w)))
            require(abs(ratios[-1]-1)<1.e-6,"onset")
            ans.append(dict(d=k+2,k=k,p=p,ratios=ratios))
    return ans


def main():
    constants=certified()
    out={"versions":{"python":sys.version.split()[0],"scipy":scipy.__version__,
                     "numpy":np.__version__},"ordered_lp":raw_lp(),
         "relative_lp":raw_lp(True),"linear_counterexample":linear_counterexample(),
         "sensitivity":sensitivity(),
         "tilted_tests":projection_tests(),"figure":curves(),
         "onset":onset(),"certified":constants,
         "radial_cross_check":radial_cross_check(constants)}
    (HERE/'revision_checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print("Unrestricted LPs:",len(out['ordered_lp']),"maximum absolute error",
          max(t['error'] for t in out['ordered_lp']))
    print("Relative LPs:",len(out["relative_lp"]),"maximum absolute error",
          max(t["error"] for t in out["relative_lp"]))
    print("Linear swap:",out["linear_counterexample"])
    print("Angular quadratures:",len(out["sensitivity"]))
    print("Last-scale normalised estimates (k>1 has predicted limit one):")
    for r in out["sensitivity"][4::5]:
        print(r['d'],r['k'],r['sign'],round(r['lower_over_scale'],7),
              round(r['upper_over_scale'],7))


if __name__=='__main__':
    main()
