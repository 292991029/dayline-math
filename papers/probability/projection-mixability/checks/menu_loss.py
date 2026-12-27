"""Independent numerical checks for Section 4.

Use only NumPy and SciPy. In particular no SDP packages are needed.
All fitted laws are tested by solving the original ordered-tuple problem
with the book coordinates and weights, without the matrix reduction.
"""
from pathlib import Path
from math import sqrt
from itertools import combinations
import json
import numpy as np
from scipy import optimize, sparse

HERE=Path(__file__).resolve().parent


def test(ok,why):
    if not ok:
        raise ArithmeticError(why)


def contrast(r):
    # An orthonormal basis of the orthogonal complement of the ones.
    a=np.eye(r)
    return np.linalg.qr(a[:,:-1]-a[:,[-1]])[0]


def square_root(a,inverse=False):
    val,vec=np.linalg.eigh(a)
    test(min(val)>1.e-12,"positive metric")
    return (vec*val**(-.5 if inverse else .5))@vec.T


def spherical_design(r,delta):
    s=r-1
    u=list(np.eye(s))+list(-np.eye(s))
    for i,j in combinations(range(s),2):
        u.append((np.eye(s)[i]+np.eye(s)[j])/sqrt(2))
    target=r*(r+1)//2
    test(len(u)==target-1,"latitude count")
    tp=sqrt(1-sqrt(delta))
    t=tp*sqrt(1-delta)
    v=np.c_[np.full(len(u),t),np.array(u)*sqrt(1-t*t)]
    v=np.vstack((v,np.r_[tp,u[0]*sqrt(1-tp*tp)]))
    alpha=.25/r
    j=contrast(r)
    w=1/r+alpha*(v[:,1:]/v[:,:1])@j.T
    test(np.min(w)>0 and np.max(abs(w.sum(axis=1)-1))<1.e-12,"weights")
    scales=np.r_[np.ones(target-1),1-delta]
    a=t*np.column_stack([np.ones(r),j/alpha])
    test(np.max(abs(w@a/np.sqrt(scales[:,None])-v))<2.e-13,"congruence")
    return w,scales,a


def from_basis(u):
    # Solve directly for dual symmetric matrices in an upper triangular
    # coordinate system. This avoids squaring the condition number by
    # working with a Gram matrix.
    p,r=u.shape
    test(p==r*(r+1)//2 and np.max(abs(np.linalg.norm(u,axis=1)-1))<1.e-11,
         "basis size")
    i,j=np.triu_indices(r)
    mat=u[:,i]*u[:,j]*np.where(i==j,1.,2.)
    entries=np.linalg.solve(mat,np.eye(p)).T
    H=np.empty((p,r,r))
    H[:,i,j]=H[:,j,i]=entries
    m=-np.linalg.eigvalsh(H)[:,0]
    M=m.sum()
    value=M/(M+1)
    test(min(m)>0,"positive negative parts")
    err=np.max(abs(np.einsum("li,kij,lj->kl",u,H,u)-np.eye(p)))
    test(err<1.e-6,"dual basis accuracy")
    return H,m,value,err


def design_checks():
    out=[]
    for r in range(2,10):
        prev=None
        for delta in [1.e-2,1.e-4,1.e-6,1.e-8]:
            w,b,a=spherical_design(r,delta)
            v=w@a/np.sqrt(b[:,None])
            h,m,rho,err=from_basis(v)
            test(np.linalg.matrix_rank(v)==r,"full span")
            test(abs(m[-1]*delta/(1-delta)-1)<4.e-7,"added vertex")
            test(1-delta<=rho<1,"universal range")
            k=1/((1+sum(m))*delta)
            test(prev is None or k>=prev-1.e-6,"towards coefficient one")
            prev=k
            mat=np.array([np.outer(x,x).ravel() for x in v[:-1]]).T
            test(np.linalg.matrix_rank(mat)==len(v)-1,"common-scale rank")
            # Distance from the mean to the span after removing one
            # generator. Strict positivity implies non-membership.
            dist=(1/len(v[:-1]))/np.linalg.norm(np.linalg.pinv(mat),axis=1)
            test(min(dist)>0,"deletion gap")
            out.append(dict(rank=r,delta=delta,common_size=len(v)-1,
                       unequal_size=len(v),common_distance=min(dist),rho=rho,
                       loss_over_delta=k,min_weight=np.min(w),dual_error=err))
        test(prev>.98,("first order coefficient",r,prev))
    return out


def ordered_lp(x,prob,w,b,n):
    # Direct unstructured n-fold LP. In this function the variable in each
    # column is the probability of a particular ordered tuple.
    test(len(x)==len(prob) and min(prob)>0 and abs(sum(prob)-1)<1.e-12,"input law")
    k=len(prob)
    cols=k**n
    test(cols<100000,"LP size")
    ind=np.indices((k,)*n,dtype=np.int32).reshape(n,-1)
    s=(x-prob@x)[ind].sum(axis=0)
    ae=sparse.csr_matrix((np.ones(n*cols),
           ((ind+k*np.arange(n)[:,None]).ravel(),np.tile(np.arange(cols),n))),
           shape=(n*k,cols+1))
    rhs=np.tile(prob,n)
    cost=np.r_[np.zeros(cols),1.]
    pay=(w@s.T)**2/np.asarray(b)[:,None]
    values=[]
    for j in range(len(w)+1):
        left=pay[np.arange(1,len(w)+1)!=j]
        au=np.column_stack((left,-np.ones(len(left))))
        sol=optimize.linprog(cost,A_ub=au,b_ub=np.zeros(len(left)),
                        A_eq=ae,b_eq=rhs,bounds=(0,None),method="highs",
                        options={"primal_feasibility_tolerance":1.e-9,
                                 "dual_feasibility_tolerance":1.e-9})
        test(sol.success,sol.message)
        err=max(abs(sol.fun-rhs@sol.eqlin.marginals),np.max(abs(ae@sol.x-rhs)),
                np.max(au@sol.x),-np.min(sol.x))
        test(err<2.e-8,"primal residual")
        values.append(sol.fun)
    return values


def direct_two():
    # Explicit input for the rank-two example. T, dual matrices and the
    # auxiliary coordinates do not enter this test.
    w=np.array([[1,0],[0,1],[.5,.5]])
    b=np.array([1.,1.,.5])
    v=np.array([sqrt(2),0.])
    rho=2-sqrt(2)
    a=sqrt(rho)*np.array([[1+sqrt(2),-1],[-1,1+sqrt(2)],[1,1]])
    out=[]
    for n in [3,4,5]:
        j=n-2
        x=np.vstack(((6*j+3)*v,-6*v,0*v,3*v+a,3*v-a))
        p=np.r_[.5,j/2,j/2,np.full(6,.25)]/n
        values=ordered_lp(x,p,w,b,n)
        test(abs(values[0]-.5)<1.e-8 and max(abs(np.array(values[1:])-.5*rho))<1.e-8,
             "nine-point rank two")
        out.append(dict(books=n,states=len(p),objectives=values))
    return out


def six():
    v=np.array([[1,0],[0,1],[0,-1],[-.8,.6],[-.8,-.6]],float)*.999
    v=np.vstack([v,[1.005,0]])
    w=1/3+np.c_[v,-v.sum(axis=1)]/6
    b=(1+2*np.sum(v**2,axis=1))/3
    a=np.array([[1,4,-2],[1,-2,4],[1,-2,-2]])@np.diag(np.sqrt([1/3,2/3,2/3]))
    return w,b,a


def extremal(w,b,a,n=3,fix_cov=False):
    # Build an extremiser for prescribed weights, then discard the design
    # and solve the actual marginal problem on the expanded coordinates.
    u=w@a/np.sqrt(b[:,None])
    h,m,rho,err=from_basis(u)
    p,r=u.shape
    lam=m/m.sum()
    T=u.T@(lam[:,None]*u)
    root=square_root(T)
    transform=a@square_root(T,True)
    q=2/(p+1)
    e=np.eye(r)[0]
    x=[(6*(n-2)+3)*e,-6*e,0*e]
    prob=[q/n,(n-2)*q/n,(n-2)*(1-q)/n]
    dual=[]
    for i in range(p):
        # Each deletion is served by a separate signed spectral measure.
        c=(h[i]+m[i]*np.eye(r))/(m[i]+lam[i])
        test(abs(np.sum(T*c)-1)<1.e-10,"unit mass")
        scores=np.diag(u@c@u.T)
        test(max(abs(np.delete(scores,i)-rho))<1.e-9,"dual equalisation")
        dual.append(c)
        val,vec=np.linalg.eigh(root@c@root)
        for z,axis in zip(val,vec.T):
            test(z>-1.e-10,"nonnegative spectral weights")
            if z>1.e-11:
                prob.extend([q*z/(2*n)]*2)
                x.extend([3*e+axis,3*e-axis])
    test(np.max(abs(np.einsum("i,ijk->jk",lam,np.array(dual))-np.eye(r)))<1.e-9,
         "explicit mixture")
    x,prob=np.array(x),np.array(prob)
    x=x-prob@x
    # Fixed covariance implementation in the T-coordinates. The final
    # covariance of the book will be a a^T/n, making b the independent
    # benchmark. Normalise the objective to size one for solving the LP.
    true_multiplier=1.
    cov_err=None
    if fix_cov:
        target=T/n
        sig=x.T@(prob[:,None]*x)
        inv=square_root(target,True)
        scale=1.1*np.max(np.linalg.eigvalsh(inv@sig@inv))
        val,vec=np.linalg.eigh(scale*target-sig)
        test(min(val)>0,"covariance increment")
        D=n*max(np.linalg.norm(x,axis=1))+sqrt(n)+1
        weights=val/((n-1)*D**2)
        p0=1/(1+sum(weights))
        prob=p0*np.r_[prob,weights/n,weights*(n-1)/n]
        x=np.vstack([x,(n-1)*D*vec.T,-D*vec.T])
        true_multiplier=1/scale
        x=x/sqrt(p0*scale)
    x=x@transform.T
    if fix_cov:
        cov=x.T@(prob[:,None]*x)
        cov_err=np.max(abs(cov-a@a.T/n))
        test(cov_err<1.e-8 and max(abs(n*np.diag(w@cov@w.T)-b))<1.e-8,"fixed covariance")
    # Numerical rescaling of target: all reported costs are divided by
    # the predicted full value before solving, not after choosing a plan.
    values=ordered_lp(x,prob,w,b*q*true_multiplier,n)
    test(abs(values[0]-1)<3.e-8 and abs(max(values[1:])-rho)<3.e-8,
         ("extremal LP",values,rho))
    return dict(r=r,n=n,states=len(prob),rho=rho,normalised_lp=values,
                error=max(abs(values[0]-1),abs(max(values[1:])-rho)),
                expected_full=q*true_multiplier,dual_error=err,covariance_error=cov_err)


def ambient():
    """A two-dimensional menu in a three-dimensional book. The covariance
    across the tested and untested spans is deliberately nonzero."""
    n=3
    rho=2-sqrt(2)
    z=sqrt(rho)*np.array([[1+sqrt(2),-1],[-1,1+sqrt(2)],[1,1]])
    v=np.array([sqrt(2),0.])
    x=np.vstack([9*v,-6*v,0*v,3*v+z,3*v-z])-2*v
    p=np.r_[np.full(3,1/6),np.full(6,1/12)]
    test(np.max(abs(p@x))<1.e-13,"centred")
    sigma=x.T@(p[:,None]*x)
    coeff=np.array([.31,-.73])
    cross=sigma@coeff
    schur=.83
    wanted=np.block([[sigma,cross[:,None]],[cross[None,:],np.array([[schur+coeff@cross]])]])
    coef=np.linalg.solve(sigma,cross)
    offset=sqrt((wanted[-1,-1]-cross@coef)/2)
    full=np.vstack([np.c_[x,x@coef+2*offset],np.c_[x,x@coef-offset]])
    prob=np.r_[p/3,2*p/3]
    err=np.max(abs(full.T@(prob[:,None]*full)-wanted))
    test(err<1.e-12 and np.linalg.norm(cross)>0,"Schur extension")
    w=np.array([[1,0,0],[0,1,0],[.5,.5,0]])
    vals=ordered_lp(full,prob,w,[1.,1.,.5],n)
    test(abs(vals[0]-.5)<1.e-9 and abs(max(vals[1:])/vals[0]-rho)<1.e-9,"lifted ratios")
    # Deterministic second moment identities for the compact smoothing.
    # h is the covariance parameter of an arbitrary containing-ball bump.
    h=100.
    eps=1.e-5
    lam=eps**2
    noise=eps*wanted-lam*h/(1-lam)*np.eye(3)
    test(min(np.linalg.eigvalsh(noise))>0,"smoothing covariance")
    cov=((1-lam)*(wanted+noise)+lam*h*np.eye(3))/((1-lam)*(1+eps))
    diff=np.max(abs(cov-wanted))
    test(diff<1.e-12,"smoothing moment identity")
    return dict(states=len(prob),covariance=wanted.tolist(),error=err,
                objectives=vals,smooth_covariance_error=diff)


def degenerate():
    # Separate non-PD interpolation and dependent-generator cases.
    # These are arbitrary input laws, with no use of the extremal ansatz.
    x=np.array([[1,3],[0,1],[3,-1],[-2,1],[1,0]],float)
    prob=np.array([.23,.17,.21,.19,.20])
    w,b=np.array([[1,0],[0,1],[.5,.5]],float),np.array([1,1,1.])
    out={}
    for name,last in [("singular",1.),("indefinite",1.2),("dependent",.5)]:
        b[-1]=last
        if name=="dependent":
            w[-1]=w[0]
        values=ordered_lp(x,prob,w,b,3)
        test(values[0]>0 and abs(values[0]-max(values[1:]))<1.e-9,"redundancy")
        out[name]=values
    return out


def main():
    results={"near":design_checks(),"two":direct_two(),"degenerate":degenerate(),
             "ambient":ambient()}
    target2=(np.array([[1,0],[0,1],[.5,.5]]),np.array([1.,1.,.5]),np.eye(2))
    results["extremal"]=[extremal(*example,fix_cov=flag)
                for example in (target2,six(),spherical_design(3,.01)) for flag in [False,True]]
    print("Number of near-equal tests:",len(results["near"]))
    for case in results["near"][3::4]:
        print(case["rank"],"last gap/delta",case["loss_over_delta"])
    print("Two-dimensional LPs:",results["two"])
    for x in results["extremal"]:
        print(x["r"],x["states"],x["rho"],"error",x["error"],"covariance",x["covariance_error"])
    (HERE/"menu_loss.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
