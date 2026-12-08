"""Summary-statistic two-sample MR estimators and single-causal-variant Wakefield colocalization.

Weighted-median uncertainty is a seeded parametric bootstrap of observed SNP
estimates, not an analytic SE. Steiger is an explicitly approximate score-based
screen when a binary outcome's population prevalence is unknown.
"""
import numpy as np
from scipy import stats
from scipy.special import logsumexp

SEED = 20261201

def weighted_median(values, weights):
    order = np.argsort(values)
    v, w = np.asarray(values)[order], np.asarray(weights)[order]
    q = (np.cumsum(w) - .5*w) / np.sum(w)
    return float(np.interp(.5, q, v))

def mr(bx, sx, by, sy, bootstrap=1000):
    bx, sx, by, sy = map(lambda x: np.asarray(x, dtype=float), (bx,sx,by,sy))
    n=len(bx)
    out={'nsnp':n}
    if not n:
        return out
    w=1/sy**2
    b=float(np.sum(w*bx*by)/np.sum(w*bx**2))
    se=float(np.sqrt(1/np.sum(w*bx**2)))
    q=float(np.sum(w*(by-b*bx)**2))
    sre=se*np.sqrt(max(1.,q/(n-1))) if n>1 else se
    out.update(beta=b,se_fixed=se,se_random=sre,p_fixed=2*stats.norm.sf(abs(b/se)),
               p=2*stats.norm.sf(abs(b/sre)),ci_low=b-1.96*sre,ci_high=b+1.96*sre,
               Q=q,Q_p=stats.chi2.sf(q,n-1) if n>1 else np.nan,
               F_min=float(np.min((bx/sx)**2)),F_mean=float(np.mean((bx/sx)**2)),
               method='Wald_ratio' if n==1 else 'IVW_multiplicative_random')
    if n<3:
        return out
    sign=np.sign(bx); x=np.abs(bx); y=by*sign
    X=np.column_stack([np.ones(n),x]); bread=np.linalg.inv(X.T@(w[:,None]*X))
    eb=bread@(X.T@(w*y)); eq=float(np.sum(w*(y-X@eb)**2))
    ese=np.sqrt(np.diag(bread)*max(1.,eq/(n-2)))
    out.update(egger_beta=eb[1],egger_se=ese[1],egger_p=2*stats.t.sf(abs(eb[1]/ese[1]),n-2),
               egger_intercept=eb[0],egger_intercept_se=ese[0],
               egger_intercept_p=2*stats.t.sf(abs(eb[0]/ese[0]),n-2))
    weights=bx**2/sy**2
    med=weighted_median(by/bx,weights)
    out['maximum_IVW_weight_fraction']=float(np.max(weights)/np.sum(weights))
    if bootstrap:
        rng=np.random.default_rng(SEED)
        draws=[]
        for _ in range(bootstrap):
            xx=rng.normal(bx,sx); yy=rng.normal(by,sy)
            draws.append(weighted_median(yy/xx,weights))
        ms=float(np.std(draws,ddof=1))
    else:
        ms=np.nan
    out.update(median_beta=med,median_se=ms,median_p=2*stats.norm.sf(abs(med/ms)))
    return out

def steiger_score(bx,sx,nx,by,sy,ny):
    """Approximate independent-sample Fisher comparison; binary ny is effective N.

    Not a liability-scale test. Measurement error and ascertainment remain.
    """
    zx=np.asarray(bx)/np.asarray(sx); zy=np.asarray(by)/np.asarray(sy)
    r2x=min(.999,float(np.sum(zx*zx/(zx*zx+nx-2))))
    r2y=min(.999,float(np.sum(zy*zy/(zy*zy+ny-2))))
    z=(np.arctanh(np.sqrt(r2x))-np.arctanh(np.sqrt(r2y)))/np.sqrt(1/(nx-3)+1/(ny-3))
    return {'steiger_r2_x_approx':r2x,'steiger_r2_y_approx':r2y,
            'steiger_forward_approx':r2x>r2y,'steiger_p_approx':2*stats.norm.sf(abs(z)),
            'steiger_method':'score_R2_effective_N_not_liability_scale'}

def log_abf(beta,se,prior_sd):
    v=np.asarray(se,dtype=float)**2; w=prior_sd**2; r=w/(w+v)
    return .5*(np.log1p(-r)+r*(np.asarray(beta)/np.asarray(se))**2)

def coloc(b1,s1,b2,s2,sd1=.15,sd2=.2,p1=1e-4,p2=1e-4,p12=1e-5):
    """Giambartolomei et al. (2014), H0-H4 with distinct-variant H3 sum."""
    a=log_abf(b1,s1,sd1); b=log_abf(b2,s2,sd2)
    la,lb,lab=logsumexp(a),logsumexp(b),logsumexp(a+b)
    diff=la+lb
    l3=diff+np.log(-np.expm1(min(0.,lab-diff))) if lab<diff else -np.inf
    logs=np.array([0,np.log(p1)+la,np.log(p2)+lb,np.log(p1*p2)+l3,np.log(p12)+lab])
    pp=np.exp(logs-logsumexp(logs))
    out={f'PP.H{i}':float(pp[i]) for i in range(5)}
    out.update(nsnps=len(a),prior_sd_qtl=sd1,prior_sd_gwas=sd2,p1=p1,p2=p2,p12=p12)
    return out
