"""Reproduce figures and tables from C benchmark CSV. Python 3 + numpy/pandas/matplotlib."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

METHODS = ['trapezoidal', 'simpson', 'monte_carlo']
LABEL = dict(zip(METHODS, ['Trapezoidal', 'Simpson', 'Monte Carlo']))
MARK = dict(zip(METHODS, ['o', 's', '^']))

def fit(x, y):
    x, y = np.log(np.asarray(x)), np.log(np.asarray(y))
    a, b = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y-a*x-b)**2)/np.sum((y-y.mean())**2)
    return a, r2

def main():
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, default=root/'results/benchmark.csv')
    p.add_argument('--out', type=Path, default=root/'graphs')
    p.add_argument('--tables', type=Path, default=root/'results')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True); a.tables.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(a.input)
    assert not df.isna().any().any(), 'Missing values in CSV'
    assert not df.duplicated(['suite','function','dimension','method','evaluations']).any()
    matched = df[df.suite.eq('matched')]
    plt.rcParams.update({'font.size':11,'axes.titlesize':13,'axes.labelsize':11,'legend.fontsize':9,'figure.dpi':120})
    def select(dim, fn, method):
        return matched[(matched.dimension==dim)&(matched.function==fn)&(matched.method==method)].sort_values('evaluations')
    def save(fig, name):
        fig.tight_layout(); fig.savefig(a.out/(name+'.png'), dpi=300, bbox_inches='tight'); fig.savefig(a.out/(name+'.svg'), bbox_inches='tight'); plt.close(fig)
    def lineplot(dim, fn, x, y, name, title, xlabel, ylabel, yerr=None):
        fig, ax = plt.subplots(figsize=(7.2,4.7))
        for m in METHODS:
            g=select(dim,fn,m); factor=1e6 if y=='mean_time_s' else 1; xf=1e6 if x=='mean_time_s' else 1
            ok=(g[y]>0)&(g[x]>0); g=g[ok]
            ax.loglog(g[x]*xf,g[y]*factor,marker=MARK[m],label=LABEL[m],linewidth=1.7,markersize=5)
            if yerr:
                # Standard deviation across 10 batch-normalized timing measurements, not CI.
                vals=g[y].to_numpy()*factor; err=g[yerr].to_numpy()*factor
                ax.errorbar(g[x]*xf,vals,yerr=[np.minimum(err,vals*.99),err],fmt='none',capsize=2,color=ax.lines[-1].get_color(),alpha=.45)
        ax.set(title=title,xlabel=xlabel,ylabel=ylabel); ax.grid(True,which='major',alpha=.25); ax.legend(); save(fig,name)
    for dim in [1,2]:
        lineplot(dim,'exp','evaluations','mae',f'0{dim}_error_{dim}d',f'{dim}D smooth integral: error vs. work','Function evaluations (M)','Absolute error / MAE')
        lineplot(dim,'exp','evaluations','mean_time_s',f'0{dim+2}_time_{dim}d',f'{dim}D smooth integral: runtime vs. work','Function evaluations (M)','Mean runtime (microseconds)', 'time_sd_s')
        lineplot(dim,'exp','mean_time_s','mae',f'0{dim+4}_tradeoff_{dim}d',f'{dim}D smooth integral: accuracy–time trade-off','Mean runtime (microseconds)','Absolute error / MAE')
        lineplot(dim,'kink','evaluations','mae',f'{dim+6:02}_kink_{dim}d',f'{dim}D non-smooth integral: error vs. work','Function evaluations (M)','Absolute error / MAE')
    rows=[]
    for dim in [1,2]:
        for m in METHODS:
            g=select(dim,'exp',m)
            f=g[g.evaluations<=441] if (dim,m)==(1,'simpson') else g
            slope,r2=fit(f.evaluations,f.mae)
            t,q2=fit(g.evaluations,g.mean_time_s)
            theor={'trapezoidal':2/dim,'simpson':4/dim,'monte_carlo':.5}[m]
            # For grids, n is the natural variable; for MC, N=M.
            sn,rn=fit(f.input_size,f.mae)
            rows.append(dict(dimension=dim,method=m,theoretical_p=theor,observed_p=-slope,error_r2=r2,error_fit_points=len(f),error_fit_min_M=f.evaluations.min(),error_fit_max_M=f.evaluations.max(),observed_p_input_size=-sn,input_size_r2=rn,time_exponent_q=t,time_r2=q2,time_fit_points=len(g)))
    slopes=pd.DataFrame(rows); slopes.to_csv(a.tables/'convergence.csv',index=False)
    fig,ax=plt.subplots(figsize=(8.1,4.7)); x=np.arange(len(slopes)); w=.36
    ax.bar(x-w/2,slopes.theoretical_p,w,label='Theory'); ax.bar(x+w/2,slopes.observed_p,w,label='Measured')
    ax.set_xticks(x,[f'{r.dimension}D\n{LABEL[r.method]}' for r in slopes.itertuples()]); ax.set_ylabel('Convergence exponent p'); ax.set_title('Convergence exponents using evaluation count M'); ax.legend(); ax.grid(axis='y',alpha=.2); save(fig,'09_convergence')
    # No raw trial samples are in CSV; plot only aggregate metrics actually recorded.
    fig,ax=plt.subplots(figsize=(7.2,4.7))
    for dim in [1,2]:
        g=select(dim,'exp','monte_carlo'); l,=ax.loglog(g.evaluations,g.rmse,marker='o',label=f'{dim}D RMSE'); ax.loglog(g.evaluations,g.mae,marker='s',linestyle='--',color=l.get_color(),label=f'{dim}D MAE')
    ax.set(title='Monte Carlo: error metrics over 100 trials',xlabel='Function evaluations (M)',ylabel='Error'); ax.grid(True,alpha=.25); ax.legend(); save(fig,'10_mc_error_metrics')
    fig,ax=plt.subplots(figsize=(7.2,4.7))
    for fn in ['exp','kink']:
        for m in ['trapezoidal','simpson']:
            g=select(2,fn,m); ax.loglog(g.evaluations,g.mae,marker=MARK[m],linestyle='-' if fn=='exp' else '--',label=f'{LABEL[m]}, {fn}')
    ax.set(title='2D: effect of integrand smoothness',xlabel='Function evaluations (M)',ylabel='Absolute error'); ax.grid(True,alpha=.25); ax.legend(); save(fig,'11_smoothness_2d')
    # Smallest sampled evaluation count meeting mean absolute error target, not an optimized minimum.
    targets=[]
    for dim in [1,2]:
        for eps in [1e-2,1e-4,1e-6,1e-8,1e-10]:
            for m in METHODS:
                g=select(dim,'exp',m); hit=g[g.mae<=eps]
                r=hit.iloc[0] if len(hit) else None
                targets.append(dict(dimension=dim,target_mae=eps,method=m,reached=bool(len(hit)),min_tested_M=int(r.evaluations) if r is not None else '',mae=r.mae if r is not None else '',mean_time_s=r.mean_time_s if r is not None else ''))
    pd.DataFrame(targets).to_csv(a.tables/'target_accuracy.csv',index=False)
    fixed=matched[matched.evaluations==10201].copy(); fixed['mean_time_us']=fixed.mean_time_s*1e6; fixed['time_sd_us']=fixed.time_sd_s*1e6
    fixed[['function','dimension','method','evaluations','mae','rmse','mean_time_us','time_sd_us']].to_csv(a.tables/'matched_10201.csv',index=False)
    print(f'Processed {len(df)} cases; generated figures and tables.')
    print(slopes.to_string(index=False))

if __name__=='__main__': main()
