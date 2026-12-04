"""Run from repository root: python scripts/plot_extended.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path('results/extended')
output = Path('graphs/extended')
output.mkdir(parents=True, exist_ok=True)
a = pd.read_csv(root/'extended_benchmark.csv')
b = pd.read_csv(root/'matched_budget.csv')
l = pd.read_csv(root/'local_errors.csv')
p = pd.read_csv(root/'adaptive_intervals.csv')
labels = {'hh_adaptive':'Adaptive HH', 'adaptive_simpson':'Adaptive Simpson',
          'hh_uniform':'Uniform HH', 'trapezoidal':'Trapezoidal', 'simpson':'Simpson', 'monte_carlo':'Monte Carlo'}
functions = {'exp':'exp(x)', 'kink':'|x - 1/3|', 'sqrt':'sqrt(x)', 'power20':'x^20'}

def save(fig, name):
    fig.tight_layout()
    for ext in ['png','svg']:
        fig.savefig(output/f'{name}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)

def panels(name, ylabel, value):
    # Separate figure for each function, keeping labels readable in the report.
    for fn, label in functions.items():
        fig, ax = plt.subplots(figsize=(6.1,3.6))
        for method, d in a[a.function==fn].groupby('method', sort=False):
            d=d.sort_values('tolerance')
            ax.loglog(d.tolerance, d[value].where(d[value]>0), 'o-', label=labels[method])
        ax.set(xlabel='Requested absolute tolerance', ylabel=ylabel, title=label)
        ax.invert_xaxis(); ax.grid(True, which='major', alpha=.25); ax.legend()
        save(fig, f'{name}_{fn}')

panels('evaluations','Function evaluations','evaluations')
# Actual / tolerance ratio: values > 1 are failed targets.
for fn, label in functions.items():
    fig, ax = plt.subplots(figsize=(6.1,3.6))
    for method, d in a[a.function==fn].groupby('method',sort=False):
        d=d.sort_values('tolerance'); ratio=d.abs_error/d.tolerance
        ax.loglog(d.tolerance,ratio.where(ratio>0),'o-',label=labels[method])
    ax.axhline(1,ls='--',color='gray',label='Target boundary')
    ax.invert_xaxis(); ax.set(xlabel='Requested tolerance',ylabel='Actual error / tolerance',title=label)
    ax.grid(True,alpha=.25); ax.legend(); save(fig,f'target_{fn}')
# Direct matched budget comparison for HH, which isolates partition choice.
for fn,label in functions.items():
    d=a[(a.function==fn)&(a.method=='hh_adaptive')].sort_values('evaluations')
    u=b[(b.function==fn)&(b.reference_adaptive=='hh_adaptive')&(b.method=='hh_uniform')].sort_values('evaluations')
    fig,ax=plt.subplots(figsize=(6.1,3.6))
    ax.loglog(d.evaluations,d.error_indicator,'o-',label='Adaptive HH bound')
    ax.loglog(u.evaluations,u.error_bound.where(u.error_bound>0),'s--',label='Uniform HH bound')
    ax.set(xlabel='Function evaluations',ylabel='Error bound (exact arithmetic)',title=label)
    ax.grid(True,alpha=.25); ax.legend(); save(fig,f'bound_matched_{fn}')
# Partition locations (all endpoints and midpoints shown as leaf boundaries only).
for fn,label in functions.items():
    fig,ax=plt.subplots(figsize=(6.4,2.25))
    for y,method in enumerate(['hh_adaptive','adaptive_simpson']):
        d=p[(p.function==fn)&(p.method==method)]
        xs=np.unique(np.r_[d.a,d.b]); ax.vlines(xs,y-.23,y+.23,linewidth=.65)
    ax.set(xlim=(-.01,1.01),ylim=(-.5,1.5),yticks=[0,1],yticklabels=['Adaptive HH','Adaptive Simpson'],xlabel='x',title=f'{label}: leaf boundaries at tolerance 1e-6')
    save(fig,f'partition_{fn}')
# Signed local errors on an equal partition, demonstrating cancellation.
d=l[(l.function=='cubic')&(l.n==8)]
fig,ax=plt.subplots(figsize=(6.1,3.6))
ax.bar((d.a+d.b)/2,d.signed_error,width=.11,label='Measured local error')
ax.plot((d.a+d.b)/2,d.kernel_prediction,'ko',label='Kernel prediction')
ax.axhline(0,color='gray',lw=.8); ax.set(xlabel='Cell midpoint',ylabel='Signed trapezoid error',title='Cubic: cancellation of local errors');ax.legend();save(fig,'local_cancellation')
# All methods for a fixed matched budget, e.g. the HH adaptive kink run.
fig,ax=plt.subplots(figsize=(6.4,3.8))
d=b[(b.function=='kink')&(b.reference_adaptive=='hh_adaptive')&np.isclose(b.tolerance,1e-6,rtol=1e-6,atol=0)]
r=a[(a.function=='kink')&(a.method=='hh_adaptive')&np.isclose(a.tolerance,1e-6,rtol=1e-6,atol=0)].iloc[0]
vals=[r.abs_error]+d.mae.tolist(); names=['Adaptive HH']+[labels[m] for m in d.method]
ax.bar(names,vals);ax.set_yscale('log');ax.set(ylabel='Absolute error / MC MAE',title=f'Kink: matched budget M = {r.evaluations}')
ax.tick_params(axis='x',rotation=20);save(fig,'kink_matched_methods')
print(f'Generated {len(list(output.glob("*.png")))} figures (PNG + SVG).')
