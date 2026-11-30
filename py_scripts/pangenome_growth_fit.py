"""Descriptive log-log fits of validated Panacus union curves; no extrapolation or CI."""
import argparse
import csv
import json
import math
from pathlib import Path
from pangenome_sharing import validate_growth


def union_points(path):
    headers={};points=[]
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith('#'):continue
        f=line.split('\t')
        if f[0].isdigit():points.append((int(f[0]),[float(x) for x in f[1:]]))
        else:headers[f[0]]=f[1:]
    choices=[i for i,(c,q) in enumerate(zip(headers['coverage'],headers['quorum']))
             if float(c)==1 and float(q)==0 and headers['count'][i]=='bp']
    if not choices:return []
    if len(choices)!=1:raise ValueError('Expected at most one coverage=1, quorum=0 bp union curve')
    return sorted((n,v[choices[0]]) for n,v in points if n>0)


def fit(points,n,minimum,cutoff):
    result=dict(model='P(m)=k*m^gamma; OLS on log(bp) vs log(m)',n_units=n,
                fitted_points=0,fit_min='',fit_max='',k='',gamma='',log_r_squared='',
                openness_cutoff=cutoff,classification='',status='not fitted',reason='')
    if n<minimum:
        result['reason']=f'Fewer than {minimum} observed units';return result,[]
    if not points:
        result['reason']='Union curve not requested in Panacus thresholds';return result,[]
    if len(points)!=n or len({x for x,y in points})!=n or any(y<=0 or not math.isfinite(y) for x,y in points):
        result['reason']='Incomplete, nonpositive or nonfinite union curve';return result,[]
    if any(b[1]<a[1] for a,b in zip(points,points[1:])):
        result['reason']='Union curve is not monotonic';return result,[]
    xs=[math.log(x) for x,y in points];ys=[math.log(y) for x,y in points]
    xm=sum(xs)/n;ym=sum(ys)/n
    xx=sum((x-xm)**2 for x in xs)
    if n<3 or xx==0:
        result['reason']='Insufficient distinct cohort sizes';return result,[]
    gamma=sum((x-xm)*(y-ym) for x,y in zip(xs,ys))/xx
    intercept=ym-gamma*xm;k=math.exp(intercept)
    if not math.isfinite(k) or not math.isfinite(gamma):
        result['reason']='Nonfinite fitted parameters';return result,[]
    residuals=[y-(intercept+gamma*x) for x,y in zip(xs,ys)]
    total=sum((y-ym)**2 for y in ys)
    result.update(fitted_points=n,fit_min=points[0][0],fit_max=points[-1][0],k=k,gamma=gamma,
                  log_r_squared=1-sum(r*r for r in residuals)/total if total>1e-20 else '',
                  classification='open' if gamma>cutoff else 'closed',status='fitted',
                  reason='Flat curve; R-squared undefined' if total<=1e-20 else '')
    return result,[dict(cohort_size=x,observed_bp=y,fitted_bp=k*x**gamma,log_residual=r)
                   for (x,y),r in zip(points,residuals)]


def write(path,rows,columns):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


def run(directory,out,minimum=5,cutoff=.1):
    if minimum<3:raise ValueError('Growth minimum must be at least three units')
    if not math.isfinite(cutoff) or cutoff<0:raise ValueError('Invalid openness cutoff')
    directory=Path(directory);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    validate_growth(directory)
    meta=json.loads((directory/'denominators.json').read_text())
    summaries=[];curves=[]
    for unit in ('haplotype','individual'):
        points=union_points(directory/(unit+'.growth.tsv'))
        summary,values=fit(points,meta[unit],minimum,cutoff)
        summaries.append(dict(unit=unit,graph_role='CLIP',**summary))
        indexed={r['cohort_size']:r for r in values}
        curves.extend(dict(unit=unit,cohort_size=x,observed_bp=y,
                           fitted_bp=indexed[x]['fitted_bp'] if x in indexed else '',
                           log_residual=indexed[x]['log_residual'] if x in indexed else '') for x,y in points)
    write(out/'growth_model_summary.tsv',summaries,list(summaries[0]))
    write(out/'growth_model_curves.tsv',curves,['unit','cohort_size','observed_bp','fitted_bp','log_residual'])
    lines=['# Descriptive pangenome growth model','','CLIP graph; union accumulation only (coverage 1, quorum 0). '
           'Fit: P(m)=k*m^gamma by least squares in log space. No extrapolation.','',
           '| Unit | Observed units | Status | Gamma | Model classification | Reason |','|---|---:|---|---:|---|---|']
    lines += [f"| {r['unit']} | {r['n_units']} | {r['status']} | {r['gamma']} | {r['classification']} | {r['reason']} |" for r in summaries]
    lines += ['',f'Minimum observed units: {minimum}. The configured descriptive rule is open when gamma > {cutoff}; otherwise closed. '
              'This cutoff is not a universal biological boundary. Five individuals provide limited power; haplotypes within individuals are dependent. '
              'Nested mean-curve points are not independent experimental replicates, so ordinary regression confidence intervals are not supplied.','',
              'Conditional subset variability and fitted-parameter uncertainty are not estimated in this batch. '
              'Graph clipping and missing representation affect both curves.','',
              '[Coefficients and fit diagnostics](growth_model_summary.tsv) · [Observed/fitted values and residuals](growth_model_curves.tsv) · '
              '[Growth figure](../../figures/growth_model.png)','']
    (out/'growth_model_report.md').write_text('\n'.join(lines))
    return summaries


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',required=True);p.add_argument('--out',required=True)
    p.add_argument('--minimum',type=int,default=5);p.add_argument('--cutoff',type=float,default=.1)
    a=p.parse_args();run(a.directory,a.out,a.minimum,a.cutoff)
