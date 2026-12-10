"""Supplementary sensitivity and benchmarking analyses (research use only).
Run from repository root: python bjcp_v2_analysis.py
Uses central Boriani inputs and one million synthetic patients, not 300 MC draws.
Reweighting matches CKD stage margins only, not within-stage patient distributions.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import contsim as cs
from doac_rules import RULES, RULES_US

OUT = Path('results/bjcp_v2')
EST = {'CKD-EPI 2021': 'CKDEPI21', 'EKFC': 'EKFC',
       'CKD-EPI 2021 NI': 'CKDEPI21_abs', 'EKFC NI': 'EKFC_abs'}
TARGET = np.array([3.8, 10.6, 20.3, 50.0, 15.3]) / 100


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cs.N = 1_000_000
    cs.rng = np.random.default_rng(2026)
    g = cs.bmi_based(70, 10.4, .413, 176, 7, 163, 6, 27.8, 4.7, 95, 76, .28)
    stage = np.digitize(g.CKDEPI09, [30, 45, 60, 90])
    observed = np.bincount(stage, minlength=5) / len(g)
    assert np.all(observed > 0)
    weights = {'baseline': np.ones(len(g)), 'stage-reweighted': TARGET[stage]/observed[stage]}
    assert np.allclose(np.bincount(stage, weights=weights['stage-reweighted'], minlength=5)/len(g), TARGET)
    pd.DataFrame({'stage': ['IV/V','IIIb','IIIa','II','I'], 'baseline_percent':100*observed,
                  'target_percent':100*TARGET}).to_csv(OUT/'stage_margins.csv',index=False)
    kw = dict(age=g.age.values, weight_kg=g.weight.values, scr_umol=g.scr.values)
    rows, transitions = [], []
    for label, rules in [('EU', RULES), ('US', RULES_US)]:
        for drug, rule in rules.items():
            ref = rule(g.CG.values, **kw)
            for name, column in EST.items():
                alt = rule(g[column].values, **kw)
                eligibility = (ref == 3) != (alt == 3) if label == 'US' and drug == 'edoxaban' else np.zeros(len(g), bool)
                diff = np.where(eligibility, 0, alt-ref)
                classes = np.union1d(ref, alt)
                for scenario, w in weights.items():
                    pct = lambda mask: 100*np.average(mask, weights=w)
                    total, hi, lo, elig = pct(ref!=alt), pct(diff>0), pct(diff<0), pct(eligibility)
                    assert np.isclose(total, hi+lo+elig)
                    rows.append((label,drug,name,scenario,total,hi,lo,elig))
                    for a in classes:
                        for b in classes:
                            transitions.append((label,drug,name,scenario,a,b,pct((ref==a)&(alt==b))))
    pd.DataFrame(rows,columns='label drug estimator scenario total higher lower eligibility95'.split()).to_csv(OUT/'stage_sensitivity.csv',index=False)
    pd.DataFrame(transitions,columns='label drug estimator scenario CG_class alternative_class percent'.split()).to_csv(OUT/'dose_transitions.csv',index=False)
    v = pd.read_csv('results/cont_validation_points.csv')
    v['err'] = v.sim_cont-v.pub
    v.to_csv(OUT/'cohort_errors.csv',index=False)
    summary = [(k,len(s),s.err.mean(),s.err.abs().mean(),v.loc[v.cohort!=k,'err'].abs().mean()) for k,s in v.groupby('cohort')]
    pd.DataFrame(summary,columns=['cohort','n','bias','MAE','MAE_excluding_cohort']).to_csv(OUT/'cohort_summary.csv',index=False)
    print(f'Overall MAE: {v.err.abs().mean():.6f} percentage points')


if __name__ == '__main__':
    main()
