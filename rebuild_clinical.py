#!/usr/bin/env python3
"""Recompute equal-weight 156-ROI mean SDC and retain the full 7582-person roster."""
import argparse, csv, json, os, re
from decimal import Decimal, InvalidOperation
from pathlib import Path
import numpy as np
import pandas as pd
os.umask(0o077)
ROOT=Path('/data02/linzhenzong/GB2/Pan-neuro/C3')
CLINICAL=ROOT/'C3_clinical_cst_7582_20261213_123250_575247/C3_merged_clinical_lesion_add_CST_clinical_cst_recomputed_7582.csv'
SDC=ROOT/'C3_SDC_NT/4S156/SDC_mean_matrix_4S156.csv'
MISSING={'','na','n/a','nan','null','none','<na>'}
def read(path):
    for enc in ('utf-8-sig','gb18030'):
        try:
            with open(path,encoding=enc,newline='') as f:
                header=next(csv.reader(f))
            if len(set(x.strip().casefold() for x in header))!=len(header):
                raise ValueError('Duplicate column headers: '+str(path))
            return pd.read_csv(path,dtype=str,encoding=enc,keep_default_na=False)
        except UnicodeDecodeError:
            continue
    raise ValueError('Cannot decode '+str(path))
def ids(values):
    def norm(v):
        t=str(v).strip()
        try:
            d=Decimal(t)
        except InvalidOperation:
            raise ValueError('Invalid ID; use the original CSV, not Excel-rounded values')
        if not d.is_finite() or d!=d.to_integral_value() or d<=0:
            raise ValueError('Missing/noninteger ID')
        return str(int(d))
    x=values.map(norm)
    if x.duplicated().any(): raise ValueError('Duplicate normalized IDs; no fuzzy matching allowed')
    return x
def column(df,n):
    m=[c for c in df if c.strip().casefold()==n.casefold()]
    if len(m)!=1: raise ValueError('Expected column '+n+'; found '+str(m))
    return m[0]
def history(v):
    if pd.isna(v) or str(v).strip().casefold() in MISSING: return None
    t=str(v).strip().casefold()
    try:
        d=Decimal(t)
        if d.is_finite() and d==d.to_integral_value(): return str(int(d))
    except InvalidOperation: pass
    return t
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--clinical',type=Path,default=CLINICAL)
    ap.add_argument('--sdc',type=Path,default=SDC)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--clinical-id',default='selected_id')
    ap.add_argument('--expected-count',type=int,default=7582)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'READY').unlink(missing_ok=True)
    c=read(a.clinical); s=read(a.sdc)
    ci=ids(c[column(c,a.clinical_id)]); si=ids(s[column(s,'subject_id')])
    if len(c)!=a.expected_count: raise ValueError(f'Expected {a.expected_count} clinical rows, got {len(c)}')
    roi=[column(s,f'ROI_{i:03d}') for i in range(1,157)]
    extras=[k for k in s if re.fullmatch(r'ROI_\d+',k.strip(),re.I) and k not in roi]
    if extras: raise ValueError('Unexpected ROI columns: '+str(extras))
    r=s[roi].apply(lambda x: pd.to_numeric(x.map(lambda v: np.nan if str(v).strip().casefold() in MISSING else v),errors='raise')).astype(float)
    if np.isinf(r.to_numpy()).any() or (r<0).any().any(): raise ValueError('Negative/infinite SDC values')
    per=pd.DataFrame(dict(id=si,mean_sdc=r.mean(axis=1,skipna=False),n_missing_roi=r.isna().sum(axis=1),n_zero_roi=r.eq(0).sum(axis=1))).set_index('id')
    m=per.reindex(ci)
    h=c[column(c,'H_STROKE')].map(history)
    # H_STROKE coding is preserved; never infer yes/no or replace blanks by zero.
    levels=set(h.dropna())
    if not levels or not any(levels<=x for x in ({'0','1'},{'1','2'},{'yes','no'},{'是','否'})):
        raise ValueError('Unsupported/ambiguous H_STROKE values; check codebook before recoding: '+str(levels))
    for old in [k for k in c if k.strip().casefold()=='mean_sdc']:
        if 'mean_sdc_previous' in c: raise ValueError('Existing previous mean_sdc column')
        c=c.rename(columns={old:'mean_sdc_previous'})
    c['mean_sdc']=m.mean_sdc.to_numpy()
    c.to_csv(a.out/'C3_clinical_7582_with_meanSDC_HSTROKE.csv',index=False,encoding='utf-8-sig')
    audit=pd.DataFrame({'id':ci,'h_stroke':h,'mean_sdc':m.mean_sdc.to_numpy(),'sdc_id_matched':ci.isin(per.index),
                        'n_missing_roi':m.n_missing_roi.to_numpy(),'n_zero_roi':m.n_zero_roi.to_numpy()})
    audit.to_csv(a.out/'matched_covariates.csv',index=False)
    per.reset_index().to_csv(a.out/'mean_SDC_4S156.csv',index=False)
    audit.loc[~audit.sdc_id_matched | audit.mean_sdc.isna() | audit.h_stroke.isna()].to_csv(a.out/'missing_covariates.csv',index=False)
    counts=dict(clinical_total=len(c),sdc_rows=len(s),id_matched=int(audit.sdc_id_matched.sum()),
                no_sdc_id=int((~audit.sdc_id_matched).sum()),incomplete_sdc_roi=int((audit.sdc_id_matched & audit.mean_sdc.isna()).sum()),
                mean_sdc_valid=int(audit.mean_sdc.notna().sum()),mean_sdc_zero=int(audit.mean_sdc.eq(0).sum()),
                mean_sdc_missing=int(audit.mean_sdc.isna().sum()),h_stroke_missing=int(h.isna().sum()),
                h_stroke_unique=int(h.nunique()))
    pd.DataFrame([counts]).to_csv(a.out/'matching_audit.csv',index=False)
    audit.mean_sdc.describe().to_csv(a.out/'mean_sdc_summary.csv')
    h.fillna('MISSING').value_counts().rename_axis('h_stroke_code').rename('n').to_csv(a.out/'H_STROKE_frequency.csv')
    print(pd.Series(counts).to_string());print(h.fillna('MISSING').value_counts());print(audit.mean_sdc.describe())
    if not audit.mean_sdc.notna().any(): raise ValueError('No valid matched SDC')
    (a.out/'READY').write_text('complete\n')
if __name__=='__main__': main()
