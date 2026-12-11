"""Reproduce the pinned p3k14c V2.4 aggregate audit. Run with pandas installed."""
import argparse, hashlib, json, pathlib, urllib.request
import pandas as pd
URL="https://www.p3k14c.org/data/p3k14c_2022.06.csv"
SHA="5c92b7ae96959bc2924409cf66a8919aac955a4abac5545fad26f3fb209eca0c"
p=argparse.ArgumentParser()
p.add_argument("--input",type=pathlib.Path,default=pathlib.Path("p3k14c_2022.06.csv"))
p.add_argument("--output",type=pathlib.Path,default=pathlib.Path("nigeria_audit.json"))
a=p.parse_args()
if not a.input.exists(): urllib.request.urlretrieve(URL,a.input)
raw=a.input.read_bytes()
if hashlib.sha256(raw).hexdigest()!=SHA: raise SystemExit("Checksum differs from pinned release. Review source before proceeding.")
d=pd.read_csv(a.input,low_memory=False)
n=d[d.Country.astype(str).str.strip().str.lower().isin(["nigeria","ng","nga"])].copy()
v=n[(n.Age>=0)&(n.Error>0)]
bins=[-1,999,1999,4999,9999,14999,19999,49999,float("inf")]
labels=["0–999","1000–1999","2000–4999","5000–9999","10000–14999","15000–19999","20000–49999","50000+"]
result=dict(dataset="p3k14c 2022.06",sha256=SHA,bytes=len(raw),global_rows=len(d),nigeria_rows=len(n),valid_nonnegative_age_positive_error=len(v),missing_lab_ids=int(n.LabID.isna().sum()),duplicate_lab_id_rows=int(n.LabID.notna().sum()-n.LabID.nunique()),unique_nonmissing_site_ids=int(n.SiteID.nunique()),min_age=int(v.Age.min()),median_age=float(v.Age.median()),max_age=int(v.Age.max()),age_quantiles={str(k):float(x) for k,x in v.Age.quantile([.25,.75,.95]).items()},bins={str(k):int(x) for k,x in pd.cut(v.Age,bins=bins,labels=labels).value_counts(sort=False).items()},source_counts={str(k):int(x) for k,x in n.Source.value_counts(dropna=False).items()},material_counts={str(k):int(x) for k,x in n.Material.fillna("Missing").value_counts().items()})
assert sum(result["bins"].values())==len(v)
a.output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding="utf-8")
print(json.dumps(result,indent=2,ensure_ascii=False))

