"""Lake Tilla pollen-count audit. Python standard library; source chronology retained."""
import argparse, json, hashlib, pathlib, urllib.request, statistics, math, collections
URL="https://api.neotomadb.org/v2.0/data/downloads/49261"
def audit(raw):
    site=json.loads(raw)["data"][0]["site"]
    coll=site["collectionunit"]; ds=coll["dataset"]
    assert ds["datasetid"]==49261 and site["sitename"]=="Lake Tilla"
    samples=ds["samples"]; rows=[]; taxon=set(); observations=0
    for s in samples:
        eligible=[d for d in s["datum"] if d["units"]=="NISP" and d["element"]=="pollen" and d["taxongroup"]=="Vascular plants"]
        if any(not isinstance(d["value"],(float,int)) or not math.isfinite(d["value"]) or d["value"]<0 for d in eligible): raise ValueError("Invalid pollen counts")
        total=sum(d["value"] for d in eligible)
        if total<=0: raise ValueError("No qualifying pollen")
        grass=sum(d["value"] for d in eligible if d["variablename"].strip().lower()=="poaceae")
        taxon.update(d["taxonid"] for d in eligible); observations+=len(eligible)
        ages={a["chronologyid"]:a["age"] for a in s["ages"] if a["agetype"]=="Calibrated radiocarbon years BP"}
        if set(ages)!={34680,34681} or not all(isinstance(a,(int,float)) and math.isfinite(a) and a>=0 for a in ages.values()):raise ValueError("Missing calibrated age model")
        rows.append({"ages":ages,"grass_pct":100*grass/total,"total":total})
    def summarize(model):
        periods=[("Late Holocene",0,4200),("Middle Holocene",4200,8200),("Early Holocene",8200,11700),("Late Pleistocene",11700,float("inf"))]
        out=[]
        for label,lo,hi in periods:
            x=[r["grass_pct"] for r in rows if lo<=r["ages"][model]<hi]
            out.append({"period":label,"samples":len(x),"median_poaceae_pct":round(statistics.median(x),3) if x else None,"min_pct":round(min(x),3) if x else None,"max_pct":round(max(x),3) if x else None})
        ages=[r["ages"][model] for r in rows]
        return {"chronology_id":model,"min_cal_bp":min(ages),"max_cal_bp":max(ages),"periods":out}
    return {"dataset_id":49261,"dataset_doi":ds["doi"][0],"source_url":URL,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"samples":len(rows),"pollen_count_entries":observations,"distinct_taxon_ids":len(taxon),"count_min":min(r["total"] for r in rows),"count_median":statistics.median(r["total"] for r in rows),"count_max":max(r["total"] for r in rows),"default_chronology_id":coll["defaultchronology"],"chronologies":[summarize(34680),summarize(34681)],"warning":"Poaceae percentage of qualifying vascular plant pollen counts, unweighted sample medians; pollen is a local proxy, not direct temperature, rainfall, forest cover or occupation. No new calibration or uncertainty propagation; alternate age-model comparison only."}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=pathlib.Path,default=pathlib.Path("neotoma49261.json"));p.add_argument("--output",type=pathlib.Path,default=pathlib.Path("pollen_audit.json"));a=p.parse_args()
    if not a.input.exists():
        with urllib.request.urlopen(URL,timeout=60) as r:a.input.write_bytes(r.read())
    d=audit(a.input.read_bytes());a.output.write_text(json.dumps(d,indent=2));print(json.dumps(d))

