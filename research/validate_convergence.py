"""Independent Python check of the fixed V2.8 evidence matrix."""
import json, argparse
from collections import defaultdict
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("research_dir",type=Path);a=p.parse_args()
def load(n):return json.loads((a.research_dir/n).read_text())
c=load("literature-v25.json");e=load("empirical-audit.json");b=load("chronology-v27.json");pa=load("paleoenvironment-v26.json");v=load("convergence-v28.json")
claims=c["claims"];sources={s["id"] for s in c["sources"]}
assert len({x["id"] for x in claims})==len(claims) and all(x["source_id"] in sources for x in claims)
groups=defaultdict(list);sites=defaultdict(list)
for x in claims:groups[x["evidence_group"]].append(x);sites[x["site"]].append(x)
assert all(len({x["site"] for x in cs})==1 for cs in groups.values())
assert e["sha256"]==b["dataset_sha256"] and e["oldest_context"]["lab_id"]==b["benchmark"]["lab_id"]
counts=dict(claims=len(claims),sources=len(sources),sites=len(sites),evidence_groups=len(groups),repeated_claims=len(claims)-len(groups),disputed_sites=sum(any(x["chronology"]=="disputed" for x in cs) for cs in sites.values()),numeric_fossil_sites=sum(any(x["type"]=="human_fossil" and x["chronology"]=="reported_numeric" for x in cs) for cs in sites.values()))
assert all(v["counts"][k]==n for k,n in counts.items())
coverage={site:1+int(any(x["type"]=="human_fossil" and x["chronology"]=="reported_numeric" for x in cs))+sum(k in {x["type"] for x in cs} for k in ("morphology","lithic","environment")) for site,cs in sites.items()}
assert coverage=={s["site"]:s["documented_domains"] for s in v["sites"]}
assert {k:sorted(x["id"] for x in cs) for k,cs in groups.items() if len(cs)>1}=={g["group"]:sorted(g["claims"]) for g in v["shared_evidence"]}
assert v["context"]["pollen_samples"]==pa["samples"]
print(json.dumps({"counts":counts,"coverage":coverage,"shared_groups":sum(len(cs)>1 for cs in groups.values()),"status":"PASS"},indent=2))
