"""ArchaeoRx v0.1 research engine. No synthetic inputs are silently generated."""
import csv, io, hashlib, re, math
import numpy as np
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from urllib.parse import urlparse

EVIDENCE_FIELDS='id,site,region,evidence_type,age_younger_bp,age_older_bp,dating_method,age_interpretation,source_url,source_locator,status'.split(',')
TYPES={'human_fossil','lithic','occupation_context','environment'}
def rows(raw, required):
    r=csv.DictReader(io.StringIO(raw.lstrip('\ufeff')))
    if not r.fieldnames or len(set(r.fieldnames)) != len(r.fieldnames) or not set(required).issubset(r.fieldnames):
        raise ValueError('Missing or duplicate columns. Required: '+', '.join(required))
    data=list(r)
    if not data or len(data)>20000 or any(None in x or any(v is None for v in x.values()) for x in data): raise ValueError('Empty, malformed or oversized CSV.')
    return data

def provenance(raw): return hashlib.sha256(raw.encode()).hexdigest()
def source_ok(s):
    u=urlparse(s); return u.scheme in ('http','https') and bool(u.netloc)
def number(s):
    v=float(s)
    if not math.isfinite(v): raise ValueError('Non-finite value.')
    return v

def chronology(raw):
    records=rows(raw,EVIDENCE_FIELDS); ids=set(); dated=[]; undated=[]
    for r in records:
        if not r['id'] or r['id'] in ids: raise ValueError('Record IDs must be unique and nonempty.')
        ids.add(r['id'])
        if r['evidence_type'] not in TYPES or not source_ok(r['source_url']) or not all(r[k].strip() for k in ['site','region','dating_method','age_interpretation','source_locator','status']): raise ValueError('Invalid type or missing provenance: '+r['id'])
        if bool(r['age_younger_bp']) != bool(r['age_older_bp']): raise ValueError('Both age bounds or neither are required.')
        if r['age_younger_bp']:
            a,b=map(number,[r['age_younger_bp'],r['age_older_bp']])
            if not 0<=a<=b: raise ValueError('Invalid age range: '+r['id'])
            dated.append(dict(r,younger=a,older=b))
        else: undated.append(r)
    fossil=sorted([r for r in dated if r['evidence_type']=='human_fossil'],key=lambda r:r['younger'],reverse=True)
    return {'sha256':provenance(raw),'records':records,'dated':dated,'undated':undated,'fossil_records':fossil,'oldest_candidate_by_younger_bound':fossil[0] if fossil else None,'warning':'Ranking only among supplied dated fossil records; not a first human claim, probability, or independent confirmation. Overlapping ranges may be indeterminate. Ages must be made comparable by an expert. Source status in uploads is user asserted.'}

def normalize(x):
    y=x-x.mean(axis=0); size=np.linalg.norm(y)
    if size<=1e-12 or np.linalg.matrix_rank(y)<2: raise ValueError('Degenerate landmark configuration.')
    return y/size,float(size)
def align(x,y):
    u,_,vt=np.linalg.svd(x.T@y); d=np.eye(3); d[-1,-1]=np.linalg.det(u@vt); return x@u@d@vt

def gpa(shapes,tol=1e-8,max_iter=200):
    z=np.array([normalize(x)[0] for x in shapes]); mean=z[0]
    for i in range(max_iter):
        aligned=np.array([align(x,mean) for x in z]); new,_=normalize(aligned.mean(axis=0)); new=align(new,mean)
        delta=np.linalg.norm(new-mean); mean=new
        if delta<tol: return np.array([align(x,mean) for x in z]),mean,i+1
    raise ValueError('GPA did not converge.')

def morphometry(raw):
    r=rows(raw,['specimen_id','group','role','landmark_id','x','y','z','source_url','protocol_id','data_kind']); specimens={}; protocol=set(); kinds=set()
    for x in r:
        if not source_ok(x['source_url']) or x['role'] not in ('reference','target') or x['data_kind'] not in ('empirical','synthetic'): raise ValueError('Invalid source, role or data kind.')
        if not all(x[k].strip() for k in ['specimen_id','group','landmark_id','protocol_id']): raise ValueError('Missing landmark metadata.')
        protocol.add(x['protocol_id']); kinds.add(x['data_kind']); key=x['specimen_id']; meta=(x['group'],x['role'],x['source_url']); item=specimens.setdefault(key,{'meta':meta,'points':{}})
        if item['meta']!=meta or x['landmark_id'] in item['points']: raise ValueError('Inconsistent metadata or duplicate landmark.')
        item['points'][x['landmark_id']]=[number(x[c]) for c in 'xyz']
    if len(protocol)!=1 or len(kinds)!=1: raise ValueError('Do not mix protocols or empirical and synthetic data.')
    keys=list(specimens); landmarks=sorted(specimens[keys[0]]['points']);
    if len(landmarks)<4 or any(sorted(x['points'])!=landmarks for x in specimens.values()): raise ValueError('At least four matching complete homologous landmarks required for all specimens.')
    ref=[k for k in keys if specimens[k]['meta'][1]=='reference']; targets=[k for k in keys if k not in ref]
    if len(ref)<4 or not targets: raise ValueError('Need at least four reference specimens and one held-out target.')
    def coords(k):return np.array([specimens[k]['points'][l] for l in landmarks])
    ar,mean,it=gpa([coords(k) for k in ref]); x=ar.reshape(len(ref),-1)
    if np.linalg.norm(x-x.mean(0))<1e-10: raise ValueError('No meaningful reference shape variation.')
    p=PCA(n_components=min(5,len(ref)-1,x.shape[1])); pcs=p.fit_transform(x); out=[]
    for j,k in enumerate(ref): out.append({'id':k,'role':'reference','group':specimens[k]['meta'][0],'centroid_size':normalize(coords(k))[1],'pcs':pcs[j].tolist()})
    for k in targets:
        z,size=normalize(coords(k)); a=align(z,mean).reshape(1,-1); d=np.linalg.norm(x-a,axis=1); order=np.argsort(d)[:5]
        out.append({'id':k,'role':'target','group':specimens[k]['meta'][0],'centroid_size':size,'pcs':p.transform(a)[0].tolist(),'nearest_reference_shapes':[{'id':ref[j],'distance':float(d[j])} for j in order]})
    return {'sha256':provenance(raw),'data_kind':next(iter(kinds)),'protocol':next(iter(protocol)),'reference_count':len(ref),'target_count':len(targets),'landmark_count':len(landmarks),'gpa_iterations':it,'variance_explained':p.explained_variance_ratio_.tolist(),'specimens':out,'warning':'Reference-only GPA and PCA; target projection is descriptive, not evidence of ancestry, admixture or species identity. Verify homology, scale, reconstruction and source permissions independently.'}

FEATURES=['elevation_m','slope_deg','water_distance_km','paleo_temp_c','paleo_precip_mm']
def spatial(raw):
    r=rows(raw,['record_id','region_id','label','source_url','data_kind']+FEATURES)
    if len(r)<30 or len({x['record_id'] for x in r})!=len(r): raise ValueError('Require at least 30 distinct records.')
    if any(not source_ok(x['source_url']) or x['label'] not in ('presence','background') or not x['region_id'].strip() for x in r): raise ValueError('Need source, region, and presence/background label.')
    kinds={x['data_kind'] for x in r}
    if len(kinds)!=1 or not kinds<= {'empirical','synthetic'}: raise ValueError('Use a single declared data kind.')
    X=np.array([[number(x[c]) for c in FEATURES] for x in r]); y=np.array([int(x['label']=='presence') for x in r]); groups=np.array([x['region_id'] for x in r]); n=len(set(groups))
    if n<3 or min(np.bincount(y,minlength=2))<10: raise ValueError('Need at least 3 regional groups and 10 records of each label.')
    results=[]; models={'Logistic baseline':lambda:make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000)),'Random forest':lambda:RandomForestClassifier(n_estimators=200,min_samples_leaf=3,random_state=42,n_jobs=1)}
    for name,build in models.items():
        folds=[]; pooled=np.zeros(len(y))
        for tr,te in GroupKFold(n_splits=min(5,n)).split(X,y,groups):
            if len(set(y[tr]))<2 or len(set(y[te]))<2: raise ValueError('Every held-out fold and training set must contain both labels; revise survey sampling.')
            m=build();m.fit(X[tr],y[tr]);p=m.predict_proba(X[te])[:,1];pooled[te]=p
            folds.append({'held_out_regions':sorted(set(groups[te])),'n':len(te),'roc_auc':float(roc_auc_score(y[te],p)),'average_precision':float(average_precision_score(y[te],p))})
        results.append({'model':name,'mean_fold_auc':float(np.mean([f['roc_auc'] for f in folds])),'mean_fold_ap':float(np.mean([f['average_precision'] for f in folds])),'folds':folds})
    return {'sha256':provenance(raw),'data_kind':next(iter(kinds)),'n':len(r),'groups':n,'presence_count':int(y.sum()),'models':results,'warning':'Presence versus sampled background discrimination only; not calibrated discovery probability. Region groups must be genuinely spatially independent. No site coordinates or excavation targets are produced.'}
