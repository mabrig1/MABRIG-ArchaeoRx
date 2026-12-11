export function converge({catalog,empirical,paleo,bayes}){
 const domains=["chronology","morphology","literature","lithics","environment","geology"];
 const sources=new Set(catalog.sources.map(x=>x.id)), ids=new Set();
 if(sources.size!==catalog.sources.length)throw Error("Duplicate source ID");
 const groups=new Map(), sites=new Map();
 for(const c of catalog.claims){
  if(ids.has(c.id)||!sources.has(c.source_id)||!c.evidence_group||!c.site)throw Error("Invalid claim provenance");
  ids.add(c.id);
  const g=groups.get(c.evidence_group)||{site:c.site,claims:[],sources:new Set()};
  if(g.site!==c.site)throw Error("Evidence group spans sites");
  g.claims.push(c);g.sources.add(c.source_id);groups.set(c.evidence_group,g);
  if(!sites.has(c.site))sites.set(c.site,[]);
  sites.get(c.site).push(c);
 }
 if(empirical.sha256!==bayes.dataset_sha256||empirical.oldest_context.lab_id!==bayes.benchmark.lab_id)throw Error("Calibration source lineage mismatch");
 const rows=[...sites].map(([site,cs])=>{
  const fossil=cs.some(c=>c.type==="human_fossil"),dated=cs.some(c=>c.type==="human_fossil"&&c.chronology==="reported_numeric");
  const disputed=cs.some(c=>c.chronology==="disputed");
  const status={chronology:dated?"reported_numeric":disputed?"disputed":"not_recovered",morphology:cs.some(c=>c.type==="morphology")?"reported_only":"not_recovered",literature:"catalogued",lithics:cs.some(c=>c.type==="lithic")?"reported_only":"not_recovered",environment:cs.some(c=>c.type==="environment")?"reported_only":"not_recovered",geology:"not_recovered"};
  const covered=domains.filter(k=>["reported_numeric","reported_only","catalogued"].includes(status[k])).length;
  const candidate=site==="Iwo Eleru"&&dated;
  return {site,claim_count:cs.length,evidence_groups:[...new Set(cs.map(c=>c.evidence_group))],source_ids:[...new Set(cs.map(c=>c.source_id))],domain_status:status,documented_domains:covered,total_domains:domains.length,coverage_percent:Math.round(10000*covered/domains.length)/100,disputed,fossil_reported:fossil,decision:candidate?"published_benchmark":disputed?"chronology_dispute":fossil?"recover_original_dates":"insufficient_evidence",earlier_than_benchmark:"not_established",next_action:candidate?"Recover primary dating context and raw homologous landmarks.":disputed?"Recover original stratigraphy and numerical dates; compare competing typologies.":fossil?"Retrieve original skeletal and dating reports.":"Recover primary evidence."};
 });
 const duplicates=[...groups].filter(([,g])=>g.claims.length>1).map(([id,g])=>({group:id,site:g.site,claims:g.claims.map(c=>c.id),source_count:g.sources.size}));
 return {version:"2.8",method:"AECI pilot: categorical evidence matrix plus descriptive documentation coverage, not a weighted reliability index or probability.",domains,sites:rows,counts:{claims:ids.size,sources:sources.size,sites:sites.size,evidence_groups:groups.size,repeated_claims:ids.size-groups.size,disputed_sites:rows.filter(x=>x.disputed).length,numeric_fossil_sites:rows.filter(x=>x.decision==="published_benchmark").length,earlier_than_benchmark_established:0},shared_evidence:duplicates,dependency_edges:[{from:"V2.7 calibration",to:"V2.4 p3k14c",relation:"derived_from_same_input",sha256:empirical.sha256},{from:"IntCal20 scenario",to:"I-1753",relation:"same_sample"},{from:"SHCal20 scenario",to:"I-1753",relation:"same_sample"},{from:"I-1753",to:"IE-skeleton",relation:"associated_charcoal_not_direct_fossil_age"},{from:"Lake Tilla model 34680",to:"Neotoma 49261",relation:"same_pollen_samples"},{from:"Lake Tilla model 34681",to:"Neotoma 49261",relation:"same_pollen_samples"}],context:{radiocarbon_records:empirical.nigeria_rows,calibrated_charcoal_records:bayes.charcoal_rows,pollen_samples:paleo.samples,pollen_role:"regional environmental context only; not evidence of occupation at catalogue sites",calibration_role:"associated charcoal; not a second fossil or a direct fossil age"},warning:"Documentation coverage reflects this incomplete catalogue and does not measure archaeological potential, evidence quality, age, likelihood, or discovery probability. Missing is not absence. Grouping is curated and may miss dependencies; all interpretations require expert validation."};
}

