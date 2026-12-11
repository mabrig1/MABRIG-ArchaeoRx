import test from "node:test";
import assert from "node:assert/strict";
import worker from "../worker.mjs";
const get=p=>worker.fetch(new Request("https://example.org"+p));
const post=(p,csv)=>worker.fetch(new Request("https://example.org"+p,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({csv})}));
test("health and capability metadata",async()=>{assert.equal((await (await get("/api/health")).json()).version,"2.9");assert.equal((await (await get("/api/capabilities")).json()).external.length,3)});
test("seed evidence preserved",async()=>{const d=await (await get("/api/evidence")).json();assert.equal(d.records.length,6);assert.equal(d.fossil_records.length,1)});
test("research audit computes median and missing values",async()=>{const res=await post("/api/research-profile","c14age,c14std,lat\n100,20,7\n300,40,9\n,30,6");assert.equal(res.status,200);const d=await res.json();assert.equal(d.statistics[0].median,200);assert.equal(d.statistics[0].missing_or_invalid,1);assert.equal(d.statistics.length,2);assert.equal(d.sha256.length,64)});
test("malformed CSV rejected",async()=>assert.equal((await post("/api/research-profile","a,b\n1")).status,400));
test("Python computation not misrepresented",async()=>assert.equal((await post("/api/morphometry","x")).status,501));

test("verified empirical audit",async()=>{const d=await (await get("/api/empirical-audit")).json();assert.equal(d.nigeria_rows,456);assert.equal(Object.values(d.bins).reduce((s,n)=>s+n,0),456);assert.equal(d.oldest_context.lab_id,"I-1753")});


test("literature catalogue and disputed interpretations",async()=>{const d=await (await get("/api/literature?q=Ugwuele")).json();assert.equal(d.claims.length,2);assert.ok(d.claims.every(x=>x.chronology==="disputed"));assert.equal(new Set(d.claims.map(x=>x.evidence_group)).size,1)});
test("literature audit and evidence grouping",async()=>{const d=await (await get("/api/literature/audit")).json();assert.equal(d.claims,15);assert.equal(d.sources,9);assert.equal(d.sites,7);assert.equal(d.chronology_counts.reported_numeric,1)});

test("pollen proxy audit and age model sensitivity",async()=>{const d=await (await get("/api/paleoenvironment")).json();assert.equal(d.samples,89);assert.equal(d.pollen_count_entries,2582);assert.equal(d.chronologies.length,2);for(const c of d.chronologies)assert.equal(c.periods.reduce((s,x)=>s+x.samples,0),89);assert.deepEqual(d.chronologies[0].periods,d.chronologies[1].periods);assert.equal(d.grass_decline_percentage_points,21.076)});

test("radiocarbon calibration audit preserves evidence and model distinctions",async()=>{const d=await (await get("/api/bayesian-chronology")).json();assert.equal(d.charcoal_rows,294);assert.equal(d.excluded_rows,162);assert.equal(d.benchmark.lab_id,"I-1753");assert.equal(d.benchmark.scenarios.intcal20.median_cal_bp,13100);assert.equal(d.benchmark.scenarios.shcal20.median_cal_bp,13072);assert.equal(d.grid_check.intcal20_median_1yr,d.grid_check.intcal20_median_5yr);assert.match(d.warning,/No stratigraphic Bayesian sequence/)});

test("convergence audit preserves uncertainty and lineage",async()=>{const d=await (await get("/api/convergence")).json();assert.equal(d.counts.claims,15);assert.equal(d.counts.evidence_groups,10);assert.equal(d.counts.disputed_sites,4);assert.equal(d.counts.earlier_than_benchmark_established,0);assert.equal(d.sites.find(s=>s.site==="Iwo Eleru").documented_domains,5);assert.equal(d.dependency_edges.filter(x=>x.to==="I-1753").length,2)});

test("cross-language validation audit",async()=>{const d=await (await get("/api/validation")).json();assert.equal(d.numerical.status,"PASS");assert.equal(d.grouping.status,"PASS");assert.equal(d.numerical.calibration.intcal20.median_cal_bp,13100);assert.equal(d.grouping.counts.evidence_groups,10);assert.ok(d.blockers.includes("Rscript unavailable"))});
