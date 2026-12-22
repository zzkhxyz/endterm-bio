"use client";

import {useState,useEffect} from "react";
import type {ResultData, DoseRow, Power, Comparison} from "../lib/model";

const num = (v:number) => v.toFixed(3);
const prob = (p:number) => p < .001 ? p.toExponential(2) : p.toFixed(4);
const tips = (v:number[]) => v.length ? v.map(num).join(", ") : "None";
const measures = [
  ["psi","Interaction ψ",0],
  ["lrt_fixed_sigma_p","Fixed σ · p",.05],
  ["lrt_mle_sigma_p","Estimated σ · p",.05],
  ["delta_aicc_mle","ΔAICc",0],
] as const;

export function DoseSweepChart({r}:{r:ResultData}) {
  const [law,setLaw]=useState<"logistic"|"gompertz">("logistic");
  const [alpha,setAlpha]=useState(r.fixed_assumptions.combo_a_dose_ratio);
  const data=r.dose_sweep[law];
  const rows=data.rows.filter(d=>d.alpha>=.4 && d.alpha<=1);
  const point=rows.find(d=>Math.abs(d.alpha-alpha)<1e-6) ?? rows[0];
  return <div className="chart-card dose">
    <div className="card-top"><h3>Exposure and interaction</h3>
      <label className="select-wrap">Growth law<select value={law} onChange={e=>setLaw(e.target.value==="logistic"?"logistic":"gompertz")}>
        <option value="logistic">Logistic</option><option value="gompertz">Gompertz</option></select></label></div>
    <p>α scales BYL719 exposure in the combination relative to its single-agent arm. Each marker represents a joint refit.</p>
    <label className="dose-control">Exposure ratio α <strong>{point.alpha.toFixed(2)}</strong>
      <input type="range" min=".4" max="1" step=".05" value={alpha} onChange={e=>setAlpha(+e.target.value)} /></label>
    <div className="mini-grid" aria-live="polite">{measures.map(([key,name,limit])=>{
      const p=key.endsWith("_p");
      const transform=(v:number)=>p?-Math.log10(Math.max(v,1e-100)):v;
      const vals=rows.map(d=>transform(d[key]));
      const low=Math.min(0,...vals), high=Math.max(.1,transform(limit),...vals);
      const x=(d:DoseRow)=>18+(d.alpha-.4)/.6*254;
      const y=(v:number)=>12+91*(high-transform(v))/(high-low);
      return <div className="spark" key={key}><span>{name}</span><strong>{p?prob(point[key]):num(point[key])}</strong>
        <svg viewBox="0 0 290 130" role="img" aria-label={name+" at exposure "+point.alpha+" is "+point[key]}>
          <path stroke="currentColor" opacity=".45" strokeDasharray="4 3" d={"M18 "+y(limit)+" H272"}/>
          <path stroke="currentColor" opacity=".4" d={"M"+x(point)+" 7 V108"}/>
          <polyline fill="none" stroke="var(--accent)" strokeWidth="2.5" points={rows.map(d=>x(d)+","+y(d[key])).join(" ")}/>
          <circle cx={x(point)} cy={y(point[key])} r="5" fill="var(--accent)" stroke="var(--surface)" strokeWidth="1.5"/>
          <g fill="currentColor" fontSize="11">{[rows[0],rows[4],rows[8],rows[12]].map(d=><text key={d.alpha} x={x(d)} y="124" textAnchor="middle">{d.alpha.toFixed(1)}</text>)}</g>
        </svg></div>})}</div>
    <p>Profile interval [{num(point.ci_low)}, {num(point.ci_high)}]. {point.profile_at_bound.some(Boolean) ? "At least one endpoint reaches a parameter bound." : ""}</p>
    <p className="chart-footnote">P curves show −log₁₀(p). Dashed lines mark p = 0.05 or zero. ΔAICc = null minus full. Positive values favor a free interaction of either sign.</p>
    <div className="sweep-tips"><strong>Crossings α* including stress tests (0.30 to 1.20)</strong>
      <p>Fixed σ · {tips(data.tipping_points.lrt_fixed_sigma_p)} | Estimated σ · {tips(data.tipping_points.lrt_mle_sigma_p)} | ΔAICc · {tips(data.tipping_points.delta_aicc_mle)}</p></div>
    <p className="chart-footnote">A negative ψ indicates a shortfall relative to Bliss. Rat exposure data motivate the range. Exposure in these PDX mice was unmeasured.</p>
  </div>;
}

function RefinedCell({cell}:{cell:NonNullable<Power["fpr_high_precision"]>}) {
  const n=cell.completed, c=cell.counts;
  return <div className="plain-note"><strong>Refined null cell</strong>BRCA-29 design, 29 lines, 1 mouse per arm, true ψ = 0: {n} simulated experiments, which include the {cell.includes_original} above. Rejections: fixed σ {c.fixed}/{n} ({(100*c.fixed/n).toFixed(1)}%), estimated σ {c.mle}/{n} ({(100*c.mle/n).toFixed(1)}%), F {c.f}/{n} ({(100*c.f/n).toFixed(1)}%), empirical Bliss {c.empirical}/{n} ({(100*c.empirical/n).toFixed(1)}%). The 20-trial row above is superseded for this cell. The Bliss rate measures disagreement with the mechanistic null and is not a calibrated false-positive rate.</div>;
}

function PowerTable({power}:{power:Power}) {
  const levels=[...new Set(power.rows.map(d=>d.psi_true))];
  const [level,setLevel]=useState(0);
  return <><label className="select-wrap">True ψ<select value={level} onChange={e=>setLevel(+e.target.value)}>
    {levels.map(v=><option key={v} value={v}>{num(v)}</option>)}</select></label>
    <p>{level===0?"False-positive rate":"Rejection probability"} under the BRCA-29 design. Each cell uses up to {power.requested_per_cell} simulated experiments. Rates are exploratory.</p>
    <div className="table-scroll"><table><thead><tr>{["Lines","Mice/arm","Fixed σ","MLE σ","F","Bliss","Valid"].map(v=><th key={v}>{v}</th>)}</tr></thead>
    <tbody>{power.rows.filter(d=>d.psi_true===level).map(d=><tr key={d.M+"-"+d.n}>{[d.M,d.n,...[d.fixed,d.mle,d.f,d.empirical].map(v=>Math.round(v*100)+"%"),d.completed].map((v,i)=><td key={i}>{v}</td>)}</tr>)}</tbody></table></div>
    {level===0&&power.fpr_high_precision&&<RefinedCell cell={power.fpr_high_precision}/>}
    <p className="chart-footnote">The simulated errors are independent and Gaussian. The fitted residuals are strongly autocorrelated, so these rates do not calibrate the tests on the real data.</p></>;
}

export default function ValidationPanel({r,comparison}:{r:ResultData;comparison:Comparison[]}) {
  const [tab,setTab]=useState(0);
  const [power,setPower]=useState(r.power_analysis);
  const [failed,setFailed]=useState(false);
  useEffect(()=>{
    if(tab!==2||power||failed)return;
    const controller=new AbortController();
    fetch("/data/cohorts/brca29.json",{signal:controller.signal})
      .then(response=>response.json()).then(data=>{if(!data.power_analysis)throw Error();setPower(data.power_analysis)})
      .catch(()=>{if(!controller.signal.aborted)setFailed(true)});
    return ()=>controller.abort();
  },[tab,power,failed]);
  const base=r.baseline_comparison,diag=r.residual_diagnostics;
  const cv=r.cv_metrics;
  return <div className="chart-card diagnostics">
    <div className="tab-list">{["Identifiability & residuals","LOLO & CV","Power & FPR","Bliss & mRECIST","Compare cohorts"].map((label,i)=>
      <button key={i} type="button" aria-pressed={tab===i} onClick={()=>setTab(i)}>{label}</button>)}</div>
    {tab===0 && <><h3>Growth and residual dependence</h3>
      <p>Median lag-1 correlation {num(diag.lag1.median)} · median Durbin-Watson {num(diag.durbin_watson.median)} · condition number {r.jacobian_uncertainty.condition_jtj.toExponential(2)}.</p>
      <div className="table-scroll"><table><thead><tr><th>Capacity</th><th>ψ</th><th>AICc</th><th>BIC</th><th>Log RMSE</th></tr></thead><tbody>
      {Object.entries(r.identifiability_diagnostics.structures).map(([name,s])=><tr key={name}><th>{name.replaceAll("_"," ")}</th><td>{num(s.psi)}</td><td>{num(s.aicc)}</td><td>{num(s.bic)}</td><td>{num(s.rmse_log)}</td></tr>)}</tbody></table></div>
      <p>Wider K bounds give ψ = {num(r.identifiability_diagnostics.wide_K.effects.psi)}. The trajectory bootstrap reached the lower bound in {r.bootstrap_uncertainty.lower_percent.toFixed(1)}% of refits.</p></>}
    {tab===1 && <><h3>Which lines change the estimate?</h3><p>Largest changes after excluding one line at a time</p>
      {r.lolo_influence.top3.map(d=><p key={d.line}><strong>{d.line}</strong> · Δψ {num(d.delta_psi)} · refit p {prob(d.p_mle)}</p>)}
      <p>Forecast log RMSE, free ψ vs Bliss. Lower is better.</p><p>Late observations · {num(cv.temporal.free.rmse_log)} vs {num(cv.temporal.null.rmse_log)}</p>
      <p>Held-out lines, combination arm · {num(cv.cohort.free.rmse_log)} vs {num(cv.cohort.null.rmse_log)}</p></>}
    {tab===2 && (power?<PowerTable power={power}/>:failed?<button type="button" onClick={()=>setFailed(false)}>Retry BRCA-29 power data</button>:<p>Loading BRCA-29 design…</p>)}
    {tab===3 && <><h3>Empirical checks</h3>{(["exact","interpolated"] as const).map(s=><div key={s}><p><strong>{s==="exact"?"Shared observation days":"Interpolated overlap"} · {base[s].n} lines</strong></p>
      {(["common_day","norm_auc"] as const).map(w=><p key={w}>{w==="common_day"?"Endpoint":"Normalized log AUC"} · {(["Bliss","HSA"] as const).map(k=>k+" positive "+base[s][w][k].positive+" (q "+num(base[s][w][k].q_bh)+")").join(" · ")}</p>)}</div>)}
      <p>Combination mRECIST · {["CR","PR","SD","PD","NE"].map(k=>k+" "+(base.mrecist["A+B"][k]??0)).join(" · ")}</p>
      <p>Only one dose per arm was tested. Loewe additivity needs dose-response curves.</p></>}
    {tab===4 && <><h3>Logistic comparison</h3><div className="table-scroll"><table><thead><tr><th>Cohort</th><th>ψ at 0.6</th><th>ψ at 1.0</th><th>p MLE</th><th>Log RMSE</th></tr></thead><tbody>
      {comparison.map(row=><tr key={row.tag}><th>{row.label}</th><td>{num(row.psi)}</td><td>{num(row.equal)}</td><td>{prob(row.p_mle)}</td><td>{num(row.rmse)}</td></tr>)}</tbody></table></div>
      <p>BRCA-10 is a subset of BRCA-29. GC-23 is a different tumor type from the same screening study.</p></>}
  </div>;
}
