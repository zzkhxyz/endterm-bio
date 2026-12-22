"use client";

import { useMemo, useState } from "react";
import { line, scaleLinear, interpolateRdBu } from "d3";
import overview from "../public/data/results_summary.json";
import ValidationPanel, { DoseSweepChart } from "./validation-panel";
import ModelExplorer from "./model-explorer";
import { Arm, Point, ResultData, simulate } from "../lib/model";

const arms: Arm[] = ["control", "A", "B", "A+B"];
const armNames: Record<Arm, string> = { control: "Untreated", A: "BYL719", B: "LJM716", "A+B": "Combination" };
const format = (n: number, digits = 2) => Number(n).toFixed(digits);

function SectionHeading({ label, title, children }: { label: string; title: string; children: React.ReactNode }) {
  return <div className="section-heading"><span className="eyebrow">{label}</span><h2>{title}</h2><p>{children}</p></div>;
}

function SimpleNote({ children }: { children: React.ReactNode }) {
  return <p className="plain-note"><strong>In plain language</strong> {children}</p>;
}

function Legend({ colors, active, onToggle }: { colors: ResultData["treatment_colors"]; active?: Arm[]; onToggle?: (arm: Arm) => void }) {
  return <div className="legend" aria-label="Treatment groups">{arms.map((arm) => <button
    type="button" key={arm} className={`legend-item ${active && !active.includes(arm) ? "muted" : ""}`}
    onClick={() => onToggle?.(arm)} aria-pressed={active?.includes(arm) ?? true}
    disabled={!onToggle}>
    <span className="legend-dot" style={{ background: colors[arm] }} />{armNames[arm]}
  </button>)}</div>;
}

function TumorChart({ points, colors, active, showObserved = true, showPredicted = true, compact = false }: {
  points: Point[]; colors: ResultData["treatment_colors"]; active: Arm[];
  showObserved?: boolean; showPredicted?: boolean; compact?: boolean;
}) {
  const width = 760, height = compact ? 295 : 355;
  const left = 52, right = 16, top = 18, bottom = 42;
  const filtered = points.filter((p) => active.includes(p.treatment));
  const xMax = Math.max(1, ...filtered.map((p) => p.day));
  const yMax = Math.max(1, ...filtered.map((p) => Math.max(p.observed_mm3, p.predicted_mm3))) * 1.08;
  const x = scaleLinear().domain([0, xMax]).range([left, width - right]);
  const y = scaleLinear().domain([0, yMax]).range([height - bottom, top]);
  const path = line<Point>().x((p) => x(p.day)).y((p) => y(p.predicted_mm3));
  return <svg className="chart-svg" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="Tumor volume over time for selected PDX line">
    {[0, .25, .5, .75, 1].map((fraction) => <g key={fraction}>
      <line x1={left} x2={width - right} y1={y(yMax * fraction)} y2={y(yMax * fraction)} className="grid-line" />
      <text x={left - 10} y={y(yMax * fraction) + 4} textAnchor="end" className="axis-text">{Math.round(yMax * fraction)}</text>
    </g>)}
    {[0, .25, .5, .75, 1].map((fraction) => <text key={fraction} x={x(xMax * fraction)} y={height - 16} textAnchor="middle" className="axis-text">{Math.round(xMax * fraction)}</text>)}
    {arms.filter((arm) => active.includes(arm)).map((arm) => {
      const series = filtered.filter((p) => p.treatment === arm).sort((a, b) => a.day - b.day);
      return <g key={arm}>
        {showPredicted && <path d={path(series) ?? ""} fill="none" stroke={colors[arm]} strokeWidth="2.7" strokeLinecap="round" />}
        {showObserved && series.map((p, index) => <circle key={index} cx={x(p.day)} cy={y(p.observed_mm3)} r="3.3" fill={colors[arm]} stroke="var(--surface)" strokeWidth="1" />)}
      </g>;
    })}
    <text x={width / 2} y={height - 1} textAnchor="middle" className="axis-label">Days after baseline</text>
    <text transform={`translate(13 ${height / 2}) rotate(-90)`} textAnchor="middle" className="axis-label">Tumor volume · mm³</text>
  </svg>;
}

function ResidualChart({ points, colors, sigma }: { points: Point[]; colors: ResultData["treatment_colors"]; sigma: number }) {
  const width = 760, height = 270, left = 52, right = 16, top = 20, bottom = 42;
  const xMax = Math.max(1, ...points.map((p) => p.day));
  const residuals = points.map((p) => p.weighted_log_residual * sigma);
  const bound = Math.max(0.5, ...residuals.map(Math.abs)) * 1.08;
  const x = scaleLinear().domain([0, xMax]).range([left, width - right]);
  const y = scaleLinear().domain([-bound, bound]).range([height - bottom, top]);
  return <svg className="chart-svg" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="Log-volume model residuals against time">
    {[-1, -.5, 0, .5, 1].map((fraction) => <g key={fraction}>
      <line x1={left} x2={width - right} y1={y(bound * fraction)} y2={y(bound * fraction)} className={fraction === 0 ? "zero-line" : "grid-line"} />
      <text x={left - 10} y={y(bound * fraction) + 4} textAnchor="end" className="axis-text">{format(bound * fraction, 1)}</text>
    </g>)}
    {points.map((p, i) => <circle key={i} cx={x(p.day)} cy={y(residuals[i])} r="2.5" fill={colors[p.treatment]} fillOpacity=".7" />)}
    <text x={width / 2} y={height - 1} textAnchor="middle" className="axis-label">Days after baseline</text>
    <text transform={`translate(13 ${height / 2}) rotate(-90)`} textAnchor="middle" className="axis-label">Log residual</text>
  </svg>;
}

function CorrelationChart({ results }: { results: ResultData }) {
  const matrix = results.jacobian_uncertainty.correlation_matrix;
  const names = Object.keys(results.parameters);
  const cell = 17, offset = 28, size = offset + matrix.length * cell + 4;
  return <div className="heatmap-wrap"><svg viewBox={`0 0 ${size} ${size}`} className="heatmap-svg" role="img" aria-label="Full fitted-parameter correlation heatmap">
    {matrix.map((row, i) => row.map((value, j) => <rect key={`${i}-${j}`} x={offset + j * cell} y={offset + i * cell} width={cell - 1} height={cell - 1} fill={interpolateRdBu((1 - value) / 2)} aria-label={`${names[i]} and ${names[j]} correlation ${format(value, 2)}`} />))}
    <text x={0} y={offset + results.n_lines * cell} className="heatmap-label">r</text>
    <text x={0} y={offset + 2 * results.n_lines * cell} className="heatmap-label">K</text>
    <text x={offset + 2 * results.n_lines * cell} y={18} className="heatmap-label">e, ψ</text>
  </svg></div>;
}

function Simulator({ results, lineId }: { results: ResultData; lineId: string }) {
  const [a, setA] = useState(results.summary.e_a);
  const [b, setB] = useState(results.summary.e_b);
  const [psi, setPsi] = useState(results.summary.psi_point);
  const baseline = results.trajectories.find((p) => p.pdx_id === lineId && p.treatment === "control" && p.day === 0)?.observed_mm3 ?? 0;
  const horizon = Math.ceil(Math.max(...results.trajectories.filter((p) => p.pdx_id === lineId).map((p) => p.day)));
  const r = results.parameters[`r_${lineId}`];
  const capacity = results.parameters[`K1000_${lineId}`] * 1000;
  const simulations = useMemo(() => Object.fromEntries(arms.map((arm) => [arm, simulate(baseline, r, capacity, { a, b, psi }, results.fixed_assumptions, arm, horizon)])) as Record<Arm, { day: number; volume: number }[]>, [baseline, r, capacity, a, b, psi, results.fixed_assumptions, horizon]);
  const width = 760, height = 330, left = 52, right = 16, top = 18, bottom = 40;
  const yMax = Math.max(...arms.flatMap((arm) => simulations[arm].map((p) => p.volume))) * 1.08;
  const x = scaleLinear().domain([0, horizon]).range([left, width - right]);
  const y = scaleLinear().domain([0, yMax]).range([height - bottom, top]);
  const plot = line<{ day: number; volume: number }>().x((p) => x(p.day)).y((p) => y(p.volume));
  const doseA = (results.fixed_assumptions.combo_a_dose_ratio * a / (1 - a)) / (1 + results.fixed_assumptions.combo_a_dose_ratio * a / (1 - a));
  const bliss = doseA + b - doseA * b;
  const combo = Math.max(0,Math.min(1,bliss + psi * doseA * b));
  return <div className="sim-grid">
    <div className="sim-controls">
      <div className="sim-readout"><span>Try a different interaction</span><strong>ψ {format(psi, 1)}</strong></div>
      {([
        { id: "a", label: "BYL719 effect", value: a, setter: setA, min: 0.01, max: .3, step: .005 },
        { id: "b", label: "LJM716 effect", value: b, setter: setB, min: 0.005, max: .3, step: .005 },
        { id: "psi", label: "Interaction ψ", value: psi, setter: setPsi, min: -1, max: 50, step: .5 },
      ]).map((control) => <label className="slider-control" key={control.id}>
        <span>{control.label}<b>{format(control.value, control.id === "psi" ? 1 : 3)}</b></span>
        <input type="range" min={control.min} max={control.max} step={control.step} value={control.value} onChange={(event) => control.setter(Number(event.target.value))} />
      </label>)}
      <button type="button" className="text-button" onClick={() => { setA(results.summary.e_a); setB(results.summary.e_b); setPsi(results.summary.psi_point); }}>Reset to fitted values ↗</button>
      <div className="sim-equation"><span>Bliss expectation</span><strong>{format(bliss, 3)}</strong><span>With interaction</span><strong>{format(combo, 3)}</strong></div>
    </div>
    <div className="sim-plot"><svg className="chart-svg" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="Browser-calculated ODE tumor trajectories with adjustable drug effects">
      {[0, .25, .5, .75, 1].map((f) => <g key={f}><line x1={left} x2={width - right} y1={y(f * yMax)} y2={y(f * yMax)} className="grid-line" /><text x={left - 10} y={y(f * yMax) + 4} textAnchor="end" className="axis-text">{Math.round(f * yMax)}</text></g>)}
      {arms.map((arm) => <path key={arm} d={plot(simulations[arm]) ?? ""} fill="none" stroke={results.treatment_colors[arm]} strokeWidth="3.2" strokeLinecap="round" />)}
      <text x={width / 2} y={height - 1} textAnchor="middle" className="axis-label">Days after baseline · browser RK4</text>
    </svg><Legend colors={results.treatment_colors} /></div>
  </div>;
}

function ForecastCheck({ results }: { results: ResultData }) {
  const { metrics: m, cv_metrics: cv, baseline_comparison: base } = results;
  const exact = base.exact, bliss = exact.common_day.Bliss.positive;
  const worse = cv.temporal.free.rmse_log > cv.temporal.null.rmse_log || cv.cohort.free.rmse_log > cv.cohort.null.rmse_log;
  const prob = (p: number) => p < .001 ? p.toExponential(2) : p.toFixed(4);
  return <div className="forecast-check">
    <h3>In-sample fit versus forecast</h3>
    <div className="table-scroll"><table><thead><tr><th>Check</th><th>Free ψ</th><th>Bliss (ψ = 0)</th></tr></thead><tbody>
      <tr><th>In-sample p, estimated σ</th><td colSpan={2}>{prob(m.lrt_mle_sigma_p)}</td></tr>
      <tr><th>ΔAICc · ΔBIC (null minus full)</th><td colSpan={2}>{format(m.delta_aicc_mle, 2)} · {format(m.delta_bic_mle, 2)}</td></tr>
      <tr><th>Forecast log RMSE, late observations</th><td>{format(cv.temporal.free.rmse_log, 3)}</td><td>{format(cv.temporal.null.rmse_log, 3)}</td></tr>
      <tr><th>Forecast log RMSE, held-out lines</th><td>{format(cv.cohort.free.rmse_log, 3)}</td><td>{format(cv.cohort.null.rmse_log, 3)}</td></tr>
      <tr><th>Lines with positive empirical Bliss excess, shared day</th><td colSpan={2}>{bliss} of {exact.n}</td></tr>
    </tbody></table></div>
    <p className="chart-footnote">{worse
      ? "In at least one split the free-ψ model forecasts worse than the Bliss null, even though the in-sample test favors it. Statistical significance here describes fit to the data already used, not predictive value."
      : "The free-ψ model forecasts slightly better than the Bliss null in both splits, but the differences are small."} Lower RMSE is better. Positive ΔAICc or ΔBIC favors a free interaction, and the two criteria can disagree.</p>
  </div>;
}

export default function Dashboard({ results }: { results: ResultData }) {
  const lines = [...new Set(results.trajectories.map((p) => p.pdx_id))];
  const [lineId, setLineId] = useState(lines[0]);
  const [matrix,setMatrix]=useState(false);
  const [active, setActive] = useState<Arm[]>(arms);
  const selectedPoints = results.trajectories.filter((p) => p.pdx_id === lineId);
  const toggleArm = (arm: Arm) => setActive((current) => current.includes(arm) ? (current.length === 1 ? current : current.filter((item) => item !== arm)) : arms.filter((item) => item === arm || current.includes(item)));
  const { summary, dose_assumption_sensitivity: dose, metrics } = results;
  return <>
    <div>
      <section className="section intro" id="pdx"><div className="content"><SectionHeading label="The experiment" title="A patient’s tumor, studied in a mouse.">Patient-derived xenografts, or PDXs, let researchers compare treatments in tumors grown from human tissue. Here, each PDX line contributes four treatment groups.</SectionHeading><div className="pdx-diagram"><div className="diagram-origin"><span className="diagram-symbol">✳</span><strong>Patient tumor</strong><small>tissue sample</small></div><div className="diagram-link" aria-hidden="true" /><div className="diagram-origin"><span className="diagram-symbol">◌</span><strong>PDX line</strong><small>grown in mice</small></div><div className="diagram-link" aria-hidden="true" /><div className="diagram-arms">{arms.map((arm) => <div key={arm} style={{ borderColor: results.treatment_colors[arm] }}><span style={{ background: results.treatment_colors[arm] }} />{armNames[arm]}</div>)}</div></div><SimpleNote>One mouse receives each treatment for each line. That is enough to compare trajectories, but it gives no within-line estimate of biological variation.</SimpleNote></div></section>

      <section className="section section-soft" id="measurements"><div className="content"><SectionHeading label="The observed data" title="Four groups per tumor line.">The original Gao et al. screening workbook provides measured tumor volumes over time. I selected complete quartets using the same quality rules before fitting the model.</SectionHeading><div className="metric-strip"><div><strong>{lines.length}</strong><span>PDX lines</span></div><div><strong>{lines.length * arms.length}</strong><span>mouse trajectories</span></div><div><strong>{metrics.n_observations}</strong><span>volume measurements</span></div><div><strong>mm³</strong><span>tumor volume</span></div></div><div className="chart-card"><div className="card-top"><div><span className="eyebrow">Explore a line</span><h3>Measured tumor growth</h3></div><label className="select-wrap">PDX line<select value={lineId} onChange={(event) => setLineId(event.target.value)}>{lines.map((id) => <option key={id} value={id}>{id}</option>)}</select></label></div><Legend colors={results.treatment_colors} active={active} onToggle={toggleArm} /><TumorChart points={selectedPoints} colors={results.treatment_colors} active={active} showPredicted={false} /><p className="chart-footnote">Each point is a measured mouse tumor volume. Select a line or tap a treatment to isolate it.</p></div><SimpleNote>The colored dots are real measurements. A single line may respond differently from another, which is why the model allows line-specific growth.</SimpleNote></div></section>

      <section className="section" id="model">
        <div className="content">
          <SectionHeading label="The mechanism" title="A small model of growth, treatment, and resistance.">
            I divide each tumor into sensitive (S) and relatively resistant (R) volume. Select a model component to see its equation term and a one-at-a-time comparison for the chosen PDX line.
          </SectionHeading>
          <ModelExplorer results={results} lineId={lineId} lines={lines} onLineChange={setLineId} />
          <SimpleNote>When ψ is zero, the combination follows Bliss independent action at the assumed dose. The chart changes one model setting at a time; it does not replace a full refit or measured data.</SimpleNote>
        </div>
      </section>

      <section className="section section-dark" id="simulator"><div className="content"><SectionHeading label="Try the model" title="Move ψ. Watch the four curves.">The browser solves the same two-population equations with RK4. Adjust either drug effect or the interaction and see how the projected volumes separate.</SectionHeading><Simulator results={results} lineId={lineId} /><SimpleNote>A slider changes a model assumption, not a measured outcome. The simulation starts from the selected PDX line’s control baseline for all four arms.</SimpleNote></div></section>

      <section className="section section-soft" id="fit"><div className="content"><SectionHeading label="Fit against reality" title="The model explains some patterns, not every point.">Lines show fitted ODE trajectories; dots show the observed tumor volumes. The residuals reveal where the model misses.</SectionHeading><div className="two-card"><div className="chart-card"><div className="card-top"><div><span className="eyebrow">Model vs data</span><h3>{lineId} · all four arms</h3></div></div><TumorChart points={selectedPoints} colors={results.treatment_colors} active={arms} /><p className="chart-footnote">Solid lines are fitted. Dots are observed.</p></div><div className="chart-card"><div className="card-top"><div><span className="eyebrow">Residual pattern</span><h3>Misses over time</h3></div></div><ResidualChart points={results.trajectories} colors={results.treatment_colors} sigma={results.fixed_assumptions.sigma_log} /><p className="chart-footnote">Across all lines. A flat, random cloud would support the error model; structure remains.</p></div></div><SimpleNote>The log-volume RMSE is {format(summary.rmse_log_volume, 2)}. {summary.capacity_parameters_at_bound} of {lines.length} carrying-capacity estimates sit at a fitting bound, so I do not interpret the fitted parameters as exact biology.</SimpleNote></div></section>

<section className="section" id="evidence"><div className="content">
        <SectionHeading label="Exposure sensitivity" title="How much does the assumed dose matter?">
          In this cohort the interaction term accounts for {(100*results.effects.interaction_share).toFixed(1)}% of the fitted combination effect at α = {results.fixed_assumptions.combo_a_dose_ratio}. The dose sweep re-estimates all parameters.
        </SectionHeading>
        <DoseSweepChart r={results}/>
        <div className="evidence-grid">
          <div className="evidence-card"><span>Fitted ψ</span><strong>{format(summary.psi_point)}</strong><p>Logistic growth, nominal exposure</p></div>
          <div className="evidence-card"><span>Equal exposure ψ</span><strong>{format(dose.equal_dose_psi_point)}</strong><p>Profiled p = {dose.equal_dose_lrt_p_value.toPrecision(3)}{dose.equal_dose_psi_point<=-0.999?". The estimate sits at the lower bound ψ = -1, so it is a limit, not a fitted value.":""}</p></div>
          <div className="evidence-card"><span>Bootstrap interval</span><strong>[{summary.psi_bootstrap_ci95.map(v=>format(v,2)).join(", ")}]</strong><p>{results.bootstrap_uncertainty.completed_replicates} trajectory-block refits</p></div>
          <div className="evidence-card"><span>Profile interval</span><strong>[{summary.psi_profile_ci95.map(v=>format(v,2)).join(", ")}]</strong><p>Conditional on independent log errors</p></div>
        </div>
        <ValidationPanel r={results} comparison={overview.comparison}/>
        <details className="chart-card" onToggle={e=>setMatrix(e.currentTarget.open)}><summary>Inspect the parameter correlation matrix</summary>{matrix&&<CorrelationChart results={results}/>}<p>Approximate Jacobian correlations. Red denotes positive values and blue denotes negative values.</p></details>
      </div></section>
      <section className="section conclusion" id="conclusion"><div className="content conclusion-layout">
        <div><span className="eyebrow">Interpretation</span><h2>Exposure matters.</h2></div>
        <div><p>The fitted interaction changes when we vary exposure and growth law. The bootstrap includes zero in each cohort.</p>
        <p>Repeated measurements follow the same mouse. They cannot establish within-line biological variability. Independent replication and measured exposure would help resolve the interaction.</p>
        <ForecastCheck results={results} /></div>
      </div></section>
      <section className="section methods" id="methods"><div className="content">
        <SectionHeading label="Methods and sources" title="Trace the evidence">
          The three cohorts come from the same published screen. All observed volumes used here are positive and each series starts at day zero.
        </SectionHeading>
        <div className="method-list">
          <div><strong>Source data</strong><p><a href="https://doi.org/10.1038/nm.3954">Gao et al., Nature Medicine</a>. Missing mutation records have unknown status.</p></div>
          <div><strong>Endpoint analysis</strong><p><a href="https://doi.org/10.1038/s41598-022-16933-6">CombPDX</a> inspired the comparisons. Exact common days and interpolated windows are reported separately.</p></div>
          <div><strong>Reproduce</strong><p><a href={"/data/cohorts/"+results.provenance.cohort_tag+".json"}>Cohort JSON</a> · <a href="/report.pdf">Report</a> · <a href="https://github.com/zzkhxyz/endterm-bio">Repository</a></p></div>
        </div>
      </div></section>
    </div><footer className="site-footer"><div className="content"><span>PDX / interaction</span><span>Preclinical research</span><a href="#top">Back to top ↑</a></div></footer>
  </>;
}
