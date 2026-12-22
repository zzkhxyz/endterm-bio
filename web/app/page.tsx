import results from "../public/data/results_summary.json";
import LazyStory from "./lazy-story";
import ResearchPath from "./research-path";
import ThemeToggle from "./theme-toggle";

export default function Home() {
  const primary=results.comparison.find(d=>d.tag===results.primary)!;
  const critical=primary.alpha_mle[0];
  return <>
    <header className="site-header">
      <a className="brand" href="#top"><span className="brand-icon">S/R</span><span>PDX / interaction</span></a>
      <nav aria-label="Main navigation"><a href="#data">Data</a><a href="#model">Model</a><a href="#evidence">Evidence</a><a href="#methods">Methods</a></nav>
      <div className="header-actions">
        <a className="github-link" href="https://github.com/zzkhxyz/endterm-bio" target="_blank" rel="noopener noreferrer" aria-label="Open project repository on GitHub (opens in a new tab)">GitHub <span aria-hidden="true">↗</span></a>
        <ThemeToggle />
      </div>
    </header>
    <main id="top"><section className="hero"><div className="hero-inner"><div className="hero-kicker"><span className="pulse" /> A preclinical combination, examined closely</div><h1>Stronger together?<br /><span>The answer depends on the assumed exposure ratio.</span></h1><p className="hero-lede">Across {primary.n} breast-cancer PDX lines, BYL719 + LJM716 shows a positive fitted interaction at α = {results.alpha} (nominal p = {primary.p_mle.toPrecision(3)}). The bootstrap interval includes zero.</p><p className="hero-author"><span>Research by</span><strong>Zhan Tabuldinov</strong><span aria-hidden="true">·</span><strong>BDA-2401</strong></p><div className="hero-actions"><a className="button-primary" href="#evidence">Explore the evidence <span aria-hidden="true">↗</span></a><a className="button-ghost" href="/report.pdf">Read the PDF report ↗</a></div><div className="hero-stat-row"><div><span>Conditional interaction</span><strong>ψ = {primary.psi.toFixed(2)}</strong></div><div><span>Equal-dose refit</span><strong>ψ = {primary.equal.toFixed(2)}{primary.equal<=-0.999&&<small className="bound-flag"> · at lower bound</small>}</strong></div><div><span>First p = 0.05 crossing</span><strong>α* = {critical.toFixed(3)}</strong></div></div></div></section><ResearchPath /><LazyStory /></main>
  </>;
}
