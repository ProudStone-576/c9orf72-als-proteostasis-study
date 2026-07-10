#!/usr/bin/env python
"""Build the self-contained visual-abstract HTML (figures embedded as base64).
Association wording; 'causal' reserved for the TDP-43 knockdown reference."""
import base64
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT/"reports"/"figures"
OUT = ROOT/"reports"/"final"/"VISUAL_ABSTRACT.html"


def b64(name):
    p = FIG/name
    if not p.exists():
        return ""
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()

F = {k: b64(v) for k, v in {
    "design": "fig_study_design.png",
    "ref": "fig_causal_reference_validation.png",
    "diss": "c9_dissociation_proteostasis_vs_tdp43.png",
    "deep": "c9_proteostasis_deep.png",
    "rep": "step5_replication_locked_modules.png",
    "graph": "c9_causal_evidence_graph.png",
    "falsify": "fig_falsification_experiment.png",
}.items()}

CSS = """
<style>
:root{--paper:#FBFAF7;--ink:#1A1E24;--muted:#5C6470;--line:#E3DFD6;--card:#fff;
--accent:#256074;--red:#B23A48;--soft:#EEF3F5;
--serif:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;
--sans:system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif;--mono:ui-monospace,Menlo,Consolas,monospace;}
@media(prefers-color-scheme:dark){:root{--paper:#12151A;--ink:#E7E4DD;--muted:#9AA1AC;--line:#2A2F38;--card:#181C22;--accent:#6FB3C9;--red:#E1808C;--soft:#12303A;}}
:root[data-theme="dark"]{--paper:#12151A;--ink:#E7E4DD;--muted:#9AA1AC;--line:#2A2F38;--card:#181C22;--accent:#6FB3C9;--red:#E1808C;--soft:#12303A;}
:root[data-theme="light"]{--paper:#FBFAF7;--ink:#1A1E24;--muted:#5C6470;--line:#E3DFD6;--card:#fff;--accent:#256074;--red:#B23A48;--soft:#EEF3F5;}
*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font-family:var(--sans);line-height:1.6}
.wrap{max-width:900px;margin:0 auto;padding:56px 26px 90px}
.eyebrow{font-family:var(--mono);font-size:.7rem;letter-spacing:.18em;text-transform:uppercase;color:var(--accent);margin:0 0 14px}
h1{font-family:var(--serif);font-weight:600;font-size:2.15rem;line-height:1.14;text-wrap:balance;margin:0 0 16px}
.claim{background:var(--soft);border-left:4px solid var(--red);padding:16px 20px;border-radius:0 10px 10px 0;font-size:1.12rem;margin:0 0 26px}
.claim b{color:var(--red)}
.disc{font-size:.86rem;color:var(--muted);border:1px solid var(--line);border-radius:10px;padding:12px 16px;margin:0 0 30px}
.statgrid{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:12px;margin:26px 0}
.stat{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:16px}
.stat .v{font-family:var(--serif);font-size:1.5rem;font-weight:600;color:var(--accent);font-variant-numeric:tabular-nums}
.stat .k{font-size:.76rem;color:var(--muted);margin-top:6px;line-height:1.35}
h2{font-family:var(--serif);font-size:1.32rem;margin:44px 0 4px;padding-top:18px;border-top:1px solid var(--line)}
h2 .n{font-family:var(--mono);font-size:.8rem;color:var(--accent);margin-right:10px}
figure{margin:18px 0 6px;background:var(--card);border:1px solid var(--line);border-radius:12px;padding:14px;overflow-x:auto}
figure img{display:block;max-width:100%;height:auto;margin:0 auto;border-radius:6px}
figcaption{font-size:.8rem;color:var(--muted);margin-top:10px;line-height:1.5}
p{margin:10px 0}.lead{font-size:1.04rem}
.tag{display:inline-block;font-family:var(--mono);font-size:.68rem;padding:2px 8px;border-radius:20px;border:1px solid var(--accent);color:var(--accent);margin-left:6px}
.foot{margin-top:48px;padding-top:18px;border-top:2px solid var(--line);font-size:.8rem;color:var(--muted)}
code{font-family:var(--mono);font-size:.85em;background:var(--soft);padding:1px 5px;border-radius:4px}
@media(max-width:560px){.wrap{padding:36px 16px}h1{font-size:1.7rem}}
</style>
"""

def fig(key, cap):
    if not F.get(key):
        return ""
    return f'<figure><img alt="{cap}" src="{F[key]}"><figcaption>{cap}</figcaption></figure>'

HTML = CSS + f"""
<div class="wrap">
<p class="eyebrow">Computational discovery · visual abstract · v0.1.0</p>
<h1>A C9orf72-associated proteostasis-stress program, transcriptionally distinct from TDP-43 loss-of-function</h1>
<div class="claim"><b>Claim (association):</b> C9orf72 expression loss is <b>associated</b> with a
C9-selective proteostasis-stress program that is <b>transcriptionally distinct</b> from canonical
TDP-43 loss-of-function.</div>
<div class="disc">Computational hypothesis-generation study using public data. "Causal" is reserved
for the TDP-43-knockdown reference dataset only. No treatment claim; associations do not establish
causality, clinical utility, or efficacy.</div>

<div class="statgrid">
  <div class="stat"><div class="v">p=0.008</div><div class="k">proteostasis C9-ALS &gt; sporadic ALS (both regions)</div></div>
  <div class="stat"><div class="v">&rho;=&minus;0.74</div><div class="k">proteostasis vs C9orf72 level, within C9 patients</div></div>
  <div class="stat"><div class="v">p=0.99</div><div class="k">TDP-43-LOF is NOT C9-specific (C9 vs sporadic)</div></div>
  <div class="stat"><div class="v">&rho;=&minus;0.84</div><div class="k">proteostasis vs TDP-43-LOF — inverse / distinct axes</div></div>
</div>

<h2><span class="n">01</span>Study design <span class="tag">GSE296714 · GSE67196 · GSE219278</span></h2>
{fig("design","Causal TDP-43-knockdown reference defines a TDP-LOF signature; scored alongside a proteostasis module in a 3-group/2-region discovery cohort; replicated in sorted cells.")}

<h2><span class="n">02</span>Causal reference validation</h2>
{fig("ref","TDP-43 knockdown in human i3-neurons lowers TARDBP and canonical TDP-43-repressed targets (STMN2, UNC13A, ELAVL3, RANBP1) — a valid causal TDP-LOF reference.")}

<h2><span class="n">03</span>Genotype comparison &amp; program dissociation</h2>
{fig("diss","Proteostasis separates C9-ALS from sporadic ALS (p=0.008); TDP-43-LOF does not (p=0.99). The two programs are inversely correlated — distinct axes.")}

<h2><span class="n">04</span>Dose-association, arms &amp; heterogeneity</h2>
{fig("deep","Proteostasis scales inversely with C9orf72 expression (incl. within C9 patients); adaptive chaperone + maladaptive CHOP/GADD34 arms co-move; C9 patients split high/low.")}

<h2><span class="n">05</span>Independent replication (sorted cells)</h2>
{fig("rep","GSE219278 pseudobulk: proteostasis module replicates as elevated in C9-ALS (glia-predominant); TDP-43-LOF does not — the dissociation holds.")}

<h2><span class="n">06</span>Evidence graph</h2>
{fig("graph","Directed evidence graph; edges labelled by evidence class, including refuted edges (dose→TDP-LOF as C9-specific; TDP-LOF↔proteostasis same-axis).")}

<h2><span class="n">07</span>Falsification experiment</h2>
{fig("falsify","Four-condition isogenic iPSC-neuron test with a pre-specified decision rule: does graded C9orf72 knockdown raise proteostasis with STMN2/UNC13A cryptic splicing held low?")}

<div class="foot">
<p><b>Reproduce:</b> <code>python reproduce.py</code> · frozen at tag <code>v0.1.0</code> · exact versions in
<code>requirements.lock.txt</code> · provenance in <code>DATA_PROVENANCE.md</code>.</p>
<p>This study identifies a computationally supported and independently testable disease mechanism.
It does not establish causality, clinical utility, or therapeutic efficacy.</p>
</div>
</div>
"""

OUT.write_text(HTML, encoding="utf-8")
print("wrote", OUT, len(HTML), "chars")
