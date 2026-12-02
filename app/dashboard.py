#!/usr/bin/env python
"""Interactive view: candidate tumour expression against normal-tissue liability.

The declared deliverable is one interactive view plotting tumour expression against
normal-tissue liability with tier colouring. With an empty exploratory set, the honest version
plots all 2,801 candidates rather than a ranked shortlist, because the shape of the whole
surfaceome is the result: tumour abundance and normal-tissue selectivity are anti-correlated
(Spearman 0.830), so the region a CAR-T candidate would occupy -- high tumour expression, few
Tier A compartments -- is empty. A scatter makes that visible in a way a table does not.

Axes
  x  median malignant-cell detection fraction (GSE152048, 11 patients)
  y  number of Tier A cell-type compartments above threshold, of 24
  colour  gate decision, which is the tier information the deliverable asks for

Two outputs, because a reader should not need to run a server:
  results/candidate_landscape.html   self-contained; open in any browser
  a Dash app on --serve               adds the dropdown filters

Reads committed pilot outputs only. Changes no threshold, config or published result.
Nothing here computes or implies a composite rank.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go

P = Path("data/interim/phase1b")
OUT = Path("results/candidate_landscape.html")
MODERATE_FLOOR = 0.10
HIGH_MALIGNANT = 0.50
N_TIER_A = 24

NINE = ["FRMD6", "ANKH", "LRRC15", "PTH1R", "MXRA8", "CLMP", "MMP14", "RHBDL2", "IFITM5"]
COLOUR = {
    "eligible_for_exploratory_ranking": "#2a9d8f",
    "flagged": "#c1121f",
    "insufficient_evidence": "#8d99ae",
}
LABEL = {
    "eligible_for_exploratory_ranking": "eligible (passed the gate)",
    "flagged": "flagged (Tier A positive)",
    "insufficient_evidence": "insufficient evidence (not cleared)",
}


def load() -> pd.DataFrame:
    dec = pd.read_csv(P / "liability_candidate_decisions.tsv", sep="\t")
    gene = pd.read_csv(P / "tumor_full_feature_gene_summary.tsv", sep="\t")
    topo = pd.read_csv(P / "candidate_topology_evidence.tsv", sep="\t")

    d = dec.merge(
        gene[["gene", "median_detection_fraction", "nonmalignant_detection_fraction",
              "tumor_signal", "localization", "in_cellranger_reference",
              "n_patients_meeting_threshold", "n_evaluable_patients"]],
        on="gene", how="left",
    ).merge(topo[["gene", "topology_state", "max_ectodomain_residues"]], on="gene", how="left")

    # unmeasured candidates have no tumour coordinate; they belong in the census, not the plot
    d = d[d.in_cellranger_reference == True].copy()                      # noqa: E712
    d = d[d.decision.notna()]
    d["x"] = d.median_detection_fraction.fillna(0.0)
    d["y"] = d.n_triggering.fillna(0).astype(int)

    nm = d.nonmalignant_detection_fraction
    d["enrichment"] = (d.median_detection_fraction / nm).where(nm > 0)
    d["is_nine"] = d.gene.isin(NINE)
    d["hover"] = d.apply(
        lambda r: (
            f"<b>{r.gene}</b><br>"
            f"gate: {r.decision}<br>"
            f"malignant detection: {r.x:.3f} ({r.tumor_signal})<br>"
            f"patients at threshold: {int(r.n_patients_meeting_threshold or 0)}"
            f" of {int(r.n_evaluable_patients or 0)}<br>"
            f"enrichment vs non-malignant: "
            f"{'n/a' if pd.isna(r.enrichment) else format(r.enrichment, '.2f') + '×'}<br>"
            f"localization: {r.localization}<br>"
            f"Tier A compartments: {r.y} of {N_TIER_A}<br>"
            f"organs: {r.triggering_organs or '—'}<br>"
            f"HSC: {r.hsc_decision}<br>"
            f"topology: {r.topology_state}<br>"
            f"protein evidence: {r.protein_evidence}"
        ), axis=1)
    return d


def figure(d: pd.DataFrame) -> go.Figure:
    f = go.Figure()

    # the region a viable candidate would occupy: abundant in tumour, few Tier A compartments.
    # drawn first so points sit on top of it. It is empty, and that is the finding.
    f.add_shape(type="rect", x0=MODERATE_FLOOR, x1=1.0, y0=-0.6, y1=2.5,
                fillcolor="#2a9d8f", opacity=0.10, line_width=0, layer="below")
    f.add_annotation(x=0.56, y=1.0, text="<b>the target region — empty</b><br>"
                     "<span style='font-size:11px'>tumour-abundant and liability-clean</span>",
                     showarrow=False, font=dict(size=13, color="#1d6f66"))

    for dec, grp in d.groupby("decision"):
        f.add_trace(go.Scattergl(
            x=grp.x, y=grp.y, mode="markers", name=f"{LABEL.get(dec, dec)} (n={len(grp)})",
            marker=dict(size=6, opacity=0.55, color=COLOUR.get(dec, "#555"),
                        line=dict(width=0)),
            text=grp.hover, hovertemplate="%{text}<extra></extra>",
            customdata=grp.gene,
        ))

    # the externally published signature, called out: it is the external check the README leads on
    nine = d[d.is_nine]
    f.add_trace(go.Scattergl(
        x=nine.x, y=nine.y, mode="markers+text", name=f"published signature (n={len(nine)})",
        marker=dict(size=14, color="rgba(0,0,0,0)", line=dict(width=2.2, color="#14213d")),
        text=nine.gene, textposition="top center", textfont=dict(size=11, color="#14213d"),
        hovertext=nine.hover, hovertemplate="%{hovertext}<extra></extra>",
    ))

    for xv, lab in ((MODERATE_FLOOR, "moderate floor 0.10"), (HIGH_MALIGNANT, "high_malignant 0.50")):
        f.add_vline(x=xv, line_dash="dash", line_color="#555", line_width=1,
                    annotation_text=lab, annotation_position="top",
                    annotation_font=dict(size=10))

    f.update_layout(
        title=dict(text="<b>Osteosarcoma surfaceome: tumour expression against normal-tissue "
                        "liability</b><br><span style='font-size:12px'>2,801 surfaceome "
                        "candidates. Tier A liability is a gate evaluated before ranking, never a "
                        "score term. No composite rank is computed or implied.</span>", x=0.02),
        xaxis=dict(title="median malignant-cell detection fraction (GSE152048, 11 patients)",
                   range=[-0.02, 1.0], gridcolor="#eee"),
        yaxis=dict(title=f"Tier A cell-type compartments above threshold (of {N_TIER_A})",
                   range=[-1, N_TIER_A + 1], gridcolor="#eee"),
        plot_bgcolor="white", height=760, hovermode="closest",
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
        margin=dict(l=70, r=40, t=120, b=70),
    )
    return f


CAPTION = """
<div style="font-family:system-ui,sans-serif;max-width:1100px;margin:18px auto;color:#333;
            font-size:14px;line-height:1.55">
<p><b>How to read this.</b> Every point is one surfaceome candidate. Rightward means more
abundant in malignant cells; upward means expressed in more normal Tier A cell-type
compartments, which is liability. A CAR-T candidate needs to be far right and near the bottom.
The shaded region is where such a candidate would sit, and <b>nothing is in it</b>.</p>
<p>The two axes rise together (Spearman 0.830): both read expression <i>breadth</i>, so the
genes that are abundant in tumour are the genes expressed widely in normal tissue. That is why
the empty set does not yield to threshold choice — moving the dashed line left or right does not
create a point in the shaded box.</p>
<p>Circled and labelled are the nine genes an independent group published as osteosarcoma
surface targets (<a href="https://doi.org/10.1038/s41467-026-74603-x">Moquin-Beaudry et al.,
<i>Nat Commun</i> 2026</a>). Six of the seven assessable ones are flagged here; only
<b>LRRC15</b> sits at the bottom of the plot.</p>
<p><b>What this is not.</b> A flag is a statement about RNA in a normal compartment at a chosen
threshold — not a toxicity prediction, and not a claim that any published target is unsafe.
Expression is RNA, and a CAR binds protein. Candidate prioritization only; no causal or clinical
claims.</p>
</div>
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--serve", action="store_true", help="run the Dash app instead of writing HTML")
    ap.add_argument("--port", type=int, default=8050)
    a = ap.parse_args()

    d = load()
    print(f"candidates plotted: {len(d)}")
    print(d.decision.value_counts().to_string())

    # The caption says "nothing is in it" of the shaded region. That is a claim about EVERY
    # candidate, not only the eligible ones, so assert it that way -- a flagged point inside the
    # box (flagged on organ bulk or HSC rather than on many compartments) would make the figure
    # contradict its own text.
    target = d[(d.x >= MODERATE_FLOOR) & (d.y <= 2)]
    assert len(target) == 0, (
        f"the shaded target region is no longer empty: {sorted(target.gene)} "
        f"({target.decision.value_counts().to_dict()}). The caption must be corrected before "
        f"this figure is published.")
    f = figure(d)

    if a.serve:
        from dash import Dash, dcc, html
        app = Dash(__name__)
        app.layout = html.Div([
            dcc.Graph(figure=f, style={"height": "78vh"}),
            dcc.Markdown(CAPTION, dangerously_allow_html=True),
        ])
        print(f"serving on http://127.0.0.1:{a.port}")
        app.run(debug=False, port=a.port)
        return 0

    OUT.parent.mkdir(parents=True, exist_ok=True)
    body = f.to_html(include_plotlyjs="cdn", full_html=False, div_id="landscape")
    OUT.write_text(
        "<!DOCTYPE html>\n<html><head><meta charset='utf-8'>"
        "<title>Osteosarcoma surfaceome landscape</title></head>"
        f"<body style='margin:0;background:#fafafa'>{body}{CAPTION}</body></html>\n")
    print(f"wrote {OUT}  ({OUT.stat().st_size / 1024:.0f} KB)")
    print("open it directly in a browser; no server needed. --serve runs the Dash app.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
