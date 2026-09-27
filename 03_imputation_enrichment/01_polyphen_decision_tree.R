# =============================================================================
#  PolyPhen Imputation – Decision Tree Visualisation
#  Renders the 11-rule hierarchy as a Graphviz flowchart via DiagrammeR.
#  Exports to SVG and PNG for use in reports or the PGx project notebook.
#
#  Dependencies:
#    install.packages(c("DiagrammeR", "DiagrammeRsvg", "rsvg"))
#
#  FIX NOTE (v2):
#  The DOT string now uses R single quotes so that double quotes can be used
#  unescaped inside as Graphviz attribute delimiters (DOT standard).
#  The original version used a double-quoted R string with \" inside labels;
#  Graphviz parsed the raw \" as a closing quote, causing:
#    "syntax error in line N near quote"
# =============================================================================

library(DiagrammeR)
library(DiagrammeRsvg)   # export grViz → SVG string
library(rsvg)            # render SVG → PNG on disk


# =============================================================================
#  DECISION TREE (Graphviz DOT)
# =============================================================================

dot_code <- '
digraph polyphen_rules {

  graph [
    layout   = dot,
    rankdir  = TB,
    fontname = "Helvetica",
    fontsize = 13,
    nodesep  = 0.55,
    ranksep  = 0.70,
    splines  = ortho
  ]

  // ── Decision nodes (diamonds) ─────────────────────────────────────────────
  node [
    shape     = diamond,
    style     = "filled,rounded",
    fillcolor = "#EBF5FB",
    color     = "#2E86C1",
    penwidth  = 1.6,
    fontname  = "Helvetica",
    fontsize  = 11,
    margin    = "0.20,0.10"
  ]

  Q0 [label = "PolyPhen\nalready valid?"]
  Q1 [label = "CLIN_SIG:\npathogenic?"]
  Q2 [label = "CLIN_SIG:\nbenign / likely_benign?"]
  Q3 [label = "IMPACT\n== HIGH?"]
  Q4 [label = "Any AF > 0.05?\n(AF / gnomADe / gnomADg)"]
  Q5 [label = "IMPACT\n== MODERATE?"]
  Q6 [label = "SIFT tier?"]
  Q7 [label = "IMPACT\n== LOW?"]
  Q8 [label = "IMPACT\n== MODIFIER?"]

  // ── SIFT leaf nodes ───────────────────────────────────────────────────────
  node [
    shape     = rectangle,
    style     = "filled,rounded",
    fillcolor = "#FDFEFE",
    color     = "#AAB7B8",
    penwidth  = 1.2,
    fontname  = "Helvetica-Oblique",
    fontsize  = 10
  ]

  S_del [label = "deleterious\n(high confidence)"]
  S_lc  [label = "deleterious_low_confidence"]
  S_tol [label = "tolerated\n(any confidence)"]
  S_na  [label = "SIFT is NA\n(missing or indel)"]

  // ── Terminal: KEEP ────────────────────────────────────────────────────────
  node [
    shape     = rectangle,
    style     = "filled,rounded",
    fillcolor = "#D5D8DC",
    color     = "#717D7E",
    penwidth  = 1.4,
    fontname  = "Helvetica-Bold",
    fontsize  = 11,
    fontcolor = "#2C3E50"
  ]

  T_keep [label = "KEEP existing value\n(already normalised)"]

  // ── Terminal: probably_damaging ───────────────────────────────────────────
  node [
    fillcolor = "#C0392B",
    color     = "#922B21",
    fontcolor = "white"
  ]

  T_pd1 [label = "probably_damaging\n[ClinVar: pathogenic]"]
  T_pd2 [label = "probably_damaging\n[IMPACT: HIGH]"]
  T_pd3 [label = "probably_damaging\n[MODERATE + deleterious SIFT]"]

  // ── Terminal: possibly_damaging ───────────────────────────────────────────
  node [
    fillcolor = "#D68910",
    color     = "#9A6412",
    fontcolor = "white"
  ]

  T_pos1 [label = "possibly_damaging\n[MODERATE + deleterious_lc SIFT]"]
  T_pos2 [label = "possibly_damaging\n[MODERATE + tolerated SIFT]"]
  T_pos3 [label = "possibly_damaging\n[MODERATE + SIFT unavailable]"]

  // ── Terminal: benign ──────────────────────────────────────────────────────
  node [
    fillcolor = "#1E8449",
    color     = "#196F3D",
    fontcolor = "white"
  ]

  T_b_clin     [label = "benign\n[ClinVar: benign / likely_benign]"]
  T_b_af       [label = "benign\n[Common variant: AF > 0.05]"]
  T_b_low      [label = "benign\n[IMPACT: LOW]"]
  T_b_modifier [label = "benign\n[IMPACT: MODIFIER]"]

  // ── Terminal: unknown ─────────────────────────────────────────────────────
  node [
    fillcolor = "#566573",
    color     = "#2E4053",
    fontcolor = "white"
  ]

  T_unk [label = "unknown\n[IMPACT is NA or unrecognised]"]


  // ── Edge defaults ──────────────────────────────────────────────────────────
  edge [
    fontname = "Helvetica",
    fontsize = 10,
    color    = "#5D6D7E",
    penwidth = 1.3
  ]


  // ── Edges: main spine ──────────────────────────────────────────────────────
  Q0 -> T_keep   [label = " YES",         color = "#717D7E"]
  Q0 -> Q1       [label = " NO (NA/invalid)"]

  Q1 -> T_pd1    [label = " YES",         color = "#C0392B", fontcolor = "#C0392B", penwidth = 2.0]
  Q1 -> Q2       [label = " NO"]

  Q2 -> T_b_clin [label = " YES",         color = "#1E8449", fontcolor = "#1E8449", penwidth = 2.0]
  Q2 -> Q3       [label = " NO"]

  Q3 -> T_pd2    [label = " YES",         color = "#C0392B", fontcolor = "#C0392B", penwidth = 2.0]
  Q3 -> Q4       [label = " NO"]

  Q4 -> T_b_af   [label = " YES",         color = "#1E8449", fontcolor = "#1E8449", penwidth = 2.0]
  Q4 -> Q5       [label = " NO / NA"]

  Q5 -> Q6       [label = " YES"]
  Q5 -> Q7       [label = " NO"]

  Q6 -> S_del
  Q6 -> S_lc
  Q6 -> S_tol
  Q6 -> S_na

  S_del -> T_pd3  [color = "#C0392B", penwidth = 2.0]
  S_lc  -> T_pos1 [color = "#D68910", penwidth = 2.0]
  S_tol -> T_pos2 [color = "#D68910", penwidth = 2.0]
  S_na  -> T_pos3 [color = "#D68910", penwidth = 2.0]

  Q7 -> T_b_low      [label = " YES", color = "#1E8449", fontcolor = "#1E8449", penwidth = 2.0]
  Q7 -> Q8            [label = " NO"]

  Q8 -> T_b_modifier  [label = " YES", color = "#1E8449", fontcolor = "#1E8449", penwidth = 2.0]
  Q8 -> T_unk         [label = " NO\n(IMPACT == NA)", color = "#566573", fontcolor = "#566573"]


  // ── Force SIFT leaves into same horizontal rank ───────────────────────────
  { rank = same; S_del; S_lc; S_tol; S_na }


  // ── Legend ────────────────────────────────────────────────────────────────
  subgraph cluster_legend {
    label    = "Legend"
    fontname = "Helvetica-Bold"
    fontsize = 11
    style    = "dashed"
    color    = "#BDC3C7"
    margin   = 12

    node [shape = rectangle, style = "filled,rounded", fontsize = 10, width = 2.2]

    L1 [label = "probably_damaging", fillcolor = "#C0392B", fontcolor = "white",   color = "#922B21"]
    L2 [label = "possibly_damaging", fillcolor = "#D68910", fontcolor = "white",   color = "#9A6412"]
    L3 [label = "benign",            fillcolor = "#1E8449", fontcolor = "white",   color = "#196F3D"]
    L4 [label = "unknown",           fillcolor = "#566573", fontcolor = "white",   color = "#2E4053"]
    L5 [label = "KEEP / existing",   fillcolor = "#D5D8DC", fontcolor = "#2C3E50", color = "#717D7E"]

    L1 -> L2 -> L3 -> L4 -> L5 [style = invis]
  }

}
'


# =============================================================================
#  RENDER INTERACTIVELY
# =============================================================================

tree_widget <- grViz(dot_code)
tree_widget   # opens in RStudio Viewer / browser


# =============================================================================
#  EXPORT TO FILE
#  rsvg_png / rsvg_pdf expect raw bytes, not a character string.
#  Use charToRaw() to convert the SVG string before passing it in.
# =============================================================================

svg_string <- export_svg(tree_widget)

# SVG (vector, lossless — best for reports / LaTeX)
writeLines(svg_string, "polyphen_decision_tree.svg")
cat("SVG written: polyphen_decision_tree.svg\n")

# PNG (raster — best for slides / Jupyter notebooks)
rsvg_png(
  svg    = charToRaw(svg_string),
  file   = "polyphen_decision_tree.png",
  width  = 2800,
  height = 1900
)
cat("PNG written: polyphen_decision_tree.png\n")

# PDF (for embedding in Quarto / LaTeX)
rsvg_pdf(
  svg  = charToRaw(svg_string),
  file = "polyphen_decision_tree.pdf"
)
cat("PDF written: polyphen_decision_tree.pdf\n")


# =============================================================================
#  RULE REFERENCE TABLE
# =============================================================================
#
#  Rule  Condition                                      Output
#  ----  ---------------------------------------------  --------------------
#   0    PolyPhen already valid                         keep
#   1    CLIN_SIG contains pathogenic (not benign)      probably_damaging
#   2    CLIN_SIG contains benign (not pathogenic)      benign
#   3    IMPACT == HIGH                                 probably_damaging
#   4    Any AF > 0.05                                  benign
#   5    MODERATE + SIFT deleterious (confident)        probably_damaging
#   6    MODERATE + SIFT deleterious_low_confidence     possibly_damaging
#   7    MODERATE + SIFT tolerated                      possibly_damaging
#   8    MODERATE + SIFT NA                             possibly_damaging
#   9    IMPACT == LOW                                  benign
#  10    IMPACT == MODIFIER                             benign
#  11    All else (IMPACT is NA)                        unknown