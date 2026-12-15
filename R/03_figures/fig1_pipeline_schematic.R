library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

gr <- grViz("
digraph pipeline {

  graph [
    rankdir = TB,
    newrank = true,
    splines = ortho,
    nodesep = 0.8,
    ranksep = 0.8,
    fontname = Helvetica,
    fontsize = 16
  ]

  edge [
    color = gray40,
    arrowsize = 1.0,
    penwidth = 1.5
  ]

  node [
    shape = rect,
    style = filled,
    fillcolor = white,
    color = black,
    fontname = Helvetica,
    fontsize = 11,
    height = 0.7,
    width = 1.6
  ]

  # =========================================================================
  # 1. DATA SOURCES
  # =========================================================================
  subgraph cluster_data {
    label = 'Data Sources';
    style = rounded; color = gray80; fontcolor = black;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    bedside [label = 'Bedside Clinical\n(longitudinal + baseline)'];
    mb      [label = 'Airway Microbiome\n(phyloseq)'];
    hosttx  [label = 'Host Transcriptome\n(counts)'];

    { rank = same; bedside; mb; hosttx; }
  }

  # =========================================================================
  # 2. PROCESSING
  # =========================================================================

  # ------- Clinical -------
  subgraph cluster_clin_proc {
    label = 'Clinical Assembly';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    clin_step1 [label = 'Merge Data\n(+ outcomes)'];
    clin_step2 [label = 'Domain Tagging\n(truncate 0–60d)'];
    clin_domain_sel [label = 'Domain Expertise\n+\nUnsupervised Variance\n(Clinical)'];
  }

  # ------- Omics -------
  subgraph cluster_omics_proc {
    label = 'Omics Processing';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    # Microbiome
    mb_align  [label = 'Remove\nContaminants'];
    mb_clr    [label = 'CLR Transform\n(Microbiome)'];
    mb_domain_sel [label = 'Domain Expertise\n+\nUnsupervised Variance\n(Microbiome)'];

    # Transcriptome
    tx_filt   [label = 'Filter High-count\nGenes'];
    tx_tmm    [label = 'TMM Transform\n(Transcriptome)'];
    tx_domain_sel [label = 'Domain Expertise\n+\nUnsupervised Variance\n(Transcriptome)'];
  }

  # =========================================================================
  # 3. INTEGRATION
  # =========================================================================
  subgraph cluster_int {
    label = 'Integration';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    align_ids  [label = 'Align by\nsubject_id_day'];
  }

  # =========================================================================
  # 4. LANDMARKING
  # =========================================================================
  subgraph cluster_lm {
    label = 'Landmarking (LM = 7, 14, 21...)';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    { rank = same; locf_step; slope_step; }

    locf_step  [label = 'LOCF Fill-down', width = 1.8];
    slope_step [label = 'Per-variable Slope\n+\nLOCF Fill-down', width = 1.8];

    lm_split   [label = 'Create LM-specific\nAnalysis Tables', width = 2.5];
  }

  # =========================================================================
  # 5. MODELING
  # =========================================================================
  subgraph cluster_model {
    label = 'Modeling Strategy';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    { rank = same;
      clin4_tree; omics4_tree; clin_mb_tree; parallel_tree; staged_clin;
    }

    clin4_tree     [label = 'Clinical-only\nTree\n(max 4 leaves)'];
    omics4_tree    [label = 'Omics-only\nTree\n(max 4 leaves)'];
    clin_mb_tree   [label = 'Clin + Microbe\nTree\n(max 4 leaves)'];
    parallel_tree  [label = 'Parallel\nClin + Omics\n(max 4 leaves)'];

    staged_clin    [label = 'Staged:\nClin Anchor\n(max 2 leaves)'];
    staged_omics   [label = 'Staged:\nAdd Omics\n(max 4 leaves)'];
  }

  # =========================================================================
  # 6. OUTPUTS
  # =========================================================================
  subgraph cluster_out {
    label = 'Outputs';
    style = rounded; color = gray90; fontcolor = gray30;
    fontname = 'Helvetica-Bold'; fontsize = 14;
    margin = 25;

    out_eval  [label = 'Model Evaluation\n(Log-rank)'];

    { rank = same; split_tbl; var_imp; figs; }

    split_tbl [label = 'Split Summary'];
    var_imp   [label = 'Variable Importance'];
    figs      [label = 'Tree + KM Plots'];
  }

  # =========================================================================
  # CONNECTIONS
  # =========================================================================

  # Data to Processing
  bedside -> clin_step1;
  mb      -> mb_align;
  hosttx  -> tx_filt;

  # Clinical
  clin_step1 -> clin_step2;
  clin_step2 -> clin_domain_sel;
  clin_domain_sel -> align_ids;

  # Microbiome
  mb_align -> mb_clr;
  mb_clr   -> mb_domain_sel;
  mb_domain_sel -> align_ids;

  # Transcriptome
  tx_filt -> tx_tmm;
  tx_tmm  -> tx_domain_sel;
  tx_domain_sel -> align_ids;

  # Integration to Landmarking
  align_ids -> locf_step;
  align_ids -> slope_step;

  locf_step  -> lm_split;
  slope_step -> lm_split;

  lm_split -> clin4_tree;
  lm_split -> omics4_tree;
  lm_split -> clin_mb_tree;
  lm_split -> parallel_tree;
  lm_split -> staged_clin;

  staged_clin -> staged_omics;

  clin4_tree    -> out_eval;
  omics4_tree   -> out_eval;
  clin_mb_tree  -> out_eval;
  parallel_tree -> out_eval;
  staged_omics:s -> out_eval:w;

  out_eval -> split_tbl;
  out_eval -> var_imp;
  out_eval -> figs;

}
")

gr

# Export
svg_txt <- export_svg(gr)
rsvg_png(charToRaw(svg_txt), "pipeline_final_fixed.png", width = 1200, height = 1800)
