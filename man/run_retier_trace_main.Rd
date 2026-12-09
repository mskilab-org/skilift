\name{run_retier_trace_main}
\alias{run_retier_trace_main}
\title{Export MyeloSeq retiering history}
\usage{run_retier_trace_main(args = commandArgs(trailingOnly = TRUE))}
\arguments{\item{args}{Command-line arguments: --cohort-dir, --sample, --retier_csv, --cores, --trace_dir, legacy --builddir, and --source-dir.}}
\description{Writes per-sample raw and aggregated historical tier observations alongside filtered.events.json. Cohort mode adds reversible fusion compatibility identities to event JSON and aggregate TSVs for the current gOS history reader. Original fusion display values and history keys remain in retier_original_* audit fields; navigation intervals, gene labels, and final tiers are unchanged. Small-variant-only event JSON and legacy builddir export are unchanged. Matching helpers ship with the package.}
\value{Invisibly, per-sample trace counts.}
