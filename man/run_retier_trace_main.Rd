\name{run_retier_trace_main}
\alias{run_retier_trace_main}
\title{Export MyeloSeq retiering history}
\usage{run_retier_trace_main(args = commandArgs(trailingOnly = TRUE))}
\arguments{\item{args}{Command-line arguments: --cohort-dir, --sample, --retier_csv, --cores, --trace_dir, legacy --builddir, and --source-dir.}}
\description{Writes per-sample raw and aggregated historical tier observations alongside filtered.events.json. Event JSON and final tiers are not modified. Matching helpers ship with the package.}
\value{Invisibly, per-sample trace counts.}
