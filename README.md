# Skilift
Faciliates easier loading and manipulation of genomic data for use
with [gOS](https://github.com/mskilab-org/gOS). 

# Installation
- To install directly from github: `devtools::install_github("mskilab-org/skilift")`
- To install from source:
    1. `git clone https://github.com/mskilab-org/skilift.git`
    2. `devtools::load_all("path/to/clone")`
    
To start from installation of R, see this [Pixi recipe that packages a full installation of R](https://github.com/mskilab-org/pixi-gos-pipeline.git)


## Quickstart (CLI)

A CLI tool is provided to enable quick ingestion of minimal data into
gOS. The direct lifter uses a TSV/CSV cohort with `sample` (TM number)
and `patient` (MRN), without constructing the R6 `Cohort`.

Each sample occupies one worker through direct events, heme highlights
(heme mode only), summary tags, and metadata; `--mc-cores` limits
concurrent samples, not parallelism within each stage.


```sh

cd ${PIXI_HOME} && pixi shell `# Run this line if you used the pixi recipe to install R - this will start the environment with the proper dependencies`

git clone https://github.com/mskilab-org/skilift.git /path/to/skilift
cd /path/to/skilift

Rscript -e '
  pkgload::load_all(".", quiet = TRUE)
  cohort <- Skilift::read_batch_workbook(
    "/gpfs/data/molecpathlab-research/myeloseqer/minimal_test_hadik01/26-MGMQ178.xlsm"
  )
  data.table::fwrite(
    cohort,
    "/gpfs/data/molecpathlab-research/myeloseqer/minimal_test_hadik01/cohort.tsv",
    sep = "\t"
  )
'
Rscript R/lift_cli.R \
  --source-dir . \
  --cohort /gpfs/data/molecpathlab-research/myeloseqer/minimal_test_hadik01/cohort.tsv \
  --direct-input /gpfs/data/molecpathlab-research/myeloseqer/minimal_test_hadik01/26-MGMQ178.csv \
  --output-data-prefix /gpfs/data/molecpathlab-research/external/myeloseqer-oncomine-gos \
  --cohort-name 26-MGMQ178-direct \
  --cohort-type heme \
  --mc-cores 4 \
  --sample-column Sample \
  --sample-pattern '^TM[0-9]+-[0-9]+-[0-9]+' \
  --event-schema myeloseqer.filtered-events.schema.json \
  --datasets-json /gpfs/data/molecpathlab-research/external/content/datasets.json
```

The CLI intakes a tabular cohort file that requires at minimum
"sample", and "patient" and column. We have provided a helper function
that gives a minimal working example of what is required by Skilift.

```bash
$ column -t -s $'\t' /gpfs/home/hadik01/projects/Clinical_NYU/myeloseqer/cohort.tsv

#Required      #Required   #Optional             #Optional
sample         patient     primary_site          sample_alias
tm_id1         <mrn1>      Peripheral blood      tm_id1_dna_id1
tm_id2         <mrn2>      Peripheral blood      tm_id2_dna_id2
tm_id3         <mrn3>      Peripheral blood      tm_id3_dna_id3
```

`read_batch_workbook()` writes the full DNA specimen ID in `sample_alias`;
`sample` remains the bare TM number. Pass its cohort TSV directly to `lift_cli.R`
without rewriting the first column. Optional `sample_alias` and `patient_alias`
are alternate input identifiers belonging to the same cohort row. Canonical
or alias IDs can match; when both identity roles are present, both must match.
Missing aliases are ignored, and aliases that map to different canonical IDs
are rejected. Outputs, directories, and metadata retain canonical identifiers.
Annotation sample IDs also accept aliases. A `{sample}` annotation path uses
the canonical file when present, otherwise the same row's sample alias.

### Use cases

Upload to gOS consists of having tabular metadata and event in a json
format (i.e. metadata.json and filtered.events.json). Skilift provides
helpers to reformatting the input to the specified jsons).

There are two use cases:
1) **User provides fields in one event table (csv/tsv) and one cohort table that contains metadata (also csv/tsv) as input**
2) **User provides separate inputs for events (vcf/maf/csv/tsv) and metadata (csv/tsv) uses Skilift to left join specified columns (provided as a schema, of which there are several default examples provided).

#### Column name formatting

Input fields in the events and metadata/cohort input are largely
reformatted as is to the filtered.events.json. The main exception are
the columns that 

Note dots in columns (e.g. "AlphaMissense.class") have specific meaning! This is described more below.

"AlphaMissense.class" column in the input will specify a nested json object with the specified value:

```json
[
...,
    "Alphamissense": {
	    "class": <value in row>
	},
...
]
```

#### User provided fields

**Note**:
Full CLI runs also write `output_events.csv` and
`output_events.schema.json` in the cohort output directory. These can
be directly input as a single event table with a schema that can be
reused and provides provenance for what was uploaded.

Object children use dotted columns, for example
`AlphaMissense.class`, `AlphaMissense.score`, and `AlphaMissense.desc`.
The generated schema preserves scalar types and distinguishes absent children,
JSON null, and empty objects. Object-parent cells contain `{}`; `\N` denotes
null and `\A` denotes an absent member. Literal strings starting with `\` gain
one escaping backslash. Empty strings remain empty strings, not missing values.
Arrays or mixed scalar types use JSON cells where dotted scalar columns cannot
represent the value. Keep the generated schema with its CSV.

```sh
Rscript R/lift_cli.R \
  --source-dir . \
  --cohort /path/to/original/output_cohort.tsv \
  --cohort_direct_schema /path/to/original/output.schema.json \
  --direct-input /path/to/original/output_events.csv \
  --events_direct_schema /path/to/original/output_events.schema.json \
  --output-data-prefix /path/to/output \
  --cohort-name replay
```

If the cohort tsv and schema (mapping of input columns to json columns
are provided): no annotation joins, tiering, or coordinate/display
transformations are done. This is done through providing
`--events_direct_schema` explicitly.

Supplying `--tier` or annotation `--input`/`--schema` pairs during replay is an error.

Standard event fields and fusion viewports are retained. Samples with no events remain
in the cohort and receive `[]`.


#### Description of user provided inputs

The explicit option accepts a final-event `columns` schema with or without
`"format": "skilift-events-v1"`. `--events-direct-schema` is an alias; the R API
uses `lift_cli(..., events_direct_schema = ...)`. It is mutually exclusive with
`--event-schema` (R: `schema`) and is not supported in metadata-only mode.
For backward compatibility, `--event-schema` still selects replay when its
schema contains the `skilift-events-v1` marker. Without that marker,
`--event-schema` continues to mean ordinary variant ingestion. Filenames and
the absence of annotation inputs do not select replay. Metadata replay is
independently selected by `--cohort_direct_schema`.



#### Frontend-focused replay example

The following examples come from the `myeloseqer` lift of batch
`26-MGMQ187___test_kh_e2e`, whose replay files are under
`/gpfs/data/molecpathlab-research/external/myeloseqer-oncomine-gos/26-MGMQ187___test_kh_e2e/`.

| Replay | Table | Schema | Per-sample output |
| --- | --- | --- | --- |
| Events | `output_events.csv` | `output_events.schema.json` | `<sample>/filtered.events.json` |
| Metadata | `output_cohort.tsv` | `output.schema.json` | `<sample>/metadata.json` |

Both examples use sample `TM*-*-1037` (redacted). Each contains a header and
exactly one data row, restricted to nonempty fields used by the frontend, plus
required frontend parsing fields, sample identity, and object-parent markers.
As an exception to selecting visible frontend columns only, retain `vartype`,
`type`, `Genome_Location`, and `Variant_g` for internal parsing and navigation.

Frontend configuration comes from entry `26-mgmq187___test_kh_e2e` in
`/gpfs/data/molecpathlab-research/external/content/datasets.json`:
`defaultVisibleFilteredEventsColumns` and `optionalFilteredEventsColumns` for
events, and `schema` for metadata. Presence in the output JSON alone is not a
reason to include a column. Raw CIViC, dbNSFP, ClinVar, and gnomAD source
annotations are excluded; the frontend uses the interpreted annotation objects
and `echtvar_gnomad_211_af` instead. Nulls, empty strings, empty arrays, and
empty objects are omitted; zero is not empty.

These are reduced examples, not replacements for the full files: omitted
null/empty fields will not be explicitly reproduced by the reduced event schema.

##### Events: one CSV row

The example is the SH2B3 `p.Ala536Thr / c.1606G>A` entry in
`TM*-*-1037/filtered.events.json` (sample directory redacted).
Values below are copied from `output_events.csv`, except for the redacted sample
ID. Numeric precision is preserved: VAF `52.049999999999997` is serialized
as `52.05` in the existing JSON, and `echtvar_gnomad_211_af` `0.000223` as `0.0002`.

```csv
gene,vartype,type,Variant_g,Variant,VAF,Genome_Location,Tier,role,effect,sample,transcript_id,depth,echtvar_gnomad_211_af,AlphaMissense,AlphaMissense.class,AlphaMissense.score,AlphaMissense.desc,SIFT,SIFT.class,SIFT.desc,Polyphen2_HVAR,Polyphen2_HVAR.class,Polyphen2_HVAR.desc
SH2B3,SNV,SNV,12:111885984-111885984 G>A,p.Ala536Thr / c.1606G>A,52.049999999999997,12:111885984-111885984,3,Unknown,Unknown,TM*-*-1037,NM_005475.3,2000,0.000223,{},benign,0.1439,Benign,{},pathogenic,Damaging,{},pathogenic,Likely Damaging
```

The same single event is shown vertically below for readability on GitHub;
each table row is a field, not an additional event.

| Replay column | Value |
| --- | --- |
| `gene` | `SH2B3` |
| `vartype` | `SNV` |
| `type` | `SNV` |
| `Variant_g` | `12:111885984-111885984 G>A` |
| `Variant` | `p.Ala536Thr / c.1606G>A` |
| `VAF` | `52.049999999999997` |
| `Genome_Location` | `12:111885984-111885984` |
| `Tier` | `3` |
| `role` | `Unknown` |
| `effect` | `Unknown` |
| `sample` | `TM*-*-1037` |
| `transcript_id` | `NM_005475.3` |
| `depth` | `2000` |
| `echtvar_gnomad_211_af` | `0.000223` |

**Class-icon fields**

Class icon fields require that categories be mapped to fields
`class` : "benign" (green symbol), "pathogenic" (red symbol),
"ambiguous" (question mark), "na" (question mark), or "null" which is
empty.

`score` : a numeric value

`desc` : a free text field that can display any string upon hover.

Examples of this are the columns AlphaMissense, SIFT, and Polyphen2_HVAR.

| User provided column | Value |
| --- | --- |
| `AlphaMissense` | `{}` (object-parent marker) |
| `AlphaMissense.class` | `benign` |
| `AlphaMissense.score` | `0.1439` |
| `AlphaMissense.desc` | `Benign` |
| `SIFT` | `{}` (object-parent marker) |
| `SIFT.class` | `pathogenic` |
| `SIFT.desc` | `Damaging` |
| `Polyphen2_HVAR` | `{}` (object-parent marker) |
| `Polyphen2_HVAR.class` | `pathogenic` |
| `Polyphen2_HVAR.desc` | `Likely Damaging` |


##### User provided event schema


**Note when the below is provided to flag --events_direct_schema, OR
  if the marker "format": "skilift-events-v1" is present, user
  provided fields are parsed as is given the direct schema.** No remapping is done.

This is the frontend-focused subset of `output_events.schema.json`. It is Skilift's
direct mapping format, not a standard JSON Schema document. Each key names an
output field, `column` names the CSV input, and `type` controls decoding.
`vartype` and `type` supply internal event categories (`fusion`, `SNV`, or `cna`).
`Genome_Location` supplies a 1-based inclusive interval (`chromosome:start-end`);
a single base is represented by equal start and end coordinates. `Variant_g`
preserves the genomic change, including REF/ALT for this SNV, and supplies
coordinates used for genome viewer/IGV navigation when `vartype` is `fusion`.

**Coordinate recovery:** `seqnames`, `start`, and `end` may be omitted from the
replay schema when `Variant_g` or `Genome_Location` is mapped. The reader fills
missing coordinates from the first valid interval/breakpoint in `Variant_g`,
then falls back to `Genome_Location`. Supplied nonmissing coordinates are kept.
Recovered intervals must be 1-based, ordered, and within R's integer range;
unrecoverable rows fail rather than silently inventing coordinates. For fusions,
only the first breakpoint/interval supplies scalar coordinates; display strings
and padded navigation intervals remain unchanged. `sample` is still required.
The minimal example above can therefore be replayed without separate coordinate
columns; those columns are added to the output as recovered values.



```json
{
  "format": "skilift-events-v1",
  "columns": {
    "gene": {"column": "gene", "type": "character"},
    "vartype": {"column": "vartype", "type": "character"},
    "type": {"column": "type", "type": "character"},
    "Variant_g": {"column": "Variant_g", "type": "character"},
    "Variant": {"column": "Variant", "type": "character"},
    "VAF": {"column": "VAF", "type": "number"},
    "Genome_Location": {"column": "Genome_Location", "type": "character"},
    "Tier": {"column": "Tier", "type": "integer"},
    "role": {"column": "role", "type": "character"},
    "effect": {"column": "effect", "type": "character"},
    "sample": {"column": "sample", "type": "character"},
    "transcript_id": {"column": "transcript_id", "type": "character"},
    "depth": {"column": "depth", "type": "number"},
    "echtvar_gnomad_211_af": {"column": "echtvar_gnomad_211_af", "type": "number"},
    "AlphaMissense": {"column": "AlphaMissense", "type": "object"},
    "AlphaMissense.class": {"column": "AlphaMissense.class", "type": "character"},
    "AlphaMissense.score": {"column": "AlphaMissense.score", "type": "number"},
    "AlphaMissense.desc": {"column": "AlphaMissense.desc", "type": "character"},
    "SIFT": {"column": "SIFT", "type": "object"},
    "SIFT.class": {"column": "SIFT.class", "type": "character"},
    "SIFT.desc": {"column": "SIFT.desc", "type": "character"},
    "Polyphen2_HVAR": {"column": "Polyphen2_HVAR", "type": "object"},
    "Polyphen2_HVAR.class": {"column": "Polyphen2_HVAR.class", "type": "character"},
    "Polyphen2_HVAR.desc": {"column": "Polyphen2_HVAR.desc", "type": "character"}
  }
}
```

The `{}` cells for `AlphaMissense`, `SIFT`, and `Polyphen2_HVAR` are required
object-parent markers, not empty final annotations: their dotted child columns
populate nonempty objects in `filtered.events.json`. Every dotted replay path
requires its parent to be declared with type `object`. The empty final `Clinvar`
object and its absent children are excluded.

The configured frontend column IDs map to replay fields as follows:

| Frontend column ID | Replay field(s) |
| --- | --- |
| `location` | `Genome_Location` |
| `gene` | `gene` |
| `transcriptid` | `transcript_id` |
| `variant` | `Variant` |
| `role`, `type`, `effect` | `role`, `type`, `effect` |
| `tier`, `vaf` | `Tier`, `VAF` |
| `depth` | `depth` |
| `alphamissense`, `sift`, `polyphen2` | `AlphaMissense`, `SIFT`, `Polyphen2_HVAR` and their nonempty children |
| `clinvar` | Omitted here because this sample's `Clinvar` object is empty |
| `gnomad_af` | `echtvar_gnomad_211_af` |

`vartype` and `Variant_g` are retained as internal parsing/navigation exceptions,
not additional visible table columns. `sample` identifies the correct sample. Other
nonempty output fields not backing these configured columns are excluded from
this table-focused example.

##### Metadata replay: one TSV row

The example corresponds to `TM*-*-1037/metadata.json` (sample directory
redacted). `sample_alias` is excluded because it has no frontend metadata field.
All six numeric replay inputs are listed in the dataset's frontend `schema`, so
all six are retained. `sample` supplies the sample identity used as frontend
`pair`; `patient` and `primary_site` are also configured frontend fields.

The separators below are literal tabs, matching `output_cohort.tsv`.

```tsv
"sample"	"patient"	"primary_site"	"coverage_qc.mean_depth"	"coverage_qc.total_reads"	"coverage_qc.mean_read_length"	"coverage_qc.uniformity"	"coverage_qc.on_target"	"tumor_median_coverage"
"TM*-*-1037"	"1446173"	"Peripheral blood"	2774	1392253	222.8408	0.9864	0.9809	2774
```

##### Expected metadata schema

This is `output.schema.json`: its six mapped columns all have nonempty values
in this example. Unlike the event replay schema, it has no
`"format": "skilift-events-v1"` marker. Dotted metadata mappings populate the
nested `coverage_qc` object without separate object-parent columns.

```json
{
  "columns": {
    "coverage_qc.mean_depth": {"column": "coverage_qc.mean_depth", "type": "number", "missing": "\\N"},
    "coverage_qc.total_reads": {"column": "coverage_qc.total_reads", "type": "integer", "missing": "\\N"},
    "coverage_qc.mean_read_length": {"column": "coverage_qc.mean_read_length", "type": "number", "missing": "\\N"},
    "coverage_qc.uniformity": {"column": "coverage_qc.uniformity", "type": "number", "missing": "\\N"},
    "coverage_qc.on_target": {"column": "coverage_qc.on_target", "type": "number", "missing": "\\N"},
    "tumor_median_coverage": {"column": "tumor_median_coverage", "type": "number", "missing": "\\N"}
  },
  "sample_column": "sample",
  "common_columns": "left_fill",
  "common_columns_schema": [],
  "suffix": ["___x", "___y"],
  "qc_flags": [
    {"field": "coverage_qc.on_target", "operator": ">=", "threshold": 0.8, "title": "Percent on target", "label": "80%"},
    {"field": "coverage_qc.mean_depth", "operator": ">=", "threshold": 500, "title": "Mean target depth", "label": "500X"},
    {"field": "coverage_qc.uniformity", "operator": ">=", "threshold": 0.85, "title": "Uniformity of coverage", "label": "85%"},
    {"field": "coverage_qc.total_reads", "operator": ">=", "threshold": 500000, "title": "Total reads", "label": "500k"},
    {"field": "coverage_qc.mean_read_length", "operator": ">=", "threshold": 100, "title": "Mean read length", "label": "100 bp"}
  ]
}
```

`sample`, `patient`, and `primary_site` are cohort fields (identifiers are
strings), rather than additional QC mappings in `columns`. `sample_column`
selects the sample join key. In the final metadata, `sample` and `pair` are both
`TM*-*-1037` (redacted), `patient` is `1446173`, and `primary_site` is
`Peripheral blood`. The six numeric inputs populate `coverage_qc` and
`tumor_median_coverage` with the values in the TSV row.

`qcMetrics` is generated from `qc_flags`, not supplied as a replay column; all
five flags are `PASS` for this sample. The zero-valued `hrd` fields in the
existing metadata are generated defaults, not inputs in `output_cohort.tsv`,
so they have no columns in this example. Other null/empty metadata fields are
likewise omitted.

##### Corresponding datasets.json entry

The following entry configures the frontend for the reduced event and metadata
examples above. It belongs inside the top-level array in `datasets.json`; it is
not a replay input schema. The paths point to the cohort output directory, not
to the CSV/TSV replay files. This example is restricted to the populated fields
above, rather than reproducing every optional field in the live catalog entry.

```json
{
  "id": "26-mgmq187___test_kh_e2e",
  "title": "26-MGMQ187___test_kh_e2e",
  "dataPath": "/external/molecpathlab-research/myeloseqer-oncomine-gos/26-MGMQ187___test_kh_e2e/",
  "datafilesPath": "/external/molecpathlab-research/myeloseqer-oncomine-gos/26-MGMQ187___test_kh_e2e/datafiles.json",
  "schema": [
    {"id": "pair", "title": "Sample", "type": "string"},
    {"id": "patient", "title": "Patient", "type": "string"},
    {"id": "primary_site", "title": "Primary Site", "type": "string"},
    {"id": "tumor_median_coverage", "title": "Coverage Tumor", "type": "numeric", "format": ","},
    {"id": "coverage_qc.mean_depth", "title": "Mean Target Depth", "type": "numeric", "format": ",.2f"},
    {"id": "coverage_qc.total_reads", "title": "Total Reads", "type": "numeric", "format": ","},
    {"id": "coverage_qc.mean_read_length", "title": "Mean Read Length", "type": "numeric", "format": ",.0f"},
    {"id": "coverage_qc.uniformity", "title": "Uniformity", "type": "numeric", "format": ".2%"},
    {"id": "coverage_qc.on_target", "title": "Percent On Target", "type": "numeric", "format": ".2%"},
    {"id": "qcMetrics", "title": "Quality Control Metrics", "type": "string", "external": true}
  ],
  "defaultVisibleFilteredEventsColumns": [
    "location", "gene", "transcriptid", "variant", "role", "type", "effect",
    "tier", "vaf", "depth", "alphamissense", "sift", "polyphen2", "gnomad_af"
  ],
  "optionalFilteredEventsColumns": [
    {
      "id": "transcriptid", "title": "Transcript ID", "dataIndex": "transcript_id",
      "viewType": "string-basic", "width": 100
    },
    {
      "id": "alphamissense", "title": "AlphaMissense", "dataIndex": "AlphaMissense",
      "viewType": "class-icon", "sortable": true
    },
    {
      "id": "sift", "title": "SIFT", "dataIndex": "SIFT",
      "viewType": "class-icon", "sortable": true
    },
    {
      "id": "polyphen2", "title": "Polyphen2", "dataIndex": "Polyphen2_HVAR",
      "viewType": "class-icon", "sortable": true
    },
    {
      "id": "depth", "title": "DP", "dataIndex": "depth",
      "viewType": "formatted-number", "rendererProps": {"format": "d"},
      "type": "numeric", "width": 100, "sortable": true
    },
    {
      "id": "gnomad_af", "title": "gnomAD_AF", "dataIndex": "echtvar_gnomad_211_af",
      "viewType": "formatted-number", "rendererProps": {"format": ".2%"},
      "type": "numeric", "width": 100, "sortable": true
    }
  ],
  "presentationCapabilities": {
    "report": {"reportStyle": "myeloseq"}
  }
}
```

`schema` describes final metadata fields: `pair` is generated from replay
`sample`, the six numeric paths match `output.schema.json`, and `qcMetrics`
comes from its QC rules. Metadata types use frontend `string`/`numeric`, not
replay `character`/`number`/`integer`. Percentage formats display the stored
fractions without changing the replay values.

Built-in event columns such as `location`, `variant`, `tier`, and `vaf` need only
their frontend IDs in `defaultVisibleFilteredEventsColumns`. Custom columns
also need `optionalFilteredEventsColumns` descriptors whose `dataIndex` points
to the final event JSON field. Class-icon columns reference the parent objects,
not the dotted replay child columns. `Clinvar` is excluded from this reduced
entry because it is empty in the example; the live batch entry can retain it
for other samples with populated ClinVar annotations. Replay-only structural
columns and unused raw annotations do not need frontend column descriptors.

Additionally the `myeloseqer.filtered-events.schema.json` contains the
mapping between the input variants and the key:value pair in the
filtered_events.json.


The below schema specifies what fields from the input variant table
should directly populate the `filtered.events.json`.

`myeloseqer.filtered-events.schema.json`
```json
{
  "Sample": "sample",
  "Genes": "gene",
  "Variant.Effect": "vartype",
  "Type": "type",
  "Amino.Acid.Change": "Variant",
  "Coding": "variant_c",
  "Transcript": "transcript_id",
  "Locus": "Variant_g",
  "Frequency": "VAF",
  "Coverage": "depth"
}
```

For example: the above CLI command outputs the below filtered.events.json
for sample `tm1` based on the provided arguments, and
populates the relevant fields.

`/gpfs/data/molecpathlab-research/external/myeloseqer-oncomine-gos/26-MGMQ178-direct/TM26-***-0861/filtered.events.json`
**Note the below json example has comments, which are only for
explanation purposes! Comments in the input json files are not
supported by gOS!**
```json5
[
  {
    "id": null,
    "gene": "MPL",
    "fusion_genes": null,
    "fusion_gene_coords": null,
    "fusion_cn": null,
    // `Type` column from input csv
    "vartype": "SNV",
    // `Variant.Effect` column from input csv
    "type": "missense",
    // `Locus` column from input csv, note we strip the "chr" prefix by preferred convention
    "Variant_g": "1:43815009",
    // `Amino.Acid.Change` column from input csv
    "Variant": "p.Trp515Leu",
    "estimated_altered_copies": null,
    "segment_cn": null,
    "ref": null,
    "alt": null,
    // `Frequency` column from input csv
    "VAF": 24.77,
    // Derived from `Locus` column from input csv
    "Genome_Location": "1:43815009-43815009",
    // Note: this would need to be populated from the tier information from the PMKB database OR OncoKB
    "Tier": null,
    // Note: this would need to be populated from the tier information from the PMKB database OR OncoKB
    "role": null,
    "gene_summary": null,
    // Note: this would need to be populated from the tier information from the PMKB database OR OncoKB
    "variant_summary": null,
    // Note: this would need to be populated from the tier information from the PMKB database OR OncoKB
    "effect": null,
    // Note: this would need to be populated from the tier information from the PMKB database OR OncoKB
    "effect_description": null,
    "therapeutics": null,
    "resistances": null,
    "diagnoses": null,
    "prognoses": null,
    "is_multi_hit_per_gene": null,
    "tertiary_field": null,
    // Derived from `Locus` column from input csv
    "seqnames": "1",
    // Derived from `Locus` column from input csv
    "start": 43815009,
    // Derived from `Locus` column from input csv
    "end": 43815009,
    // `Sample` column from input csv
    "sample": "TM26-***-0861",
    // `Coding` column from input csv
    "variant_c": "c.1544G>T",
    // `Transcript` column from input csv
    "transcript_id": "NM_005373.3",
    // `Coverage` column from input csv
    "depth": 1998
  },
  ...
]
```
				
Additionally, this CLI writes a new entry to a `datasets.json` which
is a manifest that specifies to gOS classic where to look for per
sample data (filtered_events.json, metadata.json) and cohort level
data (datafiles.json). It additionally specifies expected metadata
types in key `schema`, and has placeholders for additional columns
that can be provided to filtered.events.json.

**NOTE: This CLI does NOT perform annotation of OncoKB, nor does it
annotate gnomad, alphamissense, sift, polyphen, or clinvar. This is a
MINIMAL working example of direct pass through from a myeloseqer
variant CSV + worksheet to the expected json features of gOS
classic.**

Example `/gpfs/data/molecpathlab-research/external/content/datasets.json`
```json
[
  {
    "id": "26-mgmq178-direct",
    "title": "26-MGMQ178-direct",
    "dataPath": "/external/molecpathlab-research/myeloseqer-oncomine-gos/26-MGMQ178-direct/",
    "datafilesPath": "/external/molecpathlab-research/myeloseqer-oncomine-gos/26-MGMQ178-direct/datafiles.json",
    "schema": [
	  {
        "id": "pair",
        "title": "Sample",
        "type": "string"
      },
      {
        "id": "patient",
        "title": "Patient",
        "type": "string"
      },
      {
        "id": "primary_site",
        "title": "Primary Site",
        "type": "string"
      },
      {
        "id": "tags",
        "title": "Tags",
        "type": "pair"
      }
    ],
    "defaultVisibleFilteredEventsColumns": [
      "location",
      "gene",
      "transcriptid",
      "variant",
      "role",
      "type",
      "effect",
      "tier",
      "altCounts",
      "refCounts",
      "vaf",
      "alphamissense",
      "sift",
      "polyphen2",
      "clinvar",
      "gnomad_af"
    ],
    "optionalFilteredEventsColumns": [
      {
        "id": "transcriptid",
        "title": "Transcript ID",
        "dataIndex": "transcript_id",
        "viewType": "string-basic",
        "width": 100
      },
      {
        "id": "alphamissense",
        "title": "AlphaMissense",
        "dataIndex": "AlphaMissense",
        "viewType": "class-icon",
        "sortable": true
      },
      {
        "id": "sift",
        "title": "SIFT",
        "dataIndex": "SIFT",
        "viewType": "class-icon",
        "sortable": true
      },
      {
        "id": "polyphen2",
        "title": "Polyphen2",
        "dataIndex": "Polyphen2_HVAR",
        "viewType": "class-icon",
        "sortable": true
      },
      {
        "id": "clinvar",
        "title": "Clinvar",
        "dataIndex": "Clinvar",
        "viewType": "class-icon",
        "sortable": true
      },
      {
        "id": "gnomad_af",
        "title": "gnomAD_AF",
        "dataIndex": "gnomad_211_af",
        "viewType": "formatted-number",
        "rendererProps": {
          "format": ".2%"
        },
        "type": "numeric",
        "width": 100,
        "sortable": true
      }
    ],
    "presentationCapabilities": {
      "report": {
        "reportStyle": "myeloseq"
      }
    }
  }
]

```



Use `--source-dir .` to load this checkout with `pkgload` (included with devtools).
Without it, the script uses the installed Skilift package, which must provide
`read_any_variants()` and the two creator functions. Use `--help` for options.
In R, use `lift_cli(cohort, direct_input,
output_data_dir, mc.cores = 4, sample_column = "TM", patient_column = "MRN")`.

### MyeloSeq CSV → annotations → tiered gOS data → retiering history

Run inside the Pixi environment with `ONCOKB_TOKEN` exported, or enter the research
token at the hidden prompt. Do not put a personal token in this runbook.
`run_myeloseqer_oncokb.py` writes `annotations.tsv`, combining OncoKB small-variant
and fusion results with echtvar fields and the original CSV columns in CSV row
order. Negative rows are excluded; the original CSV remains the direct input.
The runner also keeps its per-sample VCFs, MAFs, and API verification artifacts.

```bash
(
  set -euo pipefail
  umask ug=rwx,o=rx

  pipeline=/gpfs/data/molecpathlab-research/Mskilab_Pipeline/pixi-gos-pipeline
  repo="$pipeline/git/skilift"
  helpers="$pipeline/git/gos_process_helpers"
  base=/gpfs/data/molecpathlab-research/myeloseqer/minimal_test_hadik01
  run_dir="${RUN_DIR:-$base/csv_to_annotator/standalone_csv_$(date +%Y%m%d_%H%M%S)}"
  annotations="$run_dir/annotated"
  output_prefix=/gpfs/data/molecpathlab-research/external/myeloseqer-oncomine-gos
  cohort_name=26-MGMQ178___annotation_and_tier
  history=/gpfs/data/molecpathlab-research/data_transfer/heme_app_exports/heme_variant_tiering_history_July28_2026.csv

  if [[ -z "${ONCOKB_TOKEN:-}" ]]; then
    read -r -s -p 'OncoKB research token: ' ONCOKB_TOKEN
    printf '\n'
  fi
  export ONCOKB_TOKEN
  : "${ONCOKB_TOKEN:?An OncoKB research token is required}"

  cd "$helpers"
  ./run_myeloseqer_oncokb.py \
    --csv "$base/26-MGMQ178.csv" \
    --output "$annotations"
  unset ONCOKB_TOKEN

  cd "$repo"
  Rscript "$repo/R/lift_cli.R" --source-dir "$repo" \
    --tier myeloseqer \
    --cohort "$base/cohort.tsv" \
    --direct-input "$base/26-MGMQ178.csv" \
    --sample-column Sample \
    --event-schema "$repo/myeloseqer.filtered-events.schema.json" \
    --input "$annotations/annotations.tsv" \
    --schema "$repo/myeloseqer.annotation-schema.json" \
    --output-data-prefix "$output_prefix" \
    --cohort-name "$cohort_name" \
    --mc-cores 13 \
    --datasets-json /gpfs/data/molecpathlab-research/external/content/datasets.json

  Rscript "$repo/R/run_retier_trace.R" --source-dir "$repo" \
    --cohort-dir "$output_prefix/$cohort_name" \
    --retier_csv "$history" \
    --cores 4
)
```

`myeloseqer.annotation-schema.json` combines the OncoKB and echtvar output
mappings with `common_columns: "left_fill"`; `VARIANT_SUMMARY` maps to
`variant_summary`, and `MUTATION_EFFECT_DESCRIPTION` to `effect_description`.
Missing gnomAD AF (`-1`, blank, NA, or an unmatched annotation) defaults to `0`
in `echtvar_gnomad_211_af`; `echtvar_gnomad_211_af_raw` remains unchanged.
Small variants match sample, coordinates, ALT, and transcript; fusions match
sample and every ordered breakpoint without requiring inapplicable ALT/transcript
values. The cohort's `sample_alias` resolves the full CSV specimen IDs.
Retiering history is written under each sample's `retier_trace/`. Cohort-mode
export adds reversible fusion compatibility identities for the current gOS
history reader without replacing final tiers, navigation intervals, or gene labels.

The annotation output directory must not already exist. The default creates a
timestamped run directory; set `RUN_DIR` to choose another fresh directory.
Lifting updates the named cohort and its existing catalog entry; other catalog
entries are retained.


### Retiering history for gOS

After `lift_cli.R`, export history alongside the generated sample data:

```sh
Rscript R/run_retier_trace.R --source-dir . \
  --cohort-dir output/Annotated \
  --retier_csv /path/to/heme_variant_tiering_history.csv \
  --cores 4
```

Use `--sample <sample>` to restrict the export. Small-variant-only event JSON is
unchanged. Cohort-mode fusion export updates `Variant_g` with a compatibility
identity and keeps `Variant` as simple coordinates. Fusion aggregate `hgvsc`
uses those same coordinates, not biological coding HGVS.
Original values remain in `retier_original_Variant_g` and `retier_original_Variant`;
`retier_fusion_key` retains ordered genes/exons. Navigation fields, gene labels,
and final `Tier` are unchanged. Repeated exports reuse the originals.

gOS loads these two TSVs from `<dataPath><caseId>/retier_trace/`:

- `retier_agg_user_tier_<sourceStem>.tsv`
- `retier_agg_tier_<sourceStem>.tsv`

`sourceStem` defaults to `caseId`; Skilift uses the sample identifier for both.
The raw TSV and RDS are audit artifacts, not inputs to this gOS importer.

The following header columns are required by the
[gOS case-interpretation importer](https://github.com/mskilab-org/gOS/blob/1e4b5a2/src/helpers/caseInterpretationImport.js):

| Column | Required in | Contract |
|---|---|---|
| `onco_vkey` | Both TSVs | Four whitespace-separated tokens: `chromosome position REF ALT`. Fusion compatibility rows use a `FUSION` marker and reversible identity token, not nucleotide alleles. |
| `onco_vkey_kind` | Both TSVs | Must be exactly `vcf_coord`, including adapted fusion rows. |
| `onco_fusion_genes` | Both TSVs | Header required, but value is unused by the current small-variant importer. May be empty. |
| `gene` | Both TSVs | Non-empty; must equal the event's `gene` after trimming. |
| `hgvsc` | Both TSVs | Non-empty; must equal one slash-separated component of event `Variant`/`variant`. Small variants use coding HGVS; adapted fusions use their simple coordinate display. |
| `tier` | Both TSVs | Numeric tier `1`, `2`, or `3`; this is the historical observation, not necessarily the exported final `Tier`. |
| `freq` | Both TSVs | Positive integer count of historical observations. |
| `user` | User/tier TSV only | Header required; trimmed non-empty values identify users. Empty values become `Unattributed`. |

For each row, gOS matches **exactly one event** using `gene`, `hgvsc`, and
the chromosome/anchor/REF/ALT parsed from `onco_vkey` against event `Variant_g`
(`chromosome:start-end REF>ALT`). Chromosome matching ignores a leading `chr`.
The resolved event also needs a complete frontend identity: `uid`, `gene`,
`Variant`/`variant`, and `type`.

Each event/user/tier combination must occur only once in the user/tier TSV;
each event/tier combination must occur only once in the tier TSV. For every
event/tier, the sum of user frequencies must equal the tier-only frequency.
Missing columns, unsupported keys, ambiguous/unmatched events, invalid counts,
duplicates, or inconsistent totals reject the import. Extra audit columns
such as `match_confidence`, `variant_key`, `myeloseq_tier`, and `onco_variant_p`
are not required or used by this importer; it does not filter loose matches.

Skilift converts small-variant `Variant_g` into the four-token VCF key for
`onco_vkey`, retaining the start/anchor and full REF/ALT even for indels.
For fusions, `run_retier_trace.R` adapts the two aggregate TSVs to `vcf_coord`
using a reversible hex-encoded fusion identity, a `FUSION` marker, and the first
genomic anchor. The encoded token appears only in event `Variant_g`; `Variant`
and aggregate `hgvsc` use simple coordinates. Aggregate truth remains in `retier_original_onco_vkey`,
`retier_original_onco_vkey_kind`, and `retier_original_hgvsc`; raw TSV matching
records are unchanged. This script-only bridge satisfies the current reader's
column and event checks without changing gOS. Legacy builddir export is unchanged.


### Join existing OncoKB and echtvar annotations

The direct CLI accepts precomputed annotations; it does not run either annotator:

```sh
Rscript R/lift_cli.R --source-dir . \
  --cohort cohort.tsv --direct-input variants.csv \
  --sample-column Sample --event-schema myeloseqer.filtered-events.schema.json \
  --input oncokb.genomic.maf --schema oncokb.json \
  --input 'annotations/{sample}/annotated.vcf' --schema echtvar.json \
  --output-data-prefix output --cohort-name Annotated
```

Add `--tier myeloseqer` to apply the heme application's PMKB category rules and
exact-variant overrides after OncoKB/echtvar joins. In R, use
`lift_cli(..., tier = "myeloseqer")`. This replaces matched events' `Tier` and
`variant_summary` (Comments followed by References), preserves
`effect_description`, and feeds the tiered events into summaries and highlights.
Without `--tier`, annotations pass through unchanged. The hook uses the dated
exports configured by `post_hoc_myeloseqer()`. One PMKB winner is selected per
event: highest specificity, then lowest tier, then export order. Input row count
and order are preserved. The myeloseqer event schema retains `Exon` as `exon_rank`
for exon-qualified rules; protein HGVS supplies the codon when not explicit.
Events unmatched by PMKB and local rules receive Tier 3, replacing any supplied
tier while retaining their existing summary.
`Variant` displays `p. / c.` when both HGVS changes exist, or the one available;
the original protein notation is preserved. Annotation matching uses the separate
changes before display formatting.

`oncokb.json` (input columns → join roles and output fields):

```json
{
  "sample_column": "Tumor_Sample_Barcode",
  "left_schema": {
    "seqnames": "seqnames", "start": "start", "end": "end",
    "REF": "REF", "ALT": "ALT", "Transcript": "transcript"
  },
  "schema": {
    "seqnames": "seqnames", "start": "start", "end": "end",
    "vcf_ref": "REF", "vcf_alt": "ALT", "Transcript_ID": "transcript"
  },
  "columns": {
    "VARIANT_SUMMARY": "variant_summary",
    "MUTATION_EFFECT_DESCRIPTION": "effect_description"
  }
}
```

`echtvar.json`:

```json
{
  "left_schema": {
    "seqnames": "seqnames", "start": "start", "end": "end",
    "REF": "REF", "ALT": "ALT", "Transcript": "transcript"
  },
  "schema": {
    "seqnames": "seqnames", "start": "start", "end": "end",
    "REF": "REF", "ALT": "ALT", "TRANSCRIPT": "transcript"
  },
  "columns": {
    "AlphaMissense": {"viewType": "class-icon", "mapping": "AlphaMissense"},
    "SIFT": {"viewType": "class-icon", "mapping": "SIFT"},
    "Polyphen2_HVAR": {"viewType": "class-icon", "mapping": "Polyphen2_HVAR"},
    "Clinvar": {"viewType": "class-icon", "mapping": "Clinvar"},
    "echtvar_gnomad_211_af": {
      "column": "gnomad_211_af", "viewType": "formatted-number", "missing": [-1]
    },
    "gnomad_211_af": "echtvar_gnomad_211_af_raw"
  }
}
```

Schemas accept JSON paths or inline JSON; the R API also accepts named lists.
`columns` selections appear in event JSON without repeating them in `events.json`.
Repeat `--input PATH --schema JSON` pairs in the required join order; they must
stay adjacent. `--event-schema` maps direct-input fields. Omit `columns` to
include non-key annotation columns unchanged; specify it to select and rename
fields. Omit join mappings to guess common headers.
ALT/transcript equality defaults on; set `by_transcript` or `by_alt` to `false`
explicitly when a source lacks the key. `type` defaults to `equal`; ranged modes
are those of `left_join_events()`.

In R, `left_join_events()` defaults to `common_columns = "suffix"`, retaining
colliding annotation columns with `___x`/`___y` suffixes. The underscores keep
the columns flat rather than making them nested JSON paths. Use `"left"` or `"right"`
to retain one side unchanged, or `"left_fill"`/`"right_fill"` to fill that side's
missing values from the other. Collapsed columns keep their original names;
`common_columns_schema = c(score = "right_fill", gene = "right")` overrides
the global policy by output column name, after `columns` renaming. Both options
are also accepted in annotation descriptors and CLI annotation schema JSON.
With the default suffix policy, `effect_description` retains its existing
special handling: non-empty right text replaces left text without suffixes.
An explicit left/right/fill policy applies to it like any other common column.

For example:

```R
Skilift::left_join_events(
  left, right,
  common_columns = "left",
  common_columns_schema = c(
    score = "right_fill",
    gene = "right",
    confidence = "suffix"
  )
)
```

The above will enforce that any common columns shared between the two will use the left table values as is (both non-NA and NA values). But the schema will allow overriding this behavior on a column by column basis. "right_fill" will take the values from the "right" table, but fill in NA values from the left for any shared rows.

Shared MAFs are parsed once and subset by sample before joining. `{sample}` paths
use the exact cohort sample ID. Shared VCFs without a sample column are site
databases; use per-sample paths or `sample_column` for sample-specific payloads.
The optional `sample_pattern` also applies to annotation sample columns.
In R, pass `annotations = list(list(input = "first.maf", schema = "first.json"),
list(input = "second.vcf", schema = "second.json"))` to `lift_cli()`.

`read_any_variants()` recognizes nucleotide pairs such as `G/T` and `CAA/C` in
`Genotype`; numeric `0/1` calls are not REF/ALT strings. Complete
`vcf_pos`/`vcf_ref`/`vcf_alt` MAF fields supply original VCF coordinates and alleles,
including the reference span of deletions. Existing CSV annotations are not
reclassified; archive transcript arrays and scores are not reinterpreted.

#### Class-icon mapping files

`columns` supports two forms together: `"source": "output"` copies a raw column;
`"output": {...}` describes a derived field. Class-icon fields become nested JSON
objects, not JSON strings. Unmatched, missing, unknown exact codes and inapplicable
non-SNV rows emit `{}`. Joined raw fields remain available if selected separately.

The generic annotation template is `inst/extdata/annotation-schema.json`:
`system.file("extdata", "annotation-schema.json", package = "Skilift")`.
It does not prescribe source-specific join keys; supply `schema`/`left_schema`
when header inference is insufficient. Default source names can be changed with
each column's `inputs` role-to-column overrides.

All packaged rule records live in `inst/extdata/class-icon-rules.json`:
`system.file("extdata", "class-icon-rules.json", package = "Skilift")`.
This JSON object is keyed by `AlphaMissense`, `SIFT`, `Polyphen2_HVAR`, and
`Clinvar`. A column such as `"SIFT": {"viewType":"class-icon"}` selects the
`SIFT` record by its output key. Set `"mapping":"SIFT"` explicitly when the
output field has a different name.

Copy the aggregate file to customize it and set `mapping` to its path: the
column's output key selects the record within that file. Single-rule files and
inline rule objects are also accepted. CLI paths resolve relative to the schema
file; direct R calls and inline CLI schemas use the working directory.

For example, a custom mapping file can contain:

```json
{
  "inputs": {"prediction": "custom_prediction", "confidence": "custom_score"},
  "score": {"input": "confidence"},
  "rules": [
    {"when": [{"input": "prediction", "equals": ["P", "LP"]}],
     "class": "pathogenic", "desc": "Predicted pathogenic"},
    {"when": [{"input": "prediction", "regex": "^benign$", "ignore_case": true}],
     "class": "benign", "desc": "Benign"}
  ]
}
```

Rules run in order; the first match wins. Conditions within `when` are ANDed.
`equals` is case-sensitive exact matching; `regex` uses Perl regexes and optionally
`ignore_case`. `negate: true` reverses a condition for non-NA values. A condition
`{"input":"prediction","missing":true,"values":[".","UNKNOWN","MISSING"]}`
matches NA and the supplied tokens. A rule with `missing: true` emits `{}` instead
of a class/description. Other rules must specify `class` (`pathogenic`, `benign`,
or `na`) and `desc`. Unmatched rows emit `{}` without a fallback classification.
`require_snv: true` requires single nucleotide `ref` and `alt` input roles.

Omit `score` to omit the JSON member; use `{"input":"role"}` for a numeric source
or `{"value":-1}` for an explicit constant. NA scores become JSON null; invalid
numeric strings error. Templates retain AlphaMissense scores, omit SIFT/Polyphen
scores, and preserve Clinvar's legacy `-1` sentinel (not a probability). Clinvar's
ordered regex rules retain the older parser's cancer gating and ONC `pathogenic`
matching; this is a configurable rendering policy, not new clinical interpretation.
Scores are not corrected, clamped or selected from transcript arrays.

New catalog entries use `transcript_id` and `echtvar_gnomad_211_af` as data indices,
with `AlphaMissense`, `SIFT`, `Polyphen2_HVAR`, and `Clinvar` as class-icon objects.
Use the original `myeloseqer.filtered-events.schema.json` for CSV event fields;
annotation schemas supplement that contract rather than replace it.

Direct `--event-schema` also accepts output-keyed numeric descriptors alongside
input-to-output string mappings, without an annotation join:

Use `myeloseqer.filtered-events.gnomad-default.schema.json` when the direct input
already contains `gnomad_211_af`. It retains every mapping from
`myeloseqer.filtered-events.schema.json` and adds the raw field plus this descriptor:

```json
"gnomad_211_af": "echtvar_gnomad_211_af_raw",
"echtvar_gnomad_211_af": {
  "column": "gnomad_211_af",
  "viewType": "formatted-number",
  "missing": [-1, ""],
  "default": 0
}
```

For example, from the checkout, without annotation joins:

```bash
Rscript R/lift_cli.R --source-dir . \
  --cohort cohort.tsv \
  --direct-input variants.with-gnomad.csv \
  --sample-column Sample \
  --event-schema myeloseqer.filtered-events.gnomad-default.schema.json \
  --output-data-prefix output \
  --cohort-name DirectWithGnomad
```

Add the descriptor to your existing event schema when the source column is
already in `--direct-input`. Numeric conversion and defaults run after any
annotation joins and before tiering; raw source values are not changed.
Without `default`, missing values remain null. Invalid nonmissing numeric
values error. Source columns must exist; defaults fill cells, not absent columns.

The event-schema target `Variant_g` is also a coordinate-source keyword at ingestion:
`"Locus":"Variant_g"` directs `read_any_variants(..., schema = schema)` to parse
`Locus` before aliases or guessing, without renaming or modifying the source field.
It recognizes `chr:position` and `chr:start-end`, scans all rows of the named source,
and uses REF length for point-locus ends. If any rows conform, their coordinates
take precedence and nonconforming rows retain missing coordinates. If none conform,
or the schema does not map to `Variant_g`, ordinary inference remains active.
Invalid numeric coordinates or reversed ranges still error. Both the direct creator
and CLI pass the event schema into ingestion; class-icon/join schemas are separate.
Fusion loci such as `chr22:23631808-chr9:133729451` support two or more ordered
single-base breakpoints and remain one event. The first breakpoint supplies the
scalar coordinates. Fusion `Variant_g` displays all ordered breakpoints, for example
`22:23631808, 9:133729451`. Joins and tiering use exact breakpoint coordinates;
final event export pads each interval by 250 bases on both sides in
`fusion_gene_coords` and `Genome_Location` for gOS navigation, clamping starts
to at least 1. Partner order and exon-bearing gene labels are preserved; frame
is not inferred. Missing fusion labels use `gene`; missing type fields use
`fusion`. Annotation joins require the full ordered breakpoint set, so a
single-site annotation at the first breakpoint does not annotate the fusion.
Numeric descriptors turn configured missing tokens into null by default; add
`"default": 0` to a `formatted-number` descriptor to fill missing and unmatched
values with zero. Defaults must be finite numeric scalars; valid frequencies
are preserved. The MyeloSeq combined schema enables this for gnomAD AF. Raw
frequencies can be retained separately. Existing catalog entries keep their display
settings and need explicit migration. VAF units and absent depth/count annotations
are not inferred or changed by these mappings.



Identity columns default to schema fields mapped to `sample`/`patient`, or literal
columns with those names. When both exist, both must match the cohort row.
Patient-only inputs select that MRN's variants for each associated sample;
unmapped inputs are allowed only for a single-sample cohort. Leading zeros are
preserved in tabular file identifiers. Samples must be unique; patients may repeat.
Unmatched rows are ignored, and samples without variants receive `[]`.
For specimen IDs containing a TM number plus a suffix, explicitly extract the
TM with `--sample-pattern '^TM[0-9]+-[0-9]+-[0-9]+'` and `--sample-column Sample`.
Non-matching controls are ignored. The cohort must still contain bare TM numbers.

Each `output/MyCohort/<TM>/` contains `filtered.events.json` and `metadata.json`.
`output/MyCohort/datafiles.json` contains this run's metadata in cohort order, with TM as
`pair`/`sample` and MRN as `patient`. No oncotable or other plot lifters run.
Heme mode also writes `highlights.json`. Generated summaries are included in both
metadata files. Existing relevance/tier rules apply; use `--show-all-tags`,
`--show-all-small-muts-tags`, `--show-all-cna-tags`, or `--show-all-svs-tags`
to include events without qualifying tiers in summary tags, not highlights.
Use `--cohort-type heme` to enable heme highlights and summary rules.
Accepted types: `heme`, `tumor_only`, `paired`. This flag overrides the common
type in `--metadata-args`; non-missing per-sample `cohort_type` columns still win.
`--metadata-args` accepts a JSON object of common `create_metadata()` arguments;
non-missing cohort columns named like those arguments override the common values.
The default is `tumor_only` mode without assuming a genome length. Worker errors
give a nonzero CLI exit; already-written sample files remain.

### Join cohort metadata and QC

Append ordered CSV/TSV metadata sources with repeated pairs:

```bash
  --cohort_metadata_input "$base/qc/batch_qc.csv" \
  --cohort_metadata_schema "$repo/batch_qc.schema.json" \
  --cohort_metadata_input input2.tsv \
  --cohort_metadata_schema input2.schema.json
```

Each schema declares `sample_column` (otherwise `sample` or `sample_alias` is
used) and `columns`. Input IDs match canonical cohort samples or `sample_alias`;
unmatched rows, including batch controls, are ignored. Multiple matched input rows
for one sample are rejected, preserving cohort row count and order.

Flat strings map input columns to output paths; output-keyed descriptors specify
`column`, `type`, optional `missing` tokens and `default`. Nested objects become
nested metadata. For example:

```json
{
  "sample_column": "sample_id",
  "common_columns": "left_fill",
  "columns": {
    "coverage_qc": {
      "mean_depth": {"column": "depth", "type": "number"},
      "on_target": {"column": "on_target", "type": "percentage"}
    },
    "tumor_median_coverage": {"column": "depth", "type": "number"}
  },
  "qc_flags": [
    {"field": "coverage_qc.mean_depth", "operator": ">=", "threshold": 500,
     "title": "Mean target depth", "label": "500X"}
  ]
}
```

Types: `auto` (default, preserves input values), `character`, `number`, `integer`,
`percentage`, `logical`, `json`.
`percentage` divides by 100, accepting either `98.2` or `98.2%`. `json` preserves
objects and arrays. `formatted-number` descriptors also work for numeric fields.
Direct values overlay derived metadata before flags are evaluated; missing direct
values preserve existing derived values. Schemas cannot overwrite cohort identity.

Common output columns default to `left_fill`: retain the cohort value and fill NA
from the incoming source. `right_fill`, `left`, `right`, and `suffix` follow
`left_join_events()` semantics; suffix collisions default to flat `___x`/`___y`
names (overridable in the metadata schema). `common_columns_schema` overrides
individual dotted output paths. Only NA/NaN are missing for fills; blank strings remain values unless
the source descriptor lists them as missing. Incompatible fill types error.

`qc_flags` evaluates scalar dotted metadata paths using numeric thresholds and
`>=`, `<=`, `>`, `<`, `==`, or `!=`. It produces `qcMetrics` with `PASS`, `FAIL`
(or a rule's `code`), or `UNKNOWN` for absent measurements. Later sources replace
rules for the same field. No schema code is executed.

The supplied `batch_qc.schema.json` maps available PDF/API metrics and five QC
thresholds; it does not infer fraction aligned or aligned-base counts from total
reads. PDF depth is rounded, unlike the earlier API depth.

Successful lifts write `output_cohort.tsv` and `output.schema.json` beside
`datafiles.json`. The finalized schema preserves converted values without applying
percentage scaling again. The replay TSV uses `\N` for missing values so blank
strings and literal `NA` remain distinct; the direct-cohort reader uses the same
missing-value encoding. Replay using the same variant/annotation flags, replacing
the original cohort and metadata-source pairs with:

```bash
  --cohort "$output_prefix/$cohort_name/output_cohort.tsv" \
  --cohort_direct_schema "$output_prefix/$cohort_name/output.schema.json"
```

The R equivalents are `lift_cli(cohort_metadata = list(list(input = ..., schema = ...)),
cohort_direct_schema = ...)` and `create_metadata(direct_input = ..., direct_schema = ...)`.

### Update metadata without rerunning variants

Use `--metadata-only` against an existing cohort output directory. No variant input,
tiering, annotation, highlights, or summary generation runs:

```bash
Rscript "$repo/R/lift_cli.R" --source-dir "$repo" \
  --metadata-only \
  --cohort "$base/cohort.tsv" \
  --cohort_metadata_input "$base/qc/batch_qc.csv" \
  --cohort_metadata_schema "$repo/batch_qc.schema.json" \
  --output-data-prefix "$output_prefix" \
  --cohort-name "$cohort_name" \
  --metadata-policy right_fill \
  --mc-cores 13
```

Alternatively supply `--cohort_direct_schema` with metadata columns already on the
cohort. Each selected sample must have an existing `metadata.json` and a matching
record in `datafiles.json`. Canonical pair/sample/patient identities must agree.
Other cohort members, event files, highlights, summaries, and unrelated metadata
fields are retained. Specified schema QC rules replace `qcMetrics` after merging;
without rules the existing flags remain unchanged.

`--metadata-policy` controls existing metadata (left) versus incoming fields (right):

| Policy | Common fields |
| --- | --- |
| `right_fill` (default) | Incoming value; existing value fills incoming null/NA/NaN |
| `left_fill` | Existing value; incoming value fills existing null/NA/NaN |
| `left` | Existing value, including null; add fields absent from existing metadata |
| `right` | Incoming value, including null; retain unrelated existing fields |
| `scratch` | Discard existing metadata entirely; build only from the supplied fields |

Nested objects merge at leaf fields. Arrays are replaced as values, not merged by
position. Blank strings, zero and false are values, not missing. Per-field overrides
are supplied with `--metadata-policy-schema policies.json`, a dotted-path mapping
such as `{"coverage_qc.on_target":"left","coverage_qc.mean_depth":"right"}`.
These policies are separate from input-to-cohort `common_columns` join policies.

All selected records are validated and computed before publication. Each JSON and
replay artifact is replaced atomically in its own directory; the group of files is
not a cross-file transaction. A per-user cohort lock prevents concurrent updates
by this mode; do not run a full lift or another writer against the same cohort
concurrently. Existing file modes are retained; atomic replacement needs writable
parent directories and replaces the file inode. Updates also emit
`output_cohort.tsv` and `output.schema.json` for replay with `--metadata-only`.

The R API is `create_metadata(existing_metadata = ..., metadata_only = TRUE,
metadata_policy = "right_fill", metadata_policy_schema = ..., direct_input = ...,
direct_schema = ...)`. `existing_metadata` accepts a JSON path, one-row table, or
named metadata object. Normal creation without existing metadata remains unchanged.

Optional `--datasets-json /path/to/datasets.json,/another/path/datasets.json`
registers the cohort in every supplied catalog after a successful lift. Whitespace
around paths is trimmed; empty entries are rejected and duplicate resolved paths
are updated once. Every path must name an existing file (an empty JSON array is
valid). The cohort ID is its lowercase name; matching entries retain their display
settings and get updated data paths. Other entries are retained. Only supplied
catalogs change. Updates are sequential, not a cross-catalog transaction: a later
failure does not roll back earlier writes. Paths containing commas are unsupported.
New entries use the installed `extdata/dataset-entry-template.json`, including the
sample/patient schema, filtered-event columns, and `myeloseq` report style. Only
`id`, `title`, `dataPath`, and `datafilesPath` are filled by the writer; existing
entries retain their presentation settings. Read the template from R with:

```r
template <- jsonlite::fromJSON(system.file(
  "extdata", "dataset-entry-template.json", package = "Skilift", mustWork = TRUE
), simplifyVector = FALSE)
```

Publication updates the existing file through a read/write handle, preserving its
inode, owner, mode, ACLs, and symlink target. Only the file needs write permission;
the parent directory may be read-only. A per-user advisory lock in
`~/.cache/Skilift/catalog-locks/` serializes this CLI's writers. Do not run other
publishers or different publishing accounts concurrently. Readers that ignore
the lock can observe a partial write; serialization precedes writing and the
complete bytes are verified after flushing and truncation.
GPFS external paths map to `/external/<group>/...`; other outputs use
catalog-relative paths, requiring the catalog and data to be served together.
The old `--output-data-dir` CLI flag is removed; the R API remains unchanged.


# Usage with Case Reports
The basic workflow is as follows:
1. Load the cohort data into a Cohort object
2. Use lifter methods to generate the Case Report plot files

## Cohort
The Cohort class is a representation of a cohort of cases. It can be instantiated from a data table (a pairs table) or the path to the output directory of our nextflow case-reports pipeline (https://github.com/mskilab-org/nf-casereports/). It also takes a reference name (e.g 'hg38') to associate with the cohort (default reference is "hg19").

```r
# load a pairs table
cohort <- Cohort$new(pairs_table, reference_name = 'hg19')

# load a case-reports output directory
cohort <- Cohort$new(output_dir, reference_name = 'hg19')
```

The Cohort does a prefix search on the column names of the pairs table to extract the columns containing paths to data files relevant to Case Reports. It maps these columns to a set of well-defined names:

```r
default_col_mapping <- list(
    pair = c("pair", "patient_id", "pair_id", "sample"),
    tumor_type = c("tumor_type"),
    tumor_details = c("tumor_details"),
    disease = c("disease"),
    primary_site = c("primary_site"),
    inferred_sex = c("inferred_sex"),
    structural_variants = c("structural_variants", "gridss_somatic", "gridss_sv", "svaba_sv", "sv", "svs"),
    tumor_coverage = c("tumor_coverage", "dryclean_tumor", "tumor_dryclean_cov"),
    somatic_snvs = c("somatic_snvs", "sage_somatic_vcf", "strelka_somatic_vcf", "strelka2_somatic_vcf", "somatic_snv", "snv_vcf", "somatic_snv_vcf"),
    germline_snvs = c("germline_snvs", "sage_germline_vcf", "germline_snv", "germline_snv_vcf"),
    het_pileups = c("het_pileups", "hets", "sites_txt", "hets_sites"),
    somatic_snv_cn = c("somatic_snv_cn", "multiplicity"),
    germline_snv_cn = c("germline_snv_cn", "germline_multiplicity"),
    somatic_variant_annotations = c("somatic_variant_annotations", "annotated_bcf"),
    germline_variant_annotations = c("germline_variant_annotations", "annotated_vcf_germline"),
    oncokb_snv = c("oncokb_snv", "oncokb_maf", "maf"),
    oncokb_cna = c("oncokb_cna", "cna"),
    oncokb_fusions = c("oncokb_fusions", "oncokb_fusion", "fusion_maf"),
    jabba_gg = c("jabba_gg", "jabba_simple", "jabba_rds", "jabba_simple_gg"),
    karyograph = c("karyograph"),
    balanced_jabba_gg = c("balanced_jabba_gg", "non_integer_balance", "balanced_gg"),
    events = c("events", "complex"),
    fusions = c("fusions"),
    allelic_jabba_gg = c("allelic_jabba_gg", "lp_phased_balance", "allelic_gg"),
    activities_sbs_signatures = c("activities_sbs_signatures", "sbs_activities"),
    matrix_sbs_signatures = c("matrix_sbs_signatures", "sbs_matrix"),
    decomposed_sbs_signatures = c("decomposed_sbs_signatures", "sbs_decomposed"),
    activities_indel_signatures = c("activities_indel_signatures", "indel_activities"),
    matrix_indel_signatures = c("matrix_indel_signatures", "indel_matrix"),
    decomposed_indel_signatures = c("decomposed_indel_signatures", "indel_decomposed"),
    hrdetect = c("hrdetect", "hrd"),
    oncotable = c("oncotable"),
    estimate_library_complexity = c("estimate_library_complexity", "library_complexity_metrics", "est_lib_complex"),
    alignment_summary_metrics = c("alignment_summary_metrics", "alignment_metrics"),
    insert_size_metrics = c("insert_size_metrics", "insert_metrics"),
    wgs_metrics = c("wgs_metrics", "wgs_stats")
)
```

If the column names in the pairs table match (either exactly or by prefix) any of those in the above mapping, the Cohort object will automatically map the columns to the corresponding names. Priority is established by order (e.g if there are columns "pair" and "pair_id", the "pair" field of the cohort will be mapped to "pair" of the pairs table, not "pair_id").

In case the column names in the pairs table do not match those in default column mapping (or you want to change the default priority of the column names), you can pass a custom column mapping to the Cohort object:

```r
custom_col_mapping <- list(
    pair = "pid"
)

cohort <- Cohort$new(pairs_table, reference_name = 'hg19', col_mapping = custom_col_mapping)
```

Once the Cohort object is instantiated, you can access the data:

```r
# get the data table
cohort_table <- cohort$inputs
```

You can also validate the data (e.g check for missing values, invalid paths, etc) by calling the `validate_inputs` method on the Cohort object:

```r
# validate the data
cohort$validate_inputs()
```

## Lifters

THe lifter methods are used to generate the plot files for Case Reports. Each lifter takes a cohort object as input and generates the plot files (in parallel) for all samples in the cohort to a specified `output_data_dir`. Some lifters take additional parameters.

The lifter methods are:

- `lift_copy_number_graph`: Create copy number gGraphs as JSON files. Use `is_allelic` to generate allelic copy number graph.
- `lift_denoised_coverage`: Create coverage plot as Apache Arrow files from GRanges.
- `lift_hetsnps`: Create hetSNP plots as Apace Arrow files from GRanges.
- `lift_filtered_events`: Create filtered events as JSON files from oncotable.
- `lift_multiplicity`: Create multiplicity plots as JSON files from SNVplicity (https://github.com/mskilab-org/SNVplicity). Set `is_germline = TRUE` to generate germline multiplicity plots.
- `lift_segment_width_distribution`: Create segment width distribution plots as JSON files.
- `lift_signatures`: Create SBS and Indel signatures as JSON files from SigProfilerAssignment (https://github.com/AlexandrovLab/SigProfilerAssignment?tab=readme-ov-file)
- `lift_variant_qc`: Create variant QC plots as JSON files from Strelka2 or Sage VCF files.
- `lift_metadata`: Create metadata JSON files from assorted data (included qc metrics, etc).

E.g

```r
# instantiate a cohort object
pairs_table <- readRDS("./pairs.rds")
cohort <- Cohort$new(pairs_table, reference_name = 'hg19')

output_data_dir <- "~/public_html/case_reports_cohort_data"

# create copy number gGraphs
lift_copy_number_graph(cohort, output_data_dir = output_data_dir, is_allelic = FALSE, cores = 1)
lift_copy_number_graph(cohort, output_data_dir = output_data_dir, is_allelic = TRUE, cores = 1) # allelic

# create scatterplots
lift_denoised_coverage(cohort, output_data_dir = output_data_dir, cores = 1) # coverage
lift_hetsnps(cohort, output_data_dir = output_data_dir, cores = 1) #hetSNPs

# create filtered events
oncotable_dir <- "~/path/to/oncotable_dir"
cohort_w_oncotable <- create_oncotable(cohort, outdir = oncotable_dir, cores = 1)
lift_filtered_events(cohort_w_oncotable, output_data_dir = output_data_dir, cores = 1)

# create multiplicity plots
lift_multiplicity(cohort, output_data_dir = output_data_dir, is_germline = FALSE, cores = 1)
lift_multiplicity(cohort, output_data_dir = output_data_dir, is_germline = TRUE, cores = 1) # germline

# create segment width distribution plots
lift_segment_width_distribution(cohort, output_data_dir = output_data_dir, cores = 1)

# create signatures
lift_signatures(cohort, output_data_dir = output_data_dir, cores = 1)

# create variant qc plots
lift_variant_qc(cohort, output_data_dir = output_data_dir, cores = 1)

# create metadata
lift_metadata(cohort, output_data_dir = output_data_dir, cores = 1)
# if targeted panel or exome data, set genome_length to the size of the target region
lift_metadata(cohort, output_data_dir = output_data_dir, cores = 1, genome_length = 3e6)
```

Note that cohort only needs to be instantiated once, and can be reused for all
lifter methods. The lifter will automatically use the appropriate columns in
the cohort for that plot type. The lifter methods can be run in parallel, and
the number of cores can be specified by setting the `cores` parameter. By
default, the lifter methods will use 1 core.

## OncoKB frameshift annotations

`collect_oncokb` classifies frameshift consequences as `trunc` for both
legacy protein annotations ending in `fs` and full HGVS forms ending in
`fsTer27`, `fs*27`, `fsTer?`, or `fs*?`. Predicted forms such as
`p.(Arg97ProfsTer23)` are also supported. Immediate termination at the changed
residue (`p.Ser1586Ter` or `p.S1586*`) is retained when the consequence is
frameshift, even without an explicit `fs` suffix. These variants survive
the oncotable filter for unclassified rows.

Protein/coding annotations, transcript IDs, OncoKB tiers, and all other
consequence classification rules are unchanged. Blank, missing, or unknown
protein annotations do not establish a frameshift type by themselves.
The new forms are a fallback after the existing rules: compound consequences
already classified as splice, missense, in-frame, or UTR retain that type.
