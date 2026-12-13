# rolypoly-db

Construction workflows for the external databases consumed by
[RolyPoly](https://github.com/UriNeri/rolypoly).

Generated databases, source downloads, and other large artifacts
are deliberately excluded from Git. RolyPoly remains the core/main suite's codebase, and
its `get-data` command installs bundles produced here.  
This repository is a little messy: some steps are still in notebooks or Bash
snippets, but it should work (TM...).

## Local layout

The sibling-repository layout is supported for development:

```text
rps/
├── rolypoly/
│   └── data/              # current production build/output tree
└── rolypoly-db/
```

The default data root is `../rolypoly/data`. Override it with
`--data-dir`, `ROLYPOLY_DATA`, or workflow-specific arguments.

## Environment

For local development, the sibling RolyPoly Pixi environment can run these
sources directly:

```bash
pixi shell -e dev --manifest-path=../rolypoly/pyproject.toml
PYTHONPATH=src python -m rolypoly_db.build_data --help
```

Alternatively, use this repo's manifest

```bash
pixi install
```

A separately pinned `rolypoly-tk` environment installed from Bioconda, PyPI,
or GitHub might also be used, unless the local repo of the -tk in the sister folder is more updated.

## Output contract

`manifests/rolypoly-data.json` records paths consumed by RolyPoly. Changes to
these paths must be coordinated with the RolyPoly runtime before publishing a
new data bundle.

**2026-12-06**: Regression fix. The 2026-12-01 bundle shipped the September `rvmt_motifs` HMM
(1,167 profiles) and the October `marker_features.tsv.gz` instead of the motif work from the
2026-11-09 bundle (1,510 narrow RdRp motif profiles with 1,214 narrow-core feature rows). This
version restores those files (`rvmt_motifs.hmm`, `rvmt_rt_motifs.hmm`, the matching MMseqs2 profile
DBs, `marker_features.tsv.gz`, `motif_metadata.json`, `rvmt_motif_profiles.tsv.gz`). Everything else
is identical to 2026-12-01. It should be used with the current RolyPoly-tk micro release
(0.8.7) upwards, which also makes marker-search hit consolidation database-separate.

**2026-11-25**: Reference sequence sets are screened for rRNA contamination: the
RefSeq Riboviria set (`cmscan --cut_ga`, a relaxed `cmscan` pass, and `blastn`
against the rRNA bundle), the RVMT contigs (`blastn`), and the ClusteredNR protein
representatives (proteins encoded by blacklisted genomes are fetched once and removed
by accession) before the MMseqs2 and DIAMOND databases are built. This does not discover
contamination in genomes that are not already blacklisted. Contaminated and manually
identified identifiers are kept in `src/rolypoly_db/ncbi_blacklist.lst` and
`rvmt_blacklist.lst`; these files are append-only. Shared downloads and work files
are removed only after a full build whose products check out (or with
`--cleanup-intermediates`). `--rvmt-fetch-dir` reuses pre-fetched RVMT contigs and ORFs
instead of downloading them again. The `cmscan` screens run as parallel per-chunk
processes (`run_cmscan_chunked`); statistics are unchanged.

Known limitation: the RefSeq non-Riboviria set (`refseq_non_riboviria_genomes`) is screened
against the blacklist only, not with the `cmscan` and `blastn` rRNA screens. RolyPoly therefore
leaves it out of the default `nucleic-search` (`--db all`) and searches it only in the
`DNA_virus` and `all_virus_metat` roll presets (`--db all_virus`).

The `genomad` step builds four non-chromosomal marker sets from the geNomad v1.9
metadata (markers with chromosomal specificity are excluded): `rna_viral` (VV/VP with
Riboviria taxonomy or RVMT origin; the default for marker search), `dna_viral` (other
VV), `plasmid` (PP) and `mixed_mge` (other VP/PV). Each has an HMM file
(`profiles/hmmdbs/genomad_*_markers.hmm`), an MMseqs2 profile DB
(`profiles/mmseqs_dbs/genomad/*_markers`) and an annotation table
(`profiles/genomad_*_markers_with_annotation.csv.gz`). `marker-search` combines the
non-RNA sets as `genomad_mge`; `annotate-prot` searches all four.

The current focused profile refresh is:

```bash
PYTHONPATH=src python -m rolypoly_db.build_data \
  --data-dir ../rolypoly/data --threads 6 \
  --step rvmt-features --step pfam
```

`rvmt-features` recompiles the RVMT feature sidecar and annotated source MSAs
from profiles already present under the data root, and adds the Pfam companion
rows from `pfam_structural_source_features.tsv` (single-Asp motif A and motif C
for `Arena_RNA_pol` and `Flu_PB1`, checked against each profile's consensus). It
does not download or rebuild the RVMT HMMER/MMseqs2 databases. `pfam` builds the
pinned Pfam 38.2 companion set: 13 RdRp profiles and three RT profiles, including
`Arena_RNA_pol`, `Flu_PB1`, and `Mononeg_RNA_pol`; it runs before the RVMT steps
because feature compilation reads its products. Generated products remain
excluded from Git and need command-level validation before bundling.

The `rvmt-motifs` step now also builds the narrow Pfam/CDD motif profiles from
`src/rolypoly_db/motif_set/` (alignments built with `symfrac 0`, appended to
`rvmt_motifs.hmm` and the MMseqs2 profile database), and `rvmt-features` compiles
the narrow motif A/B/C core feature rows for `rvmt_motifs` (1,214 rows: 871 on the
original RVMT motif profiles, 343 on the narrow ones), checking each core against
the built HMM consensus. `rvmt-motifs` therefore runs before `rvmt-features`.
To refresh just these products without touching a production data tree, copy the
files they rewrite (`hmmdbs/rvmt_motifs.hmm`, `hmmdbs/rvmt_rt_motifs.hmm`,
`mmseqs_dbs/rvmt_motifs`, `mmseqs_dbs/rvmt_rt_motifs`, `marker_msas`,
`marker_features.tsv.gz`, `motif_metadata.json`, `rvmt_motif_profiles.tsv.gz`) into a
hardlinked copy of the data tree, then run `--step rvmt-motifs --step rvmt-features`
against it. See `src/rolypoly_db/motif_set/README.md` for provenance.

RolyPoly remains the bundle consumer. Candidate Orp, ambivirus, and Splipalm
profiles are still experimental and are not part of the default build.

### Rfam models and family typing

The `rfam` step pins covariance models and curated family metadata to Rfam 15.1.
Refresh the release in `download_and_extract_rfam` as one unit; do not mix
`CURRENT` models with an older family table. The existing bundle inclusion
patterns include `profiles/rfam_family.tsv.gz` and its provenance sidecar
`profiles/rfam_family.tsv.build.json`.

The headered metadata table contains `rfam_id`, `profile_name`,
`rfam_description`, `rfam_type` (Rfam's curated TP categories), `rfam_release`,
and `metadata_source`. Provenance records source URLs, SHA-256 checksums,
row count, and columns. No GO assignments are inferred. RolyPoly uses this
accession-keyed table to produce SO feature types and separate report classes.
Older bundles remain usable with conservative runtime fallbacks.
