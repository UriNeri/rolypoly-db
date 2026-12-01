# Motif set v2

Inputs for the `rvmt_motifs` profile database and its narrow-core features, compiled by
`build_data.py` (`rvmt-motifs`, then `rvmt-features`).

- `rvmt_motif_set_features.tsv`: one row per profile that carries a narrow motif A/B/C core
  (871 original RVMT motif profiles, 343 narrow Pfam/CDD profiles). `hmmer_states_1based` are HMM
  match states; `expected_core_consensus` is checked against the built HMM, so a drifted build fails
  loudly instead of shifting features.
- `narrow_profile_msas.tar.gz`: the 343 narrow Pfam/CDD profile alignments. They are built with
  `symfrac 0` so each alignment column is one match state.

Original RVMT motif profiles keep their long alignments (detection sensitivity); the narrow core is a
sparse feature track on them. Cores come from, in order: the same source alignment (exact, through the
HMM MAP line), exact-residue consensus transfer from a narrow profile (one or two hops), and for motif
A the first-to-last D/E rule. Narrow Pfam/CDD cores come from CDD annotated motif spans and catalytic
residues, literature residues (PF27669, PF05788), Pfam full-alignment consensus, and RdRp-Scan core
transfer; `confidence` and `source_kind` record which. Motif D has no narrow core.

The exported alignments and feature table are the validated production inputs;
experimental candidates and intermediate validation artifacts are not included.
