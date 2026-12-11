# Paper3 completion v1

Includes a full working manuscript in Markdown plus two endpoint-specific stratification checks. Extract under /mnt/c/Wei/PBM, activate amber, cd /mnt/c/Wei/PBM, run bash PBM_PAPER3_COMPLETION_v1/run_checks.sh. Upload fresh output RETURN_TO_CHAT.zip.

Uses the same audited atlas, saved additive/joint coefficients, original partition, original per-PDB matched peptide predictions and bundled resolution metadata. Reads local pdb_cache headers to classify software; no network downloads. Both named software hits are treated as ambiguous rather than choosing one silently. Hashes and missing metadata are reported. No new minimizations or model fitting. Equal-PDB inference and matched-corner clustered bootstrap are preserved. Full-cohort frozen-model gain must reproduce .10605072015378307 to 1e-8 deg². At least20 PDBs per subgroup/corner required for reporting intervals. Missing or insufficient strata remain explicit.

Checks performed here: Python/shell syntax and direct reproduction of all three matched point contrasts from saved corner means. Full WSL endpoint-stratification execution pending. Homology sensitivity is explicitly pending: no complete audited atlas group map was found; no new grouping is invented. A documented homology grouping is required before a genuinely separated refit can proceed.

The manuscript is a working draft, with no invented results or bibliography. Pending robustness and extraction/force-field Methods details are visibly marked. The old binned stratification is not cited as endpoint-specific robustness. The next numerical return should be integrated before submission.
