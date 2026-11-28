# Validation report

Generated: 2026-11-28 01:35:59 by `python -m src.cli validate --config configs/smoke.yaml --stage-configs configs/main.yaml configs/sensitivity.yaml configs/extension.yaml configs/stage_f.yaml configs/stage_g.yaml`

**Overall: PASS** (136 pass, 0 fail, 0 skip)

pytest command: `-m pytest -q -rs --junitxml=/workspace/rna-robustness/results/qc/pytest_junit.xml` -> 95 passed / 95 collected, 0 skipped, 0 failed, 0 errors (3.78 s).

Smoke resources (measured): `{"wall_s_1worker_incl_resume": 0.232, "wall_s_2workers": 0.848, "peak_rss_children_mb": 158.8, "peak_rss_self_mb": 145.1, "output_bytes": 276429}`

| Section | Check | Result | Detail |
|---|---|---|---|
| unit tests | pytest | PASS | 95 passed, 0 failed, 0 errors, 0 skipped in 3.78 s |
| smoke | manifest_loaded_hashes_verified | PASS | 3 sequences |
| smoke | interrupted_run_marked_incomplete | PASS | 1 unit computed |
| smoke | resume_completes_remaining_units | PASS | 5 of 6 computed on resume |
| smoke | rerun_recomputes_nothing | PASS |  |
| smoke | rerun_identical_and_no_duplicates | PASS |  |
| smoke | one_vs_2_workers_identical | PASS |  |
| smoke | qc:unit_count | PASS | 6 rows vs 6 expected |
| smoke | qc:no_duplicate_rows | PASS | 0 duplicates |
| smoke | qc:expected_count_eq_3L | PASS |  |
| smoke | qc:successful_plus_failed_eq_expected | PASS |  |
| smoke | qc:no_failed_folds | PASS | total failed=0 |
| smoke | qc:no_nan_core_metrics | PASS |  |
| smoke | qc:neutrality_eq_zero_hamming_fraction | PASS |  |
| smoke | qc:neutrality_eq_zero_bp_fraction | PASS |  |
| smoke | qc:range_0_1_mean_hamming_norm | PASS |  |
| smoke | qc:range_0_1_max_hamming_norm | PASS |  |
| smoke | qc:range_0_1_mean_bp_norm | PASS |  |
| smoke | qc:range_0_1_q95_bp_norm | PASS |  |
| smoke | qc:range_0_1_neutrality | PASS |  |
| smoke | qc:range_0_1_paired_fraction | PASS |  |
| smoke | qc:length_matches_manifest | PASS |  |
| smoke | qc:sequence_hash_matches_manifest | PASS |  |
| smoke | qc:site_class_counts_sum | PASS |  |
| smoke | qc:ref_structure_length | PASS |  |
| smoke | qc:topology_label_consistent | PASS |  |
| smoke | histogram_totals_eq_successful_counts | PASS |  |
| smoke | expected_aggregate_fold_count | PASS | 546 folds (mutants + references) vs 546 expected |
| smoke | mfe_degeneracy_recorded | PASS | values: ['undetermined', '1', '1', '1', '1', '1'] |
| stage main | unit_count | PASS | 26 rows vs 26 expected |
| stage main | no_duplicate_rows | PASS | 0 duplicates |
| stage main | expected_count_eq_3L | PASS |  |
| stage main | successful_plus_failed_eq_expected | PASS |  |
| stage main | no_failed_folds | PASS | total failed=0 |
| stage main | no_nan_core_metrics | PASS |  |
| stage main | neutrality_eq_zero_hamming_fraction | PASS |  |
| stage main | neutrality_eq_zero_bp_fraction | PASS |  |
| stage main | range_0_1_mean_hamming_norm | PASS |  |
| stage main | range_0_1_max_hamming_norm | PASS |  |
| stage main | range_0_1_mean_bp_norm | PASS |  |
| stage main | range_0_1_q95_bp_norm | PASS |  |
| stage main | range_0_1_neutrality | PASS |  |
| stage main | range_0_1_paired_fraction | PASS |  |
| stage main | length_matches_manifest | PASS |  |
| stage main | sequence_hash_matches_manifest | PASS |  |
| stage main | site_class_counts_sum | PASS |  |
| stage main | ref_structure_length | PASS |  |
| stage main | topology_label_consistent | PASS |  |
| stage main | no_viennarna_error_lines_in_stderr | PASS | 0 '[ERROR]' lines in main_stderr.log |
| stage sensitivity | unit_count | PASS | 64 rows vs 64 expected |
| stage sensitivity | no_duplicate_rows | PASS | 0 duplicates |
| stage sensitivity | expected_count_eq_3L | PASS |  |
| stage sensitivity | successful_plus_failed_eq_expected | PASS |  |
| stage sensitivity | no_failed_folds | PASS | total failed=0 |
| stage sensitivity | no_nan_core_metrics | PASS |  |
| stage sensitivity | neutrality_eq_zero_hamming_fraction | PASS |  |
| stage sensitivity | neutrality_eq_zero_bp_fraction | PASS |  |
| stage sensitivity | range_0_1_mean_hamming_norm | PASS |  |
| stage sensitivity | range_0_1_max_hamming_norm | PASS |  |
| stage sensitivity | range_0_1_mean_bp_norm | PASS |  |
| stage sensitivity | range_0_1_q95_bp_norm | PASS |  |
| stage sensitivity | range_0_1_neutrality | PASS |  |
| stage sensitivity | range_0_1_paired_fraction | PASS |  |
| stage sensitivity | length_matches_manifest | PASS |  |
| stage sensitivity | sequence_hash_matches_manifest | PASS |  |
| stage sensitivity | site_class_counts_sum | PASS |  |
| stage sensitivity | ref_structure_length | PASS |  |
| stage sensitivity | topology_label_consistent | PASS |  |
| stage sensitivity | no_viennarna_error_lines_in_stderr | PASS | 0 '[ERROR]' lines in sensitivity_stderr.log |
| stage extension | unit_count | PASS | 128 rows vs 128 expected |
| stage extension | no_duplicate_rows | PASS | 0 duplicates |
| stage extension | expected_count_eq_3L | PASS |  |
| stage extension | successful_plus_failed_eq_expected | PASS |  |
| stage extension | no_failed_folds | PASS | total failed=0 |
| stage extension | no_nan_core_metrics | PASS |  |
| stage extension | neutrality_eq_zero_hamming_fraction | PASS |  |
| stage extension | neutrality_eq_zero_bp_fraction | PASS |  |
| stage extension | range_0_1_mean_hamming_norm | PASS |  |
| stage extension | range_0_1_max_hamming_norm | PASS |  |
| stage extension | range_0_1_mean_bp_norm | PASS |  |
| stage extension | range_0_1_q95_bp_norm | PASS |  |
| stage extension | range_0_1_neutrality | PASS |  |
| stage extension | range_0_1_paired_fraction | PASS |  |
| stage extension | length_matches_manifest | PASS |  |
| stage extension | sequence_hash_matches_manifest | PASS |  |
| stage extension | site_class_counts_sum | PASS |  |
| stage extension | ref_structure_length | PASS |  |
| stage extension | topology_label_consistent | PASS |  |
| stage extension | no_viennarna_error_lines_in_stderr | PASS | 0 '[ERROR]' lines in extension_stderr.log |
| stage stage_f | unit_count | PASS | 274 rows vs 274 expected |
| stage stage_f | no_duplicate_rows | PASS | 0 duplicates |
| stage stage_f | expected_count_eq_3L | PASS |  |
| stage stage_f | successful_plus_failed_eq_expected | PASS |  |
| stage stage_f | no_failed_folds | PASS | total failed=0 |
| stage stage_f | no_nan_core_metrics | PASS |  |
| stage stage_f | neutrality_eq_zero_hamming_fraction | PASS |  |
| stage stage_f | neutrality_eq_zero_bp_fraction | PASS |  |
| stage stage_f | range_0_1_mean_hamming_norm | PASS |  |
| stage stage_f | range_0_1_max_hamming_norm | PASS |  |
| stage stage_f | range_0_1_mean_bp_norm | PASS |  |
| stage stage_f | range_0_1_q95_bp_norm | PASS |  |
| stage stage_f | range_0_1_neutrality | PASS |  |
| stage stage_f | range_0_1_paired_fraction | PASS |  |
| stage stage_f | length_matches_manifest | PASS |  |
| stage stage_f | sequence_hash_matches_manifest | PASS |  |
| stage stage_f | site_class_counts_sum | PASS |  |
| stage stage_f | ref_structure_length | PASS |  |
| stage stage_f | topology_label_consistent | PASS |  |
| stage stage_f | extras_present_F_T25_linear_ens | PASS |  |
| stage stage_f | extras_present_F_T25_linear_null | PASS |  |
| stage stage_f | extras_present_F_T25_circular_shapes | PASS |  |
| stage stage_f | extras_present_F_T37_linear_shapes | PASS |  |
| stage stage_f | extras_present_F_T37_circular_shapes | PASS |  |
| stage stage_f | no_viennarna_error_lines_in_stderr | PASS | 0 '[ERROR]' lines in stage_f_stderr.log |
| stage stage_g | unit_count | PASS | 2156 rows vs 2156 expected |
| stage stage_g | no_duplicate_rows | PASS | 0 duplicates |
| stage stage_g | expected_count_eq_3L | PASS |  |
| stage stage_g | successful_plus_failed_eq_expected | PASS |  |
| stage stage_g | no_failed_folds | PASS | total failed=0 |
| stage stage_g | no_nan_core_metrics | PASS |  |
| stage stage_g | neutrality_eq_zero_hamming_fraction | PASS |  |
| stage stage_g | neutrality_eq_zero_bp_fraction | PASS |  |
| stage stage_g | range_0_1_mean_hamming_norm | PASS |  |
| stage stage_g | range_0_1_max_hamming_norm | PASS |  |
| stage stage_g | range_0_1_mean_bp_norm | PASS |  |
| stage stage_g | range_0_1_q95_bp_norm | PASS |  |
| stage stage_g | range_0_1_neutrality | PASS |  |
| stage stage_g | range_0_1_paired_fraction | PASS |  |
| stage stage_g | length_matches_manifest | PASS |  |
| stage stage_g | sequence_hash_matches_manifest | PASS |  |
| stage stage_g | site_class_counts_sum | PASS |  |
| stage stage_g | ref_structure_length | PASS |  |
| stage stage_g | topology_label_consistent | PASS |  |
| stage stage_g | extras_present_G_T25_linear_main | PASS |  |
| stage stage_g | extras_present_G_T25_linear_null | PASS |  |
| stage stage_g | no_viennarna_error_lines_in_stderr | PASS | 0 '[ERROR]' lines in stage_g_stderr.log |

## Known limitations of the validation

- RNAfold CLI cross-check uses bioconda `viennarna=2.8.0` (same version as the Python module); it would be SKIPPED (not passed) if the CLI were unavailable.
- Circular-rotation checks are run on synthetic fixtures only; degenerate optima are verified by re-evaluating the mapped structure, not by requiring identical dot-brackets.
- ViennaRNA 2.8.0 `subopt` fails to backtrack in circular mode when the MFE is the open chain; the MFE-degeneracy diagnostic is then recorded as `undetermined` (diagnostic only).
- Validation shows internal consistency of the computation; it cannot validate the biological accuracy of thermodynamic MFE predictions.
