# Source-informed spectral window investigation

Baseline: v0.1.1-mvp / spectral validation commit 9c44867. This is an offline investigation, not a production scoring change.

## Motivation

The GNPS1 FBMN release_28.2 job b894e53d1bb44e86b8b817d284df5c93 describes centered +/-50 Da filtering and +/-17 Da precursor exclusion. The public GNPS workflow source shows window filtering before precursor filtering, and a call with a precursor exclusion argument of 20. A historical release_28.2 traceback indicates mass-bucket indexing. The exact deployed source revision has not been established; these observations motivate hypotheses rather than prove implementation equivalence.

Public source: https://github.com/CCMS-UCSD/GNPS_Workflows (feature-based-molecular-networking workflow). The code in this module is an independent implementation.

## Experiment

Compare centered-window profiles to non-overlapping absolute 50 m/z bins, [0,50), [50,100), etc. Rank positive-intensity peaks within each bin by intensity descending, breaking ties by original index; retain six peaks. In the window-first profile remove peaks at or within the specified precursor exclusion distance only after selecting the top peaks (no refill). Normalize using square-root intensity weighting and L2 norm. Reuse the original greedy modified-cosine engine, 0.05 fragment tolerance, score > 0.7, at least six matched peaks, mutual Top-K 10 and component cap 100. All 3,247 feature nodes remain represented. The GNPS reference is used only for evaluation.

## Reproduce

```bash
python -m app.window_validation \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/window_validation.json
```

The report evaluates five profiles, including the original centered baseline and the earlier narrower-window experiment. It records source provenance, reference digest, parameters, candidate agreement, final graph agreement and edge differences. It does not emit a candidate or graph artifact or change saved production data.

## Preliminary decisive result

The fixed-bin 50 m/z, window-first, exclusion-20 profile retains 15,465 peaks and compares 170,236 pairs. It produces 348 candidates, including all 330 GNPS reference edges. After graph filtering, 330 edges remain and the edge sets agree exactly (Jaccard 1.0), with shared-score MAE 0.00002320018. Graph statistics: 211 connected nodes, 3,081 total components, 45 nontrivial components, largest component 31, maximum degree 10.

The result is limited to this one positive-mode calibration dataset and this GNPS1 reference job; the same data guided the hypothesis and evaluated it. This is not chemical ground truth, proof of the exact deployed GNPS source, or independent validation. A held-out reference dataset, reference-standard identities/acquisition details and GNPS2 comparison remain required. Keep production v1 unchanged pending review of a separately versioned preprocessing profile.
