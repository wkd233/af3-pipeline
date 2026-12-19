# Where might FAM129B contact Rab5A?

**The answer depends on the construct.** In the HB fragment, Y276A and M228A produced the largest decreases in predicted interface confidence. With full-length FAM129B, a different set of four contacts recurred in 133 of 200 models. Confidence in the full-length interface remained low. Neither result establishes binding or nucleotide selectivity.

[Illustrated report in Chinese](reports/report-zh.pdf) · [Methods and reproduction](METHODS.md) · [Data](data/) · [Coordinates](models/)

**AlphaFold 3 outputs are subject to the [Output Terms of Use](OUTPUT_TERMS_OF_USE.md).** See the [required notice](Legally%20Binding%20Terms%20of%20Use.txt) and [Abramson et al., Nature (2024)](https://www.nature.com/articles/s41586-024-07487-w). Both example mmCIFs retain the original coordinates and notices. Figures use selected atoms, new views and labels. Tables summarize predictions and derived docking calculations.

## 1. Which substitutions changed the HB prediction?

![HB model with five simulated substitutions and a close-up of the interface](figures/HB_interface.png)

The [HB example](models/HB.cif) shows the original sequence in the GTP condition (seed 2, sample 4). The left panel marks substitution sites. The right panel shows M228 and Y276 near Rab5A R81. Dashed lines indicate selected short distances between heavy atoms. FAM129B is teal and Rab5A is blue.

| FAM129B substitution | Nucleotide | Median wild-type chain-pair ipTM | Median variant ipTM |
|---|---|---:|---:|
| Y276A | GTP | 0.58 | 0.23 |
| M228A | GTP | 0.58 | 0.40 |
| Q403A | GTP | 0.58 | 0.55 |
| Q431A | GTP | 0.58 | 0.57 |
| Q311A | GTP | 0.58 | 0.61 |
| Q403A | GDP | 0.215 | 0.195 |

Each comparison includes 20 predictions per sequence. The wild-type baseline is reused within each nucleotide state. ipTM measures confidence in the relative placement of chains. A drop cannot establish loss of affinity. Protein-only EvoEF scores also suggest changes in fragment stability. A recurring fpocket cavity near M228 and Y276 scored poorly for druggability.

## 2. Does the fragment pose fit the intact protein?

All 40 rigid superpositions produced severe clashes with additional FAM129B residues. We therefore examined full-length predictions separately. The six tracked fragment contacts were absent from all 200 full-length predictions under the study filter.

![Full-length model and four recurrent pairs](figures/Full_interface.png)

The [full-length example](models/Full.cif) is a GTP prediction selected to display all four contacts (seed 3, sample 3). These sites were not tested in the HB substitution panel.

| FAM129B | Rab5A | GTP / 100 | GDP / 100 |
|---|---|---:|---:|
| F366 | A55 | 67 | 75 |
| F366 | Y89 | 68 | 76 |
| T370 | Y89 | 68 | 77 |
| L374 | W74 | 63 | 73 |
| All four together | | **63** | **70** |

Median chain-pair ipTM was 0.19 (GTP) and 0.21 (GDP). The paired-seed bootstrap interval for GDP minus GTP spanned −7 to +21 percentage points. Recurrence alone provides little evidence for a state preference.

## 3. Can rigid docking recover the same contacts?

| Chains trimmed before MEGADOCK | Poses | All four contacts | All four without severe clashes |
|---|---:|---:|---:|
| Neither | 8,000 | 0 | 0 |
| FAM129B | 8,000 | 5 | 3 |
| Rab5A | 8,000 | 0 | 0 |
| Both | 8,000 | 5 | 3 |

The six clash-free hits came from the same three starting models, once per trimming setting. MEGADOCK reused AF3 chain conformations. The rare recoveries show sensitivity to terminal regions and do not independently validate a native complex.

## Provenance and open questions

This follow-up by [wkd233](https://github.com/wkd233) used DKUCC and Codex-assisted analysis. The upstream [Jianbo Yue Lab report](../../results/fam129b_rab5a_summary_report.md) supplied the biological question and the original full-length versus HB comparison. This directory adds repeat predictions, substitution comparisons, contact frequencies and docking controls. Interpretations here are those of this follow-up study.

The key missing information is the experimental construct boundary and any existing binding measurements. These determine which predicted contacts are relevant to the assay.

