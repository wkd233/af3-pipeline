# Reproducing the reported comparisons

Run from this study directory. Python 3.10 or newer is sufficient for the numeric audit.

    python scripts/check.py

The script verifies SHA-256 hashes, checks the seed and pose counts, recomputes the four contact frequencies, prints median chain-pair ipTM by variant and counts docking hits. Run without Python optimization so assertions stay enabled. This checks archived measurements. It does not rerun inference.

## What the records mean

* [Full models](data/full.csv) contain one row per state, seed (2–21) and sample (0–4). Each contact flag requires a minimum interchain heavy-atom distance of at most 5 Å and mean heavy-atom pLDDT of at least 50 for each residue. Pair order is FAM129B then Rab5A. The first four seeds motivated the contact set. The subsequent 16 seeds recovered all four in 56/80 GTP and 57/80 GDP predictions. Aggregate results include the discovery set. The interval uses 50,000 paired resamples of 20 seed differences, with five samples kept together, NumPy seed 20261215 and percentile limits 2.5 and 97.5. Raising the pLDDT threshold to 70 eliminates GDP hits because of A55. That sensitivity limits interpretation.
* [HB comparisons](data/variants.csv) use FAM129B 192–576, full-length numbering (local index + 191), seeds 2–5. The fragment baseline defined persistent pairs in all five initial GTP samples. Recurrence required at least 3/5 samples per new seed within 4 Å and both residue confidence means at least 50. Of 25 original pairs, 23 recurred across all four new GTP seeds. The core retention field excludes the changed residue. Mutant samples and wild-type samples are summarized by group.
* [Controls](data/controls.json) include HB recurrence, protein-only EvoEF differences (variant minus repacked wild type, positive less favorable), fpocket candidates, clash counts from fragment superposition, confidence thresholds and crystal benchmarks. Five original complexes (1Z0K, 1ZBD, 2G77, 3CPH and 4Q9U) passed at rank one. The 4Q9U and 1TU3 conformation swaps failed even after extending to 1,000 poses each. The recovery criterion was at least 50% reference contact recall and ligand Cα RMSD at most 5 Å in the receptor frame.
* [Docking records](data/docking.csv.gz) contain 1,000 ranks for each of eight starting models and four settings. A retains FAM129B 3–593, B retains Rab5A 17–184, AB trims both. Unspecified chains remain intact. The 5 Å geometric contact count uses the four target pairs without a pLDDT filter. Clashes count protein atom pairs closer than 2 Å. Recall and RMSD refer to the corresponding AF3 pose and differ from the four-contact test. The AF3 pose is a hypothesis.

## Figures

From the study directory, run the following with NumPy, Pillow and open-source PyMOL 3.2 available. The label script uses Windows Arial Bold. On other platforms change its font path. Label positions depend on the supplied view and model.

    python scripts/render.py
    python scripts/label.py

The scripts write to structure_figures/. The displayed wild-type structures omit cofactors for clarity. PyMOL uses full-length residue numbers in the images. The fragment file keeps local residue IDs.

## Cluster provenance

The [job files](jobs/) document the original runs on DKUCC. They use site-specific paths, Slurm resources and account settings. For a new deployment, first adapt those settings and prepare AF3 input JSON with aligned sequences and templates. GPU jobs used the AF3 v3.0.1 Apptainer image in inference-only mode. hb.job takes gtp or gdp, variants.job takes a case name from the variant table, and full.job uses cases.txt for seeds 6–21. Use separate working directories with their own inputs and checksums.

The CPU docking run used docking_cases.txt as cases.txt, per-case receptor, ligand, reference and cofactor PDB files, review.py and a tools directory with MEGADOCK and decoygen. The site installation, precomputed AF3 inputs, binaries, raw pose sets and other large intermediates are not bundled. The job files are provenance examples. Only the exported analysis and representative figure inputs are self-contained.

Base revision [ede0ee8](https://github.com/jetyue04/af3-pipeline/tree/ede0ee88d30e4c4adcbea85bcbc394ae217b4794). The [AF3 Output Terms](OUTPUT_TERMS_OF_USE.md) apply to outputs. Cite [Abramson et al. (2024)](https://www.nature.com/articles/s41586-024-07487-w).

