# scReg-Eval

scReg-Eval measures how closely gene graphs from single-cell RNA foundation models align with a chromatin-accessibility and sequence-motif reference, after accounting for co-expression and graph structure. The reference describes proximal regulatory potential.

The article:

> Fu Z<sup>#,*</sup>, Pu X<sup>#</sup>, Yu K, Wang J<sup>*</sup>, Wang S<sup>*</sup>. *A fixed-panel audit of motif-accessibility alignment in single-cell RNA foundation-model gene graphs*. Array 33 (2027) 101566. [doi:10.1016/j.array.2026.101566](https://doi.org/10.1016/j.array.2026.101566)

Its code and results are in [`article_materials/`](article_materials/README.md). This folder contains the source-corrected pipeline, analysis scripts and numerical summaries. The [Zenodo archive](https://doi.org/10.5281/zenodo.21724336) also contains the larger saved randomization arrays and gene graphs. The folder README lists which arrays were saved and which analyses require a rerun.

The analyses cover brain (GSE174367), PBMC and bone marrow (GSE194122). They set the bar for new models: co-expression from the same cells. None of the tested zero-shot readouts was shown to align more closely with the reference than co-expression does.

The other folders keep the first analysis, with 1,200 genes and 446 transcription factors. Its RNA labelled as brain is ascending aorta (GSE213740); for brain, use `article_materials/`. Seven of its thirteen readouts passed the dual-null screen, six with a positive and one with a negative association; none met all five operational criteria. The [rerun instructions](docs/INDEPENDENT_RERUN.md) explain how to recalculate its multiple-testing and sensitivity summaries.

Please cite the article; [CITATION.cff](CITATION.cff) also identifies the software and archive. Public datasets and pretrained weights are available from their original providers.

Original software is licensed under MIT. Results and documentation use CC BY 4.0. Third-party code retains its upstream licences; see [LICENSING.md](LICENSING.md).
