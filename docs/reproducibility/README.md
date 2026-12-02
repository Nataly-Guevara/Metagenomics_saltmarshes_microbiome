# Reproducibility guide

This guide provides a structure for documenting the provenance of analysis files and supporting evidence. The existing scripts and project folders are retained. This is not a certification that the analyses have been rerun.

## Repository layout

| Location | Purpose |
| --- | --- |
| [metagenomics_project/01_metadata](../../metagenomics_project/01_metadata/) | Release-approved sample metadata and data dictionaries |
| [metagenomics_project/02_qc](../../metagenomics_project/02_qc/) | Quality-control summaries, where approved for release |
| [stats_and_analysis/scripts](../../stats_and_analysis/scripts/) | Analysis-specific scripts; preprocessing reference scripts are under 90_preprocessing_reference |
| [stats_and_analysis/inputs](../../stats_and_analysis/inputs/) | Approved analysis-ready inputs and references to archived data |
| [stats_and_analysis/outputs](../../stats_and_analysis/outputs/) | Verified numerical outputs and figure source data organised by analysis |
| [Supplementary information](../supplementary/README.md) | Index of release-approved supplementary evidence |

## Traceability

For each retained analysis:

1. Identify its analytical unit, sample subset and input version.
2. Identify the exact generating script, software versions, parameters and random seed, where applicable.
3. Record the numerical output, figure source data and checks performed.
4. Link the output to the corresponding manuscript method, result and supplementary item when these are finalised.
5. Record file provenance using the manifests below. Only release-approved records and files belong in this public repository.

Use descriptive analysis IDs and keep them stable if manuscript section or supplementary numbers change. Preserve earlier script versions; designate final scripts only when their provenance is established.

## Manifests

- [Analysis manifest](analysis_manifest.tsv): analysis-to-script/input/output links, verification status, and manuscript cross-references.
- [File manifest](file_manifest.tsv): file paths, provenance, SHA-256 checksums, file roles and access locations.

These files are header-only templates. A verified output is one whose provenance and values have been checked against the relevant analysis; a reproduced output additionally requires a documented successful rerun. Neither designation should be assigned solely on the basis of a filename.

Raw reads, large intermediate files, private records and unpublished material not approved for public release remain in their appropriate local or archival locations. Public branches are not private storage. Do not commit credentials, personal paths, allocation identifiers or restricted metadata.
