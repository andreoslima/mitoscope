# MitoScope

**MitoScope v1.0 — Open Scientific Edition**

Integrated scientific platform for mitochondrial genome retrieval, characterization, visualization and comparative mitogenomics.

> **Publication status:** The first local version has been functionally tested by the project founder. This repository is being prepared for distribution; the verified installation archive, source code, license and release-specific validation records have not yet been published here. Do not use this repository as an installation source until those materials are available.

## Scientific motivation

Mitochondrial genomes provide a valuable resource for comparative genomics, evolutionary biology, biodiversity research and molecular systematics. Retrieving public records, standardizing their annotations and preparing comparative gene-order figures can involve repetitive manual work. MitoScope brings two previously developed scientific workflows together in a local application.

## Scientific modules

| Module | Purpose |
| --- | --- |
| **Recover** | Retrieval of mitochondrial genome records and associated metadata from NCBI, with gene characterization and structured exports. |
| **MitoBox** | Comparative visualization of mitochondrial gene architecture, gene order and orientation, and associated analytical outputs. |

The design connects the two modules through a shared mitogenome library and also supports independent GenBank input for comparative analysis. The implementation is based on the earlier Recover V18 and MitoBox V13 scientific tools. See [scientific background](docs/SCIENTIFIC_BACKGROUND.md) for the distinction between documented research applications and release-specific validation.

## Distribution and reproducibility

MitoScope is designed for local execution using Docker, with a Windows launcher and container-managed dependencies. No paid AI service is required by the project design. The distribution is intended to contain the application source, container definitions, installation documentation and a versioned ZIP archive.

Exact installation commands, supported versions, available export formats and test results will be documented against the verified release rather than inferred from development requirements.

## Research context

The project founder reports previous use of the underlying tools in mitochondrial genomics research, including undergraduate research in Biological Sciences (one completed and one ongoing final-year project). The following publication and public GenBank accessions provide scientific context:

- Lima et al. (2026). *First Complete Mitochondrial Genomes of the Invasive Mussel Perna viridis from Brazil and the Southwestern Atlantic*. Biology, 15(14), 1199. [DOI: 10.3390/biology15141199](https://doi.org/10.3390/biology15141199).
- NCBI GenBank: [PZ507420](https://www.ncbi.nlm.nih.gov/nuccore/PZ507420) and [PZ507421](https://www.ncbi.nlm.nih.gov/nuccore/PZ507421).

The publication is related scientific evidence, not a claim that it cites MitoScope by name or that the integrated release reproduces the entire study.

## Scope and limitations

The scientific edition focuses on mitochondrial genome retrieval and comparative analysis. Primer design and unrelated proprietary modules are outside its scope. Annotation quality depends on the underlying records; automated characterization and comparative figures require scientific interpretation. NCBI access is subject to its service policies.

## Documentation

- [Scientific background and public reference data](docs/SCIENTIFIC_BACKGROUND.md)
- [Release and validation status](docs/RELEASE_STATUS.md)
- [Português (Brasil)](docs/README.pt-BR.md)
- [Contribution guidelines](CONTRIBUTING.md)

## Citation and licensing

Please reference the related scientific publication when relevant to your research. A software-specific citation and license will be provided with the verified distribution. Public repository visibility alone does not grant an open-source license; the license is pending confirmation by the rights holder.
