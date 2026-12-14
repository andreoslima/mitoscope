# Scientific, educational and societal impact

**MitoScope — Open Scientific Edition | Research and community context**

MitoScope is an Apache-2.0-licensed scientific application for mitochondrial genome retrieval, annotation-oriented characterization and comparative gene-architecture analysis. Its Recover and MitoBox modules build on previously developed research workflows and provide local Docker-based software, original scientific baselines, documented outputs and tests.

## A documented scientific case: biological invasions in coastal ecosystems

The research article [Lima et al. (2026), *First Complete Mitochondrial Genomes of the Invasive Mussel Perna viridis from Brazil and the Southwestern Atlantic*](https://doi.org/10.3390/biology15141199) reports two complete mitochondrial genome references from invasive green mussels collected in Santa Catarina, Brazil. The study provides curated genetic resources relevant to future comparative research, marine biosecurity and aquaculture monitoring. It emphasizes that the two-specimen dataset is **not sufficient to infer invasion routes or population origin**.

Public reference records: [PZ507420](https://www.ncbi.nlm.nih.gov/nuccore/PZ507420) and [PZ507421](https://www.ncbi.nlm.nih.gov/nuccore/PZ507421).

The project maintainer reports using the predecessor workflows in academic research. **The paper does not explicitly cite the integrated MitoScope release, and no claim is made that this public release reproduces the entire study**. Those distinctions matter for scientific attribution.

## Training researchers and improving access to tools

According to the maintainer, the earlier tools have supported undergraduate Biological Sciences research, including one completed undergraduate thesis and one ongoing project. Public access to source code and documented workflows may help students and resource-constrained laboratories develop skills in bioinformatics, genomic databases, data provenance, reproducibility and scientific visualization. External adoption, downstream package dependencies and teaching outcomes have not yet been independently measured.

## Potential applications and economic relevance

- **Biodiversity and conservation:** reproducible analysis of public mitochondrial references supports taxonomic and comparative research.
- **Biological invasions and marine biosecurity:** accessible genomic-reference workflows can assist research that informs monitoring and future marker evaluation; the software is not itself a validated surveillance or diagnostic service.
- **Biotechnology and research capacity:** reusable software may reduce avoidable manual processing and enable training in computational methods.
- **Aquaculture and coastal management:** better reference data can potentially inform future monitoring and risk research, but the software has no demonstrated economic return or validated operational performance in these sectors.

## Relevance to the UN Sustainable Development Goals

These are **research-alignment statements, not measured SDG outcomes**:

| SDG | Alignment |
| --- | --- |
| [SDG 4 — Quality Education](https://sdgs.un.org/goals/goal4) | Research training, practical bioinformatics skills and reproducible computational workflows. |
| [SDG 9 — Industry, Innovation and Infrastructure](https://sdgs.un.org/goals/goal9) | Open research software and scientific computing capacity with potential innovation applications. |
| [SDG 14 — Life Below Water](https://sdgs.un.org/goals/goal14) | Marine biodiversity, bioinvasion research and reference resources relevant to coastal monitoring. |
| [SDG 15 — Life on Land](https://sdgs.un.org/goals/goal15) | Transferable comparative genomics workflows that can also support terrestrial biodiversity studies; no specific terrestrial outcome is claimed. |
| [SDG 8 — Decent Work and Economic Growth](https://sdgs.un.org/goals/goal8) | Indirect potential through scientific skills and future biotech applications; no realized economic impact is claimed. |

## Open-source status and next evidence milestones

The first public code release is [v1.0.0-rc.1](https://github.com/andreoslima/mitoscope/releases/tag/v1.0.0-rc.1). It is a scientific preview; see [validation limitations](RELEASE_STATUS.md). As of the initial release, the project has not reported measured external adoption or downloads. Future public evidence can include validated external test cases, independent research reuse, issues and accepted contributions, software citations, educational feedback and reproducible benchmark datasets.

Contact and contributions: use the [GitHub issue tracker](https://github.com/andreoslima/mitoscope/issues) and [contribution guide](../CONTRIBUTING.md), without sharing confidential records or access credentials.
