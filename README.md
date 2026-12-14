# MitoScope — Open Scientific Edition

**v1.0 | build 1.0.0-rc.1 | [Apache-2.0](LICENSE)**

Integrated local scientific platform for mitochondrial genome retrieval, characterization, visualization and comparative mitogenomics.

## Modules
- **Recover:** NCBI Entrez taxon/Boolean queries, complete/any/minimum-length modes, batched retrieval, mitochondrial gene characterization, GenBank and Excel exports, optional PubMed references and resumable jobs.
- **MitoBox:** GenBank import or shared library selection, gene normalization, sample ordering, configurable anchors and classes, schematic gene-order/orientation figures, TSV/XLSX tables, count/presence/orientation/length matrices, circular adjacency, four distances, PCoA/NMDS, clustering and heatmaps. Figures are schematic, not physical-scale maps.

## Install on Windows
1. [Download source ZIP](https://github.com/andreoslima/mitoscope/archive/refs/heads/main.zip) or clone the repository.
2. Extract the entire archive into a dedicated directory. Start Docker Desktop in Linux container mode. Internet access is needed to build images and install dependencies.
3. Run `MitoScope.bat`, choose **1 Iniciar** (Start). The launcher builds the containers, creates an installation-specific identity and local port, waits for health checks and opens the browser.
4. In **Sistema**, configure a valid NCBI email and optional API key. Recover or import GenBank records; send selected records to MitoBox. Results are available in **Execuções**.
5. Stop/restart using the launcher. Preserve the volume, .env and .installation-id.

Docker Compose uses FastAPI, a separate worker, SQLite and Nginx. No host Python/Node or paid AI service is required. Current interface: Portuguese (Brazil). See [user guide](docs/USER_GUIDE.md).

## Research context
The platform integrates earlier Recover V18 and MitoBox V13 workflows. The retrieval project dates to 2025; the integrated edition was developed in December 2026. The founder reports prior research use, including one completed and one ongoing undergraduate Biological Sciences project.

Related publication: Lima et al. (2026), *First Complete Mitochondrial Genomes of the Invasive Mussel Perna viridis from Brazil and the Southwestern Atlantic*, Biology 15(14), 1199. [DOI](https://doi.org/10.3390/biology15141199). Public example records: [PZ507420](https://www.ncbi.nlm.nih.gov/nuccore/PZ507420), [PZ507421](https://www.ncbi.nlm.nih.gov/nuccore/PZ507421). This is related research, not a claim that the paper names MitoScope or that the integrated release reproduces the entire study.

## Validation
The founder reports successful local functional testing. Fifteen automated tests passed in a fresh Linux execution during publication review using synthetic records and mocked NCBI responses. Full scientific parity, live NCBI in the review environment, exhaustive Windows/Docker validation and security testing are not independently certified. Scientific preview: review annotations and outputs before drawing conclusions.

## Documentation
- [User guide](docs/USER_GUIDE.md)
- [Scientific background](docs/SCIENTIFIC_BACKGROUND.md)
- [Scientific, educational and societal impact / SDGs](docs/IMPACT_AND_SDG.md)
- [Validation and provenance](docs/RELEASE_STATUS.md)
- [Third-party licenses](docs/THIRD_PARTY.md)
- [Português](docs/README.pt-BR.md)
- [Contributing](CONTRIBUTING.md)
- [Citation metadata](CITATION.cff)

No primer design or unrelated proprietary modules are included. Source and scientific baselines are provided for reproducibility. Cite the software version and relevant research.
