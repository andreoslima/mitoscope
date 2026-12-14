# User guide

## Start and stop
Docker Desktop, Linux containers. Extract the entire ZIP, run MitoScope.bat, choose 1 Iniciar. Menu: 2 Parar, 3 Reiniciar, 4 Diagnóstico, 0 Sair. Preserve .env and .installation-id (persistent volume and port). Do not run global Docker prune or delete volumes.

## Recover
Configure NCBI email and optional key in Sistema. Request limits: 3/s without key, 10/s with key. Enter taxon/Boolean expression, mode, maximum records and batch size. Defaults: Procellariiformes, 500 records, batch 50, minimum 15,000 bp, Excel enabled. Optional species/aggregate GenBank and PubMed references. Internal storage is independent of export selection. Partial jobs indicate missing records/references; resume retrieves missing accessions.

## Library and MitoBox
Import .gb/.gbk/.gbff/.genbank or select recovered records. Limits: 20 MiB/file, 200 MiB/batch, 300 files/batch. Hash-based duplicate detection. Edit sample order, labels, selection and highlighting. Choose anchor, width, DPI, classes, genes, synonyms JSON, titles, caption, formats and analyses. Defaults: ATP6, sqrt width, 450 DPI, SVG/PDF and TSV. Figure selection and analysis selection are separate. Figures are schematic. Preview uses default synonyms; job-specific synonyms apply to generation. Outputs available individually or in a job ZIP.

## Limitations
MitoBox resume reruns generation; cancellation is cooperative. Credentials stored locally with restricted permissions but not encrypted at rest. Project export is not a full backup; preserve Docker volume for complete backup. No automated full restore. Distance calculations omitted above 800 samples; heatmap and raster limits apply; XLSX truncates at 250,000 rows/sheet (use TSV for complete data). Review warnings and scientific outputs.
