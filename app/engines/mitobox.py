# -*- coding: utf-8 -*-
"""
MITOGENOME GENE ORDER SCHEMATIC - JUPYTER ONE-CELL GUI - V11_LAYOUT_GENE_FILTERS_ORGANIZED_OUTPUTS
========================================================

Cole todo este código em UMA ÚNICA célula do Jupyter Notebook e execute.
Uma interface gráfica será aberta para carregar arquivos GenBank (.gb/.gbk/.gbff),
selecionar amostras, escolher gene âncora, definir ordem/nomes e gerar figuras
esquemáticas de ordem gênica mitocondrial em SVG/PDF/PNG/TIFF/JPG. A interface
também permite ordenar a tabela pelas colunas, editar a ordem por duplo clique,
gerar um caption externo em TXT e, opcionalmente, gerar uma versão da figura
com marcação de orientação dos genes, tabelas completas em TSV/XLSX e um módulo
exploratório para arquitetura mitogenômica: matrizes de contagem, orientação, tamanhos,
adjacências, distâncias, boxplots, heatmaps, PCoA/NMDS opcional, Venn/UpSet simplificado
e árvore/heatmap hierárquico. Esta versão usa abas, painel direito mais amplo e salvamento seguro de figuras para reduzir risco de erro de memória.

A figura é intencionalmente ESQUEMÁTICA, não em escala real de pb. Os blocos são
comprimidos para manter tRNAs e genes pequenos legíveis, em estilo semelhante a
figuras de ordem gênica publicadas em artigos de mitogenomas.

Dependências:
    pip install biopython matplotlib openpyxl numpy
    Opcional para algumas análises: pip install scipy scikit-learn
"""

from __future__ import annotations

import csv
import gc
import math
import os
import re
import sys
import traceback
import warnings
from collections import Counter, defaultdict
from statistics import mean, median
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterable, Optional

# Matplotlib em modo não interativo: ideal para salvar figuras a partir da GUI.
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle
    from matplotlib.backends.backend_pdf import PdfPages
except Exception as exc:
    raise RuntimeError("Não foi possível importar matplotlib. Instale com: pip install matplotlib") from exc

try:
    from Bio import SeqIO
    from Bio.SeqFeature import CompoundLocation
except Exception as exc:
    raise RuntimeError("Não foi possível importar BioPython. Instale com: pip install biopython") from exc

# Dependências opcionais para análises exploratórias.
try:
    import numpy as np
except Exception:
    np = None

try:
    import openpyxl
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.worksheet.table import Table, TableStyleInfo
    from openpyxl.utils import get_column_letter
except Exception:
    openpyxl = None
    Workbook = None
    Font = PatternFill = Alignment = Table = TableStyleInfo = get_column_letter = None

try:
    from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
    from scipy.spatial.distance import squareform
except Exception:
    linkage = leaves_list = dendrogram = squareform = None

try:
    from sklearn.manifold import MDS
except Exception:
    MDS = None


# =============================================================================
# 1. PALETA E NORMALIZAÇÃO DE NOMES
# =============================================================================

GENE_COLORS = {
    "ATP6": "#F7F3EA",   # near-white/cream
    "ATP8": "#D8EB45",   # yellow-green
    "Cytb": "#F04B24",   # red-orange
    "COX1": "#A9C884",   # sage green
    "COX2": "#8D9149",   # olive
    "COX3": "#13A878",   # emerald/teal
    "ND1": "#F3AA35",    # orange
    "ND2": "#00A6C8",    # cyan-blue
    "ND3": "#6F8588",    # slate gray-blue
    "ND4": "#696C92",    # blue-purple
    "ND4L": "#8C351F",   # brick brown
    "ND5": "#5C516F",    # dark purple
    "ND6": "#F09362",    # salmon
    "12S": "#F6EC00",    # bright yellow
    "16S": "#F2C300",    # golden yellow
    "tRNA": "#FFFFFF",   # white boxes with black outlines
    "HYP": "#D9D9D9",     # hypothetical protein
    "other": "#D9D9D9",
}


# Limites de segurança para evitar figuras gigantes que travam o Matplotlib/Windows.
# A figura esquemática continua possível para subconjuntos; para centenas/milhares
# de GBKs, recomenda-se usar o módulo analítico sem gerar imagem de todos os registros.
MAX_AUTO_FIGURE_RECORDS = 120  # usado apenas para aviso/confirmacao; não bloqueia a geração
MAX_DISTANCE_RECORDS = 800
MAX_RENDER_PIXELS = 45_000_000


def safe_render_dpi(fig_w: float, fig_h: float, requested_dpi: int | float, max_pixels: int = MAX_RENDER_PIXELS) -> int:
    """Reduz automaticamente o DPI quando a combinação tamanho x DPI criaria imagem enorme."""
    try:
        req = int(float(requested_dpi))
    except Exception:
        req = 300
    req = max(72, min(req, 600))
    area = max(float(fig_w) * float(fig_h), 0.01)
    if area * (req ** 2) <= max_pixels:
        return req
    safe = int(math.sqrt(max_pixels / area))
    return max(72, min(req, safe))


def save_figure_safely(fig, out: Path | str, requested_dpi: int | float = 300, bbox_inches: str = "tight", pad_inches: float | None = None) -> None:
    """Salva figura com DPI seguro para evitar ArrayMemoryError em figuras/heatmaps grandes."""
    fig_w, fig_h = fig.get_size_inches()
    safe_dpi = safe_render_dpi(fig_w, fig_h, requested_dpi)
    if Path(out).suffix.lower() in {".png", ".tiff", ".tif", ".jpg", ".jpeg"} and fig_w * fig_h * safe_dpi ** 2 > MAX_RENDER_PIXELS:
        raise ValueError("Figura raster excede o limite de 45 milhões de pixels mesmo a 72 DPI; reduza amostras ou use SVG/PDF.")
    kwargs = {"dpi": safe_dpi, "bbox_inches": bbox_inches}
    if pad_inches is not None:
        kwargs["pad_inches"] = pad_inches
    fig.savefig(out, **kwargs)

# Ordem lógica para apresentar genes no seletor de gene âncora.
ANCHOR_PRIORITY = [
    "ATP6", "ATP8", "Cytb", "COX1", "COX2", "COX3",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "12S", "16S", "HYP",
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
    "Leu", "Leu1", "Leu2", "Lys", "Met", "Phe", "Pro", "Ser", "Ser1", "Ser2",
    "Thr", "Trp", "Tyr", "Val",
]

AA_1_TO_3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}

AA_3_TO_3 = {
    "ALA": "Ala", "ARG": "Arg", "ASN": "Asn", "ASP": "Asp", "CYS": "Cys",
    "GLN": "Gln", "GLU": "Glu", "GLY": "Gly", "HIS": "His", "ILE": "Ile",
    "LEU": "Leu", "LYS": "Lys", "MET": "Met", "PHE": "Phe", "PRO": "Pro",
    "SER": "Ser", "THR": "Thr", "TRP": "Trp", "TYR": "Tyr", "VAL": "Val",
}

AA_LONG_TO_3 = {
    "alanine": "Ala", "arginine": "Arg", "asparagine": "Asn", "aspartic": "Asp",
    "aspartate": "Asp", "cysteine": "Cys", "glutamine": "Gln", "glutamic": "Glu",
    "glutamate": "Glu", "glycine": "Gly", "histidine": "His", "isoleucine": "Ile",
    "leucine": "Leu", "lysine": "Lys", "methionine": "Met", "phenylalanine": "Phe",
    "proline": "Pro", "serine": "Ser", "threonine": "Thr", "tryptophan": "Trp",
    "tyrosine": "Tyr", "valine": "Val",
}

GBK_EXTENSIONS = {".gb", ".gbk", ".gbff", ".genbank"}


# Tesauro interno ampliado para reconhecer variantes comuns de nomes mitocondriais.
# Um arquivo externo opcional chamado mito_gene_synonyms.json pode ser colocado na pasta
# de execução do notebook para acrescentar/ajustar sinônimos sem alterar o código.
BUILTIN_GENE_SYNONYMS = {
    # Protein-coding genes
    "cox1": "COX1", "coxi": "COX1", "coi": "COX1", "co1": "COX1", "cox i": "COX1",
    "cytochrome c oxidase subunit i": "COX1", "cytochrome oxidase subunit i": "COX1",
    "cytochrome c oxidase subunit 1": "COX1", "cytochrome oxidase subunit 1": "COX1",
    "cox2": "COX2", "coxii": "COX2", "coii": "COX2", "co2": "COX2", "cox ii": "COX2",
    "cytochrome c oxidase subunit ii": "COX2", "cytochrome oxidase subunit ii": "COX2",
    "cytochrome c oxidase subunit 2": "COX2", "cytochrome oxidase subunit 2": "COX2",
    "cox3": "COX3", "coxiii": "COX3", "coiii": "COX3", "co3": "COX3", "cox iii": "COX3",
    "cytochrome c oxidase subunit iii": "COX3", "cytochrome oxidase subunit iii": "COX3",
    "cytochrome c oxidase subunit 3": "COX3", "cytochrome oxidase subunit 3": "COX3",
    "cob": "Cytb", "cytb": "Cytb", "cytochrome b": "Cytb", "apocytochrome b": "Cytb",
    "cytochrome b gene": "Cytb", "cytochrome b protein": "Cytb",
    "atp6": "ATP6", "atpase6": "ATP6", "atpase 6": "ATP6", "atp synthase subunit 6": "ATP6",
    "atp synthase f0 subunit 6": "ATP6", "atp synthase fo subunit 6": "ATP6",
    "atp8": "ATP8", "atpase8": "ATP8", "atpase 8": "ATP8", "atp synthase subunit 8": "ATP8",
    "atp synthase f0 subunit 8": "ATP8", "atp synthase fo subunit 8": "ATP8",
    "nad1": "ND1", "nd1": "ND1", "nadh1": "ND1", "nadh dehydrogenase subunit 1": "ND1",
    "nad2": "ND2", "nd2": "ND2", "nadh2": "ND2", "nadh dehydrogenase subunit 2": "ND2",
    "nad3": "ND3", "nd3": "ND3", "nadh3": "ND3", "nadh dehydrogenase subunit 3": "ND3",
    "nad4": "ND4", "nd4": "ND4", "nadh4": "ND4", "nadh dehydrogenase subunit 4": "ND4",
    "nad4l": "ND4L", "nd4l": "ND4L", "nadh4l": "ND4L", "nadh dehydrogenase subunit 4l": "ND4L",
    "nad5": "ND5", "nd5": "ND5", "nadh5": "ND5", "nadh dehydrogenase subunit 5": "ND5",
    "nad6": "ND6", "nd6": "ND6", "nadh6": "ND6", "nadh dehydrogenase subunit 6": "ND6",
    "hypothetical protein": "HYP", "hypothetical proteins": "HYP", "predicted protein": "HYP",
    "uncharacterized protein": "HYP", "unknown protein": "HYP",
    # Ribosomal RNAs
    "rrns": "12S", "rns": "12S", "12s": "12S", "12s rrna": "12S", "12s ribosomal rna": "12S",
    "small ribosomal rna": "12S", "small subunit ribosomal rna": "12S", "s-rrna": "12S", "s rrna": "12S",
    "rrnl": "16S", "rnl": "16S", "16s": "16S", "16s rrna": "16S", "16s ribosomal rna": "16S",
    "large ribosomal rna": "16S", "large subunit ribosomal rna": "16S", "l-rrna": "16S", "l rrna": "16S",
}
_GENE_SYNONYM_CACHE = None


def _canonical_output_label(value: str) -> str:
    compact = normalize_token(value)
    if compact in {"CYTB", "COB", "CYTOCHROMEB"}:
        return "Cytb"
    if compact in {"RRNS", "RNS", "SRRNA", "12S", "12SRRNA"}:
        return "12S"
    if compact in {"RRNL", "RNL", "LRRNA", "16S", "16SRRNA"}:
        return "16S"
    if compact in {"COXI", "COX1", "COI", "CO1"}:
        return "COX1"
    if compact in {"COXII", "COX2", "COII", "CO2"}:
        return "COX2"
    if compact in {"COXIII", "COX3", "COIII", "CO3"}:
        return "COX3"
    if compact in {"ATPASE6", "ATP6"}:
        return "ATP6"
    if compact in {"ATPASE8", "ATP8"}:
        return "ATP8"
    m = re.match(r"^(?:NADH?|ND)([1-6])(L?)$", compact)
    if m:
        return f"ND{m.group(1)}{m.group(2)}"
    if compact in {"HYPOTHETICALPROTEIN", "PREDICTEDPROTEIN", "UNCHARACTERIZEDPROTEIN", "UNKNOWNPROTEIN"}:
        return "HYP"
    return str(value).strip()


def load_gene_synonyms() -> dict[str, str]:
    global _GENE_SYNONYM_CACHE
    if _GENE_SYNONYM_CACHE is not None:
        return _GENE_SYNONYM_CACHE
    syn = {str(k).lower().strip(): _canonical_output_label(v) for k, v in BUILTIN_GENE_SYNONYMS.items()}
    # Chaves compactas adicionais, úteis quando o GenBank usa variações como COX_1, COX-I etc.
    for k, v in list(syn.items()):
        syn.setdefault(normalize_token(k).lower(), v)
    try:
        import json
        for cand in [Path.cwd() / "mito_gene_synonyms.json", Path("mito_gene_synonyms.json")]:
            if cand.is_file():
                data = json.loads(cand.read_text(encoding="utf-8"))
                if isinstance(data, dict):
                    for k, v in data.items():
                        if k is None or v is None:
                            continue
                        syn[str(k).lower().strip()] = _canonical_output_label(str(v))
                        syn[normalize_token(str(k)).lower()] = _canonical_output_label(str(v))
                break
    except Exception:
        pass
    _GENE_SYNONYM_CACHE = syn
    return syn


def synonym_lookup(raw: str) -> Optional[str]:
    text = str(raw or "").strip()
    if not text:
        return None
    syn = load_gene_synonyms()
    low = text.lower().strip()
    compact_low = normalize_token(text).lower()
    if low in syn:
        return syn[low]
    if compact_low in syn:
        return syn[compact_low]
    # Busca por frases completas, priorizando sinônimos mais longos para evitar matches curtos demais.
    padded = f" {low} "
    for key in sorted(syn, key=len, reverse=True):
        if len(key) < 3:
            continue
        if " " in key or "-" in key:
            if f" {key} " in padded:
                return syn[key]
    return None


@dataclass
class GeneFeature:
    label: str
    feature_type: str
    start: int
    end: int
    length: int
    strand: Optional[int]
    raw_name: str
    base_trna_label: Optional[str] = None
    trna_suffix_present: bool = False
    location_text: str = ""
    is_compound: bool = False
    parts_count: int = 1
    crosses_origin: bool = False


@dataclass
class MitogenomeRecord:
    path: Path
    record_id: str
    accession_label: str
    organism_label: str
    genome_length: int
    features: list[GeneFeature]


@dataclass
class SampleItem:
    record: MitogenomeRecord
    order: int
    selected: bool = True
    highlight: bool = False
    display_organism: str = ""
    display_accession: str = ""

    def __post_init__(self):
        if not self.display_organism:
            self.display_organism = self.record.organism_label
        if not self.display_accession:
            self.display_accession = self.record.accession_label

    @property
    def path(self) -> Path:
        return self.record.path

    def as_plot_record(self) -> MitogenomeRecord:
        return replace(
            self.record,
            organism_label=self.display_organism.strip() or self.record.organism_label,
            accession_label=self.display_accession.strip() or self.record.accession_label,
        )


def normalize_token(text: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(text).upper())


def first_qualifier(qualifiers: dict, keys: Iterable[str]) -> str:
    for key in keys:
        value = qualifiers.get(key)
        if value:
            return str(value[0])
    return ""


def canonical_cds_label(raw: str) -> str:
    text = str(raw or "").strip()
    low = text.lower()
    token = normalize_token(text)
    # Abrevia anotação longa de "hypothetical protein" para manter a figura limpa.
    # A explicação é incluída automaticamente no caption externo quando HYP estiver presente.
    if ("hypothetical" in low and "protein" in low) or token in {"HYPOTHETICALPROTEIN", "HYPOTHETICALPROTEINS"}:
        return "HYP"
    if token in {"PREDICTEDPROTEIN", "UNCHARACTERIZEDPROTEIN", "UNKNOWNPROTEIN"}:
        return "HYP"
    mapped = synonym_lookup(text)
    if mapped:
        return mapped
    return text if text else "CDS"


def canonical_rrna_label(raw: str) -> str:
    text = str(raw or "").strip()
    token = normalize_token(text)
    low = text.lower()
    mapped = synonym_lookup(text)
    if mapped in {"12S", "16S"}:
        return mapped
    if token in {"RRNS", "RNS", "12S", "12SRRNA", "SRRNA"} or "small subunit" in low or "small ribosomal" in low or "12s" in low or "s-rrna" in low:
        return "12S"
    if token in {"RRNL", "RNL", "16S", "16SRRNA", "LRRNA"} or "large subunit" in low or "large ribosomal" in low or "16s" in low or "l-rrna" in low:
        return "16S"
    return text if text else "rRNA"


def canonical_trna_label(raw: str) -> tuple[str, str, bool]:
    text = str(raw or "").strip()
    low = text.lower()

    # Casos clássicos de duplicação de Leu/Ser anotados por anticódon.
    # Mantemos o padrão visual Leu1/Leu2 e Ser1/Ser2; depois a função de sufixos
    # ainda corrige registros que só tenham Leu/Ser duplicados sem anticódon explícito.
    if "leu" in low and ("uur" in low or "taa" in low or "trnl1" in low or "trn-l1" in low):
        return "Leu1", "Leu", True
    if "leu" in low and ("cun" in low or "tag" in low or "trnl2" in low or "trn-l2" in low):
        return "Leu2", "Leu", True
    if "ser" in low and ("ucn" in low or "tga" in low or "trns1" in low or "trn-s1" in low):
        return "Ser1", "Ser", True
    if "ser" in low and ("agn" in low or "gct" in low or "trns2" in low or "trn-s2" in low):
        return "Ser2", "Ser", True

    # tRNA-Arg / transfer RNA-Leu etc.; process before trnX to avoid "tRNA-Arg" -> trnA.
    m = re.search(r"(?:tRNA|transfer\s+RNA)\s*[-_ ]?([A-Za-z]{3,})\s*([0-9]*)", text, re.IGNORECASE)
    if m:
        code = m.group(1).upper()[:3]
        if code in AA_3_TO_3:
            base = AA_3_TO_3[code]
            suffix = m.group(2) or ""
            return base + suffix, base, bool(suffix)

    for long_name, aa3 in AA_LONG_TO_3.items():
        if long_name in low:
            suffix_match = re.search(long_name + r"\s*[-_ ]?([0-9]+)", low)
            suffix = suffix_match.group(1) if suffix_match else ""
            return aa3 + suffix, aa3, bool(suffix)

    # trnA, trnL1, trn-S2, tRNA-L etc.
    m = re.search(r"(?:^|[^A-Za-z])trn\s*[-_ ]?([ARNDCQEGHILKMFPSTWYV])\s*([0-9]*)", text, re.IGNORECASE)
    if m:
        base = AA_1_TO_3.get(m.group(1).upper(), m.group(1).upper())
        suffix = m.group(2) or ""
        return base + suffix, base, bool(suffix)

    m = re.search(r"tRNA\s*[-_ ]?([ARNDCQEGHILKMFPSTWYV])\s*([0-9]*)", text, re.IGNORECASE)
    if m:
        base = AA_1_TO_3.get(m.group(1).upper(), m.group(1).upper())
        suffix = m.group(2) or ""
        return base + suffix, base, bool(suffix)

    return text if text else "tRNA", text if text else "tRNA", False


def feature_location_metadata(feature) -> tuple[int, int, int, str, bool, int, bool]:
    """Extrai coordenadas e metadados da localização no GenBank.

    As coordenadas são mantidas em base 0 internamente para compatibilidade com
    BioPython. Na tabela exportada, o início é convertido para base 1. Para
    features compostas, como genes anotados com join() atravessando a origem,
    o primeiro segmento escrito no GBK é preservado como referência de ordenação.
    """
    location = feature.location
    length = int(len(location))
    location_text = str(location)
    is_compound = isinstance(location, CompoundLocation)
    parts_count = len(location.parts) if is_compound else 1
    crosses_origin = False

    if is_compound:
        parts = list(location.parts)
        # Para ordenação linear, mantém o primeiro segmento como escrito no GBK.
        start = int(parts[0].start)
        end = int(parts[-1].end)
        part_starts = [int(p.start) for p in parts]
        # Em mitogenomas circulares, join(final..N,1..início) geralmente fica com
        # segmentos fora da ordem crescente ou com end < start.
        crosses_origin = (part_starts != sorted(part_starts)) or (end < start)
    else:
        start = int(location.start)
        end = int(location.end)

    return start, end, length, location_text, is_compound, parts_count, crosses_origin


def feature_start_end_length(feature) -> tuple[int, int, int]:
    """Compatibilidade com versões anteriores."""
    start, end, length, *_ = feature_location_metadata(feature)
    return start, end, length


def clean_accession(rec_id: str, path: Path) -> str:
    text = f"{rec_id} {path.name}"
    m = re.search(r"(LGM[-_]?\d+)", text, re.IGNORECASE)
    if m:
        return m.group(1).replace("_", "-").upper()
    m = re.search(r"([A-Z]{1,3}_?\d{5,9}(?:\.\d+)?)", rec_id)
    if m:
        return m.group(1)
    m = re.search(r"([A-Z]{1,3}_?\d{5,9}(?:\.\d+)?)", path.stem)
    if m:
        return m.group(1)
    return rec_id[:28]


def add_trna_suffixes_when_needed(features: list[GeneFeature]) -> list[GeneFeature]:
    base_counts: dict[str, int] = {}
    for f in features:
        if f.feature_type == "tRNA" and f.base_trna_label:
            base_counts[f.base_trna_label] = base_counts.get(f.base_trna_label, 0) + 1

    seen: dict[str, int] = {}
    out: list[GeneFeature] = []
    for f in features:
        if (
            f.feature_type == "tRNA"
            and f.base_trna_label
            and base_counts.get(f.base_trna_label, 0) > 1
            and not f.trna_suffix_present
        ):
            seen[f.base_trna_label] = seen.get(f.base_trna_label, 0) + 1
            f = replace(f, label=f"{f.base_trna_label}{seen[f.base_trna_label]}", trna_suffix_present=True)
        out.append(f)
    return out


def parse_genbank(path: Path) -> MitogenomeRecord:
    path = Path(path)
    records = list(SeqIO.parse(str(path), "genbank"))
    if not records:
        raise ValueError(f"Nenhum registro GenBank foi encontrado em: {path}")
    rec = records[0]

    organism = rec.annotations.get("organism") or rec.annotations.get("source") or rec.description or rec.id
    organism = str(organism).replace("mitochondrion", "").replace("complete genome", "").strip(" ,;.")
    if not organism:
        organism = path.stem

    features: list[GeneFeature] = []
    for feature in rec.features:
        if feature.type not in {"CDS", "tRNA", "rRNA"}:
            continue

        raw = first_qualifier(feature.qualifiers, ["gene", "product", "locus_tag", "note"])
        start, end, length, location_text, is_compound, parts_count, crosses_origin = feature_location_metadata(feature)

        if feature.type == "CDS":
            label = canonical_cds_label(raw)
            base_trna, suffix_present = None, False
        elif feature.type == "rRNA":
            label = canonical_rrna_label(raw)
            base_trna, suffix_present = None, False
        else:
            label, base_trna, suffix_present = canonical_trna_label(raw)

        features.append(
            GeneFeature(
                label=label,
                feature_type=feature.type,
                start=start,
                end=end,
                length=length,
                strand=feature.location.strand,
                raw_name=raw,
                base_trna_label=base_trna,
                trna_suffix_present=suffix_present,
                location_text=location_text,
                is_compound=is_compound,
                parts_count=parts_count,
                crosses_origin=crosses_origin,
            )
        )

    if not features:
        raise ValueError(f"O arquivo não possui features CDS/tRNA/rRNA reconhecíveis: {path.name}")

    features.sort(key=lambda f: (f.start, f.end))
    features = add_trna_suffixes_when_needed(features)

    return MitogenomeRecord(
        path=path,
        record_id=rec.id,
        accession_label=clean_accession(rec.id, path),
        organism_label=organism,
        genome_length=len(rec.seq),
        features=features,
    )


# =============================================================================
# 2. DESENHO DA FIGURA
# =============================================================================


def rotate_to_start_gene(features: list[GeneFeature], start_gene: str | None = "ATP6") -> list[GeneFeature]:
    if not features or not start_gene:
        return list(features)
    start_gene_norm = normalize_token(start_gene)
    for i, feature in enumerate(features):
        if normalize_token(feature.label) == start_gene_norm:
            return features[i:] + features[:i]
    return list(features)


def strand_symbol(strand: Optional[int]) -> str:
    if strand == 1:
        return "+"
    if strand == -1:
        return "-"
    return "?"


def strand_label(strand: Optional[int]) -> str:
    if strand == 1:
        return "forward"
    if strand == -1:
        return "reverse"
    return "unknown"


def orientation_marker(feature: GeneFeature, mode: str = "none") -> str:
    """Define o marcador visual de orientação.

    none          = não mostra marcadores;
    negative_only = mostra apenas genes na fita reversa, evitando poluir a figura;
    all           = mostra orientação para todos os genes.
    """
    mode = (mode or "none").strip().lower()
    if mode in {"none", "off", "false", "0"}:
        return ""
    if mode == "negative_only":
        return "←" if feature.strand == -1 else ""
    if mode == "all":
        if feature.strand == 1:
            return "→"
        if feature.strand == -1:
            return "←"
        return "?"
    return ""


def pct(value: float, total: float) -> float:
    return round((float(value) / float(total) * 100.0), 6) if total else 0.0


def schematic_width(feature: GeneFeature, mode: str = "sqrt") -> float:
    """Largura esquemática. Não representa escala real em pares de bases."""
    if mode == "fixed_by_class":
        if feature.feature_type == "tRNA":
            return 0.42
        if feature.label in {"ATP8", "ND4L"}:
            return 0.72
        if feature.label in {"ND3", "ND6"}:
            return 0.90
        if feature.feature_type == "rRNA":
            return 1.20 if feature.label == "12S" else 1.45
        return 1.55

    # Compressão por raiz quadrada: preserva alguma informação relativa, mas mantém legibilidade.
    if feature.feature_type == "tRNA":
        return 0.43
    width = math.sqrt(max(feature.length, 1)) / 25.0
    if feature.label in {"ATP8"}:
        return max(width, 0.62)
    if feature.label in {"ND4L", "ND3"}:
        return max(width, 0.78)
    if feature.feature_type == "rRNA":
        return max(width, 1.06)
    return max(width, 0.95)


def color_for_feature(feature: GeneFeature) -> str:
    if feature.feature_type == "tRNA":
        return GENE_COLORS["tRNA"]
    return GENE_COLORS.get(feature.label, GENE_COLORS["other"])


def readable_text_color(hex_color: str) -> str:
    hex_color = hex_color.lstrip("#")
    if len(hex_color) != 6:
        return "black"
    r = int(hex_color[0:2], 16) / 255
    g = int(hex_color[2:4], 16) / 255
    b = int(hex_color[4:6], 16) / 255
    luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "white" if luminance < 0.42 else "black"


def row_total_width(features: list[GeneFeature], gap: float, width_mode: str) -> float:
    if not features:
        return 0
    return sum(schematic_width(f, width_mode) for f in features) + gap * (len(features) - 1)


def draw_gene_order_schematic(
    records: list[MitogenomeRecord],
    output_prefix: str | Path,
    formats: Iterable[str] = ("svg", "pdf"),
    start_gene: str | None = "ATP6",
    width_mode: str = "sqrt",
    title: Optional[str] = None,
    subtitle: Optional[str] = None,
    highlight_patterns: Optional[list[str]] = None,
    highlight_indices: Optional[set[int]] = None,
    show_scale_note: bool = False,
    show_legend: bool = False,
    dpi: int = 450,
    orientation_mode: str = "none",
) -> list[Path]:
    if not records:
        raise ValueError("Nenhum registro foi fornecido.")

    highlight_patterns = highlight_patterns or []
    highlight_indices = highlight_indices or set()
    rotated = [rotate_to_start_gene(r.features, start_gene=start_gene) for r in records]

    gap = 0.075
    box_h = 0.54
    row_gap = 1.05
    left_margin_units = 4.5
    max_w = max(row_total_width(flist, gap, width_mode) for flist in rotated)

    # Tamanho automático, adequado para manuscrito e para múltiplas amostras.
    fig_w = max(12.0, min(24.0, 6.2 + max_w * 0.34))
    fig_h = max(2.8, 1.20 + len(records) * 0.80 + (0.45 if title else 0))

    fig_dpi = safe_render_dpi(fig_w, fig_h, dpi)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=fig_dpi)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    y_positions = [(len(records) - 1 - i) * row_gap for i in range(len(records))]

    y_top = max(y_positions) + 0.95
    if title:
        ax.text(
            max_w / 2,
            y_top + 0.40,
            title,
            ha="center",
            va="bottom",
            fontsize=13,
            fontweight="bold",
        )
        if subtitle:
            ax.text(
                max_w / 2,
                y_top + 0.10,
                subtitle,
                ha="center",
                va="bottom",
                fontsize=8.5,
                color="#555555",
            )

    for row_idx, (rec, flist, y) in enumerate(zip(records, rotated, y_positions)):
        text_for_highlight = f"{rec.path.name} {rec.record_id} {rec.accession_label} {rec.organism_label}".lower()
        highlight = row_idx in highlight_indices or any(p.lower() in text_for_highlight for p in highlight_patterns)

        if highlight:
            ax.add_patch(
                Rectangle(
                    (-left_margin_units + 0.10, y - box_h * 0.75),
                    left_margin_units - 0.25,
                    box_h * 1.55,
                    facecolor="#E2E2E2",
                    edgecolor="none",
                    zorder=0,
                )
            )

        # Rótulo em duas linhas: espécie/identificação em itálico + amostra/acessão.
        ax.text(
            -0.72,
            y + 0.13,
            rec.organism_label,
            ha="right",
            va="center",
            fontsize=8.5,
            fontstyle="italic",
            fontweight="semibold",
        )
        ax.text(
            -0.72,
            y - 0.20,
            rec.accession_label,
            ha="right",
            va="center",
            fontsize=7.2,
            color="#222222",
        )

        x = 0.0
        for feature in flist:
            w = schematic_width(feature, width_mode)
            facecolor = color_for_feature(feature)
            edgecolor = "black"
            lw = 0.52 if feature.feature_type == "tRNA" else 0.35

            box = FancyBboxPatch(
                (x, y - box_h / 2),
                w,
                box_h,
                boxstyle="round,pad=0.003,rounding_size=0.012",
                linewidth=lw,
                edgecolor=edgecolor,
                facecolor=facecolor,
                zorder=3,
            )
            ax.add_patch(box)

            text_color = readable_text_color(facecolor)
            label = feature.label
            is_small = (w < 0.72) or feature.feature_type == "tRNA" or len(label) > 4
            rotation = 90 if is_small else 0
            fs = 5.7 if feature.feature_type == "tRNA" else (6.3 if rotation else 7.0)

            ax.text(
                x + w / 2,
                y,
                label,
                ha="center",
                va="center",
                fontsize=fs,
                rotation=rotation,
                color=text_color,
                fontweight="bold" if feature.feature_type != "tRNA" else "normal",
                zorder=4,
                clip_on=True,
            )

            marker = orientation_marker(feature, orientation_mode)
            if marker:
                marker_color = "black" if facecolor.upper() in {"#FFFFFF", "#F7F3EA"} else text_color
                ax.text(
                    x + w - 0.045,
                    y + box_h / 2 - 0.045,
                    marker,
                    ha="right",
                    va="top",
                    fontsize=6.2 if w >= 0.55 else 5.4,
                    color=marker_color,
                    fontweight="bold",
                    zorder=5,
                    clip_on=True,
                )
            x += w + gap

    # Nota cinza e legenda mínima alinhadas na mesma altura, logo abaixo da última linha de genes.
    # A nota fica alinhada ao início dos blocos; a legenda fica no canto direito, sem abrir espaço excessivo abaixo.
    bottom_row_y = min(y_positions)
    annotation_y = bottom_row_y - 0.70
    lowest_annotation_y = annotation_y

    if show_scale_note:
        ax.text(
            0.0,
            annotation_y,
            "Schematic gene-order diagram; block widths are compressed for readability and are not proportional to gene length.",
            ha="left",
            va="center",
            fontsize=6.8,
            color="#555555",
        )

    if show_legend:
        # Legenda mínima por classe; evita legenda gene por gene, que poluiria a figura.
        legend_width = 5.35
        lx = max(0.0, max_w - legend_width)
        title_y = annotation_y
        ax.text(lx, title_y, "Legend", ha="left", va="center", fontsize=8.0, fontweight="bold")
        items = [
            ("white boxes: tRNA genes", "#FFFFFF", "black"),
            ("colored boxes: protein-coding and rRNA genes", "#A9C884", "black"),
        ]
        if (orientation_mode or "none").strip().lower() not in {"none", "off", "false", "0"}:
            items.append(("← indicates gene annotated on reverse strand", None, None))
        for i, (name, fill, edge) in enumerate(items):
            item_y = title_y - 0.34 - i * 0.30
            if fill is None:
                ax.text(lx + 0.02, item_y, "←", ha="left", va="center", fontsize=7.0, fontweight="bold")
                ax.text(lx + 0.40, item_y, name[2:].strip(), ha="left", va="center", fontsize=7.0)
            else:
                ax.add_patch(Rectangle((lx, item_y - 0.08), 0.30, 0.16, facecolor=fill, edgecolor=edge, lw=0.45))
                ax.text(lx + 0.40, item_y, name, ha="left", va="center", fontsize=7.0)
            lowest_annotation_y = min(lowest_annotation_y, item_y - 0.12)

    if show_scale_note or show_legend:
        extra_bottom = max(0.92, bottom_row_y - lowest_annotation_y + 0.22)
    else:
        extra_bottom = 0.76
    ax.set_xlim(-left_margin_units, max_w + 0.45)
    ax.set_ylim(min(y_positions) - extra_bottom, max(y_positions) + 1.15 + (0.45 if title else 0))
    ax.axis("off")

    plt.tight_layout(pad=0.15)

    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output_paths: list[Path] = []
    for fmt in formats:
        fmt = fmt.lower().lstrip(".").strip()
        if not fmt:
            continue
        out = output_prefix.with_suffix(f".{fmt}")
        save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight", pad_inches=0.04)
        output_paths.append(out)

    plt.close(fig)
    return output_paths



# =============================================================================
# 3. TABELAS ANALÍTICAS
# =============================================================================


def build_gene_feature_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[dict]:
    """Gera uma tabela longa, uma linha por gene/feature."""
    rows: list[dict] = []
    for sample_order, rec in enumerate(records, start=1):
        original_index = {id(f): i for i, f in enumerate(rec.features, start=1)}
        flist = rotate_to_start_gene(rec.features, start_gene=start_gene)
        for plot_order, f in enumerate(flist, start=1):
            start_1based = int(f.start) + 1
            end_1based = int(f.end)
            rows.append({
                "sample_visual_order": sample_order,
                "organism_label": rec.organism_label,
                "accession_label": rec.accession_label,
                "record_id": rec.record_id,
                "file_name": rec.path.name,
                "file_path": str(rec.path),
                "genome_length_bp": rec.genome_length,
                "gene_plot_order_after_anchor": plot_order,
                "gene_original_order_in_gbk": original_index.get(id(f), ""),
                "gene_label": f.label,
                "feature_type": f.feature_type,
                "raw_name": f.raw_name,
                "strand": strand_symbol(f.strand),
                "strand_numeric": "" if f.strand is None else int(f.strand),
                "orientation": strand_label(f.strand),
                "start_bp_1based": start_1based,
                "end_bp_1based": end_1based,
                "length_bp": f.length,
                "relative_start_pct": pct(start_1based, rec.genome_length),
                "relative_end_pct": pct(end_1based, rec.genome_length),
                "relative_length_pct": pct(f.length, rec.genome_length),
                "location_raw": f.location_text,
                "is_compound_location": bool(f.is_compound),
                "location_parts_count": int(f.parts_count),
                "crosses_origin_or_join_wrap": bool(f.crosses_origin),
            })
    return rows


def build_gene_order_signature_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[dict]:
    """Gera uma tabela resumida, uma linha por mitogenoma, com assinatura de ordem."""
    rows: list[dict] = []
    for sample_order, rec in enumerate(records, start=1):
        flist = rotate_to_start_gene(rec.features, start_gene=start_gene)
        plain_order = " > ".join(f.label for f in flist)
        oriented_order = " > ".join(f"{f.label}({strand_symbol(f.strand)})" for f in flist)
        pcg_order = " > ".join(f.label for f in flist if f.feature_type == "CDS")
        rrna_order = " > ".join(f.label for f in flist if f.feature_type == "rRNA")
        trna_order = " > ".join(f.label for f in flist if f.feature_type == "tRNA")
        rows.append({
            "sample_visual_order": sample_order,
            "organism_label": rec.organism_label,
            "accession_label": rec.accession_label,
            "record_id": rec.record_id,
            "file_name": rec.path.name,
            "genome_length_bp": rec.genome_length,
            "anchor_gene": start_gene or "original_order",
            "total_features": len(flist),
            "cds_count": sum(1 for f in flist if f.feature_type == "CDS"),
            "rrna_count": sum(1 for f in flist if f.feature_type == "rRNA"),
            "trna_count": sum(1 for f in flist if f.feature_type == "tRNA"),
            "reverse_strand_count": sum(1 for f in flist if f.strand == -1),
            "unknown_strand_count": sum(1 for f in flist if f.strand is None),
            "compound_location_count": sum(1 for f in flist if f.is_compound),
            "origin_crossing_or_join_wrap_count": sum(1 for f in flist if f.crosses_origin),
            "gene_order_signature": plain_order,
            "gene_order_signature_with_orientation": oriented_order,
            "pcg_order_signature": pcg_order,
            "rrna_order_signature": rrna_order,
            "trna_order_signature": trna_order,
        })
    return rows


GENE_FEATURE_FIELDS = [
    "sample_visual_order", "organism_label", "accession_label", "record_id", "file_name",
    "genome_length_bp", "gene_visual_order", "gene_label", "feature_type", "raw_name",
    "strand", "strand_label", "orientation_marker", "start_1based", "end_1based", "length_bp",
    "relative_start_pct", "relative_end_pct", "relative_length_pct", "location_raw",
    "is_compound_location", "location_parts_count", "crosses_origin_or_join_wrap",
]

GENE_SIGNATURE_FIELDS = [
    "sample_visual_order", "organism_label", "accession_label", "record_id", "file_name",
    "genome_length_bp", "anchor_gene", "total_features", "cds_count", "rrna_count", "trna_count",
    "reverse_strand_count", "unknown_strand_count", "compound_location_count", "origin_crossing_or_join_wrap_count",
    "gene_order_signature", "gene_order_signature_with_orientation", "pcg_order_signature", "rrna_order_signature", "trna_order_signature",
]


def iter_gene_feature_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6"):
    """Iterador streaming: evita montar tabelas grandes inteiras na memória."""
    for sample_order, rec in enumerate(records, start=1):
        flist = rotate_to_start_gene(rec.features, start_gene=start_gene)
        for gene_order, f in enumerate(flist, start=1):
            start_1based = int(f.start) + 1
            end_1based = int(f.end)
            yield {
                "sample_visual_order": sample_order,
                "organism_label": rec.organism_label,
                "accession_label": rec.accession_label,
                "record_id": rec.record_id,
                "file_name": rec.path.name,
                "genome_length_bp": rec.genome_length,
                "gene_visual_order": gene_order,
                "gene_label": f.label,
                "feature_type": f.feature_type,
                "raw_name": f.raw_name,
                "strand": f.strand if f.strand is not None else "",
                "strand_label": strand_label(f.strand),
                "orientation_marker": strand_symbol(f.strand),
                "start_1based": start_1based,
                "end_1based": end_1based,
                "length_bp": f.length,
                "relative_start_pct": pct(start_1based, rec.genome_length),
                "relative_end_pct": pct(end_1based, rec.genome_length),
                "relative_length_pct": pct(f.length, rec.genome_length),
                "location_raw": f.location_text,
                "is_compound_location": bool(f.is_compound),
                "location_parts_count": int(f.parts_count),
                "crosses_origin_or_join_wrap": bool(f.crosses_origin),
            }


def iter_gene_order_signature_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6"):
    """Iterador streaming: uma linha por mitogenoma, com assinatura de ordem."""
    for sample_order, rec in enumerate(records, start=1):
        flist = rotate_to_start_gene(rec.features, start_gene=start_gene)
        plain_order = " > ".join(f.label for f in flist)
        oriented_order = " > ".join(f"{f.label}({strand_symbol(f.strand)})" for f in flist)
        pcg_order = " > ".join(f.label for f in flist if f.feature_type == "CDS")
        rrna_order = " > ".join(f.label for f in flist if f.feature_type == "rRNA")
        trna_order = " > ".join(f.label for f in flist if f.feature_type == "tRNA")
        yield {
            "sample_visual_order": sample_order,
            "organism_label": rec.organism_label,
            "accession_label": rec.accession_label,
            "record_id": rec.record_id,
            "file_name": rec.path.name,
            "genome_length_bp": rec.genome_length,
            "anchor_gene": start_gene or "original_order",
            "total_features": len(flist),
            "cds_count": sum(1 for f in flist if f.feature_type == "CDS"),
            "rrna_count": sum(1 for f in flist if f.feature_type == "rRNA"),
            "trna_count": sum(1 for f in flist if f.feature_type == "tRNA"),
            "reverse_strand_count": sum(1 for f in flist if f.strand == -1),
            "unknown_strand_count": sum(1 for f in flist if f.strand is None),
            "compound_location_count": sum(1 for f in flist if f.is_compound),
            "origin_crossing_or_join_wrap_count": sum(1 for f in flist if f.crosses_origin),
            "gene_order_signature": plain_order,
            "gene_order_signature_with_orientation": oriented_order,
            "pcg_order_signature": pcg_order,
            "rrna_order_signature": rrna_order,
            "trna_order_signature": trna_order,
        }


def write_tsv_table(path: Path, rows_iter, fieldnames: list[str]) -> Optional[Path]:
    """Grava TSV em streaming. Preferido ao TSV para facilitar uso posterior em scripts."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows_iter:
            writer.writerow(row)
            written += 1
    return path if written else None


def export_gene_tables(records: list[MitogenomeRecord], output_prefix: str | Path, start_gene: str | None = "ATP6") -> list[Path]:
    """Exporta tabelas analíticas básicas em TSV, evitando CSV e reduzindo uso de memória."""
    output_prefix = Path(output_prefix)
    paths: list[Path] = []

    p = write_tsv_table(
        output_prefix.with_name(output_prefix.name + "_gene_features.tsv"),
        iter_gene_feature_rows(records, start_gene=start_gene),
        GENE_FEATURE_FIELDS,
    )
    if p:
        paths.append(p)

    p = write_tsv_table(
        output_prefix.with_name(output_prefix.name + "_gene_order_signatures.tsv"),
        iter_gene_order_signature_rows(records, start_gene=start_gene),
        GENE_SIGNATURE_FIELDS,
    )
    if p:
        paths.append(p)
    return paths


def make_output_layout(output_dir: Path, prefix_name: str, organize: bool = True) -> dict[str, Path]:
    """Define as pastas de saída. Quando organize=True, cria subpastas padronizadas."""
    output_dir = Path(output_dir)
    prefix_name = safe_prefix(prefix_name)
    if organize:
        base = output_dir / f"{prefix_name}_OUTPUT"
        layout = {
            "base": base,
            "standard": base / "01_FIGURE_STANDARD",
            "orientation": base / "02_FIGURE_ORIENTATION",
            "tables": base / "03_GENE_TABLES",
            "captions": base / "04_CAPTIONS",
            "analytics": base / "05_EXPLORATORY_ANALYSES",
            "plots": base / "06_EXPLORATORY_PLOTS",
            "xlsx": base / "07_XLSX_REPORTS",
        }
    else:
        layout = {
            "base": output_dir,
            "standard": output_dir,
            "orientation": output_dir,
            "tables": output_dir,
            "captions": output_dir,
            "analytics": output_dir,
            "plots": output_dir,
            "xlsx": output_dir,
        }
    for folder in dict.fromkeys(layout.values()):
        folder.mkdir(parents=True, exist_ok=True)
    return layout


# =============================================================================
 # 4. INTERFACE GRÁFICA TKINTER PARA JUPYTER
# =============================================================================


def natural_sort_key(text: str):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(text))]


def safe_prefix(text: str) -> str:
    text = str(text).strip() or "mitogenome_gene_order_schematic"
    text = re.sub(r"[\\/:*?\"<>|]+", "_", text)
    text = re.sub(r"\s+", "_", text)
    return text[:160]



def looks_like_public_genbank_accession(label: str) -> bool:
    """Heurística simples para diferenciar accession público de código local de amostra."""
    label = str(label).strip()
    if not label:
        return False
    if re.match(r"^[A-Z]{1,3}_?\d{5,9}(?:\.\d+)?$", label):
        return True
    if re.match(r"^[A-Z]{2}\d{6}(?:\.\d+)?$", label):
        return True
    if re.match(r"^[A-Z]{1,2}\d{5,8}(?:\.\d+)?$", label):
        return True
    return False


def ordered_unique(values: list[str]) -> list[str]:
    """Retorna valores únicos preservando exatamente a primeira ocorrência na ordem fornecida pelo usuário."""
    seen = set()
    out = []
    for value in values:
        value = str(value).strip()
        if not value:
            continue
        key = value.lower()
        if key not in seen:
            seen.add(key)
            out.append(value)
    return out


def join_english_list(values: list[str]) -> str:
    """Formata lista em inglês sem alterar a ordem dos itens."""
    values = [str(v).strip() for v in values if str(v).strip()]
    if not values:
        return "selected samples"
    if len(values) == 1:
        return values[0]
    if len(values) == 2:
        return " and ".join(values)
    return ", ".join(values[:-1]) + ", and " + values[-1]


def build_caption_text(
    records: list[MitogenomeRecord],
    start_gene: str | None = "ATP6",
    highlight_indices: Optional[set[int]] = None,
    include_sample_list: bool = False,
) -> str:
    """Gera um caption externo em inglês, preservando o texto-base anterior.

    Regra desta versão:
    - O conteúdo do caption foi restaurado para o modelo anterior.
    - Apenas a lista única de táxons em "among selected mitogenomes of ..." deixou de ser
      ordenada alfabeticamente e agora segue a ordem visual da figura, de cima para baixo.
    - A lista detalhada, quando ativada, também segue a mesma ordem visual, mas mantém o
      texto-base anterior.
    """
    highlight_indices = highlight_indices or set()
    if not records:
        return ""

    # A lista de records recebida aqui é a mesma enviada para o desenho da figura.
    # Como o primeiro record é desenhado na linha superior, ordered_unique preserva a
    # ordem visual de cima para baixo, sem repetir nomes de espécies/táxons.
    taxa = ordered_unique([(rec.organism_label.strip() or "selected sample") for rec in records])
    if len(taxa) == 1:
        taxa_text = taxa[0]
    elif len(taxa) == 2:
        taxa_text = " and ".join(taxa)
    else:
        taxa_text = ", ".join(taxa[:-1]) + ", and " + taxa[-1]

    accessions = [rec.accession_label.strip() or rec.record_id.strip() or rec.path.stem for rec in records]
    has_public_accessions = any(looks_like_public_genbank_accession(acc) for acc in accessions)
    has_local_codes = any(not looks_like_public_genbank_accession(acc) for acc in accessions)
    has_hip = any(any(f.label == "HYP" for f in rec.features) for rec in records)

    if include_sample_list:
        sample_parts = []
        for rec in records:
            org = rec.organism_label.strip() or "sample"
            acc = rec.accession_label.strip() or rec.record_id.strip() or rec.path.stem
            sample_parts.append(f"{org} ({acc})")
        sample_sentence = " Included records/samples: " + "; ".join(sample_parts) + "."
    else:
        code_parts = []
        if has_public_accessions:
            code_parts.append("public GenBank/NCBI accession codes")
        if has_local_codes:
            code_parts.append("local or user-defined sample identifiers")
        if code_parts:
            sample_sentence = " Labels on the left show taxon names and " + " and ".join(code_parts) + "."
        else:
            sample_sentence = " Labels on the left show taxon names and sample/accession identifiers."

    if start_gene:
        anchor_sentence = (
            f"For visual comparison, gene order was rotated to start at {start_gene} when this gene was detected in the record."
        )
    else:
        anchor_sentence = "The original gene order of each GenBank record was preserved."

    hip_sentence = " HYP denotes hypothetical protein." if has_hip else ""

    highlight_sentence = ""
    if highlight_indices:
        highlight_sentence = " Gray background highlights indicate user-selected samples."

    caption = (
        f"Figure X. Schematic representation of mitochondrial gene order among selected mitogenomes of {taxa_text}."
        f"{sample_sentence} Gene names are shown inside each block. White boxes represent tRNA genes, "
        "whereas colored boxes represent protein-coding genes and ribosomal RNA genes (12S and 16S). "
        f"{hip_sentence} {anchor_sentence} Block widths are schematic and were adjusted to improve readability; therefore, "
        "they are not proportional to gene length or genomic distance."
        f"{highlight_sentence}"
    )
    return re.sub(r"\s+", " ", caption).strip()


def gene_sort_key(gene: str):
    norm = normalize_token(gene)
    priority_norm = [normalize_token(g) for g in ANCHOR_PRIORITY]
    if norm in priority_norm:
        return (0, priority_norm.index(norm), gene)
    # tRNAs desconhecidos após genes principais, em ordem alfabética.
    return (1, gene.lower())




# =============================================================================
# 4. ANÁLISES EXPLORATÓRIAS DE ARQUITETURA MITOGENÔMICA
# =============================================================================


def record_display_id(rec: MitogenomeRecord) -> str:
    return rec.accession_label.strip() or rec.record_id.strip() or rec.path.stem


def ordered_records(records: list[MitogenomeRecord]) -> list[MitogenomeRecord]:
    """Os records já chegam na ordem visual definida pelo usuário; esta função só documenta a intenção."""
    return list(records)


def canonical_gene_list(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[str]:
    genes = set()
    for rec in records:
        for f in rotate_to_start_gene(rec.features, start_gene=start_gene):
            genes.add(f.label)
    return sorted(genes, key=gene_sort_key)


def feature_sequence(rec: MitogenomeRecord, start_gene: str | None = "ATP6") -> list[GeneFeature]:
    return rotate_to_start_gene(rec.features, start_gene=start_gene)


def feature_group_label(feature: GeneFeature) -> str:
    """Grupo principal usado no filtro de genes da interface."""
    if feature.feature_type == "CDS":
        return "CDS"
    if feature.feature_type == "rRNA":
        return "rRNA"
    if feature.feature_type == "tRNA":
        return "tRNA"
    return "other"


def filter_features_by_selection(
    features: list[GeneFeature],
    include_types: Optional[set[str]] = None,
    selected_gene_labels: Optional[set[str]] = None,
) -> list[GeneFeature]:
    """Filtra features por grupo e/ou por genes individuais.

    include_types controla grupos amplos (CDS, rRNA, tRNA, other).
    selected_gene_labels=None significa "todos os genes dos grupos marcados".
    Quando selected_gene_labels é um conjunto, somente os genes desse conjunto são mantidos.
    """
    if include_types is None:
        include_types = {"CDS", "rRNA", "tRNA", "other"}
    selected_gene_labels = None if selected_gene_labels is None else set(selected_gene_labels)
    out = []
    for f in features:
        if feature_group_label(f) not in include_types:
            continue
        if selected_gene_labels is not None and f.label not in selected_gene_labels:
            continue
        out.append(f)
    return out


def filter_record_by_gene_selection(
    rec: MitogenomeRecord,
    include_types: Optional[set[str]] = None,
    selected_gene_labels: Optional[set[str]] = None,
) -> MitogenomeRecord:
    return replace(rec, features=filter_features_by_selection(rec.features, include_types, selected_gene_labels))


def filter_records_by_gene_selection(
    records: list[MitogenomeRecord],
    include_types: Optional[set[str]] = None,
    selected_gene_labels: Optional[set[str]] = None,
) -> list[MitogenomeRecord]:
    return [filter_record_by_gene_selection(r, include_types, selected_gene_labels) for r in records]


def feature_sequence_with_copies(features: list[GeneFeature]) -> list[tuple[int, GeneFeature, str]]:
    """Retorna (ordem, feature, gene_copy_label), distinguindo cópias múltiplas quando existirem."""
    total = Counter(f.label for f in features)
    seen = Counter()
    out = []
    for i, f in enumerate(features, start=1):
        seen[f.label] += 1
        copy_label = f.label if total[f.label] == 1 else f"{f.label}#{seen[f.label]}"
        out.append((i, f, copy_label))
    return out


def summarize_orientation(strands: list[Optional[int]]) -> str:
    if not strands:
        return "absent"
    symbols = {strand_symbol(s) for s in strands}
    symbols.discard("?")
    if not symbols:
        return "unknown"
    if len(symbols) == 1:
        return next(iter(symbols))
    return "mixed"


def orientation_code(value: str) -> int:
    return {"absent": 0, "+": 1, "-": -1, "mixed": 2, "unknown": 3}.get(value, 0)


def build_gene_count_matrix(records: list[MitogenomeRecord], genes: list[str], start_gene: str | None = "ATP6") -> list[dict]:
    rows = []
    for idx, rec in enumerate(ordered_records(records), start=1):
        counts = Counter(f.label for f in feature_sequence(rec, start_gene=start_gene))
        row = {
            "sample_visual_order": idx,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "file_name": rec.path.name,
            "total_features": sum(counts.values()),
            "unique_genes": len(counts),
            "duplicated_gene_labels": ";".join(g for g, n in counts.items() if n > 1),
        }
        for g in genes:
            row[g] = counts.get(g, 0)
        rows.append(row)
    return rows


def build_gene_presence_matrix(records: list[MitogenomeRecord], genes: list[str], start_gene: str | None = "ATP6") -> list[dict]:
    rows = []
    for idx, rec in enumerate(ordered_records(records), start=1):
        present = {f.label for f in feature_sequence(rec, start_gene=start_gene)}
        row = {
            "sample_visual_order": idx,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "file_name": rec.path.name,
        }
        for g in genes:
            row[g] = 1 if g in present else 0
        rows.append(row)
    return rows


def build_gene_orientation_matrix(records: list[MitogenomeRecord], genes: list[str], start_gene: str | None = "ATP6") -> list[dict]:
    rows = []
    for idx, rec in enumerate(ordered_records(records), start=1):
        strands_by_gene = defaultdict(list)
        for f in feature_sequence(rec, start_gene=start_gene):
            strands_by_gene[f.label].append(f.strand)
        row = {
            "sample_visual_order": idx,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "file_name": rec.path.name,
        }
        for g in genes:
            row[g] = summarize_orientation(strands_by_gene.get(g, []))
        rows.append(row)
    return rows


def build_gene_orientation_numeric_matrix(orientation_rows: list[dict], genes: list[str]) -> list[dict]:
    rows = []
    for row in orientation_rows:
        out = {k: row[k] for k in ["sample_visual_order", "organism_label", "accession_label", "record_id", "file_name"]}
        for g in genes:
            out[g] = orientation_code(row.get(g, "absent"))
        rows.append(out)
    return rows


def build_gene_length_matrices(records: list[MitogenomeRecord], genes: list[str], start_gene: str | None = "ATP6") -> tuple[list[dict], list[dict]]:
    matrix_rows = []
    summary_rows = []
    for idx, rec in enumerate(ordered_records(records), start=1):
        lengths_by_gene = defaultdict(list)
        strands_by_gene = defaultdict(list)
        for f in feature_sequence(rec, start_gene=start_gene):
            lengths_by_gene[f.label].append(int(f.length))
            strands_by_gene[f.label].append(f.strand)
        matrix_row = {
            "sample_visual_order": idx,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "file_name": rec.path.name,
        }
        for g in genes:
            vals = lengths_by_gene.get(g, [])
            matrix_row[g] = round(float(mean(vals)), 3) if vals else ""
            if vals:
                summary_rows.append({
                    "sample_visual_order": idx,
                    "organism_label": rec.organism_label,
                    "accession_label": record_display_id(rec),
                    "record_id": rec.record_id,
                    "file_name": rec.path.name,
                    "gene_label": g,
                    "n_copies": len(vals),
                    "lengths_bp": ";".join(str(v) for v in vals),
                    "min_length_bp": min(vals),
                    "max_length_bp": max(vals),
                    "mean_length_bp": round(float(mean(vals)), 3),
                    "median_length_bp": round(float(median(vals)), 3),
                    "orientation_summary": summarize_orientation(strands_by_gene.get(g, [])),
                })
        matrix_rows.append(matrix_row)
    return matrix_rows, summary_rows


def build_gene_adjacency_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6", circular: bool = True) -> list[dict]:
    rows = []
    for sample_idx, rec in enumerate(ordered_records(records), start=1):
        features = feature_sequence(rec, start_gene=start_gene)
        copied = feature_sequence_with_copies(features)
        n = len(copied)
        if n < 2:
            continue
        edge_count = n if circular else n - 1
        for edge_idx in range(edge_count):
            a_order, a, a_copy = copied[edge_idx]
            b_order, b, b_copy = copied[(edge_idx + 1) % n]
            is_circular_edge = edge_idx == n - 1
            rows.append({
                "sample_visual_order": sample_idx,
                "organism_label": rec.organism_label,
                "accession_label": record_display_id(rec),
                "record_id": rec.record_id,
                "file_name": rec.path.name,
                "edge_order": edge_idx + 1,
                "from_gene": a.label,
                "to_gene": b.label,
                "from_gene_copy": a_copy,
                "to_gene_copy": b_copy,
                "adjacency": f"{a.label}->{b.label}",
                "adjacency_with_copy": f"{a_copy}->{b_copy}",
                "from_strand": strand_symbol(a.strand),
                "to_strand": strand_symbol(b.strand),
                "adjacency_orientation": f"{strand_symbol(a.strand)}->{strand_symbol(b.strand)}",
                "is_circular_edge": "yes" if is_circular_edge else "no",
            })
    return rows


def signature_for_record(rec: MitogenomeRecord, start_gene: str | None = "ATP6") -> str:
    return "|".join(f.label for f in feature_sequence(rec, start_gene=start_gene))


def signature_with_orientation_for_record(rec: MitogenomeRecord, start_gene: str | None = "ATP6") -> str:
    return "|".join(f"{f.label}{strand_symbol(f.strand)}" for f in feature_sequence(rec, start_gene=start_gene))


def build_order_pattern_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[dict]:
    rows = []
    by_sig = defaultdict(list)
    by_sig_orient = defaultdict(list)
    for idx, rec in enumerate(ordered_records(records), start=1):
        sig = signature_for_record(rec, start_gene=start_gene)
        sigo = signature_with_orientation_for_record(rec, start_gene=start_gene)
        by_sig[sig].append((idx, rec))
        by_sig_orient[sigo].append((idx, rec))
    pattern_id = 0
    for sig, items in sorted(by_sig.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        pattern_id += 1
        taxa = ordered_unique([rec.organism_label for _, rec in items])
        accessions = [record_display_id(rec) for _, rec in items]
        rows.append({
            "pattern_id": f"ORDER_PATTERN_{pattern_id:04d}",
            "n_records": len(items),
            "sample_visual_orders": ";".join(str(i) for i, _ in items),
            "taxa_unique_in_visual_order": ";".join(taxa),
            "accessions_in_visual_order": ";".join(accessions),
            "gene_order_signature": sig,
        })
    orient_id = 0
    for sigo, items in sorted(by_sig_orient.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        orient_id += 1
        taxa = ordered_unique([rec.organism_label for _, rec in items])
        accessions = [record_display_id(rec) for _, rec in items]
        rows.append({
            "pattern_id": f"ORIENTATION_PATTERN_{orient_id:04d}",
            "n_records": len(items),
            "sample_visual_orders": ";".join(str(i) for i, _ in items),
            "taxa_unique_in_visual_order": ";".join(taxa),
            "accessions_in_visual_order": ";".join(accessions),
            "gene_order_signature": sigo,
        })
    return rows


def build_reference_comparison_rows(records: list[MitogenomeRecord], genes: list[str], start_gene: str | None = "ATP6") -> list[dict]:
    if not records:
        return []
    ref = records[0]
    ref_features = feature_sequence(ref, start_gene=start_gene)
    ref_counts = Counter(f.label for f in ref_features)
    ref_orient = defaultdict(list)
    for f in ref_features:
        ref_orient[f.label].append(f.strand)
    ref_adjs = adjacency_set_for_record(ref, start_gene=start_gene)
    rows = []
    for idx, rec in enumerate(ordered_records(records), start=1):
        feats = feature_sequence(rec, start_gene=start_gene)
        counts = Counter(f.label for f in feats)
        orient = defaultdict(list)
        for f in feats:
            orient[f.label].append(f.strand)
        adjs = adjacency_set_for_record(rec, start_gene=start_gene)
        missing = [g for g in genes if ref_counts.get(g, 0) > 0 and counts.get(g, 0) == 0]
        extra = [g for g in genes if ref_counts.get(g, 0) == 0 and counts.get(g, 0) > 0]
        duplicated = [g for g, n in counts.items() if n > 1]
        orientation_different = []
        for g in genes:
            a = summarize_orientation(ref_orient.get(g, []))
            b = summarize_orientation(orient.get(g, []))
            if a != "absent" and b != "absent" and a != b:
                orientation_different.append(g)
        shared_adjs = len(ref_adjs & adjs)
        union_adjs = len(ref_adjs | adjs)
        rows.append({
            "sample_visual_order": idx,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "reference_accession_label": record_display_id(ref),
            "missing_relative_to_reference": ";".join(missing),
            "extra_relative_to_reference": ";".join(extra),
            "duplicated_gene_labels": ";".join(duplicated),
            "orientation_different_from_reference": ";".join(orientation_different),
            "shared_adjacencies_with_reference": shared_adjs,
            "union_adjacencies_with_reference": union_adjs,
            "adjacency_jaccard_similarity_to_reference": round(shared_adjs / union_adjs, 6) if union_adjs else "",
            "adjacency_jaccard_distance_to_reference": round(1 - shared_adjs / union_adjs, 6) if union_adjs else "",
        })
    return rows


def adjacency_set_for_record(rec: MitogenomeRecord, start_gene: str | None = "ATP6") -> set[str]:
    features = feature_sequence(rec, start_gene=start_gene)
    if len(features) < 2:
        return set()
    return {f"{features[i].label}->{features[(i + 1) % len(features)].label}" for i in range(len(features))}




def make_unique_labels(labels: list[str]) -> list[str]:
    seen = Counter()
    out = []
    for label in labels:
        base = safe_prefix(label) or "sample"
        seen[base] += 1
        out.append(base if seen[base] == 1 else f"{base}_{seen[base]}")
    return out

def build_distance_matrix_rows(records: list[MitogenomeRecord], metric: str, matrix: list[list[float]]) -> list[dict]:
    labels = make_unique_labels([record_display_id(r) for r in records])
    rows = []
    for i, rec in enumerate(records):
        row = {
            "sample_visual_order": i + 1,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "distance_metric": metric,
        }
        for j, lab in enumerate(labels):
            row[lab] = round(float(matrix[i][j]), 6)
        rows.append(row)
    return rows


def adjacency_jaccard_distance_matrix(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[list[float]]:
    sets = [adjacency_set_for_record(rec, start_gene=start_gene) for rec in records]
    n = len(sets)
    matrix = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            union = sets[i] | sets[j]
            d = 0.0 if not union else 1.0 - (len(sets[i] & sets[j]) / len(union))
            matrix[i][j] = matrix[j][i] = d
    return matrix


def count_bray_curtis_distance_matrix(count_rows: list[dict], genes: list[str]) -> list[list[float]]:
    n = len(count_rows)
    matrix = [[0.0] * n for _ in range(n)]
    vals = [[float(row.get(g, 0) or 0) for g in genes] for row in count_rows]
    for i in range(n):
        for j in range(i + 1, n):
            num = sum(abs(a - b) for a, b in zip(vals[i], vals[j]))
            den = sum(a + b for a, b in zip(vals[i], vals[j]))
            d = 0.0 if den == 0 else num / den
            matrix[i][j] = matrix[j][i] = d
    return matrix


def orientation_hamming_distance_matrix(orientation_rows: list[dict], genes: list[str]) -> list[list[float]]:
    n = len(orientation_rows)
    matrix = [[0.0] * n for _ in range(n)]
    vals = [[orientation_code(str(row.get(g, "absent"))) for g in genes] for row in orientation_rows]
    for i in range(n):
        for j in range(i + 1, n):
            comparable = 0
            diff = 0
            for a, b in zip(vals[i], vals[j]):
                # Ausente em ambos não informa distância.
                if a == 0 and b == 0:
                    continue
                comparable += 1
                if a != b:
                    diff += 1
            d = 0.0 if comparable == 0 else diff / comparable
            matrix[i][j] = matrix[j][i] = d
    return matrix


def length_euclidean_distance_matrix(length_rows: list[dict], genes: list[str]) -> list[list[float]]:
    values = []
    for row in length_rows:
        values.append([float(row.get(g) or 0.0) for g in genes])
    n = len(values)
    matrix = [[0.0] * n for _ in range(n)]
    if not values:
        return matrix
    # Padronização simples por gene para evitar que genes longos dominem tudo.
    if np is not None:
        arr = np.array(values, dtype=float)
        means = arr.mean(axis=0)
        stds = arr.std(axis=0)
        stds[stds == 0] = 1.0
        arr = (arr - means) / stds
        for i in range(n):
            for j in range(i + 1, n):
                d = float(np.linalg.norm(arr[i] - arr[j]))
                matrix[i][j] = matrix[j][i] = d
    else:
        for i in range(n):
            for j in range(i + 1, n):
                d = math.sqrt(sum((a - b) ** 2 for a, b in zip(values[i], values[j])))
                matrix[i][j] = matrix[j][i] = d
    return matrix


def rows_to_tsv(path: Path, rows: list[dict], fieldnames: Optional[list[str]] = None) -> Optional[Path]:
    if not rows:
        return None
    if fieldnames is None:
        keys = []
        seen = set()
        for row in rows:
            for k in row.keys():
                if k not in seen:
                    seen.add(k); keys.append(k)
        fieldnames = keys
    return write_tsv_table(path, rows, fieldnames)


def write_formatted_xlsx(path: Path, sheets: dict[str, list[dict]], max_rows_per_sheet: int = 250000) -> Optional[Path]:
    if openpyxl is None or Workbook is None:
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = Workbook()
    default_ws = wb.active
    wb.remove(default_ws)
    header_fill = PatternFill("solid", fgColor="D9EAF7")
    for sheet_name, rows in sheets.items():
        if not rows:
            continue
        safe_name = re.sub(r"[\\/*?:\[\]]", "_", sheet_name)[:31] or "Sheet"
        ws = wb.create_sheet(title=safe_name)
        keys = []
        seen = set()
        for row in rows[:max_rows_per_sheet]:
            for k in row.keys():
                if k not in seen:
                    seen.add(k); keys.append(k)
        ws.append(keys)
        for cell in ws[1]:
            if cell.data_type == "f": cell.data_type = "s"
        for cell in ws[1]:
            cell.font = Font(bold=True)
            cell.fill = header_fill
            cell.alignment = Alignment(horizontal="center")
        for row in rows[:max_rows_per_sheet]:
            ws.append([row.get(k, "") for k in keys])
            for cell in ws[ws.max_row]:
                if cell.data_type == "f": cell.data_type = "s"
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions
        if ws.max_row >= 2 and ws.max_column >= 1:
            ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"
            tab = Table(displayName=re.sub(r"\W+", "_", safe_name)[:25] + "_tbl", ref=ref)
            style = TableStyleInfo(name="TableStyleMedium2", showFirstColumn=False, showLastColumn=False, showRowStripes=True, showColumnStripes=False)
            tab.tableStyleInfo = style
            try:
                ws.add_table(tab)
            except Exception:
                pass
        for col_idx, key in enumerate(keys, start=1):
            max_len = min(max(len(str(key)), *(len(str(ws.cell(row=r, column=col_idx).value or "")) for r in range(2, min(ws.max_row, 200) + 1))), 45)
            ws.column_dimensions[get_column_letter(col_idx)].width = max(10, max_len + 2)
    if not wb.sheetnames:
        return None
    wb.save(path)
    return path


def pcoa_coordinates(distance_matrix: list[list[float]]) -> Optional[list[tuple[float, float, float, float]]]:
    if np is None or not distance_matrix:
        return None
    D = np.array(distance_matrix, dtype=float)
    n = D.shape[0]
    if n < 2:
        return None
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    positive = np.maximum(eigvals, 0)
    total = positive.sum() if positive.sum() > 0 else 1.0
    x = eigvecs[:, 0] * math.sqrt(positive[0]) if len(positive) > 0 else np.zeros(n)
    y = eigvecs[:, 1] * math.sqrt(positive[1]) if len(positive) > 1 else np.zeros(n)
    p1 = float(positive[0] / total * 100) if len(positive) > 0 else 0.0
    p2 = float(positive[1] / total * 100) if len(positive) > 1 else 0.0
    return [(float(x[i]), float(y[i]), p1, p2) for i in range(n)]


def write_ordination_rows(records: list[MitogenomeRecord], metric_name: str, distance_matrix: list[list[float]], out_dir: Path, prefix: str, make_plot: bool, dpi: int, formats: list[str], plot_out_dir: Optional[Path] = None) -> list[Path]:
    paths = []
    out_dir = Path(out_dir)
    plot_out_dir = Path(plot_out_dir) if plot_out_dir is not None else out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_out_dir.mkdir(parents=True, exist_ok=True)
    coords = pcoa_coordinates(distance_matrix)
    if not coords:
        return paths
    rows = []
    for i, rec in enumerate(records):
        x, y, p1, p2 = coords[i]
        rows.append({
            "sample_visual_order": i + 1,
            "organism_label": rec.organism_label,
            "accession_label": record_display_id(rec),
            "record_id": rec.record_id,
            "ordination_method": "PCoA",
            "distance_metric": metric_name,
            "axis1": round(x, 6),
            "axis2": round(y, 6),
            "axis1_variance_pct": round(p1, 3),
            "axis2_variance_pct": round(p2, 3),
        })
    p = rows_to_tsv(out_dir / f"{prefix}_ordination_{safe_prefix(metric_name)}_pcoa.tsv", rows)
    if p:
        paths.append(p)
    if make_plot and len(records) >= 2:
        fig, ax = plt.subplots(figsize=(7.2, 5.4))
        xs = [r[0] for r in coords]
        ys = [r[1] for r in coords]
        ax.scatter(xs, ys, s=35, edgecolors="black", linewidths=0.4)
        for i, rec in enumerate(records):
            if len(records) <= 80:
                ax.text(xs[i], ys[i], str(i + 1), fontsize=7, ha="center", va="center")
        p1 = coords[0][2]; p2 = coords[0][3]
        ax.set_xlabel(f"PCoA 1 ({p1:.1f}%)")
        ax.set_ylabel(f"PCoA 2 ({p2:.1f}%)")
        ax.set_title(f"PCoA - {metric_name}")
        ax.axhline(0, linewidth=0.7, color="#CCCCCC")
        ax.axvline(0, linewidth=0.7, color="#CCCCCC")
        fig.tight_layout()
        for fmt in formats:
            out = plot_out_dir / f"{prefix}_ordination_{safe_prefix(metric_name)}_pcoa.{fmt}"
            save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
            paths.append(out)
        plt.close(fig)
    # NMDS opcional quando scikit-learn estiver disponível.
    if MDS is not None and np is not None and len(records) >= 3:
        try:
            D = np.array(distance_matrix, dtype=float)
            if float(np.nanmax(D)) <= 0:
                return paths
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model = MDS(n_components=2, metric_mds=False, metric="precomputed", random_state=42, n_init=4, max_iter=300)
                xy = model.fit_transform(D)
            nmds_rows = []
            for i, rec in enumerate(records):
                nmds_rows.append({
                    "sample_visual_order": i + 1,
                    "organism_label": rec.organism_label,
                    "accession_label": record_display_id(rec),
                    "record_id": rec.record_id,
                    "ordination_method": "NMDS",
                    "distance_metric": metric_name,
                    "axis1": round(float(xy[i, 0]), 6),
                    "axis2": round(float(xy[i, 1]), 6),
                    "stress": round(float(getattr(model, "stress_", 0.0)), 6),
                })
            p = rows_to_tsv(out_dir / f"{prefix}_ordination_{safe_prefix(metric_name)}_nmds.tsv", nmds_rows)
            if p:
                paths.append(p)
            if make_plot:
                fig, ax = plt.subplots(figsize=(7.2, 5.4))
                ax.scatter(xy[:, 0], xy[:, 1], s=35, edgecolors="black", linewidths=0.4)
                for i, rec in enumerate(records):
                    if len(records) <= 80:
                        ax.text(xy[i, 0], xy[i, 1], str(i + 1), fontsize=7, ha="center", va="center")
                ax.set_xlabel("NMDS 1")
                ax.set_ylabel("NMDS 2")
                ax.set_title(f"NMDS - {metric_name}")
                fig.tight_layout()
                for fmt in formats:
                    out = plot_out_dir / f"{prefix}_ordination_{safe_prefix(metric_name)}_nmds.{fmt}"
                    save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
                    paths.append(out)
                plt.close(fig)
        except Exception as exc:
            warnings.warn("NMDS falhou: " + type(exc).__name__)
    return paths


def plot_gene_length_boxplots(length_summary_rows: list[dict], genes: list[str], highlighted_accessions: set[str], out_dir: Path, prefix: str, dpi: int, formats: list[str]) -> list[Path]:
    paths = []
    data = []
    used_genes = []
    for g in genes:
        vals = [float(r["mean_length_bp"]) for r in length_summary_rows if r.get("gene_label") == g and r.get("mean_length_bp") != ""]
        if vals:
            data.append(vals)
            used_genes.append(g)
    if not data:
        return paths
    fig_w = max(9, min(26, 0.36 * len(used_genes) + 4))
    fig, ax = plt.subplots(figsize=(fig_w, 6.2))
    ax.boxplot(data, labels=used_genes, showmeans=True, patch_artist=True)
    if highlighted_accessions:
        for pos, gene in enumerate(used_genes, start=1):
            target_vals = [float(r["mean_length_bp"]) for r in length_summary_rows if r.get("gene_label") == gene and r.get("accession_label") in highlighted_accessions]
            if target_vals:
                ax.scatter([pos] * len(target_vals), target_vals, s=34, marker="D", edgecolors="black", linewidths=0.5, zorder=3)
    ax.set_ylabel("Gene length (bp)")
    ax.set_xlabel("Gene")
    ax.set_title("Distribution of gene lengths across mitogenomes")
    ax.tick_params(axis="x", rotation=90)
    fig.tight_layout()
    for fmt in formats:
        out = out_dir / f"{prefix}_gene_length_boxplots.{fmt}"
        save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
        paths.append(out)
    plt.close(fig)
    return paths


def numeric_matrix_from_rows(rows: list[dict], genes: list[str], empty_value: float = 0.0) -> list[list[float]]:
    matrix = []
    for row in rows:
        vals = []
        for g in genes:
            v = row.get(g, empty_value)
            try:
                vals.append(float(v))
            except Exception:
                vals.append(empty_value)
        matrix.append(vals)
    return matrix


def plot_heatmap(rows: list[dict], genes: list[str], out_dir: Path, prefix: str, title: str, filename_suffix: str, dpi: int, formats: list[str], max_rows: int = 220) -> list[Path]:
    paths = []
    if not rows or not genes or np is None:
        return paths
    plot_rows = rows[:max_rows]
    matrix = np.array(numeric_matrix_from_rows(plot_rows, genes), dtype=float)
    if matrix.size == 0:
        return paths
    fig_h = max(5, min(24, 0.18 * len(plot_rows) + 2.5))
    fig_w = max(8, min(28, 0.24 * len(genes) + 4))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(matrix, aspect="auto", interpolation="nearest")
    ax.set_title(title)
    ax.set_xlabel("Gene")
    ax.set_ylabel("Mitogenome")
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=90, fontsize=7)
    if len(plot_rows) <= 80:
        ax.set_yticks(range(len(plot_rows)))
        ax.set_yticklabels([f"{r.get('sample_visual_order')}. {r.get('accession_label')}" for r in plot_rows], fontsize=7)
    else:
        ax.set_yticks([])
    cbar = fig.colorbar(im, ax=ax, fraction=0.018, pad=0.02)
    cbar.ax.tick_params(labelsize=7)
    if len(rows) > max_rows:
        ax.text(0.99, -0.08, f"Showing first {max_rows} of {len(rows)} records.", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#666666")
    fig.tight_layout()
    for fmt in formats:
        out = out_dir / f"{prefix}_{filename_suffix}.{fmt}"
        save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
        paths.append(out)
    plt.close(fig)
    return paths


def plot_cluster_heatmap(rows: list[dict], genes: list[str], distance_matrix: list[list[float]], out_dir: Path, prefix: str, dpi: int, formats: list[str], max_rows: int = 220) -> list[Path]:
    paths = []
    if not rows or not genes or np is None:
        return paths
    plot_rows = rows[:max_rows]
    matrix = np.array(numeric_matrix_from_rows(plot_rows, genes), dtype=float)
    order = list(range(len(plot_rows)))
    if len(plot_rows) >= 3 and linkage is not None and squareform is not None:
        try:
            D = np.array(distance_matrix, dtype=float)[:len(plot_rows), :len(plot_rows)]
            condensed = squareform(D, checks=False)
            Z = linkage(condensed, method="average")
            order = list(leaves_list(Z))
        except Exception:
            order = list(range(len(plot_rows)))
    matrix = matrix[order, :]
    ordered_rows = [plot_rows[i] for i in order]
    fig_h = max(5.5, min(24, 0.18 * len(ordered_rows) + 2.5))
    fig_w = max(9, min(28, 0.24 * len(genes) + 4))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(matrix, aspect="auto", interpolation="nearest")
    ax.set_title("Hierarchical clustering with gene-count heatmap")
    ax.set_xlabel("Gene")
    ax.set_ylabel("Mitogenome")
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=90, fontsize=7)
    if len(ordered_rows) <= 80:
        ax.set_yticks(range(len(ordered_rows)))
        ax.set_yticklabels([f"{r.get('sample_visual_order')}. {r.get('accession_label')}" for r in ordered_rows], fontsize=7)
    else:
        ax.set_yticks([])
    fig.colorbar(im, ax=ax, fraction=0.018, pad=0.02)
    if len(rows) > max_rows:
        ax.text(0.99, -0.08, f"Showing first {max_rows} of {len(rows)} records.", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#666666")
    fig.tight_layout()
    for fmt in formats:
        out = out_dir / f"{prefix}_cluster_gene_count_heatmap.{fmt}"
        save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
        paths.append(out)
    plt.close(fig)
    return paths


def build_group_intersection_rows(records: list[MitogenomeRecord], start_gene: str | None = "ATP6") -> list[dict]:
    groups = defaultdict(set)
    for rec in records:
        group = rec.organism_label.strip() or "Unknown"
        groups[group] |= {f.label for f in feature_sequence(rec, start_gene=start_gene)}
    group_names = ordered_unique([rec.organism_label.strip() or "Unknown" for rec in records])
    rows = []
    all_genes = sorted(set().union(*groups.values()) if groups else set(), key=gene_sort_key)
    for gene in all_genes:
        present_in = [g for g in group_names if gene in groups.get(g, set())]
        rows.append({
            "gene_label": gene,
            "n_groups_present": len(present_in),
            "groups_present": ";".join(present_in),
            "presence_pattern": "".join("1" if gene in groups.get(g, set()) else "0" for g in group_names),
        })
    return rows


def plot_group_intersections(intersection_rows: list[dict], out_dir: Path, prefix: str, dpi: int, formats: list[str]) -> list[Path]:
    paths = []
    if not intersection_rows:
        return paths
    pattern_counts = Counter(r["presence_pattern"] for r in intersection_rows)
    top = pattern_counts.most_common(25)
    if not top:
        return paths
    labels = [p for p, _ in top]
    counts = [c for _, c in top]
    fig_w = max(8, min(16, 0.35 * len(labels) + 4))
    fig, ax = plt.subplots(figsize=(fig_w, 5.2))
    ax.bar(range(len(labels)), counts)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=8)
    ax.set_ylabel("Number of genes")
    ax.set_xlabel("Presence pattern across taxon groups")
    ax.set_title("Gene-set intersections by taxon group")
    ax.text(0.99, -0.22, "Each binary pattern follows the taxon-group order in the TSV table.", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#666666")
    fig.tight_layout()
    for fmt in formats:
        out = out_dir / f"{prefix}_gene_set_intersections.{fmt}"
        save_figure_safely(fig, out, requested_dpi=dpi, bbox_inches="tight")
        paths.append(out)
    plt.close(fig)
    return paths




def create_plots_summary_pdf(image_paths: list[Path], out_pdf: Path, title: str = "Exploratory plots summary") -> Optional[Path]:
    """Cria um PDF único com uma imagem/gráfico por página.

    Usa apenas imagens raster que o Matplotlib consegue ler diretamente (PNG/JPG/TIFF).
    Para garantir a criação deste PDF, o gerador adiciona PNG aos formatos temporariamente
    quando a opção de PDF único estiver marcada.
    """
    raster_ext = {".png", ".jpg", ".jpeg", ".tif", ".tiff"}
    raster_paths = [Path(p) for p in image_paths if Path(p).suffix.lower() in raster_ext and Path(p).exists()]
    if not raster_paths:
        return None
    out_pdf = Path(out_pdf)
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    try:
        with PdfPages(out_pdf) as pdf:
            for img_path in raster_paths:
                try:
                    img = plt.imread(str(img_path))
                    h, w = img.shape[:2]
                    fig_w = 11.0
                    fig_h = max(6.0, min(14.5, fig_w * h / max(w, 1)))
                    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
                    ax.imshow(img)
                    ax.axis("off")
                    ax.set_title(img_path.name, fontsize=10, pad=10)
                    fig.tight_layout()
                    pdf.savefig(fig, bbox_inches="tight")
                    plt.close(fig)
                except Exception:
                    try:
                        plt.close("all")
                    except Exception:
                        pass
                    continue
        return out_pdf if out_pdf.exists() else None
    except Exception:
        return None


def export_exploratory_analysis(
    records: list[MitogenomeRecord],
    output_prefix: str | Path,
    plot_dir: str | Path,
    xlsx_dir: str | Path,
    start_gene: str | None = "ATP6",
    write_tsv: bool = True,
    write_xlsx: bool = True,
    make_plots: bool = True,
    make_boxplot: bool = True,
    make_heatmaps: bool = True,
    make_ordination: bool = True,
    make_intersections: bool = True,
    make_cluster_heatmap: bool = True,
    highlighted_accessions: Optional[set[str]] = None,
    dpi: int = 450,
    plot_formats: Optional[list[str]] = None,
    make_summary_pdf: bool = False,
) -> list[Path]:
    """Gera tabelas e gráficos exploratórios sem alterar a figura principal.

    V11 organiza os resultados em subpastas lógicas para facilitar inspeção:
    tabelas, matrizes de distância, ordenações, gráficos por tipo, XLSX e README.
    """
    records = ordered_records(records)
    if not records:
        return []
    output_prefix = Path(output_prefix)
    plot_root = Path(plot_dir)
    xlsx_dir = Path(xlsx_dir)
    plot_formats = plot_formats or ["png", "pdf"]
    if make_summary_pdf and "png" not in [f.lower() for f in plot_formats]:
        # Garante imagens raster para compor o PDF único de conferência.
        plot_formats = list(plot_formats) + ["png"]
    highlighted_accessions = highlighted_accessions or set()

    analytics_root = output_prefix.parent
    tables_dir = analytics_root / "01_TSV_TABLES"
    distance_dir = analytics_root / "02_DISTANCE_MATRICES"
    ordination_dir = analytics_root / "03_ORDINATION_TABLES"
    readme_dir = analytics_root / "00_README"
    plot_dirs = {
        "boxplots": plot_root / "01_BOXPLOTS",
        "heatmaps": plot_root / "02_HEATMAPS",
        "ordination": plot_root / "03_ORDINATION_PLOTS",
        "intersections": plot_root / "04_INTERSECTIONS_UPSET_VENN_STYLE",
        "cluster": plot_root / "05_CLUSTER_HEATMAPS",
        "summary": plot_root / "00_SUMMARY_PDF",
    }
    for folder in [analytics_root, tables_dir, distance_dir, ordination_dir, readme_dir, xlsx_dir, *plot_dirs.values()]:
        folder.mkdir(parents=True, exist_ok=True)

    prefix = safe_prefix(output_prefix.name)
    paths: list[Path] = []

    genes = canonical_gene_list(records, start_gene=start_gene)
    count_rows = build_gene_count_matrix(records, genes, start_gene=start_gene)
    presence_rows = build_gene_presence_matrix(records, genes, start_gene=start_gene)
    orientation_rows = build_gene_orientation_matrix(records, genes, start_gene=start_gene)
    orientation_numeric_rows = build_gene_orientation_numeric_matrix(orientation_rows, genes)
    length_matrix_rows, length_summary_rows = build_gene_length_matrices(records, genes, start_gene=start_gene)
    adjacency_rows = build_gene_adjacency_rows(records, start_gene=start_gene, circular=True)
    pattern_rows = build_order_pattern_rows(records, start_gene=start_gene)
    ref_rows = build_reference_comparison_rows(records, genes, start_gene=start_gene)
    intersection_rows = build_group_intersection_rows(records, start_gene=start_gene)

    distance_enabled = len(records) <= MAX_DISTANCE_RECORDS
    if distance_enabled:
        adj_dist = adjacency_jaccard_distance_matrix(records, start_gene=start_gene)
        count_dist = count_bray_curtis_distance_matrix(count_rows, genes)
        orient_dist = orientation_hamming_distance_matrix(orientation_rows, genes)
        length_dist = length_euclidean_distance_matrix(length_matrix_rows, genes)
    else:
        adj_dist = count_dist = orient_dist = length_dist = []

    main_tables = {
        "gene_count_matrix": count_rows,
        "gene_presence_matrix": presence_rows,
        "gene_orientation_matrix": orientation_rows,
        "gene_orientation_numeric_matrix": orientation_numeric_rows,
        "gene_length_matrix_mean_bp": length_matrix_rows,
        "gene_length_summary": length_summary_rows,
        "gene_adjacencies_circular": adjacency_rows,
        "gene_order_patterns": pattern_rows,
        "reference_comparison": ref_rows,
        "gene_set_intersections_by_taxon": intersection_rows,
    }
    distance_tables = {}
    if distance_enabled:
        distance_tables.update({
            "distance_adjacency_jaccard": build_distance_matrix_rows(records, "adjacency_jaccard", adj_dist),
            "distance_gene_count_braycurtis": build_distance_matrix_rows(records, "gene_count_braycurtis", count_dist),
            "distance_orientation_hamming": build_distance_matrix_rows(records, "orientation_hamming", orient_dist),
            "distance_gene_length_euclidean": build_distance_matrix_rows(records, "gene_length_euclidean_zscore", length_dist),
        })
    else:
        distance_tables["distance_matrices_SKIPPED"] = [{
            "records": len(records),
            "limit": MAX_DISTANCE_RECORDS,
            "reason": "Distance matrices are O(n²) and were skipped to avoid excessive memory use. Use a subset for PCoA/NMDS/cluster analyses.",
        }]

    if write_tsv:
        for name, rows in main_tables.items():
            p = rows_to_tsv(tables_dir / f"{prefix}_{name}.tsv", rows)
            if p:
                paths.append(p)
        for name, rows in distance_tables.items():
            p = rows_to_tsv(distance_dir / f"{prefix}_{name}.tsv", rows)
            if p:
                paths.append(p)

    if write_xlsx:
        xlsx_sheets = dict(main_tables)
        xlsx_sheets.update(distance_tables)
        p = write_formatted_xlsx(xlsx_dir / f"{prefix}_exploratory_tables.xlsx", xlsx_sheets)
        if p:
            paths.append(p)

    plot_paths: list[Path] = []
    if make_plots:
        if make_boxplot:
            plot_paths.extend(plot_gene_length_boxplots(length_summary_rows, genes, highlighted_accessions, plot_dirs["boxplots"], prefix, dpi, plot_formats))
        if make_heatmaps:
            plot_paths.extend(plot_heatmap(count_rows, genes, plot_dirs["heatmaps"], prefix, "Gene count matrix", "gene_count_heatmap", dpi, plot_formats))
            plot_paths.extend(plot_heatmap(orientation_numeric_rows, genes, plot_dirs["heatmaps"], prefix, "Gene orientation matrix", "gene_orientation_heatmap", dpi, plot_formats))
        if make_cluster_heatmap and distance_enabled:
            plot_paths.extend(plot_cluster_heatmap(count_rows, genes, count_dist, plot_dirs["cluster"], prefix, dpi, plot_formats))
        if make_intersections:
            plot_paths.extend(plot_group_intersections(intersection_rows, plot_dirs["intersections"], prefix, dpi, plot_formats))
        if make_ordination and distance_enabled:
            plot_paths.extend(write_ordination_rows(records, "adjacency_jaccard", adj_dist, ordination_dir, prefix, True, dpi, plot_formats, plot_out_dir=plot_dirs["ordination"]))
            plot_paths.extend(write_ordination_rows(records, "gene_count_braycurtis", count_dist, ordination_dir, prefix, True, dpi, plot_formats, plot_out_dir=plot_dirs["ordination"]))
            plot_paths.extend(write_ordination_rows(records, "orientation_hamming", orient_dist, ordination_dir, prefix, True, dpi, plot_formats, plot_out_dir=plot_dirs["ordination"]))
            plot_paths.extend(write_ordination_rows(records, "gene_length_euclidean_zscore", length_dist, ordination_dir, prefix, True, dpi, plot_formats, plot_out_dir=plot_dirs["ordination"]))
        paths.extend(plot_paths)

        if make_summary_pdf:
            p = create_plots_summary_pdf(plot_paths, plot_dirs["summary"] / f"{prefix}_all_exploratory_plots_summary.pdf")
            if p:
                paths.append(p)

    readme = readme_dir / f"{prefix}_exploratory_README.txt"
    readme.write_text(
        "Exploratory mitogenome architecture outputs\n"
        "==========================================\n\n"
        "TSV files are technical outputs for scripts. XLSX files are formatted for manual inspection in Excel.\n"
        "Outputs are organized in subfolders: 01_TSV_TABLES, 02_DISTANCE_MATRICES, 03_ORDINATION_TABLES, 06_EXPLORATORY_PLOTS and 07_XLSX_REPORTS.\n"
        "The figure module can be used for selected records, whereas this exploratory module can process all loaded GBKs.\n\n"
        "Main tables:\n"
        "- gene_count_matrix: copy number of each standardized gene per mitogenome.\n"
        "- gene_orientation_matrix: +, -, mixed, unknown or absent for each gene.\n"
        "- gene_length_matrix_mean_bp and gene_length_summary: gene-size variation.\n"
        "- gene_adjacencies_circular: adjacent gene pairs used to represent architecture.\n"
        "- distance_*: distance matrices for PCoA/NMDS and exploratory comparisons.\n"
        "- gene_set_intersections_by_taxon: gene-set intersection patterns by taxon group.\n\n"
        "Gene filtering:\n"
        "Only the genes/groups selected in the interface are included in these outputs.\n\n"
        "Ordination notes:\n"
        "PCoA is generated from distance matrices. NMDS is generated only when scikit-learn is installed.\n"
        f"Distance matrices/ordination/cluster heatmap are skipped automatically above {MAX_DISTANCE_RECORDS} records to prevent memory errors.\n",
        encoding="utf-8",
    )
    paths.append(readme)
    return paths


class Generation:
    def _selected_feature_types(self) -> set[str]:
        """Retorna os grupos de features ativados na interface."""
        selected = set()
        try:
            if self.include_cds_var.get():
                selected.add("CDS")
            if self.include_rrna_var.get():
                selected.add("rRNA")
            if self.include_trna_var.get():
                selected.add("tRNA")
            if self.include_other_var.get():
                selected.add("other")
        except Exception:
            return {"CDS", "rRNA", "tRNA", "other"}
        return selected
    def _selected_formats(self) -> list[str]:
        formats = []
        if self.format_svg_var.get():
            formats.append("svg")
        if self.format_pdf_var.get():
            formats.append("pdf")
        if self.format_png_var.get():
            formats.append("png")
        if self.format_tiff_var.get():
            formats.append("tiff")
        if self.format_jpg_var.get():
            formats.append("jpg")
        return formats

    def _selected_analytics_formats(self) -> list[str]:
        """Retorna os formatos selecionados para os gráficos exploratórios.

        Mantém esta seleção independente dos formatos da figura principal, pois
        os gráficos exploratórios podem precisar de PNG/JPG/TIFF para visualização
        rápida e/ou para compor o PDF-resumo, enquanto a figura principal costuma
        priorizar SVG/PDF.
        """
        formats = []
        try:
            if self.analytics_plot_pdf_var.get():
                formats.append("pdf")
            if self.analytics_plot_png_var.get():
                formats.append("png")
            if self.analytics_plot_svg_var.get():
                formats.append("svg")
            if self.analytics_plot_tiff_var.get():
                formats.append("tiff")
            if self.analytics_plot_jpg_var.get():
                formats.append("jpg")
        except Exception:
            return ["png", "pdf"]
        return formats

    def generate_figure(self):
        selected_items = [item for item in self.samples if item.selected]
        all_items_ordered = list(self.samples)
        original_position = {id(item): pos for pos, item in enumerate(self.samples)}
        selected_items = sorted(selected_items, key=lambda item: (item.order, original_position.get(id(item), 0)))
        all_items_ordered = sorted(all_items_ordered, key=lambda item: (item.order, original_position.get(id(item), 0)))

        generate_standard = self.figure_standard_var.get()
        generate_orientation = self.figure_orientation_var.get()
        generate_tables = self.gene_table_var.get()
        generate_caption = self.caption_txt_var.get()
        generate_analytics = self.analytics_var.get()

        if not any([generate_standard, generate_orientation, generate_tables, generate_caption, generate_analytics]):
            messagebox.showerror("Sem saída", "Selecione pelo menos uma saída: figura, tabelas, caption ou análises exploratórias.")
            return

        needs_selected = any([generate_standard, generate_orientation, generate_tables, generate_caption])
        if needs_selected and not selected_items:
            messagebox.showerror("Sem amostras", "Selecione pelo menos uma amostra para gerar figura, tabelas básicas ou caption.")
            return

        analysis_items = all_items_ordered if self.analytics_all_loaded_var.get() else selected_items
        if generate_analytics and not analysis_items:
            messagebox.showerror("Sem amostras", "Carregue GBKs ou selecione amostras para gerar as análises exploratórias.")
            return

        formats = self._selected_formats()
        if (generate_standard or generate_orientation) and not formats:
            messagebox.showerror("Sem formato", "Selecione pelo menos um formato de figura.")
            return
        if (generate_standard or generate_orientation) and len(selected_items) > MAX_AUTO_FIGURE_RECORDS:
            proceed = messagebox.askyesno(
                "Figura muito grande",
                f"Você selecionou {len(selected_items)} amostras para a figura. A V11 não bloqueia a geração, mas imagens com muitas linhas podem ficar muito grandes e consumir bastante memória, especialmente em PNG/TIFF/JPG.\n\n"
                "Deseja continuar gerando a figura mesmo assim?",
            )
            if not proceed:
                return

        try:
            dpi = int(self.dpi_var.get())
            if dpi < 72:
                raise ValueError
        except Exception:
            messagebox.showerror("DPI inválido", "Informe um DPI inteiro válido, por exemplo 300, 450 ou 600.")
            return

        output_dir = Path(self.output_dir_var.get()).expanduser()
        try:
            output_dir.mkdir(parents=True, exist_ok=True)
        except Exception as exc:
            messagebox.showerror("Pasta inválida", f"Não foi possível criar/acessar a pasta de saída:\n{exc}")
            return

        prefix_name = safe_prefix(self.prefix_var.get())
        anchor = self.anchor_var.get()
        start_gene = None if anchor == "Preservar ordem original" else anchor
        width_mode = self.width_mode_var.get()

        include_types = self._selected_feature_types()
        selected_gene_labels = self.selected_gene_labels
        raw_records = [item.as_plot_record() for item in selected_items]
        records = filter_records_by_gene_selection(raw_records, include_types, selected_gene_labels)
        highlight_indices = {i for i, item in enumerate(selected_items) if item.highlight}
        raw_analysis_records = [item.as_plot_record() for item in analysis_items]
        analysis_records = filter_records_by_gene_selection(raw_analysis_records, include_types, selected_gene_labels)
        if (generate_standard or generate_orientation or generate_tables or generate_caption or generate_analytics) and not any(r.features for r in (records if needs_selected else analysis_records)):
            messagebox.showerror("Sem genes após filtro", "Nenhum gene/feature permaneceu após o filtro de grupos/genes individuais. Ajuste a seleção de genes.")
            return
        highlighted_accessions = {item.display_accession.strip() for item in analysis_items if item.highlight}
        highlighted_accessions |= {item.record.accession_label.strip() for item in analysis_items if item.highlight}
        highlighted_accessions = {x for x in highlighted_accessions if x}

        try:
            layout = make_output_layout(output_dir, prefix_name, organize=self.organize_output_var.get())
            paths: list[Path] = []

            if generate_standard:
                output_prefix = layout["standard"] / prefix_name
                paths.extend(draw_gene_order_schematic(
                    records=records,
                    output_prefix=output_prefix,
                    formats=formats,
                    start_gene=start_gene,
                    width_mode=width_mode,
                    title=self.title_var.get().strip() or None,
                    subtitle=self.subtitle_var.get().strip() or None,
                    highlight_indices=highlight_indices,
                    show_scale_note=self.scale_note_var.get(),
                    show_legend=self.legend_var.get(),
                    dpi=dpi,
                    orientation_mode="none",
                ))

            if generate_orientation:
                output_prefix = layout["orientation"] / f"{prefix_name}_orientation"
                paths.extend(draw_gene_order_schematic(
                    records=records,
                    output_prefix=output_prefix,
                    formats=formats,
                    start_gene=start_gene,
                    width_mode=width_mode,
                    title=self.title_var.get().strip() or None,
                    subtitle=self.subtitle_var.get().strip() or None,
                    highlight_indices=highlight_indices,
                    show_scale_note=self.scale_note_var.get(),
                    show_legend=self.legend_var.get(),
                    dpi=dpi,
                    orientation_mode=self.orientation_mode_var.get(),
                ))

            if generate_tables:
                table_prefix = layout["tables"] / prefix_name
                paths.extend(export_gene_tables(records=records, output_prefix=table_prefix, start_gene=start_gene))

            if generate_caption:
                caption_text = build_caption_text(
                    records=records,
                    start_gene=start_gene,
                    highlight_indices=highlight_indices,
                    include_sample_list=self.caption_detail_var.get(),
                )
                caption_path = (layout["captions"] / f"{prefix_name}_caption.txt")
                caption_path.write_text(caption_text + "\n", encoding="utf-8")
                paths.append(caption_path)

            if generate_analytics:
                analysis_prefix = layout["analytics"] / prefix_name
                plot_formats = self._selected_analytics_formats()
                if not plot_formats:
                    plot_formats = ["png", "pdf"]
                paths.extend(export_exploratory_analysis(
                    records=analysis_records,
                    output_prefix=analysis_prefix,
                    plot_dir=layout["plots"],
                    xlsx_dir=layout["xlsx"],
                    start_gene=start_gene,
                    write_tsv=self.analytics_tsv_var.get(),
                    write_xlsx=self.analytics_xlsx_var.get(),
                    make_plots=self.analytics_plots_var.get(),
                    make_boxplot=self.analytics_boxplot_var.get(),
                    make_heatmaps=self.analytics_heatmap_var.get(),
                    make_ordination=self.analytics_ordination_var.get(),
                    make_intersections=self.analytics_intersections_var.get(),
                    make_cluster_heatmap=self.analytics_cluster_heatmap_var.get(),
                    highlighted_accessions=highlighted_accessions,
                    dpi=dpi,
                    plot_formats=plot_formats,
                    make_summary_pdf=self.analytics_summary_pdf_var.get(),
                ))
        except Exception as exc:
            traceback_text = traceback.format_exc()
            self.status_var.set("Erro ao gerar saídas.")
            messagebox.showerror("Erro ao gerar saídas", f"{exc}\n\nDetalhes técnicos:\n{traceback_text[-2500:]}")
            return

        self.status_var.set("Saídas geradas: " + "; ".join(str(p) for p in paths[:12]) + (" ..." if len(paths) > 12 else ""))
        messagebox.showinfo("Saídas geradas", "Arquivos gerados com sucesso:\n\n" + "\n".join(str(p) for p in paths[:60]) + (f"\n... mais {len(paths)-60} arquivo(s)." if len(paths) > 60 else ""))

