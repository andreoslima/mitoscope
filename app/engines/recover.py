# 66_RECOVER_MITOG-INFO_NCBI — V18
# Reconhecimento robusto de genes mitocondriais: revisão de dicionário e lógica de matching.

import os
from Bio import Entrez, SeqIO
import io
import re
import textwrap
from collections import Counter
import pandas as pd
import threading
import time
import json
import xlsxwriter
def get_taxonomy_details(taxid, email):
    """
    Busca a taxonomia completa (Filo, Classe, Ordem, etc.) para um dado TaxID.
    """
    rank_map = {
        'phylum': 'Filo', 'class': 'Classe', 'order': 'Ordem',
        'family': 'Família', 'genus': 'Gênero'
    }
    taxonomy_details = {v: 'N/A' for v in rank_map.values()}
    if not taxid: return taxonomy_details
    try:
        Entrez.email = email
        handle = Entrez.efetch(db="taxonomy", id=taxid, retmode="xml")
        records = Entrez.read(handle)
        handle.close()
        if records:
            lineage = records[0].get('LineageEx', [])
            for rank_info in lineage:
                rank = rank_info.get('Rank')
                if rank in rank_map:
                    taxonomy_details[rank_map[rank]] = rank_info.get('ScientificName', 'N/A')
    except Exception as e:
        print(f"Erro ao buscar taxonomia para o TaxID {taxid}: {e}")
    return taxonomy_details

import re
import unicodedata


def _ascii_mito_text(value):
    """Normaliza texto para comparação sem destruir a informação alfanumérica."""
    s = str(value or "").strip().lower()
    if not s:
        return ""
    s = unicodedata.normalize("NFKD", s)
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    s = s.replace("α", "alpha").replace("β", "beta")
    s = re.sub(r"[_/\\]+", " ", s)
    s = re.sub(r"[\-–—]+", " ", s)
    s = re.sub(r"[^a-z0-9+()\[\] ]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def _compact_mito_text(value):
    """Versão compacta (somente a-z/0-9) usada para aliases exatos."""
    return re.sub(r"[^a-z0-9]+", "", _ascii_mito_text(value))


def _qualifier_values(feature, keys):
    """Retorna valores textuais de qualifiers em ordem de confiança."""
    out = []
    quals = getattr(feature, "qualifiers", {}) or {}
    for key in keys:
        vals = quals.get(key, [])
        if isinstance(vals, (str, int, float)):
            vals = [vals]
        for v in vals or []:
            text = str(v).strip()
            if text:
                out.append(text)
    return out


# ---- Protein-coding genes --------------------------------------------------
# Canonical output keys are intentionally the same as V17 to preserve the GUI,
# Excel schema and downstream compatibility.
_CDS_EXACT_ALIASES = {
    # ATP synthase
    "atp6": "atp6", "atpase6": "atp6", "at6": "atp6",
    "atpsynthasesubunit6": "atp6", "atpsynthasef0subunit6": "atp6",
    "atpsynthasefosubunit6": "atp6", "atpasesubunit6": "atp6",
    "atp8": "atp8", "atpase8": "atp8", "at8": "atp8", "apt8": "atp8",
    "atpsynthasesubunit8": "atp8", "atpsynthasef0subunit8": "atp8",
    "atpsynthasefosubunit8": "atp8", "atpasesubunit8": "atp8",

    # Cytochrome c oxidase
    "cox1": "cox1", "coi": "cox1", "coxi": "cox1", "co1": "cox1",
    "cox2": "cox2", "coii": "cox2", "coxii": "cox2", "co2": "cox2",
    "cox3": "cox3", "coiii": "cox3", "coxiii": "cox3", "co3": "cox3",

    # Cytochrome b
    "cob": "cob", "cytb": "cob", "cyb": "cob", "cytochromeb": "cob",

    # NADH dehydrogenase
    "nd1": "nad1", "nad1": "nad1", "nadh1": "nad1",
    "nd2": "nad2", "nad2": "nad2", "nadh2": "nad2",
    "nd3": "nad3", "nad3": "nad3", "nadh3": "nad3",
    "nd4l": "nad4l", "nad4l": "nad4l", "nadh4l": "nad4l", "nd41": "nad4l",
    "nd4": "nad4", "nad4": "nad4", "nadh4": "nad4",
    "nd5": "nad5", "nad5": "nad5", "nadh5": "nad5",
    "nd6": "nad6", "nad6": "nad6", "nadh6": "nad6",
}

# Aliases históricos/erros de digitação já presentes nos scripts fornecidos.
# São aceitos APENAS em campos simbólicos e por igualdade exata, nunca como
# substring de /product ou /note, reduzindo drasticamente falsos positivos.
_CDS_LEGACY_SYMBOL_ALIASES = {
    "ctyb": "cob", "cybt": "cob", "gytb": "cob", "cb": "cob",
    "dn1": "nad1", "nd1ll": "nad1", "nadhi": "nad1",
    "na4l": "nad4l",
    "md5": "nad5", "nnd5": "nad5", "nd50": "nad5",
}


def _strip_mt_prefix_compact(compact):
    """Remove prefixo humano/RefSeq MT- apenas quando ele precede um símbolo conhecido."""
    if compact.startswith("mt") and len(compact) > 2:
        return compact[2:]
    return compact


def _canonicalize_cds_symbol(value, allow_legacy=False):
    comp = _compact_mito_text(value)
    if not comp:
        return None
    candidates = [comp]
    stripped = _strip_mt_prefix_compact(comp)
    if stripped != comp:
        candidates.append(stripped)
    for c in candidates:
        if c in _CDS_EXACT_ALIASES:
            return _CDS_EXACT_ALIASES[c]
        if allow_legacy and c in _CDS_LEGACY_SYMBOL_ALIASES:
            return _CDS_LEGACY_SYMBOL_ALIASES[c]
    return None


def _roman_subunit_to_int(token):
    t = str(token or "").strip().lower()
    return {"i": 1, "ii": 2, "iii": 3, "iv": 4, "v": 5, "vi": 6,
            "1": 1, "2": 2, "3": 3, "4": 4, "5": 5, "6": 6}.get(t)


def _canonicalize_cds_product(value):
    """Reconhece nomes de produto por padrões biológicos com fronteiras."""
    norm = _ascii_mito_text(value)
    if not norm:
        return None

    # Primeiro tenta alias exato já normalizado (seguro para produtos curtos).
    direct = _canonicalize_cds_symbol(norm, allow_legacy=False)
    if direct:
        return direct

    # Também aceita nomes de produto historicamente encontrados sem espaços/
    # hífens. O teste é por padrão COMPLETO do produto compactado, não por
    # substring, portanto ``...4l`` nunca cai em ``...4`` e COX2/3 nunca
    # caem em COX1.
    comp = _compact_mito_text(norm)
    m = re.fullmatch(
        r"(?:nadh(?:ubiquinone)?(?:dehydrogenase|ubiquinoneoxidoreductase)(?:subunit|chain)?|"
        r"nicotinamideadeninedinucleotidedehydrogenase(?:subunit)?)(4l|[1-6]|i|ii|iii|iv|v|vi)",
        comp, flags=re.I)
    if m:
        tok = m.group(1).lower()
        if tok == "4l":
            return "nad4l"
        n = _roman_subunit_to_int(tok)
        if n in (1, 2, 3, 4, 5, 6):
            return f"nad{n}"

    m = re.fullmatch(
        r"cytochrome(?:c)?oxidase(?:subunit)?(iii|ii|i|3|2|1)",
        comp, flags=re.I)
    if m:
        n = _roman_subunit_to_int(m.group(1))
        if n in (1, 2, 3):
            return f"cox{n}"

    if re.fullmatch(r"(?:apo)?cytochromeb(?:gene|protein|apoprotein)?", comp, flags=re.I) or \
       re.fullmatch(r"cytochromebapoprotein", comp, flags=re.I):
        return "cob"

    m = re.fullmatch(
        r"atp(?:synthase|ase)?(?:(?:f0|fo))?(?:subunit)?(viii|vi|8|6)",
        comp, flags=re.I)
    if m:
        return "atp6" if m.group(1).lower() in ("vi", "6") else "atp8"

    # ND4L PRECISA preceder ND4. O grupo 4l vem antes dos números simples.
    nad_patterns = [
        r"\bnadh\s*(?:ubiquinone\s*)?(?:dehydrogenase|ubiquinone\s+oxidoreductase)\s*(?:subunit|chain)?\s*(4l|[1-6]|i|ii|iii|iv|v|vi)\b",
        r"\bnicotinamide\s+adenine\s+dinucleotide\s+dehydrogenase\s*(?:subunit)?\s*(4l|[1-6]|i|ii|iii|iv|v|vi)\b",
    ]
    for pat in nad_patterns:
        m = re.search(pat, norm, flags=re.I)
        if m:
            tok = m.group(1).lower()
            if tok == "4l":
                return "nad4l"
            n = _roman_subunit_to_int(tok)
            if n in (1, 2, 3, 4, 5, 6):
                return f"nad{n}"

    # COX3/COX2/COX1 resolvidos pelo subunit capturado, não por substring.
    m = re.search(
        r"\bcytochrome\s+(?:c\s+)?oxidase\s*(?:subunit)?\s*(iii|ii|i|3|2|1)\b",
        norm, flags=re.I)
    if m:
        n = _roman_subunit_to_int(m.group(1))
        if n in (1, 2, 3):
            return f"cox{n}"

    # Cytochrome b / apocytochrome b.
    if re.search(r"\b(?:apo\s*)?cytochrome\s*b\b", norm, flags=re.I):
        return "cob"

    # ATP synthase / ATPase subunits 6 and 8.
    m = re.search(
        r"\batp\s*(?:synthase|ase)?\s*(?:(?:f0|fo)\s*)?(?:subunit)?\s*(viii|vi|8|6)\b",
        norm, flags=re.I)
    if m:
        tok = m.group(1).lower()
        if tok in ("vi", "6"):
            return "atp6"
        if tok in ("viii", "8"):
            return "atp8"

    return None


def _detect_cds_gene(feature):
    # Campos simbólicos: aliases exatos e legados são aceitáveis.
    for value in _qualifier_values(feature, ("gene", "gene_synonym", "standard_name")):
        hit = _canonicalize_cds_symbol(value, allow_legacy=True)
        if hit:
            return hit
        hit = _canonicalize_cds_product(value)
        if hit:
            return hit

    # /product é a principal fonte quando /gene está ausente.
    for value in _qualifier_values(feature, ("product",)):
        hit = _canonicalize_cds_product(value)
        if hit:
            return hit

    # /note e /function são fallback conservador: somente padrões biológicos
    # explícitos; não usamos aliases curtos genéricos por substring.
    for value in _qualifier_values(feature, ("note", "function")):
        hit = _canonicalize_cds_product(value)
        if hit:
            return hit
    return None


# ---- rRNA ------------------------------------------------------------------
_RRNA_EXACT = {
    # Small subunit / 12S — exact-only aliases, safe because feature.type=rRNA
    "rrns": "rrnS", "rrn12": "rrnS", "rrn12s": "rrnS", "12s": "rrnS",
    "12srrna": "rrnS", "12srna": "rrnS", "12sribosomalrna": "rrnS",
    "rns": "rrnS", "rnr1": "rrnS", "mtrnr1": "rrnS",
    "srrna": "rrnS", "srna": "rrnS", "rrnas": "rrnS",
    "ssu": "rrnS", "ssurrna": "rrnS", "ssuribosomalrna": "rrnS",
    "smallsubunitribosomalrna": "rrnS", "rrns12s": "rrnS",
    # Large subunit / 16S
    "rrnl": "rrnL", "rrn16": "rrnL", "rrn16s": "rrnL", "16s": "rrnL",
    "16srrna": "rrnL", "16srna": "rrnL", "16sribosomalrna": "rrnL",
    "rnl": "rrnL", "rnr2": "rrnL", "mtrnr2": "rrnL",
    "lrrna": "rrnL", "lrna": "rrnL", "rrnal": "rrnL",
    "lsu": "rrnL", "lsurrna": "rrnL", "lsuribosomalrna": "rrnL",
    "largesubunitribosomalrna": "rrnL", "mtlsurrna": "rrnL", "rrnl16s": "rrnL",
}


def _canonicalize_rrna(value):
    comp = _compact_mito_text(value)
    if comp:
        for c in (comp, _strip_mt_prefix_compact(comp)):
            if c in _RRNA_EXACT:
                return _RRNA_EXACT[c]

    norm = _ascii_mito_text(value)
    if not norm:
        return None

    if re.search(r"\b12s\s*(?:ribosomal\s*)?rna\b", norm) or \
       re.search(r"\bsmall\s+subunit\s+(?:ribosomal\s+rna|rrna)\b", norm) or \
       re.search(r"\bssu\s*(?:ribosomal\s+rna|rrna)\b", norm):
        return "rrnS"

    if re.search(r"\b16s\s*(?:ribosomal\s*)?rna\b", norm) or \
       re.search(r"\blarge\s+subunit\s+(?:ribosomal\s+rna|rrna)\b", norm) or \
       re.search(r"\blsu\s*(?:ribosomal\s+rna|rrna)\b", norm):
        return "rrnL"
    return None


def _detect_rrna_gene(feature):
    for value in _qualifier_values(feature, ("gene", "gene_synonym", "standard_name", "product", "note")):
        hit = _canonicalize_rrna(value)
        if hit:
            return hit
    return None


# ---- tRNA ------------------------------------------------------------------
_AA_TO_TRN = {
    # 1-letter
    "a": "trnA", "r": "trnR", "n": "trnN", "d": "trnD", "c": "trnC",
    "q": "trnQ", "e": "trnE", "g": "trnG", "h": "trnH", "i": "trnI",
    "l": "trnL", "k": "trnK", "m": "trnM", "f": "trnF", "p": "trnP",
    "s": "trnS", "t": "trnT", "w": "trnW", "y": "trnY", "v": "trnV",
    # 3-letter
    "ala": "trnA", "arg": "trnR", "asn": "trnN", "asp": "trnD", "cys": "trnC",
    "gln": "trnQ", "glu": "trnE", "gly": "trnG", "his": "trnH", "ile": "trnI",
    "leu": "trnL", "lys": "trnK", "met": "trnM", "phe": "trnF", "pro": "trnP",
    "ser": "trnS", "thr": "trnT", "trp": "trnW", "tyr": "trnY", "val": "trnV",
    # full names
    "alanine": "trnA", "arginine": "trnR", "asparagine": "trnN",
    "aspartate": "trnD", "asparticacid": "trnD", "cysteine": "trnC",
    "glutamine": "trnQ", "glutamate": "trnE", "glutamicacid": "trnE",
    "glycine": "trnG", "histidine": "trnH", "isoleucine": "trnI",
    "leucine": "trnL", "lysine": "trnK", "methionine": "trnM",
    "phenylalanine": "trnF", "proline": "trnP", "serine": "trnS",
    "threonine": "trnT", "tryptophan": "trnW", "tyrosine": "trnY", "valine": "trnV",
}


def _trna_from_symbol(value, symbolic_context=False):
    """Reconhece nomes de tRNA sem inferir identidade por uma trinca isolada.

    ``symbolic_context`` é usado somente para /gene, /gene_synonym e
    /standard_name. Assim, um símbolo curto como ``trnA`` é válido nesses
    campos, enquanto um /product genérico ``tRNA`` não vira alanina por acaso.
    """
    norm = _ascii_mito_text(value)
    comp = _compact_mito_text(value)
    if not comp:
        return None

    # Human/RefSeq symbols: MT-TF, MT-TV, MT-TL1/2, MT-TS1/2, etc.
    m = re.fullmatch(r"mtt([arndcqeghilkmfpstwyv])([12])?", comp)
    if m:
        return _AA_TO_TRN.get(m.group(1))

    # Remove optional mt prefix.
    c = comp[2:] if comp.startswith("mt") else comp
    n = norm[3:].strip() if norm.startswith("mt ") else norm

    # /gene-style symbols trnA, trnP(TGG), trnL1, trnS2 etc.
    # Use the NON-COMPACT text here so that 'trnA-ARG' cannot be confused
    # with the named amino acid form 'tRNA-Arg'. A codon suffix is accepted
    # only when a one-letter gene symbol is already explicit.
    if symbolic_context:
        m = re.fullmatch(r"trn\s*([arndcqeghilkmfpstwyv])([123])?", n)
        if m:
            return _AA_TO_TRN.get(m.group(1))
        m = re.fullmatch(
            r"trn\s*([arndcqeghilkmfpstwyv])([123])?\s*(?:\([acgtu]{3}\)|\[[acgtu]{3}\]|[ ]+[acgtu]{3})",
            n)
        if m:
            return _AA_TO_TRN.get(m.group(1))

    # Named forms trnLeu, trnLeu1, trnL(UUR), trnS(AGN), tRNA-Leu etc.
    # Compacting removes punctuation, so we match amino-acid names and the
    # biologically meaningful Leu/Ser codon-family labels explicitly.
    candidates = []
    if c.startswith("transferrna"):
        candidates.append(c[len("transferrna"):])
    if c.startswith("trna"):
        candidates.append(c[4:])
    if c.startswith("trn"):
        candidates.append(c[3:])
    for tail in candidates:
        tail_no_num = re.sub(r"[123]$", "", tail)
        for aa in sorted(_AA_TO_TRN, key=len, reverse=True):
            if tail_no_num == aa or tail_no_num.startswith(aa + "uur") or \
               tail_no_num.startswith(aa + "cun") or tail_no_num.startswith(aa + "agn") or \
               tail_no_num.startswith(aa + "agy") or tail_no_num.startswith(aa + "ucn"):
                # Prevent product 'tRNA' (generic) from becoming trnA.
                if aa == "a" and c == "trna" and not symbolic_context:
                    continue
                return _AA_TO_TRN[aa]

    # Explicit product-like forms: transfer RNA leucine / tRNA-Phe.
    m = re.search(r"\b(?:trna|transfer\s+rna)\s*[\- ]?\s*([a-z]+(?:\s+acid)?)\b", norm)
    if m:
        aa = _compact_mito_text(m.group(1))
        if aa in _AA_TO_TRN and len(aa) > 1:
            return _AA_TO_TRN[aa]
    return None


def _trna_from_anticodon_aa(value):
    """Extrai SOMENTE o campo aa:...; jamais infere aminoácido pela trinca."""
    text = str(value or "")
    # GenBank costuma serializar: (pos:...,aa:Phe,seq:gaa)
    m = re.search(r"(?:^|[,;(\s])aa\s*[:=]\s*([A-Za-z]+)", text, flags=re.I)
    if not m:
        return None
    aa = _compact_mito_text(m.group(1))
    return _AA_TO_TRN.get(aa)


def _detect_trna_gene(feature):
    for value in _qualifier_values(feature, ("gene", "gene_synonym", "standard_name")):
        hit = _trna_from_symbol(value, symbolic_context=True)
        if hit:
            return hit
    for value in _qualifier_values(feature, ("product", "note")):
        hit = _trna_from_symbol(value, symbolic_context=False)
        if hit:
            return hit

    # Anticodon é fallback apenas quando declara explicitamente aa:.
    for value in _qualifier_values(feature, ("anticodon",)):
        hit = _trna_from_anticodon_aa(value)
        if hit:
            return hit

    # Nota como último recurso, ainda exigindo uma expressão de tRNA explícita.
    for value in _qualifier_values(feature, ("note",)):
        hit = _trna_from_symbol(value)
        if hit:
            return hit
    return None


# ---- Control region / replication origins ---------------------------------
def _is_control_region(feature):
    ftype = _ascii_mito_text(getattr(feature, "type", ""))
    if _compact_mito_text(ftype) in {"dloop", "controlregion"}:
        return True

    text = " ".join(_qualifier_values(feature, ("gene", "product", "note", "standard_name", "label")))
    norm = _ascii_mito_text(text)
    if not norm:
        return False
    control_patterns = (
        r"\bd\s*loop\b",
        r"\bdisplacement\s+loop\b",
        r"\bcontrol\s+(?:region|area)\b",
        r"\bregiao\s+de\s+controle\b",
        r"\bmajor\s+non\s*coding\s+region\b",
        r"\ba\s*\+\s*t\s*rich\s+region\b",
        r"\bat\s+rich\s+region\b",
    )
    return any(re.search(p, norm, flags=re.I) for p in control_patterns)


def _is_replication_origin(feature):
    ftype = _compact_mito_text(getattr(feature, "type", ""))
    if ftype in {"reporigin", "originofreplication"}:
        return True

    vals = _qualifier_values(feature, ("gene", "product", "note", "standard_name", "label"))
    # Exact symbolic names first: OL/OH/OriL/OriH.
    for v in vals:
        comp = _compact_mito_text(v)
        if comp in {"ol", "oh", "oril", "orih", "reporigin"}:
            return True

    norm = _ascii_mito_text(" ".join(vals))
    if not norm:
        return False
    origin_patterns = (
        r"\borigin\s+of\s+(?:light|heavy|l|h)[\s-]*strand\s+replication\b",
        r"\borigin\s+of\s+replication\b",
        r"\breplication\s+origin\b",
        r"\b(?:light|heavy|l|h)[\s-]*strand\s+origin\b",
    )
    return any(re.search(p, norm, flags=re.I) for p in origin_patterns)


def extract_record_summary(record, taxonomy_data):
    """
    V18: extrai o resumo de um registro mitocondrial com reconhecimento
    hierárquico e conservador de genes.

    Mantém exatamente as mesmas chaves/colunas do V17 para compatibilidade,
    mas corrige as colisões de nomes e amplia as variantes reconhecidas.
    """
    specific_keys = [
        "atp6", "atp8", "cob", "cox1", "cox2", "cox3",
        "nad1", "nad2", "nad3", "nad4l", "nad4", "nad5", "nad6",
        "rrnL", "rrnS",
        "trnA", "trnC", "trnD", "trnE", "trnF", "trnG", "trnH", "trnI",
        "trnK", "trnL", "trnM", "trnN", "trnP", "trnQ", "trnR", "trnS",
        "trnT", "trnV", "trnW", "trnY",
    ]
    feature_counts = {key: 0 for key in specific_keys}
    feature_counts.update({"CDS": 0, "tRNA": 0, "rRNA": 0,
                           "D-loop": 0, "Origem de Replicação": 0})

    for feature in record.features:
        ftype_raw = str(getattr(feature, "type", "") or "")
        ftype = ftype_raw.lower()
        if ftype == "source":
            continue

        # Contagens gerais por tipo.
        if ftype == "cds":
            feature_counts["CDS"] += 1
            hit = _detect_cds_gene(feature)
            if hit:
                feature_counts[hit] += 1

        elif ftype == "trna":
            feature_counts["tRNA"] += 1
            hit = _detect_trna_gene(feature)
            if hit:
                feature_counts[hit] += 1

        elif ftype == "rrna":
            feature_counts["rRNA"] += 1
            hit = _detect_rrna_gene(feature)
            if hit:
                feature_counts[hit] += 1

        # Região de controle / D-loop e origens de replicação são tratadas
        # separadamente das classes de genes. rep_origin tem prioridade sobre
        # texto de control region para não contar a mesma feature nas duas classes.
        if _is_replication_origin(feature):
            feature_counts["Origem de Replicação"] += 1
        elif _is_control_region(feature):
            feature_counts["D-loop"] += 1

    summary = {
        "ID": record.id,
        "Filo": taxonomy_data.get("Filo", "N/A"),
        "Classe": taxonomy_data.get("Classe", "N/A"),
        "Ordem": taxonomy_data.get("Ordem", "N/A"),
        "Família": taxonomy_data.get("Família", "N/A"),
        "Gênero": taxonomy_data.get("Gênero", "N/A"),
        "Espécie": record.annotations.get("organism", "N/A"),
        "Tamanho": len(record.seq),
        "Total Feat.": sum(1 for f in record.features if str(getattr(f, "type", "")).lower() != "source"),
        "references": record.annotations.get("references", []),
    }
    summary.update(feature_counts)
    summary["D-loop e Origem de Replicação"] = (
        summary.get("D-loop", 0) + summary.get("Origem de Replicação", 0)
    )
    return summary

def fetch_and_format_references(results, email):
    """
    Coleta todos os PubMed IDs únicos, busca os detalhes e format os dados.
    Esta função agora espera que 'results' contenha 'references' como uma lista de PMIDs (strings).
    """
    Entrez.email = email
    pubmed_to_source = {}
    for result in results:
        # result['references'] agora é uma lista de PMIDs (strings)
        for pmid_str in result['references']: # Itera sobre PMIDs (strings), não objetos Reference
            if pmid_str: # Garante que não é uma string vazia
                if pmid_str not in pubmed_to_source:
                    pubmed_to_source[pmid_str] = []
                pubmed_to_source[pmid_str].append({
                    "species_name": result['Espécie'],
                    "record_id": result['ID']
                })

    unique_pubmed_ids = list(pubmed_to_source.keys())
    if not unique_pubmed_ids: return []

    print(f"Encontrados {len(unique_pubmed_ids)} artigos únicos para buscar no PubMed...")
    all_refs_data = []
    # Busca em lotes para PubMed também para ser mais eficiente
    pubmed_batch_size = 100 # Tamanho do lote para PubMed
    for i in range(0, len(unique_pubmed_ids), pubmed_batch_size):
        batch_pmids = unique_pubmed_ids[i:i + pubmed_batch_size]
        try:
            handle = Entrez.efetch(db="pubmed", id=batch_pmids, rettype="xml", retmode="xml")
            articles = Entrez.read(handle)['PubmedArticle']
            handle.close()
            for article in articles:
                medline_citation = article['MedlineCitation']
                article_info = medline_citation['Article']
                pmid = str(medline_citation['PMID'])
                title = article_info.get('ArticleTitle', 'N/A')
                abstract_list = article_info.get('Abstract', {}).get('AbstractText', [])
                abstract = ' '.join(abstract_list) if abstract_list else 'N/A'
                authors_list = article_info.get('AuthorList', [])
                # Reformatar autores para evitar NoneType se um campo não existir
                authors = ', '.join([f"{auth.get('LastName', '') or ''}, {auth.get('ForeName', '')[0] if auth.get('ForeName') else ''}." for auth in authors_list])
                journal_info = article_info['Journal']
                journal_name = journal_info.get('ISOAbbreviation', 'N/A')
                journal_issue = journal_info['JournalIssue']
                pub_date = journal_issue['PubDate']
                year = pub_date.get('Year', pub_date.get('MedlineDate', 'N/A').split(' ')[0])
                volume = journal_issue.get('Volume', '')
                issue = journal_issue.get('Issue', '')
                pages = article_info.get('Pagination', {}).get('MedlinePgn', '')
                ref_abnt = f"{authors}. {title}. <strong>{journal_name}</strong>, v. {volume}"
                if issue: ref_abnt += f", n. {issue}"
                if pages: ref_abnt += f", p. {pages}"
                ref_abnt += f", {year}."
                for source_info in pubmed_to_source[pmid]:
                    all_refs_data.append({
                        "nome da especie": source_info['species_name'], "registro do ncbi": source_info['record_id'],
                        "numero pubmed": pmid, "ano do trabalho": year, "titulo do trabalho": title,
                        "abstract": abstract, "autores": authors,
                        "revista e demais informações": f"{journal_name}, {volume}({issue}):{pages}",
                        "referencia completa no formato abnt": ref_abnt
                    })
        except Exception as e:
            print(f"Erro ao buscar detalhes no PubMed para o lote {batch_pmids}: {e}")
            continue # Continua para o próximo lote mesmo que um falhe
    return all_refs_data

def write_formatted_excel(df, excel_path, sheet_name='General_Info'):
    with pd.ExcelWriter(excel_path, engine='xlsxwriter', engine_kwargs={'options': {'strings_to_formulas': False, 'strings_to_urls': False}}) as writer:
        df.to_excel(writer, sheet_name=sheet_name, index=False, startrow=1, header=False)
        workbook = writer.book; worksheet = writer.sheets[sheet_name]
        header_format = workbook.add_format({'bold': True, 'text_wrap': True, 'valign': 'top', 'fg_color': '#D7E4BC', 'border': 1, 'align': 'center'})
        center_format = workbook.add_format({'align': 'center', 'valign': 'vcenter'})
        left_format = workbook.add_format({'align': 'left', 'valign': 'vcenter'})
        for col_num, value in enumerate(df.columns.values):
            col_width = max(len(str(value)), df[value].astype(str).str.len().max()) + 2
            cell_format = left_format if value in [
                'ID', 'Espécie', 'Filo', 'Classe', 'Ordem', 'Família', 'Gênero',
                'nome da especie', 'titulo do trabalho', 'abstract', 'autores',
                'referencia completa no formato abnt'
            ] else center_format
            worksheet.set_column(col_num, col_num, min(col_width, 60), cell_format)
            worksheet.write(0, col_num, value, header_format)
        worksheet.autofilter(0, 0, len(df), len(df.columns) - 1)

class Query:
    def _build_search_term(self, taxon_name, min_size, search_type):
        components = re.findall(r'[^"\s]\S*|"[^"]*"', taxon_name)
        operators = {'AND', 'OR', 'NOT'}
        organism_query_parts = []

        if len(components) == 1:
            term = components[0]
            if ' ' in term and not (term.startswith('"') and term.endswith('"')):
                term = f'"{term}"'
            organism_query = f'{term}[Organism]'
        else:
            for comp in components:
                if comp.upper() in operators:
                    organism_query_parts.append(comp.upper())
                else:
                    organism_query_parts.append(f'{comp}[Organism]')
            organism_query = ' '.join(organism_query_parts)

        base_term = f'({organism_query}) AND mitochondrion[Filter]'

        # --- LÓGICA DE BUSCA MODIFICADA COM AS 3 OPÇÕES ---
        if search_type == "size":
            search_term = base_term + f' AND {min_size}:9999999[SLEN]'
        elif search_type == "any":
            # NENHUM filtro adicional, busca qualquer registro de mitocôndria para o táxon
            search_term = base_term 
        else: # O padrão é "complete"
            search_term = base_term + ' AND "complete genome"[Title]'
        
        print(f"Termo de busca enviado ao NCBI: {search_term}")
        return search_term


COLUMNS = ('ID', 'Filo', 'Classe', 'Ordem', 'Família', 'Gênero', 'Espécie', 'Tamanho', 'Total Feat.', 'CDS', 'tRNA', 'rRNA', 'atp6', 'atp8', 'cob', 'cox1', 'cox2', 'cox3', 'nad1', 'nad2', 'nad3', 'nad4l', 'nad4', 'nad5', 'nad6', 'D-loop', 'Origem de Replicação', 'D-loop e Origem de Replicação', 'rrnL', 'rrnS', 'trnA', 'trnC', 'trnD', 'trnE', 'trnF', 'trnG', 'trnH', 'trnI', 'trnK', 'trnL', 'trnM', 'trnN', 'trnP', 'trnQ', 'trnR', 'trnS', 'trnT', 'trnV', 'trnW', 'trnY')
