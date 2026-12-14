# 66_RECOVER_MITOG-INFO_NCBI — V18
# Reconhecimento robusto de genes mitocondriais: revisão de dicionário e lógica de matching.

import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from Bio import Entrez, SeqIO
import io
import re
import textwrap
from collections import Counter
import pandas as pd
import threading
import time
import json

# ########################################################################## #
# #                                                                        # #
# #                 DEPENDÊNCIAS NECESSÁRIAS                                # #
# #   (Execute 'pip install pandas openpyxl xlsxwriter' no seu terminal)   # #
# #                                                                        # #
# ########################################################################## #
try:
    import xlsxwriter
except ImportError:
    messagebox.showerror("Dependência Faltando", "A biblioteca 'xlsxwriter' é necessária para a formatação do Excel. Por favor, instale-a com: pip install xlsxwriter")
    exit()

# ########################################################################## #
# #                                                                        # #
# #                 MÓDULO DE BUSCA E EXTRAÇÃO                             # #
# #                                                                        # #
# ########################################################################## #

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

def search_and_download_references(taxon_name, email, app_instance, max_records=20, filter_by_size=False, min_size=15000):
    """
    Busca no NCBI por mitogenomas de um táxon específico e retorna os resultados.
    Esta função foi reescrita para construir a query de forma explícita e robusta.
    """
    Entrez.email = email
    app_instance.update_status_label(f"Executando busca no NCBI para o táxon: '{taxon_name}'...")

    # Divide a string de busca em componentes, mantendo termos entre aspas unidos.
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
    search_term = base_term + (f' AND {min_size}:9999999[SLEN]' if filter_by_size else ' AND "complete genome"[Title]')
    
    print(f"Termo de busca enviado ao NCBI: {search_term}")
    
    handle = Entrez.esearch(db="nucleotide", term=search_term, retmax=max_records)
    record = Entrez.read(handle)
    handle.close()
    
    record_ids = record["IdList"]
    if not record_ids:
        print(f"Nenhum genoma encontrado para o táxon '{taxon_name}' com os filtros atuais.")
        return [], 0
        
    app_instance.update_status_label(f"Encontrados {len(record_ids)} candidatos para '{taxon_name}'. Analisando...")
    processed_results = analyze_candidates(record_ids, app_instance)
    return processed_results, len(record_ids)

def analyze_candidates(record_ids, app_instance):
    """
    Itera sobre uma lista de IDs, baixa, analisa e retorna uma lista de resultados válidos.
    Implementa download em lotes para eficiência e atualiza o progresso da GUI.
    """
    # Se o checkpoint foi carregado, continuamos a partir dos resultados já obtidos.
    # Fazemos uma cópia para evitar modificar a lista original do checkpoint
    valid_results = [res.copy() for res in app_instance.all_processed_results_checkpoint] 
    
    email = app_instance.email_var.get()
    batch_size = int(app_instance.batch_size_var.get()) # Garante que é int

    total_records = len(record_ids)
    processed_count = app_instance.start_index
    start_time = time.time() - app_instance.elapsed_time_on_checkpoint # Ajusta o start_time se houver checkpoint

    # Itera sobre os IDs em lotes, começando do start_index
    for i in range(app_instance.start_index, total_records, batch_size):
        if app_instance.stop_event.is_set(): # Verifica se o processo foi parado
            app_instance.update_status_label("Processo interrompido pelo usuário.")
            app_instance.analysis_status_label.config(text="Análise Parcialmente Concluída.")
            break # Sai do loop se for cancelado

        # Garante que os IDs no lote sejam strings, como Entrez espera para listas
        batch_ids = [str(id_val) for id_val in record_ids[i : i + batch_size]]
        
        try:
            Entrez.email = email
            # Usa Entrez.efetch para baixar múltiplos GenBanks em uma única requisição
            handle = Entrez.efetch(db="nucleotide", id=batch_ids, rettype="gb", retmode="text")
            # SeqIO.parse é usado para iterar sobre múltiplos records em um único arquivo GenBank
            parsed_records = list(SeqIO.parse(handle, "genbank")) # Converte para lista para poder fechar o handle
            handle.close() # Fechar o handle após a leitura de todos os records do lote

            for current_record in parsed_records:
                if app_instance.stop_event.is_set(): # Verifica novamente dentro do loop de parsing
                    break
                    
                accession_id = current_record.id
                
                # Obtém o string GBK completo para salvar (se a opção estiver marcada)
                gbk_string_io = io.StringIO()
                SeqIO.write(current_record, gbk_string_io, "genbank")
                gbk_string = gbk_string_io.getvalue()
                gbk_string_io.close()

                taxid = None
                for feature in current_record.features:
                    if feature.type == 'source':
                        for xref in feature.qualifiers.get('db_xref', []):
                            if xref.startswith('taxon:'):
                                taxid = xref.split(':')[1]
                                break
                        if taxid: break
                        
                taxonomy_data = get_taxonomy_details(taxid, email)
                
                # --- NOVO TRATAMENTO PARA REFERÊNCIAS: CONVERTE OBJETOS Reference PARA PMIDs (STRINGS) ---
                serializable_references = []
                for ref_obj in current_record.annotations.get('references', []):
                    if hasattr(ref_obj, 'pubmed_id') and ref_obj.pubmed_id:
                        serializable_references.append(str(ref_obj.pubmed_id)) # Salva apenas o PMID como string
                    # Se precisar de outros campos da referência para o checkpoint, serialize-os aqui.
                    # Ex: serializable_references.append({"pubmed_id": str(ref_obj.pubmed_id), "title": ref_obj.title})
                # --- FIM DO TRATAMENTO ---

                record_summary = extract_record_summary(current_record, taxonomy_data)
                record_summary["gbk_string"] = gbk_string # Armazena para salvamento posterior
                record_summary["references"] = serializable_references # SOBRESCEVE com a versão serializável

                valid_results.append(record_summary)
                
                processed_count += 1
                
                # Atualiza o progresso na GUI
                elapsed_time = time.time() - start_time
                app_instance.elapsed_time_on_checkpoint = elapsed_time # Atualiza tempo para checkpoint
                avg_time_per_record = elapsed_time / processed_count if processed_count > 0 else 0
                remaining_records = total_records - processed_count
                estimated_remaining_time = avg_time_per_record * remaining_records
                
                app_instance.update_progress(processed_count, total_records, estimated_remaining_time, accession_id)
                print(f"  > Registro {accession_id} processado com sucesso. ({processed_count}/{total_records})")
                
                # Salva o arquivo GBK individualmente, se a opção estiver ativada
                if app_instance.download_var.get():
                    # Passa o 'record_summary' que contém a 'gbk_string' e o 'ID'
                    app_instance.save_gbk_file(record_summary, app_instance.download_dir_var.get())


            # Salva checkpoint após cada lote para garantir persistência frequente
            # O start_index para o próximo checkpoint será o processed_count atual
            app_instance.save_checkpoint(record_ids, processed_count, valid_results) 

        except Exception as e:
            print(f"  > Erro ao processar o lote de IDs {batch_ids}: {e}. Ignorando.")
            # Se um lote falhar, ainda assim tentamos avançar o processed_count para não travar
            processed_count_after_error = i + len(batch_ids) # Avança o contador para o fim do lote atual
            # Verifica se o processed_count não excede o total_records
            processed_count = min(processed_count_after_error, total_records)

            # Ainda salva o checkpoint para não perder o progresso antes do erro
            app_instance.save_checkpoint(record_ids, processed_count, valid_results)
            continue
    
    return valid_results

# ============================================================================ #
# FUNÇÃO PRINCIPAL CORRIGIDA: Extração de Features com Lógica Robusta
# ============================================================================ #
# ============================================================================ #
# V18 — CANONICALIZAÇÃO ROBUSTA DE GENES MITOCONDRIAIS
# ============================================================================ #
# Estratégia:
# 1) restringe candidatos pelo tipo da feature (CDS / tRNA / rRNA),
# 2) usa primeiro qualificadores estruturados (/gene, /product etc.),
# 3) normaliza grafias, hífens, espaços, numerais romanos e prefixo MT-,
# 4) usa aliases curtos apenas por igualdade exata (nunca substring livre),
# 5) usa regex com fronteiras para nomes de produto,
# 6) resolve famílias ambíguas explicitamente (ND4L antes de ND4;
#    COX3/COX2 antes de COX1),
# 7) tRNAs são inferidos pelo nome/aminoácido, nunca apenas pelo anticódon.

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
    with pd.ExcelWriter(excel_path, engine='xlsxwriter') as writer:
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


# ########################################################################## #
# #                                                                        # #
# #                 INTERFACE GRÁFICA                                      # #
# #                                                                        # #
# ########################################################################## #

class DLoopAnnotatorApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Módulo de Anotação e Análise de Referências — V18")
        self.root.geometry("1150x800")
        
        # Garante que a aplicação chame on_closing ao fechar a janela
        self.root.protocol("WM_DELETE_WINDOW", self.on_closing)

        # Variáveis de controle
        self.taxon_name_var = tk.StringVar(value="Procellariiformes")
        self.email_var = tk.StringVar(value="seu.email@exemplo.com") # Lembre-se de preencher com um e-mail válido!
        self.max_records_var = tk.StringVar(value="500")
        self.search_type_var = tk.StringVar(value="complete") # Opções: "complete", "size", "any"
        self.min_size_var = tk.StringVar(value="15000")
        self.batch_size_var = tk.StringVar(value="50") # Nova variável para tamanho do lote
        self.download_var = tk.BooleanVar(value=False)
        self.download_all_in_one_var = tk.BooleanVar(value=False)
        self.download_dir_var = tk.StringVar(value="")
        self.export_excel_var = tk.BooleanVar(value=True)
        self.export_refs_var = tk.BooleanVar(value=False)

        # Variáveis de controle para o processo em background
        self.current_process_thread = None
        self.stop_event = threading.Event() # Evento para sinalizar parada
        self.checkpoint_file = "dloop_checkpoint.json"
        self.start_index = 0 # Para controle do ponto de reinício
        self.all_initial_record_ids = [] # Para salvar os IDs totais na busca inicial
        self.all_processed_results_checkpoint = [] # Para salvar resultados parciais
        self.elapsed_time_on_checkpoint = 0 # Tempo decorrido até o checkpoint

        # Frame Principal
        main_frame = tk.Frame(root, padx=15, pady=15)
        main_frame.pack(fill=tk.BOTH, expand=True)
        
        # 1. Informações de Entrada e Busca
        input_frame = tk.LabelFrame(main_frame, text="1. Informações de Entrada e Busca", padx=10, pady=10)
        input_frame.pack(fill=tk.X, pady=5)
        
        tk.Label(input_frame, text="Nome do Táxon (use AND/NOT para filtros):").grid(row=0, column=0, sticky="w", pady=2)
        tk.Entry(input_frame, textvariable=self.taxon_name_var, width=40).grid(row=0, column=1, sticky="ew", padx=5)
        
        tk.Label(input_frame, text="Seu E-mail (para NCBI):").grid(row=1, column=0, sticky="w", pady=2)
        tk.Entry(input_frame, textvariable=self.email_var, width=40).grid(row=1, column=1, sticky="ew", padx=5)
        
        # Frame para Max Records e Batch Size
        search_options_frame_outer = tk.Frame(input_frame)
        search_options_frame_outer.grid(row=2, column=0, columnspan=2, sticky="w", pady=(5,0))

        tk.Label(search_options_frame_outer, text="Nº máximo de registros:").pack(side=tk.LEFT)
        tk.Entry(search_options_frame_outer, textvariable=self.max_records_var, width=5).pack(side=tk.LEFT, padx=(2,15))
        
        tk.Label(search_options_frame_outer, text="Tamanho do lote (download):").pack(side=tk.LEFT, padx=(15,2))
        tk.Entry(search_options_frame_outer, textvariable=self.batch_size_var, width=5).pack(side=tk.LEFT)

        # Novo Frame para os Tipos de Busca com Radiobuttons
        search_type_frame = tk.LabelFrame(input_frame, text="Tipo de Busca", padx=10, pady=5)
        search_type_frame.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(10,0))
        
        tk.Radiobutton(search_type_frame, text="Apenas mitogenomas completos", variable=self.search_type_var, value="complete", command=self.toggle_search_options).pack(side=tk.LEFT, anchor="w")
        tk.Radiobutton(search_type_frame, text="Qualquer registro mitocondrial", variable=self.search_type_var, value="any", command=self.toggle_search_options).pack(side=tk.LEFT, anchor="w", padx=(20,0))
        tk.Radiobutton(search_type_frame, text="Filtrar por tamanho mínimo (pb):", variable=self.search_type_var, value="size", command=self.toggle_search_options).pack(side=tk.LEFT, anchor="w", padx=(20,0))
        
        self.size_entry = tk.Entry(search_type_frame, textvariable=self.min_size_var, width=8, state=tk.DISABLED)
        self.size_entry.pack(side=tk.LEFT, padx=2)
        
        input_frame.grid_columnconfigure(1, weight=1)
        
        # 2. Opções de Saída Adicionais
        output_options_frame = tk.LabelFrame(main_frame, text="2. Opções de Saída Adicionais", padx=10, pady=10)
        output_options_frame.pack(fill=tk.X, pady=(10,5))
        
        self.download_check = tk.Checkbutton(output_options_frame, text="Baixar arquivos GenBank (.gbk) das referências encontradas", variable=self.download_var, command=self.toggle_download_dir)
        self.download_check.grid(row=0, column=0, columnspan=3, sticky="w")
        
        self.download_all_in_one_check = tk.Checkbutton(output_options_frame, text="Salvar uma cópia de todos os arquivos GBK em uma única pasta ('All_DATA_downloaded/All_GBK_downloaded')", variable=self.download_all_in_one_var, state=tk.DISABLED)
        self.download_all_in_one_check.grid(row=1, column=0, columnspan=3, sticky="w", padx=20)
        
        self.download_dir_label = tk.Label(output_options_frame, text="Salvar em:", state=tk.DISABLED)
        self.download_dir_label.grid(row=2, column=0, sticky="w", padx=20, pady=2)
        
        self.download_dir_display = tk.Label(output_options_frame, text="Nenhuma pasta selecionada.", anchor="w", fg="gray", state=tk.DISABLED)
        self.download_dir_display.grid(row=2, column=1, sticky="ew", padx=5)
        
        self.download_dir_button = tk.Button(output_options_frame, text="Selecionar Pasta...", state=tk.DISABLED, command=self.select_download_dir)
        self.download_dir_button.grid(row=2, column=2, padx=5)
        
        self.export_excel_check = tk.Checkbutton(output_options_frame, text="Salvar resultados da tabela em um arquivo Excel (.xlsx)", variable=self.export_excel_var)
        self.export_excel_check.grid(row=3, column=0, columnspan=3, sticky="w", pady=(5,0))
        
        self.export_refs_check = tk.Checkbutton(output_options_frame, text="Baixar referências (PubMed) e gerar relatórios", variable=self.export_refs_var)
        self.export_refs_check.grid(row=4, column=0, columnspan=3, sticky="w")
        output_options_frame.grid_columnconfigure(1, weight=1)

        # Botões de Ação
        button_frame = tk.Frame(main_frame)
        button_frame.pack(pady=15, fill=tk.X)
        
        self.start_button = tk.Button(button_frame, text="INICIAR", command=self.start_new_process, font=("Arial", 12, "bold"), bg="#007ACC", fg="white")
        self.start_button.pack(side=tk.LEFT, expand=True, fill=tk.X, ipady=5, padx=(0, 5))

        self.stop_button = tk.Button(button_frame, text="STOP", command=self.stop_process, font=("Arial", 12, "bold"), bg="#FFC107", fg="black", state=tk.DISABLED)
        self.stop_button.pack(side=tk.LEFT, expand=True, fill=tk.X, ipady=5, padx=5)
        
        self.restart_button = tk.Button(button_frame, text="REINICIAR", command=self.start_or_restart_process, font=("Arial", 12, "bold"), bg="#28A745", fg="white", state=tk.DISABLED)
        self.restart_button.pack(side=tk.LEFT, expand=True, fill=tk.X, ipady=5, padx=5)

        self.cancel_full_button = tk.Button(button_frame, text="CANCELAR", command=self.cancel_full_process, font=("Arial", 12, "bold"), bg="#DC3545", fg="white", state=tk.DISABLED)
        self.cancel_full_button.pack(side=tk.RIGHT, expand=True, fill=tk.X, ipady=5, padx=(5, 0))
        
        # 3. Resultados da Busca
        result_frame = tk.LabelFrame(main_frame, text="3. Resultados da Busca", padx=10, pady=10)
        result_frame.pack(fill=tk.BOTH, expand=True, pady=5)
        
        status_container = tk.Frame(result_frame)
        status_container.pack(fill=tk.X, pady=(0,5))
        
        self.status_label = tk.Label(status_container, text="Aguardando execução...", justify=tk.LEFT, anchor="w")
        self.status_label.pack(fill=tk.X)
        
        self.analysis_status_label = tk.Label(status_container, text="Analisando Atualmente: --", justify=tk.LEFT, anchor="w", fg="blue")
        self.analysis_status_label.pack(fill=tk.X)
        
        self.progress_bar = ttk.Progressbar(status_container, orient="horizontal", length=500, mode="determinate")
        self.progress_bar.pack(fill=tk.X, pady=5)
        
        self.time_info_label = tk.Label(status_container, text="Tempo Decorrido: 00:00:00 | Tempo Estimado Restante: --", justify=tk.LEFT, anchor="w", fg="green")
        self.time_info_label.pack(fill=tk.X)

        self.search_summary_label = tk.Label(status_container, text="Sumário da Busca: --", justify=tk.LEFT, anchor="w", font=("Segoe UI", 9, "italic"))
        self.search_summary_label.pack(fill=tk.X, pady=(5,0))

        tree_frame = tk.Frame(result_frame)
        tree_frame.pack(fill=tk.BOTH, expand=True, pady=5)

        self.cols = (
            'ID', 'Filo', 'Classe', 'Ordem', 'Família', 'Gênero', 'Espécie', 'Tamanho', 'Total Feat.',
            'CDS', 'tRNA', 'rRNA', 'atp6', 'atp8', 'cob', 'cox1', 'cox2', 'cox3', 'nad1',
            'nad2', 'nad3', 'nad4l', 'nad4', 'nad5', 'nad6', 'D-loop', 'Origem de Replicação', 
            'D-loop e Origem de Replicação', 'rrnL', 'rrnS', 'trnA', 'trnC', 'trnD', 'trnE', 'trnF', 'trnG',
            'trnH', 'trnI', 'trnK', 'trnL', 'trnM', 'trnN', 'trnP', 'trnQ', 'trnR', 
            'trnS', 'trnT', 'trnV', 'trnW', 'trnY'
        )
        self.tree = ttk.Treeview(tree_frame, columns=self.cols, show="headings")
        
        for col in self.cols:
            self.tree.heading(col, text=col, command=lambda _col=col: self.treeview_sort_column(_col, False))
            width = 120 if col in ['ID', 'Espécie', 'Filo', 'Classe', 'Ordem', 'Família', 'Gênero'] else 55
            anchor = 'w' if col in ['ID', 'Espécie', 'Filo', 'Classe', 'Ordem', 'Família', 'Gênero'] else 'center'
            if col == 'D-loop e Origem de Replicação': width = 180
            self.tree.column(col, width=width, anchor=anchor)

        vsb = ttk.Scrollbar(tree_frame, orient="vertical", command=self.tree.yview)
        hsb = ttk.Scrollbar(tree_frame, orient="horizontal", command=self.tree.xview)
        self.tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)
        vsb.pack(side='right', fill='y')
        hsb.pack(side='bottom', fill='x')
        self.tree.pack(fill=tk.BOTH, expand=True)

        self.load_checkpoint() # Tenta carregar um checkpoint ao iniciar

    def treeview_sort_column(self, col, reverse):
        try:
            # Tenta converter para int para ordenação numérica
            l = [(int(self.tree.set(k, col)), k) for k in self.tree.get_children('')]
        except (ValueError, TypeError):
            # Se falhar, ordena como string
            l = [(self.tree.set(k, col), k) for k in self.tree.get_children('')]
        l.sort(key=lambda t: t[0], reverse=reverse)
        for index, (val, k) in enumerate(l):
            self.tree.move(k, '', index)
        self.tree.heading(col, command=lambda _col=col: self.treeview_sort_column(_col, not reverse))

    def update_status_label(self, message):
        """Atualiza o label de status principal na thread principal da GUI."""
        self.root.after(0, lambda: self.status_label.config(text=message))

    def update_progress(self, current, total, estimated_remaining_time, current_id=""):
        """Atualiza a barra de progresso e o status de análise na thread principal da GUI."""
        self.root.after(0, lambda: self.progress_bar.config(value=(current / total) * 100))
        
        # Formata o tempo decorrido e estimado
        elapsed_h, elapsed_m, elapsed_s = int(time.time() - self.start_time) // 3600, (int(time.time() - self.start_time) % 3600) // 60, int(time.time() - self.start_time) % 60
        elapsed_str = f"{elapsed_h:02d}:{elapsed_m:02d}:{elapsed_s:02d}"

        if estimated_remaining_time > 0 and total > current:
            remaining_h, remaining_m, remaining_s = int(estimated_remaining_time) // 3600, (int(estimated_remaining_time) % 3600) // 60, int(estimated_remaining_time) % 60
            remaining_str = f"{remaining_h:02d}:{remaining_m:02d}:{remaining_s:02d}"
            time_info = f"Tempo Decorrido: {elapsed_str} | Tempo Estimado Restante: {remaining_str}"
        else:
            time_info = f"Tempo Decorrido: {elapsed_str} | Tempo Estimado Restante: --"

        self.root.after(0, lambda: self.time_info_label.config(text=time_info))
        self.root.after(0, lambda: self.analysis_status_label.config(text=f"Analisando: {current_id} ({current}/{total} sequências processadas)"))

    def start_new_process(self):
        """Inicia um novo processo, limpando qualquer checkpoint existente."""
        if self.current_process_thread and self.current_process_thread.is_alive():
            messagebox.showwarning("Processo em Andamento", "Um processo já está em andamento. Use 'STOP' ou 'CANCELAR' primeiro.")
            return

        self.delete_checkpoint() # Limpa o checkpoint para um novo início
        self.start_index = 0
        self.all_initial_record_ids = []
        self.all_processed_results_checkpoint = []
        self.elapsed_time_on_checkpoint = 0
        self.root.after(0, lambda: self.clear_and_populate_tree([])) # Limpa a treeview
        self.root.after(0, lambda: self.search_summary_label.config(text="Sumário da Busca: --"))
        self.start_or_restart_process()

    def start_or_restart_process(self):
        """Inicia ou retoma o processo de busca e análise em uma nova thread."""
        if self.current_process_thread and self.current_process_thread.is_alive():
            messagebox.showwarning("Processo em Andamento", "Um processo já está em andamento. Use 'STOP' ou 'CANCELAR' primeiro.")
            return

        # Validar email antes de iniciar o processo
        if self.email_var.get().strip() == "" or self.email_var.get().strip() == "seu.email@exemplo.com":
            messagebox.showerror("E-mail Inválido", "Por favor, insira um endereço de e-mail válido para o NCBI (campo 'Seu E-mail').")
            return
        
        self.set_ui_running_state() # Define o estado da UI para 'executando'
        
        self.stop_event.clear() # Garante que o evento de parada está limpo
        self.start_time = time.time() - self.elapsed_time_on_checkpoint # Ajusta o start_time para o tempo decorrido do checkpoint

        self.current_process_thread = threading.Thread(target=self._run_process_task)
        self.current_process_thread.start()

    def _run_process_task(self):
        """Tarefa a ser executada na thread separada."""
        taxon_name = self.taxon_name_var.get().strip()
        email = self.email_var.get().strip()
        download_dir = self.download_dir_var.get()

        try:
            max_r = int(self.max_records_var.get())
            min_s = int(self.min_size_var.get()) if self.search_type_var.get() == "size" else 0
            batch_s = int(self.batch_size_var.get())
            if batch_s <= 0:
                self.root.after(0, lambda: messagebox.showerror("Entrada Inválida", "O tamanho do lote deve ser um número positivo."))
                self.root.after(0, self.reset_ui_after_process) 
                return

        except ValueError:
            self.root.after(0, lambda: messagebox.showerror("Entrada Inválida", "Os valores de busca (max. registros, tamanho mín., lote) devem ser numéricos."))
            self.root.after(0, self.reset_ui_after_process) 
            return
        
        try:
            # Se não há IDs do checkpoint, faz a busca inicial no NCBI
            if not self.all_initial_record_ids:
                self.update_status_label(f"Realizando busca inicial por IDs para '{taxon_name}'...")
                
                handle = Entrez.esearch(db="nucleotide", term=self._build_search_term(taxon_name, min_s, self.search_type_var.get()), retmax=max_r)
                record = Entrez.read(handle)
                handle.close()
                self.all_initial_record_ids = record["IdList"] # Armazena a lista completa de IDs
                
                if not self.all_initial_record_ids:
                    self.root.after(0, lambda: messagebox.showwarning("Nenhum Resultado", f"Não foi possível encontrar referências para '{taxon_name}' com os filtros atuais."))
                    self.root.after(0, self.reset_ui_after_process)
                    return
                self.update_status_label(f"Encontrados {len(self.all_initial_record_ids)} IDs. Iniciando análise...")
                self.root.after(0, lambda: self.search_summary_label.config(text=f"Total de registros a analisar: {len(self.all_initial_record_ids)}"))

            # Agora, a análise dos candidatos processará os IDs, potencialmente a partir do checkpoint
            all_results = analyze_candidates(self.all_initial_record_ids, self)

            if self.stop_event.is_set():
                self.root.after(0, lambda: messagebox.showinfo("Processo Parcial", "Processo de análise foi interrompido. Resultados parciais salvos e exibidos."))
                # Não remove o checkpoint aqui, para permitir a retomada
            elif all_results:
                self.update_status_label(f"Exibindo dados de {len(all_results)} genomas encontrados:")
                self.root.after(0, lambda: self.analysis_status_label.config(text="Análise Concluída."))
                self.root.after(0, lambda: self.search_summary_label.config(text=f"Sumário da Busca: {len(self.all_initial_record_ids)} registro(s) analisado(s). {len(all_results)} com dados exibidos."))

                # Atualiza a Treeview com todos os resultados (seja inicial ou após checkpoint)
                self.root.after(0, lambda: self.clear_and_populate_tree(all_results))

                # Salvar arquivos GBK - já é feito dentro de analyze_candidates para cada record processado
                if self.download_var.get():
                    self.root.after(0, lambda: self.update_status_label("Arquivos GenBank salvos (ou já existentes de um checkpoint)."))

                # Exportar para Excel (tabela principal)
                if self.export_excel_var.get() and all_results:
                    self.root.after(0, lambda: self.update_status_label("Exportando resultados para Excel..."))
                    df = pd.DataFrame(all_results, columns=self.cols) 
                    excel_path = os.path.join(download_dir, 'Reference_Analysis_Summary.xlsx')
                    self.root.after(0, lambda df_to_write=df, path=excel_path: write_formatted_excel(df_to_write, path, 'General_Info'))
                    self.root.after(0, lambda: self.update_status_label("Resultados exportados para Excel."))
                    
                # Processar e exportar referências
                # Passa a lista all_results que já tem as 'references' como PMIDs (strings)
                if self.export_refs_var.get() and all_results:
                    self.root.after(0, lambda: self.process_references_in_thread(all_results, email, download_dir))

                if not self.stop_event.is_set(): 
                    self.root.after(0, lambda: messagebox.showinfo("Sucesso", "Processo concluído com sucesso!"))
                    self.delete_checkpoint() # Limpa o checkpoint após conclusão bem-sucedida

            else:
                self.root.after(0, lambda: messagebox.showwarning("Nenhum Resultado", f"Não foi possível encontrar referências para '{taxon_name}' com os filtros atuais."))
            
        except Exception as e:
            self.root.after(0, lambda: messagebox.showerror("Erro", f"Ocorreu um erro inesperado durante o processo:\n{e}"))
        finally:
            self.root.after(0, self.reset_ui_after_process) # Garante que a UI resete mesmo em caso de erro

    def process_references_in_thread(self, all_results, email, base_dir):
        """Processa referências em uma nova thread para não travar a GUI."""
        self.update_status_label("Buscando referências no PubMed...")
        try:
            # fetch_and_format_references espera 'references' como lista de PMIDs (strings)
            refs_data = fetch_and_format_references(all_results, email) 
            if refs_data:
                all_data_folder = os.path.join(base_dir, "All_DATA_downloaded")
                refs_df = pd.DataFrame(refs_data)
                all_refs_folder = os.path.join(all_data_folder, "All_Refs_downloaded")
                os.makedirs(all_refs_folder, exist_ok=True)
                refs_path = os.path.join(all_refs_folder, 'All_References.xlsx')
                self.root.after(0, lambda df_to_write=refs_df, path=refs_path: write_formatted_excel(df_to_write, path, 'Referências'))
                
                # Salva referências por espécie em subpastas
                for species, group in refs_df.groupby('nome da especie'):
                    species_folder_name = species.replace(" ", "_").replace("/", "_").replace("\\", "_").replace(":", "_").replace("*", "_").replace("?", "_").replace('"', "_").replace("<", "_").replace(">", "_").replace("|", "_")
                    refs_save_folder = os.path.join(base_dir, species_folder_name, "Refs")
                    os.makedirs(refs_save_folder, exist_ok=True)
                    species_excel_path = os.path.join(refs_save_folder, f"{species_folder_name}_references.xlsx")
                    self.root.after(0, lambda g=group, p=species_excel_path: write_formatted_excel(g, p, 'Referências'))
                self.root.after(0, lambda: self.update_status_label("Referências PubMed processadas e salvas."))
            else:
                self.root.after(0, lambda: self.update_status_label("Nenhuma referência PubMed encontrada para exportar."))
        except Exception as e:
            self.root.after(0, lambda: messagebox.showerror("Erro nas Referências", f"Ocorreu um erro ao processar as referências:\n{e}"))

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
    

    def save_gbk_file(self, result, base_dir):
        try:
            # Substitui caracteres inválidos para nomes de arquivos/pastas
            species_folder_name = result['Espécie'].replace(" ", "_").replace("/", "_").replace("\\", "_").replace(":", "_").replace("*", "_").replace("?", "_").replace('"', "_").replace("<", "_").replace(">", "_").replace("|", "_")
            file_name = f"{species_folder_name}_{result['ID']}.gbk"
            
            species_save_folder = os.path.join(base_dir, species_folder_name)
            os.makedirs(species_save_folder, exist_ok=True)
            with open(os.path.join(species_save_folder, file_name), "w") as f_out: f_out.write(result['gbk_string'])
            
            if self.download_all_in_one_var.get():
                all_data_folder = os.path.join(base_dir, "All_DATA_downloaded")
                all_gbk_folder = os.path.join(all_data_folder, "All_GBK_downloaded")
                os.makedirs(all_gbk_folder, exist_ok=True)
                with open(os.path.join(all_gbk_folder, file_name), "w") as f_out: f_out.write(result['gbk_string'])
        except Exception as e: print(f"Erro ao salvar o arquivo {result['ID']}: {e}")
        
    def toggle_download_dir(self):
        state = tk.NORMAL if self.download_var.get() else tk.DISABLED
        self.download_dir_label.config(state=state)
        self.download_dir_display.config(state=state)
        self.download_dir_button.config(state=state)
        self.download_all_in_one_check.config(state=state)
        if not self.download_var.get():
            self.download_dir_var.set("")
            self.download_dir_display.config(text="Nenhuma pasta selecionada.", fg="gray")
            self.download_all_in_one_var.set(False)

    def select_download_dir(self):
        directory = filedialog.askdirectory(title="Selecione a Pasta para Salvar os Arquivos")
        if directory:
            self.download_dir_var.set(directory)
            self.download_dir_display.config(text=directory, fg="black")

    def toggle_search_options(self):
        """ Habilita ou desabilita o campo de tamanho mínimo com base na seleção do Radiobutton. """
        if self.search_type_var.get() == "size":
            self.size_entry.config(state=tk.NORMAL)
        else:
            self.size_entry.config(state=tk.DISABLED)

    def stop_process(self):
        """Define o evento de parada para interromper o processamento."""
        if self.current_process_thread and self.current_process_thread.is_alive():
            self.stop_event.set()
            self.update_status_label("Sinal de parada enviado. Aguardando a conclusão da tarefa atual...")
            self.root.after(0, self.set_ui_stopped_state) # Atualiza o estado dos botões

    def cancel_full_process(self):
        """Cancela totalmente o processo e apaga o log/checkpoint."""
        if self.current_process_thread and self.current_process_thread.is_alive():
            # Sinaliza para parar a thread e aguarda ela terminar para garantir a limpeza
            self.stop_event.set() 
            # `self.current_process_thread.join()` aqui bloquearia a UI.
            # É melhor permitir que a thread termine por conta própria e a UI lide com isso assincronamente.
            # O `reset_ui_after_process` no `finally` do `_run_process_task` cuidará do estado.
            self.update_status_label("Sinal de cancelamento total enviado. Aguardando a conclusão da tarefa atual e limpeza...")
        
        # Deleta o checkpoint imediatamente, mesmo se a thread ainda estiver rodando.
        # Isso garante que um "cancelar" apague o progresso, mesmo que o script seja fechado abruptamente.
        self.delete_checkpoint() 
        self.root.after(0, lambda: self.clear_and_populate_tree([])) # Limpa a Treeview
        self.root.after(0, lambda: self.search_summary_label.config(text="Sumário da Busca: --"))
        self.root.after(0, lambda: self.analysis_status_label.config(text="Análise cancelada."))
        self.root.after(0, lambda: self.status_label.config(text="Processo cancelado. Pronto para um novo início."))
        self.root.after(0, self.set_ui_initial_state) # Reseta a UI para o estado inicial
        messagebox.showinfo("Processo Cancelado", "O processo foi completamente cancelado e o progresso excluído.")

    def reset_ui_after_process(self):
        """Reseta a interface do usuário após a conclusão ou interrupção (não cancelamento total)."""
        if self.stop_event.is_set(): # Se o processo foi parado (STOP)
            self.set_ui_stopped_state()
        else: # Se o processo concluiu com sucesso
            self.set_ui_initial_state()
        self.progress_bar['value'] = 0
        self.stop_event.clear() # Limpa o evento para a próxima execução
        self.current_process_thread = None # Libera a referência à thread para que ela possa ser coletada

    def set_ui_initial_state(self):
        """Define o estado inicial dos botões (pronto para INICIAR)."""
        self.start_button.config(state="normal", text="INICIAR")
        self.stop_button.config(state="disabled")
        self.restart_button.config(state="disabled")
        self.cancel_full_button.config(state="disabled")
        self.progress_bar['value'] = 0
        self.time_info_label.config(text="Tempo Decorrido: 00:00:00 | Tempo Estimado Restante: --")


    def set_ui_running_state(self):
        """Define o estado dos botões quando um processo está em andamento."""
        self.start_button.config(state="disabled")
        self.stop_button.config(state="normal")
        self.restart_button.config(state="disabled")
        self.cancel_full_button.config(state="disabled")

    def set_ui_stopped_state(self):
        """Define o estado dos botões quando um processo foi interrompido (pode ser REINICIADO ou CANCELADO)."""
        self.start_button.config(state="disabled")
        self.stop_button.config(state="disabled")
        self.restart_button.config(state="normal", text="REINICIAR") # Garante que o texto seja "REINICIAR"
        self.cancel_full_button.config(state="normal")
        self.update_status_label("Processo interrompido. Clique em REINICIAR para continuar ou CANCELAR para apagar o progresso.")


    def clear_and_populate_tree(self, data):
        """Limpa a treeview e popula com os novos dados."""
        for item in self.tree.get_children():
            self.tree.delete(item)
        for result in data:
            # Garante que 'gbk_string' e 'references' (objetos Reference) não sejam inseridas diretamente na Treeview
            display_values = {k: v for k, v in result.items() if k not in ['gbk_string', 'references']}
            row_values = [display_values.get(col, 0) for col in self.cols]
            self.tree.insert("", "end", values=row_values)

    def save_checkpoint(self, record_ids, processed_count, results_so_far):
        """Salva o estado atual do processamento em um arquivo de checkpoint."""
        # 'results_so_far' já deve conter 'references' como PMIDs (strings) devido ao tratamento em analyze_candidates.
        # Portanto, não é mais necessário iterar e converter aqui novamente.
        savable_results = []
        for res in results_so_far:
            temp_res = res.copy()
            if "gbk_string" in temp_res:
                del temp_res["gbk_string"] # Não salva a string GBK no checkpoint, pois pode ser grande
            # 'references' já foi convertido para lista de PMIDs em analyze_candidates
            savable_results.append(temp_res)

        checkpoint_data = {
            "record_ids": record_ids,
            "processed_count": processed_count,
            "results_so_far": savable_results,
            "download_dir": self.download_dir_var.get(),
            "download_var": self.download_var.get(),
            "download_all_in_one_var": self.download_all_in_one_var.get(),
            "export_excel_var": self.export_excel_var.get(),
            "export_refs_var": self.export_refs_var.get(),
            "taxon_name": self.taxon_name_var.get(),
            "email": self.email_var.get(),
            "max_records": self.max_records_var.get(),
            "search_type": self.search_type_var.get(),
            "min_size": self.min_size_var.get(),
            "batch_size": self.batch_size_var.get(),
            "elapsed_time_on_checkpoint": self.elapsed_time_on_checkpoint # Salva o tempo decorrido
        }
        try:
            with open(self.checkpoint_file, 'w') as f:
                json.dump(checkpoint_data, f, indent=4)
            print(f"Checkpoint salvo em '{self.checkpoint_file}'")
        except Exception as e:
            print(f"Erro ao salvar checkpoint: {e}")

    def load_checkpoint(self):
        """Carrega o estado do processamento de um arquivo de checkpoint."""
        if os.path.exists(self.checkpoint_file):
            try:
                with open(self.checkpoint_file, 'r') as f:
                    checkpoint_data = json.load(f)
                
                self.all_initial_record_ids = checkpoint_data.get("record_ids", [])
                self.start_index = checkpoint_data.get("processed_count", 0)
                self.all_processed_results_checkpoint = checkpoint_data.get("results_so_far", [])
                self.elapsed_time_on_checkpoint = checkpoint_data.get("elapsed_time_on_checkpoint", 0)

                # Restaura as variáveis da UI para o estado do checkpoint
                self.download_dir_var.set(checkpoint_data.get("download_dir", ""))
                self.download_var.set(checkpoint_data.get("download_var", False))
                self.download_all_in_one_var.set(checkpoint_data.get("download_all_in_one_var", False))
                self.export_excel_var.set(checkpoint_data.get("export_excel_var", True))
                self.export_refs_var.set(checkpoint_data.get("export_refs_var", False))
                self.taxon_name_var.set(checkpoint_data.get("taxon_name", "Procellariiformes"))
                self.email_var.set(checkpoint_data.get("email", "seu.email@exemplo.com"))
                self.max_records_var.set(checkpoint_data.get("max_records", "500"))
    ### INÍCIO DO BLOCO PARA ADICIONAR ###
                self.search_type_var.set(checkpoint_data.get("search_type", "complete"))
                self.min_size_var.set(checkpoint_data.get("min_size", "15000"))
                self.batch_size_var.set(checkpoint_data.get("batch_size", "50"))
                
                # Atualiza a exibição da pasta de download
                self.toggle_download_dir()
                if self.download_dir_var.get():
                    self.download_dir_display.config(text=self.download_dir_var.get(), fg="black")
                
                self.toggle_search_options() # ATUALIZADO para a nova função
    ### FIM DO BLOCO PARA ADICIONAR ###
                if self.start_index > 0 and self.all_initial_record_ids:
                    self.root.after(0, lambda: self.update_status_label(f"Checkpoint carregado: {self.start_index}/{len(self.all_initial_record_ids)} sequências já processadas."))
                    self.root.after(0, lambda: self.search_summary_label.config(text=f"Total de registros a analisar: {len(self.all_initial_record_ids)}"))
                    self.root.after(0, lambda: self.progress_bar.config(value=(self.start_index / len(self.all_initial_record_ids)) * 100))
                    self.root.after(0, lambda: self.clear_and_populate_tree(self.all_processed_results_checkpoint))
                    self.root.after(0, self.set_ui_stopped_state) # Define o estado como "parado", pronto para reiniciar
                else:
                    self.root.after(0, lambda: self.update_status_label("Nenhum checkpoint válido ou necessário. Iniciando do zero na próxima execução."))
                    self.root.after(0, self.set_ui_initial_state)

            except json.JSONDecodeError as jde:
                print(f"Erro ao decodificar JSON do checkpoint: {jde}")
                messagebox.showwarning("Erro de Checkpoint", f"O arquivo de checkpoint está corrompido. Iniciando do zero. Detalhes: {jde}")
                self.delete_checkpoint_file_only() # Apenas exclui o arquivo corrompido
                self.root.after(0, self.set_ui_initial_state)
            except Exception as e:
                print(f"Erro inesperado ao carregar checkpoint: {e}")
                messagebox.showwarning("Erro de Checkpoint", f"Erro inesperado ao carregar o checkpoint. Iniciando do zero. Detalhes: {e}")
                self.delete_checkpoint_file_only() # Apenas exclui o arquivo
                self.root.after(0, self.set_ui_initial_state)
        else:
            self.root.after(0, lambda: self.update_status_label("Nenhum checkpoint válido ou necessário. Iniciando do zero na próxima execução."))
            self.root.after(0, self.set_ui_initial_state)


    def delete_checkpoint(self):
        """Exclui o arquivo de checkpoint e reseta variáveis para nova busca."""
        if os.path.exists(self.checkpoint_file):
            try:
                os.remove(self.checkpoint_file)
                print(f"Checkpoint '{self.checkpoint_file}' removido.")
            except Exception as e:
                print(f"Erro ao remover checkpoint: {e}")
        # Reseta as variáveis de checkpoint para o estado inicial para uma NOVA busca
        self.start_index = 0
        self.all_initial_record_ids = []
        self.all_processed_results_checkpoint = []
        self.elapsed_time_on_checkpoint = 0
        self.root.after(0, lambda: self.start_button.config(text="INICIAR")) # Reseta o texto do botão

    def delete_checkpoint_file_only(self):
        """Exclui apenas o arquivo de checkpoint, sem resetar as variáveis de estado."""
        if os.path.exists(self.checkpoint_file):
            try:
                os.remove(self.checkpoint_file)
                print(f"Arquivo de checkpoint '{self.checkpoint_file}' removido (apenas o arquivo).")
            except Exception as e:
                print(f"Erro ao remover arquivo de checkpoint: {e}")

    def on_closing(self):
        """
        Função chamada ao tentar fechar a janela.
        Garante que a thread de processamento seja interrompida antes de fechar a aplicação.
        """
        if self.current_process_thread and self.current_process_thread.is_alive():
            if messagebox.askyesno("Processo em Andamento", "Um processo está em andamento. Deseja interrompê-lo e sair? (O progresso será salvo automaticamente)."):
                self.stop_event.set() # Sinaliza para a thread parar
                # O reset_ui_after_process será chamado quando a thread terminar,
                # e então a janela pode ser destruída com segurança.
                # Não chamamos self.root.destroy() aqui diretamente para dar tempo à thread.
                # Em vez disso, agendamos o fechamento.
                self.root.after(100, self._check_thread_and_destroy) # Verifica a thread após 100ms
            else:
                pass # Não faz nada, a janela permanece aberta
        else:
            self.root.destroy() # Se não há thread rodando, pode fechar diretamente

    def _check_thread_and_destroy(self):
        """Verifica se a thread parou e, em seguida, destrói a janela."""
        if self.current_process_thread and self.current_process_thread.is_alive():
            self.root.after(100, self._check_thread_and_destroy) # Tenta novamente em 100ms
        else:
            self.root.destroy() # A thread parou, pode fechar a janela

if __name__ == "__main__":
    root = tk.Tk()
    app = DLoopAnnotatorApp(root)
    root.mainloop()
