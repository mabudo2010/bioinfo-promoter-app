import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go
import plotly.express as px
import io
import gzip
import re
import os
import gc

from collections import defaultdict
from Bio import Seq, SeqIO
from scipy.stats import ttest_ind, pearsonr, spearmanr, levene, mannwhitneyu, chi2_contingency, fisher_exact

from species_config import SPECIES_CONFIG, get_tf_list, expandir_consenso

try:
    from statistics import calcular_importancia_e_associacao
except ImportError:
    pass

try:
    from regulatory_analysis import analisar_impacto_regulatorio, mapear_motivos_nativos_referencia
except ImportError:
    def analisar_impacto_regulatorio(*args, **kwargs): return [], []
    def mapear_motivos_nativos_referencia(*args, **kwargs): return []
        

st.set_page_config(page_title="Bioinfo Promoter Analyzer Pro", layout="wide")

# ==============================================================================
# SISTEMA DE AUTENTICAÇÃO / PASSWORD PROTECTION
# (Descomenta o bloco abaixo se quiseres reativar o bloqueio por password)
# ==============================================================================
# def verificar_password():
#     """Retorna True se o utilizador introduzir a password correta."""
#     def password_inserida():
#         if st.session_state["password"] == "Bioinfo2026":
#             st.session_state["password_correct"] = True
#             del st.session_state["password"]
#         else:
#             st.session_state["password_correct"] = False
#     if "password_correct" not in st.session_state:
#         st.markdown("<h2 style='text-align: center;'>🔒 Restricted Access / Acesso Restrito</h2>", unsafe_allow_html=True)
#         st.text_input("Enter password / Insira a password:", type="password", on_change=password_inserida, key="password")
#         return False
#     elif not st.session_state["password_correct"]:
#         st.markdown("<h2 style='text-align: center;'>🔒 Restricted Access / Acesso Restrito</h2>", unsafe_allow_html=True)
#         st.text_input("Enter password / Insira a password:", type="password", on_change=password_inserida, key="password")
#         st.error("❌ Incorrect password. / Password incorreta.")
#         return False
#     return True
#
# if not verificar_password():
#     st.stop()

# ==============================================================================
# SISTEMA DE INTERNACIONALIZAÇÃO (i18n)
# ==============================================================================
if 'lang' not in st.session_state:
    st.session_state['lang'] = 'EN'

def tr(pt, en):
    """Devolve a string em PT ou EN consoante a linguagem selecionada no session_state."""
    return en if st.session_state['lang'] == 'EN' else pt

def atualizar_idioma():
    """Callback para alterar a língua sem abortar a execução (evita perda de ficheiros)."""
    escolha = st.session_state.lang_selector
    st.session_state['lang'] = 'PT' if 'Português' in escolha else 'EN'

# ==============================================================================
# SELETOR DE LÍNGUA E ESPÉCIE (SIDEBAR)
# ==============================================================================
st.sidebar.markdown("### 🌐 Language / Idioma")
st.sidebar.radio(
    "Select / Selecione:", 
    ["🇬🇧 English", "🇵🇹 Português"], 
    index=0 if st.session_state['lang'] == 'EN' else 1,
    horizontal=True,
    label_visibility="collapsed",
    key="lang_selector",
    on_change=atualizar_idioma
)

st.sidebar.markdown("---")

def on_species_change():
    nova_especie = st.session_state["selected_species"]
    st.session_state["input_gene"] = SPECIES_CONFIG[nova_especie]["default_gene"]
    st.session_state["matriz_global_processada"] = False
    st.session_state["mutagenese_processada"] = False
    for k in ["dict_reguloma_cache", "amostras_vcf_cache", "limiares_por_antifungico", "limiares_especie_ativa"]:
        st.session_state.pop(k, None)
    gc.collect()

st.sidebar.markdown("### 🍄 " + tr("Espécie (PathoYeastract)", "Species (PathoYeastract)"))
ESPECIE_ATUAL = st.sidebar.selectbox(
    tr("Selecione a espécie:", "Select species:"),
    options=list(SPECIES_CONFIG.keys()),
    key="selected_species",
    on_change=on_species_change,
    label_visibility="collapsed"
)

CFG_ESPECIE = SPECIES_CONFIG[ESPECIE_ATUAL]
PASTA_ESPECIE = CFG_ESPECIE["folder"]
FALLBACK_ROOT = CFG_ESPECIE.get("fallback_root", False)
TF_LIST = get_tf_list(ESPECIE_ATUAL)
CONSENSOS_ATUAIS = CFG_ESPECIE["tfs"]
MAPA_CROMOSSOMAS = CFG_ESPECIE["chrom_map"]

st.sidebar.markdown("---")

st.title("🧬 Bioinfo Promoter Analyser Pro")
st.caption(f"🍄 **{ESPECIE_ATUAL}** | PathoYeastract Regulatory Engine")
st.markdown(tr(
    "Compare o perfil mutacional, impacto regulatório e correlação fenotípica real das amostras baseado nos dados clínicos consolidados.",
    "Compare the mutational profile, regulatory impact, and real phenotypic correlation of the samples based on consolidated clinical data."
))

MUTACOES_FENOTIPO = {
    -124: tr("Associação com Hiperexpressão de CDR1 e Resistência a Azóis (Fluconazol)", "Association with CDR1 Overexpression and Azole Resistance (Fluconazole)"),
    -342: tr("Ganho de função do promotor induzido por stress xenobiótico", "Promoter gain of function induced by xenobiotic stress"),
    -450: tr("Mutação reportada em isolados clínicos resistentes em ambiente hospitalar", "Mutation reported in resistant clinical isolates in hospital environments")
}

config_plotly_export = {
    'toImageButtonOptions': {
        'format': 'svg',
        'filename': 'promoter_physical_mapping_pro',
        'height': 800,
        'width': 1300,
        'scale': 3
    },
    'displaylogo': False,
    'modeBarButtonsToRemove': ['sendDataToCloud', 'hoverClosestCartesian', 'hoverCompareCartesian']
}

IUPAC_REGEX = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}

def seq_to_regex(seq):
    seq_exp = expandir_consenso(seq)
    return "".join(IUPAC_REGEX.get(c, c) for c in seq_exp.upper())

# ==============================================================================
# FUNÇÕES UTILITÁRIAS
# ==============================================================================
def normalizar_chrom(chrom_nome, mapa_cromossomas=None):
    if pd.isna(chrom_nome):
        return ""
    
    mapa = mapa_cromossomas if mapa_cromossomas is not None else MAPA_CROMOSSOMAS
    c_str = str(chrom_nome).strip()
    
    # 1. Verifica correspondência direta (ignorando versão .1, .2, etc.)
    c_base = c_str.split('.')[0].upper()
    if c_base in mapa:
        return mapa[c_base]

    # 2. Formato Supercontig / Scaffold / Contig (ex: Supercontig_3.1_C_tropicalis_MYA-3404 -> SUPERCONTIG_3.1)
    m_sc = re.match(r'^(supercontig|scaffold|contig)[_\-\s]*(\d+(?:\.\d+)?)', c_str, flags=re.IGNORECASE)
    if m_sc:
        chave_sc = f"{m_sc.group(1).upper()}_{m_sc.group(2)}"
        return mapa.get(chave_sc, chave_sc)
        
    # 3. Remove prefixos comuns (Chr, Chromosome_, chr_, etc.)
    c_limpo = re.sub(r'^(?:chromosome|chrom|chr)[_\-\s]*', '', c_str, flags=re.IGNORECASE)
    
    # 4. Verifica novamente após remover prefixos (ex: chr1, ChrNC_005967.2)
    c_limpo_base = c_limpo.split('.')[0].upper()
    if c_limpo_base in mapa:
        return mapa[c_limpo_base]
        
    # 5. Formato CGD (ex: ChrA_C_glabrata_CBS138 -> A, Ca22chr1A_C_albicans_SC5314 -> 1)
    c_parte = c_limpo.split('_')[0].split('.')[0].upper()
    if c_parte in mapa:
        return mapa[c_parte]
        
    return c_parte

def normalizar_id_amostra(id_str):
    if pd.isna(id_str): return ""
    s = str(id_str).strip()
    s = re.sub(r'^[Ss]ample[_-]?', '', s)
    s = re.sub(r'^[Ii]solate[_-]?', '', s)
    s = re.sub(r'\.(vcf|fasta|fa|bam|sam)(\.gz)?$', '', s, flags=re.IGNORECASE)
    s = s.replace('-', '_').replace(' ', '_').upper()
    s = re.sub(r'_+', '_', s).strip('_')
    return s

def corresponder_amostra(paciente_vcf, mapa_clinico):
    norm_vcf = normalizar_id_amostra(paciente_vcf)
    if norm_vcf in mapa_clinico:
        return mapa_clinico[norm_vcf]

    def limpar_id(s):
        # Remove TODOS os caracteres não-alfanuméricos (incluindo '_', '-', espaços e pontos)
        s_limpo = re.sub(r'[^A-Z0-9]+', '', str(s).upper())
        prefixos = [
            'PARAPSILOSIS', 'CEREVISIAE', 'TROPICALIS', 'GLABRATA', 'ALBICANS', 'PACIENTE',
            'PATIENT', 'ISOLATE', 'ISOLADO', 'AMOSTRA', 'SAMPLE', 'STRAIN', 'AURIS',
            'CEPA', 'ISO', 'CAN', 'CG', 'CA', 'CT', 'CP', 'SC', 'ID'
        ]
        alterou = True
        while alterou:
            alterou = False
            for prefix in prefixos:
                if s_limpo.startswith(prefix) and len(s_limpo) > len(prefix):
                    s_limpo = s_limpo[len(prefix):]
                    alterou = True
                    break
        s_sem_zeros = re.sub(r'^0+', '', s_limpo)
        return s_sem_zeros if s_sem_zeros else ('0' if s_limpo else '')

    id_vcf_limpo = limpar_id(paciente_vcf)

    # 1. Correspondência exata após remover separadores, prefixos e zeros à esquerda
    for k_clin, row_c in mapa_clinico.items():
        id_clin_limpo = limpar_id(k_clin)
        if id_vcf_limpo and id_vcf_limpo == id_clin_limpo:
            return row_c

    # 2. Correspondência por substring segura (evita falsos positivos numéricos como CG1 em CG10)
    vcf_simples = re.sub(r'[^A-Z0-9]+', '', str(paciente_vcf).upper())
    for k_clin, row_c in mapa_clinico.items():
        id_clin_limpo = re.sub(r'[^A-Z0-9]+', '', str(k_clin).upper())
        if len(vcf_simples) >= 4 and re.search(rf'(?<!\d){re.escape(vcf_simples)}(?!\d)', id_clin_limpo):
            return row_c
        if len(id_clin_limpo) >= 4 and re.search(rf'(?<!\d){re.escape(id_clin_limpo)}(?!\d)', vcf_simples):
            return row_c

    return None

# ==============================================================================
# CATÁLOGO COMPLETO DE ANTIFÚNGICOS & METADADOS CLÍNICOS (PAN-CANDIDA / YEAST)
# ==============================================================================
ANTIFUNGICOS_CATALOGO = [
    # --- AZÓIS: TRIAZÓIS / TETRAZÓIS ---
    {
        "col": "mic50_fluconazole", "nome_pt": "Fluconazol", "nome_en": "Fluconazole",
        "classe_pt": "Azol (Triazol)", "classe_en": "Azole (Triazole)",
        "limiar_padrao": 32.0,
        "exatos": ["mic50_fluconazole", "mic_fluconazole", "fluconazole", "fluconazol"],
        "substrings": ["fluconazol", "fluconaz"], "tokens": ["fcz", "flc", "fluc"]
    },
    {
        "col": "mic50_voriconazole", "nome_pt": "Voriconazol", "nome_en": "Voriconazole",
        "classe_pt": "Azol (Triazol)", "classe_en": "Azole (Triazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_voriconazole", "mic_voriconazole", "voriconazole", "voriconazol"],
        "substrings": ["voriconazol", "voriconaz"], "tokens": ["vrc", "vor", "vori"]
    },
    {
        "col": "mic50_itraconazole", "nome_pt": "Itraconazol", "nome_en": "Itraconazole",
        "classe_pt": "Azol (Triazol)", "classe_en": "Azole (Triazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_itraconazole", "mic_itraconazole", "itraconazole", "itraconazol"],
        "substrings": ["itraconazol", "itraconaz"], "tokens": ["itc", "itr", "itra"]
    },
    {
        "col": "mic50_posaconazole", "nome_pt": "Posaconazol", "nome_en": "Posaconazole",
        "classe_pt": "Azol (Triazol)", "classe_en": "Azole (Triazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_posaconazole", "mic_posaconazole", "posaconazole", "posaconazol"],
        "substrings": ["posaconazol", "posaconaz"], "tokens": ["pos", "posa", "psc"]
    },
    {
        "col": "mic50_isavuconazole", "nome_pt": "Isavuconazol", "nome_en": "Isavuconazole",
        "classe_pt": "Azol (Triazol)", "classe_en": "Azole (Triazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_isavuconazole", "mic_isavuconazole", "isavuconazole", "isavuconazol"],
        "substrings": ["isavuconazol", "isavuconaz"], "tokens": ["isa", "isav", "isc"]
    },
    {
        "col": "mic50_oteseconazole", "nome_pt": "Oteseconazol", "nome_en": "Oteseconazole",
        "classe_pt": "Azol (Tetrazol)", "classe_en": "Azole (Tetrazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_oteseconazole", "mic_oteseconazole", "oteseconazole", "oteseconazol"],
        "substrings": ["oteseconazol", "oteseconaz"], "tokens": ["ote", "otese"]
    },
    # --- AZÓIS: IMIDAZÓIS ---
    {
        "col": "mic50_clotrimazole", "nome_pt": "Clotrimazol", "nome_en": "Clotrimazole",
        "classe_pt": "Azol (Imidazol)", "classe_en": "Azole (Imidazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_clotrimazole", "mic_clotrimazole", "clotrimazole", "clotrimazol"],
        "substrings": ["clotrimazol", "clotrimaz"], "tokens": ["clt", "clot"]
    },
    {
        "col": "mic50_ketoconazole", "nome_pt": "Cetoconazol", "nome_en": "Ketoconazole",
        "classe_pt": "Azol (Imidazol)", "classe_en": "Azole (Imidazole)",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_ketoconazole", "mic_ketoconazole", "ketoconazole", "cetoconazol"],
        "substrings": ["ketoconazol", "ketoconaz", "cetoconazol", "cetoconaz"], "tokens": ["ktc", "keto", "ket"]
    },
    {
        "col": "mic50_miconazole", "nome_pt": "Miconazol", "nome_en": "Miconazole",
        "classe_pt": "Azol (Imidazol)", "classe_en": "Azole (Imidazole)",
        "limiar_padrao": 2.0,
        "exatos": ["mic50_miconazole", "mic_miconazole", "miconazole", "miconazol"],
        "substrings": ["miconazol", "miconaz"], "tokens": ["mcz", "mico"]
    },
    {
        "col": "mic50_tioconazole", "nome_pt": "Tioconazol", "nome_en": "Tioconazole",
        "classe_pt": "Azol (Imidazol)", "classe_en": "Azole (Imidazole)",
        "limiar_padrao": 2.0,
        "exatos": ["mic50_tioconazole", "mic_tioconazole", "tioconazole", "tioconazol"],
        "substrings": ["tioconazol", "tioconaz"], "tokens": ["tio", "tioc"]
    },
    {
        "col": "mic50_econazole", "nome_pt": "Econazol", "nome_en": "Econazole",
        "classe_pt": "Azol (Imidazol)", "classe_en": "Azole (Imidazole)",
        "limiar_padrao": 2.0,
        "exatos": ["mic50_econazole", "mic_econazole", "econazole", "econazol"],
        "substrings": ["econazol", "econaz"], "tokens": ["eco", "econ"]
    },
    # --- EQUINOCANDINAS ---
    {
        "col": "mic50_caspofungin", "nome_pt": "Caspofungina", "nome_en": "Caspofungin",
        "classe_pt": "Equinocandina", "classe_en": "Echinocandin",
        "limiar_padrao": 0.5,
        "exatos": ["mic50_caspofungin", "mic_caspofungin", "caspofungin", "caspofungina"],
        "substrings": ["caspofung"], "tokens": ["cas", "casp", "cfg"]
    },
    {
        "col": "mic50_micafungin", "nome_pt": "Micafungina", "nome_en": "Micafungin",
        "classe_pt": "Equinocandina", "classe_en": "Echinocandin",
        "limiar_padrao": 0.5,
        "exatos": ["mic50_micafungin", "mic_micafungin", "micafungin", "micafungina"],
        "substrings": ["micafung"], "tokens": ["mcf", "mica", "mfg"]
    },
    {
        "col": "mic50_anidulafungin", "nome_pt": "Anidulafungina", "nome_en": "Anidulafungin",
        "classe_pt": "Equinocandina", "classe_en": "Echinocandin",
        "limiar_padrao": 0.5,
        "exatos": ["mic50_anidulafungin", "mic_anidulafungin", "anidulafungin", "anidulafungina"],
        "substrings": ["anidulafung"], "tokens": ["anf", "and", "anid", "afg"]
    },
    {
        "col": "mic50_rezafungin", "nome_pt": "Rezafungina", "nome_en": "Rezafungin",
        "classe_pt": "Equinocandina", "classe_en": "Echinocandin",
        "limiar_padrao": 0.5,
        "exatos": ["mic50_rezafungin", "mic_rezafungin", "rezafungin", "rezafungina"],
        "substrings": ["rezafung"], "tokens": ["rzf", "reza"]
    },
    # --- POLIENOS ---
    {
        "col": "mic50_amphotericin_b", "nome_pt": "Anfotericina B", "nome_en": "Amphotericin B",
        "classe_pt": "Polieno", "classe_en": "Polyene",
        "limiar_padrao": 2.0,
        "exatos": [
            "mic50_amphotericin_b", "mic50_amphotericinb", "mic_amphotericin_b", "mic_amphotericinb",
            "amphotericin_b", "amphotericinb", "anfotericina_b", "anfotericinab"
        ],
        "substrings": ["amphotericin", "anfotericin"], "tokens": ["amb", "ampb", "ampho"]
    },
    {
        "col": "mic50_nystatin", "nome_pt": "Nistatina", "nome_en": "Nystatin",
        "classe_pt": "Polieno", "classe_en": "Polyene",
        "limiar_padrao": 4.0,
        "exatos": ["mic50_nystatin", "mic_nystatin", "nystatin", "nistatina"],
        "substrings": ["nystatin", "nistatin"], "tokens": ["nys", "nist"]
    },
    # --- ANÁLOGOS DE PIRIMIDINA ---
    {
        "col": "mic50_flucytosine", "nome_pt": "Flucitosina (5-FC)", "nome_en": "Flucytosine (5-FC)",
        "classe_pt": "Pirimidina (5-FC)", "classe_en": "Pyrimidine (5-FC)",
        "limiar_padrao": 32.0,
        "exatos": ["mic50_flucytosine", "mic50_5fc", "mic50_5_fc", "flucytosine", "flucitosina", "5_flucytosine"],
        "substrings": ["flucytos", "flucitos", "fluorocytos"], "tokens": ["5fc", "fc", "flucyt"]
    },
    # --- ALILAMINAS ---
    {
        "col": "mic50_terbinafine", "nome_pt": "Terbinafina", "nome_en": "Terbinafine",
        "classe_pt": "Alilamina", "classe_en": "Allylamine",
        "limiar_padrao": 4.0,
        "exatos": ["mic50_terbinafine", "mic_terbinafine", "terbinafine", "terbinafina"],
        "substrings": ["terbinaf"], "tokens": ["trb", "terb"]
    },
    # --- NOVAS CLASSES (TRITERPENOIDES & INIBIDORES GWT1) ---
    {
        "col": "mic50_ibrexafungerp", "nome_pt": "Ibrexafungerp", "nome_en": "Ibrexafungerp",
        "classe_pt": "Triterpenoide", "classe_en": "Triterpenoid",
        "limiar_padrao": 1.0,
        "exatos": ["mic50_ibrexafungerp", "mic_ibrexafungerp", "ibrexafungerp"],
        "substrings": ["ibrexafung"], "tokens": ["ibx", "scynexis"]
    },
    {
        "col": "mic50_fosmanogepix", "nome_pt": "Fosmanogepix / Manogepix", "nome_en": "Fosmanogepix / Manogepix",
        "classe_pt": "Inibidor Gwt1", "classe_en": "Gwt1 Inhibitor",
        "limiar_padrao": 0.5,
        "exatos": ["mic50_fosmanogepix", "mic50_manogepix", "fosmanogepix", "manogepix"],
        "substrings": ["fosmanogep", "manogep"], "tokens": ["fmgx", "mgx"]
    },
]

ANTIFUNGICOS_BY_COL = {item["col"]: item for item in ANTIFUNGICOS_CATALOGO}
COLUNAS_ANTIFUNGICOS_PADRAO = [item["col"] for item in ANTIFUNGICOS_CATALOGO]

CAMPOS_METADADOS_PADRAO = (
    ["isolate", "species", "source", "gender", "age"]
    + COLUNAS_ANTIFUNGICOS_PADRAO
    + ["abs_590nm_biofilm_formation", "caixa", "clade"]
)

VARIAVEIS_CATEGORICAS_PADRAO = ["species", "source", "gender", "caixa", "clade"]

def extrair_valor_numerico(val):
    if pd.isna(val):
        return np.nan
    val_str = str(val).strip().replace(',', '.')
    if not val_str or val_str.upper() in ["N/A", "NA", "NAN", "NONE", "-", "ND", "NULL"]:
        return np.nan
    match = re.search(r'(-?\d+(?:\.\d+)?)', val_str)
    if match:
        try:
            return float(match.group(1))
        except ValueError:
            return np.nan
    return np.nan

def extrair_valor_mic(val):
    v = extrair_valor_numerico(val)
    return 0.0 if pd.isna(v) else v

def _corresponder_coluna_flexivel(colunas_disponiveis, exatos, substrings, tokens=None):
    """Procura correspondência segura de colunas por nome exato, substring inequívoca ou token isolado."""
    mapa_min = {str(c).lower().strip(): c for c in colunas_disponiveis}
    for ex in exatos:
        if ex in mapa_min:
            return mapa_min[ex]
    for min_c, orig in mapa_min.items():
        if any(sub in min_c for sub in substrings):
            return orig
    if tokens:
        for min_c, orig in mapa_min.items():
            partes = [p for p in re.split(r'[^a-z0-9]+', min_c) if p]
            if any(tok in partes for tok in tokens):
                return orig
    return None

def mapear_colunas_metadados(df_clinico):
    """
    Mapeia automaticamente todas as colunas do ficheiro de metadados:
    - Campos demográficos/clínicos base (species, source, gender, age, biofilm, caixa, clade)
    - Todos os 21 antifúngicos do catálogo pan-Candida/leveduras
    - Quaisquer colunas adicionais de antifúngicos (mic*, ic50*, etc.), numéricas ou categóricas
    """
    info = {
        "base": {},
        "antifungicos": {},
        "antifungicos_ordem": [],
        "numericas_extras": [],
        "categoricas_extras": [],
    }
    if df_clinico is None or df_clinico.empty:
        return info

    col_id_orig = df_clinico.attrs.get("col_id_orig")
    if not col_id_orig:
        cands_exatos = ['isolate', 'isolado', 'sample', 'amostra', 'strain', 'cepa', 'patient', 'paciente', 'isolate_id', 'sample_id', 'strain_id', 'id']
        col_id_orig = next((cand for cand in cands_exatos if cand in df_clinico.columns), None)
        if not col_id_orig:
            for cand in ['isolate', 'isolado', 'sample', 'amostra', 'strain', 'cepa', 'patient', 'paciente', 'id']:
                for c in df_clinico.columns:
                    if c == 'id_norm_join':
                        continue
                    tokens_c = [t for t in re.split(r'[^a-z0-9]+', c) if t]
                    if cand in tokens_c:
                        col_id_orig = c
                        break
                if col_id_orig:
                    break
        if not col_id_orig and len(df_clinico.columns) > 0:
            col_id_orig = df_clinico.columns[0]

    usadas = {"id_norm_join"}
    if col_id_orig:
        usadas.add(col_id_orig)

    def _disponiveis():
        return [c for c in df_clinico.columns if c not in usadas]

    # 1. Campos base (demográficos / fenotípicos não-antifúngicos)
    regras_base = [
        ("species", ["species", "especie", "espécie"], ["species", "especie"], ["sp", "spp"]),
        ("source", ["source", "fonte", "origem", "specimen"], ["source", "fonte", "origem", "specimen", "material"], []),
        ("gender", ["gender", "sex", "sexo", "genero", "género"], ["gender", "genero", "género", "sexo"], ["sex"]),
        ("age", ["age", "idade"], ["idade"], ["age"]),
        ("abs_590nm_biofilm_formation", ["abs_590nm_biofilm_formation", "biofilm_formation", "biofilm"], ["biofilm", "590nm", "abs_590"], []),
        ("caixa", ["caixa", "box"], ["caixa"], ["box"]),
        ("clade", ["clade", "clado", "lineage"], ["clade", "clado", "lineage"], []),
    ]
    for chave_base, exatos, subs, toks in regras_base:
        achada = _corresponder_coluna_flexivel(_disponiveis(), exatos, subs, toks)
        if achada is not None:
            info["base"][chave_base] = achada
            usadas.add(achada)

    # 2. Catálogo completo de antifúngicos
    for item in ANTIFUNGICOS_CATALOGO:
        achada = _corresponder_coluna_flexivel(_disponiveis(), item["exatos"], item["substrings"], item["tokens"])
        if achada is not None:
            info["antifungicos"][item["col"]] = achada
            info["antifungicos_ordem"].append(item["col"])
            usadas.add(achada)

    # 3. Deteção dinâmica de colunas extras (ex: mic90_*, mic50_cycloheximide, ic50_*, outros fenótipos)
    padrao_extra_af = re.compile(
        r'(^|_)(mic\d*|ic\d+|ec\d+|mfc|azole|fungin|fungerp|gepix|statin|conazole|cyclohex|5fc)(_|$)',
        flags=re.IGNORECASE
    )
    for col_rest in _disponiveis():
        serie = df_clinico[col_rest].dropna()
        if serie.empty:
            if padrao_extra_af.search(col_rest):
                info["antifungicos"][col_rest] = col_rest
                info["antifungicos_ordem"].append(col_rest)
                usadas.add(col_rest)
            continue

        nums = serie.apply(extrair_valor_numerico)
        taxa_num = nums.notna().mean()

        if padrao_extra_af.search(col_rest):
            info["antifungicos"][col_rest] = col_rest
            info["antifungicos_ordem"].append(col_rest)
            usadas.add(col_rest)
        elif taxa_num >= 0.6:
            info["numericas_extras"].append(col_rest)
            usadas.add(col_rest)
        else:
            info["categoricas_extras"].append(col_rest)
            usadas.add(col_rest)

    return info

def obter_rotulo_antifungico(col_key):
    if col_key in ANTIFUNGICOS_BY_COL:
        item = ANTIFUNGICOS_BY_COL[col_key]
        nome = item["nome_en"] if st.session_state.get("lang", "EN") == "EN" else item["nome_pt"]
        return f"{nome} ({col_key})"
    return col_key

# ==============================================================================
# PONTOS DE CORTE DE RESISTÊNCIA POR ESPÉCIE (CLSI M27M44S / EUCAST / CDC)
# Valores em µg/mL para critério MIC >= limiar -> RESISTENTE
# ==============================================================================
LIMIARES_ESPECIE_PADRAO = {
    "glabrata": {
        "mic50_fluconazole": 32.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 2.0,
        "mic50_posaconazole": 1.0, "mic50_isavuconazole": 1.0,
        "mic50_caspofungin": 0.5, "mic50_micafungin": 0.25, "mic50_anidulafungin": 0.5,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "albicans": {
        "mic50_fluconazole": 8.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 1.0,
        "mic50_posaconazole": 0.125, "mic50_isavuconazole": 0.125,
        "mic50_caspofungin": 1.0, "mic50_micafungin": 1.0, "mic50_anidulafungin": 1.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "auris": {
        "mic50_fluconazole": 32.0, "mic50_voriconazole": 2.0, "mic50_itraconazole": 1.0,
        "mic50_posaconazole": 1.0, "mic50_isavuconazole": 1.0,
        "mic50_caspofungin": 2.0, "mic50_micafungin": 4.0, "mic50_anidulafungin": 4.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "tropicalis": {
        "mic50_fluconazole": 8.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 1.0,
        "mic50_posaconazole": 0.125, "mic50_isavuconazole": 0.125,
        "mic50_caspofungin": 1.0, "mic50_micafungin": 1.0, "mic50_anidulafungin": 1.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "parapsilosis": {
        "mic50_fluconazole": 8.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 1.0,
        "mic50_posaconazole": 0.125, "mic50_isavuconazole": 0.125,
        "mic50_caspofungin": 8.0, "mic50_micafungin": 8.0, "mic50_anidulafungin": 8.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "krusei": {
        "mic50_fluconazole": 64.0, "mic50_voriconazole": 2.0, "mic50_itraconazole": 1.0,
        "mic50_posaconazole": 1.0, "mic50_isavuconazole": 1.0,
        "mic50_caspofungin": 1.0, "mic50_micafungin": 1.0, "mic50_anidulafungin": 1.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
    "cerevisiae": {
        "mic50_fluconazole": 16.0, "mic50_voriconazole": 1.0,
        "mic50_caspofungin": 1.0, "mic50_micafungin": 1.0, "mic50_anidulafungin": 1.0,
        "mic50_amphotericin_b": 2.0, "mic50_flucytosine": 32.0,
    },
}

def obter_limiar_padrao_especie(af_col, especie_nome=""):
    """Devolve o limiar padrão de resistência (µg/mL) ajustado à espécie selecionada (CLSI/EUCAST/CDC)."""
    esp_low = str(especie_nome).lower()
    for chave_esp, mapa_lim in LIMIARES_ESPECIE_PADRAO.items():
        if chave_esp in esp_low and af_col in mapa_lim:
            return float(mapa_lim[af_col])
    if af_col in ANTIFUNGICOS_BY_COL:
        return float(ANTIFUNGICOS_BY_COL[af_col]["limiar_padrao"])
    return 1.0

def obter_nome_curto_antifungico(col_key):
    if col_key in ANTIFUNGICOS_BY_COL:
        item = ANTIFUNGICOS_BY_COL[col_key]
        return item["nome_en"] if st.session_state.get("lang", "EN") == "EN" else item["nome_pt"]
    return re.sub(r'^mic\d*_?', '', str(col_key), flags=re.IGNORECASE)

def obter_grupo_classe_af(var_key):
    """Retorna a classe farmacológica alargada (para cálculo rigoroso de MDR: resistência a >= 2 classes distintas)."""
    if var_key in ANTIFUNGICOS_BY_COL:
        c_en = ANTIFUNGICOS_BY_COL[var_key]["classe_en"].lower()
        if "azole" in c_en: return tr("Azóis", "Azoles")
        if "echinocandin" in c_en: return tr("Equinocandinas", "Echinocandins")
        if "polyene" in c_en: return tr("Polienos", "Polyenes")
        if "pyrimidine" in c_en: return tr("Pirimidinas (5-FC)", "Pyrimidines (5-FC)")
        if "allylamine" in c_en: return tr("Alilaminas", "Allylamines")
        if "triterpenoid" in c_en: return tr("Triterpenoides", "Triterpenoids")
        if "gwt1" in c_en: return tr("Inibidores Gwt1", "Gwt1 Inhibitors")
        return ANTIFUNGICOS_BY_COL[var_key]["classe_en"]
    v_low = str(var_key).lower()
    if any(k in v_low for k in ["conazol", "azole"]): return tr("Azóis", "Azoles")
    if "fungin" in v_low: return tr("Equinocandinas", "Echinocandins")
    if any(k in v_low for k in ["ampho", "anfot", "nystat", "nistat"]): return tr("Polienos", "Polyenes")
    if any(k in v_low for k in ["5fc", "flucyt", "flucit"]): return tr("Pirimidinas (5-FC)", "Pyrimidines (5-FC)")
    if "terbin" in v_low: return tr("Alilaminas", "Allylamines")
    return tr("Outros Antifúngicos", "Other Antifungals")

def calcular_associacao_2x2(res_mut, sus_mut, res_wt, sus_wt):
    """Calcula Fisher/Qui-Quadrado, Odds Ratio (IC 95%) e correlação Phi para uma tabela 2x2."""
    total_res = res_mut + res_wt
    total_sus = sus_mut + sus_wt
    total_mut = res_mut + sus_mut
    total_wt = res_wt + sus_wt
    if total_mut == 0 or total_wt == 0 or total_res == 0 or total_sus == 0:
        return {
            "teste": "N/A", "p_raw": np.nan, "p_str": "N/A",
            "or_val": np.nan, "or_str": "N/A", "phi_val": 0.0, "phi_str": "0.000", "sig_estrelas": ""
        }

    n_total = total_res + total_sus
    e11 = (total_mut * total_res) / n_total
    e12 = (total_mut * total_sus) / n_total
    e21 = (total_wt * total_res) / n_total
    e22 = (total_wt * total_sus) / n_total

    a, b, c, d = res_mut, sus_mut, res_wt, sus_wt
    if a == 0 or b == 0 or c == 0 or d == 0:
        or_val = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        se_log_or = np.sqrt(1/(a+0.5) + 1/(b+0.5) + 1/(c+0.5) + 1/(d+0.5))
    else:
        or_val = (a * d) / (b * c)
        se_log_or = np.sqrt(1/a + 1/b + 1/c + 1/d)

    ic_inf = np.exp(np.log(or_val) - 1.96 * se_log_or)
    ic_sup = np.exp(np.log(or_val) + 1.96 * se_log_or)
    or_str = f"{or_val:.2f} (IC 95%: {ic_inf:.2f}-{ic_sup:.2f})"

    phi_val = (a * d - b * c) / np.sqrt(total_mut * total_wt * total_res * total_sus)
    phi_str = f"{phi_val:.3f}"

    tabela_contingencia = [[res_mut, sus_mut], [res_wt, sus_wt]]
    if min(e11, e12, e21, e22) < 5 or n_total < 20:
        teste_nome = tr("Teste Exato de Fisher", "Fisher's Exact Test")
        try: _, p_val_raw = fisher_exact(tabela_contingencia, alternative='two-sided')
        except Exception: p_val_raw = np.nan
    else:
        teste_nome = tr("Teste Qui-Quadrado", "Chi-Square Test")
        try: _, p_val_raw, _, _ = chi2_contingency(tabela_contingencia, correction=True)
        except Exception: p_val_raw = np.nan

    if pd.isna(p_val_raw):
        p_val_str, sig_est = "N/A", ""
    elif p_val_raw < 0.001:
        p_val_str, sig_est = "< 0.001 (*** Sig.)", "***"
    elif p_val_raw < 0.01:
        p_val_str, sig_est = f"{p_val_raw:.4f} (** Sig.)", "**"
    elif p_val_raw < 0.05:
        p_val_str, sig_est = f"{p_val_raw:.4f} (* Sig.)", "*"
    else:
        p_val_str, sig_est = tr(f"{p_val_raw:.4f} (Não sig.)", f"{p_val_raw:.4f} (Not sig.)"), ""

    return {
        "teste": teste_nome, "p_raw": p_val_raw, "p_str": p_val_str,
        "or_val": or_val, "or_str": or_str, "phi_val": phi_val, "phi_str": phi_str, "sig_estrelas": sig_est
    }

def obter_classe_variavel(var_key):
    if var_key in ANTIFUNGICOS_BY_COL:
        item = ANTIFUNGICOS_BY_COL[var_key]
        return item["classe_en"] if st.session_state.get("lang", "EN") == "EN" else item["classe_pt"]
    if var_key == "age":
        return tr("Demográfico", "Demographic")
    if var_key == "abs_590nm_biofilm_formation":
        return tr("Virulência / Biofilme", "Virulence / Biofilm")
    if re.search(r'(^|_)(mic\d*|ic\d+|ec\d+|mfc)', var_key, flags=re.IGNORECASE):
        return tr("Antifúngico (Personalizado)", "Antifungal (Custom)")
    return tr("Fenótipo Quantitativo", "Quantitative Phenotype")

@st.cache_data(show_spinner=False)
def gerar_template_metadados_xlsx():
    """Gera o ficheiro modelo Excel (sample_clinical_metadata.xlsx) com todos os antifúngicos pan-Candida/leveduras."""
    exemplo = [
        {
            "isolate": "ISO_01", "species": "Candida glabrata", "source": "Blood", "gender": "M", "age": 58,
            "mic50_fluconazole": 64.0, "mic50_voriconazole": 2.0, "mic50_itraconazole": 2.0, "mic50_posaconazole": 1.0,
            "mic50_isavuconazole": 1.0, "mic50_oteseconazole": 0.5,
            "mic50_clotrimazole": 4.0, "mic50_ketoconazole": 2.0, "mic50_miconazole": 4.0, "mic50_tioconazole": 2.0, "mic50_econazole": 2.0,
            "mic50_caspofungin": 0.125, "mic50_micafungin": 0.03, "mic50_anidulafungin": 0.06, "mic50_rezafungin": 0.06,
            "mic50_amphotericin_b": 0.5, "mic50_nystatin": 2.0, "mic50_flucytosine": 0.125, "mic50_terbinafine": 8.0,
            "mic50_ibrexafungerp": 0.5, "mic50_fosmanogepix": 0.03,
            "abs_590nm_biofilm_formation": 1.45, "caixa": "CX-01", "clade": "Clade I"
        },
        {
            "isolate": "ISO_02", "species": "Candida auris", "source": "Blood", "gender": "F", "age": 67,
            "mic50_fluconazole": 64.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 0.5, "mic50_posaconazole": 0.25,
            "mic50_isavuconazole": 0.5, "mic50_oteseconazole": 0.25,
            "mic50_clotrimazole": 2.0, "mic50_ketoconazole": 1.0, "mic50_miconazole": 2.0, "mic50_tioconazole": 1.0, "mic50_econazole": 1.0,
            "mic50_caspofungin": 1.0, "mic50_micafungin": 0.5, "mic50_anidulafungin": 0.5, "mic50_rezafungin": 0.25,
            "mic50_amphotericin_b": 2.0, "mic50_nystatin": 4.0, "mic50_flucytosine": 0.5, "mic50_terbinafine": 4.0,
            "mic50_ibrexafungerp": 0.5, "mic50_fosmanogepix": 0.015,
            "abs_590nm_biofilm_formation": 1.78, "caixa": "CX-01", "clade": "Clade I"
        },
        {
            "isolate": "ISO_03", "species": "Candida albicans", "source": "Oral", "gender": "F", "age": 34,
            "mic50_fluconazole": 4.0, "mic50_voriconazole": 0.06, "mic50_itraconazole": 0.125, "mic50_posaconazole": 0.06,
            "mic50_isavuconazole": 0.03, "mic50_oteseconazole": 0.015,
            "mic50_clotrimazole": 0.25, "mic50_ketoconazole": 0.125, "mic50_miconazole": 0.25, "mic50_tioconazole": 0.25, "mic50_econazole": 0.25,
            "mic50_caspofungin": 0.06, "mic50_micafungin": 0.015, "mic50_anidulafungin": 0.03, "mic50_rezafungin": 0.03,
            "mic50_amphotericin_b": 0.5, "mic50_nystatin": 2.0, "mic50_flucytosine": 0.25, "mic50_terbinafine": 2.0,
            "mic50_ibrexafungerp": 0.125, "mic50_fosmanogepix": 0.008,
            "abs_590nm_biofilm_formation": 0.92, "caixa": "CX-02", "clade": "Clade II"
        },
        {
            "isolate": "ISO_04", "species": "Candida tropicalis", "source": "Urine", "gender": "M", "age": 52,
            "mic50_fluconazole": 32.0, "mic50_voriconazole": 1.0, "mic50_itraconazole": 1.0, "mic50_posaconazole": 0.5,
            "mic50_isavuconazole": 0.5, "mic50_oteseconazole": 0.25,
            "mic50_clotrimazole": 2.0, "mic50_ketoconazole": 1.0, "mic50_miconazole": 2.0, "mic50_tioconazole": 1.0, "mic50_econazole": 1.0,
            "mic50_caspofungin": 0.125, "mic50_micafungin": 0.06, "mic50_anidulafungin": 0.06, "mic50_rezafungin": 0.06,
            "mic50_amphotericin_b": 1.0, "mic50_nystatin": 2.0, "mic50_flucytosine": 0.5, "mic50_terbinafine": 4.0,
            "mic50_ibrexafungerp": 0.25, "mic50_fosmanogepix": 0.015,
            "abs_590nm_biofilm_formation": 1.34, "caixa": "CX-02", "clade": "Clade II"
        },
        {
            "isolate": "ISO_05", "species": "Candida parapsilosis", "source": "Catheter", "gender": "M", "age": 41,
            "mic50_fluconazole": 8.0, "mic50_voriconazole": 0.25, "mic50_itraconazole": 0.25, "mic50_posaconazole": 0.125,
            "mic50_isavuconazole": 0.125, "mic50_oteseconazole": 0.06,
            "mic50_clotrimazole": 0.5, "mic50_ketoconazole": 0.25, "mic50_miconazole": 0.5, "mic50_tioconazole": 0.5, "mic50_econazole": 0.5,
            "mic50_caspofungin": 1.0, "mic50_micafungin": 2.0, "mic50_anidulafungin": 2.0, "mic50_rezafungin": 1.0,
            "mic50_amphotericin_b": 0.5, "mic50_nystatin": 2.0, "mic50_flucytosine": 0.125, "mic50_terbinafine": 1.0,
            "mic50_ibrexafungerp": 0.5, "mic50_fosmanogepix": 0.015,
            "abs_590nm_biofilm_formation": 1.61, "caixa": "CX-03", "clade": "Clade III"
        },
        {
            "isolate": "ISO_06", "species": "Saccharomyces cerevisiae", "source": "Sputum", "gender": "F", "age": 49,
            "mic50_fluconazole": 2.0, "mic50_voriconazole": 0.03, "mic50_itraconazole": 0.125, "mic50_posaconazole": 0.06,
            "mic50_isavuconazole": 0.03, "mic50_oteseconazole": 0.03,
            "mic50_clotrimazole": 0.125, "mic50_ketoconazole": 0.06, "mic50_miconazole": 0.125, "mic50_tioconazole": 0.125, "mic50_econazole": 0.125,
            "mic50_caspofungin": 0.06, "mic50_micafungin": 0.03, "mic50_anidulafungin": 0.03, "mic50_rezafungin": 0.03,
            "mic50_amphotericin_b": 0.25, "mic50_nystatin": 1.0, "mic50_flucytosine": 0.06, "mic50_terbinafine": 4.0,
            "mic50_ibrexafungerp": 0.25, "mic50_fosmanogepix": 0.03,
            "abs_590nm_biofilm_formation": 0.48, "caixa": "CX-03", "clade": "Clade III"
        },
    ]
    df_modelo = pd.DataFrame(exemplo, columns=CAMPOS_METADADOS_PADRAO)

    df_guia = pd.DataFrame([
        {
            "column_name": item["col"],
            "antifungal_en": item["nome_en"],
            "antifungal_pt": item["nome_pt"],
            "class": item["classe_en"],
            "default_resistance_threshold_ug_mL": item["limiar_padrao"],
            "accepted_aliases": ", ".join(item["exatos"] + item["tokens"])
        }
        for item in ANTIFUNGICOS_CATALOGO
    ])

    buffer = io.BytesIO()
    try:
        with pd.ExcelWriter(buffer, engine='xlsxwriter') as writer:
            df_modelo.to_excel(writer, index=False, sheet_name='clinical_metadata')
            df_guia.to_excel(writer, index=False, sheet_name='antifungal_reference')
    except Exception:
        with pd.ExcelWriter(buffer, engine='openpyxl') as writer:
            df_modelo.to_excel(writer, index=False, sheet_name='clinical_metadata')
            df_guia.to_excel(writer, index=False, sheet_name='antifungal_reference')
    return buffer.getvalue()

def extrair_e_traduzir_gt(info_campo, ref, alt):
    if pd.isna(info_campo): return "./."
    info_str = str(info_campo).strip()
    if info_str.startswith('.') or not info_str or info_str == "./.": return "./."
    
    gt = info_str.split(':')[0].replace('|', '/')
    sub_gts = gt.split('/')
    
    alelos_alt = [a.strip() for a in str(alt).replace('/', ',').split(',') if a.strip()]
    alelos_todos = [str(ref).strip()] + alelos_alt
    
    alelos_mutados = []
    for a_idx in sub_gts:
        if a_idx != '.' and a_idx.isdigit():
            idx = int(a_idx)
            if idx > 0:
                if idx < len(alelos_todos): alelos_mutados.append(alelos_todos[idx])
                else: alelos_mutados.append(alelos_todos[-1])
                    
    if not alelos_mutados: return "WT"
        
    alelos_mutados_unicos = sorted(list(set(alelos_mutados)))
    return " / ".join([f"{str(ref).strip()}->{a_mut}" for a_mut in alelos_mutados_unicos])

def formatar_p_value(p_val):
    if pd.isna(p_val): return "N/A"
    return "< 0.001" if p_val < 0.001 else f"{p_val:.4f}"

def formatar_p_texto(p_val):
    if pd.isna(p_val): return "N/A"
    return "p < 0.001" if p_val < 0.001 else f"p = {p_val:.4f}"

def agrupar_sitios_fisicos(lista_motivos, margem_bp=10, footprint_alvo=12):
    if not lista_motivos:
        return []
    
    motivos_por_ft = {}
    for m in lista_motivos:
        ft = str(m.get("FT", "")).strip()
        if ft not in motivos_por_ft:
            motivos_por_ft[ft] = []
        motivos_por_ft[ft].append(m)
        
    sitios_agrupados = []
    
    for ft, motivos in motivos_por_ft.items():
        motivos_ordenados = sorted(motivos, key=lambda x: min(int(x.get('Pos_5p', 0)), int(x.get('Pos_3p', 0))))
        
        sitios_unicos = []
        for m in motivos_ordenados:
            p_min_raw = min(int(m.get('Pos_5p', 0)), int(m.get('Pos_3p', 0)))
            p_max_raw = max(int(m.get('Pos_5p', 0)), int(m.get('Pos_3p', 0)))
            
            centro = (p_min_raw + p_max_raw) / 2.0
            p_min = int(centro - (footprint_alvo / 2.0))
            p_max = int(centro + (footprint_alvo / 2.0))
            
            if not sitios_unicos:
                sitios_unicos.append({"inicio": p_min, "fim": p_max, "motivos": [m], "FT": ft})
            else:
                ultimo_sitio = sitios_unicos[-1]
                if p_min <= ultimo_sitio["fim"] + margem_bp:
                    ultimo_sitio["fim"] = max(ultimo_sitio["fim"], p_max)
                    ultimo_sitio["motivos"].append(m)
                else:
                    sitios_unicos.append({"inicio": p_min, "fim": p_max, "motivos": [m], "FT": ft})
        
        sitios_agrupados.extend(sitios_unicos)
        
    return sitios_agrupados

def obter_caminho_gff_local(pasta_especie="genomes/glabrata", fallback_root=False):
    """Procura automaticamente o caminho do ficheiro GFF na pasta da espécie (sem carregar tudo para RAM)."""
    pastas_busca = []
    if pasta_especie and os.path.isdir(pasta_especie):
        pastas_busca.append(pasta_especie)
    if fallback_root:
        pastas_busca.append(".")
        
    for pasta in pastas_busca:
        for ficheiro in sorted(os.listdir(pasta)):
            if ficheiro.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")):
                return os.path.join(pasta, ficheiro)
    return ""

def obter_bytes_gff_local(pasta_especie="genomes/glabrata", fallback_root=False):
    """Lê os bytes do ficheiro GFF local quando necessário para processamento global."""
    caminho = obter_caminho_gff_local(pasta_especie, fallback_root)
    if caminho and os.path.exists(caminho):
        with open(caminho, "rb") as f:
            return f.read()
    return b""

def resolver_caminho_fasta(file_uploader_obj=None, pasta_especie="genomes/glabrata", fallback_root=False):
    if file_uploader_obj is not None:
        nome_temp = "temp_user_fasta.gz" if file_uploader_obj.name.endswith(".gz") else "temp_user_fasta.fasta"
        with open(nome_temp, "wb") as f: f.write(file_uploader_obj.getvalue())
        return nome_temp
        
    pastas_busca = []
    if pasta_especie and os.path.isdir(pasta_especie):
        pastas_busca.append(pasta_especie)
    if fallback_root:
        pastas_busca.append(".")
        
    for pasta in pastas_busca:
        for ficheiro in sorted(os.listdir(pasta)):
            if ficheiro.endswith((".fasta", ".fa", ".fasta.gz", ".fa.gz")):
                return os.path.join(pasta, ficheiro)
            
    return ""

def exibir_botoes_exportacao(df, nome_ficheiro):
    st.markdown(tr("**Opções de Exportação:**", "**Export Options:**"))
    col1, col2, _ = st.columns([1, 1, 3])
    with col1:
        formato = st.selectbox(tr("Selecione o formato:", "Select format:"), options=["CSV", "XLSX"], label_visibility="collapsed", key=f"sel_{nome_ficheiro}")
    with col2:
        if formato == "CSV":
            dados = df.to_csv(index=False).encode('utf-8')
            mime_type = "text/csv"; extensao = "csv"
        else:
            try:
                buffer = io.BytesIO()
                with pd.ExcelWriter(buffer, engine='xlsxwriter') as writer:
                    df.to_excel(writer, index=False, sheet_name='Data' if st.session_state['lang'] == 'EN' else 'Dados')
                dados = buffer.getvalue()
                mime_type = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"; extensao = "xlsx"
            except Exception:
                st.error(tr("Erro: Executa 'pip install xlsxwriter' no terminal.", "Error: Run 'pip install xlsxwriter' in the terminal."))
                return 
        st.download_button(label=tr(f"📥 Exportar como {formato}", f"📥 Export as {formato}"), data=dados, file_name=f"{nome_ficheiro}.{extensao}", mime=mime_type, key=f"btn_{formato}_{nome_ficheiro}")

# ==============================================================================
# FUNÇÕES DE CACHE (PROCESSAMENTO GLOBAL)
# ==============================================================================
@st.cache_data(show_spinner=False, max_entries=2, ttl=600)
def extrair_matrizes_globais(caminho_gff, caminho_fasta, prom_len, tf_list, especie_nome):
    tf_patterns = {}
    for tf, consensus in tf_list:
        fwd_regex = seq_to_regex(consensus)
        rev_cons = str(Seq.Seq(expandir_consenso(consensus)).reverse_complement())
        rev_regex = seq_to_regex(rev_cons)
        if fwd_regex == rev_regex: regex_obj = re.compile(fwd_regex, re.IGNORECASE)
        else: regex_obj = re.compile(f"{fwd_regex}|{rev_regex}", re.IGNORECASE)
        tf_patterns[(tf, consensus)] = regex_obj

    def open_file_smart_local(filepath):
        with open(filepath, "rb") as test_f: magic_bytes = test_f.read(2)
        if magic_bytes == b"\x1f\x8b": return gzip.open(filepath, "rt", encoding="utf-8", errors="ignore")
        else: return open(filepath, "r", encoding="utf-8", errors="ignore")

    gene_coords = {}
    with open_file_smart_local(caminho_gff) as gff_fh:
        for line in gff_fh:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            if len(parts) < 9: continue
            chrom, source, feature_type, start, end, score, strand, phase, attr = parts

            if feature_type in ["gene", "CDS"]:
                id_match = re.search(r"(?:ID|Name)=([^;]+)", attr)
                if not id_match: continue
                gene_id = id_match.group(1)
                if gene_id in gene_coords: continue

                chrom_limpo = chrom.split("_")[0]
                start, end = int(start), int(end)
                if strand == "+": prom_start, prom_end = max(1, start - prom_len), start - 1
                else: prom_start, prom_end = end + 1, end + prom_len

                gene_coords[gene_id] = {
                    "Cromossoma": chrom_limpo, "Strand": strand, "Start": start, "End": end,
                    "Promotor_Start": prom_start, "Promotor_End": prom_end, "Tamanho_Promotor": (prom_end - prom_start) + 1,
                }

    gene_tf_counts = defaultdict(lambda: defaultdict(int))
    gene_consensus_counts = defaultdict(lambda: defaultdict(int))
    consensus_totals = defaultdict(int)
    genes_processados = []

    with open_file_smart_local(caminho_fasta) as f_handle:
        for record in SeqIO.parse(f_handle, "fasta"):
            gene_id = record.id; genes_processados.append(gene_id)
            promoter_seq = str(record.seq[:prom_len])
            motivos_encontrados = []

            for (tf, consensus), regex_obj in tf_patterns.items():
                for match in regex_obj.finditer(promoter_seq):
                    motivos_encontrados.append({"FT": tf, "Consenso": consensus, "Pos_5p": match.start(), "Pos_3p": match.end() - 1})
                    gene_consensus_counts[gene_id][f"{tf} ({consensus})"] += 1
                    consensus_totals[(tf, consensus)] += 1

            sitios_reais = agrupar_sitios_fisicos(motivos_encontrados, margem_bp=10, footprint_alvo=12)
            for sitio in sitios_reais: gene_tf_counts[gene_id][sitio["FT"]] += 1

    all_unique_tfs = sorted(list(set(tf for tf, _ in tf_list)))
    all_detailed_cols = [f"{tf} ({cons})" for tf, cons in tf_list]
    matriz_fts_rows, matriz_detalhada_rows = [], []

    for gene_id in sorted(genes_processados):
        coords = gene_coords.get(gene_id, {"Cromossoma": "N/A", "Strand": "N/A", "Start": "N/A", "End": "N/A", "Promotor_Start": "N/A", "Promotor_End": "N/A", "Tamanho_Promotor": prom_len})
        base_info = {"Gene_ID": gene_id, "Cromossoma": coords["Cromossoma"], "Start": coords["Start"], "End": coords["End"], "Promotor_Start": coords["Promotor_Start"], "Promotor_End": coords["Promotor_End"], "Strand": coords["Strand"], "Tamanho_Promotor": coords["Tamanho_Promotor"]}
        
        row_fts = base_info.copy()
        for tf in all_unique_tfs: row_fts[tf] = gene_tf_counts[gene_id][tf]
        matriz_fts_rows.append(row_fts)

        row_detalhada = base_info.copy()
        for col_name in all_detailed_cols: row_detalhada[col_name] = gene_consensus_counts[gene_id][col_name]
        matriz_detalhada_rows.append(row_detalhada)

    resumo_rows = [{"Fator de Transcrição": tf, "Consenso (IUPAC)": consensus, "Total de Binding Sites no Genoma": consensus_totals[(tf, consensus)]} for tf, consensus in tf_list]
    
    return pd.DataFrame(resumo_rows), pd.DataFrame(matriz_fts_rows), pd.DataFrame(matriz_detalhada_rows)

@st.cache_data(show_spinner=False, max_entries=2, ttl=600)
def executar_mutagenese_in_silico(vcf_bytes, caminho_gff, caminho_fasta, prom_len, tf_list, chrom_map, especie_nome):
    # 1. Preparar Regex dos TFs
    tf_patterns = {}
    for tf, consensus in tf_list:
        fwd_regex = seq_to_regex(consensus)
        rev_cons = str(Seq.Seq(expandir_consenso(consensus)).reverse_complement())
        rev_regex = seq_to_regex(rev_cons)
        if fwd_regex == rev_regex:
            regex_obj = re.compile(fwd_regex, re.IGNORECASE)
        else:
            regex_obj = re.compile(f"{fwd_regex}|{rev_regex}", re.IGNORECASE)
        tf_patterns[(tf, consensus)] = regex_obj

    def open_file_smart_local(filepath):
        with open(filepath, "rb") as test_f: magic_bytes = test_f.read(2)
        if magic_bytes == b"\x1f\x8b": return gzip.open(filepath, "rt", encoding="utf-8", errors="ignore")
        else: return open(filepath, "r", encoding="utf-8", errors="ignore")

    chrom_norm_cache = {}
    def get_chrom_norm(c_raw):
        if c_raw not in chrom_norm_cache:
            chrom_norm_cache[c_raw] = normalizar_chrom(c_raw, chrom_map)
        return chrom_norm_cache[c_raw]
        
    # 2. Processar GFF em streaming (sem carregar ficheiro inteiro na RAM)
    gene_coords = {}
    promoters_by_chrom = defaultdict(list)
    
    with open_file_smart_local(caminho_gff) as gff_fh:
        for line in gff_fh:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            if len(parts) < 9: continue
            
            chrom, source, feature_type, start, end, score, strand, phase, attr = parts
            
            if feature_type in ["gene", "CDS"]:
                id_match = re.search(r"(?:ID|Name)=([^;]+)", attr)
                if not id_match: continue
                gene_id = id_match.group(1)
                
                if gene_id in gene_coords: continue
                
                chrom_norm = get_chrom_norm(chrom)
                start, end = int(start), int(end)
                
                if strand == "+":
                    prom_start = max(1, start - prom_len)
                    prom_end = start - 1
                else:
                    prom_start = end + 1
                    prom_end = end + prom_len
                    
                info = {
                    "Gene_ID": gene_id,
                    "Cromossoma_Raw": chrom,
                    "Cromossoma_Norm": chrom_norm,
                    "Strand": strand,
                    "Start": start,
                    "End": end,
                    "Promotor_Start": min(prom_start, prom_end),
                    "Promotor_End": max(prom_start, prom_end)
                }
                
                gene_coords[gene_id] = info
                promoters_by_chrom[chrom_norm].append(info)

    # 3. Processar VCF para Haplótipos e FASTA WT (OTIMIZADO COM STREAMING)
    if vcf_bytes.startswith(b"\x1f\x8b"):
        vcf_stream = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(vcf_bytes)), encoding='utf-8', errors='ignore')
    else:
        vcf_stream = io.TextIOWrapper(io.BytesIO(vcf_bytes), encoding='utf-8', errors='ignore')

    vcf_variants_by_gene = defaultdict(list)
    amostras = []
    
    for line in vcf_stream:
        if line.startswith("##"): continue
        if line.startswith("#CHROM"):
            parts = line.strip().split("\t")
            if len(parts) > 9: amostras = parts[9:]
            continue
        if line.startswith("#"): continue
        
        parts = line.strip().split("\t")
        if len(parts) < 8: continue
        
        chrom_raw = parts[0]
        try:
            pos_vcf = int(parts[1])
        except ValueError:
            continue
            
        ref = parts[3]
        alts = parts[4].split(",")
        chrom_norm = get_chrom_norm(chrom_raw)
        
        promotores_candidatos = promoters_by_chrom.get(chrom_norm, [])
        if not promotores_candidatos: continue
        
        alt_isolates = defaultdict(list)
        if len(parts) > 9 and amostras:
            for i, am in enumerate(amostras):
                if 9 + i < len(parts):
                    gt = parts[9+i].split(":")[0].replace("|", "/")
                    for alt_idx in range(len(alts)):
                        if str(alt_idx+1) in gt.split("/"):
                            alt_isolates[alt_idx].append(am)
                            
        for p_info in promotores_candidatos:
            if p_info["Promotor_Start"] <= pos_vcf <= p_info["Promotor_End"]:
                for alt_idx, alt in enumerate(alts):
                    if alt == "*": continue
                    isos = alt_isolates[alt_idx]
                    if not isos: continue
                    vcf_variants_by_gene[p_info["Gene_ID"]].append({
                        "pos_vcf": pos_vcf, "ref": ref, "alt": alt, 
                        "strand": p_info["Strand"], "prom_start": p_info["Promotor_Start"], 
                        "prom_end": p_info["Promotor_End"], "gene_start": p_info["Start"],
                        "gene_end": p_info["End"], "chrom_raw": chrom_raw, "isolados": isos
                    })

    promoters_ref = {}
    all_gene_ids = []
    wt_promoter_totals = defaultdict(lambda: defaultdict(int))
    mut_promoter_totals = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))

    with open_file_smart_local(caminho_fasta) as f_handle:
        for record in SeqIO.parse(f_handle, "fasta"):
            gene_id = record.id
            all_gene_ids.append(gene_id)
            prom_seq = str(record.seq[:prom_len]).upper()
            if gene_id in vcf_variants_by_gene:
                promoters_ref[gene_id] = prom_seq
            
            motivos_wt = []
            for (tf, consensus), regex_obj in tf_patterns.items():
                for match in regex_obj.finditer(prom_seq):
                    motivos_wt.append({"FT": tf, "Pos_5p": match.start(), "Pos_3p": match.end() - 1})
            for s in agrupar_sitios_fisicos(motivos_wt, margem_bp=10, footprint_alvo=12):
                wt_promoter_totals[gene_id][s['FT']] += 1
                
            variants = vcf_variants_by_gene.get(gene_id, [])
            isos_in_gene = set()
            for v in variants: isos_in_gene.update(v["isolados"])
            
            for iso in isos_in_gene:
                iso_vars = [v for v in variants if iso in v["isolados"]]
                mut_seq = prom_seq
                vars_with_idx = []
                for v in iso_vars:
                    idx = v["pos_vcf"] - v["prom_start"] if v["strand"] == "+" else v["prom_end"] - v["pos_vcf"]
                    ref_allele = v["ref"] if v["strand"] == "+" else str(Seq.Seq(v["ref"]).reverse_complement())
                    alt_allele = v["alt"] if v["strand"] == "+" else str(Seq.Seq(v["alt"]).reverse_complement())
                    vars_with_idx.append((idx, ref_allele, alt_allele))
                
                vars_with_idx.sort(key=lambda x: x[0], reverse=True)
                for idx, ref_allele, alt_allele in vars_with_idx:
                    if mut_seq[idx:idx+len(ref_allele)] == ref_allele:
                        mut_seq = mut_seq[:idx] + alt_allele + mut_seq[idx+len(ref_allele):]
                        
                motivos_mut = []
                for (tf, consensus), regex_obj in tf_patterns.items():
                    for match in regex_obj.finditer(mut_seq):
                        motivos_mut.append({"FT": tf, "Pos_5p": match.start(), "Pos_3p": match.end() - 1})
                for s in agrupar_sitios_fisicos(motivos_mut, margem_bp=10, footprint_alvo=12):
                    mut_promoter_totals[gene_id][iso][s['FT']] += 1

    # 4. Avaliar Variantes Individuais (Janelas) vs Haplótipo Global
    resultados_variantes = []
    
    for gene_id, variants in vcf_variants_by_gene.items():
        prom_seq = promoters_ref.get(gene_id)
        if not prom_seq: continue
        
        unique_vars = {}
        for v in variants:
            k = (v["pos_vcf"], v["ref"], v["alt"])
            if k not in unique_vars:
                unique_vars[k] = v
                unique_vars[k]["all_isos"] = set(v["isolados"])
            else:
                unique_vars[k]["all_isos"].update(v["isolados"])
                
        for (pos_vcf, ref, alt), v in unique_vars.items():
            idx = v["pos_vcf"] - v["prom_start"] if v["strand"] == "+" else v["prom_end"] - v["pos_vcf"]
            pos_relativa = v["pos_vcf"] - v["gene_start"] if v["strand"] == "+" else v["gene_end"] - v["pos_vcf"]
            
            def calc_rel_pos(idx_val):
                if v["strand"] == "+":
                    return (v["prom_start"] + idx_val) - v["gene_start"] + 1
                else:
                    return v["gene_end"] - (v["prom_end"] - idx_val) + 1
                    
            ref_allele = v["ref"] if v["strand"] == "+" else str(Seq.Seq(v["ref"]).reverse_complement())
            alt_allele = v["alt"] if v["strand"] == "+" else str(Seq.Seq(v["alt"]).reverse_complement())
            
            window_start = max(0, idx - 30)
            window_end = min(len(prom_seq), idx + len(ref_allele) + 30)
            
            ref_window = prom_seq[window_start:window_end]
            mut_window = prom_seq[window_start:idx] + alt_allele + prom_seq[idx + len(ref_allele):window_end]
            
            motivos_ref = []
            for (tf, cons), regex_obj in tf_patterns.items():
                for match in regex_obj.finditer(ref_window):
                    motivos_ref.append({"FT": tf, "Pos_5p": window_start + match.start(), "Pos_3p": window_start + match.end() - 1})
            sitios_ref = agrupar_sitios_fisicos(motivos_ref, margem_bp=10, footprint_alvo=12)
            
            motivos_mut = []
            for (tf, cons), regex_obj in tf_patterns.items():
                for match in regex_obj.finditer(mut_window):
                    motivos_mut.append({"FT": tf, "Pos_5p": window_start + match.start(), "Pos_3p": window_start + match.end() - 1})
            sitios_mut = agrupar_sitios_fisicos(motivos_mut, margem_bp=10, footprint_alvo=12)
            
            tfs_in_window = set([s['FT'] for s in sitios_ref] + [s['FT'] for s in sitios_mut])
            
            for tf in tfs_in_window:
                s_ref_tf = [s for s in sitios_ref if s['FT'] == tf]
                s_mut_tf = [s for s in sitios_mut if s['FT'] == tf]
                
                count_ref = len(s_ref_tf)
                count_mut = len(s_mut_tf)
                
                if count_ref == count_mut: continue
                
                impacto = "🔴 PERDA DE FUNÇÃO" if count_ref > count_mut else "🟢 GANHO DE FUNÇÃO"
                dif = abs(count_ref - count_mut)
                
                s_target = s_ref_tf if impacto == "🔴 PERDA DE FUNÇÃO" else s_mut_tf
                s_str_list = []
                for s in s_target:
                    rel_5 = calc_rel_pos(s['inicio'])
                    rel_3 = calc_rel_pos(s['fim'])
                    s_str_list.append(f"[{min(rel_5, rel_3)} a {max(rel_5, rel_3)}]")
                consenso_afetado = "Site(s): " + " | ".join(s_str_list)
                
                tf_total_ref = wt_promoter_totals[gene_id][tf]
                
                isos_perda_total = []
                isos_ganho_novo = []
                isos_parcial = []
                
                for iso in v["all_isos"]:
                    tf_total_mut = mut_promoter_totals[gene_id][iso][tf]
                    if tf_total_ref > 0 and tf_total_mut == 0:
                        isos_perda_total.append(iso)
                    elif tf_total_ref == 0 and tf_total_mut > 0:
                        isos_ganho_novo.append(iso)
                    else:
                        isos_parcial.append(iso)
                        
                if impacto == "🔴 PERDA DE FUNÇÃO":
                    if isos_perda_total and not isos_parcial: status_exclusividade = "🚨 PERDA TOTAL"
                    elif isos_perda_total and isos_parcial: status_exclusividade = "📉 PERDA MISTA"
                    else: status_exclusividade = "📉 PERDA PARCIAL"
                else:
                    if isos_ganho_novo and not isos_parcial: status_exclusividade = "✨ GANHO DE NOVO"
                    elif isos_ganho_novo and isos_parcial: status_exclusividade = "📈 GANHO MISTO"
                    else: status_exclusividade = "📈 GANHO PARCIAL"
                    
                resultados_variantes.append({
                    "Gene_ID": gene_id,
                    "Fator de Transcrição": tf,
                    "Consenso Afetado": consenso_afetado,
                    "Impacto": impacto,
                    "Qtd_Sítios_Alterados": dif,
                    "TF_Total_Ref_Promotor": tf_total_ref,
                    "Status_Exclusividade": status_exclusividade,
                    "Cromossoma_VCF": v["chrom_raw"],
                    "Posição Absoluta": pos_vcf,
                    "Posição Relativa (TSS)": pos_relativa,
                    "REF": ref,
                    "ALT": alt,
                    "Isolados (Perda Total / De Novo)": ", ".join(sorted(isos_perda_total + isos_ganho_novo)) if (isos_perda_total or isos_ganho_novo) else "-",
                    "Isolados (Impacto Parcial)": ", ".join(sorted(isos_parcial)) if isos_parcial else "-",
                    "Todos Isolados Afetados": ", ".join(sorted(v["all_isos"]))
                })

    eventos_extremos = []
    clean_regulon = {}
    all_tfs = sorted(list(set([t for t, c in tf_list])))
    
    for gene_id in all_gene_ids:
        variants = vcf_variants_by_gene.get(gene_id, [])
        isos_in_gene = set()
        for v in variants: isos_in_gene.update(v["all_isos"])
        
        for tf in all_tfs:
            ref_count = wt_promoter_totals[gene_id][tf]
            
            mut_dict_for_tf = {}
            for iso in isos_in_gene:
                mut_count = mut_promoter_totals[gene_id][iso][tf]
                if mut_count != ref_count:
                    mut_dict_for_tf[iso] = mut_count
                    
                if ref_count > 0 and mut_count == 0:
                    eventos_extremos.append({
                        "Gene_ID": gene_id, "Fator de Transcrição": tf, "Isolado": iso,
                        "Tipo": "🚨 PERDA TOTAL", "Sítios_Ref": ref_count
                    })
                elif ref_count == 0 and mut_count > 0:
                    eventos_extremos.append({
                        "Gene_ID": gene_id, "Fator de Transcrição": tf, "Isolado": iso,
                        "Tipo": "✨ GANHO DE NOVO", "Sítios_Mut": mut_count
                    })
                    
            if ref_count > 0 or len(mut_dict_for_tf) > 0:
                if tf not in clean_regulon: clean_regulon[tf] = {}
                clean_regulon[tf][gene_id] = {"WT": ref_count, "Mutados": mut_dict_for_tf}

    df_impacto = pd.DataFrame(resultados_variantes).sort_values(by=["Impacto", "Gene_ID", "Fator de Transcrição"], ascending=[True, True, True]) if resultados_variantes else pd.DataFrame()
    df_extremos = pd.DataFrame(eventos_extremos) if eventos_extremos else pd.DataFrame(columns=["Gene_ID", "Fator de Transcrição", "Isolado", "Tipo", "Sítios_Ref", "Sítios_Mut"])
    del promoters_ref, vcf_variants_by_gene, wt_promoter_totals, mut_promoter_totals
    gc.collect()
    
    return df_impacto, df_extremos, clean_regulon, amostras

# ==============================================================================
# FUNÇÕES DE RENDERIZAÇÃO
# ==============================================================================
@st.fragment
def renderizar_painel_clinico(
    df_clinico_final, df_clinico_externo, df_matriz_atual, df_reg_atual,
    colunas_mutacoes, mapa_status_paciente, regiao_selecionada,
    coord_strand="N/A", limiar_mic_atual=32.0, antifungico_ref="mic50_fluconazole",
    antifungicos_ativos=None, variaveis_numericas_ativas=None, variaveis_categoricas_ativas=None,
    tf_list=None, info_match_meta=None, limiares_por_antifungico=None, especie_atual=""
):
    tf_list_atual = tf_list if tf_list is not None else TF_LIST
    antifungicos_ativos = antifungicos_ativos if antifungicos_ativos is not None else []
    variaveis_numericas_ativas = variaveis_numericas_ativas if variaveis_numericas_ativas is not None else []
    variaveis_categoricas_ativas = variaveis_categoricas_ativas if variaveis_categoricas_ativas is not None else VARIAVEIS_CATEGORICAS_PADRAO
    rotulo_af_ref = obter_rotulo_antifungico(antifungico_ref)
    limiares_map = dict(limiares_por_antifungico) if limiares_por_antifungico else {}
    for _af_c in antifungicos_ativos:
        if _af_c not in limiares_map:
            limiares_map[_af_c] = obter_limiar_padrao_especie(_af_c, especie_atual)

    col_diag = tr("Diagnóstico Clínico", "Clinical Diagnosis")
    col_iso = tr("Isolado Clínico", "Clinical Isolate")
    col_nr_mut = tr("Nr. de Mutações", "No. of Mutations")

    tab1, tab2, tab3 = st.tabs([
        tr("🔬 Inspeção por Amostra", "🔬 Sample Inspection"), 
        tr("📈 Predição Multi-FT", "📈 Multi-TF Prediction"), 
        tr("🧮 Matriz: Variações vs Diagnóstico", "🧮 Matrix: Variations vs Diagnosis")
    ])
    
    with tab1:
        st.subheader(tr("📋 Tabela Consolidada (Mutações Originais + Metadados)", "📋 Consolidated Table (Original Mutations + Metadata)"))
        if info_match_meta and df_clinico_externo is not None:
            n_match = info_match_meta.get("matched", 0)
            n_tot_vcf = info_match_meta.get("total_vcf", 0)
            afs_ficheiro = info_match_meta.get("antifungicos_ficheiro", antifungicos_ativos)
            if n_match == 0:
                ex_vcf = ", ".join(info_match_meta.get("exemplos_vcf", [])[:6])
                ex_meta = ", ".join(info_match_meta.get("exemplos_meta", [])[:6])
                st.warning(tr(
                    f"⚠️ **Nenhum isolado do VCF (`0/{n_tot_vcf}`) correspondeu aos IDs do ficheiro de metadados!** "
                    f"Por isso os campos aparecem como `N/A`.\n\n"
                    f"- **Exemplos de IDs no VCF:** `{ex_vcf}`\n"
                    f"- **Exemplos de IDs no Excel/CSV:** `{ex_meta}`\n"
                    f"- **Antifúngicos detetados no ficheiro ({len(afs_ficheiro)}):** `{', '.join(afs_ficheiro)}`\n\n"
                    f"💡 Garanta que a coluna `isolate` do ficheiro de metadados contém os mesmos identificadores dos isolados presentes no VCF.",
                    f"⚠️ **No VCF isolate (`0/{n_tot_vcf}`) matched the IDs in the metadata file!** "
                    f"That is why metadata fields show `N/A`.\n\n"
                    f"- **Sample IDs in VCF:** `{ex_vcf}`\n"
                    f"- **Sample IDs in Excel/CSV:** `{ex_meta}`\n"
                    f"- **Antifungals detected in file ({len(afs_ficheiro)}):** `{', '.join(afs_ficheiro)}`\n\n"
                    f"💡 Make sure the `isolate` column in your metadata file matches the isolate identifiers present in the VCF."
                ))
            elif n_match < n_tot_vcf:
                st.info(tr(
                    f"ℹ️ **{n_match} de {n_tot_vcf}** isolados do VCF correspondidos com o ficheiro de metadados | "
                    f"Antifúngicos com dados ({len(antifungicos_ativos)}/{len(afs_ficheiro)}): `{', '.join(antifungicos_ativos)}` | "
                    f"Critério R/S: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**",
                    f"ℹ️ **{n_match} of {n_tot_vcf}** VCF isolates matched with the metadata file | "
                    f"Antifungals with data ({len(antifungicos_ativos)}/{len(afs_ficheiro)}): `{', '.join(antifungicos_ativos)}` | "
                    f"R/S criterion: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**"
                ))
            else:
                st.success(tr(
                    f"✅ Todos os **{n_tot_vcf}** isolados do VCF correspondidos com os metadados | "
                    f"Antifúngicos ativos ({len(antifungicos_ativos)}): `{', '.join(antifungicos_ativos)}` | "
                    f"Critério R/S: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**",
                    f"✅ All **{n_tot_vcf}** VCF isolates matched with metadata | "
                    f"Active antifungals ({len(antifungicos_ativos)}): `{', '.join(antifungicos_ativos)}` | "
                    f"R/S criterion: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**"
                ))
        elif antifungicos_ativos:
            st.caption(tr(
                f"💊 Antifúngicos detetados ({len(antifungicos_ativos)}): `{', '.join(antifungicos_ativos)}` | Critério R/S ativo: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**",
                f"💊 Antifungals detected ({len(antifungicos_ativos)}): `{', '.join(antifungicos_ativos)}` | Active R/S criterion: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**"
            ))
        cols_ocultas = [c for c in df_clinico_final.columns if c.startswith("_num_")] + ["Valor_MIC_Numerico", "Idade_Numerica"]
        df_tab1_exibicao = df_clinico_final.copy().drop(columns=cols_ocultas, errors='ignore')
        st.dataframe(df_tab1_exibicao, use_container_width=True, hide_index=True)
        st.markdown("---")
        st.subheader(tr("📊 Estatísticas das Variáveis Fenotípicas e Antifúngicos (Descritivas & Inferenciais)", "📊 Phenotypic & Antifungal Variables Statistics (Descriptive & Inferential)"))
        
        if df_clinico_externo is not None:
            df_teste = df_clinico_final.copy()
            mask_res = df_teste[col_diag].str.contains("RESIST", na=False)
            mask_sus = df_teste[col_diag].str.contains("SUSC", na=False)

            # 0) CLASSIFICAÇÃO SIMULTÂNEA R/S DE TODOS OS ANTIFÚNGICOS & PERFIL MDR
            if antifungicos_ativos:
                linhas_rs_global = []
                dados_bar_rs = []
                for af_c in antifungicos_ativos:
                    col_num_af = f"_num_{af_c}"
                    if col_num_af not in df_teste.columns:
                        continue
                    vals_af = df_teste[col_num_af].dropna().values
                    if len(vals_af) == 0:
                        continue
                    lim_af = float(limiares_map.get(af_c, obter_limiar_padrao_especie(af_c, especie_atual)))
                    n_af = int(len(vals_af))
                    n_r_af = int(np.sum(vals_af >= lim_af))
                    n_s_af = n_af - n_r_af
                    pct_r_af = (n_r_af / n_af * 100.0) if n_af > 0 else 0.0
                    pct_s_af = 100.0 - pct_r_af
                    med_af = float(np.percentile(vals_af, 50))
                    p90_af = float(np.percentile(vals_af, 90))
                    vals_pos_af = vals_af[vals_af > 0]
                    gm_af_str = f"{float(np.exp(np.mean(np.log(vals_pos_af)))):.3f}" if len(vals_pos_af) > 0 else "-"

                    linhas_rs_global.append({
                        tr("Antifúngico", "Antifungal"): obter_nome_curto_antifungico(af_c),
                        tr("Coluna", "Column"): af_c,
                        tr("Classe", "Class"): obter_classe_variavel(af_c),
                        tr("Limiar R (≥ µg/mL)", "R Breakpoint (≥ µg/mL)"): f"{lim_af:g}",
                        "N": n_af,
                        tr("Resistentes n (%)", "Resistant n (%)"): f"{n_r_af} ({pct_r_af:.1f}%)",
                        tr("Suscetíveis n (%)", "Susceptible n (%)"): f"{n_s_af} ({pct_s_af:.1f}%)",
                        "MIC50 / MIC90": f"{med_af:g} / {p90_af:g}",
                        tr("Média Geom. (GM)", "Geom. Mean (GM)"): gm_af_str,
                    })
                    dados_bar_rs.append({
                        "Antifungal": obter_nome_curto_antifungico(af_c),
                        "Status": tr("Resistente (R)", "Resistant (R)"),
                        "Percent": pct_r_af,
                        "Count": n_r_af,
                        "Threshold": f"≥ {lim_af:g} µg/mL"
                    })
                    dados_bar_rs.append({
                        "Antifungal": obter_nome_curto_antifungico(af_c),
                        "Status": tr("Suscetível (S)", "Susceptible (S)"),
                        "Percent": pct_s_af,
                        "Count": n_s_af,
                        "Threshold": f"< {lim_af:g} µg/mL"
                    })

                if linhas_rs_global:
                    st.markdown(tr(
                        f"#### 1. Classificação Automática de Resistência (Todos os Antifúngicos & Perfil MDR — {especie_atual})",
                        f"#### 1. Automatic Resistance Classification (All Antifungals & MDR Profile — {especie_atual})"
                    ))
                    if "_num_n_classes_r" in df_teste.columns:
                        s_cls = df_teste["_num_n_classes_r"].dropna()
                        n_test_mdr = int(len(s_cls))
                        n_mdr = int((s_cls >= 2).sum())
                        n_mono = int((s_cls == 1).sum())
                        n_pan_s = int((s_cls == 0).sum())
                        km1, km2, km3, km4 = st.columns(4)
                        km1.metric(tr("🧪 Isolados c/ MIC", "🧪 Isolates w/ MIC"), f"{n_test_mdr}")
                        km2.metric(
                            tr("🚨 MDR (≥ 2 Classes)", "🚨 MDR (≥ 2 Classes)"),
                            f"{n_mdr}",
                            f"{(n_mdr / n_test_mdr * 100):.1f}%" if n_test_mdr > 0 else "0.0%",
                            delta_color="inverse"
                        )
                        km3.metric(
                            tr("🔴 Resistentes (1 Classe)", "🔴 Resistant (1 Class)"),
                            f"{n_mono}",
                            f"{(n_mono / n_test_mdr * 100):.1f}%" if n_test_mdr > 0 else "0.0%",
                            delta_color="off"
                        )
                        km4.metric(
                            tr("🟢 Pan-Suscetíveis", "🟢 Pan-Susceptible"),
                            f"{n_pan_s}",
                            f"{(n_pan_s / n_test_mdr * 100):.1f}%" if n_test_mdr > 0 else "0.0%",
                            delta_color="normal"
                        )

                    df_rs_global = pd.DataFrame(linhas_rs_global)
                    st.dataframe(df_rs_global, use_container_width=True, hide_index=True)

                    with st.expander(tr("📊 Gráfico: Taxa de Resistência (%) em Todos os Antifúngicos", "📊 Chart: Resistance Rate (%) Across All Antifungals"), expanded=True):
                        df_bar_rs = pd.DataFrame(dados_bar_rs)
                        lbl_r = tr("Resistente (R)", "Resistant (R)")
                        lbl_s = tr("Suscetível (S)", "Susceptible (S)")
                        fig_rs_all = px.bar(
                            df_bar_rs, x="Percent", y="Antifungal", color="Status", orientation="h",
                            barmode="stack",
                            color_discrete_map={lbl_r: "#e11d48", lbl_s: "#10b981"},
                            hover_data={"Count": True, "Threshold": True, "Percent": ":.1f"},
                            title=tr("Perfil Global de Suscetibilidade (R vs. S) por Antifúngico", "Global Susceptibility Profile (R vs. S) by Antifungal")
                        )
                        fig_rs_all.update_layout(
                            height=max(320, 32 * len(linhas_rs_global) + 120),
                            plot_bgcolor="white", paper_bgcolor="white",
                            xaxis=dict(title="%", range=[0, 100]),
                            yaxis=dict(title="", autorange="reversed"),
                            legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1, title="")
                        )
                        st.plotly_chart(fig_rs_all, use_container_width=True, config=config_plotly_export, key=f"plot_rs_all_{regiao_selecionada}")

                    exibir_botoes_exportacao(df_rs_global, f"resumo_resistencia_todos_antifungicos_{regiao_selecionada.replace(' ', '_')}")
                    st.markdown("---")

            # A) ESTATÍSTICAS DE TODOS OS ANTIFÚNGICOS & VARIÁVEIS QUANTITATIVAS
            st.markdown(tr(
                f"#### 2. Estatísticas Quantitativas Detalhadas (Global & Comparação R vs. S por {rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL)",
                f"#### 2. Detailed Quantitative Statistics (Overall & R vs. S Comparison by {rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL)"
            ))
            linhas_stats_num = []
            cols_num_validas_corr = {}
            dados_boxplot_af = []

            for var_key in variaveis_numericas_ativas:
                col_num = f"_num_{var_key}"
                if col_num not in df_teste.columns:
                    continue
                vals_all = df_teste[col_num].dropna().values
                if len(vals_all) == 0:
                    continue

                is_antifungico = var_key in antifungicos_ativos
                cols_num_validas_corr[var_key] = df_teste[col_num]
                vals_res = df_teste.loc[mask_res, col_num].dropna().values
                vals_sus = df_teste.loc[mask_sus, col_num].dropna().values

                q1, med, q3 = np.percentile(vals_all, [25, 50, 75])
                mean_all = float(np.mean(vals_all))
                sd_all = float(np.std(vals_all, ddof=1)) if len(vals_all) > 1 else 0.0

                # Média Geométrica (padrão em testes de suscetibilidade antifúngica)
                vals_pos = vals_all[vals_all > 0]
                if is_antifungico and len(vals_pos) > 0:
                    gm_str = f"{float(np.exp(np.mean(np.log(vals_pos)))):.3f}"
                else:
                    gm_str = "-"

                # MIC50 / MIC90 da coorte (percentis 50 e 90 dos MICs)
                if is_antifungico:
                    p90 = float(np.percentile(vals_all, 90))
                    mic_dist_str = f"{med:g} / {p90:g}"
                    for v_af, diag_af in zip(df_teste[col_num], df_teste[col_diag]):
                        if pd.notna(v_af) and v_af > 0:
                            dados_boxplot_af.append({
                                "Antifungal": var_key,
                                "MIC (µg/mL)": float(v_af),
                                "Log2(MIC)": float(np.log2(v_af)),
                                "Diagnosis": diag_af
                            })
                else:
                    mic_dist_str = "-"

                mean_res_str = f"{np.mean(vals_res):.3f} ± {np.std(vals_res, ddof=1) if len(vals_res)>1 else 0.0:.3f} (n={len(vals_res)})" if len(vals_res) > 0 else "N/A"
                mean_sus_str = f"{np.mean(vals_sus):.3f} ± {np.std(vals_sus, ddof=1) if len(vals_sus)>1 else 0.0:.3f} (n={len(vals_sus)})" if len(vals_sus) > 0 else "N/A"

                teste_usado = "N/A"
                p_str = "N/A"
                sig_str = "-"
                if len(vals_res) > 1 and len(vals_sus) > 1:
                    try:
                        _, p_lev = levene(vals_res, vals_sus)
                        if pd.notna(p_lev) and p_lev >= 0.05:
                            teste_usado = tr("Teste t de Student", "Student's t-Test")
                            _, p_val = ttest_ind(vals_res, vals_sus, equal_var=True)
                        else:
                            teste_usado = tr("Teste U de Mann-Whitney", "Mann-Whitney U Test")
                            _, p_val = mannwhitneyu(vals_res, vals_sus, alternative='two-sided')
                        p_str = formatar_p_value(p_val)
                        if pd.notna(p_val):
                            sig_str = "✅ Sig. (p < 0.05)" if p_val < 0.05 else tr("Não sig.", "Not sig.")
                    except Exception:
                        pass

                # Correlação de Spearman com o Nr. de Mutações no promotor
                rho_mut_str = "N/A"
                if col_nr_mut in df_teste.columns:
                    df_pair = df_teste[[col_num, col_nr_mut]].dropna()
                    if len(df_pair) >= 3 and df_pair[col_num].nunique() > 1 and df_pair[col_nr_mut].nunique() > 1:
                        try:
                            rho_m, p_m = spearmanr(df_pair[col_num], df_pair[col_nr_mut])
                            if pd.notna(rho_m) and pd.notna(p_m):
                                rho_mut_str = f"ρ={rho_m:.2f} ({formatar_p_texto(p_m)})"
                        except Exception:
                            pass

                linhas_stats_num.append({
                    tr("Variável", "Variable"): var_key,
                    tr("Classe", "Class"): obter_classe_variavel(var_key),
                    "N": int(len(vals_all)),
                    tr("Média ± DP", "Mean ± SD"): f"{mean_all:.3f} ± {sd_all:.3f}",
                    tr("Média Geom. (GM)", "Geom. Mean (GM)"): gm_str,
                    tr("Mediana (IQR)", "Median (IQR)"): f"{med:.3f} ({q1:.3f}–{q3:.3f})",
                    "MIC50 / MIC90": mic_dist_str,
                    "Min – Max": f"{np.min(vals_all):.3f} – {np.max(vals_all):.3f}",
                    tr("Resistentes (Média ± DP)", "Resistant (Mean ± SD)"): mean_res_str,
                    tr("Suscetíveis (Média ± DP)", "Susceptible (Mean ± SD)"): mean_sus_str,
                    tr("Teste (R vs S)", "Test (R vs S)"): teste_usado,
                    "p-value": p_str,
                    tr("Resultado", "Result"): sig_str,
                    tr("Corr. vs Mutações", "Corr. vs Mutations"): rho_mut_str,
                })

            if linhas_stats_num:
                df_stats_num = pd.DataFrame(linhas_stats_num)
                st.dataframe(df_stats_num, use_container_width=True, hide_index=True)
                exibir_botoes_exportacao(df_stats_num, f"estatisticas_antifungicos_quantitativas_{regiao_selecionada.replace(' ', '_')}")

                # Boxplot comparativo dos perfis de MIC (escala log2)
                if dados_boxplot_af:
                    with st.expander(tr("💊 Distribuição dos MICs por Antifúngico (Boxplot escala Log2)", "💊 MIC Distribution Across Antifungals (Log2 Scale Boxplot)"), expanded=False):
                        df_box_af = pd.DataFrame(dados_boxplot_af)
                        fig_box = px.box(
                            df_box_af, x="Antifungal", y="Log2(MIC)", color="Antifungal", points="all",
                            hover_data=["MIC (µg/mL)", "Diagnosis"],
                            title=tr("Distribuição dos Valores de MIC (Log2 µg/mL) dos Antifúngicos da Coorte", "MIC Distribution (Log2 µg/mL) Across Cohort Antifungals")
                        )
                        fig_box.update_layout(
                            height=460, showlegend=False, plot_bgcolor="white", paper_bgcolor="white",
                            xaxis_tickangle=-35,
                            xaxis_title=tr("Antifúngico", "Antifungal"),
                            yaxis_title="Log2(MIC µg/mL)"
                        )
                        st.plotly_chart(fig_box, use_container_width=True, config=config_plotly_export, key=f"plot_box_af_{regiao_selecionada}")

                # Matriz de Correlação de Spearman entre todas as variáveis quantitativas e antifúngicos
                if len(cols_num_validas_corr) >= 2:
                    df_corr_input = pd.DataFrame(cols_num_validas_corr).dropna(how='all')
                    cols_var_ok = [c for c in df_corr_input.columns if df_corr_input[c].dropna().nunique() > 1 and df_corr_input[c].notna().sum() >= 3]
                    if len(cols_var_ok) >= 2:
                        with st.expander(tr("🔗 Matriz de Correlação de Spearman (Resistência Cruzada & Fenótipos)", "🔗 Spearman Correlation Matrix (Cross-Resistance & Phenotypes)"), expanded=False):
                            corr_mat = df_corr_input[cols_var_ok].corr(method="spearman")
                            fig_corr = px.imshow(
                                corr_mat, text_auto=".2f", aspect="auto", zmin=-1, zmax=1,
                                color_continuous_scale="RdBu_r",
                                title=tr("Correlação de Spearman (ρ) entre Antifúngicos e Variáveis Fenotípicas", "Spearman Correlation (ρ) Between Antifungals and Phenotypic Variables")
                            )
                            fig_corr.update_layout(height=max(440, 35 * len(cols_var_ok)), plot_bgcolor="white", paper_bgcolor="white")
                            st.plotly_chart(fig_corr, use_container_width=True, config=config_plotly_export, key=f"plot_corr_{regiao_selecionada}")
            else:
                st.info(tr("ℹ️ Não foram encontrados valores numéricos válidos nas variáveis fenotípicas e antifúngicos.", "ℹ️ No valid numeric values found in the phenotypic and antifungal variables."))

            st.markdown("---")

            # B) ESTATÍSTICAS DAS VARIÁVEIS CATEGÓRICAS
            st.markdown(tr("#### 3. Variáveis Categóricas (Frequências & Associação com Resistência)", "#### 3. Categorical Variables (Frequencies & Association with Resistance)"))
            cat_disponiveis = [c for c in variaveis_categoricas_ativas if c in df_teste.columns and df_teste[c].astype(str).replace("N/A", np.nan).dropna().nunique() > 0]
            if cat_disponiveis:
                cat_tabs = st.tabs([f"🏷️ {c}" for c in cat_disponiveis])
                for c_idx, cat_col in enumerate(cat_disponiveis):
                    with cat_tabs[c_idx]:
                        serie_cat = df_teste[cat_col].fillna("N/A").astype(str).str.strip().replace("", "N/A")
                        df_tmp_cat = pd.DataFrame({cat_col: serie_cat, "_is_res": mask_res, "_is_sus": mask_sus})
                        resumo_cat = []
                        total_n_cat = len(df_tmp_cat)
                        cont_rows = []
                        for val_cat, grp in df_tmp_cat.groupby(cat_col):
                            n_tot = len(grp)
                            n_r = int(grp["_is_res"].sum())
                            n_s = int(grp["_is_sus"].sum())
                            resumo_cat.append({
                                cat_col: val_cat,
                                tr("Total (n)", "Total (n)"): n_tot,
                                "%": f"{(n_tot / total_n_cat * 100):.1f}%" if total_n_cat > 0 else "0.0%",
                                tr("Resistentes (R)", "Resistant (R)"): n_r,
                                tr("Suscetíveis (S)", "Susceptible (S)"): n_s,
                                tr("% Resistentes", "% Resistant"): f"{(n_r / n_tot * 100):.1f}%" if n_tot > 0 else "0.0%"
                            })
                            if val_cat != "N/A" and (n_r + n_s) > 0:
                                cont_rows.append([n_r, n_s])
                        df_resumo_cat = pd.DataFrame(resumo_cat).sort_values(by=tr("Total (n)", "Total (n)"), ascending=False)
                        st.dataframe(df_resumo_cat, use_container_width=True, hide_index=True)

                        if len(cont_rows) >= 2:
                            cont_arr = np.array(cont_rows)
                            if cont_arr[:, 0].sum() > 0 and cont_arr[:, 1].sum() > 0:
                                try:
                                    if cont_arr.shape == (2, 2):
                                        _, p_cat = fisher_exact(cont_arr)
                                        nome_t_cat = tr("Teste Exato de Fisher", "Fisher's Exact Test")
                                    else:
                                        _, p_cat, _, _ = chi2_contingency(cont_arr)
                                        nome_t_cat = tr("Teste Qui-Quadrado de Pearson", "Pearson's Chi-Square Test")
                                    if p_cat < 0.05:
                                        st.success(tr(f"✅ Associação significativa entre `{cat_col}` e Resistência ({nome_t_cat}: {formatar_p_texto(p_cat)})", f"✅ Significant association between `{cat_col}` and Resistance ({nome_t_cat}: {formatar_p_texto(p_cat)})"))
                                    else:
                                        st.info(tr(f"ℹ️ Sem associação estatística significativa entre `{cat_col}` e Resistência ({nome_t_cat}: {formatar_p_texto(p_cat)})", f"ℹ️ No statistically significant association between `{cat_col}` and Resistance ({nome_t_cat}: {formatar_p_texto(p_cat)})"))
                                except Exception:
                                    pass
            else:
                st.info(tr("ℹ️ Sem dados categóricos preenchidos (`species`, `source`, `gender`, `caixa`, `clade`).", "ℹ️ No categorical data filled (`species`, `source`, `gender`, `caixa`, `clade`)."))
        else:
            st.info(tr("💡 Carregue o 'Ficheiro de Metadados' (.xlsx / .csv) na barra lateral para ver as estatísticas completas de todos os antifúngicos e variáveis fenotípicas.", "💡 Upload the 'Metadata File' (.xlsx / .csv) in the sidebar to view complete statistics for all antifungals and phenotypic variables."))

        st.markdown("---")
        exibir_botoes_exportacao(df_tab1_exibicao, f"tabela_consolidada_{regiao_selecionada.replace(' ', '_')}")
            
    with tab2:
        col_efeito = next((c for c in df_reg_atual.columns if c in ["Efeito", "Consequencia", "Potencial Regulatório / Efeito Predito"]), None)
        if col_efeito is not None and not df_reg_atual.empty and not df_matriz_atual.empty:
            mapa_nr_mutacoes = dict(zip(df_clinico_final[col_iso], df_clinico_final[col_nr_mut])) if col_nr_mut in df_clinico_final.columns else {}
            mapa_multi_ft = {}
            for _, row_reg in df_reg_atual.iterrows():
                col_nome = row_reg.get('Nome_Coluna')
                if not col_nome: continue
                mut_ex = str(row_reg.get('Mutacao_Exata', ''))
                ref_al = mut_ex.split("->")[0] if "->" in mut_ex else None
                efeito = str(row_reg.get(col_efeito, 'Sem informação'))
                if col_nome not in mapa_multi_ft: mapa_multi_ft[col_nome] = {'ref': ref_al, 'impactos': []}
                mapa_multi_ft[col_nome]['impactos'].append({'efeito': efeito, 'mut_exata': mut_ex})
            
            dados_matriz_tfs = []
            
            lista_tfs_alvo = sorted(list(set(tf for tf, _ in tf_list_atual)))
            colunas_mut = [c for c in df_matriz_atual.columns if c != 'Pacientes']
            
            mapa_consensos_colunas = {}
            for tf in lista_tfs_alvo:
                primeiro_consenso = next((c for t, c in tf_list_atual if t == tf), "")
                mapa_consensos_colunas[tf] = f"{tf} [{primeiro_consenso}...]"
            
            for _, row_iso in df_matriz_atual.iterrows():
                isolado = str(row_iso['Pacientes']).strip()
                status = mapa_status_paciente.get(isolado, "N/A")
                status_f = tr("🔴 RESISTENTE", "🔴 RESISTANT") if status == "RESISTENTE" else (tr("🟢 SUSCETÍVEL", "🟢 SUSCEPTIBLE") if status == "SUSCETÍVEL" else status)
                nr_mut = mapa_nr_mutacoes.get(isolado, 0)
                linha_matriz_tf = {"Isolado": isolado, col_nr_mut: nr_mut, tr("Diagnóstico", "Diagnosis"): status_f}
                impactos_acumulados = {tf_k: set() for tf_k in lista_tfs_alvo}
                
                for col in colunas_mut:
                    if col in mapa_multi_ft:
                        gt = str(row_iso[col]).strip()
                        if gt not in ["./.", ".", "N/A", "", "WT"] and not gt.startswith("0/0"):
                            for imp in mapa_multi_ft[col]['impactos']:
                                ef_str = str(imp['efeito'])
                                for frag in [f.strip() for f in ef_str.split("||")]:
                                    for tf_k in lista_tfs_alvo:
                                        tf_base = re.sub(r'[pP]$', '', tf_k)
                                        if f"[{tf_k}]" in frag or f"[{tf_base}]" in frag or frag.startswith(f"{tf_k}:") or frag.startswith(f"{tf_base}:") or f" {tf_k} " in frag or f" {tf_base} " in frag:
                                            if any(w in frag for w in ["Perda", "Abolição", "Abolicao", "Loss"]): impacts_add = tr("🔴 Abolição", "🔴 Abolition")
                                            elif any(w in frag for w in ["Ganho", "De Novo", "Gain"]): impacts_add = tr("🟢 Ganho de Sítio", "🟢 Gain of Site")
                                            elif any(w in frag for w in ["Aumento", "Indução", "Increase"]): impacts_add = tr("🟡 Aumento", "🟡 Increase")
                                            elif any(w in frag for w in ["Diminuição", "Redução", "Reduction"]): impacts_add = tr("🟠 Redução", "🟠 Reduction")
                                            elif any(w in frag for w in ["Modulação", "Modulacao", "Modulation"]): impacts_add = tr("🔵 Modulação", "🔵 Modulation")
                                            else: impacts_add = tr("🟣 Alterado", "🟣 Altered")
                                            impactos_acumulados[tf_k].add(impacts_add)
                
                for tf_k in lista_tfs_alvo:
                    col_nome_consenso = mapa_consensos_colunas[tf_k]
                    imps = sorted(list(impactos_acumulados[tf_k]))
                    if not imps: linha_matriz_tf[col_nome_consenso] = "⚪ WT"
                    elif len(imps) == 1: linha_matriz_tf[col_nome_consenso] = imps[0]
                    else: linha_matriz_tf[col_nome_consenso] = " + ".join(imps)
                dados_matriz_tfs.append(linha_matriz_tf)
            
            st.markdown(tr("#### 🏁 Matriz Compacta de Impacto Regulatório", "#### 🏁 Compact Matrix of Regulatory Impact"))
            df_matriz_tfs_exibicao = pd.DataFrame(dados_matriz_tfs)
            
            col_iso_view = "Isolado"
            col_diag_view = tr("Diagnóstico", "Diagnosis")
            
            cfg_colunas = {
                col_iso_view: st.column_config.TextColumn(col_iso_view, pinned=True, width="small"),
                col_nr_mut: st.column_config.NumberColumn(col_nr_mut, width="small"),
                col_diag_view: st.column_config.TextColumn(col_diag_view, width="small")
            }
            for tf_k, col_consenso in mapa_consensos_colunas.items():
                cfg_colunas[col_consenso] = st.column_config.TextColumn(label=col_consenso, width="medium")
            st.dataframe(df_matriz_tfs_exibicao, use_container_width=True, hide_index=True, column_config=cfg_colunas)
            exibir_botoes_exportacao(df_matriz_tfs_exibicao, f"matriz_tfs_{regiao_selecionada.replace(' ', '_')}")
        else:
            st.warning(tr("Não existem dados regulatórios disponíveis para esta região.", "No regulatory data available for this region."))

    with tab3:
        st.subheader(tr("🧮 Matriz: Análise Estatística de Associação (Mutação vs Resistência)", "🧮 Matrix: Statistical Association Analysis (Mutation vs Resistance)"))
        st.markdown(tr(
            "ℹ️ **Nota Metodológica:** A significância estatística da associação entre o genótipo (Presença/Ausência da Variante) e o fenótipo (Resistente/Suscetível) é calculada através do **Teste Exato de Fisher** (quando frequências esperadas < 5 ou n < 20) ou do **Teste Qui-Quadrado de Pearson**.",
            "ℹ️ **Methodological Note:** The statistical significance of the association between genotype (Presence/Absence of Variant) and phenotype (Resistant/Susceptible) is calculated via the **Fisher's Exact Test** (when expected frequencies < 5 or n < 20) or **Pearson's Chi-Square Test**."
        ))

        if not df_clinico_final.empty and not df_matriz_atual.empty:
            mapa_info_var = {}
            if not df_reg_atual.empty:
                for _, r_reg in df_reg_atual.iterrows():
                    col_k = r_reg.get('Nome_Coluna')
                    if col_k:
                        mut_ex = str(r_reg.get('Mutacao_Exata', col_k)).strip()
                        pos_abs = r_reg.get('Posição Absoluta', '')
                        pos_rel_val = r_reg.get('Posição Relativa (TSS)', '')
                        try:
                            pos_num = int(float(pos_rel_val))
                            pos_str = f"Rel {pos_num} bp"
                        except (ValueError, TypeError):
                            pos_num = 0
                            pos_str = f"Pos {pos_abs}" if pos_abs != '' else str(col_k)
                        
                        if "->" in mut_ex:
                            var_ref_alt = mut_ex
                        else:
                            var_ref_alt = str(col_k)
                        
                        var_id = f"Pos {pos_abs} ({pos_str})" if pos_abs != '' else f"{col_k} ({pos_str})"
                        
                        rotulo_limpo = f"{pos_num} ({var_ref_alt})" if "->" in var_ref_alt else f"{pos_num}"
                        
                        mapa_info_var[col_k] = {
                            "identificador": var_id,
                            "rotulo_poster": rotulo_limpo,
                            "pos_num": pos_num,
                            "ref_alt": var_ref_alt
                        }
            
            colunas_mut = [c for c in df_matriz_atual.columns if c != 'Pacientes']

            # ==================================================================
            # PAINEL PAN-ANTIFÚNGICO (TODAS AS VARIANTES × TODOS OS ANTIFÚNGICOS)
            # ==================================================================
            afs_testaveis_t3 = [
                af_c for af_c in antifungicos_ativos
                if f"_num_{af_c}" in df_clinico_final.columns and df_clinico_final[f"_num_{af_c}"].notna().sum() >= 2
            ]
            if afs_testaveis_t3 and colunas_mut:
                with st.expander(
                    tr(
                        f"🌐 Matriz Pan-Antifúngica: Variantes × Todos os Antifúngicos ({len(colunas_mut)} variantes × {len(afs_testaveis_t3)} fármacos)",
                        f"🌐 Pan-Antifungal Matrix: Variants × All Antifungals ({len(colunas_mut)} variants × {len(afs_testaveis_t3)} drugs)"
                    ),
                    expanded=True
                ):
                    st.caption(tr(
                        f"Avalia automaticamente cada variante contra a resistência (R vs. S) de **todos os antifúngicos presentes**, aplicando os respetivos limiares de **{especie_atual}** em simultâneo — sem precisar de trocar fármaco a fármaco.",
                        f"Automatically tests each variant against resistance (R vs. S) for **all present antifungals**, applying **{especie_atual}** breakpoints simultaneously — no need to switch drugs one by one."
                    ))
                    linhas_pan_assoc = []
                    hm_z = []
                    hm_text = []
                    hm_hover = []
                    hm_y_labels = []
                    hm_x_labels = [obter_nome_curto_antifungico(af_c) for af_c in afs_testaveis_t3]

                    mascaras_af_t3 = {}
                    for af_c in afs_testaveis_t3:
                        s_mic = df_clinico_final[f"_num_{af_c}"]
                        lim_af = float(limiares_map.get(af_c, obter_limiar_padrao_especie(af_c, especie_atual)))
                        mascaras_af_t3[af_c] = (s_mic.notna() & (s_mic >= lim_af), s_mic.notna() & (s_mic < lim_af), lim_af)

                    cols_mut_ord = sorted(
                        colunas_mut,
                        key=lambda c_m: mapa_info_var.get(c_m, {}).get("pos_num", 0)
                    )

                    for col_mut in cols_mut_ord:
                        info_var = mapa_info_var.get(col_mut, {"identificador": str(col_mut), "rotulo_poster": str(col_mut), "pos_num": 0, "ref_alt": str(col_mut)})
                        gts_var = df_clinico_final[col_mut].astype(str).str.strip()
                        mask_mut = ~gts_var.isin(["./.", ".", "N/A", "", "WT"]) & ~gts_var.str.startswith("0/0")
                        mask_wt = ~mask_mut

                        hm_y_labels.append(info_var["rotulo_poster"])
                        row_z, row_txt, row_hov = [], [], []

                        for af_c in afs_testaveis_t3:
                            m_r, m_s, lim_af = mascaras_af_t3[af_c]
                            rm = int((mask_mut & m_r).sum())
                            sm = int((mask_mut & m_s).sum())
                            rw = int((mask_wt & m_r).sum())
                            sw = int((mask_wt & m_s).sum())

                            st_res = calcular_associacao_2x2(rm, sm, rw, sw)
                            p_raw = st_res["p_raw"]
                            phi_v = st_res["phi_val"]

                            if pd.notna(p_raw):
                                score_signed = (-np.log10(max(p_raw, 1e-10))) * (1.0 if phi_v >= 0 else -1.0)
                                txt_cel = f"{st_res['sig_estrelas']}" if st_res["sig_estrelas"] else f"{p_raw:.2f}"
                            else:
                                score_signed = 0.0
                                txt_cel = "-"

                            row_z.append(score_signed)
                            row_txt.append(txt_cel)
                            af_nome_c = obter_nome_curto_antifungico(af_c)
                            row_hov.append(
                                f"<b>{info_var['identificador']}</b> × <b>{af_nome_c}</b><br>"
                                f"Breakpoint: ≥ {lim_af:g} µg/mL<br>"
                                f"Mut (R/S): {rm} / {sm} | WT (R/S): {rw} / {sw}<br>"
                                f"p-value: {st_res['p_str']}<br>"
                                f"OR: {st_res['or_str']} | Phi: {st_res['phi_str']}"
                            )

                            linhas_pan_assoc.append({
                                tr("Variante", "Variant"): info_var["identificador"],
                                tr("Variação", "Variation"): info_var["ref_alt"],
                                tr("Antifúngico", "Antifungal"): af_nome_c,
                                tr("Classe", "Class"): obter_classe_variavel(af_c),
                                tr("Limiar (≥ µg/mL)", "Cutoff (≥ µg/mL)"): f"{lim_af:g}",
                                "Mut R": rm,
                                "Mut S": sm,
                                "WT R": rw,
                                "WT S": sw,
                                tr("Odds Ratio (IC 95%)", "Odds Ratio (95% CI)"): st_res["or_str"],
                                "Phi (Φ)": st_res["phi_str"],
                                tr("Teste", "Test"): st_res["teste"],
                                "p-value": st_res["p_str"],
                                "_p_raw": p_raw if pd.notna(p_raw) else 1.0,
                                "_sig": bool(pd.notna(p_raw) and p_raw < 0.05),
                            })

                        hm_z.append(row_z)
                        hm_text.append(row_txt)
                        hm_hover.append(row_hov)

                    df_pan_assoc = pd.DataFrame(linhas_pan_assoc).sort_values(by=["_p_raw", "Mut R"], ascending=[True, False]).reset_index(drop=True)
                    n_testes_validos = int((df_pan_assoc[tr("Teste", "Test")] != "N/A").sum())
                    n_hits_sig = int(df_pan_assoc["_sig"].sum())

                    kp1, kp2, kp3 = st.columns(3)
                    kp1.metric(tr("🧪 Combinações Avaliadas", "🧪 Combinations Tested"), f"{n_testes_validos}")
                    kp2.metric(
                        tr("⭐ Associações Significativas (p < 0.05)", "⭐ Significant Hits (p < 0.05)"),
                        f"{n_hits_sig}",
                        delta_color="normal"
                    )
                    if n_testes_validos > 0:
                        top_row = df_pan_assoc.iloc[0]
                        kp3.metric(
                            tr("🏆 Associação Mais Forte", "🏆 Strongest Association"),
                            f"{top_row[tr('Antifúngico', 'Antifungal')]}",
                            f"{top_row[tr('Variante', 'Variant')]} ({top_row['p-value']})"
                        )
                    else:
                        kp3.metric(tr("🏆 Associação Mais Forte", "🏆 Strongest Association"), "N/A")

                    max_hm_vars = min(len(hm_y_labels), 35)
                    fig_hm_pan = go.Figure(data=go.Heatmap(
                        z=hm_z[:max_hm_vars],
                        x=hm_x_labels,
                        y=hm_y_labels[:max_hm_vars],
                        text=hm_text[:max_hm_vars],
                        texttemplate="%{text}",
                        hovertext=hm_hover[:max_hm_vars],
                        hovertemplate="%{hovertext}<extra></extra>",
                        colorscale="RdBu_r",
                        zmid=0,
                        zmin=-3.5,
                        zmax=3.5,
                        colorbar=dict(title=tr("Sinal × -log10(p)", "Sign × -log10(p)"))
                    ))
                    fig_hm_pan.update_layout(
                        title=tr(
                            "Mapa de Calor: Variantes Promotoras × Todos os Antifúngicos (Vermelho = R, Azul = S; * p<0.05, ** p<0.01, *** p<0.001)",
                            "Heatmap: Promoter Variants × All Antifungals (Red = R, Blue = S; * p<0.05, ** p<0.01, *** p<0.001)"
                        ),
                        height=max(380, 26 * max_hm_vars + 160),
                        plot_bgcolor="white", paper_bgcolor="white",
                        xaxis=dict(tickangle=-35, side="bottom"),
                        yaxis=dict(autorange="reversed")
                    )
                    st.plotly_chart(fig_hm_pan, use_container_width=True, config=config_plotly_export, key=f"plot_hm_pan_{regiao_selecionada}")

                    apenas_sig = st.checkbox(
                        tr("🔎 Mostrar apenas associações significativas (p < 0.05)", "🔎 Show only significant associations (p < 0.05)"),
                        value=False,
                        key=f"chk_pan_sig_{regiao_selecionada}"
                    )
                    df_pan_show = df_pan_assoc[df_pan_assoc["_sig"]].copy() if apenas_sig else df_pan_assoc.copy()
                    df_pan_show = df_pan_show.drop(columns=["_p_raw", "_sig"], errors="ignore")
                    if not df_pan_show.empty:
                        st.dataframe(df_pan_show, use_container_width=True, hide_index=True)
                        exibir_botoes_exportacao(df_pan_show, f"matriz_pan_antifungica_{regiao_selecionada.replace(' ', '_')}")
                    else:
                        st.info(tr("ℹ️ Nenhuma associação atingiu significância estatística (p < 0.05) com os limiares atuais.", "ℹ️ No association reached statistical significance (p < 0.05) under the current thresholds."))

                st.markdown("---")

            st.markdown(tr(
                f"#### 🎯 Análise Detalhada do Antifúngico Principal: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**",
                f"#### 🎯 Detailed Analysis for Primary Antifungal: **{rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL**"
            ))
            linhas_matriz_assoc = []
            
            for col_mut in colunas_mut:
                info_var = mapa_info_var.get(col_mut, {"identificador": str(col_mut), "rotulo_poster": str(col_mut), "pos_num": 0, "ref_alt": str(col_mut)})
                
                gts_var = df_clinico_final[col_mut].astype(str).str.strip()
                mascara_mut = ~gts_var.isin(["./.", ".", "N/A", "", "WT"]) & ~gts_var.str.startswith("0/0")
                
                df_com_mut = df_clinico_final[mascara_mut]
                df_sem_mut = df_clinico_final[~mascara_mut]
                
                lista_isolados_mut = df_com_mut[col_iso].tolist()
                isolados_str = ", ".join([str(i) for i in lista_isolados_mut]) if lista_isolados_mut else tr("Nenhum", "None")

                res_mut = len(df_com_mut[df_com_mut[col_diag].str.contains("RESIST", na=False)])
                sus_mut = len(df_com_mut[df_com_mut[col_diag].str.contains("SUSC", na=False)])
                
                res_wt = len(df_sem_mut[df_sem_mut[col_diag].str.contains("RESIST", na=False)])
                sus_wt = len(df_sem_mut[df_sem_mut[col_diag].str.contains("SUSC", na=False)])
                
                total_amostras = len(df_clinico_final)
                total_portadores = res_mut + sus_mut
                freq_conservacao = (total_portadores / total_amostras) * 100 if total_amostras > 0 else 0
                
                if freq_conservacao == 100: status_conservacao = tr("🔒 Fixada / Conservada (100%)", "🔒 Fixed / Conserved (100%)")
                elif freq_conservacao >= 95: status_conservacao = tr(f"🛡️ Altamente Conservada ({freq_conservacao:.1f}%)", f"🛡️ Highly Conserved ({freq_conservacao:.1f}%)")
                else: status_conservacao = tr(f"⚡ Polimórfica ({freq_conservacao:.1f}%)", f"⚡ Polymorphic ({freq_conservacao:.1f}%)")

                if sus_mut > 0 and res_mut == 0: exclusividade = tr("🟢 Exclusivo Suscetíveis", "🟢 Exclusive to Susceptible")
                elif res_mut > 0 and sus_mut == 0: exclusividade = tr("🔴 Exclusivo Resistentes", "🔴 Exclusive to Resistant")
                elif sus_mut > 0 and res_mut > 0: exclusividade = tr("🟡 Misto (Presente em Ambos)", "🟡 Mixed (Present in Both)")
                else: exclusividade = tr("⚪ Sem Isolados Portadores", "⚪ No Carrier Isolates")
                
                tabela_contingencia = [[res_mut, sus_mut], [res_wt, sus_wt]]
                total_res = res_mut + res_wt
                total_sus = sus_mut + sus_wt
                total_mut = res_mut + sus_mut
                total_wt = res_wt + sus_wt
                
                if total_mut == 0 or total_wt == 0 or total_res == 0 or total_sus == 0:
                    teste_nome = "N/A"
                    p_val_str = "N/A"
                    p_val_raw = np.nan
                    or_str = "N/A"
                    phi_str = "0.000"
                else:
                    n_total = total_res + total_sus
                    e11 = (total_mut * total_res) / n_total
                    e12 = (total_mut * total_sus) / n_total
                    e21 = (total_wt * total_res) / n_total
                    e22 = (total_wt * total_sus) / n_total
                    
                    a, b, c, d = res_mut, sus_mut, res_wt, sus_wt
                    if a == 0 or b == 0 or c == 0 or d == 0:
                        or_val = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
                        se_log_or = np.sqrt(1/(a+0.5) + 1/(b+0.5) + 1/(c+0.5) + 1/(d+0.5))
                    else:
                        or_val = (a * d) / (b * c)
                        se_log_or = np.sqrt(1/a + 1/b + 1/c + 1/d)
                        
                    ic_inf = np.exp(np.log(or_val) - 1.96 * se_log_or)
                    ic_sup = np.exp(np.log(or_val) + 1.96 * se_log_or)
                    or_str = f"{or_val:.2f} (IC 95%: {ic_inf:.2f}-{ic_sup:.2f})"
                    
                    phi_val = (a * d - b * c) / np.sqrt(total_mut * total_wt * total_res * total_sus)
                    phi_str = f"{phi_val:.3f}"
                    
                    if min(e11, e12, e21, e22) < 5 or n_total < 20:
                        teste_nome = tr("Teste Exato de Fisher", "Fisher's Exact Test")
                        try: _, p_val_raw = fisher_exact(tabela_contingencia, alternative='two-sided')
                        except Exception: p_val_raw = np.nan
                    else:
                        teste_nome = tr("Teste Qui-Quadrado", "Chi-Square Test")
                        try: _, p_val_raw, _, _ = chi2_contingency(tabela_contingencia, correction=True)
                        except Exception: p_val_raw = np.nan
                    
                    if pd.isna(p_val_raw): p_val_str = "N/A"
                    elif p_val_raw < 0.001: p_val_str = "< 0.001 (*** Sig.)"
                    elif p_val_raw < 0.01: p_val_str = f"{p_val_raw:.4f} (** Sig.)"
                    elif p_val_raw < 0.05: p_val_str = f"{p_val_raw:.4f} (* Sig.)"
                    else: p_val_str = tr(f"{p_val_raw:.4f} (Não sig.)", f"{p_val_raw:.4f} (Not sig.)")
                
                linhas_matriz_assoc.append({
                    tr("Variante identificador", "Variant Identifier"): info_var["identificador"],
                    tr("Rótulo Poster", "Poster Label"): info_var["rotulo_poster"],
                    tr("Posição Numérica", "Numeric Position"): info_var["pos_num"],
                    tr("Estado de Conservação", "Conservation State"): status_conservacao,
                    tr("Variação REF/ALT", "REF/ALT Variation"): info_var["ref_alt"],
                    tr("Mutados Resistentes (R)", "Mutated Resistant (R)"): int(res_mut),
                    tr("Mutados Suscetíveis (S)", "Mutated Susceptible (S)"): int(sus_mut),
                    tr("Total WT (Frequência)", "Total WT (Frequency)"): int(res_wt + sus_wt),
                    tr("WT Resistentes (R)", "WT Resistant (R)"): int(res_wt),
                    tr("WT Suscetíveis (S)", "WT Susceptible (S)"): int(sus_wt),
                    tr("Exclusividade fenotípica", "Phenotypic Exclusivity"): exclusividade,
                    tr("Odds Ratio (IC 95%)", "Odds Ratio (95% CI)"): or_str,
                    tr("Correlação (Phi Φ)", "Correlation (Phi Φ)"): phi_str,
                    tr("Teste estatístico", "Statistical Test"): teste_nome,
                    tr("P-value e significância", "P-value & Significance"): p_val_str,
                    "_p_raw": p_val_raw if not pd.isna(p_val_raw) else 1.0,
                    tr("Isolados Mutados", "Mutated Isolates"): isolados_str
                })
            
            df_matriz_resumo = pd.DataFrame(linhas_matriz_assoc)
            col_mr = tr("Mutados Resistentes (R)", "Mutated Resistant (R)")
            df_matriz_resumo = df_matriz_resumo.sort_values(by=["_p_raw", col_mr], ascending=[True, False]).drop(columns=["_p_raw"]).reset_index(drop=True)
            
            if not df_matriz_resumo.empty:
                col_exc = tr("Exclusividade fenotípica", "Phenotypic Exclusivity")
                col_pos = tr("Posição Numérica", "Numeric Position")
                col_lbl = tr("Rótulo Poster", "Poster Label")
                col_ms = tr("Mutados Suscetíveis (S)", "Mutated Susceptible (S)")
                col_wtr = tr("WT Resistentes (R)", "WT Resistant (R)")
                col_wts = tr("WT Suscetíveis (S)", "WT Susceptible (S)")
                
                df_graf = df_matriz_resumo[df_matriz_resumo[col_exc] != tr("⚪ Sem Isolados Portadores", "⚪ No Carrier Isolates")].copy()
                df_graf = df_graf.sort_values(by=col_pos, ascending=True).head(20)

                if not df_graf.empty:
                    fig_assoc = go.Figure()
                    
                    fig_assoc.add_trace(go.Scatter(
                        x=df_graf[col_lbl], y=df_graf[col_mr], name="Mutated Resistant",
                        mode="lines+markers", marker=dict(color="#e11d48", size=22, opacity=1.0),
                        line=dict(color="#e11d48", width=1.2), hovertemplate="<b>Relative Coord:</b> %{x}<br><b>Mutated Resistant:</b> %{y}<extra></extra>"
                    ))
                    
                    fig_assoc.add_trace(go.Scatter(
                        x=df_graf[col_lbl], y=df_graf[col_ms], name="Mutated Susceptible",
                        mode="lines+markers", marker=dict(color="#10b981", size=22, opacity=1.0),
                        line=dict(color="#10b981", width=1.2), hovertemplate="<b>Relative Coord:</b> %{x}<br><b>Mutated Susceptible:</b> %{y}<extra></extra>"
                    ))

                    fig_assoc.add_trace(go.Scatter(
                        x=df_graf[col_lbl], y=df_graf[col_wtr], name="WT Resistant",
                        mode="lines+markers", marker=dict(color="#881337", size=22, opacity=1.0),
                        line=dict(color="#881337", width=1.2, dash="dot"), hovertemplate="<b>Relative Coord:</b> %{x}<br><b>WT Resistant:</b> %{y}<extra></extra>"
                    ))

                    fig_assoc.add_trace(go.Scatter(
                        x=df_graf[col_lbl], y=df_graf[col_wts], name="WT Susceptible",
                        mode="lines+markers", marker=dict(color="#064e3b", size=22, opacity=1.0),
                        line=dict(color="#064e3b", width=1.2, dash="dot"), hovertemplate="<b>Relative Coord:</b> %{x}<br><b>WT Susceptible:</b> %{y}<extra></extra>"
                    ))
                    
                    max_y_val = max(df_graf[col_mr].max(), df_graf[col_ms].max(), df_graf[col_wtr].max(), df_graf[col_wts].max())
                    limite_superior_y = max(int(max_y_val * 1.2), 5)

                    fig_assoc.update_layout(
                        plot_bgcolor="white", paper_bgcolor="white", font=dict(color="black", family="Arial, sans-serif"),
                        title=dict(
                            text=tr(
                                f"<b>Distribuição das Variantes Promotoras nos Fenótipos Clínicos (Mutados vs. WT)</b><br><span style='font-size:14px; color:#475569;'>Critério: {rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL | Ordenado por Posição 5' ➔ 3'</span>",
                                f"<b>Distribution of Promoter Variants Across Clinical Phenotypes (Mutated vs. WT)</b><br><span style='font-size:14px; color:#475569;'>Criterion: {rotulo_af_ref} ≥ {limiar_mic_atual:g} µg/mL | Ordered by 5' ➔ 3' Genomic Position</span>"
                            ),
                            x=0.01, y=0.94, font=dict(color="black", size=19)
                        ),
                        xaxis=dict(
                            title=tr("<b>Mutação Promotora / Coordenada Relativa ao TSS</b>", "<b>Promoter Mutation / Relative Coordinate to TSS</b>"),
                            title_font=dict(color="black", size=15), tickfont=dict(color="black", size=13, family="Arial Black"),
                            showline=True, linewidth=1.5, linecolor='black', mirror=False, showgrid=True, gridcolor="#e2e8f0", gridwidth=1, zeroline=False, tickangle=-45
                        ),
                        yaxis=dict(
                            title=tr("<b>Número de Isolados (Portadores vs WT)</b>", "<b>Number of Isolates (Carriers vs. WT)</b>"),
                            title_font=dict(color="black", size=15), tickfont=dict(color="black", size=13),
                            range=[0, limite_superior_y], showline=True, linewidth=1.5, linecolor='black', mirror=False, showgrid=True, gridcolor="#e2e8f0", gridwidth=1, zeroline=False
                        ),
                        height=640, legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1, font=dict(size=13, color="black"), bgcolor="rgba(255,255,255,0.9)", borderwidth=0), margin=dict(t=120, b=130, l=70, r=40)
                    )
                    
                    st.plotly_chart(fig_assoc, use_container_width=True, theme=None, config=config_plotly_export, key=f"plot_assoc_{regiao_selecionada}")

            col_im = tr("Isolados Mutados", "Mutated Isolates")
            cfg_df_resumo = {col_im: st.column_config.TextColumn(col_im, width="large")}
            st.dataframe(df_matriz_resumo.drop(columns=[col_lbl, col_pos], errors='ignore'), use_container_width=True, hide_index=True, column_config=cfg_df_resumo)
            
            st.markdown("---")
            with st.expander(tr("🔍 Painel de Inspeção Avançada e Diagnóstico de Frequências (Amostras vs Phenótipo)", "🔍 Advanced Inspection Panel and Frequency Diagnosis (Samples vs Phenotype)"), expanded=False):
                st.markdown(tr("##### 1. Consulta Interativa por Posição/Variante", "##### 1. Interactive Query by Position/Variant"))
                col_vi = tr("Variante identificador", "Variant Identifier")
                var_selecionada = st.selectbox(
                    tr("Selecione uma variante para inspecionar os isolados portadores em detalhe:", "Select a variant to inspect carrier isolates in detail:"),
                    options=df_matriz_resumo[col_vi].tolist()
                )
                if var_selecionada:
                    linha_var = df_matriz_resumo[df_matriz_resumo[col_vi] == var_selecionada].iloc[0]
                    var_col_vcf = next((k for k, v in mapa_info_var.items() if v["identificador"] == var_selecionada), var_selecionada)
                    
                    c_info1, c_info2, c_info3 = st.columns(3)
                    c_info1.metric(tr("Variante / Posição", "Variant / Position"), var_selecionada, linha_var[tr("Variação REF/ALT", "REF/ALT Variation")])
                    c_info2.metric(tr("Portadores Resistentes", "Resistant Carriers"), f"{linha_var[col_mr]} " + tr("isolados", "isolates"))
                    c_info3.metric(tr("Portadores Suscetíveis", "Susceptible Carriers"), f"{linha_var[col_ms]} " + tr("isolados", "isolates"))
                    
                    df_sub_var = df_clinico_final[~df_clinico_final[var_col_vcf].astype(str).str.strip().isin(["./.", ".", "N/A", "", "WT"]) & ~df_clinico_final[var_col_vcf].astype(str).str.strip().str.startswith("0/0")]
                    if not df_sub_var.empty:
                        cols_ver_candidatas = [col_iso, var_col_vcf, col_diag] + list(antifungicos_ativos) + ["abs_590nm_biofilm_formation", "species", "source", "gender", "age", "caixa", "clade"]
                        cols_ver = [c for c in dict.fromkeys(cols_ver_candidatas) if c in df_sub_var.columns]
                        st.dataframe(df_sub_var[cols_ver], use_container_width=True, hide_index=True)
                    else:
                        st.info(tr("Nenhum isolado portador detetado com esta variante.", "No carrier isolates detected with this variant."))

                st.markdown("---")
                st.markdown(tr("##### 2. Diagnóstico Exato de Distribuição e Amostras em Falta", "##### 2. Exact Diagnosis of Distribution and Missing Samples"))
                universo_total = len(df_clinico_final)
                st.write(tr(f"**Universo Total da Coorte analisada na aba:** `{universo_total}` isolados.", f"**Total Universe of the Cohort analyzed in the tab:** `{universo_total}` isolates."))
                
                if var_selecionada:
                    var_col_vcf = next((k for k, v in mapa_info_var.items() if v["identificador"] == var_selecionada), var_selecionada)
                    gts = df_clinico_final[var_col_vcf].astype(str).str.strip()
                    tem_mut = ~gts.isin(["./.", ".", "N/A", "", "WT"]) & ~gts.str.startswith("0/0")
                    
                    isolados_com_var = df_clinico_final[tem_mut]
                    isolados_sem_var = df_clinico_final[~tem_mut]
                    
                    cnt_res = len(isolados_com_var[isolados_com_var[col_diag].str.contains("RESIST", na=False)])
                    cnt_sus = len(isolados_com_var[isolados_com_var[col_diag].str.contains("SUSC", na=False)])
                    total_mutados = len(isolados_com_var)
                    em_falta_fenotipo = total_mutados - (cnt_res + cnt_sus)
                    
                    col_d1, col_d2, col_d3 = st.columns(3)
                    col_d1.metric(tr("Com Mutações Registadas", "With Recorded Mutations"), f"{total_mutados}", tr(f"de {universo_total} total", f"out of {universo_total} total"))
                    col_d2.metric(tr("Sem Mutação / Wild-Type (WT)", "No Mutation / Wild-Type (WT)"), f"{len(isolados_sem_var)}", f"{len(isolados_sem_var)/universo_total*100:.1f}%")
                    col_d3.metric(tr("Sem Fenótipo R/S (Em Falta)", "Missing R/S Phenotype"), f"{em_falta_fenotipo}", tr("Não R/S", "Not R/S"), delta_color="inverse")
                    
                    if em_falta_fenotipo > 0:
                        st.warning(tr(
                            f"⚠️ Atenção: Existem **{em_falta_fenotipo}** isolado(s) que têm esta mutação mas cujo diagnóstico não foi classificado formalmente como nem 'RESISTENTE' nem 'SUSCETÍVEL'.",
                            f"⚠️ Warning: There are **{em_falta_fenotipo}** isolate(s) that have this mutation but whose diagnosis was not formally classified as 'RESISTANT' or 'SUSCEPTIBLE'."
                        ))
                        perdidos_df = isolados_com_var[~isolados_com_var[col_diag].str.contains("RESIST|SUSC", na=False)]
                        cols_perd = [c for c in [col_iso, var_col_vcf, col_diag, antifungico_ref] if c in perdidos_df.columns]
                        st.dataframe(perdidos_df[cols_perd], use_container_width=True, hide_index=True)
                    else:
                        st.success(tr(
                            f"✅ Todos os **{total_mutados}** isolados portadores desta mutação estão 100% perfeitamente classificados!",
                            f"✅ All **{total_mutados}** carrier isolates for this mutation are 100% perfectly classified!"
                        ))

            st.markdown("---")
            exibir_botoes_exportacao(df_matriz_resumo.drop(columns=[col_lbl, col_pos], errors='ignore'), f"matriz_assoc_mut_res_{regiao_selecionada.replace(' ', '_')}")
        else:
            st.warning(tr("⚠️ Dados clínicos ou de mutações insuficientes para gerar a matriz de associação.", "⚠️ Insufficient clinical or mutational data to generate the association matrix."))

# ==============================================================================
# LEITURA OTIMIZADA DO GFF (SUPORTA .gff, .gff3, .gff.gz)
# ==============================================================================
@st.cache_data(show_spinner=False, max_entries=10, ttl=600)
def carregar_gff(caminho_gff, gene_alvo, especie_nome):
    """Lê o GFF em streaming e guarda em RAM apenas as linhas do gene alvo."""
    if not caminho_gff or not os.path.exists(caminho_gff):
        return pd.DataFrame()

    with open(caminho_gff, "rb") as test_f:
        is_gz = test_f.read(2) == b"\x1f\x8b"

    linhas_match = []
    opener = gzip.open if is_gz else open
    with opener(caminho_gff, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#") or gene_alvo not in line:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 9 and parts[2] in ("CDS", "gene", "mRNA"):
                linhas_match.append(parts[:9])

    if not linhas_match:
        return pd.DataFrame()

    df_gff = pd.DataFrame(
        linhas_match,
        columns=['seqid', 'source', 'type', 'start', 'end', 'score', 'strand', 'phase', 'attributes']
    )
    df_gff['start'] = pd.to_numeric(df_gff['start'], errors='coerce').fillna(0).astype(int)
    df_gff['end'] = pd.to_numeric(df_gff['end'], errors='coerce').fillna(0).astype(int)

    df_cds = df_gff[df_gff['type'] == 'CDS'].copy()
    if not df_cds.empty:
        return df_cds.sort_values(by='start', ascending=True).head(1) if df_cds.iloc[0]['strand'] == '+' else df_cds.sort_values(by='end', ascending=False).head(1)

    df_fallback = df_gff[df_gff['type'].isin(['gene', 'mRNA'])].copy()
    if not df_fallback.empty:
        return df_fallback.head(1)

    return pd.DataFrame()

@st.cache_data(show_spinner=False, max_entries=3, ttl=600)
def carregar_clinico(conteudo_bytes, nome_ficheiro):
    clinico_stream = io.BytesIO(conteudo_bytes)
    if nome_ficheiro.lower().endswith(('.xlsx', '.xls')):
        xls = pd.ExcelFile(clinico_stream)
        folha_alvo = 'clinical_metadata' if 'clinical_metadata' in xls.sheet_names else xls.sheet_names[0]
        df = pd.read_excel(xls, sheet_name=folha_alvo)
    else:
        df = pd.read_csv(clinico_stream, sep=None, engine='python')

    df = df.dropna(how='all').copy()
    # Normaliza todos os cabeçalhos para minúsculas (snake_case)
    df.columns = [re.sub(r'\s+', '_', str(c).strip().lower()) for c in df.columns]

    cands_exatos = [
        'isolate', 'isolado', 'sample', 'amostra', 'strain', 'cepa',
        'patient', 'paciente', 'isolate_id', 'sample_id', 'strain_id', 'patient_id', 'id'
    ]
    col_alvo = next((cand for cand in cands_exatos if cand in df.columns), None)

    if not col_alvo:
        cands_tokens = ['isolate', 'isolado', 'sample', 'amostra', 'strain', 'cepa', 'patient', 'paciente', 'id']
        for cand in cands_tokens:
            for c in df.columns:
                tokens_c = [t for t in re.split(r'[^a-z0-9]+', c) if t]
                if cand in tokens_c:
                    col_alvo = c
                    break
            if col_alvo:
                break

    if not col_alvo and len(df.columns) > 0:
        col_alvo = df.columns[0]

    df['id_norm_join'] = df[col_alvo].apply(normalizar_id_amostra)
    df.attrs['col_id_orig'] = col_alvo
    return df

@st.cache_data(show_spinner=False, max_entries=3, ttl=600)
def processar_vcf_global(conteudo_bytes, lista_coordenadas, chrom_map, especie_nome):
    """Lê o VCF linha a linha em streaming puro (sem chunks Pandas), mantendo em RAM apenas as variantes da região alvo."""
    if conteudo_bytes.startswith(b"\x1f\x8b"):
        vcf_stream = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(conteudo_bytes)), encoding='utf-8', errors='ignore')
    else:
        vcf_stream = io.TextIOWrapper(io.BytesIO(conteudo_bytes), encoding='utf-8', errors='ignore')

    coords_por_chrom = defaultdict(list)
    for coord in lista_coordenadas:
        coords_por_chrom[coord['chrom_normalizado']].append((int(coord['start']), int(coord['end'])))

    colunas_vcf = []
    cabecalho_lido = False
    linhas_uteis = []
    chrom_norm_cache = {}
    n_cols = 0

    for line in vcf_stream:
        if not cabecalho_lido:
            if line.startswith('#CHROM'):
                colunas_vcf = line.rstrip('\r\n').split('\t')
                if colunas_vcf and colunas_vcf[0] == 'CHROM':
                    colunas_vcf[0] = '#CHROM'
                n_cols = len(colunas_vcf)
                cabecalho_lido = True
            continue

        if not line or line.startswith('#'):
            continue

        # Divide apenas as 2 primeiras colunas para descartar rapidamente linhas fora do alvo sem alocar RAM
        head_parts = line.split('\t', 2)
        if len(head_parts) < 3:
            continue

        c_raw = head_parts[0]
        if c_raw not in chrom_norm_cache:
            chrom_norm_cache[c_raw] = normalizar_chrom(c_raw, chrom_map)
        c_norm = chrom_norm_cache[c_raw]

        intervalos = coords_por_chrom.get(c_norm)
        if not intervalos:
            continue

        try:
            pos_val = int(head_parts[1])
        except ValueError:
            continue

        dentro_alvo = any(s <= pos_val <= e for s, e in intervalos)
        if not dentro_alvo:
            continue

        row_parts = line.rstrip('\r\n').split('\t')
        if len(row_parts) < n_cols:
            row_parts.extend([''] * (n_cols - len(row_parts)))
        elif len(row_parts) > n_cols:
            row_parts = row_parts[:n_cols]

        row_parts.append(c_norm)
        linhas_uteis.append(row_parts)

    if not cabecalho_lido:
        return pd.DataFrame(), []

    if not linhas_uteis:
        return pd.DataFrame(), (colunas_vcf[9:] if len(colunas_vcf) > 9 else [])

    df_filtrado = pd.DataFrame(linhas_uteis, columns=colunas_vcf + ['chrom_normalizado_vcf'])
    df_filtrado['POS'] = pd.to_numeric(df_filtrado['POS'], errors='coerce')
    df_filtrado = df_filtrado.dropna(subset=['POS']).copy()
    df_filtrado['POS'] = df_filtrado['POS'].astype(int)

    return df_filtrado, (colunas_vcf[9:] if len(colunas_vcf) > 9 else [])

st.sidebar.header(tr("⚙️ Configurações do Utilizador", "⚙️ User Settings"))

if "input_gene" not in st.session_state:
    st.session_state["input_gene"] = CFG_ESPECIE["default_gene"]

GENE_ALVO = st.sidebar.text_input(
    tr("ID do Gene", "Gene ID"), 
    help=tr(
        "Insira o ID do gene. A aplicação irá localizar estas coordenadas no GFF para extrair e analisar automaticamente a região promotora a montante.",
        "Enter the gene ID. The app will locate these coordinates in the GFF to automatically extract and analyze the upstream promoter region."
    ),
    key="input_gene"
)
TAMANHO_PROMOTOR = st.sidebar.number_input(tr("Tamanho do Promotor (bp)", "Promoter Size (bp)"), value=1000, step=100, key="input_prom_size")

st.sidebar.subheader(tr("📂 Upload de Ficheiros Genómicos", "📂 Genomic Files Upload"))
vcf_original_file = st.sidebar.file_uploader(tr("1. Ficheiro VCF Original (Amostras)", "1. Original VCF File (Samples)"), type=["vcf", "gz"], key="up_vcf")
dados_clinicos_file = st.sidebar.file_uploader(
    tr("2. Ficheiro de Metadados Fenotípicos (Excel / CSV)", "2. Phenotypic Metadata File (Excel / CSV)"),
    type=["xlsx", "xls", "csv", "txt"],
    key="up_meta",
    help=tr(
        "Suporta todos os antifúngicos pan-Candida (azóis, equinocandinas, polienos, 5-FC, alilaminas, novas classes) e colunas MIC/IC50 personalizadas. Descarregue o modelo abaixo.",
        "Supports all pan-Candida antifungals (azoles, echinocandins, polyenes, 5-FC, allylamines, new classes) and custom MIC/IC50 columns. Download the template below."
    )
)
st.sidebar.download_button(
    label=tr("📥 Descarregar Modelo de Metadados (.xlsx)", "📥 Download Metadata Template (.xlsx)"),
    data=gerar_template_metadados_xlsx(),
    file_name="sample_clinical_metadata.xlsx",
    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    use_container_width=True,
    key="btn_dl_metadata_template"
)

# Pré-leitura dos metadados para disponibilizar dinamicamente os antifúngicos no seletor da barra lateral
df_clinico_pre = None
mapa_meta_pre = mapear_colunas_metadados(None)
if dados_clinicos_file is not None:
    try:
        df_clinico_pre = carregar_clinico(dados_clinicos_file.getvalue(), dados_clinicos_file.name)
        mapa_meta_pre = mapear_colunas_metadados(df_clinico_pre)
        st.sidebar.caption(tr(
            f"✅ Metadados lidos: **{len(df_clinico_pre)}** isolados | **{len(mapa_meta_pre['antifungicos_ordem'])}** antifúngicos detetados",
            f"✅ Metadata loaded: **{len(df_clinico_pre)}** isolates | **{len(mapa_meta_pre['antifungicos_ordem'])}** antifungals detected"
        ))
    except Exception as err_meta:
        df_clinico_pre = None
        st.sidebar.error(tr(f"❌ Erro ao ler metadados: {err_meta}", f"❌ Error reading metadata: {err_meta}"))

opcoes_af_sidebar = mapa_meta_pre["antifungicos_ordem"] if mapa_meta_pre["antifungicos_ordem"] else COLUNAS_ANTIFUNGICOS_PADRAO

# Inicializa/atualiza o dicionário de limiares automáticos ajustados à espécie atual (CLSI/EUCAST/CDC)
if st.session_state.get("limiares_especie_ativa") != ESPECIE_ATUAL or "limiares_por_antifungico" not in st.session_state:
    st.session_state["limiares_por_antifungico"] = {
        af_c: obter_limiar_padrao_especie(af_c, ESPECIE_ATUAL)
        for af_c in list(dict.fromkeys(COLUNAS_ANTIFUNGICOS_PADRAO + list(opcoes_af_sidebar)))
    }
    st.session_state["limiares_especie_ativa"] = ESPECIE_ATUAL
    st.session_state["limiares_editor_ver"] = st.session_state.get("limiares_editor_ver", 0) + 1
else:
    for af_c in opcoes_af_sidebar:
        if af_c not in st.session_state["limiares_por_antifungico"]:
            st.session_state["limiares_por_antifungico"][af_c] = obter_limiar_padrao_especie(af_c, ESPECIE_ATUAL)

if "input_af_ref" not in st.session_state or st.session_state["input_af_ref"] not in opcoes_af_sidebar:
    st.session_state["input_af_ref"] = "mic50_fluconazole" if "mic50_fluconazole" in opcoes_af_sidebar else opcoes_af_sidebar[0]

st.sidebar.subheader(tr("🎛️ Parâmetros Clínicos de Resistência", "🎛️ Clinical Resistance Parameters"))
st.sidebar.caption(tr(
    f"✨ **Modo Automático:** todos os {len(opcoes_af_sidebar)} antifúngicos são classificados em simultâneo com pontos de corte CLSI/EUCAST/CDC de **{ESPECIE_ATUAL}**.",
    f"✨ **Automatic Mode:** all {len(opcoes_af_sidebar)} antifungals are classified simultaneously using CLSI/EUCAST/CDC breakpoints for **{ESPECIE_ATUAL}**."
))

antifungico_ref_selecionado = st.sidebar.selectbox(
    tr("Antifúngico Principal (Foco / Diagnóstico Base)", "Primary Antifungal (Focus / Base Diagnosis)"),
    options=opcoes_af_sidebar,
    format_func=obter_rotulo_antifungico,
    key="input_af_ref"
)

with st.sidebar.expander(
    tr(
        f"⚖️ Ver / Editar Limiares ({len(opcoes_af_sidebar)} antifúngicos)",
        f"⚖️ View / Edit Thresholds ({len(opcoes_af_sidebar)} antifungals)"
    ),
    expanded=False
):
    st.caption(tr(
        f"Limiares automáticos (MIC ≥ µg/mL = Resistente) para **{ESPECIE_ATUAL}**. Edite qualquer valor na tabela abaixo para personalizar para o seu laboratório.",
        f"Automatic cutoffs (MIC ≥ µg/mL = Resistant) for **{ESPECIE_ATUAL}**. Edit any value in the table below to customize for your lab."
    ))
    df_lim_editor_init = pd.DataFrame([
        {
            "col_key": af_c,
            tr("Antifúngico", "Antifungal"): obter_nome_curto_antifungico(af_c),
            "R ≥ µg/mL": float(st.session_state["limiares_por_antifungico"].get(af_c, obter_limiar_padrao_especie(af_c, ESPECIE_ATUAL)))
        }
        for af_c in opcoes_af_sidebar
    ])
    editor_ver = st.session_state.get("limiares_editor_ver", 0)
    df_lim_editado = st.data_editor(
        df_lim_editor_init,
        column_config={
            "col_key": None,
            tr("Antifúngico", "Antifungal"): st.column_config.TextColumn(tr("Antifúngico", "Antifungal"), disabled=True),
            "R ≥ µg/mL": st.column_config.NumberColumn("R ≥ µg/mL", min_value=0.001, max_value=1024.0, step=0.125, format="%.3f"),
        },
        hide_index=True,
        use_container_width=True,
        key=f"editor_limiares_{ESPECIE_ATUAL}_{len(opcoes_af_sidebar)}_{editor_ver}"
    )
    for _, row_lim in df_lim_editado.iterrows():
        c_k = row_lim["col_key"]
        v_l = row_lim["R ≥ µg/mL"]
        if pd.notna(v_l) and float(v_l) > 0:
            st.session_state["limiares_por_antifungico"][c_k] = float(v_l)

    if st.button(tr("🔄 Repor Limiares Padrão da Espécie", "🔄 Reset Species Defaults"), use_container_width=True, key="btn_reset_limiares"):
        for af_c in list(dict.fromkeys(COLUNAS_ANTIFUNGICOS_PADRAO + list(opcoes_af_sidebar))):
            st.session_state["limiares_por_antifungico"][af_c] = obter_limiar_padrao_especie(af_c, ESPECIE_ATUAL)
        st.session_state["limiares_editor_ver"] = editor_ver + 1
        st.rerun()

limiares_ativos_dict = dict(st.session_state["limiares_por_antifungico"])
limiar_mic = float(limiares_ativos_dict.get(antifungico_ref_selecionado, obter_limiar_padrao_especie(antifungico_ref_selecionado, ESPECIE_ATUAL)))
st.sidebar.caption(tr(
    f"🎯 Limiar ativo ({obter_nome_curto_antifungico(antifungico_ref_selecionado)}): **≥ {limiar_mic:g} µg/mL**",
    f"🎯 Active cutoff ({obter_nome_curto_antifungico(antifungico_ref_selecionado)}): **≥ {limiar_mic:g} µg/mL**"
))

with st.sidebar.expander(tr("⚙️ Configurações Avançadas (Opcional)", "⚙️ Advanced Settings (Optional)"), expanded=False):
    st.markdown(tr("**Calibração de Coordenadas (YEASTRACT)**", "**Coordinate Calibration (YEASTRACT)**"))
    offset_calibracao = st.number_input(
        tr("Offset / Desvio 5' UTR (bp)", "Offset / 5' UTR Deviation (bp)"), 
        value=0, 
        step=1,
        help=tr(
            "Use este valor para calibrar desfasamentos entre as coordenadas relativas do YEASTRACT e o seu ficheiro GFF (ex: tamanho da 5' UTR).",
            "Use this value to calibrate offsets between YEASTRACT relative coordinates and your GFF file (e.g., 5' UTR size)."
        ),
        key="input_offset"
    )

is_apenas_exatos = True
val_rigor_pwm = 1.0


# ==============================================================================
# ABAS DA APLICAÇÃO (UI PRINCIPAL)
# ==============================================================================
aba_analise_variantes, aba_matriz_global, aba_mutagenese, aba_reguloma = st.tabs([
    tr("🧬 Análise de Variantes Clínicas (VCF vs GFF)", "🧬 Clinical Variant Analysis (VCF vs GFF)"), 
    tr("🧩 Matriz Global de TFs (Genoma de Referência)", "🧩 Global TF Matrix (Reference Genome)"),
    tr("⚡ Mutagénese in Silico (VCF Total)", "⚡ In Silico Mutagenesis (Total VCF)"),
    tr("🌍 Pan & Core Regulomas", "🌍 Pan & Core Regulomes")
])

# ----------------- ABA 1: FUNCIONALIDADE ORIGINAL DO VCF -----------------
with aba_analise_variantes:
    if vcf_original_file:
        with st.spinner(tr("A processar com regra cega IUPAC e coordenadas separadas...", "Processing with blind IUPAC rule and separated coordinates...")):
            try:
                caminho_fasta_resolvido = resolver_caminho_fasta(None, PASTA_ESPECIE, FALLBACK_ROOT)
                caminho_gff_resolvido = obter_caminho_gff_local(PASTA_ESPECIE, FALLBACK_ROOT)
                
                if not caminho_gff_resolvido:
                    st.error(tr(
                        f"❌ Erro: Não foi encontrado nenhum ficheiro .gff em `{PASTA_ESPECIE}/` para **{ESPECIE_ATUAL}**. Coloque o GFF e o FASTA nessa pasta.",
                        f"❌ Error: No .gff file found in `{PASTA_ESPECIE}/` for **{ESPECIE_ATUAL}**. Please place the GFF and FASTA files in that folder."
                    ))
                else:
                    df_gff_filtrado = carregar_gff(caminho_gff_resolvido, GENE_ALVO, ESPECIE_ATUAL)

                    if df_gff_filtrado.empty:
                        st.error(tr(f"❌ Erro: O gene '{GENE_ALVO}' não foi encontrado no GFF de {ESPECIE_ATUAL}.", f"❌ Error: Gene '{GENE_ALVO}' was not found in the {ESPECIE_ATUAL} GFF."))
                    else:
                        regioes_promotoras = {}
                        for idx, row in df_gff_filtrado.reset_index().iterrows():
                            chrom_gff = str(row['seqid']); chrom_normalizado = normalizar_chrom(chrom_gff, MAPA_CROMOSSOMAS)
                            strand = row['strand']; start = int(row['start']); end = int(row['end'])
                            
                            if strand == '+': p_start, p_end = max(1, start - TAMANHO_PROMOTOR), start - 1
                            else: p_start, p_end = end + 1, end + TAMANHO_PROMOTOR
                            
                            nome_regiao = tr(f"Região {idx+1} Chr{chrom_normalizado} ({p_start}-{p_end})", f"Region {idx+1} Chr{chrom_normalizado} ({p_start}-{p_end})")
                            regioes_promotoras[nome_regiao] = {
                                'chrom_original': chrom_gff, 'chrom_normalizado': chrom_normalizado, 
                                'start': p_start, 'end': p_end, 'strand': strand, 'start_gene': start, 'end_gene': end
                            }
                        
                        lista_coordenadas = list(regioes_promotoras.values())
                        df_vcf_global, amostras_originais = processar_vcf_global(vcf_original_file.getvalue(), lista_coordenadas, MAPA_CROMOSSOMAS, ESPECIE_ATUAL)
                        
                        lista_cg = [str(nome).strip() for nome in amostras_originais]
                        mapa_original_para_cg = {str(nome).strip(): str(nome).strip() for nome in amostras_originais}

                        df_clinico_externo = df_clinico_pre
                        mapa_meta = mapa_meta_pre
                        if df_clinico_externo is None and dados_clinicos_file is not None:
                            df_clinico_externo = carregar_clinico(dados_clinicos_file.getvalue(), dados_clinicos_file.name)
                            mapa_meta = mapear_colunas_metadados(df_clinico_externo)

                        sumario_por_regiao, matrizes_completas = {}, {}
                        dados_regua_por_regiao, analise_regulatoria_por_regiao = {}, {}
                        motivos_nativos_por_regiao = {}

                        for nome_regiao, coord in regioes_promotoras.items():
                            dados_pacientes = {cg: {} for cg in lista_cg}; total_missing = 0
                            tss = coord['start_gene'] if coord['strand'] == '+' else coord['end_gene']
                            
                            nativos_encontrados = mapear_motivos_nativos_referencia(
                                coord, tss, caminho_fasta=caminho_fasta_resolvido, 
                                gene_alvo=GENE_ALVO, offset_utr=offset_calibracao, tamanho_promotor=TAMANHO_PROMOTOR,
                                consensos_dict=CONSENSOS_ATUAIS
                            )
                            motivos_nativos_por_regiao[nome_regiao] = nativos_encontrados
                            
                            df_sub_total = pd.DataFrame()
                            if not df_vcf_global.empty:
                                df_sub_total = df_vcf_global[
                                    (df_vcf_global['chrom_normalizado_vcf'] == coord['chrom_normalizado']) & 
                                    (df_vcf_global['POS'] >= coord['start']) & (coord['end'] >= df_vcf_global['POS'])
                                ]

                            detalhes_regulatorios, variantes_regua = [], []
                            if not df_sub_total.empty:
                                detalhes_regulatorios, variantes_regua = analisar_impacto_regulatorio(
                                    df_sub_total, coord, tss, MUTACOES_FENOTIPO,
                                    caminho_fasta=caminho_fasta_resolvido, tamanho_promotor=TAMANHO_PROMOTOR,
                                    gene_alvo=GENE_ALVO, rigor_pwm=val_rigor_pwm, apenas_exatos=is_apenas_exatos,
                                    offset_utr=offset_calibracao, consensos_dict=CONSENSOS_ATUAIS
                                )

                            if detalhes_regulatorios:
                                posicoes_processadas_missing = set()
                                for det in detalhes_regulatorios:
                                    pos_m, col_nome = det["Posição Absoluta"], det["Nome_Coluna"]
                                    row_vcf_especifica = df_sub_total[df_sub_total['POS'] == pos_m].iloc[0]
                                    det["QUAL"] = row_vcf_especifica.get("QUAL", "N/A")
                                    det["Mutacao_Exata"] = f"{row_vcf_especifica['REF']}->{row_vcf_especifica['ALT']}"
                                    
                                    for am_orig, nome_cg in mapa_original_para_cg.items():
                                        gt_traduzido = extrair_e_traduzir_gt(row_vcf_especifica[am_orig], row_vcf_especifica['REF'], row_vcf_especifica['ALT'])
                                        if gt_traduzido == "./." and (pos_m, am_orig) not in posicoes_processadas_missing:
                                            total_missing += 1; posicoes_processadas_missing.add((pos_m, am_orig))
                                        dados_pacientes[nome_cg][col_nome] = gt_traduzido
                                
                                total_snps = sum(1 for r in detalhes_regulatorios if str(r.get("Type")).upper() == "SNP")
                                total_indels = sum(1 for r in detalhes_regulatorios if str(r.get("Type")).upper() == "INDEL")
                                total_variantes = len(detalhes_regulatorios)
                            else:
                                total_snps, total_indels, total_variantes = 0, 0, 0

                            sumario_por_regiao[nome_regiao] = {
                                tr("Total Variantes", "Total Variants"): total_variantes, 
                                "SNPs": total_snps, 
                                "Indels": total_indels, 
                                tr("Valores Omissos", "Missing Values"): total_missing
                            }
                            dados_regua_por_regiao[nome_regiao] = detalhes_regulatorios
                            analise_regulatoria_por_regiao[nome_regiao] = pd.DataFrame(detalhes_regulatorios)
                            
                            matrizes_completas[nome_regiao] = pd.DataFrame.from_dict(dados_pacientes, orient='index').reset_index().rename(columns={'index': 'Pacientes'}) if total_variantes > 0 else pd.DataFrame(columns=['Pacientes'])

                        df_sumario_geral = pd.DataFrame.from_dict(sumario_por_regiao, orient='index').reset_index().rename(columns={'index': tr('Região Alvo Analisada', 'Analyzed Target Region')})
                        st.subheader(tr("📊 Estatísticas: Tabela de Frequências", "📊 Statistics: Frequency Table"))
                        st.dataframe(df_sumario_geral, use_container_width=True, hide_index=True)

                        st.markdown("---")
                        st.subheader(tr("🧠 Análise por Região Promotora", "🧠 Analysis by Promoter Region"))
                        abas_avancadas = st.tabs([f"🧬 {k}" for k in regioes_promotoras.keys()])
                        
                        for idx, (nome_regiao, df_reg) in enumerate(analise_regulatoria_por_regiao.items()):
                            with abas_avancadas[idx]:
                                nativos_lista = motivos_nativos_por_regiao.get(nome_regiao, [])
                                if nativos_lista:
                                    sitios_agrupados = agrupar_sitios_fisicos(nativos_lista)
                                    total_matches = len(nativos_lista)
                                    total_loci = len(sitios_agrupados)
                                    
                                    exp_title = tr(
                                        f"🛡️ Prova de Base: {total_loci} Sítios de Ligação Reais Encontrados ({total_matches} matches de consensos)",
                                        f"🛡️ Base Proof: {total_loci} Real Binding Sites Found ({total_matches} consensus matches)"
                                    )
                                    with st.expander(exp_title, expanded=False):
                                        linhas_exibicao = []
                                        for idx_sitio, sitio in enumerate(sitios_agrupados, 1):
                                            consensos = list(set([m.get("Consenso_IUPAC", "") for m in sitio["motivos"]]))
                                            fitas = list(set([str(m.get("Fita", "")) for m in sitio["motivos"]]))
                                            coords_y = list(set([str(m.get("Coordenada_YEASTRACT", "")) for m in sitio["motivos"]]))
                                            
                                            linhas_exibicao.append({
                                                "Locus #": idx_sitio,
                                                tr("Fator de Transcrição", "Transcription Factor"): sitio["FT"],
                                                tr("Coordenada Física", "Physical Coordinate"): f"{sitio['inicio']} a {sitio['fim']} bp",
                                                tr("Posições YEASTRACT", "YEASTRACT Positions"): " / ".join(coords_y),
                                                tr("Consensos Envolvidos", "Involved Consensuses"): " | ".join(consensos),
                                                tr("Fitas DNA", "DNA Strands"): " / ".join(fitas),
                                                tr("Nº de Matches", "No. of Matches"): len(sitio["motivos"])
                                            })
                                            
                                        df_nativos_exib = pd.DataFrame(linhas_exibicao)
                                        st.dataframe(df_nativos_exib, use_container_width=True, hide_index=True)
                                else:
                                    st.info(tr("ℹ️ Nenhum consenso nativo do YEASTRACT encontrado no FASTA para esta região promotora.", "ℹ️ No native YEASTRACT consensus found in the FASTA for this promoter region."))
                                
                                if df_reg.empty and not nativos_lista:
                                    st.info(tr("ℹ️ Nenhuma variante ou sítio nativo detetado nesta região.", "ℹ️ No variant or native site detected in this region."))
                                else:
                                    st.markdown(tr(f"#### 🗺️ Régua Física do Promotor: {nome_regiao}", f"#### 🗺️ Physical Promoter Ruler: {nome_regiao}"))
                                    fig_regua = go.Figure()
                                    x_inicio_rel = -int(TAMANHO_PROMOTOR)
                                    
                                    pos_cols_x = []
                                    if not df_reg.empty: pos_cols_x.extend(df_reg["Posição Relativa (TSS)"].astype(int).tolist())
                                    if nativos_lista: pos_cols_x.extend([m["Pos_5p"] for m in nativos_lista] + [m["Pos_3p"] for m in nativos_lista])
                                        
                                    min_pos_rel = min(pos_cols_x) if pos_cols_x else x_inicio_rel
                                    max_pos_rel = max(pos_cols_x) if pos_cols_x else 100
                                    lim_inf_x = min(x_inicio_rel - 60, min_pos_rel - 50)
                                    lim_sup_x = max(int(TAMANHO_PROMOTOR * 0.1), max_pos_rel + 50)

                                    tfs_ativos_neste_promotor = set()
                                    
                                    if nativos_lista:
                                        for m in nativos_lista:
                                            nome_raw = str(m.get("FT", "")).strip()
                                            tf_clean = re.sub(r'[pP]$', '', nome_raw)
                                            tfs_ativos_neste_promotor.add(tf_clean)
                                    
                                    col_impacto = next((c for c in df_reg.columns if c in ["Efeito", "Consequencia", "Potencial Regulatório / Efeito Predito"]), "Consequencia")
                                    if not df_reg.empty:
                                        for _, row_r in df_reg.iterrows():
                                            cons_texto = str(row_r.get(col_impacto, ""))
                                            for tf_item, _ in TF_LIST: 
                                                tf_base = re.sub(r'[pP]$', '', tf_item)
                                                if f"[{tf_base}]" in cons_texto or f"[{tf_base}p]" in cons_texto or f"{tf_base}:" in cons_texto or f" {tf_base} " in cons_texto:
                                                    tfs_ativos_neste_promotor.add(tf_base)
                                    
                                    lista_tfs_ordenados = sorted(list(tfs_ativos_neste_promotor))
                                    
                                    tracks_tfs = ["Other Variants"] 
                                    mapa_tf_track = {}
                                    paleta_cores = px.colors.qualitative.Alphabet 
                                    
                                    for idx_dinamico, tf_chave in enumerate(lista_tfs_ordenados):
                                        track_idx = idx_dinamico + 1
                                        nome_exibicao = f"{tf_chave}p" if not tf_chave.endswith("g") else tf_chave
                                        cor_hex = paleta_cores[idx_dinamico % len(paleta_cores)] 
                                        
                                        tracks_tfs.append(nome_exibicao)
                                        mapa_tf_track[tf_chave] = (nome_exibicao, track_idx, cor_hex)

                                    fig_regua.add_shape(type="rect", x0=0, y0=-0.5, x1=lim_sup_x, y1=len(tracks_tfs)-0.5, fillcolor="#e0e7ff", line=dict(color="#6366f1", width=2), layer="below")
                                    fig_regua.add_vline(x=0, line_width=2, line_color="#10b981", line_dash="solid")
                                    fig_regua.add_vline(x=x_inicio_rel, line_width=2, line_color="#3b82f6", line_dash="dash")

                                    fig_regua.add_annotation(
                                        x=x_inicio_rel, y=len(tracks_tfs) - 0.3, text="<b>5' PROMOTER</b>",
                                        showarrow=True, arrowhead=2, arrowsize=1, arrowwidth=2, ax=0, ay=-30,
                                        font=dict(size=12, color="#1e40af")
                                    )
                                    fig_regua.add_annotation(
                                        x=0, y=len(tracks_tfs) - 0.3, text="<b>TSS (+1) &#10132; GENE (3')</b>",
                                        showarrow=True, arrowhead=2, arrowsize=1, arrowwidth=2, ax=0, ay=-30,
                                        font=dict(size=12, color="#065f46")
                                    )
                                    
                                    nativos_por_tf = {k: [] for k in mapa_tf_track.keys()}
                                    for m_nat in nativos_lista:
                                        nome_raw = str(m_nat.get("FT", "")).strip()
                                        tf_k = re.sub(r'[pP]$', '', nome_raw).strip()
                                        
                                        matched_tf = None
                                        if tf_k in mapa_tf_track:
                                            matched_tf = tf_k
                                        else:
                                            for k in mapa_tf_track.keys():
                                                if k.lower() == tf_k.lower() or k.lower() == nome_raw.lower():
                                                    matched_tf = k; break
                                            if not matched_tf:
                                                for k in mapa_tf_track.keys():
                                                    if len(k) >= 3 and (k.lower() in nome_raw.lower() or nome_raw.lower() in k.lower()):
                                                        matched_tf = k; break
                                        
                                        if matched_tf:
                                            nativos_por_tf[matched_tf].append(m_nat)

                                    coordenadas_sem_barra = {k: [] for k in mapa_tf_track.keys()}
                                    col_impacto = next((c for c in df_reg.columns if c in ["Efeito", "Consequencia", "Potencial Regulatório / Efeito Predito"]), "Consequencia")
                                    
                                    if not df_reg.empty:
                                        for _, row_r in df_reg.iterrows():
                                            cons_texto = str(row_r.get(col_impacto, ""))
                                            pos_rel_m = int(row_r.get("Posição Relativa (TSS)", 0))
                                            if any(w in cons_texto for w in ["Perda", "Abolição", "Abolicao", "Ganho", "De Novo"]):
                                                for k_tf in mapa_tf_track.keys():
                                                    if f"[{k_tf}]" in cons_texto or f"[{k_tf}p]" in cons_texto or cons_texto.startswith(f"{k_tf}:") or cons_texto.startswith(f"{k_tf}p:"):
                                                        coordenadas_sem_barra[k_tf].append(pos_rel_m)
                                    
                                    x_limite_5p = x_inicio_rel 
                                    x_limite_3p = max(0, max_pos_rel) if pos_cols_x else 0 

                                    for i, track_nome in enumerate(tracks_tfs):
                                        tf_chave_track = "Other"
                                        for k, (lbl, idx_tr, c_hex) in mapa_tf_track.items():
                                            if idx_tr == i:
                                                tf_chave_track = k
                                                break
                                                
                                        if i == 0:
                                            fig_regua.add_trace(go.Scatter(
                                                x=[x_limite_5p, x_limite_3p], y=[i, i],
                                                mode="lines", line=dict(color="black", width=1.5, dash="solid"),
                                                name="Linha Base SNPs" if st.session_state['lang'] == 'PT' else "SNP Baseline", legendgroup=f"TF_{tf_chave_track}",
                                                showlegend=False, hoverinfo="skip"
                                            ))
                                        else:
                                            fig_regua.add_trace(go.Scatter(
                                                x=[x_limite_5p, x_limite_3p], y=[i + 0.08, i + 0.08],
                                                mode="lines", line=dict(color="black", width=1.5, dash="solid"),
                                                name="Fita Direta (+)" if st.session_state['lang'] == 'PT' else "Forward Strand (+)", legendgroup=f"TF_{tf_chave_track}",
                                                showlegend=False, hoverinfo="skip"
                                            ))
                                            
                                            fig_regua.add_trace(go.Scatter(
                                                x=[x_limite_5p, x_limite_3p], y=[i - 0.08, i - 0.08],
                                                mode="lines", line=dict(color="black", width=1.5, dash="solid"),
                                                name="Fita Reversa (-)" if st.session_state['lang'] == 'PT' else "Reverse Strand (-)", legendgroup=f"TF_{tf_chave_track}",
                                                showlegend=False, hoverinfo="skip"
                                            ))

                                    for tf_chave, (track_label, track_idx, cor_hex) in mapa_tf_track.items():
                                        siti_tf = nativos_por_tf.get(tf_chave, [])
                                        if not siti_tf: continue
                                        
                                        for m in siti_tf:
                                            p_min = min(int(m["Pos_5p"]), int(m["Pos_3p"]))
                                            p_max = max(int(m["Pos_5p"]), int(m["Pos_3p"]))
                                            
                                            padding_x = 4 
                                            seletor_largura = p_max - p_min
                                            if seletor_largura < 28:
                                                centro = (p_min + p_max) // 2
                                                x_min_vis = centro - 18
                                                x_max_vis = centro + 18
                                            else:
                                                x_min_vis = p_min - padding_x
                                                x_max_vis = p_max + padding_x

                                            y0_val = track_idx - 0.40
                                            y1_val = track_idx + 0.40

                                            poly_x = [x_min_vis, x_max_vis, x_max_vis, x_min_vis, x_min_vis]
                                            poly_y = [y0_val, y0_val, y1_val, y1_val, y0_val]

                                            fita_raw = str(m.get('Fita', '')).strip()
                                            is_direta = fita_raw == "+" or "dir" in fita_raw.lower() or "forward" in fita_raw.lower()
                                            fita_simbolo = "➡️ Direta (+)" if is_direta and st.session_state['lang'] == 'PT' else ("➡️ Forward (+)" if is_direta else ("⬅️ Reversa (-)" if st.session_state['lang'] == 'PT' else "⬅️ Reverse (-)"))

                                            sobrepostos = [
                                                out for out in siti_tf 
                                                if max(p_min, min(int(out["Pos_5p"]), int(out["Pos_3p"]))) <= min(p_max, max(int(out["Pos_5p"]), int(out["Pos_3p"])))
                                            ]
                                            
                                            if len(sobrepostos) > 1:
                                                hover_text = tr(f"<b>🟢 {len(sobrepostos)} Sítios Nativos Sobrepostos ({track_label}):</b><br><br>", f"<b>🟢 {len(sobrepostos)} Overlapping Native Sites ({track_label}):</b><br><br>")
                                                for sub_i, s in enumerate(sobrepostos, 1):
                                                    s_min = min(int(s["Pos_5p"]), int(s["Pos_3p"]))
                                                    s_max = max(int(s["Pos_5p"]), int(s["Pos_3p"]))
                                                    s_fita = str(s.get('Fita', '')).strip()
                                                    s_dir = s_fita == "+" or "dir" in s_fita.lower() or "forward" in s_fita.lower()
                                                    s_simbolo = "➡️ Direta (+)" if s_dir and st.session_state['lang'] == 'PT' else ("➡️ Forward (+)" if s_dir else ("⬅️ Reversa (-)" if st.session_state['lang'] == 'PT' else "⬅️ Reverse (-)"))
                                                    hover_text += (f"<b>[{sub_i}] {s['FT']} | {s_simbolo}:</b> {s['Consenso_IUPAC']}<br>"
                                                                   f"Seq FASTA: {s['Sequencia_FASTA']} ({s_min} a {s_max} bp)<br><br>")
                                                hover_text += tr(f"<b>Coordenada Genómica:</b> {m['Coordenada_YEASTRACT']}<extra></extra>", f"<b>Genomic Coordinate:</b> {m['Coordenada_YEASTRACT']}<extra></extra>")
                                            else:
                                                hover_text = (tr(f"<b>🟢 Sítio Nativo YEASTRACT: {track_label}</b><br>", f"<b>🟢 Native YEASTRACT Site: {track_label}</b><br>") +
                                                              tr(f"<b>Fita Genómica:</b> {fita_simbolo}<br>", f"<b>Genomic Strand:</b> {fita_simbolo}<br>") +
                                                              f"<b>Consenso IUPAC:</b> {m['Consenso_IUPAC']}<br>"
                                                              f"<b>Seq FASTA:</b> {m['Sequencia_FASTA']}<br>" +
                                                              tr(f"<b>Coordenada Real:</b> {p_min} bp a {p_max} bp<br>", f"<b>Real Coordinate:</b> {p_min} bp to {p_max} bp<br>") +
                                                              tr(f"<b>Coordenada Genómica:</b> {m['Coordenada_YEASTRACT']}<extra></extra>", f"<b>Genomic Coordinate:</b> {m['Coordenada_YEASTRACT']}<extra></extra>"))

                                            fig_regua.add_trace(go.Scatter(
                                                x=poly_x, y=poly_y,
                                                mode="lines", fill="toself", fillcolor=cor_hex,
                                                line=dict(width=1.5, color=cor_hex, dash="solid"),
                                                name=track_label, legendgroup=f"TF_{tf_chave}",
                                                showlegend=False, hoveron="fills+points", hovertemplate=hover_text
                                            ))

                                    if not df_reg.empty:
                                        posicoes_por_track = {i: [] for i in range(len(tracks_tfs))}
                                        df_regua_graf = df_reg.copy()
                                        df_regua_graf["Posição Relativa (TSS)"] = df_regua_graf["Posição Relativa (TSS)"].astype(int)

                                        for idx_v, row_v in df_regua_graf.iterrows():
                                            pos_rel = int(row_v.get("Posição Relativa (TSS)", 0))
                                            
                                            val_5p_raw = row_v.get("Consenso_YEASTRACT_5p", pos_rel)
                                            try: pos_5p_consenso = int(val_5p_raw)
                                            except ValueError: pos_5p_consenso = pos_rel
                                                
                                            intervalo_consenso = row_v.get("Intervalo_Consenso", f"[{pos_rel}]")
                                            pos_abs = row_v.get("Posição Absoluta", "N/A")
                                            tipo_var = row_v.get("Type", "N/A")
                                            qualidade = row_v.get("QUAL", "N/A")
                                            mutacao = row_v.get("Mutacao_Exata", "N/A")
                                            consequencia = str(row_v.get(col_impacto, ""))
                                            
                                            tfs_impactados_nesta_var = []
                                            fragmentos_cons = [f.strip() for f in consequencia.split("||")]
                                            
                                            for tf_chave, (track_label, track_idx, cor_hex) in mapa_tf_track.items():
                                                frag_tf = next((f for f in fragmentos_cons if f"[{tf_chave}]" in f or f"[{tf_chave}p]" in f or f.startswith(f"{tf_chave}:") or f.startswith(f"{tf_chave}p:") or f" {tf_chave} " in f or f" {tf_chave}p " in f), None)
                                                if frag_tf is not None: tfs_impactados_nesta_var.append((track_label, track_idx, cor_hex, tf_chave, frag_tf))
                                            
                                            if not tfs_impactados_nesta_var:
                                                tfs_impactados_nesta_var.append(("Other Variants", 0, "#64748b", "Other", consequencia))
                                                
                                            for track_label, track_idx, cor_hex, tf_nome, frag_texto in tfs_impactados_nesta_var:
                                                simbolo_marcador = "circle"
                                                tamanho_marcador = 28
                                                cor_borda = "white"
                                                largura_borda = 1.5
                                                cor_preenchimento = cor_hex
                                                
                                                if any(w in frag_texto for w in ["Perda", "Abolição", "Abolicao", "Loss"]): 
                                                    simbolo_marcador = "circle"
                                                    tamanho_marcador = 28
                                                    cor_preenchimento = "#dc2626"
                                                    cor_borda = "#7f1d1d"
                                                    largura_borda = 2.0
                                                elif any(w in frag_texto for w in ["Ganho", "De Novo", "Gain"]): 
                                                    simbolo_marcador = "circle"
                                                    tamanho_marcador = 28
                                                    cor_preenchimento = "#10b981"
                                                    cor_borda = "#064e3b"
                                                    largura_borda = 2.0
                                                
                                                vizinhos_proximos = sum(1 for pos_ant in posicoes_por_track[track_idx] if abs(pos_5p_consenso - pos_ant) < 18)
                                                posicoes_por_track[track_idx].append(pos_5p_consenso)
                                                
                                                y_calc = track_idx
                                                if vizinhos_proximos > 0:
                                                    sinal = 1 if vizinhos_proximos % 2 == 1 else -1
                                                    passo = ((vizinhos_proximos + 1) // 2) * 0.22
                                                    y_calc = max(track_idx - 0.38, min(track_idx + 0.38, track_idx + (sinal * passo)))
                                                
                                                fig_regua.add_trace(go.Scatter(
                                                    x=[pos_5p_consenso], y=[y_calc], mode="markers",
                                                    marker=dict(symbol=simbolo_marcador, size=tamanho_marcador, color=cor_preenchimento, opacity=1.0, line=dict(width=largura_borda, color=cor_borda)),
                                                    name=f"Mutation ({track_label})", showlegend=False,
                                                    legendgroup=f"TF_{tf_nome}",
                                                    customdata=[[tipo_var, mutacao, qualidade, pos_abs, pos_rel, frag_texto, tf_nome, val_5p_raw, intervalo_consenso]],
                                                    hovertemplate=("<b>🧬 %{customdata[0]} (%{customdata[6]}): %{customdata[1]}</b><br><br>"
                                                                   "<b>YEASTRACT Consensus Target (5'):</b> %{customdata[7]}<br>"
                                                                   "<b>Native Site Interval:</b> %{customdata[8]}<br>"
                                                                   "<b>Relative SNP Coordinate:</b> %{customdata[4]} bp<br>"
                                                                   "<b>Absolute Position (VCF):</b> %{customdata[3]}<br>"
                                                                   "<b>TF Track:</b> %{customdata[6]}<br>"
                                                                   "<b>Predicted Regulatory Impact:</b><br>%{customdata[5]}<extra></extra>")
                                                ))

                                    fig_regua.add_trace(go.Scatter(
                                        x=[None], y=[None], mode="markers",
                                        marker=dict(symbol="circle", size=32, color="#64748b", line=dict(width=1.5, color="white")),
                                        name="Other Variants", showlegend=True
                                    ))
                                    fig_regua.add_trace(go.Scatter(
                                        x=[None], y=[None], mode="markers",
                                        marker=dict(symbol="circle", size=32, color="#10b981", line=dict(width=1.5, color="white")),
                                        name="Gain of Binding Site", showlegend=True
                                    ))
                                    fig_regua.add_trace(go.Scatter(
                                        x=[None], y=[None], mode="markers",
                                        marker=dict(symbol="circle", size=32, color="#dc2626", line=dict(width=1.5, color="white")),
                                        name="Loss of Binding Site", showlegend=True
                                    ))

                                    titulo_x = tr("Coordenadas Relativas ao TSS (bp)", "Relative Coordinates to TSS (bp)")
                                    fig_regua.update_layout(
                                        plot_bgcolor="white", paper_bgcolor="white", font=dict(color="black", family="Arial, sans-serif"),
                                        title=dict(text=tr("Mapeamento Físico do Promotor: Sítios Nativos vs Variantes Clínicas", "Physical Mapping of Promoter: Native TF Sites vs. Clinical Variants"), y=0.98, font=dict(color="black", size=18)),
                                        xaxis=dict(title=titulo_x, title_font=dict(color="black", size=15), title_standoff=25, tickfont=dict(color="black", size=13), showgrid=False, gridcolor="#e2e8f0", zeroline=False, range=[lim_inf_x, lim_sup_x], dtick=100, showline=True, linewidth=1, linecolor='black', mirror=False),
                                        yaxis=dict(tickmode="array", tickvals=list(range(len(tracks_tfs))), ticktext=tracks_tfs, tickfont=dict(color="black", size=12, family="Arial Black"), showgrid=False, range=[-0.8, len(tracks_tfs) + 0.3], showline=True, linewidth=1, linecolor='black'),
                                        hovermode="closest", height=max(500, len(tracks_tfs)*70), margin=dict(l=140, r=40, t=70, b=150),
                                        legend=dict(
                                            font=dict(color="black", size=14), orientation="h", yanchor="top", y=-0.35, xanchor="center", x=0.5, 
                                            itemclick="toggle", itemdoubleclick="toggleothers", borderwidth=1, bordercolor="#cbd5e1", 
                                            bgcolor="rgba(255,255,255,0.9)", traceorder="normal"
                                        )
                                    )
                                    st.plotly_chart(fig_regua, use_container_width=True, theme=None, config=config_plotly_export, key=f"plot_regua_{idx}")

                        st.markdown("---")
                        regiao_selecionada = st.selectbox(tr("Selecione a Região Alvo Principal para Inspeção Clínica:", "Select the Main Target Region for Clinical Inspection:"), list(matrizes_completas.keys()))

                        if regiao_selecionada:
                            df_matriz_atual = matrizes_completas[regiao_selecionada]
                            df_reg_atual = analise_regulatoria_por_regiao.get(regiao_selecionada, pd.DataFrame())
                            
                            if not df_matriz_atual.empty:
                                classificacao_clinica, mapa_status_paciente = [], {} 
                                mapa_clinico_sanitizado = {}
                                if df_clinico_externo is not None and 'id_norm_join' in df_clinico_externo.columns:
                                    for _, idx_row in df_clinico_externo.iterrows():
                                        chave_s = idx_row['id_norm_join']
                                        if chave_s: mapa_clinico_sanitizado[chave_s] = idx_row

                                col_diag = tr("Diagnóstico Clínico", "Clinical Diagnosis")
                                col_iso = tr("Isolado Clínico", "Clinical Isolate")
                                col_nr_mut = tr("Nr. de Mutações", "No. of Mutations")

                                antifungicos_ativos = list(mapa_meta["antifungicos_ordem"]) if df_clinico_externo is not None else [antifungico_ref_selecionado]
                                if antifungico_ref_selecionado not in antifungicos_ativos and df_clinico_externo is None:
                                    antifungicos_ativos.append(antifungico_ref_selecionado)

                                numericas_extras = list(mapa_meta["numericas_extras"]) if df_clinico_externo is not None else []
                                categoricas_extras = list(mapa_meta["categoricas_extras"]) if df_clinico_externo is not None else []
                                cols_base_map = mapa_meta["base"] if df_clinico_externo is not None else {}
                                total_isolados_correspondidos = 0

                                for _, row_p in df_matriz_atual.iterrows():
                                    paciente = str(row_p['Pacientes']).strip()
                                    species_val, source_val, gender_val, caixa_val, clade_val = "N/A", "N/A", "N/A", "N/A", "N/A"
                                    age_num, biofilm_num = np.nan, np.nan
                                    valores_af_num = {af_col: np.nan for af_col in antifungicos_ativos}
                                    valores_num_extras = {c_ex: np.nan for c_ex in numericas_extras}
                                    valores_cat_extras = {c_ex: "N/A" for c_ex in categoricas_extras}
                                    
                                    if df_clinico_externo is not None:
                                        sub_clinico_row = corresponder_amostra(paciente, mapa_clinico_sanitizado)
                                        
                                        if sub_clinico_row is not None:
                                            total_isolados_correspondidos += 1
                                            if "species" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["species"]]):
                                                species_val = str(sub_clinico_row[cols_base_map["species"]]).strip()
                                            if "source" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["source"]]):
                                                source_val = str(sub_clinico_row[cols_base_map["source"]]).strip()
                                            if "gender" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["gender"]]):
                                                gender_val = str(sub_clinico_row[cols_base_map["gender"]]).strip()
                                            if "age" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["age"]]):
                                                age_num = extrair_valor_numerico(sub_clinico_row[cols_base_map["age"]])
                                            if "abs_590nm_biofilm_formation" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["abs_590nm_biofilm_formation"]]):
                                                biofilm_num = extrair_valor_numerico(sub_clinico_row[cols_base_map["abs_590nm_biofilm_formation"]])
                                            if "caixa" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["caixa"]]):
                                                caixa_val = str(sub_clinico_row[cols_base_map["caixa"]]).strip()
                                            if "clade" in cols_base_map and pd.notna(sub_clinico_row[cols_base_map["clade"]]):
                                                clade_val = str(sub_clinico_row[cols_base_map["clade"]]).strip()

                                            for af_col in antifungicos_ativos:
                                                orig_af = mapa_meta["antifungicos"].get(af_col)
                                                if orig_af and pd.notna(sub_clinico_row[orig_af]):
                                                    valores_af_num[af_col] = extrair_valor_numerico(sub_clinico_row[orig_af])

                                            for c_ex in numericas_extras:
                                                if pd.notna(sub_clinico_row[c_ex]):
                                                    valores_num_extras[c_ex] = extrair_valor_numerico(sub_clinico_row[c_ex])

                                            for c_ex in categoricas_extras:
                                                if pd.notna(sub_clinico_row[c_ex]):
                                                    valores_cat_extras[c_ex] = str(sub_clinico_row[c_ex]).strip()

                                    mic_ref_num = valores_af_num.get(antifungico_ref_selecionado, np.nan)
                                    if pd.notna(mic_ref_num):
                                        status_clinico = "RESISTENTE" if mic_ref_num >= limiar_mic else "SUSCETÍVEL"
                                        diag_label = tr("🔴 RESISTENTE", "🔴 RESISTANT") if status_clinico == "RESISTENTE" else tr("🟢 SUSCETÍVEL", "🟢 SUSCEPTIBLE")
                                    else:
                                        status_clinico = "N/A"
                                        diag_label = "N/A"

                                    # Classificação simultânea para TODOS os antifúngicos testados neste isolado (Perfil MDR)
                                    afs_testados_iso = 0
                                    afs_resistentes_iso = []
                                    classes_resistentes_iso = set()
                                    for af_c_eval, val_af_eval in valores_af_num.items():
                                        if pd.notna(val_af_eval):
                                            afs_testados_iso += 1
                                            lim_c = float(limiares_ativos_dict.get(af_c_eval, obter_limiar_padrao_especie(af_c_eval, ESPECIE_ATUAL)))
                                            if val_af_eval >= lim_c:
                                                afs_resistentes_iso.append(obter_nome_curto_antifungico(af_c_eval))
                                                classes_resistentes_iso.add(obter_grupo_classe_af(af_c_eval))

                                    if afs_testados_iso == 0:
                                        perfil_mdr_label = "N/A"
                                        drogas_r_label = "N/A"
                                        n_classes_r_iso = np.nan
                                    elif len(classes_resistentes_iso) >= 2:
                                        perfil_mdr_label = tr(
                                            f"🚨 MDR ({len(classes_resistentes_iso)} classes)",
                                            f"🚨 MDR ({len(classes_resistentes_iso)} classes)"
                                        )
                                        drogas_r_label = ", ".join(afs_resistentes_iso)
                                        n_classes_r_iso = len(classes_resistentes_iso)
                                    elif len(classes_resistentes_iso) == 1:
                                        classe_unica = next(iter(classes_resistentes_iso))
                                        perfil_mdr_label = tr(f"🔴 Resistente (1 classe: {classe_unica})", f"🔴 Resistant (1 class: {classe_unica})")
                                        drogas_r_label = ", ".join(afs_resistentes_iso)
                                        n_classes_r_iso = 1
                                    else:
                                        perfil_mdr_label = tr("🟢 Pan-Suscetível", "🟢 Pan-Susceptible")
                                        drogas_r_label = tr("Nenhum", "None")
                                        n_classes_r_iso = 0

                                    mapa_status_paciente[paciente] = status_clinico
                                    mutacoes_dict = {col: row_p[col] for col in df_matriz_atual.columns if col != 'Pacientes'}
                                    nr_mutacoes = sum(1 for col_mut, gt_val in mutacoes_dict.items() if str(gt_val).strip() not in ["./.", ".", "N/A", "", "WT"] and not str(gt_val).strip().startswith("0/0"))
                                    
                                    dict_paciente = {
                                        col_iso: paciente,
                                        col_nr_mut: nr_mutacoes,
                                    }
                                    if "species" in cols_base_map:
                                        dict_paciente["species"] = species_val
                                    dict_paciente.update({
                                        "source": source_val,
                                        "gender": gender_val,
                                        "age": round(age_num, 1) if pd.notna(age_num) else "N/A",
                                    })

                                    for af_col in antifungicos_ativos:
                                        val_af = valores_af_num[af_col]
                                        dict_paciente[af_col] = f"{val_af:g} µg/mL" if pd.notna(val_af) else "N/A"
                                        dict_paciente[f"_num_{af_col}"] = val_af

                                    dict_paciente.update({
                                        "abs_590nm_biofilm_formation": round(biofilm_num, 3) if pd.notna(biofilm_num) else "N/A",
                                        "caixa": caixa_val,
                                        "clade": clade_val,
                                    })

                                    for c_ex in numericas_extras:
                                        v_ex = valores_num_extras[c_ex]
                                        dict_paciente[c_ex] = round(v_ex, 3) if pd.notna(v_ex) else "N/A"
                                        dict_paciente[f"_num_{c_ex}"] = v_ex

                                    for c_ex in categoricas_extras:
                                        dict_paciente[c_ex] = valores_cat_extras[c_ex]

                                    col_mdr = tr("Perfil Multi-Fármaco (MDR)", "Multi-Drug Profile (MDR)")
                                    col_r_drugs = tr("Antifúngicos Resistentes", "Resistant Antifungals")
                                    dict_paciente.update({
                                        col_diag: diag_label,
                                        col_mdr: perfil_mdr_label,
                                        col_r_drugs: drogas_r_label,
                                        "_num_n_classes_r": n_classes_r_iso,
                                        "Valor_MIC_Numerico": 0.0 if pd.isna(mic_ref_num) else mic_ref_num,
                                        "Idade_Numerica": age_num,
                                        "_num_age": age_num,
                                        "_num_abs_590nm_biofilm_formation": biofilm_num,
                                    })
                                    dict_paciente.update(mutacoes_dict)
                                    classificacao_clinica.append(dict_paciente)
                                    
                                df_clinico_final = pd.DataFrame(classificacao_clinica)

                                # Mantém na exibição apenas os antifúngicos com dados válidos (além do antifúngico de referência)
                                antifungicos_com_dados = [
                                    af_c for af_c in antifungicos_ativos
                                    if (f"_num_{af_c}" in df_clinico_final.columns and df_clinico_final[f"_num_{af_c}"].notna().any())
                                ]
                                antifungicos_vazios = [af_c for af_c in antifungicos_ativos if af_c not in antifungicos_com_dados and af_c != antifungico_ref_selecionado]
                                if antifungicos_vazios:
                                    df_clinico_final = df_clinico_final.drop(
                                        columns=antifungicos_vazios + [f"_num_{c}" for c in antifungicos_vazios],
                                        errors='ignore'
                                    )
                                antifungicos_exibidos = antifungicos_com_dados if antifungicos_com_dados else [antifungico_ref_selecionado]

                                variaveis_numericas_ativas = list(dict.fromkeys(
                                    antifungicos_exibidos + ["abs_590nm_biofilm_formation", "age"] + numericas_extras
                                ))
                                variaveis_categoricas_ativas = list(dict.fromkeys(
                                    VARIAVEIS_CATEGORICAS_PADRAO + categoricas_extras
                                ))

                                col_id_meta_orig = df_clinico_externo.attrs.get("col_id_orig") if df_clinico_externo is not None else None
                                exemplos_meta_ids = (
                                    df_clinico_externo[col_id_meta_orig].dropna().astype(str).tolist()[:8]
                                    if (df_clinico_externo is not None and col_id_meta_orig and col_id_meta_orig in df_clinico_externo.columns)
                                    else list(mapa_clinico_sanitizado.keys())[:8]
                                )
                                info_match_meta = {
                                    "matched": total_isolados_correspondidos,
                                    "total_vcf": len(df_matriz_atual),
                                    "exemplos_vcf": df_matriz_atual['Pacientes'].astype(str).tolist()[:8],
                                    "exemplos_meta": exemplos_meta_ids,
                                    "antifungicos_ficheiro": list(mapa_meta["antifungicos_ordem"]) if df_clinico_externo is not None else [],
                                }

                                renderizar_painel_clinico(
                                    df_clinico_final, df_clinico_externo, df_matriz_atual, df_reg_atual,
                                    [c for c in df_matriz_atual.columns if c != 'Pacientes'],
                                    mapa_status_paciente, regiao_selecionada,
                                    regioes_promotoras[regiao_selecionada]['strand'],
                                    limiar_mic_atual=limiar_mic,
                                    antifungico_ref=antifungico_ref_selecionado,
                                    antifungicos_ativos=antifungicos_exibidos,
                                    variaveis_numericas_ativas=variaveis_numericas_ativas,
                                    variaveis_categoricas_ativas=variaveis_categoricas_ativas,
                                    tf_list=TF_LIST,
                                    info_match_meta=info_match_meta,
                                    limiares_por_antifungico=limiares_ativos_dict,
                                    especie_atual=ESPECIE_ATUAL
                                )

            except Exception as e: st.error(tr(f"❌ Ocorreu um erro no processamento: {str(e)}", f"❌ Processing error occurred: {str(e)}"))
    else:
        st.info(tr(
            f"⚠️ Carregue o ficheiro VCF (e Metadados, se aplicável) na barra lateral para analisar as variantes clínicas de **{ESPECIE_ATUAL}**. Os ficheiros GFF e FASTA são lidos automaticamente de `{PASTA_ESPECIE}/`.",
            f"⚠️ Upload the VCF file (and Metadata, if applicable) in the sidebar to analyze clinical variants for **{ESPECIE_ATUAL}**. GFF and FASTA files are read automatically from `{PASTA_ESPECIE}/`."
        ))


# ----------------- ABA 2: NOVA FUNCIONALIDADE DA MATRIZ GLOBAL -----------------
with aba_matriz_global:
    st.header(tr("🧩 Geração de Matriz Global de Fatores de Transcrição", "🧩 Generation of Global Transcription Factor Matrix"))
    st.markdown(tr(
        f"Esta ferramenta varre todo o genoma de referência de **{ESPECIE_ATUAL}** para mapear os sítios nativos lendo diretamente o FASTA e GFF de `{PASTA_ESPECIE}/`.",
        f"This tool scans the entire reference genome of **{ESPECIE_ATUAL}** to map native sites by directly reading the FASTA and GFF from `{PASTA_ESPECIE}/`."
    ))
    
    if "matriz_global_processada" not in st.session_state:
        st.session_state.matriz_global_processada = False
    
    if st.button(tr("🚀 Gerar Matrizes Globais", "🚀 Generate Global Matrices"), type="primary"):
        st.session_state.matriz_global_processada = True 
        
    if st.session_state.matriz_global_processada: 
        with st.spinner(tr("A analisar todas as sequências e a agrupar sítios físicos. Isto pode demorar alguns segundos...", "Analyzing all sequences and grouping physical sites. This may take a few seconds...")):
            caminho_fasta_local = resolver_caminho_fasta(None, PASTA_ESPECIE, FALLBACK_ROOT)
            caminho_gff_local = obter_caminho_gff_local(PASTA_ESPECIE, FALLBACK_ROOT)
            
            if not caminho_gff_local or not caminho_fasta_local:
                st.error(tr(
                    f"❌ Erro: Ficheiro GFF ou FASTA não encontrado em `{PASTA_ESPECIE}/` para **{ESPECIE_ATUAL}**.",
                    f"❌ Error: GFF or FASTA file not found in `{PASTA_ESPECIE}/` for **{ESPECIE_ATUAL}**."
                ))
            else:
                df_resumo, df_matriz_fts, df_matriz_detalhada = extrair_matrizes_globais(
                    caminho_gff_local, caminho_fasta_local, TAMANHO_PROMOTOR, TF_LIST, ESPECIE_ATUAL
                )
                
                st.success(tr("🎉 Matrizes geradas com sucesso!", "🎉 Matrices generated successfully!"))
                
                t1, t2, t3 = st.tabs([tr("Resumo", "Summary"), tr("Matriz Agrupada (Genes x FTs)", "Grouped Matrix (Genes x TFs)"), tr("Matriz Detalhada (Consensos)", "Detailed Matrix (Consensuses)")])
                t1.dataframe(df_resumo, hide_index=True, use_container_width=True)
                t2.dataframe(df_matriz_fts, hide_index=True, use_container_width=True)
                t3.dataframe(df_matriz_detalhada, hide_index=True, use_container_width=True)
                
                st.markdown("---")
                st.subheader(tr("📥 Exportar Resultados", "📥 Export Results"))
                
                formato = st.radio(tr("Escolha o formato de download:", "Choose download format:"), [tr("Excel (XLSX - Todas as folhas num ficheiro)", "Excel (XLSX - All sheets in one file)"), tr("CSV (Tabelas individuais)", "CSV (Individual tables)")], horizontal=True)
                
                if "Excel" in formato:
                    buffer = io.BytesIO()
                    with pd.ExcelWriter(buffer, engine='xlsxwriter') as writer:
                        df_resumo.to_excel(writer, index=False, sheet_name='Summary' if st.session_state['lang'] == 'EN' else 'Resumo_por_Consenso')
                        df_matriz_fts.to_excel(writer, index=False, sheet_name='Matrix_Genes_x_TFs' if st.session_state['lang'] == 'EN' else 'Matriz_Genes_x_FTs')
                        df_matriz_detalhada.to_excel(writer, index=False, sheet_name='Detailed_Matrix' if st.session_state['lang'] == 'EN' else 'Matriz_por_Consenso_Exato')
                    st.download_button(tr("📥 Descarregar Ficheiro XLSX", "📥 Download XLSX File"), data=buffer.getvalue(), file_name="Resultados_Completos_FTs.xlsx" if st.session_state['lang'] == 'PT' else "Complete_TFs_Results.xlsx", mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
                else:
                    c1, c2, c3 = st.columns(3)
                    c1.download_button(tr("📥 Descarregar Resumo (CSV)", "📥 Download Summary (CSV)"), data=df_resumo.to_csv(index=False).encode('utf-8'), file_name="Resumo.csv", mime="text/csv")
                    c2.download_button(tr("📥 Descarregar Matriz Agrupada (CSV)", "📥 Download Grouped Matrix (CSV)"), data=df_matriz_fts.to_csv(index=False).encode('utf-8'), file_name="Matriz_Agrupada.csv", mime="text/csv")
                    c3.download_button(tr("📥 Descarregar Matriz Detalhada (CSV)", "📥 Download Detailed Matrix (CSV)"), data=df_matriz_detalhada.to_csv(index=False).encode('utf-8'), file_name="Matriz_Detalhada.csv", mime="text/csv")


# ----------------- ABA 3: MUTAGÉNESE IN SILICO (VCF VS GENOMA) -----------------
with aba_mutagenese:
    st.header(tr("⚡ Mutagénese in Silico (Genoma Completo vs. Pacientes)", "⚡ In Silico Mutagenesis (Full Genome vs. Patients)"))
    st.markdown(tr("Cruze todas as variantes dos seus pacientes com os promotores de todo o genoma para identificar ganhos e perdas de locais de ligação de FTs de forma massiva.", "Cross-reference all variants from your patients with the promoters of the entire genome to massively identify gains and losses of TF binding sites."))
    
    if "mutagenese_processada" not in st.session_state:
        st.session_state.mutagenese_processada = False
    
    if vcf_original_file:
        if st.button(tr("🚀 Iniciar Análise de Mutagénese", "🚀 Start Mutagenesis Analysis"), type="primary"):
            st.session_state.mutagenese_processada = True
            
        if st.session_state.get("mutagenese_processada", False):
            with st.spinner(tr("A cruzar milhares de variantes com o genoma inteiro... (Footprints biológicos em processamento)", "Cross-referencing thousands of variants with the entire genome... (Biological footprints processing)")):
                caminho_fasta_local = resolver_caminho_fasta(None, PASTA_ESPECIE, FALLBACK_ROOT)
                caminho_gff_local = obter_caminho_gff_local(PASTA_ESPECIE, FALLBACK_ROOT)
                
                if not caminho_gff_local or not caminho_fasta_local:
                    st.error(tr(
                        f"❌ Erro: Ficheiro GFF ou FASTA não encontrado em `{PASTA_ESPECIE}/` para **{ESPECIE_ATUAL}**.",
                        f"❌ Error: GFF or FASTA file not found in `{PASTA_ESPECIE}/` for **{ESPECIE_ATUAL}**."
                    ))
                else:
                    df_mutagenese, df_extremos, dict_reguloma, amostras_vcf = executar_mutagenese_in_silico(
                        vcf_original_file.getvalue(), 
                        caminho_gff_local, 
                        caminho_fasta_local, 
                        TAMANHO_PROMOTOR,
                        TF_LIST,
                        MAPA_CROMOSSOMAS,
                        ESPECIE_ATUAL
                    )
                    
                    st.session_state.dict_reguloma_cache = dict_reguloma
                    st.session_state.amostras_vcf_cache = amostras_vcf
                    
                    if not df_mutagenese.empty:
                        st.success(tr(f"🎉 Análise concluída com sucesso! Foram detetados {len(df_mutagenese)} eventos de disrupção funcional nos promotores.", f"🎉 Analysis completed successfully! {len(df_mutagenese)} functional disruption events in the promoters were detected."))
                        
                        total_perdas = int(df_mutagenese[df_mutagenese["Impacto"] == "🔴 PERDA DE FUNÇÃO"]["Qtd_Sítios_Alterados"].sum())
                        total_ganhos = int(df_mutagenese[df_mutagenese["Impacto"] == "🟢 GANHO DE FUNÇÃO"]["Qtd_Sítios_Alterados"].sum())
                        
                        perdas_totais = df_extremos[df_extremos["Tipo"] == "🚨 PERDA TOTAL"]
                        ganhos_novo = df_extremos[df_extremos["Tipo"] == "✨ GANHO DE NOVO"]
                        
                        st.markdown(tr("### 📊 Resumo de Impactos Regulatórios", "### 📊 Summary of Regulatory Impacts"))
                        col_m1, col_m2 = st.columns(2)
                        col_m1.metric(tr("🔴 Sítios Físicos Perdidos (Global)", "🔴 Lost Physical Sites (Global)"), f"{total_perdas}", tr(f"-{len(perdas_totais)} Perdas Totais (Gene-TF-Isolado)", f"-{len(perdas_totais)} Total Losses (Gene-TF-Isolate)"), delta_color="inverse")
                        col_m2.metric(tr("🟢 Sítios Físicos Ganhos (Global)", "🟢 Gained Physical Sites (Global)"), f"{total_ganhos}", tr(f"+{len(ganhos_novo)} Ganhos De Novo (Gene-TF-Isolado)", f"+{len(ganhos_novo)} De Novo Gains (Gene-TF-Isolate)"), delta_color="normal")
                        
                        st.markdown("---")
                        
                        st.markdown(tr("#### 🏆 Top 10 Fatores de Transcrição (Eventos Extremos)", "#### 🏆 Top 10 Transcription Factors (Extreme Events)"))
                        col_chart1, col_chart2 = st.columns(2)
                        
                        with col_chart1:
                            if not perdas_totais.empty:
                                top_perdas = perdas_totais.groupby('Fator de Transcrição')['Gene_ID'].nunique().reset_index(name='Contagem')
                                top_perdas = top_perdas.sort_values(by='Contagem', ascending=False).head(10)
                                fig_p = px.bar(top_perdas, x='Contagem', y='Fator de Transcrição', orientation='h', 
                                               title=tr('🚨 Top 10: Perdas Totais (Por Gene Afetado)', '🚨 Top 10: Total Losses (Per Affected Gene)'), color_discrete_sequence=['#ef4444'])
                                fig_p.update_layout(yaxis={'categoryorder':'total ascending'}, height=400, plot_bgcolor="rgba(0,0,0,0)")
                                st.plotly_chart(fig_p, use_container_width=True, config=config_plotly_export)
                                
                        with col_chart2:
                            if not ganhos_novo.empty:
                                top_ganhos = ganhos_novo.groupby('Fator de Transcrição')['Gene_ID'].nunique().reset_index(name='Contagem')
                                top_ganhos = top_ganhos.sort_values(by='Contagem', ascending=False).head(10)
                                fig_g = px.bar(top_ganhos, x='Contagem', y='Fator de Transcrição', orientation='h', 
                                               title=tr('✨ Top 10: Ganhos De Novo (Por Gene Afetado)', '✨ Top 10: De Novo Gains (Per Affected Gene)'), color_discrete_sequence=['#10b981'])
                                fig_g.update_layout(yaxis={'categoryorder':'total ascending'}, height=400, plot_bgcolor="rgba(0,0,0,0)")
                                st.plotly_chart(fig_g, use_container_width=True, config=config_plotly_export)

                        st.markdown("---")
                        
                        st.markdown(tr("### 🔎 Análise de Exclusividade Detalhada (Gene vs Fator de Transcrição)", "### 🔎 Detailed Exclusivity Analysis (Gene vs Transcription Factor)"))
                        st.markdown(tr(
                            "Identificação de promotores e as respetivas populações de isolados que sofreram **Perda Total** (tinham sítios físicos e perderam todos) ou **Ganho De Novo** (não tinham nenhum sítio físico e ganharam).",
                            "Identification of promoters and their respective isolate populations that suffered **Total Loss** (had physical sites and lost all) or **De Novo Gain** (had no physical site and gained)."
                        ))

                        col_ex1, col_ex2 = st.columns(2)
                        with col_ex1:
                            st.error(tr(f"🚨 **Perdas Totais Consolidadas**", f"🚨 **Consolidated Total Losses**"))
                            if not perdas_totais.empty:
                                df_pt_show = perdas_totais.groupby(["Gene_ID", "Fator de Transcrição", "Sítios_Ref"]).agg(
                                    Isolados_Afetados=('Isolado', lambda x: ', '.join(sorted(x))),
                                    Qtd_Isolados=('Isolado', 'count')
                                ).reset_index().sort_values(by="Qtd_Isolados", ascending=False)
                                df_pt_show = df_pt_show.rename(columns={"Fator de Transcrição": tr("Fator de Transcrição", "Transcription Factor"), "Sítios_Ref": tr("Sítios (Ref)", "Sites (Ref)"), "Isolados_Afetados": tr("Isolados Afetados", "Affected Isolates"), "Qtd_Isolados": tr("Qtd Isolados", "Qty Isolates")})
                                st.dataframe(df_pt_show, use_container_width=True, hide_index=True)
                            else:
                                st.write(tr("Nenhuma perda total detetada.", "No total loss detected."))

                        with col_ex2:
                            st.success(tr(f"✨ **Ganhos De Novo Consolidados**", f"✨ **Consolidated De Novo Gains**"))
                            if not ganhos_novo.empty:
                                df_gn_show = ganhos_novo.groupby(["Gene_ID", "Fator de Transcrição", "Sítios_Mut"]).agg(
                                    Isolados_Afetados=('Isolado', lambda x: ', '.join(sorted(x))),
                                    Qtd_Isolados=('Isolado', 'count')
                                ).reset_index().sort_values(by="Qtd_Isolados", ascending=False)
                                df_gn_show = df_gn_show.rename(columns={"Fator de Transcrição": tr("Fator de Transcrição", "Transcription Factor"), "Sítios_Mut": tr("Sítios (Mut)", "Sites (Mut)"), "Isolados_Afetados": tr("Isolados Afetados", "Affected Isolates"), "Qtd_Isolados": tr("Qtd Isolados", "Qty Isolates")})
                                st.dataframe(df_gn_show, use_container_width=True, hide_index=True)
                            else:
                                st.write(tr("Nenhum ganho de novo detetado.", "No de novo gain detected."))
                        
                        st.markdown("---")
                        
                        st.markdown(tr("### 📋 Tabela Geral de Impactos Regulatórios (Footprints Físicos YEASTRACT)", "### 📋 General Table of Regulatory Impacts (YEASTRACT Physical Footprints)"))
                        
                        df_mut_show = df_mutagenese.rename(columns={
                            "Fator de Transcrição": tr("Fator de Transcrição", "Transcription Factor"),
                            "Consenso Afetado": tr("Consenso Afetado", "Affected Consensus"),
                            "Impacto": tr("Impacto", "Impact"),
                            "Qtd_Sítios_Alterados": tr("Qtd Sítios Alterados", "Qty Altered Sites"),
                            "Status_Exclusividade": tr("Status Exclusividade", "Exclusivity Status"),
                            "Posição Absoluta": tr("Posição Absoluta", "Absolute Position"),
                            "Posição Relativa (TSS)": tr("Posição Relativa (TSS)", "Relative Position (TSS)"),
                            "Isolados (Perda Total / De Novo)": tr("Isolados (Perda Total / De Novo)", "Isolates (Total Loss / De Novo)"),
                            "Isolados (Impacto Parcial)": tr("Isolados (Impacto Parcial)", "Isolates (Partial Impact)"),
                            "Todos Isolados Afetados": tr("Todos Isolados Afetados", "All Affected Isolates")
                        })
                        st.dataframe(df_mut_show, use_container_width=True, hide_index=True)
                        
                        exibir_botoes_exportacao(df_mut_show, "Impacto_Variantes_Pacientes")
                    else:
                        st.info(tr("ℹ️ A análise terminou, mas nenhuma variante no VCF fornecido provocou Ganhos ou Perdas de Função nos FTs mapeados.", "ℹ️ Analysis completed, but no variant in the provided VCF caused Gain or Loss of Function in the mapped TFs."))
    else:
        st.warning(tr(
            f"⚠️ Para utilizar a Mutagénese in Silico, é obrigatório carregar o ficheiro **VCF** na barra lateral. O GFF e FASTA de **{ESPECIE_ATUAL}** são lidos automaticamente de `{PASTA_ESPECIE}/`.",
            f"⚠️ To use In Silico Mutagenesis, uploading the **VCF** file in the sidebar is required. GFF and FASTA for **{ESPECIE_ATUAL}** are read automatically from `{PASTA_ESPECIE}/`."
        ))


# ----------------- ABA 4: PAN & CORE REGULOMAS -----------------
with aba_reguloma:
    st.header(tr("🌍 Pan & Core Regulomas por Fator de Transcrição", "🌍 Pan & Core Regulomes by Transcription Factor"))
    st.markdown(tr(
        "Nesta aba, avaliamos o perfil de ligação ao nível do **Isolado e Gene**, permitindo identificar se um Fator de Transcrição regula um conjunto fixo de genes em todos os pacientes (Core Regulon) ou se essa regulação é fluida/variável (Accessory Regulon).",
        "In this tab, we evaluate the binding profile at the **Isolate and Gene** level, allowing us to identify if a Transcription Factor regulates a fixed set of genes across all patients (Core Regulon) or if this regulation is fluid/variable (Accessory Regulon)."
    ))
    
    if st.session_state.get("mutagenese_processada", False) and "dict_reguloma_cache" in st.session_state:
        regulon_dict = st.session_state.dict_reguloma_cache
        amostras_vcf = st.session_state.amostras_vcf_cache
        
        tfs_disponiveis = sorted(list(regulon_dict.keys()))
        if not tfs_disponiveis:
            st.info(tr("Não há dados de reguloma disponíveis para os parâmetros selecionados.", "No regulome data available for the selected parameters."))
        else:
            tf_selecionado = st.selectbox(tr("🎯 Selecione o Fator de Transcrição para construir a matriz do Reguloma:", "🎯 Select the Transcription Factor to build the Regulome matrix:"), tfs_disponiveis)
            
            if tf_selecionado:
                dados_tf = regulon_dict[tf_selecionado]
                
                linhas_reguloma = []
                for gene, info in dados_tf.items():
                    wt_count = info["WT"]
                    mut_dict = info["Mutados"]
                    
                    linha = {"Gene_ID": gene, tr("Sítios Físicos (WT)", "Physical Sites (WT)"): wt_count}
                    
                    counts_isolados = []
                    for iso in amostras_vcf:
                        c = mut_dict.get(iso, wt_count)
                        linha[iso] = c
                        counts_isolados.append(c)
                        
                    tem_em_todos = all(c > 0 for c in counts_isolados)
                    tem_em_nenhum = all(c == 0 for c in counts_isolados)
                    
                    if tem_em_todos:
                        linha[tr("Classificação Regulamentar", "Regulatory Classification")] = tr("🟢 Core Regulon (Presente em todos)", "🟢 Core Regulon (Present in all)")
                    elif tem_em_nenhum:
                        linha[tr("Classificação Regulamentar", "Regulatory Classification")] = tr("⚪ Ausente", "⚪ Absent")
                    else:
                        linha[tr("Classificação Regulamentar", "Regulatory Classification")] = tr("🟡 Accessory Regulon (Variável)", "🟡 Accessory Regulon (Variable)")
                        
                    linhas_reguloma.append(linha)
                    
                df_reguloma = pd.DataFrame(linhas_reguloma)
                if not df_reguloma.empty:
                    df_reguloma = df_reguloma[df_reguloma[tr("Classificação Regulamentar", "Regulatory Classification")] != tr("⚪ Ausente", "⚪ Absent")]
                
                if not df_reguloma.empty:
                    cols = ["Gene_ID", tr("Classificação Regulamentar", "Regulatory Classification"), tr("Sítios Físicos (WT)", "Physical Sites (WT)")] + amostras_vcf
                    df_reguloma = df_reguloma[cols].sort_values(by=[tr("Classificação Regulamentar", "Regulatory Classification"), "Gene_ID"])
                    
                    total_pan = len(df_reguloma)
                    total_core = len(df_reguloma[df_reguloma[tr("Classificação Regulamentar", "Regulatory Classification")] == tr("🟢 Core Regulon (Presente em todos)", "🟢 Core Regulon (Present in all)")])
                    total_acc = len(df_reguloma[df_reguloma[tr("Classificação Regulamentar", "Regulatory Classification")] == tr("🟡 Accessory Regulon (Variável)", "🟡 Accessory Regulon (Variable)")])
                    
                    c1, c2, c3 = st.columns(3)
                    c1.metric(tr("🌍 Pan Regulon (Total de Genes)", "🌍 Pan Regulon (Total Genes)"), total_pan)
                    c2.metric(tr("🟢 Core Regulon (Conservado)", "🟢 Core Regulon (Conserved)"), total_core)
                    c3.metric(tr("🟡 Accessory Regulon (Variável)", "🟡 Accessory Regulon (Variable)"), total_acc)
                    
                    st.markdown(tr("#### 🧬 Matriz de Presença/Quantidade de Sítios por Isolado", "#### 🧬 Matrix of Presence/Quantity of Sites per Isolate"))
                    
                    col_reg = tr("Classificação Regulamentar", "Regulatory Classification")
                    col_sitios = tr("Sítios Físicos (WT)", "Physical Sites (WT)")
                    
                    cfg_colunas = {
                        "Gene_ID": st.column_config.TextColumn("Gene_ID", pinned=True, width="small"),
                        col_reg: st.column_config.TextColumn(col_reg, width="medium"),
                        col_sitios: st.column_config.NumberColumn(col_sitios, width="small")
                    }
                    for iso in amostras_vcf:
                        cfg_colunas[iso] = st.column_config.NumberColumn(iso, width="small")
                        
                    st.dataframe(df_reguloma, use_container_width=True, hide_index=True, column_config=cfg_colunas)
                    
                    exibir_botoes_exportacao(df_reguloma, f"Reguloma_{tf_selecionado}")
                else:
                    st.info(tr(f"O fator de transcrição **{tf_selecionado}** não regula nenhum promotor em nenhuma amostra ou o seu sinal foi completamente extinto pelas mutações em toda a coorte.",
                               f"The transcription factor **{tf_selecionado}** does not regulate any promoter in any sample or its signal was completely extinguished by mutations across the entire cohort."))
    else:
        st.info(tr("Execute a Mutagénese in Silico na aba anterior para processar todo o genoma e gerar os dados do Reguloma.", "Run the In Silico Mutagenesis in the previous tab to process the entire genome and generate Regulome data."))
