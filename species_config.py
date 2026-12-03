import re

def expandir_consenso(padrao):
    """Converte notações abreviadas como CGGN4CGG em CGGNNNNCGG."""
    return re.sub(r'([ACGTURYSWKMBDHVN])(\d+)', lambda m: m.group(1) * int(m.group(2)), str(padrao).upper())

SPECIES_CONFIG = {
    "C. glabrata (CBS138)": {
        "folder": "genomes/glabrata",
        "fallback_root": True,
        "default_gene": "CAGL0M01760g",  # CDR1
        "chrom_map": {
            # 1. GenBank Long-Read Assembly (Xu et al. 2020)
            "CP048118": "A", "CP048119": "B", "CP048120": "C", "CP048121": "D",
            "CP048122": "E", "CP048123": "F", "CP048124": "G", "CP048125": "H",
            "CP048126": "I", "CP048127": "J", "CP048128": "K", "CP048129": "L",
            "CP048130": "M",
            # 2. NCBI RefSeq (GCF_000002545.3 / ASM254v2)
            "NC_005967": "A", "NC_005968": "B", "NC_006026": "C", "NC_006027": "D",
            "NC_006028": "E", "NC_006029": "F", "NC_006030": "G", "NC_006031": "H",
            "NC_006032": "I", "NC_006033": "J", "NC_006034": "K", "NC_006035": "L",
            "NC_006036": "M",
            # 3. ENA / EMBL / GenBank Clássico (GCA_000002545.2)
            "CR380947": "A", "CR380948": "B", "CR380949": "C", "CR380950": "D",
            "CR380951": "E", "CR380952": "F", "CR380953": "G", "CR380954": "H",
            "CR380955": "I", "CR380956": "J", "CR380957": "K", "CR380958": "L",
            "CR380959": "M",
            # 4. Numérico (1 a 13)
            "1": "A", "01": "A", "2": "B", "02": "B", "3": "C", "03": "C",
            "4": "D", "04": "D", "5": "E", "05": "E", "6": "F", "06": "F",
            "7": "G", "07": "G", "8": "H", "08": "H", "9": "I", "09": "I",
            "10": "J", "11": "K", "12": "L", "13": "M",
            # 5. Mitocondrial
            "NC_004691": "MT", "AJ511533": "MT", "MITO": "MT", "MITOCHONDRION": "MT", "MTC": "MT"
        },
        "tfs": {
            "Amt1":  ["WTWHNGCTGW"],
            "Ap1":   ["TTACAAA", "TTAGTAA", "VTTACWAAB", "VDTASTAA", "GWWSTASWWCT"],
            "Ap5":   ["TTACKAA", "ATTACTA", "CASACAGWAS", "AYAGTGGTTCAT"],
            "Atf2":  ["ACACCC"],
            "CAGL0B03421g": ["CCCCTCC"],
            "Cst6":  ["TGACGTCA"],
            "Hap5":  ["CCAAT"],
            "Msn2":  ["CCYYCCYYYW"],
            "Msn4":  ["CCYYCCYYYW"],
            "Pdr1":  ["BCCRYYRGD", "TCCRYGGA", "TCCACGGA", "HYCCGTGGR", "TCCACGGAA", "RTTCCGTGGAA"],
            "Pho4":  ["CCCGTG", "CACGTG"],
            "Rpn4":  ["TTGCAAA"],
            "Yap3":  ["ATTACGTAAT"],
            "Yap6":  ["AATKACV", "WATKACGW", "ATGACGT", "ATKACGTMAT", "RTKACGTMAY", "GCACAGA", "ATTACGTW", "YCGWCGS"],
            "Yap7":  ["TTACTAA", "WGMTTACTRR", "TTAGTAA", "ATTACTAA", "MTKASTMA", "DATTACTAAD", "GMTKASTMAK", "TTASTAAK", "AGTCATM", "KTACTAAD"]
        }
    },

    "C. albicans (SC5314)": {
        "folder": "genomes/albicans",
        "fallback_root": False,
        "default_gene": "C3_05220W_A",  # CDR1 (Assembly 22)
        "chrom_map": {
            # NCBI RefSeq (Assembly 22 - HapA)
            "NC_032089": "1", "NC_032090": "2", "NC_032091": "3", "NC_032092": "4",
            "NC_032093": "5", "NC_032094": "6", "NC_032095": "7", "NC_032096": "R",
            # GenBank (CP017623-CP017630)
            "CP017623": "1", "CP017624": "2", "CP017625": "3", "CP017626": "4",
            "CP017627": "5", "CP017628": "6", "CP017629": "7", "CP017630": "R",
            # CGD Assembly 22 (Ca22chr1A -> 1, Ca22chrRA -> R)
            "CA22CHR1A": "1", "CA22CHR1B": "1", "CA22CHR2A": "2", "CA22CHR2B": "2",
            "CA22CHR3A": "3", "CA22CHR3B": "3", "CA22CHR4A": "4", "CA22CHR4B": "4",
            "CA22CHR5A": "5", "CA22CHR5B": "5", "CA22CHR6A": "6", "CA22CHR6B": "6",
            "CA22CHR7A": "7", "CA22CHR7B": "7", "CA22CHRRA": "R", "CA22CHRRB": "R",
            "1A": "1", "1B": "1", "2A": "2", "2B": "2", "3A": "3", "3B": "3",
            "4A": "4", "4B": "4", "5A": "5", "5B": "5", "6A": "6", "6B": "6",
            "7A": "7", "7B": "7", "RA": "R", "RB": "R",
            "01": "1", "02": "2", "03": "3", "04": "4", "05": "5", "06": "6", "07": "7",
            # Mitocondrial
            "NC_002653": "MT", "CA22CHRM": "MT", "CA22CHRMT": "MT", "MITO": "MT", "MT": "MT"
        },
        "tfs": {
            "Tac1":  ["CGGN4CGG", "CGGATCGG", "CGGN4CGGN4CGG"],
            "Mrr1":  ["DCSGHD", "CGGN4CGG"],
            "Upc2":  ["TCGTATA", "SRYCGTTTA", "ATATA"],
            "Cap1":  ["TTASTAA", "TTAGTAA", "TTACTAA", "TGACTAA"],
            "Ndt80": ["CACAAA", "GTCACAAA"],
            "Efg1":  ["TATGCATA", "TGCAT"],
            "Bcr1":  ["CGGN5CGG", "TGCAT"],
            "Cph1":  ["TGAAACA"],
            "Tec1":  ["RCATTCCY", "CATTCY"],
            "Hap43": ["CCAAT"],
            "Msn4":  ["AGGGG", "CCCCT"],
            "Pho4":  ["CACGTG", "CCCGTG"],
            "Rpn4":  ["TTTGGCAAA", "TTGCAAA"],
            "Cst6":  ["TGACGTCA"]
        }
    },

    "C. auris (B8441)": {
        "folder": "genomes/auris",
        "fallback_root": False,
        "default_gene": "B9J08_000164",  # CDR1
        "chrom_map": {
            # GenBank / RefSeq Chromosome-level (B8441 v2/v3)
            "CP043531": "1", "CP043532": "2", "CP043533": "3", "CP043534": "4",
            "CP043535": "5", "CP043536": "6", "CP043537": "7",
            "NC_045791": "1", "NC_045792": "2", "NC_045793": "3", "NC_045794": "4",
            "NC_045795": "5", "NC_045796": "6", "NC_045797": "7",
            "01": "1", "02": "2", "03": "3", "04": "4", "05": "5", "06": "6", "07": "7",
            # Mitocondrial
            "NC_045798": "MT", "MITO": "MT", "MT": "MT"
        },
        "tfs": {
            "Tac1b": ["CGGN4CGG", "CGGATCGG"],
            "Tac1a": ["CGGN4CGG"],
            "Mrr1a": ["DCSGHD", "CGGN4CGG"],
            "Upc2":  ["TCGTATA", "SRYCGTTTA"],
            "Cap1":  ["TTASTAA", "TTAGTAA", "TTACTAA"],
            "Ndt80": ["CACAAA"],
            "Hap5":  ["CCAAT"],
            "Msn2":  ["AGGGG", "CCCCT"],
            "Pho4":  ["CACGTG", "CCCGTG"],
            "Rpn4":  ["TTGCAAA"],
            "Cst6":  ["TGACGTCA"]
        }
    },

    "C. tropicalis (MYA-3404)": {
        "folder": "genomes/tropicalis",
        "fallback_root": False,
        "default_gene": "CTRG_00776",  # CDR1
        "chrom_map": {
            # RefSeq / GenBank Chromosome-level
            "NC_052651": "1", "NC_052652": "2", "NC_052653": "3", "NC_052654": "4",
            "NC_052655": "5", "NC_052656": "6", "NC_052657": "R",
            "01": "1", "02": "2", "03": "3", "04": "4", "05": "5", "06": "6",
            # Mitocondrial
            "MITO": "MT", "MT": "MT"
        },
        "tfs": {
            "Tac1":  ["CGGN4CGG", "CGGATCGG"],
            "Mrr1":  ["DCSGHD", "CGGN4CGG"],
            "Upc2":  ["TCGTATA", "SRYCGTTTA"],
            "Cap1":  ["TTASTAA", "TTAGTAA", "TTACTAA"],
            "Ndt80": ["CACAAA"],
            "Efg1":  ["TATGCATA", "TGCAT"],
            "Hap5":  ["CCAAT"],
            "Msn4":  ["AGGGG", "CCCCT"],
            "Pho4":  ["CACGTG", "CCCGTG"],
            "Rpn4":  ["TTGCAAA"],
            "Cst6":  ["TGACGTCA"]
        }
    }
}

def get_tf_list(species_name):
    """Converte o dicionário de FTs da espécie no formato [(TFp, consenso), ...] usado no app.py."""
    tfs_dict = SPECIES_CONFIG[species_name]["tfs"]
    tf_list = []
    for tf_name, consensos in tfs_dict.items():
        display_name = tf_name if tf_name.endswith(("g", "p")) else f"{tf_name}p"
        for c in consensos:
            tf_list.append((display_name, expandir_consenso(c)))
    return tf_list
