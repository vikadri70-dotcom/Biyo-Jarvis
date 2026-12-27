"""
Biyo-Jarvis v8.0 - Cok Adimli Otonom Planlayici ve Yurutucu Motoru
Planla -> Calistir -> Veri Aktar -> Onbellekle -> SHA-256 Denetim Izi Kaydet
"""

import json
import os
import re
import time
import urllib.request

from cekirdek.dosya_okuyucu import pdf_alakali_parcalari_sec
from cekirdek.ncbi_ve_protein import fizikokimyasal_analiz
from hafiza.depo import DepoYoneticisi, depo as varsayilan_depo
from mcp_arac.sunucu import (
    alphafold_3d_yapi_getir,
    crispr_grna_tasarla_araci,
    dna_optimize_ve_primer_tasarla,
    domain_ve_varyant_analiz_et,
    filogenetik_agac_olustur,
    ikili_hizalama_yap,
    klonlama_kaseti_tasarla,
    nokta_mutasyonu_simule_et,
    protein_analiz_et,
    pubmed_makale_ara,
    sanal_agaroz_jel_simule_et,
    string_etkilesim_agi,
    tam_rapor_calistir,
    uniprot_canli_ara,
)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CIKTILAR_DIR = os.path.join(BASE_DIR, "ciktilar")

_TR_HARITA = str.maketrans("\u00e7\u011f\u0131\u00f6\u015f\u00fc\u00c7\u011e\u0130\u00d6\u015e\u00dcI", "cgiosuCGIOSUi")

BILINEN_VARLIKLAR = {
    "dsup": {"gen": "Dsup", "protein": "P0DOW4.1", "cds": "LC050827.1", "organizma": "tardigrad"},
    "tardigrad": {"gen": "Dsup", "protein": "P0DOW4.1", "cds": "LC050827.1", "organizma": "tardigrad"},
    "tardigrat": {"gen": "Dsup", "protein": "P0DOW4.1", "cds": "LC050827.1", "organizma": "tardigrad"},
    "aksolotl": {"gen": "SALL4", "protein": "A0A3G1HU35", "cds": "", "organizma": "aksolotl"},
    "aksolot": {"gen": "SALL4", "protein": "A0A3G1HU35", "cds": "", "organizma": "aksolotl"},
}

_JEL_ENZIMLER = [
    "EcoRI", "BamHI", "HindIII", "XhoI", "NotI", "BsaI", "NcoI", "NdeI",
    "SalI", "KpnI", "SacI", "PstI", "XbaI", "SpeI", "EcoRV", "SmaI",
    "PvuII", "PvuI", "ApaI", "HaeIII", "AluI", "TaqI",
]

_HARIC_KELIMELER = {
    "CLINVAR", "INTERPRO", "UNIPROT", "PUBMED", "STRING", "ALPHAFOLD", "CRISPR",
    "GRNA", "CAS9", "FASTA", "DOMAIN", "DOMAINS", "VARYANT", "MUTASYON", "KLINIK",
    "PATOJEN", "PATOJENIK", "HASTALIK", "ANALIZ", "ANALIZI", "ANALIZINI", "YAP",
    "GETIR", "GOSTER", "HARITA", "HARITASI", "PROTEIN", "PROTEINI", "PROTEININ",
    "GEN", "GENI", "GENIN", "DNA", "RNA", "CDS", "PDB", "PDF", "TXT", "MCP",
    "API", "AA", "BP", "JEL", "AGAROZ", "PLAZMID", "PRIMER", "KLONLAMA", "KASET",
    "VE", "ILE", "ICIN", "BU", "BUNUN", "SONRA", "AYRICA", "HEM", "BIR", "DAHA",
    "RAPOR", "OZETLE", "TARA", "BUL", "ARA", "AC", "CIZ", "ETKILESIM", "AGI",
    "MAKALE", "MAKALELERI", "YAYIN", "LITERATUR", "ATIF", "YENI", "GUNCEL",
}

_PUBMED_KOKLER = (
    "pubmed", "europe", "pmc", "makale", "literatur", "yayin", "calisma",
    "arastir", "ozet", "listele", "getir", "goster", "tara", "hakkin",
    "ilgili", "uzerin", "atif", "guncel", "dostum", "lutfen", "simdi",
    "bunun", "yapar", "misin", "musun", "neler", "nedir", "incele",
    "clinvar", "interpro", "domain", "etkilesim", "string", "alphafold",
    "agaroz", "restriksiyon", "uniprot", "analiz", "cikar", "sonra", "ayrica",
)

_PUBMED_KISA = {
    "en", "cok", "alan", "yeni", "son", "ara", "bul", "bana", "bir",
    "kac", "tane", "ve", "ile", "icin", "bu", "su", "o", "da", "de",
    "agi", "yap", "hem", "bak", "ver", "et",
}

_GORSEL_ARACLAR = {
    "alphafold_3d_yapi_getir",
    "ikili_hizalama_yap",
    "filogenetik_agac_olustur",
    "tam_rapor_calistir",
    "string_etkilesim_agi",
    "sanal_agaroz_jel_simule_et",
    "domain_ve_varyant_analiz_et",
}

_CACHE_IZINLI = {
    "uniprot_canli_ara",
    "pubmed_makale_ara",
    "protein_analiz_et",
    "domain_ve_varyant_analiz_et",
    "string_etkilesim_agi",
    "sanal_agaroz_jel_simule_et",
}


def _fn(arac):
    return getattr(arac, "fn", arac)


def _tr_norm(metin: str) -> str:
    return (metin or "").translate(_TR_HARITA).lower()


def _uniprot_kodu_mu(kod: str) -> bool:
    temiz = (kod or "").strip().upper().split(".")[0]
    return bool(re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}", temiz))


def _cds_kodu_mu(kod: str) -> bool:
    temiz = (kod or "").strip().upper()
    return bool(re.fullmatch(r"(?:NM|XM|NC|LC|AB|AY|DQ|EF|EU|FJ|GQ|GU|HM|HQ|JF|JN|JQ|JX|KC|KF|KJ|KM|KP|KR|KT|KU|KX|KY|MF|MG|MH|MK|MN|MT|MW|MZ|OK|OL|OM|ON|OP|OQ|OR|PP)[A-Z0-9_]*\d+(?:\.\d+)?", temiz))


def _organizma_tespit(mesaj: str) -> str:
    k = _tr_norm(mesaj)
    if any(x in k for x in ["tardigrad", "tardigrat", "ramazzottius"]):
        return "tardigrad"
    if any(x in k for x in ["aksolotl", "aksolot", "ambystoma"]):
        return "aksolotl"
    if any(x in k for x in ["fare", "mouse", "mus musculus"]):
        return "fare"
    if any(x in k for x in ["e. coli", "ecoli", "bakteri"]):
        return "ecoli"
    if any(x in k for x in ["zebra", "danio"]):
        return "zebrafish"
    return "insan"


def _varliklari_cikar(mesaj: str, baglam: dict) -> dict:
    """Mesajdan protein kodlari, CDS kodlari, mutasyonlar, enzimler ve gen sembolunu cikarir."""
    k = _tr_norm(mesaj)
    mutasyonlar = list(dict.fromkeys(
        re.findall(r"\b([ACDEFGHIKLMNPQRSTVWY]\d{1,5}[ACDEFGHIKLMNPQRSTVWY*])\b", mesaj.upper())
    ))
    mut_set = set(mutasyonlar)

    protein_kodlari = []
    cds_kodlari = []
    gen_adaylari = []

    for tok in re.findall(r"[A-Za-z0-9._-]+", mesaj):
        temiz = tok.split("'")[0].split(chr(8217))[0].strip(".,;:!?()[]{}")
        if not temiz:
            continue
        ust = temiz.upper()
        if ust in mut_set or ust in _HARIC_KELIMELER:
            continue
        if _cds_kodu_mu(ust):
            if ust not in cds_kodlari:
                cds_kodlari.append(ust)
        elif _uniprot_kodu_mu(ust) or re.fullmatch(r"[NXWY]P_\d+(?:\.\d+)?", ust):
            if ust not in protein_kodlari:
                protein_kodlari.append(ust)
        elif re.fullmatch(r"[A-Z][A-Z0-9-]{2,9}", ust) and (
            any(c.isdigit() for c in ust)
            or ust in ("DSUP", "BRCA1", "BRCA2", "TP53", "KRAS", "EGFR", "BRAF", "MYC", "SALL4", "OCT4", "SOX2", "NANOG", "FOXP2", "PTEN", "AKT1", "MTOR", "VEGF", "SIRT1", "INS", "APOE", "CFTR", "HBB")
        ):
            if ust not in gen_adaylari:
                gen_adaylari.append(ust)

    bilinen = None
    for anahtar, veri in BILINEN_VARLIKLAR.items():
        if anahtar in k:
            bilinen = veri
            break

    gen_adi = gen_adaylari[0] if gen_adaylari else (bilinen["gen"] if bilinen else baglam.get("gen_adi", ""))
    if bilinen and not protein_kodlari and (not gen_adaylari or gen_adaylari[0].lower() == bilinen["gen"].lower()):
        protein_kodlari.append(bilinen["protein"])
    if bilinen and bilinen["cds"] and not cds_kodlari and (not gen_adaylari or gen_adaylari[0].lower() == bilinen["gen"].lower()):
        cds_kodlari.append(bilinen["cds"])

    enzimler = [e for e in _JEL_ENZIMLER if e.lower() in k]

    yeni_gen_geldi = bool(gen_adaylari) and gen_adaylari[0].upper() != (baglam.get("gen_adi") or "").upper()
    aktif_protein = protein_kodlari[0] if protein_kodlari else ("" if yeni_gen_geldi else baglam.get("protein", ""))
    aktif_cds = cds_kodlari[0] if cds_kodlari else ("" if yeni_gen_geldi else baglam.get("cds", ""))

    return {
        "organizma": _organizma_tespit(mesaj),
        "gen_adi": gen_adi,
        "gen_adaylari": gen_adaylari,
        "protein_kodlari": protein_kodlari,
        "aktif_protein": aktif_protein,
        "cds_kodlari": cds_kodlari,
        "aktif_cds": aktif_cds,
        "mutasyonlar": mutasyonlar,
        "enzimler": enzimler or None,
        "yeni_gen_geldi": yeni_gen_geldi,
    }


def _pubmed_sorgu_hazirla(mesaj: str, varliklar: dict) -> tuple[str, str]:
    k = _tr_norm(mesaj)
    sirala = "atif" if any(x in k for x in ["atif", "onemli", "populer", "temel"]) else (
        "yeni" if any(x in k for x in ["yeni", "guncel", "son "]) else "alaka"
    )
    if varliklar["gen_adi"]:
        parcalar = [varliklar["gen_adi"]]
        if varliklar["mutasyonlar"]:
            parcalar.append(varliklar["mutasyonlar"][0])
        elif "tardigrad" in k or "tardigrat" in k:
            parcalar.insert(0, "tardigrade")
        return " ".join(parcalar), sirala

    kelimeler = re.findall(r"[A-Za-z0-9._-]+", k)
    temiz = []
    for w in kelimeler:
        if len(w) <= 1 or w in _PUBMED_KISA or any(w.startswith(kok) for kok in _PUBMED_KOKLER):
            continue
        if w.startswith("tardigra"):
            w = "tardigrade"
        elif w.startswith("aksolot"):
            w = "axolotl"
        elif w.startswith("kanser"):
            w = "cancer"
        elif w.startswith("radyasyon"):
            w = "radiation"
        temiz.append(w)
    return " ".join(temiz).strip(), sirala


def _guvenli_protein_analiz(kod_str: str) -> dict:
    """Hem NCBI hem UniProt kodlariyla sorunsuz fizikokimyasal analiz yapar."""
    try:
        return _fn(protein_analiz_et)(kod_str)
    except Exception:
        temiz = kod_str.strip().split(".")[0]
        url = f"https://rest.uniprot.org/uniprotkb/{temiz}.fasta"
        req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/8.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            ham = resp.read().decode("utf-8")
        satirlar = [s.strip() for s in ham.splitlines() if s.strip()]
        baslik = satirlar[0][1:] if satirlar and satirlar[0].startswith(">") else temiz
        sekans = "".join(s for s in satirlar if not s.startswith(">"))
        return fizikokimyasal_analiz(sekans, temiz, baslik[:120], "UniProtKB")


def plan_olustur(mesaj: str, proje_id: str = "genel", db: DepoYoneticisi = varsayilan_depo) -> list[dict]:
    """Kullanicinin mesajini 0 ile 5 adimlik yurutulebilir bir MCP planina donusturur."""
    baglam = db.baglam_oku(proje_id)
    belgeler = db.belgeleri_getir(proje_id, metin_dahil=False)
    k = _tr_norm(mesaj)
    v = _varliklari_cikar(mesaj, baglam)
    adimlar = []

    def ekle(arac: str, baslik: str, params: dict):
        if any(a["arac"] == arac and a["params"] == params for a in adimlar):
            return
        adimlar.append({"arac": arac, "baslik": baslik, "params": params})

    if (belgeler or baglam.get("aktif_belge_metin")) and any(x in k for x in [
        "pdf", "belge", "dokuman", "yukledigim", "dosya", "bu makale", "notlar", "metinde", "raporda"
    ]):
        ekle("yerel_belge_rag", "Proje belgeleri taraniyor (RAG)", {"soru": mesaj})

    niyet_uniprot = any(x in k for x in ["uniprot", "bul", "kimlik", "accession", "nedir bu gen"])
    niyet_domain = any(x in k for x in ["clinvar", "interpro", "domain", "klinik varyant", "patojen", "hastalik iliski", "hangi domain", "hangi bolge"])
    niyet_string = any(x in k for x in ["string", "etkilesim", "partner", "yolak", "protein agi", "agini cikar", "agi ciz"])
    niyet_pubmed = any(x in k for x in ["pubmed", "makale", "literatur", "yayin", "atif"])
    niyet_3d = any(x in k for x in ["3d", "alphafold", "uc boyut", "yapi", "yapisi", "yapisini"])
    niyet_mutasyon = bool(v["mutasyonlar"]) and any(x in k for x in ["mutasyon", "simule", "degisim", "fizikokimyasal"]) and not (niyet_domain and "fizikokimyasal" not in k and "simule" not in k)
    niyet_jel = any(x in k for x in ["agaroz", "elektroforez", "sanal jel", "jel sim", "jelini", "jel ciz", "jel yap", "kesim harita", "restriksiyon harita"])
    niyet_crispr = any(x in k for x in ["crispr", "grna", "cas9", "rehber rna"])
    niyet_klon = any(x in k for x in ["klonlama", "kaset", "6xhis", "kozak"])
    niyet_dna = any(x in k for x in ["kodon", "primer", "pcr", "optimize"])
    niyet_hizala = any(x in k for x in ["hizala", "kiyasla", "karsilastir", "blosum"]) and len(v["protein_kodlari"]) >= 2
    niyet_filogeni = any(x in k for x in ["filogen", "evrimsel", "upgma"]) and len(v["protein_kodlari"]) >= 3
    niyet_fiziko = any(x in k for x in ["fizikokimyasal", "pi degeri", "gravy", "kararsizlik", "protein analiz", "proteini analiz", "proteinini analiz"]) or (
        "analiz" in k and not any([niyet_domain, niyet_string, niyet_pubmed, niyet_3d, niyet_jel, niyet_crispr, niyet_klon, niyet_dna, niyet_hizala, niyet_filogeni])
    )

    hedef_gen = v["gen_adi"]
    aktif_protein = v["aktif_protein"]
    aktif_cds = v["aktif_cds"]

    protein_kodu_gerekli = any([niyet_uniprot, niyet_3d, niyet_fiziko, niyet_mutasyon])
    if hedef_gen and (niyet_uniprot or (protein_kodu_gerekli and not aktif_protein)):
        ekle(
            "uniprot_canli_ara",
            f"UniProt canli arama: {hedef_gen}",
            {"sorgu": hedef_gen, "organizma": v["organizma"], "adet": 3},
        )
        if not aktif_protein:
            aktif_protein = "$UNIPROT"

    if niyet_fiziko and aktif_protein:
        ekle("protein_analiz_et", f"Fizikokimyasal analiz: {aktif_protein}", {"ncbi_kodu": aktif_protein})

    if niyet_hizala:
        ekle("ikili_hizalama_yap", f"BLOSUM62 hizalama: {v['protein_kodlari'][0]} vs {v['protein_kodlari'][1]}", {
            "protein1_kodu": v["protein_kodlari"][0],
            "protein2_kodu": v["protein_kodlari"][1],
            "proje_adi": f"{proje_id}_Hizalama",
        })

    if niyet_filogeni:
        ekle("filogenetik_agac_olustur", f"UPGMA filogenetik agac ({len(v['protein_kodlari'])} protein)", {
            "protein_kodlari": v["protein_kodlari"],
            "proje_adi": f"{proje_id}_Filogeni",
        })

    if niyet_mutasyon and aktif_protein and v["mutasyonlar"]:
        ekle("nokta_mutasyonu_simule_et", f"Nokta mutasyonu: {','.join(v['mutasyonlar'])}", {
            "ncbi_kodu": aktif_protein,
            "mutasyonlar": v["mutasyonlar"],
        })

    if niyet_domain and (hedef_gen or aktif_protein):
        mut_str = v["mutasyonlar"][0] if v["mutasyonlar"] else ""
        hedef_str = hedef_gen or aktif_protein
        ekle("domain_ve_varyant_analiz_et", f"ClinVar & InterPro: {hedef_str} {mut_str}".strip(), {
            "hedef": hedef_str,
            "mutasyon": mut_str,
        })

    if niyet_3d and aktif_protein:
        ekle("alphafold_3d_yapi_getir", f"AlphaFold 3D yapi: {aktif_protein}", {"uniprot_kodu": aktif_protein})

    if niyet_string and (hedef_gen or aktif_protein):
        hedef_str = hedef_gen or aktif_protein
        ekle("string_etkilesim_agi", f"STRING-db etkilesim agi: {hedef_str}", {
            "protein_veya_gen": hedef_str,
            "organizma": v["organizma"],
            "partner_sayisi": 10,
        })

    if niyet_jel and aktif_cds:
        ekle("sanal_agaroz_jel_simule_et", f"Sanal agaroz jel: {aktif_cds}", {
            "cds_kodu": aktif_cds,
            "enzimler": v["enzimler"],
            "vektor_bp": 5400,
        })

    if niyet_crispr and aktif_cds:
        ekle("crispr_grna_tasarla_araci", f"CRISPR gRNA tasarimi: {aktif_cds}", {"cds_kodu": aktif_cds, "en_iyi_adet": 5})

    if niyet_klon and aktif_cds:
        org = "e_coli" if v["organizma"] == "ecoli" else "h_sapiens"
        ekle("klonlama_kaseti_tasarla", f"Klonlama kaseti: {aktif_cds}", {
            "cds_kodu": aktif_cds,
            "hedef_organizma": org,
            "proje_adi": f"{proje_id}_Kaset",
            "his_tag_ekle": True,
        })

    if niyet_dna and aktif_cds and not niyet_klon:
        org = "e_coli" if v["organizma"] == "ecoli" else "h_sapiens"
        ekle("dna_optimize_ve_primer_tasarla", f"DNA optimizasyon & primer: {aktif_cds}", {
            "cds_kodu": aktif_cds,
            "hedef_organizma": org,
            "proje_adi": f"{proje_id}_DNA",
        })

    if niyet_pubmed:
        sorgu, sirala = _pubmed_sorgu_hazirla(mesaj, v)
        if sorgu:
            ekle("pubmed_makale_ara", f"PubMed tarama: {sorgu}", {"sorgu": sorgu, "adet": 4, "sirala": sirala})

    return adimlar[:5]


def _cikti_dosyasi_bul(sonuc) -> tuple[str, str]:
    if not isinstance(sonuc, dict):
        return "", ""
    for anahtar in ("domain_grafigi", "jel_grafigi", "ag_grafigi", "etkilesimli_3d_html", "grafik", "rapor_yolu"):
        deger = sonuc.get(anahtar)
        if isinstance(deger, str) and deger:
            dosya_adi = os.path.basename(deger)
            tam_yol = deger if os.path.isfile(deger) else os.path.join(CIKTILAR_DIR, dosya_adi)
            return dosya_adi, tam_yol if os.path.isfile(tam_yol) else ""
    return "", ""


def _arac_cagir(arac_adi: str, params: dict, proje_id: str, db: DepoYoneticisi):
    if arac_adi == "yerel_belge_rag":
        belgeler = db.belgeleri_getir(proje_id, metin_dahil=True)
        baglam = db.baglam_oku(proje_id)
        if not belgeler and baglam.get("aktif_belge_metin"):
            belgeler = [{"dosya_adi": baglam.get("aktif_belge_ad", "Yuklu Belge"), "metin": baglam["aktif_belge_metin"]}]
        pasaj_listesi = []
        for b in belgeler[:5]:
            p = pdf_alakali_parcalari_sec(b["metin"], params.get("soru", ""), 850, 2)
            if p:
                pasaj_listesi.append(f"=== KAYNAK: {b['dosya_adi']} ===\n{p}")
        return {"belge_sayisi": len(belgeler), "pasajlar": "\n\n".join(pasaj_listesi)}

    if arac_adi == "protein_analiz_et":
        return _guvenli_protein_analiz(params["ncbi_kodu"])

    if arac_adi == "alphafold_3d_yapi_getir":
        temiz = str(params["uniprot_kodu"]).split(".")[0]
        return _fn(alphafold_3d_yapi_getir)(temiz)

    harita = {
        "uniprot_canli_ara": uniprot_canli_ara,
        "domain_ve_varyant_analiz_et": domain_ve_varyant_analiz_et,
        "string_etkilesim_agi": string_etkilesim_agi,
        "pubmed_makale_ara": pubmed_makale_ara,
        "sanal_agaroz_jel_simule_et": sanal_agaroz_jel_simule_et,
        "crispr_grna_tasarla_araci": crispr_grna_tasarla_araci,
        "klonlama_kaseti_tasarla": klonlama_kaseti_tasarla,
        "dna_optimize_ve_primer_tasarla": dna_optimize_ve_primer_tasarla,
        "nokta_mutasyonu_simule_et": nokta_mutasyonu_simule_et,
        "ikili_hizalama_yap": ikili_hizalama_yap,
        "filogenetik_agac_olustur": filogenetik_agac_olustur,
        "tam_rapor_calistir": tam_rapor_calistir,
    }
    if arac_adi not in harita:
        raise ValueError(f"Bilinmeyen arac: {arac_adi}")
    return _fn(harita[arac_adi])(**params)


def plan_yurut_akis(mesaj: str, proje_id: str = "genel", db: DepoYoneticisi = varsayilan_depo, onbellek_kullan: bool = True):
    """
    Generator: Plan adimlarini canli olaylar (SSE uyumlu) halinde yurutur.
    Olay turleri: plan_hazir, adim_basladi, adim_tamamlandi, adim_hata, tamamlandi
    """
    adimlar = plan_olustur(mesaj, proje_id, db)
    toplam = len(adimlar)
    yield {
        "olay": "plan_hazir",
        "proje_id": proje_id,
        "toplam_adim": toplam,
        "adimlar": [{"no": i + 1, "arac": a["arac"], "baslik": a["baslik"]} for i, a in enumerate(adimlar)],
    }

    dinamik = {"UNIPROT": ""}
    sonuclar = []
    gorsel_guncelle = False

    for idx, adim in enumerate(adimlar, 1):
        arac = adim["arac"]
        params = dict(adim["params"])
        for p_k, p_v in list(params.items()):
            if p_v == "$UNIPROT":
                params[p_k] = dinamik["UNIPROT"] or db.baglam_oku(proje_id).get("protein", "")

        baslik = adim["baslik"].replace("$UNIPROT", dinamik["UNIPROT"] or "protein")
        yield {"olay": "adim_basladi", "adim": idx, "toplam": toplam, "arac": arac, "baslik": baslik}

        t0 = time.time()
        onbellekten = False
        try:
            cache_k = db.cache_anahtar_uret(arac, params)
            sonuc = None
            if onbellek_kullan and arac in _CACHE_IZINLI:
                aday = db.cache_getir(cache_k, max_yas_saniye=86400)
                if aday is not None:
                    d_ad, d_yol = _cikti_dosyasi_bul(aday)
                    if (arac not in _GORSEL_ARACLAR) or (d_yol and os.path.isfile(d_yol)):
                        sonuc = aday
                        onbellekten = True

            if sonuc is None:
                sonuc = _arac_cagir(arac, params, proje_id, db)
                if onbellek_kullan and arac in _CACHE_IZINLI and isinstance(sonuc, dict) and "hata" not in sonuc:
                    db.cache_kaydet(cache_k, sonuc)

            sure_ms = int((time.time() - t0) * 1000)

            if arac == "uniprot_canli_ara" and isinstance(sonuc, dict) and sonuc.get("en_iyi_kod"):
                dinamik["UNIPROT"] = sonuc["en_iyi_kod"]
                db.baglam_yaz(proje_id, "protein", sonuc["en_iyi_kod"])
                if sonuc.get("en_iyi_kayit", {}).get("gen"):
                    db.baglam_yaz(proje_id, "gen_adi", sonuc["en_iyi_kayit"]["gen"])
            elif arac == "domain_ve_varyant_analiz_et" and isinstance(sonuc, dict):
                if sonuc.get("uniprot_kodu"):
                    dinamik["UNIPROT"] = sonuc["uniprot_kodu"]
                    db.baglam_yaz(proje_id, "protein", sonuc["uniprot_kodu"])
                if sonuc.get("gen_adi"):
                    db.baglam_yaz(proje_id, "gen_adi", sonuc["gen_adi"])
            elif arac in ("sanal_agaroz_jel_simule_et", "crispr_grna_tasarla_araci", "klonlama_kaseti_tasarla", "dna_optimize_ve_primer_tasarla"):
                if params.get("cds_kodu"):
                    db.baglam_yaz(proje_id, "cds", str(params["cds_kodu"]))

            d_ad, d_yol = _cikti_dosyasi_bul(sonuc)
            if arac in _GORSEL_ARACLAR and d_ad:
                gorsel_guncelle = True

            ozet_metin = json.dumps(sonuc, ensure_ascii=False, default=str)[:320]
            kayit = db.deney_kaydet(proje_id, arac, params, "ok", ozet_metin, d_ad, d_yol)

            sonuclar.append({
                "adim": idx,
                "arac": arac,
                "baslik": baslik,
                "durum": "ok",
                "onbellekten": onbellekten,
                "sure_ms": sure_ms,
                "cikti_dosyasi": d_ad,
                "sha256": kayit["sha256"],
                "veri": sonuc,
            })
            yield {
                "olay": "adim_tamamlandi",
                "adim": idx,
                "toplam": toplam,
                "arac": arac,
                "baslik": baslik,
                "onbellekten": onbellekten,
                "sure_ms": sure_ms,
                "cikti_dosyasi": d_ad,
            }
        except Exception as e:
            sure_ms = int((time.time() - t0) * 1000)
            db.deney_kaydet(proje_id, arac, params, "hata", str(e))
            sonuclar.append({
                "adim": idx,
                "arac": arac,
                "baslik": baslik,
                "durum": "hata",
                "sure_ms": sure_ms,
                "hata": str(e),
            })
            yield {
                "olay": "adim_hata",
                "adim": idx,
                "toplam": toplam,
                "arac": arac,
                "baslik": baslik,
                "hata": str(e),
            }

    yield {
        "olay": "tamamlandi",
        "proje_id": proje_id,
        "sonuclar": sonuclar,
        "gorsel_guncelle": gorsel_guncelle,
    }


def _sonuc_sikistir(arac: str, veri) -> dict:
    """LLM baglamini tasirmadan en kritik bilimsel kanitlari (PMID, VCV, skor, domain) korur."""
    if not isinstance(veri, dict):
        return {"ham": str(veri)[:600]}
    if arac == "pubmed_makale_ara":
        return {
            "toplam": veri.get("toplam_bulunan", 0),
            "makaleler": [
                {
                    "yil": m.get("yil"),
                    "pmid": m.get("pmid"),
                    "atif": m.get("atif_sayisi"),
                    "dergi": m.get("dergi"),
                    "baslik": m.get("baslik"),
                    "ozet": (m.get("ozet") or "")[:120],
                }
                for m in (veri.get("makaleler") or [])[:3]
            ],
        }
    if arac == "domain_ve_varyant_analiz_et":
        return {
            "gen": veri.get("gen_adi"),
            "uniprot": veri.get("uniprot_kodu"),
            "uzunluk_aa": veri.get("uzunluk_aa"),
            "mutasyon": veri.get("mutasyon"),
            "etkilenen_domainler": veri.get("etkilenen_domainler"),
            "clinvar": (veri.get("clinvar_varyantlari") or [])[:3],
            "grafik": veri.get("domain_grafigi"),
        }
    if arac == "string_etkilesim_agi":
        liste = []
        for anahtar in (
            "etkilesimler", "partnerler", "en_guclu_partnerler",
            "partner_listesi", "komsu_proteinler", "baglantilar",
            "dugumler", "sonuclar",
        ):
            aday = veri.get(anahtar)
            if isinstance(aday, list) and aday:
                liste = aday
                break
        if not liste:
            for k_v in veri.values():
                if isinstance(k_v, list) and k_v and isinstance(k_v[0], (dict, str)):
                    liste = k_v
                    break
        return {
            "hedef": veri.get("hedef_protein") or veri.get("hedef") or veri.get("protein") or veri.get("sorgu") or veri.get("gen"),
            "partnerler": liste[:10],
            "grafik": veri.get("ag_grafigi") or veri.get("grafik"),
        }
    if arac == "uniprot_canli_ara":
        ham_kayit = veri.get("en_iyi_kayit") or {}
        temiz_kayit = {}
        if isinstance(ham_kayit, dict):
            for k_ad, k_deg in ham_kayit.items():
                if isinstance(k_deg, str):
                    k_deg = re.sub(r"\s*\([^)]*PubMed:[^)]*\)", "", k_deg)
                    k_deg = re.sub(r"PubMed:\d+[,;\s]*", "", k_deg)
                    k_deg = re.sub(r"\s*\([^)]*PubMed[^)]*$", "", k_deg).strip()
                    temiz_kayit[k_ad] = (k_deg[:200] + "...") if len(k_deg) > 200 else k_deg
                else:
                    temiz_kayit[k_ad] = k_deg
        return {
            "en_iyi_kod": veri.get("en_iyi_kod"),
            "kayit": temiz_kayit,
        }
    if arac == "yerel_belge_rag":
        return {"pasajlar": (veri.get("pasajlar") or "")[:2600]}
    ham = json.dumps(veri, ensure_ascii=False, default=str)
    if len(ham) <= 1200:
        return veri
    return {"ozet": ham[:1100]}


def sonuclardan_llm_prompt_hazirla(mesaj: str, sonuclar: list[dict]) -> str:
    """Cok adimli arac sonuclarindan sifir halusinasyonlu Turkce rapor promptu olusturur."""
    if not sonuclar:
        return mesaj
    paket = []
    for s in sonuclar:
        if s["durum"] == "ok":
            paket.append({
                "adim": s["adim"],
                "arac": s["arac"],
                "onbellekten": s.get("onbellekten", False),
                "veri": _sonuc_sikistir(s["arac"], s["veri"]),
            })
        else:
            paket.append({"adim": s["adim"], "arac": s["arac"], "hata": s.get("hata", "Bilinmeyen hata")})

    veri_json = json.dumps(paket, ensure_ascii=False, default=str)[:3600]
    return (
        f"Kullanici istegi: {mesaj}\n\n"
        f"Calistirilan cok adimli gercek laboratuvar sonuclari:\n{veri_json}\n\n"
        "KURALLAR:\n"
        "1. SADECE yukaridaki gercek arac sonuclarina dayanarak akici, profesyonel ve derli toplu bir Turkce rapor yaz.\n"
        "2. PubMed varsa tam yil, dergi, atif sayisi ve PMID belirt; ClinVar varsa VCV kodu, klinik onem ve etkilenen domaini belirt.\n"
        "3. ASLA verilerde olmayan gen, makale, yil, dergi veya sayi uydurma. Baska bir projedeki/onceki bir geni karistirma.\n"
        "4. Hata veren adim varsa durustce belirt."
    )
