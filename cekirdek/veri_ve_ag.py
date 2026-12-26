"""
Biyo-Jarvis v6.5 - Canli UniProt Arama ve STRING-db Etkilesim Agi Motoru
Standart Python kutuphaneleri ile sifir ek bagimlilikla calisir.
"""

import json
import os
import re
import urllib.parse
import urllib.request

ORGANIZMA_TAXON = {
    "insan": ("9606", "Homo sapiens"),
    "human": ("9606", "Homo sapiens"),
    "homo sapiens": ("9606", "Homo sapiens"),
    "h_sapiens": ("9606", "Homo sapiens"),
    "fare": ("10090", "Mus musculus"),
    "mouse": ("10090", "Mus musculus"),
    "mus musculus": ("10090", "Mus musculus"),
    "sican": ("10116", "Rattus norvegicus"),
    "rat": ("10116", "Rattus norvegicus"),
    "e. coli": ("511145", "Escherichia coli"),
    "ecoli": ("511145", "Escherichia coli"),
    "bakteri": ("511145", "Escherichia coli"),
    "maya": ("4932", "Saccharomyces cerevisiae"),
    "yeast": ("4932", "Saccharomyces cerevisiae"),
    "zebra baligi": ("7955", "Danio rerio"),
    "drosophila": ("7227", "Drosophila melanogaster"),
    "arabidopsis": ("3702", "Arabidopsis thaliana"),
}


def _taxon_bul(organizma: str) -> tuple[str, str]:
    metin = (organizma or "insan").strip().lower()
    if metin.isdigit():
        return metin, metin
    for anahtar, deger in ORGANIZMA_TAXON.items():
        if anahtar in metin:
            return deger
    return "9606", "Homo sapiens"


def uniprot_ara(sorgu: str, organizma: str = "insan", adet: int = 3) -> dict:
    """Gen veya protein adini UniProtKB uzerinde canli arar (reviewed/Swiss-Prot oncelikli)."""
    temiz_sorgu = sorgu.strip()
    if not temiz_sorgu:
        raise ValueError("Arama sorgusu bos olamaz.")

    taxon_id = ""
    org_metin = (organizma or "").strip().lower()
    if org_metin and org_metin not in ("hepsi", "all", "tumu", "t?m?"):
        if "tardigrad" in org_metin or "ramazzottius" in org_metin:
            taxon_id = "947166"
        elif "aksolotl" in org_metin or "axolotl" in org_metin:
            taxon_id = "8296"
        else:
            taxon_id, _ = _taxon_bul(org_metin)

    def _sorgula(q: str):
        params = urllib.parse.urlencode({"query": q, "format": "json", "size": adet})
        url = f"https://rest.uniprot.org/uniprotkb/search?{params}"
        req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/6.5"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            return json.loads(resp.read().decode("utf-8")).get("results", [])

    # 1. Oncelik: Swiss-Prot (reviewed) + gen adi + organizma
    aday_sorgular = []
    if taxon_id:
        aday_sorgular.append(f"(gene_exact:{temiz_sorgu} OR {temiz_sorgu}) AND organism_id:{taxon_id} AND reviewed:true")
        aday_sorgular.append(f"{temiz_sorgu} AND organism_id:{taxon_id}")
    aday_sorgular.append(f"(gene_exact:{temiz_sorgu} OR {temiz_sorgu}) AND reviewed:true")
    aday_sorgular.append(temiz_sorgu)

    sonuclar = []
    for q in aday_sorgular:
        try:
            sonuclar = _sorgula(q)
            if sonuclar:
                break
        except Exception:
            continue

    if not sonuclar:
        raise ValueError(f"UniProt uzerinde '{temiz_sorgu}' icin kayit bulunamadi.")

    kayitlar = []
    for item in sonuclar[:adet]:
        acc = item.get("primaryAccession", "")
        genler = [g.get("geneName", {}).get("value", "") for g in item.get("genes", []) if g.get("geneName")]
        desc = item.get("proteinDescription", {})
        rec = desc.get("recommendedName") or (desc.get("submissionNames") or [{}])[0]
        protein_adi = rec.get("fullName", {}).get("value", acc)
        tur = item.get("organism", {}).get("scientificName", "Bilinmiyor")
        uzunluk = item.get("sequence", {}).get("length", 0)
        reviewed = "Swiss-Prot" in item.get("entryType", "")

        islev = ""
        for c in item.get("comments", []):
            if c.get("commentType") == "FUNCTION" and c.get("texts"):
                islev = c["texts"][0].get("value", "")[:260]
                break

        kayitlar.append({
            "uniprot_kodu": acc,
            "gen": genler[0] if genler else "",
            "protein_adi": protein_adi,
            "organizma": tur,
            "uzunluk_aa": uzunluk,
            "onayli_swissprot": reviewed,
            "islev_ozeti": islev,
        })

    return {
        "sorgu": temiz_sorgu,
        "en_iyi_kod": kayitlar[0]["uniprot_kodu"],
        "en_iyi_kayit": kayitlar[0],
        "tum_sonuclar": kayitlar,
    }


def string_etkilesim_agi_getir(
    protein_veya_gen: str,
    organizma: str = "insan",
    partner_sayisi: int = 10,
    cikti_klasoru: str = "ciktilar",
) -> dict:
    """STRING-db uzerinden protein-protein etkilesim partnerlerini ceker ve yuksek cozunurluklu ag grafigi (PNG) indirir."""
    os.makedirs(cikti_klasoru, exist_ok=True)
    hedef = protein_veya_gen.strip().split(".")[0]
    taxon_id, tur_adi = _taxon_bul(organizma)
    partner_sayisi = max(3, min(int(partner_sayisi), 20))

    # 1. Etkilesim partnerleri JSON
    json_params = urllib.parse.urlencode({
        "identifiers": hedef,
        "species": taxon_id,
        "limit": partner_sayisi,
        "caller_identity": "BiyoJarvis_v6_5",
    })
    json_url = f"https://string-db.org/api/json/interaction_partners?{json_params}"
    req = urllib.request.Request(json_url, headers={"User-Agent": "Biyo-Jarvis/6.5"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        ham_liste = json.loads(resp.read().decode("utf-8"))

    if not ham_liste:
        raise ValueError(f"STRING-db icinde '{hedef}' ({tur_adi}) icin etkilesim bulunamadi.")

    partnerler = []
    gorulen = set()
    merkez_ad = ham_liste[0].get("preferredName_A", hedef)
    for row in ham_liste:
        a = row.get("preferredName_A", "")
        b = row.get("preferredName_B", "")
        partner = b if a.upper() == merkez_ad.upper() else a
        if partner and partner not in gorulen:
            gorulen.add(partner)
            partnerler.append({
                "partner": partner,
                "toplam_skor": round(float(row.get("score", 0.0)), 3),
                "deneysel_skor": round(float(row.get("escore", 0.0)), 3),
                "veritabani_skor": round(float(row.get("dscore", 0.0)), 3),
            })

    partnerler.sort(key=lambda x: x["toplam_skor"], reverse=True)

    # 2. Yuksek cozunurluklu PNG ag grafigi indir
    temiz_dosya_adi = re.sub(r"[^a-zA-Z0-9_-]", "_", merkez_ad.lower())
    png_adi = f"biyo_jarvis_string_{temiz_dosya_adi}.png"
    png_yolu = os.path.join(cikti_klasoru, png_adi)

    img_params = urllib.parse.urlencode({
        "identifiers": merkez_ad,
        "species": taxon_id,
        "add_color_nodes": partner_sayisi,
        "network_flavor": "confidence",
        "caller_identity": "BiyoJarvis_v6_5",
    })
    img_url = f"https://string-db.org/api/highres_image/network?{img_params}"
    try:
        img_req = urllib.request.Request(img_url, headers={"User-Agent": "Biyo-Jarvis/6.5"})
        with urllib.request.urlopen(img_req, timeout=30) as img_resp:
            with open(png_yolu, "wb") as f:
                f.write(img_resp.read())
    except Exception:
        # Yedek standart cozunurluklu endpoint
        fallback_url = f"https://string-db.org/api/image/network?{img_params}"
        img_req = urllib.request.Request(fallback_url, headers={"User-Agent": "Biyo-Jarvis/6.5"})
        with urllib.request.urlopen(img_req, timeout=30) as img_resp:
            with open(png_yolu, "wb") as f:
                f.write(img_resp.read())

    return {
        "hedef_protein": merkez_ad,
        "organizma": tur_adi,
        "taxon_id": taxon_id,
        "partner_sayisi": len(partnerler),
        "en_guclu_partnerler": partnerler[:8],
        "ag_grafigi": png_adi,
        "ag_grafigi_yolu": png_yolu,
    }
