"""
Biyo-Jarvis v5.0 - Nokta Mutasyonu Simulatoru ve Klonlama Kaseti Tasarim Motoru
"""

import os
import re
from Bio.SeqUtils.ProtParam import ProteinAnalysis

GECERLI_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Standart sentetik biyoloji parcalari (5' -> 3')
ECORI = "GAATTC"
NOTI = "GCGGCCGC"
KOZAK_INSAN = "GCCACC"
RBS_ECOLI = "AGGAGGTAACAA"
HIS6_ETIKET = "CACCATCACCATCACCAT"
STOP_KODONU = "TGA"


def _profil_hesapla(dizi: str) -> dict:
    temiz = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", dizi.upper())
    analiz = ProteinAnalysis(temiz)
    return {
        "uzunluk_aa": len(temiz),
        "molekuler_agirlik_da": round(analiz.molecular_weight(), 2),
        "pi": round(analiz.isoelectric_point(), 3),
        "gravy": round(analiz.gravy(), 3),
        "kararsizlik_indeksi": round(analiz.instability_index(), 2),
    }


def nokta_mutasyonu_uygula(protein_dizisi: str, mutasyonlar: list[str]) -> dict:
    """
    Ornek mutasyon formati: ['K400E', 'R410A'] (1-tabanli pozisyon).
    Orijinal ve mutant proteinin fizikokimyasal farklarini hesaplar.
    """
    orj = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", protein_dizisi.upper())
    mutant_liste = list(orj)
    uygulananlar = []
    uyarilar = []

    for m in mutasyonlar:
        kod = m.strip().upper()
        eslesme = re.fullmatch(r"([A-Z])(\d+)([A-Z])", kod)
        if not eslesme:
            uyarilar.append(f"Gecersiz format atlandi: {m} (Orn: K400E)")
            continue

        beklenen_aa, poz_str, yeni_aa = eslesme.group(1), eslesme.group(2), eslesme.group(3)
        poz = int(poz_str)
        if poz < 1 or poz > len(orj):
            uyarilar.append(f"Pozisyon aralik disi: {kod} (Uzunluk: {len(orj)} AA)")
            continue
        if yeni_aa not in GECERLI_AA:
            uyarilar.append(f"Gecersiz hedef amino asit: {kod}")
            continue

        gercek_aa = mutant_liste[poz - 1]
        if gercek_aa != beklenen_aa:
            uyarilar.append(
                f"{kod} uyarisi: {poz}. pozisyonda '{beklenen_aa}' yerine '{gercek_aa}' vardi; '{yeni_aa}' yapildi."
            )

        mutant_liste[poz - 1] = yeni_aa
        uygulananlar.append(f"{gercek_aa}{poz}{yeni_aa}")

    mutant_dizi = "".join(mutant_liste)
    orj_p = _profil_hesapla(orj)
    mut_p = _profil_hesapla(mutant_dizi)

    return {
        "uygulanan_mutasyonlar": uygulananlar,
        "uyarilar": uyarilar,
        "orijinal": orj_p,
        "mutant": mut_p,
        "degisim_delta": {
            "delta_pi": round(mut_p["pi"] - orj_p["pi"], 3),
            "delta_gravy": round(mut_p["gravy"] - orj_p["gravy"], 3),
            "delta_kararsizlik": round(mut_p["kararsizlik_indeksi"] - orj_p["kararsizlik_indeksi"], 2),
            "delta_agirlik_da": round(mut_p["molekuler_agirlik_da"] - orj_p["molekuler_agirlik_da"], 2),
        },
    }


def klonlama_kaseti_olustur(
    cds_dna: str,
    hedef_organizma: str,
    proje_adi: str,
    cikti_klasoru: str,
    his_tag_ekle: bool = True,
) -> dict:
    """EcoRI + Kozak/RBS + CDS + opsiyonel 6xHis + Stop + NotI klonlama kaseti uretir."""
    os.makedirs(cikti_klasoru, exist_ok=True)
    temiz_cds = re.sub(r"[^ACGT]", "", cds_dna.upper())

    # Eger CDS sonunda stop kodonu varsa ve 6xHis eklenecekse stop kodonunu cikar
    stop_kodonlari = ("TAA", "TAG", "TGA")
    govde = temiz_cds[:-3] if (len(temiz_cds) >= 3 and temiz_cds[-3:] in stop_kodonlari) else temiz_cds

    org = hedef_organizma.strip().lower()
    if org == "e_coli":
        duzenleyici_ad = "RBS_ShineDalgarno"
        duzenleyici_dizi = RBS_ECOLI
        vektor_onerisi = "pET-28a(+) / T7 Promotor"
    else:
        duzenleyici_ad = "Kozak_Konsensus"
        duzenleyici_dizi = KOZAK_INSAN
        vektor_onerisi = "pcDNA3.1(+) / CMV veya CAG Promotor"

    etiket = HIS6_ETIKET if his_tag_ekle else ""
    kaset = ECORI + duzenleyici_dizi + govde + etiket + STOP_KODONU + NOTI
    gc_orani = round((kaset.count("G") + kaset.count("C")) / len(kaset) * 100.0, 2)

    dosya_adi = f"biyo_jarvis_kaset_{proje_adi.lower().replace(' ', '_')}_{org}.fasta"
    dosya_yolu = os.path.join(cikti_klasoru, dosya_adi)
    with open(dosya_yolu, "w", encoding="utf-8") as f:
        f.write(f">{proje_adi}_KlonlamaKaseti_{org} | {len(kaset)}bp | GC={gc_orani}%\n")
        for i in range(0, len(kaset), 80):
            f.write(kaset[i : i + 80] + "\n")

    return {
        "proje_adi": proje_adi,
        "hedef_organizma": org,
        "onerilen_vektor": vektor_onerisi,
        "kaset_mimarisi": f"5'-[EcoRI]-[{duzenleyici_ad}]-[CDS:{len(govde)}bp]-{'[6xHis]-' if his_tag_ekle else ''}[TGA]-[NotI]-3'",
        "toplam_uzunluk_bp": len(kaset),
        "kaset_gc_yuzde": gc_orani,
        "fasta_dosyasi": dosya_yolu,
    }