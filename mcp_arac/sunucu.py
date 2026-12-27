"""
Biyo-Jarvis v5.0 - FastMCP Sunucusu (AnythingLLM & Ajan Uyumlu)
9 standart sentetik biyoloji ve biyoinformatik aracini disari acar.
"""

import contextlib
import os
import sys

PROJE_KOKU = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if PROJE_KOKU not in sys.path:
    sys.path.insert(0, PROJE_KOKU)

from fastmcp import FastMCP
from cekirdek.ncbi_ve_protein import (
    ncbi_protein_cek,
    ncbi_cds_cek,
    fizikokimyasal_analiz,
    ikili_hizalama_blosum62,
    coklu_tur_hesapla,
    fasta_kaydet,
)
from cekirdek.dna_tasarim import dna_optimize_et, restriksiyon_tara, primer_tasarla_pro
from cekirdek.crispr_ve_yapi import crispr_grna_tasarla, alphafold_3d_cek
from cekirdek.mutasyon_ve_klonlama import nokta_mutasyonu_uygula, klonlama_kaseti_olustur
from cekirdek.veri_ve_ag import uniprot_ara, string_etkilesim_agi_getir
from cekirdek.literatur import pubmed_ara
from cekirdek.sanal_jel import sanal_jel_ve_harita_olustur
from cekirdek.varyant_ve_domain import domain_ve_varyant_analiz
from rapor.html_rapor import html_rapor_olustur, filogenetik_rapor_olustur

CIKTI_KLASORU = os.path.join(PROJE_KOKU, "ciktilar")
mcp = FastMCP("Biyo-Jarvis")


def _organizma_duzelt(hedef: str) -> str:
    """Yapay zekanin yazdigi organizma adlarini DNA Chisel tablo adina cevirir."""
    metin = (hedef or "").strip().lower().replace(" ", "_").replace("-", "_")
    harita = {
        "insan": "h_sapiens",
        "human": "h_sapiens",
        "homo_sapiens": "h_sapiens",
        "hsapiens": "h_sapiens",
        "h_sapiens": "h_sapiens",
        "e_coli": "e_coli",
        "ecoli": "e_coli",
        "escherichia_coli": "e_coli",
        "bakteri": "e_coli",
        "fare": "m_musculus",
        "mouse": "m_musculus",
        "mus_musculus": "m_musculus",
        "m_musculus": "m_musculus",
        "maya": "s_cerevisiae",
        "yeast": "s_cerevisiae",
        "saccharomyces_cerevisiae": "s_cerevisiae",
        "s_cerevisiae": "s_cerevisiae",
    }
    return harita.get(metin, "h_sapiens")


@mcp.tool()
def protein_analiz_et(ncbi_kodu: str) -> dict:
    """NCBI protein accession kodunu (orn. P0DOW4.1) indirir ve uzunluk, pI, GRAVY, kararsizlik indeksini hesaplar."""
    with contextlib.redirect_stdout(sys.stderr):
        kod, ad, tur, seq = ncbi_protein_cek(ncbi_kodu)
        return fizikokimyasal_analiz(seq, f"{kod} ({ncbi_kodu})", ad, tur)


@mcp.tool()
def ikili_hizalama_yap(protein1_kodu: str, protein2_kodu: str, proje_adi: str = "Ajan_Hizalama") -> dict:
    """Iki NCBI proteinini BLOSUM62 ile hizalar, benzerlik yuzdesini hesaplar ve korunmusluk grafigi cizer."""
    with contextlib.redirect_stdout(sys.stderr):
        _, _, _, seq1 = ncbi_protein_cek(protein1_kodu)
        _, _, _, seq2 = ncbi_protein_cek(protein2_kodu)
        return ikili_hizalama_blosum62(seq1, seq2, protein1_kodu, protein2_kodu, proje_adi, CIKTI_KLASORU)


@mcp.tool()
def dna_optimize_ve_primer_tasarla(
    cds_kodu: str,
    hedef_organizma: str = "h_sapiens",
    proje_adi: str = "Ajan_DNA",
) -> dict:
    """NCBI CDS/mRNA kodunu (orn. LC050827.1) DNA Chisel ile optimize eder (hedef_organizma: h_sapiens veya e_coli), restriksiyon tarar, primer3-py ile PCR primerleri tasarlar ve FASTA kaydeder."""
    with contextlib.redirect_stdout(sys.stderr):
        os.makedirs(CIKTI_KLASORU, exist_ok=True)
        organizma = _organizma_duzelt(hedef_organizma)
        cds_ad, orj_dna = ncbi_cds_cek(cds_kodu)
        opt = dna_optimize_et(orj_dna, hedef_organizma=organizma)
        enzimler = restriksiyon_tara(opt["orijinal_dna"], opt["optimize_dna"])
        primer = primer_tasarla_pro(opt["optimize_dna"])

        fasta_adi = f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_dnachisel.fasta"
        fasta_kaydet(
            os.path.join(CIKTI_KLASORU, fasta_adi),
            f"{proje_adi}_DNAChisel_{organizma} | GC={opt['opt_gc']:.2f}% | {opt['uzunluk']}bp",
            opt["optimize_dna"],
        )

        return {
            "cds_ad": cds_ad,
            "uzunluk_bp": opt["uzunluk"],
            "hedef_organizma": organizma,
            "orijinal_gc": round(opt["orj_gc"], 2),
            "optimize_gc": round(opt["opt_gc"], 2),
            "protein_korundu": opt["ayni_mi"],
            "fasta_dosyasi": fasta_adi,
            "enzim_durumu": {ad: durum for ad, _, _, _, durum in enzimler},
            "primer": {
                "forward": primer["fwd_seq"],
                "forward_tm": round(primer["fwd_tm"], 2),
                "forward_hairpin_dg": round(primer["fwd_hairpin_dg"], 2),
                "reverse": primer["rev_seq"],
                "reverse_tm": round(primer["rev_tm"], 2),
                "reverse_hairpin_dg": round(primer["rev_hairpin_dg"], 2),
                "tm_farki": round(primer["tm_fark"], 2),
                "heterodimer_dg": round(primer["heterodimer_dg"], 2),
                "forward_ecori": primer["fwd_kuyruk"],
                "reverse_noti": primer["rev_kuyruk"],
            },
        }


@mcp.tool()
def crispr_grna_tasarla_araci(cds_kodu: str, en_iyi_adet: int = 5) -> dict:
    """NCBI CDS/mRNA kodunu (orn. LC050827.1) indirir ve SpCas9 (NGG PAM) icin en yuksek skorlu CRISPR rehber RNA (gRNA) hedeflerini tasarlar."""
    with contextlib.redirect_stdout(sys.stderr):
        cds_ad, dna = ncbi_cds_cek(cds_kodu)
        sonuc = crispr_grna_tasarla(dna, en_iyi_adet=en_iyi_adet)
        sonuc["cds_ad"] = cds_ad
        sonuc["cds_kodu"] = cds_kodu
        return sonuc


@mcp.tool()
def alphafold_3d_yapi_getir(uniprot_kodu: str) -> dict:
    """UniProt/NCBI protein kodu (orn. P0DOW4.1 veya P04637) icin AlphaFold DB'den 3D PDB yapisini indirir, pLDDT guven skorunu hesaplar ve etkilesimli 3D goruntuleyiciyi tarayicida acar."""
    with contextlib.redirect_stdout(sys.stderr):
        return alphafold_3d_cek(uniprot_kodu, CIKTI_KLASORU, tarayicida_ac=True)


@mcp.tool()
def nokta_mutasyonu_simule_et(ncbi_kodu: str, mutasyonlar: list[str]) -> dict:
    """NCBI protein kodunda (orn. P0DOW4.1) nokta mutasyonlari (orn. ['K400E', 'K405E']) uygular; orijinal ve mutant proteinin pI, GRAVY, kararsizlik indeksi ve agirlik farklarini (delta) hesaplar."""
    with contextlib.redirect_stdout(sys.stderr):
        kod, ad, tur, seq = ncbi_protein_cek(ncbi_kodu)
        sonuc = nokta_mutasyonu_uygula(seq, mutasyonlar)
        sonuc["ncbi_kodu"] = f"{kod} ({ncbi_kodu})"
        sonuc["protein_adi"] = ad
        sonuc["organizma"] = tur
        return sonuc


@mcp.tool()
def klonlama_kaseti_tasarla(
    cds_kodu: str,
    hedef_organizma: str = "h_sapiens",
    proje_adi: str = "Dsup_Kaset",
    his_tag_ekle: bool = True,
) -> dict:
    """NCBI CDS kodunu (orn. LC050827.1) hedef organizma icin optimize eder ve EcoRI + Kozak/RBS + CDS + 6xHis + Stop + NotI sentetik klonlama kaseti olusturup FASTA kaydeder."""
    with contextlib.redirect_stdout(sys.stderr):
        organizma = _organizma_duzelt(hedef_organizma)
        cds_ad, orj_dna = ncbi_cds_cek(cds_kodu)
        opt = dna_optimize_et(orj_dna, hedef_organizma=organizma)
        sonuc = klonlama_kaseti_olustur(opt["optimize_dna"], organizma, proje_adi, CIKTI_KLASORU, his_tag_ekle)
        sonuc["cds_ad"] = cds_ad
        sonuc["cds_kodu"] = cds_kodu
        return sonuc


@mcp.tool()
def filogenetik_agac_olustur(protein_kodlari: list[str], proje_adi: str = "Ajan_Filogeni") -> dict:
    """En az 3 NCBI protein kodunu karsilastirir, benzerlik matrisi, UPGMA agaci ve HTML filogenetik rapor uretir."""
    with contextlib.redirect_stdout(sys.stderr):
        proteinler, etiketler, matris, agac_dosyasi, ozet = coklu_tur_hesapla(protein_kodlari, proje_adi, CIKTI_KLASORU)
        rapor_yolu = filogenetik_rapor_olustur(proje_adi, proteinler, etiketler, matris, agac_dosyasi, "", CIKTI_KLASORU)
        return {
            "proje_adi": proje_adi,
            "tur_sayisi": len(etiketler),
            "benzerlikler": ozet,
            "agac_grafigi": agac_dosyasi,
            "html_rapor": rapor_yolu,
        }


@mcp.tool()
def tam_rapor_calistir(
    proje_adi: str,
    protein1_kodu: str,
    protein2_kodu: str = "",
    cds_kodu: str = "",
    hedef_organizma: str = "h_sapiens",
) -> dict:
    """Hem protein analizi hem de DNA Chisel optimizasyonu + primer tasarimi birlikte istendiginde kullanilir; tek bir HTML raporu uretir."""
    with contextlib.redirect_stdout(sys.stderr):
        os.makedirs(CIKTI_KLASORU, exist_ok=True)
        organizma = _organizma_duzelt(hedef_organizma)
        proteinler, hizalama, dna_rapor = [], None, None

        p1_kod, p1_ad, p1_tur, p1_seq = ncbi_protein_cek(protein1_kodu)
        proteinler.append(fizikokimyasal_analiz(p1_seq, f"{p1_kod} ({protein1_kodu})", p1_ad, p1_tur))

        if protein2_kodu:
            p2_kod, p2_ad, p2_tur, p2_seq = ncbi_protein_cek(protein2_kodu)
            proteinler.append(fizikokimyasal_analiz(p2_seq, f"{p2_kod} ({protein2_kodu})", p2_ad, p2_tur))
            hizalama = ikili_hizalama_blosum62(p1_seq, p2_seq, protein1_kodu, protein2_kodu, proje_adi, CIKTI_KLASORU)

        if cds_kodu:
            cds_ad, orj_dna = ncbi_cds_cek(cds_kodu)
            opt = dna_optimize_et(orj_dna, hedef_organizma=organizma)
            enzimler = restriksiyon_tara(opt["orijinal_dna"], opt["optimize_dna"])
            primer = primer_tasarla_pro(opt["optimize_dna"])
            fasta_adi = f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_dnachisel.fasta"
            fasta_kaydet(
                os.path.join(CIKTI_KLASORU, fasta_adi),
                f"{proje_adi}_DNAChisel_{organizma} | GC={opt['opt_gc']:.2f}% | {opt['uzunluk']}bp",
                opt["optimize_dna"],
            )
            dna_rapor = {
                "cds_ad": cds_ad, "uzunluk": opt["uzunluk"], "hedef_organizma": organizma,
                "orj_gc": opt["orj_gc"], "opt_gc": opt["opt_gc"], "ayni_mi": opt["ayni_mi"],
                "enzimler": enzimler, "primer": primer, "fasta_dosyasi": fasta_adi,
            }

        rapor_yolu = html_rapor_olustur(proje_adi, proteinler, hizalama, dna_rapor, "", CIKTI_KLASORU)
        return {
            "html_rapor": rapor_yolu,
            "proteinler": proteinler,
            "hizalama_benzerlik": round(hizalama["benzerlik"], 2) if hizalama else None,
            "optimize_gc": round(dna_rapor["opt_gc"], 2) if dna_rapor else None,
        }




@mcp.tool()
def uniprot_canli_ara(sorgu: str, organizma: str = "insan", adet: int = 3) -> dict:
    """Gen veya protein adini (orn. BRCA1, TP53, SALL4, Dsup) UniProtKB uzerinde canli arar ve en uygun Accession kodunu dondurur."""
    with contextlib.redirect_stdout(sys.stderr):
        return uniprot_ara(sorgu, organizma, adet)


@mcp.tool()
def string_etkilesim_agi(protein_veya_gen: str, organizma: str = "insan", partner_sayisi: int = 10) -> dict:
    """STRING-db uzerinden protein-protein etkilesim agini (PPI) ceker, en guclu partnerleri ve yuksek cozunurluklu PNG ag grafigini uretir."""
    with contextlib.redirect_stdout(sys.stderr):
        return string_etkilesim_agi_getir(protein_veya_gen, organizma, partner_sayisi, CIKTI_KLASORU)




@mcp.tool()
def pubmed_makale_ara(sorgu: str, adet: int = 5, sirala: str = "alaka") -> dict:
    """PubMed ve Europe PMC uzerinde canli bilimsel makale tarar; baslik, PMID, DOI, atif sayisi ve ozet dondurur."""
    with contextlib.redirect_stdout(sys.stderr):
        return pubmed_ara(sorgu, adet, sirala)




@mcp.tool()
def sanal_agaroz_jel_simule_et(
    cds_kodu: str,
    enzimler: list[str] | None = None,
    vektor_bp: int = 5400,
) -> dict:
    """NCBI CDS/mRNA dizisi uzerinde sanal restriksiyon kesimi yapar; 1 kb DNA ladderli agaroz jel ve kesim haritasi PNG uretir."""
    with contextlib.redirect_stdout(sys.stderr):
        return sanal_jel_ve_harita_olustur(cds_kodu, enzimler, vektor_bp, CIKTI_KLASORU)




@mcp.tool()
def domain_ve_varyant_analiz_et(hedef: str, mutasyon: str = "") -> dict:
    """UniProt/InterPro fonksiyonel protein domainlerini ve NCBI ClinVar klinik varyantlarini canli analiz edip domain haritasi PNG uretir."""
    with contextlib.redirect_stdout(sys.stderr):
        return domain_ve_varyant_analiz(hedef, mutasyon, CIKTI_KLASORU)


if __name__ == "__main__":
    mcp.run()