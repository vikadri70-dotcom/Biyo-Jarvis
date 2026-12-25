"""
Biyo-Jarvis v3.5 - Moduler Sentetik Biyoloji ve Yerel AI Motoru
"""

import os
from cekirdek.ncbi_ve_protein import (
    ncbi_protein_cek,
    ncbi_cds_cek,
    fizikokimyasal_analiz,
    ikili_hizalama_blosum62,
    coklu_tur_hesapla,
    fasta_kaydet,
)
from cekirdek.dna_tasarim import dna_optimize_et, restriksiyon_tara, primer_tasarla_pro
from rapor.yerel_ai import yerel_ai_yorumla, OLLAMA_MODEL
from rapor.html_rapor import html_rapor_olustur, filogenetik_rapor_olustur

CIKTI_KLASORU = "ciktilar"


def analiz_calistir(p1_id, p2_id, cds_id, proje_adi, hedef_organizma="h_sapiens"):
    print(f"\n>>> [{proje_adi}] BIYO-JARVIS v3.5 ANALIZI BASLATILIYOR...")
    os.makedirs(CIKTI_KLASORU, exist_ok=True)
    proteinler, hizalama, dna_rapor = [], None, None

    p1_kod, p1_ad, p1_tur, p1_seq = ncbi_protein_cek(p1_id)
    proteinler.append(fizikokimyasal_analiz(p1_seq, f"{p1_kod} ({p1_id})", p1_ad, p1_tur))

    if p2_id:
        p2_kod, p2_ad, p2_tur, p2_seq = ncbi_protein_cek(p2_id)
        proteinler.append(fizikokimyasal_analiz(p2_seq, f"{p2_kod} ({p2_id})", p2_ad, p2_tur))
        hizalama = ikili_hizalama_blosum62(p1_seq, p2_seq, p1_id, p2_id, proje_adi, CIKTI_KLASORU)

    if cds_id:
        cds_ad, orj_dna = ncbi_cds_cek(cds_id)
        print(f"\n=== DNA CHISEL OPTIMIZASYONU ({cds_ad} -> {hedef_organizma}) ===")
        opt = dna_optimize_et(orj_dna, hedef_organizma=hedef_organizma)
        print(f"Uzunluk: {opt['uzunluk']} bp | GC: %{opt['orj_gc']:.2f} -> %{opt['opt_gc']:.2f} | Protein Ayni: {opt['ayni_mi']}")

        enzimler = restriksiyon_tara(opt["orijinal_dna"], opt["optimize_dna"])
        primer = primer_tasarla_pro(opt["optimize_dna"])
        print(
            f"\n=== PRIMER3-PY TERMODINAMIK PRIMER ===\n"
            f"Forward: {primer['fwd_seq']} (Tm: {primer['fwd_tm']:.1f} C | Hairpin dG: {primer['fwd_hairpin_dg']:.2f})\n"
            f"Reverse: {primer['rev_seq']} (Tm: {primer['rev_tm']:.1f} C | Hairpin dG: {primer['rev_hairpin_dg']:.2f})\n"
            f"Tm Farki: {primer['tm_fark']:.2f} C | Heterodimer dG: {primer['heterodimer_dg']:.2f} kcal/mol"
        )

        fasta_adi = f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_dnachisel.fasta"
        fasta_kaydet(
            os.path.join(CIKTI_KLASORU, fasta_adi),
            f"{proje_adi}_DNAChisel_{hedef_organizma} | GC={opt['opt_gc']:.2f}% | {opt['uzunluk']}bp",
            opt["optimize_dna"],
        )
        dna_rapor = {
            "cds_ad": cds_ad, "uzunluk": opt["uzunluk"], "hedef_organizma": hedef_organizma,
            "orj_gc": opt["orj_gc"], "opt_gc": opt["opt_gc"], "ayni_mi": opt["ayni_mi"],
            "enzimler": enzimler, "primer": primer, "fasta_dosyasi": fasta_adi,
        }

    ai_yorum = yerel_ai_yorumla(proje_adi, proteinler, hizalama, dna_rapor)
    html_rapor_olustur(proje_adi, proteinler, hizalama, dna_rapor, ai_yorum, CIKTI_KLASORU)


def main():
    while True:
        print("\n" + "=" * 66)
        print(f"  BIYO-JARVIS v3.5 | DNA CHISEL + PRIMER3-PY + OLLAMA ({OLLAMA_MODEL})")
        print("=" * 66)
        print(" [1] Tardigrad Dsup (Varsayilan: P0DOW4.1 / YHG45899.1 / LC050827.1)")
        print(" [2] Ikili Gen Analizi & Optimizasyon (Kendi NCBI kodlarini gir)")
        print(" [3] Coklu Tur Karsilastirma & Filogenetik Agac (3+ protein)")
        print(" [q] Cikis")
        secim = input("\nSeciminiz (1 / 2 / 3 / q): ").strip().lower()

        if secim == "1":
            analiz_calistir("P0DOW4.1", "YHG45899.1", "LC050827.1", "Tardigrad_Dsup_v35")
        elif secim == "2":
            proje_adi = input("Proje/Gen adi (bosluksuz): ").strip() or "Ozel_Gen"
            p1_id = input("1. Protein NCBI kodu (Zorunlu): ").strip()
            p2_id = input("2. Protein NCBI kodu (Bos birakabilirsiniz): ").strip()
            cds_id = input("mRNA/CDS (DNA) NCBI kodu (Bos birakabilirsiniz): ").strip()
            hedef = input("Hedef organizma (h_sapiens / e_coli, bos=h_sapiens): ").strip() or "h_sapiens"
            if not p1_id:
                print("\n[UYARI] En az 1 protein kodu girmelisin.")
                continue
            try:
                analiz_calistir(p1_id, p2_id, cds_id, proje_adi, hedef)
            except Exception as hata:
                print(f"\n[HATA] Analiz sirasinda sorun olustu: {hata}")
        elif secim == "3":
            proje_adi = input("Proje adi (orn. p53_Evrim_v35): ").strip() or "Coklu_Tur"
            giris = input("En az 3 protein NCBI kodunu virgulle ayirarak gir\n(orn. NP_000537.3, NP_035770.2, NP_112251.2): ").strip()
            kodlar = [k.strip() for k in giris.split(",") if k.strip()]
            if len(kodlar) < 3:
                print("\n[UYARI] Filogenetik agac icin en az 3 NCBI kodu girmelisin.")
                continue
            try:
                proteinler, etiketler, matris, agac_dosyasi, ozet = coklu_tur_hesapla(kodlar, proje_adi, CIKTI_KLASORU)
                ai_yorum = yerel_ai_yorumla(proje_adi, proteinler, filogenetik_ozet=ozet)
                filogenetik_rapor_olustur(proje_adi, proteinler, etiketler, matris, agac_dosyasi, ai_yorum, CIKTI_KLASORU)
            except Exception as hata:
                print(f"\n[HATA] Coklu tur analizinde sorun olustu: {hata}")
        elif secim == "q":
            print("\nBiyo-Jarvis v3.5 kapatiliyor. Gorusmek uzere dostum!")
            break
        else:
            print("\n[UYARI] Gecersiz secim. Lutfen 1, 2, 3 veya q gir.")


if __name__ == "__main__":
    main()