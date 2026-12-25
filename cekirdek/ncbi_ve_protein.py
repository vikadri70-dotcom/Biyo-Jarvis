"""
Biyo-Jarvis v3.5 - NCBI Veri Cekimi, Fizikokimyasal Analiz, Hizalama ve Filogenetik Agac
"""

import os
import ssl
import matplotlib.pyplot as plt
from Bio import Entrez, SeqIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Align import PairwiseAligner, substitution_matrices

ssl._create_default_https_context = ssl._create_unverified_context
Entrez.email = "biyojarvis@ornek.com"


def _uniprot_protein_cek(uniprot_kodu: str):
    """UniProt REST API uzerinden FASTA ceker ve (kod, ad, tur, seq) dondurur."""
    import re
    import urllib.request

    temiz_kod = uniprot_kodu.strip().split(".")[0]
    url = f"https://rest.uniprot.org/uniprotkb/{temiz_kod}.fasta"
    req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/5.0"})
    with urllib.request.urlopen(req, timeout=20) as yanit:
        metin = yanit.read().decode("utf-8")

    satirlar = [s.strip() for s in metin.splitlines() if s.strip()]
    if not satirlar or not satirlar[0].startswith(">"):
        raise ValueError(f"UniProt verisi alinamadi: {uniprot_kodu}")

    baslik = satirlar[0]
    seq = "".join(satirlar[1:]).upper()

    tur_eslesme = re.search(r"OS=(.+?)(?:\s+OX=|\s+GN=|\s+PE=|\s+SV=|$)", baslik)
    tur = tur_eslesme.group(1).strip() if tur_eslesme else "Bilinmeyen Organizma (UniProt)"

    parcalar = baslik.split(" ", 1)
    ad = re.split(r"\s+OS=", parcalar[1])[0].strip() if len(parcalar) > 1 else temiz_kod

    return temiz_kod, ad, tur, seq


def ncbi_protein_cek(ncbi_kodu: str):
    """Once NCBI'dan, bulunamazsa otomatik olarak UniProt'tan protein ceker."""
    try:
        with Entrez.efetch(db="protein", id=ncbi_kodu, rettype="gp", retmode="text") as handle:
            kayit = SeqIO.read(handle, "genbank")
        kod = kayit.id
        ad = kayit.description
        tur = kayit.annotations.get("organism", "Bilinmiyor")
        seq = str(kayit.seq).upper()
        return kod, ad, tur, seq
    except Exception as ncbi_hata:
        try:
            return _uniprot_protein_cek(ncbi_kodu)
        except Exception:
            raise ncbi_hata


def ncbi_cds_cek(accession_id: str):
    handle = Entrez.efetch(db="nucleotide", id=accession_id.strip(), rettype="gb", retmode="text")
    kayit = SeqIO.read(handle, "genbank")
    handle.close()
    for ozellik in kayit.features:
        if ozellik.type == "CDS":
            return kayit.id, str(ozellik.extract(kayit.seq)).upper()
    return kayit.id, str(kayit.seq).upper()


def fizikokimyasal_analiz(protein_dizisi: str, etiket: str = "Protein", tam_ad: str = "", tur: str = "") -> dict:
    temiz_dizi = protein_dizisi.replace("*", "")
    analiz = ProteinAnalysis(temiz_dizi)
    pi_deger = analiz.isoelectric_point()
    gravy_deger = analiz.gravy()
    kararsizlik = analiz.instability_index()

    print(f"\n=== FIZIKOKIMYASAL ANALIZ: {etiket} ===")
    if tur:
        print(f"Tur (Organizma)      : {tur}")
    print(f"Uzunluk              : {len(temiz_dizi)} AA | pI: {pi_deger:.2f} | GRAVY: {gravy_deger:.3f} | Kararsizlik: {kararsizlik:.2f}")

    return {
        "etiket": etiket,
        "tam_ad": tam_ad or "-",
        "tur": tur or "-",
        "uzunluk": len(temiz_dizi),
        "pi": pi_deger,
        "gravy": gravy_deger,
        "kararsizlik": kararsizlik,
    }


def benzerlik_yuzdesi_hesapla(dizi_1: str, dizi_2: str):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    en_iyi = aligner.align(dizi_1, dizi_2)[0]
    hizali_1, hizali_2 = en_iyi[0], en_iyi[1]
    eslesme = sum(1 for a, b in zip(hizali_1, hizali_2) if a == b and a != "-")
    toplam = len(hizali_1)
    benzerlik = (eslesme / toplam) * 100
    return benzerlik, en_iyi.score, eslesme, toplam, hizali_1, hizali_2


def hizalama_grafigi_ciz(hizali_1, hizali_2, etiket_1, etiket_2, proje_adi, benzerlik, cikti_klasoru="ciktilar"):
    os.makedirs(cikti_klasoru, exist_ok=True)
    pencere = 15
    pozisyonlar, skorlar = [], []
    for i in range(len(hizali_1) - pencere + 1):
        p1, p2 = hizali_1[i:i + pencere], hizali_2[i:i + pencere]
        eslesen = sum(1 for a, b in zip(p1, p2) if a == b and a != "-")
        pozisyonlar.append(i + 1)
        skorlar.append((eslesen / pencere) * 100)

    plt.figure(figsize=(10, 4.5))
    plt.plot(pozisyonlar, skorlar, color="#00d4ff", linewidth=2, label="Bolgesel Benzerlik (%)")
    plt.fill_between(pozisyonlar, skorlar, color="#00d4ff", alpha=0.18)
    plt.axhline(y=benzerlik, color="#ff6b6b", linestyle="--", linewidth=1.2, label=f"Ortalama (%{benzerlik:.1f})")
    plt.title(f"Biyo-Jarvis v3.5 | {proje_adi}: {etiket_1} vs {etiket_2}", fontsize=12, fontweight="bold")
    plt.xlabel("Hizalama Pozisyonu (Amino Asit)", fontsize=10)
    plt.ylabel("Korunmusluk Orani (%)", fontsize=10)
    plt.ylim(0, 105)
    plt.grid(True, linestyle=":", alpha=0.5)
    plt.legend(loc="lower right")
    plt.tight_layout()

    dosya_adi = f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_grafik.png"
    tam_yol = os.path.join(cikti_klasoru, dosya_adi)
    plt.savefig(tam_yol, dpi=150)
    plt.close()
    print(f"[OK] Gorsel grafik kaydedildi: {tam_yol}")
    return dosya_adi


def ikili_hizalama_blosum62(dizi_1, dizi_2, etiket_1, etiket_2, proje_adi, cikti_klasoru="ciktilar"):
    benzerlik, skor, eslesme, toplam, hizali_1, hizali_2 = benzerlik_yuzdesi_hesapla(dizi_1, dizi_2)
    print(f"\n=== GLOBAL HIZALAMA (BLOSUM62): {etiket_1} vs {etiket_2} ===")
    print(f"Skor: {skor:.1f} | Birebir Eslesme: {eslesme}/{toplam} (%{benzerlik:.2f})")

    uyari = ""
    if benzerlik < 25.0 or skor < 0:
        uyari = "Benzerlik cok dusuk veya skor negatif! Farkli gen veya eksik izoform olabilir."
        print(f"[BILIMSEL UYARI] {uyari}")

    grafik_dosyasi = hizalama_grafigi_ciz(hizali_1, hizali_2, etiket_1, etiket_2, proje_adi, benzerlik, cikti_klasoru)
    return {
        "etiket_1": etiket_1, "etiket_2": etiket_2, "skor": skor,
        "eslesme": eslesme, "toplam": toplam, "benzerlik": benzerlik,
        "uyari": uyari, "grafik_dosyasi": grafik_dosyasi,
    }


def coklu_tur_hesapla(kod_listesi, proje_adi, cikti_klasoru="ciktilar"):
    os.makedirs(cikti_klasoru, exist_ok=True)
    proteinler, diziler, etiketler = [], [], []

    for kod in kod_listesi:
        p_kod, p_ad, p_tur, p_seq = ncbi_protein_cek(kod)
        proteinler.append(fizikokimyasal_analiz(p_seq, f"{p_kod} ({kod})", p_ad, p_tur))
        diziler.append(p_seq)
        kisa_tur = " ".join(p_tur.split()[:2])
        etiketler.append(f"{kisa_tur} ({kod})")

    n = len(kod_listesi)
    matris = [[100.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    alt_ucgen, ozet_satirlar = [], []

    for i in range(n):
        satir_mesafe = []
        for j in range(i + 1):
            if i == j:
                satir_mesafe.append(0.0)
            else:
                benz, *_ = benzerlik_yuzdesi_hesapla(diziler[i], diziler[j])
                matris[i][j] = benz
                matris[j][i] = benz
                satir_mesafe.append(round(max(0.0, 1.0 - (benz / 100.0)), 4))
                ozet_satirlar.append(f"{etiketler[i]} vs {etiketler[j]}: %{benz:.2f}")
        alt_ucgen.append(satir_mesafe)

    dm = DistanceMatrix(names=etiketler, matrix=alt_ucgen)
    agac = DistanceTreeConstructor().upgma(dm)
    agac_dosyasi = f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_agac.png"
    tam_yol = os.path.join(cikti_klasoru, agac_dosyasi)

    fig = plt.figure(figsize=(10, max(4.5, n * 1.1)))
    ax = fig.add_subplot(1, 1, 1)
    ax.set_title(f"Biyo-Jarvis v3.5 | {proje_adi} - UPGMA Filogenetik Agac", fontsize=12, fontweight="bold")
    Phylo.draw(agac, axes=ax, do_show=False)
    plt.tight_layout()
    plt.savefig(tam_yol, dpi=150)
    plt.close()
    print(f"[OK] Filogenetik agac grafigi kaydedildi: {tam_yol}")

    return proteinler, etiketler, matris, agac_dosyasi, "; ".join(ozet_satirlar)


def fasta_kaydet(dosya_yolu: str, baslik: str, dizi: str, satir_uzunlugu: int = 60):
    satirlar = [dizi[i:i + satir_uzunlugu] for i in range(0, len(dizi), satir_uzunlugu)]
    with open(dosya_yolu, "w", encoding="utf-8") as f:
        f.write(f">{baslik}\n" + "\n".join(satirlar) + "\n")
    print(f"[OK] FASTA kaydedildi: {dosya_yolu}")