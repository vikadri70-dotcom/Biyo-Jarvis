"""
Biyo-Jarvis v7.0 - Sanal Islak Laboratuvar: Agaroz Jel Elektroforezi ve Restriksiyon Haritasi
Ek paket gerektirmez; Matplotlib ile koyu temali UV jel ve kesim haritasi uretir.
"""

import math
import os
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

from cekirdek.ncbi_ve_protein import ncbi_cds_cek

ENZIMLER = {
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "XhoI": ("CTCGAG", 1),
    "NotI": ("GCGGCCGC", 2),
    "BsaI": ("GGTCTC", 7),
    "NcoI": ("CCATGG", 1),
    "NdeI": ("CATATG", 2),
    "SalI": ("GTCGAC", 1),
    "KpnI": ("GGTACC", 5),
    "SacI": ("GAGCTC", 5),
    "PstI": ("CTGCAG", 5),
    "XbaI": ("TCTAGA", 1),
    "SpeI": ("ACTAGT", 1),
    "EcoRV": ("GATATC", 3),
    "SmaI": ("CCCGGG", 3),
    "PvuII": ("CAGCTG", 3),
    "PvuI": ("CGATCG", 4),
    "ApaI": ("GGGCCC", 5),
    "HaeIII": ("GGCC", 2),
    "AluI": ("AGCT", 2),
    "TaqI": ("TCGA", 1),
}

LADDER_1KB = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250]


def _kesim_noktalari_bul(dna: str, enzim_adi: str) -> list[int]:
    dizi = dna.upper()
    bilgi = ENZIMLER.get(enzim_adi)
    if not bilgi:
        return []
    motif, ofset = bilgi
    noktalar = []
    for m in re.finditer(f"(?={motif})", dizi):
        poz = m.start() + ofset
        if 0 < poz < len(dizi):
            noktalar.append(poz)
    return noktalar


def _parcalari_hesapla(uzunluk: int, kesimler: list[int]) -> list[int]:
    sirali = sorted(set(p for p in kesimler if 0 < p < uzunluk))
    sinirlar = [0] + sirali + [uzunluk]
    return sorted([sinirlar[i + 1] - sinirlar[i] for i in range(len(sinirlar) - 1)], reverse=True)


def _jel_y_pozisyon(bp: int) -> float:
    """DNA uzunlugunu (bp) logaritmik jel goc mesafesine (0..1) cevirir."""
    bp_sinirli = max(120, min(bp, 15000))
    return (math.log10(15000) - math.log10(bp_sinirli)) / (math.log10(15000) - math.log10(120))


def sanal_jel_ve_harita_olustur(
    cds_kodu: str,
    enzim_listesi: list[str] | None = None,
    vektor_bp: int = 5400,
    cikti_klasoru: str = "ciktilar",
) -> dict:
    """NCBI CDS dizisi uzerinde sanal restriksiyon kesimi yapar, 1 kb ladderli agaroz jel ve kesim haritasi PNG uretir."""
    os.makedirs(cikti_klasoru, exist_ok=True)
    ham = cds_kodu.strip()
    if len(ham) >= 60 and re.fullmatch(r"[ACGTNacgtn\s]+", ham):
        cds_ad = "Ozel_DNA"
        dna = re.sub(r"[^ACGT]", "", ham.upper())
        temiz_kod = "ozel_dna"
    else:
        cds_ad, dna = ncbi_cds_cek(ham)
        dna = re.sub(r"[^ACGT]", "", dna.upper())
        temiz_kod = re.sub(r"[^a-zA-Z0-9_-]", "_", ham.lower())

    uzunluk = len(dna)
    if uzunluk < 50:
        raise ValueError("DNA dizisi jel simulasyonu icin cok kisa.")

    # Enzim secimi (verilmezse 2-6 arasi net tanisal bant veren enzimleri otomatik sec)
    secilen_enzimler = []
    if enzim_listesi:
        harita = {k.lower(): k for k in ENZIMLER}
        for e in enzim_listesi:
            eslesen = harita.get(e.strip().lower())
            if eslesen and eslesen not in secilen_enzimler:
                secilen_enzimler.append(eslesen)

    if not secilen_enzimler:
        adaylar = []
        for e_ad in ["PvuII", "PstI", "SacI", "KpnI", "EcoRV", "HindIII", "BamHI", "XhoI", "NcoI", "SmaI", "ApaI", "BsaI", "TaqI", "AluI", "HaeIII"]:
            kes = _kesim_noktalari_bul(dna, e_ad)
            if 1 <= len(kes) <= 5:
                adaylar.append((len(kes), e_ad))
        if adaylar:
            adaylar.sort(key=lambda x: abs(x[0] - 2))
            secilen_enzimler = [adaylar[0][1]]
            if len(adaylar) > 1 and adaylar[0][0] == 1:
                secilen_enzimler.append(adaylar[1][1])
        else:
            secilen_enzimler = ["EcoRI", "NotI"]

    tum_kesimler = []
    enzim_detay = {}
    for e_ad in secilen_enzimler:
        noktalar = _kesim_noktalari_bul(dna, e_ad)
        enzim_detay[e_ad] = noktalar
        tum_kesimler.extend([(p, e_ad) for p in noktalar])

    kesim_bantlari = _parcalari_hesapla(uzunluk, [p for p, _ in tum_kesimler])
    plazmid_bantlari = sorted([int(vektor_bp), uzunluk], reverse=True)

    # --- GRAFIK CIZIMI (Koyu UV Jel + Restriksiyon Haritasi) ---
    fig, (ax_jel, ax_harita) = plt.subplots(
        1, 2, figsize=(13, 6.2), gridspec_kw={"width_ratios": [1.15, 1.35]}
    )
    fig.patch.set_facecolor("#0b1220")

    # 1. SOL PANEL: AGAROZ JEL (UV Transiluminator)
    ax_jel.set_facecolor("#060a14")
    kuyular = [
        ("1kb Ladder", LADDER_1KB, "#38bdf8"),
        ("Uncut\n(Tam Gen)", [uzunluk], "#22d3ee"),
        ("+".join(secilen_enzimler) + "\nKesimi", kesim_bantlari, "#34d399"),
        (f"Plazmid\n({vektor_bp}+Ins)", plazmid_bantlari, "#a78bfa"),
    ]

    for idx, (etiket, bantlar, renk) in enumerate(kuyular):
        x = idx + 1
        # Kuyu (well) cizimi
        well = patches.Rectangle((x - 0.28, -0.055), 0.56, 0.032, facecolor="#1e293b", edgecolor="#475569", lw=1)
        ax_jel.add_patch(well)
        ax_jel.text(x, -0.095, etiket, color="#e2e8f0", ha="center", va="bottom", fontsize=9, fontweight="bold")

        for b in bantlar:
            y = _jel_y_pozisyon(b)
            parlak = (idx == 0 and b in (3000, 1000)) or (idx > 0)
            kalinlik = 4.2 if parlak else 2.5
            alfa = 0.95 if parlak else 0.72
            # Glow efekti
            ax_jel.plot([x - 0.26, x + 0.26], [y, y], color=renk, lw=kalinlik + 4.5, alpha=0.18, solid_capstyle="round")
            ax_jel.plot([x - 0.25, x + 0.25], [y, y], color=renk, lw=kalinlik, alpha=alfa, solid_capstyle="round")

            if idx == 0 and b in (10000, 6000, 3000, 2000, 1000, 500, 250):
                ax_jel.text(x - 0.34, y, f"{b}", color="#94a3b8", ha="right", va="center", fontsize=8)
            elif idx > 0 and len(bantlar) <= 7:
                ax_jel.text(x + 0.30, y, f"{b}", color="#cbd5e1", ha="left", va="center", fontsize=7.5)

    ax_jel.set_xlim(0.2, 4.85)
    ax_jel.set_ylim(1.06, -0.17)
    ax_jel.set_xticks([])
    ax_jel.set_yticks([])
    for sp in ax_jel.spines.values():
        sp.set_color("#1e293b")
    ax_jel.set_title(f"Sanal Agaroz Jel (%1.2) | {ham}", color="#38bdf8", fontsize=11.5, fontweight="bold", pad=12)

    # 2. SAG PANEL: RESTRIKSIYON & PARCA HARITASI
    ax_harita.set_facecolor("#0f172a")
    # Ana DNA omurgasi
    ax_harita.add_patch(patches.FancyBboxPatch((0, 0.44), uzunluk, 0.12, boxstyle="round,pad=0.01", facecolor="#1e3a5f", edgecolor="#38bdf8", lw=1.5))
    ax_harita.text(uzunluk / 2, 0.50, f"{ham} ({uzunluk} bp)", color="#f8fafc", ha="center", va="center", fontsize=10, fontweight="bold")

    # Kesim noktalarini isaretle
    renk_paleti = ["#34d399", "#fbbf24", "#f472b6", "#a78bfa", "#fb7185"]
    enzim_renk = {e: renk_paleti[i % len(renk_paleti)] for i, e in enumerate(secilen_enzimler)}

    sirali_kesimler = sorted(tum_kesimler, key=lambda t: t[0])
    for i, (poz, e_ad) in enumerate(sirali_kesimler):
        r = enzim_renk[e_ad]
        yukari = 0.72 + (i % 2) * 0.11
        ax_harita.plot([poz, poz], [0.42, yukari - 0.03], color=r, lw=1.6, ls="--")
        ax_harita.scatter([poz], [0.56], color=r, s=36, zorder=5)
        ax_harita.text(poz, yukari, f"{e_ad}\n({poz} bp)", color=r, ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    # Alt kisimda parca boyutlari barlari
    sinirlar = [0] + sorted(set(p for p, _ in sirali_kesimler)) + [uzunluk]
    for i in range(len(sinirlar) - 1):
        a, b = sinirlar[i], sinirlar[i + 1]
        parca = b - a
        ax_harita.annotate("", xy=(b, 0.31), xytext=(a, 0.31), arrowprops=dict(arrowstyle="<->", color="#94a3b8", lw=1.2))
        if parca > uzunluk * 0.06:
            ax_harita.text((a + b) / 2, 0.25, f"{parca} bp", color="#cbd5e1", ha="center", va="top", fontsize=8.5)

    ozet_metin = (
        f"Secilen Enzim(ler): {', '.join(secilen_enzimler)}\n"
        f"Kesim Bantlari (bp): {', '.join(str(x) for x in kesim_bantlari)}\n"
        f"Klonlama Dogrulama (EcoRI/NotI): {vektor_bp} bp vektor + {uzunluk} bp insert"
    )
    ax_harita.text(0.02, 0.04, ozet_metin, transform=ax_harita.transAxes, color="#cbd5e1", fontsize=8.5,
                   bbox=dict(boxstyle="round,pad=0.5", facecolor="#111c30", edgecolor="#334155"))

    ax_harita.set_xlim(-uzunluk * 0.05, uzunluk * 1.05)
    ax_harita.set_ylim(0.0, 1.0)
    ax_harita.set_yticks([])
    ax_harita.set_xlabel("Pozisyon (bp)", color="#94a3b8", fontsize=9)
    ax_harita.tick_params(axis="x", colors="#94a3b8", labelsize=8.5)
    for sp in ax_harita.spines.values():
        sp.set_color("#1e293b")
    ax_harita.set_title("Restriksiyon Kesim Haritasi & Parca Boyutlari", color="#34d399", fontsize=11.5, fontweight="bold", pad=12)

    fig.tight_layout(pad=1.6)
    png_adi = f"biyo_jarvis_jel_{temiz_kod}.png"
    png_yolu = os.path.join(cikti_klasoru, png_adi)
    fig.savefig(png_yolu, dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)

    return {
        "hedef": ham,
        "cds_ad": cds_ad[:120],
        "uzunluk_bp": uzunluk,
        "kullanilan_enzimler": secilen_enzimler,
        "kesim_noktalari": enzim_detay,
        "kesim_bantlari_bp": kesim_bantlari,
        "plazmid_dogrulama_bantlari_bp": plazmid_bantlari,
        "jel_grafigi": png_adi,
        "jel_grafigi_yolu": png_yolu,
    }
