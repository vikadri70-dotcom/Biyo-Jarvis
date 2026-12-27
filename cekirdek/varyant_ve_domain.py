"""
Biyo-Jarvis v7.5 - Protein Domain Mimarisi (UniProt/InterPro) ve Klinik Varyant (ClinVar) Motoru
Ek paket gerektirmez; koyu temali domain + mutasyon haritasi PNG uretir.
"""

import json
import os
import re
import urllib.parse
import urllib.request
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

from cekirdek.veri_ve_ag import uniprot_ara


def _json_cek(url: str, timeout: int = 20) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/7.5"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _mutasyon_pozisyon_cikar(mutasyon: str) -> tuple[str, int | None]:
    if not mutasyon:
        return "", None
    m = re.search(r"([A-Za-z]{1,3})(\d+)([A-Za-z*]{1,3})", mutasyon.strip())
    if not m:
        return mutasyon.strip().upper(), None
    return m.group(0).upper(), int(m.group(2))


def _clinvar_sorgula(gen_adi: str, mutasyon: str = "", adet: int = 5) -> list[dict]:
    """NCBI ClinVar uzerinden canli klinik varyant ve hastalik bilgisi ceker."""
    if not gen_adi:
        return []
    terim = f"{gen_adi}[gene]"
    if mutasyon:
        terim += f" AND {mutasyon}"
    else:
        terim += ' AND "pathogenic"[clinical_significance]'

    esearch_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode({"db": "clinvar", "term": terim, "retmax": adet, "retmode": "json"})
    )
    try:
        arama = _json_cek(esearch_url, timeout=18)
        idler = arama.get("esearchresult", {}).get("idlist", [])
        if not idler and mutasyon:
            # Mutasyonla bulunamazsa sadece gen bazli patojenik varyantlari getir
            esearch_url2 = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
                + urllib.parse.urlencode({"db": "clinvar", "term": f"{gen_adi}[gene]", "retmax": adet, "retmode": "json"})
            )
            idler = _json_cek(esearch_url2, timeout=18).get("esearchresult", {}).get("idlist", [])
        if not idler:
            return []

        esum_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
            + urllib.parse.urlencode({"db": "clinvar", "id": ",".join(idler[:adet]), "retmode": "json"})
        )
        ozetler = _json_cek(esum_url, timeout=18).get("result", {})
        sonuclar = []
        for uid in idler[:adet]:
            kayit = ozetler.get(str(uid))
            if not isinstance(kayit, dict):
                continue
            gc = kayit.get("germline_classification") or kayit.get("clinical_significance") or {}
            klinik_onem = gc.get("description") or "Belirtilmemis"
            hastalar = []
            for t in (gc.get("trait_set") or kayit.get("trait_set") or []):
                ad = t.get("trait_name")
                if ad and ad.lower() not in ("not provided", "not specified"):
                    hastalar.append(ad)
            sonuclar.append({
                "clinvar_id": str(uid),
                "accession": kayit.get("accession", ""),
                "baslik": kayit.get("title", "")[:140],
                "klinik_onem": klinik_onem,
                "hastaliklar": list(dict.fromkeys(hastalar))[:3],
            })
        return sonuclar
    except Exception:
        return []


def domain_ve_varyant_analiz(
    hedef: str,
    mutasyon: str = "",
    cikti_klasoru: str = "ciktilar",
) -> dict:
    """UniProt/InterPro domain mimarisi + ClinVar klinik varyant analizi yapar ve PNG harita uretir."""
    os.makedirs(cikti_klasoru, exist_ok=True)
    temiz = hedef.strip()
    if not temiz:
        raise ValueError("Protein kodu veya gen adi bos olamaz.")

    # UniProt kodu mu yoksa gen adi mi?
    if re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}", temiz.upper().split(".")[0]):
        uniprot_kodu = temiz.upper().split(".")[0]
    else:
        arama = uniprot_ara(temiz, organizma="insan", adet=1)
        if isinstance(arama, list) and arama:
            ilk = arama[0]
        elif isinstance(arama, dict):
            liste = arama.get("kayitlar") or arama.get("sonuclar") or arama.get("sonuc") or []
            ilk = liste[0] if isinstance(liste, list) and liste else (arama.get("en_iyi") or arama)
        else:
            ilk = {}
        uniprot_kodu = (
            (arama.get("en_iyi_kod") if isinstance(arama, dict) else "")
            or ((arama.get("en_iyi_kayit") or {}).get("uniprot_kodu") if isinstance(arama, dict) else "")
            or ilk.get("uniprot_kodu") or ilk.get("accession") or ilk.get("kod") or ""
        )
        if not uniprot_kodu:
            raise ValueError(f"UniProt aramasindan kod alinamadi: {arama}")

    veri = _json_cek(f"https://rest.uniprot.org/uniprotkb/{uniprot_kodu}.json", timeout=22)
    uzunluk = int(veri.get("sequence", {}).get("length") or 0)
    desc = veri.get("proteinDescription", {})
    rec = desc.get("recommendedName") or (desc.get("submissionNames") or [{}])[0]
    protein_adi = rec.get("fullName", {}).get("value", uniprot_kodu)
    organizma = veri.get("organism", {}).get("scientificName", "Bilinmiyor")
    genler = veri.get("genes") or []
    gen_adi = genler[0].get("geneName", {}).get("value", temiz.upper()) if genler else temiz.upper()

    hedef_turler = {"Domain", "DNA binding", "Zinc finger", "Active site", "Binding site", "Motif", "Repeat", "Region"}
    domainler = []
    dogal_varyantlar = []

    for feat in veri.get("features", []):
        ftur = feat.get("type", "")
        loc = feat.get("location", {})
        bas = loc.get("start", {}).get("value")
        bit = loc.get("end", {}).get("value")
        aciklama = feat.get("description", "")
        if not (isinstance(bas, int) and isinstance(bit, int)):
            continue
        if ftur in hedef_turler:
            if ftur == "Region" and len(domainler) >= 10:
                continue
            domainler.append({
                "tur": ftur,
                "ad": aciklama[:65] if aciklama else ftur,
                "baslangic": bas,
                "bitis": bit,
            })
        elif ftur == "Natural variant" and aciklama:
            dogal_varyantlar.append({
                "pozisyon": bas,
                "aciklama": aciklama[:120],
            })

    # Domainleri oncelige gore sirala ve en fazla 12 net bolge sec
    oncelik = {"Domain": 0, "DNA binding": 1, "Zinc finger": 2, "Active site": 3, "Binding site": 4, "Motif": 5, "Repeat": 6, "Region": 7}
    domainler.sort(key=lambda d: (oncelik.get(d["tur"], 9), d["baslangic"]))
    secilen_domainler = domainler[:12]

    # InterPro cross-reference kodlarini UniProt kaydindan al
    interpro_listesi = []
    for xref in veri.get("uniProtKBCrossReferences", []):
        if xref.get("database") == "InterPro":
            props = {p.get("key"): p.get("value") for p in xref.get("properties", [])}
            interpro_listesi.append({
                "id": xref.get("id", ""),
                "ad": props.get("EntryName", ""),
            })

    # Mutasyon hangi domain icine dusuyor?
    mut_etiket, mut_poz = _mutasyon_pozisyon_cikar(mutasyon)
    etkilenen_domainler = []
    if mut_poz:
        for d in secilen_domainler:
            if d["baslangic"] <= mut_poz <= d["bitis"]:
                etkilenen_domainler.append(f"{d['ad']} ({d['baslangic']}-{d['bitis']} AA)")

    # ClinVar canli sorgusu
    clinvar_kayitlari = _clinvar_sorgula(gen_adi, mut_etiket, adet=4)

    # --- GRAFIK CIZIMI (Koyu Temali Domain & Mutasyon Haritasi) ---
    fig, ax = plt.subplots(figsize=(12.5, 4.8))
    fig.patch.set_facecolor("#0b1220")
    ax.set_facecolor("#0f172a")

    # Ana protein omurgasi (N -> C)
    ax.add_patch(patches.FancyBboxPatch(
        (1, 0.44), max(uzunluk, 10), 0.12,
        boxstyle="round,pad=0.01", facecolor="#1e293b", edgecolor="#475569", lw=1.4
    ))
    ax.text(1, 0.36, "N-term (1)", color="#94a3b8", fontsize=8.5, ha="left")
    ax.text(max(uzunluk, 10), 0.36, f"C-term ({uzunluk} AA)", color="#94a3b8", fontsize=8.5, ha="right")

    palet = ["#38bdf8", "#34d399", "#a78bfa", "#fbbf24", "#f472b6", "#22d3ee", "#fb923c", "#818cf8"]
    cizilecek = [d for d in secilen_domainler if (d["bitis"] - d["baslangic"]) >= max(3, uzunluk * 0.015)][:8]
    if not cizilecek:
        cizilecek = secilen_domainler[:6]

    for i, d in enumerate(cizilecek):
        renk = palet[i % len(palet)]
        genislik = max(d["bitis"] - d["baslangic"], max(uzunluk * 0.015, 4))
        ax.add_patch(patches.FancyBboxPatch(
            (d["baslangic"], 0.40), genislik, 0.20,
            boxstyle="round,pad=0.01", facecolor=renk, edgecolor="#0b1220", lw=1.2, alpha=0.88
        ))
        orta = (d["baslangic"] + d["bitis"]) / 2
        y_etiket = 0.72 + (i % 2) * 0.11 if i % 2 == 0 else 0.22 - ((i // 2) % 2) * 0.09
        ax.plot([orta, orta], [0.60 if y_etiket > 0.5 else 0.40, y_etiket], color=renk, lw=1.1, ls="--", alpha=0.8)
        kisa_ad = d["ad"][:26] + ("..." if len(d["ad"]) > 26 else "")
        ax.text(
            orta, y_etiket + (0.02 if y_etiket > 0.5 else -0.02),
            f"{kisa_ad}\n({d['baslangic']}-{d['bitis']})",
            color=renk, fontsize=8, fontweight="bold", ha="center",
            va="bottom" if y_etiket > 0.5 else "top"
        )

    # Nokta mutasyonu isaretcisi (kirmizi lollipop)
    if mut_poz and 1 <= mut_poz <= max(uzunluk, 1):
        ax.plot([mut_poz, mut_poz], [0.50, 0.90], color="#ef4444", lw=2.2, zorder=6)
        ax.scatter([mut_poz], [0.90], color="#ef4444", edgecolor="#fecaca", s=95, zorder=7)
        ax.text(
            mut_poz, 0.94, f"MUTASYON: {mut_etiket} ({mut_poz} AA)",
            color="#fca5a5", fontsize=9, fontweight="bold", ha="center", va="bottom",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#450a0a", edgecolor="#ef4444")
        )

    baslik_ek = f" | Varyant: {mut_etiket}" if mut_etiket else ""
    ax.set_title(
        f"Protein Domain Mimarisi (UniProt/InterPro): {gen_adi} ({uniprot_kodu}){baslik_ek}",
        color="#38bdf8", fontsize=11.5, fontweight="bold", pad=12
    )
    ax.set_xlim(-max(uzunluk, 10) * 0.04, max(uzunluk, 10) * 1.04)
    ax.set_ylim(0.0, 1.08)
    ax.set_yticks([])
    ax.set_xlabel("Amino Asit Pozisyonu (AA)", color="#94a3b8", fontsize=9)
    ax.tick_params(axis="x", colors="#94a3b8", labelsize=8.5)
    for sp in ax.spines.values():
        sp.set_color("#1e293b")

    fig.tight_layout(pad=1.4)
    dosya_ek = f"_{mut_etiket.lower()}" if mut_etiket else ""
    png_adi = f"biyo_jarvis_domain_{gen_adi.lower()}{dosya_ek}.png"
    png_adi = re.sub(r"[^a-zA-Z0-9._-]", "_", png_adi)
    png_yolu = os.path.join(cikti_klasoru, png_adi)
    fig.savefig(png_yolu, dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)

    return {
        "gen_adi": gen_adi,
        "uniprot_kodu": uniprot_kodu,
        "protein_adi": protein_adi,
        "organizma": organizma,
        "uzunluk_aa": uzunluk,
        "mutasyon": mut_etiket,
        "etkilenen_domainler": etkilenen_domainler,
        "domainler": secilen_domainler,
        "interpro_aileleri": interpro_listesi[:8],
        "clinvar_varyantlari": clinvar_kayitlari,
        "uniprot_dogal_varyant_sayisi": len(dogal_varyantlar),
        "domain_grafigi": png_adi,
        "domain_grafigi_yolu": png_yolu,
    }
