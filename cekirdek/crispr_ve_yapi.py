"""
Biyo-Jarvis v4.5 - CRISPR-Cas9 gRNA Tasarimi ve AlphaFold 3D Yapi Motoru
Ek paket kurulumu gerektirmez; standart Python + 3Dmol.js kullanir.
"""

import json
import os
import re
import urllib.request
import webbrowser


def _ters_tamamlayici(dna: str) -> str:
    tablo = str.maketrans("ACGTacgt", "TGCAtgca")
    return dna.translate(tablo)[::-1]


def _grna_puanla(spacer: str, pozisyon: int, toplam_uzunluk: int) -> tuple[int, float]:
    """20 bp SpCas9 spacer dizisini 0-100 arasi sentetik biyoloji kurallariyla puanlar."""
    s = spacer.upper()
    gc = (s.count("G") + s.count("C")) / len(s) * 100.0
    skor = 0

    # 1. Ideal GC dengesi (%40 - %70)
    if 40.0 <= gc <= 70.0:
        skor += 30
    elif 30.0 <= gc <= 80.0:
        skor += 15

    # 2. Pol III transkripsiyon sonlandirici (TTTT) olmamali
    if "TTTT" not in s:
        skor += 25

    # 3. Uzun homopolimer tekrari olmamali
    if not any(b * 4 in s for b in ("A", "C", "G")):
        skor += 15

    # 4. PAM oncesi 20. bazin G olmasi kesim verimini artirir
    if s[-1] == "G":
        skor += 10

    # 5. Genin ilk %10 - %65 bolgesi (etkili knockout icin erken cerceve kaymasi)
    oran = pozisyon / max(toplam_uzunluk, 1)
    if 0.10 <= oran <= 0.65:
        skor += 20
    elif 0.05 <= oran <= 0.80:
        skor += 10

    return skor, round(gc, 1)


def crispr_grna_tasarla(dna_dizisi: str, en_iyi_adet: int = 5) -> dict:
    """Verilen DNA dizisinde SpCas9 (NGG PAM) hedeflerini tarar ve en iyi gRNA'lari dondurur."""
    dna = re.sub(r"[^ACGT]", "", dna_dizisi.upper())
    uzunluk = len(dna)
    adaylar = []

    # Ileri (+) iplik: 20 bp spacer + NGG
    for m in re.finditer(r"(?=([ACGT]{20})([ACGT]GG))", dna):
        spacer, pam = m.group(1), m.group(2)
        poz = m.start() + 1
        skor, gc = _grna_puanla(spacer, poz, uzunluk)
        adaylar.append({
            "iplik": "+",
            "pozisyon_bp": poz,
            "grna_20bp": spacer,
            "pam": pam,
            "gc_yuzde": gc,
            "skor_100": skor,
        })

    # Ters (-) iplik: CCN + 20 bp -> ters tamamlayici alininca 20 bp + NGG
    ters = _ters_tamamlayici(dna)
    for m in re.finditer(r"(?=([ACGT]{20})([ACGT]GG))", ters):
        spacer, pam = m.group(1), m.group(2)
        poz = uzunluk - (m.start() + 23) + 1
        skor, gc = _grna_puanla(spacer, poz, uzunluk)
        adaylar.append({
            "iplik": "-",
            "pozisyon_bp": poz,
            "grna_20bp": spacer,
            "pam": pam,
            "gc_yuzde": gc,
            "skor_100": skor,
        })

    adaylar.sort(key=lambda x: (-x["skor_100"], abs(x["gc_yuzde"] - 55.0)))
    return {
        "dna_uzunlugu_bp": uzunluk,
        "toplam_ngg_hedefi": len(adaylar),
        "en_iyi_grnalar": adaylar[:en_iyi_adet],
    }


def alphafold_3d_cek(uniprot_kodu: str, cikti_klasoru: str, tarayicida_ac: bool = True) -> dict:
    """AlphaFold DB'den 3D protein yapisini (PDB) indirir, pLDDT hesaplar ve 3D HTML uretir."""
    os.makedirs(cikti_klasoru, exist_ok=True)
    temiz_kod = uniprot_kodu.strip().upper().split(".")[0]

    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{temiz_kod}"
    istek = urllib.request.Request(api_url, headers={"User-Agent": "Biyo-Jarvis/4.5"})
    with urllib.request.urlopen(istek, timeout=25) as yanit:
        veri = json.loads(yanit.read().decode("utf-8"))

    if not veri:
        raise ValueError(f"AlphaFold DB icinde '{temiz_kod}' icin 3D model bulunamadi.")

    kayit = veri[0]
    pdb_url = kayit.get("pdbUrl")
    if not pdb_url:
        raise ValueError(f"'{temiz_kod}' kaydinda PDB dosyasi linki yok.")

    pdb_istek = urllib.request.Request(pdb_url, headers={"User-Agent": "Biyo-Jarvis/4.5"})
    with urllib.request.urlopen(pdb_istek, timeout=30) as pdb_yanit:
        pdb_metin = pdb_yanit.read().decode("utf-8")

    pdb_yolu = os.path.join(cikti_klasoru, f"alphafold_{temiz_kod}.pdb")
    with open(pdb_yolu, "w", encoding="utf-8") as f:
        f.write(pdb_metin)

    # C-alpha (CA) atomlarindan pLDDT guven skorunu hesapla
    plddt_listesi = []
    for satir in pdb_metin.splitlines():
        if satir.startswith("ATOM") and satir[12:16].strip() == "CA":
            try:
                plddt_listesi.append(float(satir[60:66].strip()))
            except ValueError:
                pass

    ort_plddt = round(sum(plddt_listesi) / len(plddt_listesi), 2) if plddt_listesi else 0.0
    yuksek_guven_orani = (
        round(sum(1 for x in plddt_listesi if x >= 70.0) / len(plddt_listesi) * 100.0, 1)
        if plddt_listesi else 0.0
    )

    protein_adi = kayit.get("uniprotDescription") or kayit.get("gene") or temiz_kod
    organizma = kayit.get("organismScientificName") or "Bilinmiyor"
    html_yolu = os.path.join(cikti_klasoru, f"biyo_jarvis_3d_{temiz_kod}.html")

    html = f"""<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="UTF-8">
<title>Biyo-Jarvis v4.5 | 3D Protein Yapisi - {temiz_kod}</title>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<style>
  body {{ margin:0; background:#0b1220; color:#e2e8f0; font-family:Segoe UI,sans-serif; }}
  .ust {{ padding:14px 22px; background:#111c30; border-bottom:1px solid #1e293b; display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:10px; }}
  .baslik {{ font-size:18px; font-weight:700; color:#38bdf8; }}
  .bilgi {{ font-size:13px; color:#cbd5e1; }}
  #sahne {{ width:100vw; height:calc(100vh - 64px); position:relative; }}
</style>
</head>
<body>
<div class="ust">
  <div>
    <div class="baslik">BIYO-JARVIS v4.5 | AlphaFold 3D Model: {temiz_kod}</div>
    <div class="bilgi">{protein_adi} ({organizma}) | Ortalama pLDDT: <b>{ort_plddt}</b> | Yuksek Guven (>=70): <b>%{yuksek_guven_orani}</b></div>
  </div>
  <div class="bilgi">Sol tik: Dondur &bull; Tekerlek: Yakinlastir &bull; Renk: pLDDT (Mavi=Yuksek, Turuncu=Esnek/Duzensiz)</div>
</div>
<div id="sahne"></div>
<script id="pdb-veri" type="text/plain">{pdb_metin}</script>
<script>
  const viewer = $3Dmol.createViewer("sahne", {{ backgroundColor: "#0b1220" }});
  const pdb = document.getElementById("pdb-veri").textContent;
  viewer.addModel(pdb, "pdb");
  viewer.setStyle({{}}, {{
    cartoon: {{
      colorfunc: function(atom) {{
        if (atom.b >= 90) return "#0053d6";
        if (atom.b >= 70) return "#65cbf3";
        if (atom.b >= 50) return "#ffdb13";
        return "#ff7d45";
      }}
    }}
  }});
  viewer.zoomTo();
  viewer.render();
</script>
</body>
</html>"""

    with open(html_yolu, "w", encoding="utf-8") as f:
        f.write(html)

    if tarayicida_ac:
        webbrowser.open(f"file:///{html_yolu.replace(os.sep, '/')}")

    return {
        "uniprot_kodu": temiz_kod,
        "protein_adi": protein_adi,
        "organizma": organizma,
        "amino_asit_sayisi": len(plddt_listesi),
        "ortalama_plddt": ort_plddt,
        "yuksek_guven_orani_yuzde": yuksek_guven_orani,
        "pdb_dosyasi": pdb_yolu,
        "etkilesimli_3d_html": html_yolu,
    }