"""
Biyo-Jarvis v7.5 - Yerel Dosya Okuyucu (FASTA / PDB / PDF / TXT) ve Mini-RAG Motoru
"""

import os
import re
from pypdf import PdfReader

from cekirdek.ncbi_ve_protein import fizikokimyasal_analiz
from cekirdek.crispr_ve_yapi import crispr_grna_tasarla
from cekirdek.sanal_jel import sanal_jel_ve_harita_olustur


def _fasta_ayristir(metin: str) -> tuple[str, str]:
    baslik = "Yuklenen_Sekans"
    parcalar = []
    for satir in metin.splitlines():
        s = satir.strip()
        if not s:
            continue
        if s.startswith(">"):
            if parcalar:
                break
            baslik = s[1:].strip()[:100] or baslik
        else:
            parcalar.append(re.sub(r"[^A-Za-z]", "", s).upper())
    return baslik, "".join(parcalar)


def _dna_mi(sekans: str) -> bool:
    if not sekans:
        return False
    dna_harf = sum(1 for c in sekans if c in "ACGTUN")
    return (dna_harf / len(sekans)) >= 0.85


def _pdb_3d_html_uret(pdb_metin: str, dosya_adi: str, cikti_klasoru: str) -> dict:
    os.makedirs(cikti_klasoru, exist_ok=True)
    temiz_ad = re.sub(r"[^a-zA-Z0-9_-]", "_", os.path.splitext(dosya_adi)[0].lower())
    ca_bfactor = []
    zincirler = set()
    for satir in pdb_metin.splitlines():
        if satir.startswith("ATOM"):
            if len(satir) > 21 and satir[21].strip():
                zincirler.add(satir[21].strip())
            if satir[12:16].strip() == "CA":
                try:
                    ca_bfactor.append(float(satir[60:66].strip()))
                except ValueError:
                    pass

    ort_skor = round(sum(ca_bfactor) / len(ca_bfactor), 2) if ca_bfactor else 0.0
    html_adi = f"biyo_jarvis_3d_yukleme_{temiz_ad}.html"
    html_yolu = os.path.join(cikti_klasoru, html_adi)

    html = f"""<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="UTF-8">
<title>Biyo-Jarvis v7.5 | Yerel 3D PDB - {dosya_adi}</title>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<style>
  body {{ margin:0; background:#0b1220; color:#e2e8f0; font-family:Segoe UI,sans-serif; }}
  .ust {{ padding:12px 20px; background:#111c30; border-bottom:1px solid #1e293b; display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px; }}
  .baslik {{ font-size:16px; font-weight:700; color:#38bdf8; }}
  .bilgi {{ font-size:12px; color:#cbd5e1; }}
  #sahne {{ width:100vw; height:calc(100vh - 58px); position:relative; }}
</style>
</head>
<body>
<div class="ust">
  <div>
    <div class="baslik">BIYO-JARVIS v7.5 | Yerel PDB: {dosya_adi}</div>
    <div class="bilgi">Zincirler: <b>{", ".join(sorted(zincirler)) or "A"}</b> | Kalinti (CA): <b>{len(ca_bfactor)}</b> | Ort. B-Faktor/pLDDT: <b>{ort_skor}</b></div>
  </div>
  <div class="bilgi">Sol tik: Dondur &bull; Tekerlek: Yakinlastir</div>
</div>
<div id="sahne"></div>
<script id="pdb-veri" type="text/plain">{pdb_metin}</script>
<script>
  const viewer = $3Dmol.createViewer("sahne", {{ backgroundColor: "#0b1220" }});
  viewer.addModel(document.getElementById("pdb-veri").textContent, "pdb");
  viewer.setStyle({{}}, {{ cartoon: {{ color: "spectrum" }} }});
  viewer.zoomTo();
  viewer.render();
</script>
</body>
</html>"""

    with open(html_yolu, "w", encoding="utf-8") as f:
        f.write(html)

    return {
        "dosya_turu": "pdb",
        "dosya_adi": dosya_adi,
        "zincirler": sorted(zincirler),
        "amino_asit_sayisi": len(ca_bfactor),
        "ortalama_bfactor_plddt": ort_skor,
        "etkilesimli_3d_html": html_adi,
        "gorsel_guncelle": True,
    }


def dosya_isle(dosya_yolu: str, dosya_adi: str, cikti_klasoru: str = "ciktilar") -> dict:
    """Yuklenen FASTA, PDB, PDF veya TXT dosyasini analiz eder."""
    uzanti = os.path.splitext(dosya_adi)[1].lower()

    if uzanti in (".fasta", ".fa", ".fna", ".faa", ".seq"):
        with open(dosya_yolu, "r", encoding="utf-8-sig", errors="ignore") as f:
            ham = f.read()
        baslik, seq = _fasta_ayristir(ham)
        if len(seq) < 10:
            raise ValueError("FASTA dosyasi icinde gecerli bir dizi bulunamadi.")
        if _dna_mi(seq):
            dna = seq.replace("U", "T")
            gc = round((dna.count("G") + dna.count("C")) / len(dna) * 100.0, 2)
            crispr = crispr_grna_tasarla(dna, en_iyi_adet=3)
            jel_sonuc = None
            gorsel = False
            if len(dna) >= 60:
                jel_sonuc = sanal_jel_ve_harita_olustur(dna, None, 5400, cikti_klasoru)
                gorsel = True
            return {
                "dosya_turu": "fasta_dna",
                "dosya_adi": dosya_adi,
                "baslik": baslik,
                "uzunluk_bp": len(dna),
                "gc_yuzde": gc,
                "crispr_en_iyi_3": crispr["en_iyi_grnalar"],
                "jel_grafigi": jel_sonuc["jel_grafigi"] if jel_sonuc else None,
                "kesim_bantlari_bp": jel_sonuc["kesim_bantlari_bp"] if jel_sonuc else [],
                "gorsel_guncelle": gorsel,
            }
        else:
            analiz = fizikokimyasal_analiz(seq, dosya_adi, baslik, "Yerel FASTA")
            return {
                "dosya_turu": "fasta_protein",
                "dosya_adi": dosya_adi,
                "baslik": baslik,
                "analiz": analiz,
                "gorsel_guncelle": False,
            }

    if uzanti == ".pdb":
        with open(dosya_yolu, "r", encoding="utf-8-sig", errors="ignore") as f:
            pdb_metin = f.read()
        if "ATOM" not in pdb_metin:
            raise ValueError("Gecerli PDB atom kaydi bulunamadi.")
        return _pdb_3d_html_uret(pdb_metin, dosya_adi, cikti_klasoru)

    if uzanti == ".pdf":
        okuyucu = PdfReader(dosya_yolu)
        sayfalar = []
        for idx, sayfa in enumerate(okuyucu.pages, 1):
            t = (sayfa.extract_text() or "").strip()
            if t:
                sayfalar.append(f"[Sayfa {idx}] {t}")
        tam_metin = "\n\n".join(sayfalar)
        if not tam_metin:
            raise ValueError("PDF icinden metin okunamadi (taranmis gorsel olabilir).")
        return {
            "dosya_turu": "pdf",
            "dosya_adi": dosya_adi,
            "sayfa_sayisi": len(okuyucu.pages),
            "karakter_sayisi": len(tam_metin),
            "onizleme": tam_metin[:400],
            "tam_metin": tam_metin[:80000],
            "gorsel_guncelle": False,
        }

    if uzanti == ".txt":
        with open(dosya_yolu, "r", encoding="utf-8-sig", errors="ignore") as f:
            tam_metin = f.read().strip()
        return {
            "dosya_turu": "txt",
            "dosya_adi": dosya_adi,
            "karakter_sayisi": len(tam_metin),
            "onizleme": tam_metin[:400],
            "tam_metin": tam_metin[:80000],
            "gorsel_guncelle": False,
        }

    raise ValueError(f"Desteklenmeyen dosya turu: {uzanti} (FASTA, PDB, PDF veya TXT yukleyin)")


def pdf_alakali_parcalari_sec(tam_metin: str, soru: str, parca_boyutu: int = 900, adet: int = 3) -> str:
    """Yerel Mini-RAG: Yuklu PDF/TXT metninden kullanicinin sorusuna en alakali parcalari secer."""
    if not tam_metin:
        return ""
    parcalar = []
    adim = max(200, parca_boyutu - 150)
    for i in range(0, len(tam_metin), adim):
        p = tam_metin[i : i + parca_boyutu].strip()
        if p:
            parcalar.append(p)
    if len(parcalar) <= adet:
        return "\n---\n".join(parcalar)

    kelimeler = [w for w in re.findall(r"[a-zA-Z0-9]{3,}", soru.lower()) if w not in ("pdf", "dosya", "makale", "nedir", "nasil", "ozetle", "hakkinda", "yukledigim", "bana")]
    if not kelimeler:
        return "\n---\n".join(parcalar[:adet])

    skorlu = []
    for idx, p in enumerate(parcalar):
        pk = p.lower()
        skor = sum(pk.count(w) for w in kelimeler)
        skorlu.append((skor, -idx, p))
    skorlu.sort(reverse=True)
    secilen = [p for skor, _, p in skorlu[:adet] if skor > 0]
    if not secilen:
        secilen = parcalar[:adet]
    return "\n---\n".join(secilen)
