"""
Biyo-Jarvis v3.5 - Koyu Temali Bilimsel HTML Rapor Ureticisi
"""

import os
from datetime import datetime
from rapor.yerel_ai import OLLAMA_MODEL

HTML_CSS = """
body { font-family: 'Segoe UI', Tahoma, sans-serif; background: #0f172a; color: #e2e8f0; margin: 0; padding: 30px; }
.container { max-width: 1080px; margin: auto; }
header { border-bottom: 2px solid #00d4ff; padding-bottom: 15px; margin-bottom: 25px; }
header h1 { margin: 0; color: #00d4ff; font-size: 26px; }
header p { margin: 6px 0 0; color: #94a3b8; font-size: 14px; }
.kart { background: #1e293b; border: 1px solid #334155; border-radius: 10px; padding: 20px; margin-bottom: 22px; }
h2 { color: #38bdf8; margin-top: 0; font-size: 18px; }
table { width: 100%; border-collapse: collapse; margin-top: 10px; font-size: 13px; }
th, td { border: 1px solid #334155; padding: 9px; text-align: left; }
th { background: #0f172a; color: #00d4ff; }
img { max-width: 100%; border-radius: 8px; margin-top: 15px; border: 1px solid #475569; background: #fff; }
.uyari { background: #450a0a; border-left: 4px solid #ef4444; padding: 12px; margin-top: 10px; border-radius: 4px; color: #fecaca; }
code { background: #0f172a; padding: 2px 6px; border-radius: 4px; color: #a5f3fc; }
footer { text-align: center; color: #64748b; font-size: 12px; margin-top: 30px; }
"""


def _protein_tablosu_html(proteinler):
    return "".join(
        f"<tr><td><strong>{p['etiket']}</strong></td><td>{p['tam_ad']}</td><td><em>{p['tur']}</em></td>"
        f"<td>{p['uzunluk']} AA</td><td>{p['pi']:.2f}</td><td>{p['gravy']:.3f}</td><td>{p['kararsizlik']:.2f}</td></tr>"
        for p in proteinler
    )


def _ai_kart_html(ai_yorum, bolum_no):
    if not ai_yorum:
        return ""
    metin = ai_yorum.replace("\n", "<br>")
    return (
        f'<section class="kart" style="border-color:#00d4ff;">'
        f'<h2>{bolum_no}. Biyo-Jarvis AI Yorumu (Yerel / Cevrimdisi - {OLLAMA_MODEL})</h2>'
        f'<p style="line-height:1.65;">{metin}</p></section>'
    )


def html_rapor_olustur(proje_adi, proteinler, hizalama=None, dna_rapor=None, ai_yorum="", cikti_klasoru="ciktilar"):
    os.makedirs(cikti_klasoru, exist_ok=True)
    tarih = datetime.now().strftime("%d.%m.%Y %H:%M")

    hizalama_html = ""
    if hizalama:
        uyari = f'<div class="uyari"><strong>BILIMSEL UYARI:</strong> {hizalama["uyari"]}</div>' if hizalama["uyari"] else ""
        hizalama_html = f"""<section class="kart">
<h2>2. Global Hizalama (BLOSUM62) ve Korunmusluk Grafigi</h2>
<p><strong>Karsilastirma:</strong> {hizalama['etiket_1']} vs {hizalama['etiket_2']} &nbsp;|&nbsp;
<strong>Skor:</strong> {hizalama['skor']:.1f} &nbsp;|&nbsp;
<strong>Eslesme:</strong> {hizalama['eslesme']}/{hizalama['toplam']} (<strong>%{hizalama['benzerlik']:.2f}</strong>)</p>
{uyari}<img src="{hizalama['grafik_dosyasi']}" alt="Hizalama Grafigi"></section>"""

    dna_html, primer_html = "", ""
    if dna_rapor:
        enzim_satirlari = "".join(
            f'<tr><td><strong>{ad}</strong></td><td><code>{site}</code></td><td>{o_len}</td><td>{p_len}</td>'
            f'<td style="color:{"#22c55e" if p_len == 0 else "#f59e0b"}; font-weight:bold;">{durum}</td></tr>'
            for ad, site, o_len, p_len, durum in dna_rapor["enzimler"]
        )
        korundu = "EVET (%100)" if dna_rapor["ayni_mi"] else "HAYIR"
        dna_html = f"""<section class="kart">
<h2>3. DNA Chisel Kodon Optimizasyonu &amp; Restriksiyon Haritasi</h2>
<p><strong>CDS:</strong> {dna_rapor['cds_ad']} ({dna_rapor['uzunluk']} bp) &nbsp;|&nbsp;
<strong>Hedef Organizma:</strong> <code>{dna_rapor['hedef_organizma']}</code> &nbsp;|&nbsp;
<strong>Orijinal GC:</strong> %{dna_rapor['orj_gc']:.2f} &nbsp;&rarr;&nbsp;
<strong>Optimize GC:</strong> %{dna_rapor['opt_gc']:.2f}</p>
<p><strong>Protein Korundu mu?:</strong> {korundu} &nbsp;|&nbsp;
<strong>FASTA:</strong> <code>{dna_rapor['fasta_dosyasi']}</code></p>
<table><thead><tr><th>Enzim</th><th>Tanima</th><th>Orijinal</th><th>DNA Chisel</th><th>Durum</th></tr></thead>
<tbody>{enzim_satirlari}</tbody></table></section>"""

        pr = dna_rapor["primer"]
        primer_html = f"""<section class="kart">
<h2>4. Termodinamik PCR Primer Tasarimi (primer3-py)</h2>
<p><strong>Amplikon:</strong> {pr['amplikon_bp']} bp &nbsp;|&nbsp;
<strong>Tm Farki:</strong> <span style="color:#22c55e; font-weight:bold;">{pr['tm_fark']:.2f} &deg;C</span> &nbsp;|&nbsp;
<strong>Heterodimer &Delta;G:</strong> {pr['heterodimer_dg']:.2f} kcal/mol</p>
<table><thead><tr><th>Primer</th><th>Dizi (5' &rarr; 3')</th><th>Uzunluk</th><th>GC %</th><th>Tm</th><th>Hairpin / Homodimer &Delta;G</th></tr></thead><tbody>
<tr><td><strong>Forward</strong></td><td><code>{pr['fwd_seq']}</code></td><td>{pr['fwd_len']} bp</td><td>%{pr['fwd_gc']:.1f}</td><td>{pr['fwd_tm']:.1f} &deg;C</td><td>{pr['fwd_hairpin_dg']:.2f} / {pr['fwd_homodimer_dg']:.2f} kcal/mol</td></tr>
<tr><td><strong>Reverse</strong></td><td><code>{pr['rev_seq']}</code></td><td>{pr['rev_len']} bp</td><td>%{pr['rev_gc']:.1f}</td><td>{pr['rev_tm']:.1f} &deg;C</td><td>{pr['rev_hairpin_dg']:.2f} / {pr['rev_homodimer_dg']:.2f} kcal/mol</td></tr>
<tr><td><strong>Forward + EcoRI</strong></td><td><code>{pr['fwd_kuyruk']}</code></td><td>{len(pr['fwd_kuyruk'])} bp</td><td>-</td><td>-</td><td>Klonlamaya Hazir</td></tr>
<tr><td><strong>Reverse + NotI</strong></td><td><code>{pr['rev_kuyruk']}</code></td><td>{len(pr['rev_kuyruk'])} bp</td><td>-</td><td>-</td><td>Klonlamaya Hazir</td></tr>
</tbody></table></section>"""

    html = f"""<!DOCTYPE html>
<html lang="tr">
<head><meta charset="UTF-8"><title>Biyo-Jarvis v3.5 Raporu - {proje_adi}</title><style>{HTML_CSS}</style></head>
<body><div class="container">
<header><h1>BIYO-JARVIS v3.5 | PROFESYONEL SENTETIK BIYOLOJI RAPORU</h1>
<p>Proje: <strong>{proje_adi}</strong> &nbsp;|&nbsp; Motorlar: DNA Chisel + primer3-py + Ollama ({OLLAMA_MODEL}) &nbsp;|&nbsp; Tarih: {tarih}</p></header>
<section class="kart"><h2>1. Protein Fizikokimyasal Profilleri</h2>
<table><thead><tr><th>Kod</th><th>Tam Ad</th><th>Tur</th><th>Uzunluk</th><th>pI</th><th>GRAVY</th><th>Kararsizlik</th></tr></thead>
<tbody>{_protein_tablosu_html(proteinler)}</tbody></table></section>
{hizalama_html}{dna_html}{primer_html}{_ai_kart_html(ai_yorum, 5)}
<footer>Biyo-Jarvis v3.5 (Yerel AI: {OLLAMA_MODEL}) tarafindan otomatik uretilmistir.</footer>
</div></body></html>"""

    dosya_yolu = os.path.join(cikti_klasoru, f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_rapor.html")
    with open(dosya_yolu, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"[OK] HTML Rapor olusturuldu: {dosya_yolu}")
    return dosya_yolu


def filogenetik_rapor_olustur(proje_adi, proteinler, etiketler, matris, agac_dosyasi, ai_yorum="", cikti_klasoru="ciktilar"):
    os.makedirs(cikti_klasoru, exist_ok=True)
    tarih = datetime.now().strftime("%d.%m.%Y %H:%M")
    n = len(etiketler)
    m_baslik = "<th>Tur</th>" + "".join(f"<th>{e}</th>" for e in etiketler)
    m_satir = "".join(
        f"<tr><td><strong>{e}</strong></td>" + "".join(f"<td>%{matris[i][j]:.2f}</td>" for j in range(n)) + "</tr>"
        for i, e in enumerate(etiketler)
    )

    html = f"""<!DOCTYPE html>
<html lang="tr">
<head><meta charset="UTF-8"><title>Biyo-Jarvis v3.5 Filogenetik - {proje_adi}</title><style>{HTML_CSS}</style></head>
<body><div class="container">
<header><h1>BIYO-JARVIS v3.5 | COKLU TUR &amp; FILOGENETIK RAPOR</h1>
<p>Proje: <strong>{proje_adi}</strong> &nbsp;|&nbsp; Tur Sayisi: <strong>{n}</strong> &nbsp;|&nbsp; Tarih: {tarih}</p></header>
<section class="kart"><h2>1. Protein Fizikokimyasal Profilleri</h2>
<table><thead><tr><th>Kod</th><th>Tam Ad</th><th>Tur</th><th>Uzunluk</th><th>pI</th><th>GRAVY</th><th>Kararsizlik</th></tr></thead>
<tbody>{_protein_tablosu_html(proteinler)}</tbody></table></section>
<section class="kart"><h2>2. Ikili Benzerlik Matrisi (% Identity - BLOSUM62)</h2>
<table><thead><tr>{m_baslik}</tr></thead><tbody>{m_satir}</tbody></table></section>
<section class="kart"><h2>3. Evrimsel Akrabalik Agaci (UPGMA)</h2><img src="{agac_dosyasi}" alt="UPGMA Agaci"></section>
{_ai_kart_html(ai_yorum, 4)}
<footer>Biyo-Jarvis v3.5 (Yerel AI: {OLLAMA_MODEL}) tarafindan otomatik uretilmistir.</footer>
</div></body></html>"""

    dosya_yolu = os.path.join(cikti_klasoru, f"biyo_jarvis_{proje_adi.lower().replace(' ', '_')}_filogenetik_rapor.html")
    with open(dosya_yolu, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"[OK] Filogenetik HTML Rapor olusturuldu: {dosya_yolu}")
    return dosya_yolu