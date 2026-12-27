"""
Biyo-Jarvis v8.0 - Moduler FastAPI v8 Rotalari (APIRouter)
Proje Calisma Alanlari (Workspaces), Proje Bazli Coklu Belge Yukleme,
Deney Manifesti (FAIR/Provenance) ve Canli SSE Cok Adimli Sohbet Akisi.
"""

import json
import os
import re
import urllib.request
from fastapi import APIRouter, File, UploadFile
from fastapi.responses import JSONResponse, StreamingResponse
from pydantic import BaseModel

from ajan_motoru.planlayici import plan_yurut_akis, sonuclardan_llm_prompt_hazirla
from cekirdek.dosya_okuyucu import dosya_isle
from hafiza.depo import depo

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CIKTILAR_DIR = os.path.join(BASE_DIR, "ciktilar")
YUKLEMELER_DIR = os.path.join(BASE_DIR, "yuklemeler")
os.makedirs(CIKTILAR_DIR, exist_ok=True)
os.makedirs(YUKLEMELER_DIR, exist_ok=True)

OLLAMA_MODEL = os.environ.get("BIYO_JARVIS_MODEL", "gemma3:4b")
OLLAMA_URL = os.environ.get("OLLAMA_URL", "http://127.0.0.1:11434/api/chat")

router = APIRouter(prefix="/api/v8", tags=["Biyo-Jarvis v8.0"])


class ProjeOlusturIstek(BaseModel):
    ad: str
    aciklama: str = ""


class V8SohbetIstek(BaseModel):
    mesaj: str
    proje_id: str = "genel"
    onbellek: bool = True


def _sse_paket(veri: dict) -> str:
    return f"data: {json.dumps(veri, ensure_ascii=False, default=str)}\n\n"


def _zengin_yedek_ozet(sonuclar: list[dict]) -> str:
    satirlar = ["Cok adimli laboratuvar analizi tamamlandi (dogrudan arac verileri):"]
    for s in sonuclar:
        if s["durum"] != "ok":
            satirlar.append(f"- [{s['adim']}] {s['baslik']} -> Hata: {s.get('hata')}")
            continue
        arac = s["arac"]
        v = s.get("veri") if isinstance(s.get("veri"), dict) else {}
        if arac == "uniprot_canli_ara":
            k = v.get("en_iyi_kayit") or {}
            satirlar.append(f"- [{s['adim']}] UniProt: {k.get('gen', '')} ({v.get('en_iyi_kod', '')}) - {k.get('protein_adi', '')}, {k.get('uzunluk_aa', '?')} AA.")
        elif arac == "domain_ve_varyant_analiz_et":
            doms = ", ".join(v.get("etkilenen_domainler") or []) or "Belirtilmedi"
            cv = (v.get("clinvar_varyantlari") or [{}])[0]
            cv_txt = f"{cv.get('accession', '-')} ({cv.get('klinik_onem', '-')}, {', '.join(cv.get('hastaliklar') or [])})" if cv else "Kayit yok"
            satirlar.append(f"- [{s['adim']}] ClinVar & InterPro ({v.get('gen_adi', '')} {v.get('mutasyon', '')}): Etkilenen domain: {doms}. ClinVar: {cv_txt}.")
        elif arac == "string_etkilesim_agi":
            partnerler = next((v.get(a) for a in ("etkilesimler", "partnerler", "en_guclu_partnerler", "partner_listesi", "komsu_proteinler") if isinstance(v.get(a), list) and v.get(a)), [])
            p_str = ", ".join(f"{p.get('partner') or p.get('hedef') or p.get('gen', '?')} ({p.get('toplam_skor', p.get('skor', '?'))})" for p in partnerler[:5] if isinstance(p, dict))
            satirlar.append(f"- [{s['adim']}] STRING-db Etkilesim Agi: En guclu partnerler -> {p_str or 'Grafik olusturuldu'}.")
        elif arac == "pubmed_makale_ara":
            mak = (v.get("makaleler") or [])[:3]
            satirlar.append(f"- [{s['adim']}] PubMed ({v.get('toplam_bulunan', 0)} kayit):")
            for m in mak:
                baslik = str(m.get("baslik", "")).strip()
                dergi = f" | {m.get('dergi')}" if m.get("dergi") else ""
                satirlar.append(f"  * PMID:{m.get('pmid')} ({m.get('yil')}, {m.get('atif_sayisi')} atif{dergi}) {baslik}")
        else:
            ek = f" (dosya: {s['cikti_dosyasi']})" if s.get("cikti_dosyasi") else ""
            satirlar.append(f"- [{s['adim']}] {s['baslik']} -> Tamamlandi ({s.get('sure_ms', 0)} ms){ek}")
    return "\n".join(satirlar)


def _ollama_sentezle(proje_id: str, mesaj: str, sonuclar: list[dict]) -> str:
    """Izole proje gecmisi + gercek cok adimli arac sonuclariyla Ollama'dan sifir halusinasyonlu Turkce rapor alir."""
    sistem_mesaji = (
        "Sen Biyo-Jarvis v8.0, profesyonel bir hesaplamali biyoloji arastirma asistanisin. "
        "Sadece verilen gercek arac ciktilarina dayanarak oz, duzenli ve tamamlanmis bir Turkce rapor yaz. "
        "Her calistirilan araci (UniProt, ClinVar/Domain, STRING-db, PubMed) kisa maddelerle mutlaka kapsa. "
        "UniProt aciklamasindaki eski inline PubMed listesini tekrar etme; yalnizca PubMed arama aracindan gelen PMID, yil ve atif sayilarini yaz. "
        "Verilerde olmayan hicbir bilgiyi veya sayiyi uydurma."
    )
    gecmis = depo.mesajlari_getir(proje_id, limit=5)
    if gecmis and gecmis[-1]["rol"] == "user" and gecmis[-1]["icerik"] == mesaj:
        gecmis = gecmis[:-1]

    mesajlar = [{"role": "system", "content": sistem_mesaji}]
    for m in gecmis[-2:]:
        rol = "assistant" if m["rol"] in ("assistant", "bot") else "user"
        mesajlar.append({"role": rol, "content": (m["icerik"] or "")[:300]})

    kullanici_prompt = sonuclardan_llm_prompt_hazirla(mesaj, sonuclar)
    mesajlar.append({"role": "user", "content": kullanici_prompt})

    govde = json.dumps({
        "model": OLLAMA_MODEL,
        "messages": mesajlar,
        "stream": False,
        "options": {"temperature": 0.2, "num_predict": 700},
    }).encode("utf-8")

    try:
        req = urllib.request.Request(
            OLLAMA_URL,
            data=govde,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=180) as resp:
            veri = json.loads(resp.read().decode("utf-8"))
        icerik = ((veri.get("message") or {}).get("content") or "").strip()
        if icerik:
            return icerik
    except Exception as e:
        print(f"[V8 OLLAMA UYARI] {e}")
        if not sonuclar:
            return f"Yerel dil modeline ({OLLAMA_MODEL}) ulasilamadi: {e}. Ollama servisinin acik oldugunu kontrol et dostum."

    return _zengin_yedek_ozet(sonuclar)


# --- 1) PROJE CALISMA ALANLARI (WORKSPACES) ---
@router.get("/projeler")
def projeleri_listele():
    return {
        "durum": "ok",
        "projeler": depo.proje_listele(),
        "onbellek": depo.cache_istatistik(),
        "model": OLLAMA_MODEL,
    }


@router.post("/projeler")
def proje_olustur(veri: ProjeOlusturIstek):
    try:
        p = depo.proje_olustur(veri.ad, veri.aciklama)
        return {"durum": "ok", "proje": p, "projeler": depo.proje_listele()}
    except Exception as e:
        return JSONResponse(status_code=400, content={"durum": "hata", "mesaj": str(e)})


@router.delete("/projeler/{proje_id}")
def proje_sil(proje_id: str):
    try:
        silindi = depo.proje_sil(proje_id)
        return {"durum": "ok", "silindi": silindi, "projeler": depo.proje_listele()}
    except Exception as e:
        return JSONResponse(status_code=400, content={"durum": "hata", "mesaj": str(e)})


@router.get("/projeler/{proje_id}/durum")
def proje_durumu(proje_id: str):
    pid = proje_id if depo.proje_var_mi(proje_id) else "genel"
    baglam = depo.baglam_oku(pid)
    baglam.pop("aktif_belge_metin", None)
    return {
        "durum": "ok",
        "proje_id": pid,
        "mesajlar": depo.mesajlari_getir(pid, limit=40),
        "baglam": baglam,
        "belgeler": depo.belgeleri_getir(pid, metin_dahil=False),
        "deneyler": depo.deneyleri_getir(pid, limit=25),
    }


@router.post("/projeler/{proje_id}/sifirla")
def proje_sifirla(proje_id: str):
    pid = proje_id if depo.proje_var_mi(proje_id) else "genel"
    depo.proje_hafiza_sifirla(pid)
    return {"durum": "ok", "proje_id": pid, "mesaj": f"'{pid}' calisma alaninin sohbet ve baglami temizlendi."}


@router.get("/projeler/{proje_id}/manifest")
def proje_manifesti(proje_id: str):
    """FAIR uyumlu tekrarlanabilirlik ve SHA-256 denetim izi manifesti dondurur."""
    pid = proje_id if depo.proje_var_mi(proje_id) else "genel"
    baglam = depo.baglam_oku(pid)
    baglam.pop("aktif_belge_metin", None)
    return {
        "sema": "biyo-jarvis-provenance/v1",
        "surum": "8.0",
        "proje_id": pid,
        "baglam": baglam,
        "belgeler": depo.belgeleri_getir(pid, metin_dahil=False),
        "deney_kayitlari": depo.deneyleri_getir(pid, limit=100),
    }


# --- 2) PROJE BAZLI COKLU DOSYA YUKLEME ---
@router.post("/projeler/{proje_id}/dosya_yukle")
async def proje_dosya_yukle(proje_id: str, dosya: UploadFile = File(...)):
    pid = proje_id if depo.proje_var_mi(proje_id) else "genel"
    try:
        ham_ad = os.path.basename(dosya.filename or "dosya.txt")
        guvenli_ad = re.sub(r"[^a-zA-Z0-9._-]", "_", ham_ad)
        proje_yukleme_dir = os.path.join(YUKLEMELER_DIR, pid)
        os.makedirs(proje_yukleme_dir, exist_ok=True)
        kayit_yolu = os.path.join(proje_yukleme_dir, guvenli_ad)

        icerik = await dosya.read()
        with open(kayit_yolu, "wb") as f:
            f.write(icerik)

        sonuc = dosya_isle(kayit_yolu, guvenli_ad, CIKTILAR_DIR)
        tur = sonuc.get("dosya_turu")

        if tur in ("pdf", "txt"):
            tam_metin = sonuc.pop("tam_metin", "")
            depo.belge_ekle(pid, guvenli_ad, tur, tam_metin)
            belge_sayisi = len(depo.belgeleri_getir(pid, metin_dahil=False))
            sayfa_bilgi = f" ({sonuc.get('sayfa_sayisi')} sayfa)" if tur == "pdf" else ""
            ozet = (
                f"[{pid}] {guvenli_ad}{sayfa_bilgi} proje arsivine eklendi "
                f"({sonuc.get('karakter_sayisi')} karakter, toplam {belge_sayisi} belge)."
            )
            depo.deney_kaydet(pid, "belge_yukle", {"dosya": guvenli_ad, "tur": tur}, "ok", ozet, guvenli_ad, kayit_yolu)
        elif tur == "fasta_dna":
            bantlar = ", ".join(str(x) for x in sonuc.get("kesim_bantlari_bp", []))
            ozet = (
                f"[{pid}] DNA FASTA ({guvenli_ad}) analiz edildi: {sonuc['uzunluk_bp']} bp, GC %{sonuc['gc_yuzde']}. "
                f"CRISPR hedefleri secildi ve sanal jel uretildi (bantlar: {bantlar} bp)."
            )
            jel_ad = sonuc.get("jel_grafigi") or ""
            jel_yol = os.path.join(CIKTILAR_DIR, jel_ad) if jel_ad else ""
            depo.deney_kaydet(pid, "fasta_dna_analiz", {"dosya": guvenli_ad}, "ok", ozet, jel_ad, jel_yol)
        elif tur == "fasta_protein":
            a = sonuc["analiz"]
            ozet = (
                f"[{pid}] Protein FASTA ({guvenli_ad}) analiz edildi: {a['uzunluk']} AA, "
                f"pI {round(a['pi'], 2)}, GRAVY {round(a['gravy'], 3)}, kararsizlik {round(a['kararsizlik'], 2)}."
            )
            depo.deney_kaydet(pid, "fasta_protein_analiz", {"dosya": guvenli_ad}, "ok", ozet, guvenli_ad, kayit_yolu)
        elif tur == "pdb":
            ozet = (
                f"[{pid}] 3D PDB ({guvenli_ad}) yuklendi: {sonuc['amino_asit_sayisi']} kalinti, "
                f"zincirler {', '.join(sonuc['zincirler']) or 'A'}. 3D sahne guncellendi."
            )
            html_ad = sonuc.get("etkilesimli_3d_html") or ""
            html_yol = os.path.join(CIKTILAR_DIR, html_ad) if html_ad else ""
            depo.deney_kaydet(pid, "pdb_3d_yukle", {"dosya": guvenli_ad}, "ok", ozet, html_ad, html_yol)
        else:
            ozet = f"[{pid}] {guvenli_ad} basariyla islendi."

        depo.mesaj_ekle(pid, "assistant", ozet)
        return {
            "durum": "ok",
            "proje_id": pid,
            "ozet": ozet,
            "sonuc": sonuc,
            "gorsel_guncelle": bool(sonuc.get("gorsel_guncelle")),
            "belgeler": depo.belgeleri_getir(pid, metin_dahil=False),
        }
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


# --- 3) CANLI SSE COK ADIMLI OTONOM SOHBET AKISI ---
@router.post("/sohbet_akis")
def v8_sohbet_akis(veri: V8SohbetIstek):
    mesaj = (veri.mesaj or "").strip()
    pid = veri.proje_id if depo.proje_var_mi(veri.proje_id) else "genel"
    if not mesaj:
        return JSONResponse(status_code=400, content={"durum": "hata", "mesaj": "Mesaj bos olamaz."})

    def olay_uretici():
        kucuk = mesaj.lower()
        if any(x in kucuk for x in ["hafizayi sifirla", "haf?zay? s?f?rla", "sohbeti temizle"]):
            depo.proje_hafiza_sifirla(pid)
            yanit = f"'{pid}' calisma alaninin sohbet hafizasi ve proje baglami sifirlandi dostum."
            yield _sse_paket({
                "olay": "yanit_hazir",
                "proje_id": pid,
                "yanit": yanit,
                "gorsel_guncelle": False,
                "adim_sayisi": 0,
                "deneyler": [],
            })
            return

        depo.mesaj_ekle(pid, "user", mesaj)
        sonuclar = []
        gorsel_guncelle = False

        for ev in plan_yurut_akis(mesaj, pid, depo, onbellek_kullan=veri.onbellek):
            if ev["olay"] == "tamamlandi":
                sonuclar = ev["sonuclar"]
                gorsel_guncelle = ev["gorsel_guncelle"]
            else:
                yield _sse_paket(ev)

        yield _sse_paket({
            "olay": "llm_basladi",
            "mesaj": f"Bilimsel veriler sentezleniyor ({OLLAMA_MODEL})...",
        })

        yanit = _ollama_sentezle(pid, mesaj, sonuclar)
        depo.mesaj_ekle(pid, "assistant", yanit)

        deney_ozetleri = [
            {
                "adim": s["adim"],
                "arac": s["arac"],
                "baslik": s["baslik"],
                "durum": s["durum"],
                "sure_ms": s.get("sure_ms", 0),
                "onbellekten": s.get("onbellekten", False),
                "cikti_dosyasi": s.get("cikti_dosyasi", ""),
                "sha256": (s.get("sha256") or "")[:12],
            }
            for s in sonuclar
        ]

        yield _sse_paket({
            "olay": "yanit_hazir",
            "proje_id": pid,
            "yanit": yanit,
            "gorsel_guncelle": gorsel_guncelle,
            "adim_sayisi": len(sonuclar),
            "deneyler": deney_ozetleri,
        })

    return StreamingResponse(
        olay_uretici(),
        media_type="text/event-stream",
        headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"},
    )
