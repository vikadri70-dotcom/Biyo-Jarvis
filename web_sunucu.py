import re
import json
import os
import urllib.request
import edge_tts
from fastapi import FastAPI
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from mcp_arac.sunucu import (
    alphafold_3d_yapi_getir,
    crispr_grna_tasarla_araci,
    dna_optimize_ve_primer_tasarla,
    filogenetik_agac_olustur,
    ikili_hizalama_yap,
    klonlama_kaseti_tasarla,
    nokta_mutasyonu_simule_et,
    protein_analiz_et,
    tam_rapor_calistir,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CIKTILAR_DIR = os.path.join(BASE_DIR, "ciktilar")
ARAYUZ_DIR = os.path.join(BASE_DIR, "arayuz")
os.makedirs(CIKTILAR_DIR, exist_ok=True)
os.makedirs(ARAYUZ_DIR, exist_ok=True)

app = FastAPI(title="Biyo-Jarvis v6.1 Kokpit")
app.mount("/ciktilar", StaticFiles(directory=CIKTILAR_DIR), name="ciktilar")


class HizalaIstek(BaseModel):
    kod1: str
    kod2: str
    etiket: str = "Kokpit_Hizalama"


class KodIstek(BaseModel):
    kod: str


class MutasyonIstek(BaseModel):
    kod: str
    mutasyonlar: str


class DnaIstek(BaseModel):
    cds_kodu: str
    hedef_organizma: str = "h_sapiens"
    proje_adi: str = "Kokpit_DNA"
    his_tag_ekle: bool = True


class CrisprIstek(BaseModel):
    cds_kodu: str
    en_iyi_adet: int = 5


class FilogeniIstek(BaseModel):
    kodlar: str
    proje_adi: str = "Kokpit_Filogeni"


class TamRaporIstek(BaseModel):
    proje_adi: str = "Kokpit_Rapor"
    protein1_kodu: str
    protein2_kodu: str = ""
    cds_kodu: str = ""
    hedef_organizma: str = "h_sapiens"


class SohbetIstek(BaseModel):
    mesaj: str


class TtsIstek(BaseModel):
    metin: str
    mod: str = "jarvis"


@app.get("/")
def ana_sayfa():
    return FileResponse(os.path.join(ARAYUZ_DIR, "index.html"))


@app.get("/api/dosyalar")
def dosyalari_listele():
    dosyalar = []
    for ad in os.listdir(CIKTILAR_DIR):
        if ad.endswith((".png", ".html")):
            tam_yol = os.path.join(CIKTILAR_DIR, ad)
            dosyalar.append(
                {
                    "ad": ad,
                    "tur": "html" if ad.endswith(".html") else "png",
                    "url": f"/ciktilar/{ad}",
                    "zaman": os.path.getmtime(tam_yol),
                }
            )
    dosyalar.sort(key=lambda x: x["zaman"], reverse=True)
    return dosyalar


def _env_anahtar_oku(isim: str) -> str:
    val = os.environ.get(isim, "").strip()
    if val:
        return val
    env_yol = os.path.join(BASE_DIR, ".env")
    if os.path.exists(env_yol):
        with open(env_yol, "r", encoding="utf-8-sig") as ef:
            for satir in ef:
                satir = satir.strip()
                if satir.startswith(isim + "="):
                    return satir.split("=", 1)[1].strip().strip('"').strip("'")
    return ""


@app.post("/api/tts")
async def api_tts(veri: TtsIstek):
    temiz = veri.metin.replace("*", "").replace("#", "").replace("`", "").strip()[:450]
    if not temiz:
        return Response(content=b"", media_type="audio/mpeg")

    el_key = _env_anahtar_oku("ELEVENLABS_API_KEY")
    if el_key and el_key != "BURAYA_ANAHTARINI_YAPISTIR":
        el_sesler = {
            "jarvis": "onwK4e9ZLuTAKqWW03F9",     # George (Tok, karizmatik erkek)
            "emel": "EXAVITQu4vr4xnSDxMaL",       # Sarah (Dogal kadin)
            "en_jarvis": "nPczCjzI2devNBz1zQrb",  # Brian (Derin anlatici)
        }
        voice_id = el_sesler.get(veri.mod, el_sesler["jarvis"])
        try:
            el_payload = json.dumps({
                "text": temiz,
                "model_id": "eleven_multilingual_v2",
                "voice_settings": {"stability": 0.45, "similarity_boost": 0.78}
            }).encode("utf-8")
            req = urllib.request.Request(
                f"https://api.elevenlabs.io/v1/text-to-speech/{voice_id}",
                data=el_payload,
                headers={
                    "xi-api-key": el_key,
                    "Content-Type": "application/json",
                    "Accept": "audio/mpeg",
                },
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=25) as resp:
                print(f"[TTS] ElevenLabs AKTIF -> Voice ID: {voice_id}")
                return Response(content=resp.read(), media_type="audio/mpeg")
        except Exception as el_err:
            detay = el_err.read().decode("utf-8", errors="ignore") if hasattr(el_err, "read") else ""
            print(f"[TTS Uyari] ElevenLabs hatasi: {el_err} | {detay}")

    sesler = {
        "jarvis": ("tr-TR-AhmetNeural", "-2Hz", "+0%"),
        "emel": ("tr-TR-EmelNeural", "+0Hz", "+0%"),
        "en_jarvis": ("en-GB-RyanNeural", "-6Hz", "+2%"),
    }
    ses, pitch, rate = sesler.get(veri.mod, sesler["jarvis"])
    try:
        comm = edge_tts.Communicate(temiz, voice=ses, pitch=pitch, rate=rate)
        parcalar = []
        async for chunk in comm.stream():
            if chunk["type"] == "audio":
                parcalar.append(chunk["data"])
        return Response(content=b"".join(parcalar), media_type="audio/mpeg")
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})
@app.post("/api/hizala")
def api_hizala(veri: HizalaIstek):
    try:
        return {"durum": "ok", "sonuc": ikili_hizalama_yap(veri.kod1.strip(), veri.kod2.strip(), veri.etiket.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/protein")
def api_protein(veri: KodIstek):
    try:
        return {"durum": "ok", "sonuc": protein_analiz_et(veri.kod.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/alphafold")
def api_alphafold(veri: KodIstek):
    try:
        return {"durum": "ok", "sonuc": alphafold_3d_yapi_getir(veri.kod.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/mutasyon")
def api_mutasyon(veri: MutasyonIstek):
    try:
        liste = [m.strip() for m in veri.mutasyonlar.split(",") if m.strip()]
        return {"durum": "ok", "sonuc": nokta_mutasyonu_simule_et(veri.kod.strip(), liste)}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/dna")
def api_dna(veri: DnaIstek):
    try:
        return {"durum": "ok", "sonuc": dna_optimize_ve_primer_tasarla(veri.cds_kodu.strip(), veri.hedef_organizma.strip(), veri.proje_adi.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/crispr")
def api_crispr(veri: CrisprIstek):
    try:
        return {"durum": "ok", "sonuc": crispr_grna_tasarla_araci(veri.cds_kodu.strip(), veri.en_iyi_adet)}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/kaset")
def api_kaset(veri: DnaIstek):
    try:
        return {"durum": "ok", "sonuc": klonlama_kaseti_tasarla(veri.cds_kodu.strip(), veri.hedef_organizma.strip(), veri.proje_adi.strip(), veri.his_tag_ekle)}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/filogeni")
def api_filogeni(veri: FilogeniIstek):
    try:
        liste = [k.strip() for k in veri.kodlar.split(",") if k.strip()]
        return {"durum": "ok", "sonuc": filogenetik_agac_olustur(liste, veri.proje_adi.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/tam_rapor")
def api_tam_rapor(veri: TamRaporIstek):
    try:
        return {"durum": "ok", "sonuc": tam_rapor_calistir(veri.proje_adi.strip(), veri.protein1_kodu.strip(), veri.protein2_kodu.strip(), veri.cds_kodu.strip(), veri.hedef_organizma.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


SOHBET_HAFIZASI = []
SON_BAGLAM = {"protein": "", "cds": ""}

BILINEN_PROTEINLER = {
    "dsup": "P0DOW4.1",
    "d-sup": "P0DOW4.1",
    "d sup": "P0DOW4.1",
    "d-sub": "P0DOW4.1",
    "d sub": "P0DOW4.1",
    "dsub": "P0DOW4.1",
    "tardigrad": "P0DOW4.1",
    "tardigrat": "P0DOW4.1",
    "su ay?s?": "P0DOW4.1",
    "su ayisi": "P0DOW4.1",
    "aksolotl": "A0A3G1HU35",
    "aksolot": "A0A3G1HU35",
    "axolotl": "A0A3G1HU35",
    "axolot": "A0A3G1HU35",
    "spalt": "A0A3G1HU35",
    "sall4": "Q9UJQ4",
    "sall 4": "Q9UJQ4",
    "sal4": "Q9UJQ4",
    "gfp": "P42212",
    "p53": "P04637",
    "tp53": "P04637",
    "insulin": "P01308",
    "ins?lin": "P01308",
    "cas9": "Q99ZW2",
    "cas 9": "Q99ZW2",
    "kas9": "Q99ZW2",
}

BILINEN_CDS = {
    "dsup": "LC050827.1",
    "d-sup": "LC050827.1",
    "d sup": "LC050827.1",
    "d-sub": "LC050827.1",
    "d sub": "LC050827.1",
    "dsub": "LC050827.1",
    "tardigrad": "LC050827.1",
    "tardigrat": "LC050827.1",
    "su ay?s?": "LC050827.1",
    "su ayisi": "LC050827.1",
}


def _kodlari_cikar(mesaj: str):
    ham_kodlar = re.findall(r"\b(?:[A-Z]{2}_\d+(?:\.\d+)?|[A-Z]{1,3}\d{4,}[A-Z0-9]*(?:\.\d+)?|[OPQ][0-9][A-Z0-9]{3}[0-9](?:\.\d+)?|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9](?:\.\d+)?)\b", mesaj.upper())
    mutasyonlar = re.findall(r"\b[ACDEFGHIKLMNPQRSTVWY]\d{1,5}[ACDEFGHIKLMNPQRSTVWY]\b", mesaj.upper())
    kodlar = [k for k in ham_kodlar if k not in mutasyonlar]
    kucuk = mesaj.lower()
    if not kodlar:
        for anahtar, deger in BILINEN_PROTEINLER.items():
            if anahtar in kucuk and deger not in kodlar:
                kodlar.append(deger)
    cds_aday = ""
    for anahtar, deger in BILINEN_CDS.items():
        if anahtar in kucuk:
            cds_aday = deger
            break
    if not cds_aday:
        for k in kodlar:
            if re.match(r"^(?:[A-Z]{2}\d{5,}|NM_|XM_|NC_)", k):
                cds_aday = k
                break
    return kodlar, mutasyonlar, cds_aday


def _ajan_arac_calistir(mesaj: str):
    kucuk = mesaj.lower()
    kodlar, mutasyonlar, cds_aday = _kodlari_cikar(mesaj)

    if kodlar:
        SON_BAGLAM["protein"] = kodlar[0]
    if cds_aday:
        SON_BAGLAM["cds"] = cds_aday

    p1 = kodlar[0] if kodlar else SON_BAGLAM["protein"]
    cds = cds_aday or (kodlar[0] if kodlar else SON_BAGLAM["cds"])

    if any(k in kucuk for k in ["hizala", "kar??la?t?r", "karsilastir", "alignment"]) and len(kodlar) >= 2:
        print(f"[AJAN] ikili_hizalama_yap({kodlar[0]}, {kodlar[1]})")
        return "ikili_hizalama_yap", ikili_hizalama_yap(kodlar[0], kodlar[1], "Jarvis_Sohbet_Hizalama"), True

    if any(k in kucuk for k in ["filogenetik", "a?a?", "agac", "evrimsel"]) and len(kodlar) >= 2:
        print(f"[AJAN] filogenetik_agac_olustur({kodlar})")
        return "filogenetik_agac_olustur", filogenetik_agac_olustur(kodlar, "Jarvis_Filogeni"), True

    if any(k in kucuk for k in ["3d", "?? boyut", "uc boyut", "alphafold", "yap?s?n? a?", "yapisini ac", "yap?s?n? g?ster", "yapisini goster"]) and p1:
        print(f"[AJAN] alphafold_3d_yapi_getir({p1})")
        return "alphafold_3d_yapi_getir", alphafold_3d_yapi_getir(p1), True

    if any(k in kucuk for k in ["mutasyon", "mutant"]) and mutasyonlar and p1:
        print(f"[AJAN] nokta_mutasyonu_simule_et({p1}, {mutasyonlar})")
        return "nokta_mutasyonu_simule_et", nokta_mutasyonu_simule_et(p1, mutasyonlar), False

    if any(k in kucuk for k in ["crispr", "grna", "guide"]) and cds:
        print(f"[AJAN] crispr_grna_tasarla_araci({cds})")
        return "crispr_grna_tasarla_araci", crispr_grna_tasarla_araci(cds, 5), False

    if any(k in kucuk for k in ["kaset", "klonlama", "plazmid"]) and cds:
        print(f"[AJAN] klonlama_kaseti_tasarla({cds})")
        return "klonlama_kaseti_tasarla", klonlama_kaseti_tasarla(cds, "h_sapiens", "Jarvis_Kaset", True), True

    if any(k in kucuk for k in ["primer", "optimize", "kodon", "pcr"]) and cds:
        print(f"[AJAN] dna_optimize_ve_primer_tasarla({cds})")
        return "dna_optimize_ve_primer_tasarla", dna_optimize_ve_primer_tasarla(cds, "h_sapiens", "Jarvis_DNA"), False

    if any(k in kucuk for k in ["fizikokimyasal", "analiz", "?zellik", "ozellik", "gravy", "karars?zl?k", "kararsizlik", "izoelektrik", "molek?l a??rl???", "molekul agirligi", "profil"]) and p1:
        print(f"[AJAN] protein_analiz_et({p1})")
        return "protein_analiz_et", protein_analiz_et(p1), False

    return None, None, False


@app.post("/api/sohbet_sifirla")
def api_sohbet_sifirla():
    SOHBET_HAFIZASI.clear()
    SON_BAGLAM["protein"] = ""
    SON_BAGLAM["cds"] = ""
    print("[HAFIZA] Sohbet hafizasi sifirlandi.")
    return {"durum": "ok", "mesaj": "Sohbet haf?zas? s?f?rland?, temiz bir sayfa a?t?k dostum."}


@app.post("/api/sohbet")
def api_sohbet(veri: SohbetIstek):
    mesaj = veri.mesaj.strip()
    if any(k in mesaj.lower() for k in ["haf?zay? s?f?rla", "hafizayi sifirla", "sohbeti s?f?rla", "sohbeti sifirla", "sohbeti temizle"]):
        api_sohbet_sifirla()
        return {"durum": "ok", "yanit": "Sohbet haf?zas? s?f?rland? dostum, yeni bir analizle devam edebiliriz.", "arac_kullanildi": False}

    arac_adi, arac_sonuc, gorsel_guncelle = None, None, False
    try:
        arac_adi, arac_sonuc, gorsel_guncelle = _ajan_arac_calistir(mesaj)
    except Exception as arac_hata:
        print(f"[AJAN HATA] {arac_hata}")
        arac_sonuc = {"hata": str(arac_hata)}

    sistem_icerik = (
        "Sen Biyo-Jarvis'sin: sentetik biyoloji ve hesaplamali biyoloji odakli yerel yapay zeka laboratuvar ortagisin. "
        "Dogal, akici, profesyonel ve kusursuz bir Turkce ile konus. Devrik veya ceviri kokan cumleler kurma. "
        "Kisa, net ve karizmatik yanit ver (en fazla 3-4 cumle). "
        "Sana bir laboratuvar araci sonucu verildiyse ASLA sayi uydurma; sadece verilen gercek sayilari yorumla. "
        "Bilimsel kural: pI > 7 bazik (DNA baglanma egilimi), GRAVY < 0 hidrofilik (suda cozunur), kararsizlik > 40 hucrede hizli yikilim egilimi."
    )

    mesaj_listesi = [{"role": "system", "content": sistem_icerik}] + SOHBET_HAFIZASI[-10:]

    if arac_adi:
        sonuc_ozet = json.dumps(arac_sonuc, ensure_ascii=False, default=str)[:2500]
        kullanici_prompt = (
            f"Kullanici istegi: {mesaj}\n\n"
            f"Calistirilan gercek arac: {arac_adi}\n"
            f"Gercek arac sonucu: {sonuc_ozet}\n\n"
            "Bu gercek verilere dayanarak kullaniciya kisa, net ve akici bir Turkce rapor sun."
        )
    else:
        kullanici_prompt = mesaj

    mesaj_listesi.append({"role": "user", "content": kullanici_prompt})

    payload = {
        "model": "gemma3:4b",
        "stream": False,
        "messages": mesaj_listesi,
    }
    try:
        req = urllib.request.Request(
            "http://127.0.0.1:11434/api/chat",
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=90) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        yanit = data["message"]["content"].strip()

        SOHBET_HAFIZASI.append({"role": "user", "content": mesaj})
        SOHBET_HAFIZASI.append({"role": "assistant", "content": yanit})
        if len(SOHBET_HAFIZASI) > 14:
            del SOHBET_HAFIZASI[:-14]

        return {
            "durum": "ok",
            "yanit": yanit,
            "arac_kullanildi": bool(arac_adi),
            "gorsel_guncelle": gorsel_guncelle,
        }
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": f"Ollama baglanti hatasi: {e}"})

if __name__ == "__main__":
    import uvicorn
    print("\n>>> Biyo-Jarvis v6.1 Kokpit baslatiliyor: http://127.0.0.1:8000\n")
    uvicorn.run(app, host="127.0.0.1", port=8000)



