import tempfile
import sqlite3
from datetime import datetime
import re
import json
import os
import urllib.request
import edge_tts
from fastapi import FastAPI, File, UploadFile
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from cekirdek.ses_tanima import ses_metne_cevir
from cekirdek.dosya_okuyucu import dosya_isle, pdf_alakali_parcalari_sec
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
    string_etkilesim_agi,
    uniprot_canli_ara,
    pubmed_makale_ara,
    sanal_agaroz_jel_simule_et,
    domain_ve_varyant_analiz_et,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CIKTILAR_DIR = os.path.join(BASE_DIR, "ciktilar")
ARAYUZ_DIR = os.path.join(BASE_DIR, "arayuz")
os.makedirs(CIKTILAR_DIR, exist_ok=True)
os.makedirs(ARAYUZ_DIR, exist_ok=True)
YUKLEMELER_DIR = os.path.join(BASE_DIR, "yuklemeler")
os.makedirs(YUKLEMELER_DIR, exist_ok=True)

app = FastAPI(title="Biyo-Jarvis v8.0 Kokpit")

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


class DomainVaryantIstek(BaseModel):
    hedef: str
    mutasyon: str = ""


class PubmedIstek(BaseModel):
    sorgu: str
    adet: int = 5
    sirala: str = "alaka"


class JelIstek(BaseModel):
    cds_kodu: str
    enzimler: str = ""
    vektor_bp: int = 5400


class UniprotIstek(BaseModel):
    sorgu: str
    organizma: str = "insan"
    adet: int = 3


class StringIstek(BaseModel):
    hedef: str
    organizma: str = "insan"
    partner_sayisi: int = 10



from cekirdek.ncbi_ve_protein import fizikokimyasal_analiz as _fiziko_hesapla

def _guvenli_protein_analiz(kod_str: str) -> dict:
    try:
        return _fn(protein_analiz_et)(kod_str)
    except Exception as ncbi_err:
        print(f"[AJAN BILGI] NCBI yerine UniProt FASTA kullaniliyor ({kod_str}): {ncbi_err}")
        temiz = kod_str.strip().upper().split(".")[0]
        url = f"https://rest.uniprot.org/uniprotkb/{temiz}.json"
        req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/6.5"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            veri = json.loads(resp.read().decode("utf-8"))
        seq = veri["sequence"]["value"]
        desc = veri.get("proteinDescription", {})
        rec = desc.get("recommendedName") or (desc.get("submissionNames") or [{}])[0]
        ad = rec.get("fullName", {}).get("value", temiz)
        tur = veri.get("organism", {}).get("scientificName", "Bilinmiyor")
        return _fiziko_hesapla(seq, temiz, ad, tur)


_TR_TABLO = str.maketrans({
    231: "c", 199: "c",
    287: "g", 286: "g",
    305: "i", 304: "i",
    246: "o", 214: "o",
    351: "s", 350: "s",
    252: "u", 220: "u",
})

def _tr_norm(metin: str) -> str:
    return (metin or "").translate(_TR_TABLO).lower()

def _fn(arac):
    return getattr(arac, "fn", arac)


HAFIZA_DB = os.path.join(BASE_DIR, "biyo_jarvis_hafiza.db")


def _db_baslat():
    with sqlite3.connect(HAFIZA_DB) as conn:
        conn.execute("""
            CREATE TABLE IF NOT EXISTS mesajlar (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                rol TEXT NOT NULL,
                icerik TEXT NOT NULL,
                zaman TEXT NOT NULL
            )
        """)
        conn.execute("""
            CREATE TABLE IF NOT EXISTS baglam (
                anahtar TEXT PRIMARY KEY,
                deger TEXT NOT NULL
            )
        """)


_db_baslat()


def _hafiza_ekle(rol: str, icerik: str):
    with sqlite3.connect(HAFIZA_DB) as conn:
        conn.execute(
            "INSERT INTO mesajlar (rol, icerik, zaman) VALUES (?, ?, ?)",
            (rol, icerik, datetime.now().isoformat(timespec="seconds")),
        )


def _hafiza_getir(limit: int = 10):
    with sqlite3.connect(HAFIZA_DB) as conn:
        satirlar = conn.execute(
            "SELECT rol, icerik, zaman FROM mesajlar ORDER BY id DESC LIMIT ?",
            (limit,),
        ).fetchall()
    satirlar.reverse()
    return [{"role": r, "content": c, "zaman": z} for r, c, z in satirlar]


def _baglam_yaz(anahtar: str, deger: str):
    if not deger:
        return
    with sqlite3.connect(HAFIZA_DB) as conn:
        conn.execute(
            "INSERT INTO baglam (anahtar, deger) VALUES (?, ?) ON CONFLICT(anahtar) DO UPDATE SET deger=excluded.deger",
            (anahtar, deger),
        )


def _baglam_oku() -> dict:
    with sqlite3.connect(HAFIZA_DB) as conn:
        satirlar = conn.execute("SELECT anahtar, deger FROM baglam").fetchall()
    sonuc = {"protein": "", "cds": "", "gen_adi": ""}
    for k, v in satirlar:
        sonuc[k] = v
    return sonuc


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

TEKNIK_YASAK = {
    "3D", "DNA", "RNA", "MRNA", "PCR", "API", "MCP", "PDB", "GC", "PI", "GRAVY",
    "CRISPR", "GRNA", "PAM", "CDS", "NCBI", "UNIPROT", "STRING", "PPI", "PNG",
    "ALPHAFOLD", "HTML", "PDF", "TR", "EN", "JARVIS", "BIYO", "VE", "ILE", "ICIN",
    "YAP", "AC", "ARA", "BUL", "GETIR", "ANALIZ", "PROTEIN", "GEN", "GENI",
}


def _organizma_tespit(mesaj: str) -> str:
    k = _tr_norm(mesaj)
    if any(x in k for x in ["fare", "mouse", "mus musculus"]):
        return "fare"
    if any(x in k for x in ["e. coli", "ecoli", "bakteri"]):
        return "e. coli"
    if any(x in k for x in ["maya", "yeast", "cerevisiae"]):
        return "maya"
    if any(x in k for x in ["tardigrad", "tardigrat", "su ay?s?", "su ayisi"]):
        return "tardigrad"
    if any(x in k for x in ["aksolotl", "aksolot", "axolotl"]):
        return "aksolotl"
    return "insan"


def _gen_sembolu_cikar(mesaj: str, mutasyonlar: list, kodlar: list) -> str:
    temiz = re.sub(r"'\w+", "", mesaj.replace(chr(8217), "'"))
    adaylar = re.findall(r"\b[A-Za-z][A-Za-z0-9-]{1,10}\b", temiz)
    # 1. Oncelik: harf+rakam iceren veya BUYUK harfli gen sembolleri (BRCA1, KRAS, OCT4, SOX2, EGFR)
    for w in adaylar:
        u = w.upper()
        if u in TEKNIK_YASAK or u in mutasyonlar or u in kodlar:
            continue
        if (any(ch.isdigit() for ch in u) and any(ch.isalpha() for ch in u)) or (w.isupper() and 2 <= len(w) <= 8):
            return u
    return ""


def _kodlari_cikar(mesaj: str):
    ham_kodlar = re.findall(
        r"\b(?:[A-Z]{2}_\d+(?:\.\d+)?|[A-Z]{1,3}\d{4,}[A-Z0-9]*(?:\.\d+)?|[OPQ][0-9][A-Z0-9]{3}[0-9](?:\.\d+)?|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9](?:\.\d+)?)\b",
        mesaj.upper(),
    )
    mutasyonlar = re.findall(r"\b[ACDEFGHIKLMNPQRSTVWY]\d{1,5}[ACDEFGHIKLMNPQRSTVWY]\b", mesaj.upper())
    kodlar = [k for k in ham_kodlar if k not in mutasyonlar]
    kucuk = _tr_norm(mesaj)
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
    gen_sembolu = _gen_sembolu_cikar(mesaj, mutasyonlar, kodlar)
    return kodlar, mutasyonlar, cds_aday, gen_sembolu



_PUBMED_KOKLER = (
    "pubmed", "europe", "pmc", "makale", "literatur", "yayin", "calisma",
    "arastir", "ozet", "listele", "getir", "goster", "tara", "hakkin",
    "ilgili", "uzerin", "atif", "guncel", "dostum", "lutfen", "simdi",
    "bunun", "yapar", "misin", "musun", "neler", "nedir", "incele",
)
_PUBMED_KISA = {
    "en", "cok", "alan", "yeni", "son", "ara", "bul", "bana", "bir",
    "kac", "tane", "ve", "ile", "icin", "bu", "su", "o", "da", "de",
}

def _pubmed_sorgu_temizle(mesaj: str, baglam: dict) -> tuple[str, str]:
    k = _tr_norm(mesaj)
    sirala = "atif" if any(x in k for x in ["atif", "onemli", "populer", "temel"]) else (
        "yeni" if any(x in k for x in ["yeni", "guncel", "son "]) else "alaka"
    )
    kelimeler = re.findall(r"[A-Za-z0-9._-]+", k)
    temiz = []
    for w in kelimeler:
        if len(w) <= 1 or w in _PUBMED_KISA or any(w.startswith(kok) for kok in _PUBMED_KOKLER):
            continue
        if w.startswith("tardigra"):
            w = "tardigrade"
        elif w.startswith("aksolot"):
            w = "axolotl"
        elif w.startswith("insan"):
            w = "human"
        elif w.startswith("kanser"):
            w = "cancer"
        elif w.startswith("radyasyon"):
            w = "radiation"
        temiz.append(w)
    sorgu = " ".join(temiz).strip()
    if not sorgu:
        sorgu = baglam.get("gen_adi") or baglam.get("protein") or ""
    return sorgu, sirala

def _jel_enzimlerini_cikar(mesaj: str) -> list[str] | None:
    k = mesaj.lower()
    bulunan = [e for e in _JEL_ENZIMLER if e.lower() in k]
    return bulunan if bulunan else None


_DOMAIN_HARIC = {
    "CLINVAR", "INTERPRO", "UNIPROT", "DOMAIN", "DOMAINS", "VARYANT", "MUTASYON",
    "KLINIK", "PATOJEN", "PATOJENIK", "HASTALIK", "ANALIZ", "ANALIZI", "ANALIZINI",
    "YAP", "GETIR", "GOSTER", "HARITA", "HARITASI", "PROTEIN", "GEN", "DNA", "RNA",
    "PDB", "PDF", "FASTA", "MCP", "API", "AA", "BP", "VE", "ILE", "ICIN", "BU", "BUNUN",
}

def _domain_hedef_ve_mutasyon_cikar(mesaj: str, baglam: dict) -> tuple[str, str]:
    mut_eslesme = re.search(r"\b([ACDEFGHIKLMNPQRSTVWY]\d{1,5}[ACDEFGHIKLMNPQRSTVWY*])\b", mesaj.upper())
    mutasyon = mut_eslesme.group(1) if mut_eslesme else ""
    hedef = ""
    for tok in re.findall(r"[A-Za-z0-9._-]+", mesaj):
        temiz = tok.split("'")[0].split(chr(8217))[0].upper()
        if not temiz or temiz == mutasyon or temiz in _DOMAIN_HARIC:
            continue
        if re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}", temiz.split(".")[0]):
            hedef = temiz.split(".")[0]
            break
        if re.fullmatch(r"[A-Z][A-Z0-9-]{2,9}", temiz) and (any(c.isdigit() for c in temiz) or temiz in ("DSUP", "SALL4", "BRCA1", "BRCA2", "TP53", "KRAS", "EGFR", "BRAF", "MYC", "OCT4", "SOX2", "NANOG")):
            hedef = temiz
            break
    if not hedef:
        hedef = baglam.get("gen_adi") or baglam.get("protein") or ""
    return hedef, mutasyon

def _ajan_arac_calistir(mesaj: str):
    kucuk = _tr_norm(mesaj)
    baglam = _baglam_oku()
    organizma = _organizma_tespit(mesaj)
    kodlar, mutasyonlar, cds_aday, gen_sembolu = _kodlari_cikar(mesaj)

    # 0C. Yuklu PDF/TXT uzerinde yerel Mini-RAG soru-cevap
    if baglam.get("aktif_belge_metin") and any(k in kucuk for k in [
        "pdf", "belge", "dokuman", "yukledigim", "dosya", "bu makale", "notlar", "metinde", "raporda"
    ]):
        belge_ad = baglam.get("aktif_belge_ad", "Yuklu Belge")
        pasajlar = pdf_alakali_parcalari_sec(baglam["aktif_belge_metin"], mesaj, 950, 3)
        print(f"[AJAN] yerel_belge_rag({belge_ad})")
        return "yerel_belge_rag", {"dosya_adi": belge_ad, "pasajlar": pasajlar}, False

    # 0D. ClinVar + InterPro klinik varyant ve protein domain analizi
    if any(k in kucuk for k in ["clinvar", "interpro", "domain", "klinik varyant", "patojen", "hastalik iliski", "hangi domain", "hangi bolge"]):
        hedef, mutasyon = _domain_hedef_ve_mutasyon_cikar(mesaj, baglam)
        if hedef:
            print(f"[AJAN] domain_ve_varyant_analiz_et({hedef}, mutasyon={mutasyon})")
            _baglam_yaz("gen_adi", hedef)
            return "domain_ve_varyant_analiz_et", _fn(domain_ve_varyant_analiz_et)(hedef, mutasyon), True

    # 0A. PubMed / Europe PMC canli makale tarama
    if any(k in kucuk for k in ["pubmed", "makale", "literatur", "yayin", "atif"]):
        sorgu, sirala = _pubmed_sorgu_temizle(mesaj, baglam)
        if sorgu:
            print(f"[AJAN] pubmed_makale_ara({sorgu}, sirala={sirala})")
            return "pubmed_makale_ara", _fn(pubmed_makale_ara)(sorgu, 4, sirala), False

    # 0B. Sanal agaroz jel & restriksiyon kesim haritasi
    if any(k in kucuk for k in ["agaroz", "elektroforez", "sanal jel", "jel sim", "jelini", "jel ciz", "jel yap", "kesim harita", "restriksiyon harita"]):
        hedef_cds = cds_aday or (kodlar[0] if kodlar else baglam["cds"])
        if hedef_cds:
            enzimler = _jel_enzimlerini_cikar(mesaj)
            print(f"[AJAN] sanal_agaroz_jel_simule_et({hedef_cds}, enzimler={enzimler})")
            _baglam_yaz("cds", hedef_cds)
            return "sanal_agaroz_jel_simule_et", _fn(sanal_agaroz_jel_simule_et)(hedef_cds, enzimler, 5400), True

    # 1. Dogrudan UniProt arama istegi
    if any(k in kucuk for k in ["uniprot", "kodunu bul", "accession", "proteinini ara", "genini ara", "veritaban?nda ara", "veritabaninda ara"]):
        sorgu = gen_sembolu or (kodlar[0] if kodlar else "")
        if sorgu:
            print(f"[AJAN] uniprot_canli_ara({sorgu}, {organizma})")
            sonuc = _fn(uniprot_canli_ara)(sorgu, organizma, 3)
            _baglam_yaz("protein", sonuc["en_iyi_kod"])
            _baglam_yaz("gen_adi", sonuc["en_iyi_kayit"].get("gen") or sorgu)
            return "uniprot_canli_ara", sonuc, False

    # 2. STRING-db protein etkilesim agi istegi
    if any(k in kucuk for k in ["etkile?im", "etkilesim", "string", "partner", "a??n?", "agini", "a??", "agi", "ppi"]):
        hedef = gen_sembolu or (kodlar[0] if kodlar else (baglam["gen_adi"] or baglam["protein"]))
        if hedef:
            print(f"[AJAN] string_etkilesim_agi({hedef}, {organizma})")
            sonuc = _fn(string_etkilesim_agi)(hedef, organizma, 10)
            _baglam_yaz("gen_adi", sonuc.get("hedef_protein") or hedef)
            return "string_etkilesim_agi", sonuc, True

    # 3. Sozlukte olmayan bir gen sembolu varsa canli UniProt ile otomatik coz
    canli_bilgi = None
    arac_niyeti = any(k in kucuk for k in [
        "hizala", "kar??la?t?r", "karsilastir", "alignment", "filogenetik", "a?a?", "agac",
        "3d", "?? boyut", "uc boyut", "alphafold", "yap?s?n?", "yapisini", "mutasyon", "mutant",
        "fizikokimyasal", "analiz", "?zellik", "ozellik", "gravy", "karars?zl?k", "kararsizlik",
        "izoelektrik", "molek?l a??rl???", "molekul agirligi", "profil",
    ])
    if not kodlar and gen_sembolu and arac_niyeti:
        try:
            print(f"[AJAN OTOMATIK UNIPROT] {gen_sembolu} ({organizma}) aran?yor...")
            canli_bilgi = _fn(uniprot_canli_ara)(gen_sembolu, organizma, 1)
            bulunan_kod = canli_bilgi["en_iyi_kod"]
            kodlar.append(bulunan_kod)
            _baglam_yaz("gen_adi", gen_sembolu)
            print(f"[AJAN OTOMATIK UNIPROT] Bulundu -> {bulunan_kod}")
        except Exception as ue:
            print(f"[AJAN UNIPROT UYARI] {ue}")

    if kodlar:
        _baglam_yaz("protein", kodlar[0])
    if cds_aday:
        _baglam_yaz("cds", cds_aday)
    if gen_sembolu:
        _baglam_yaz("gen_adi", gen_sembolu)

    p1 = kodlar[0] if kodlar else baglam["protein"]
    cds = cds_aday or (kodlar[0] if kodlar else baglam["cds"])

    if any(k in kucuk for k in ["hizala", "kar??la?t?r", "karsilastir", "alignment"]) and len(kodlar) >= 2:
        print(f"[AJAN] ikili_hizalama_yap({kodlar[0]}, {kodlar[1]})")
        return "ikili_hizalama_yap", _fn(ikili_hizalama_yap)(kodlar[0], kodlar[1], "Jarvis_Sohbet_Hizalama"), True

    if any(k in kucuk for k in ["filogenetik", "a?a?", "agac", "evrimsel"]) and len(kodlar) >= 2:
        print(f"[AJAN] filogenetik_agac_olustur({kodlar})")
        return "filogenetik_agac_olustur", _fn(filogenetik_agac_olustur)(kodlar, "Jarvis_Filogeni"), True

    if any(k in kucuk for k in ["3d", "?? boyut", "uc boyut", "alphafold", "yap?s?n? a?", "yapisini ac", "yap?s?n? g?ster", "yapisini goster"]) and p1:
        print(f"[AJAN] alphafold_3d_yapi_getir({p1})")
        return "alphafold_3d_yapi_getir", _fn(alphafold_3d_yapi_getir)(p1), True

    if any(k in kucuk for k in ["mutasyon", "mutant"]) and mutasyonlar and p1:
        print(f"[AJAN] nokta_mutasyonu_simule_et({p1}, {mutasyonlar})")
        return "nokta_mutasyonu_simule_et", _fn(nokta_mutasyonu_simule_et)(p1, mutasyonlar), False

    if any(k in kucuk for k in ["crispr", "grna", "guide"]) and cds:
        print(f"[AJAN] crispr_grna_tasarla_araci({cds})")
        return "crispr_grna_tasarla_araci", _fn(crispr_grna_tasarla_araci)(cds, 5), False

    if any(k in kucuk for k in ["kaset", "klonlama", "plazmid"]) and cds:
        print(f"[AJAN] klonlama_kaseti_tasarla({cds})")
        return "klonlama_kaseti_tasarla", _fn(klonlama_kaseti_tasarla)(cds, "h_sapiens", "Jarvis_Kaset", True), True

    if any(k in kucuk for k in ["primer", "optimize", "kodon", "pcr"]) and cds:
        print(f"[AJAN] dna_optimize_ve_primer_tasarla({cds})")
        return "dna_optimize_ve_primer_tasarla", _fn(dna_optimize_ve_primer_tasarla)(cds, "h_sapiens", "Jarvis_DNA"), False

    if any(k in kucuk for k in ["fizikokimyasal", "analiz", "?zellik", "ozellik", "gravy", "karars?zl?k", "kararsizlik", "izoelektrik", "molek?l a??rl???", "molekul agirligi", "profil"]) and p1:
        print(f"[AJAN] protein_analiz_et({p1})")
        sonuc = _guvenli_protein_analiz(p1)
        if canli_bilgi:
            sonuc["uniprot_eslesme"] = canli_bilgi["en_iyi_kayit"]
        return "protein_analiz_et", sonuc, False

    return None, None, False


@app.post("/api/stt")
async def api_stt(ses: UploadFile = File(...)):
    tmp_yol = ""
    try:
        icerik = await ses.read()
        if not icerik:
            return JSONResponse(status_code=400, content={"durum": "hata", "mesaj": "Bos ses kaydi."})
        uzanti = os.path.splitext(ses.filename or "kayit.webm")[1] or ".webm"
        with tempfile.NamedTemporaryFile(delete=False, suffix=uzanti) as tmp:
            tmp.write(icerik)
            tmp_yol = tmp.name
        metin = ses_metne_cevir(tmp_yol)
        print(f"[WHISPER STT] {metin}")
        return {"durum": "ok", "metin": metin}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})
    finally:
        if tmp_yol and os.path.exists(tmp_yol):
            try:
                os.remove(tmp_yol)
            except Exception:
                pass


@app.post("/api/dosya_yukle")
async def api_dosya_yukle(dosya: UploadFile = File(...)):
    try:
        ham_ad = os.path.basename(dosya.filename or "dosya.txt")
        guvenli_ad = re.sub(r"[^a-zA-Z0-9._-]", "_", ham_ad)
        kayit_yolu = os.path.join(YUKLEMELER_DIR, guvenli_ad)
        icerik = await dosya.read()
        with open(kayit_yolu, "wb") as f:
            f.write(icerik)

        sonuc = dosya_isle(kayit_yolu, guvenli_ad, CIKTILAR_DIR)
        tur = sonuc.get("dosya_turu")

        if tur in ("pdf", "txt"):
            _baglam_yaz("aktif_belge_ad", guvenli_ad)
            _baglam_yaz("aktif_belge_metin", sonuc.pop("tam_metin", ""))
            sayfa_bilgi = f" ({sonuc.get('sayfa_sayisi')} sayfa)" if tur == "pdf" else ""
            ozet = (
                f"{guvenli_ad}{sayfa_bilgi} hafizaya alindi ({sonuc.get('karakter_sayisi')} karakter). "
                "Artik bu belgeyle ilgili istedigin soruyu sorabilirsin dostum."
            )
        elif tur == "fasta_dna":
            bantlar = ", ".join(str(x) for x in sonuc.get("kesim_bantlari_bp", []))
            ozet = (
                f"DNA FASTA ({guvenli_ad}) analiz edildi: {sonuc['uzunluk_bp']} bp, GC %{sonuc['gc_yuzde']}. "
                f"En iyi 3 CRISPR hedefi secildi ve sanal agaroz jel grafigi uretildi (kesim bantlari: {bantlar} bp)."
            )
        elif tur == "fasta_protein":
            a = sonuc["analiz"]
            ozet = (
                f"Protein FASTA ({guvenli_ad}) analiz edildi: {a['uzunluk']} AA, "
                f"pI {round(a['pi'], 2)}, GRAVY {round(a['gravy'], 3)}, kararsizlik {round(a['kararsizlik'], 2)}."
            )
        elif tur == "pdb":
            ozet = (
                f"3D PDB ({guvenli_ad}) yuklendi: {sonuc['amino_asit_sayisi']} kalinti, "
                f"zincirler {', '.join(sonuc['zincirler']) or 'A'}, ort. skor {sonuc['ortalama_bfactor_plddt']}. "
                "Etkilesimli 3D model sag sahneye aktarildi."
            )
        else:
            ozet = f"{guvenli_ad} basariyla islendi."

        _hafiza_ekle("assistant", ozet)
        return {
            "durum": "ok",
            "ozet": ozet,
            "sonuc": sonuc,
            "gorsel_guncelle": bool(sonuc.get("gorsel_guncelle")),
        }
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/domain_varyant")
def api_domain_varyant(veri: DomainVaryantIstek):
    try:
        return {"durum": "ok", "sonuc": _fn(domain_ve_varyant_analiz_et)(veri.hedef.strip(), veri.mutasyon.strip())}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/pubmed")
def api_pubmed(veri: PubmedIstek):
    try:
        return {"durum": "ok", "sonuc": _fn(pubmed_makale_ara)(veri.sorgu.strip(), veri.adet, veri.sirala)}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/jel")
def api_jel(veri: JelIstek):
    try:
        enz = [e.strip() for e in veri.enzimler.split(",") if e.strip()] if veri.enzimler.strip() else None
        return {"durum": "ok", "sonuc": _fn(sanal_agaroz_jel_simule_et)(veri.cds_kodu.strip(), enz, veri.vektor_bp)}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/uniprot")
def api_uniprot(veri: UniprotIstek):
    try:
        sonuc = _fn(uniprot_canli_ara)(veri.sorgu.strip(), veri.organizma.strip(), veri.adet)
        _baglam_yaz("protein", sonuc["en_iyi_kod"])
        _baglam_yaz("gen_adi", sonuc["en_iyi_kayit"].get("gen") or veri.sorgu.strip())
        return {"durum": "ok", "sonuc": sonuc}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.post("/api/string")
def api_string(veri: StringIstek):
    try:
        sonuc = _fn(string_etkilesim_agi)(veri.hedef.strip(), veri.organizma.strip(), veri.partner_sayisi)
        _baglam_yaz("gen_adi", sonuc.get("hedef_protein") or veri.hedef.strip())
        return {"durum": "ok", "sonuc": sonuc}
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": str(e)})


@app.get("/api/sohbet_gecmisi")
def api_sohbet_gecmisi():
    b = _baglam_oku(); b.pop("aktif_belge_metin", None); return {"durum": "ok", "mesajlar": _hafiza_getir(30), "baglam": b}


@app.post("/api/sohbet_sifirla")
def api_sohbet_sifirla():
    with sqlite3.connect(HAFIZA_DB) as conn:
        conn.execute("DELETE FROM mesajlar")
        conn.execute("DELETE FROM baglam")
    print("[HAFIZA] SQLite sohbet hafizasi sifirlandi.")
    return {"durum": "ok", "mesaj": "Kal?c? sohbet haf?zas? s?f?rland?, temiz bir sayfa a?t?k dostum."}


@app.post("/api/sohbet")
def api_sohbet(veri: SohbetIstek):
    mesaj = veri.mesaj.strip()
    if any(k in _tr_norm(mesaj) for k in ["haf?zay? s?f?rla", "hafizayi sifirla", "sohbeti s?f?rla", "sohbeti sifirla", "sohbeti temizle"]):
        api_sohbet_sifirla()
        return {"durum": "ok", "yanit": "Kal?c? sohbet haf?zas? s?f?rland? dostum, yeni bir analizle devam edebiliriz.", "arac_kullanildi": False}

    arac_adi, arac_sonuc, gorsel_guncelle = None, None, False
    try:
        arac_adi, arac_sonuc, gorsel_guncelle = _ajan_arac_calistir(mesaj)
    except Exception as arac_hata:
        print(f"[AJAN HATA] {arac_hata}")
        arac_sonuc = {"hata": str(arac_hata)}

    sistem_icerik = (
        "Sen Biyo-Jarvis v8.0'sin: sentetik biyoloji ve hesaplamali biyoloji odakli yerel yapay zeka laboratuvar ortagisin. "
        "Dogal, akici, profesyonel ve kusursuz bir Turkce ile konus. Devrik veya ceviri kokan cumleler kurma. "
        "Kisa, net ve karizmatik yanit ver (en fazla 3-4 cumle). "
        "Sana bir laboratuvar araci sonucu verildiyse ASLA sayi uydurma; sadece verilen gercek sayilari yorumla. "
        "Bilimsel kural: pI > 7 bazik (DNA baglanma egilimi), GRAVY < 0 hidrofilik (suda cozunur), kararsizlik > 40 hucrede hizli yikilim egilimi."
    )

    gecmis = [{"role": m["role"], "content": m["content"]} for m in _hafiza_getir(10)]
    mesaj_listesi = [{"role": "system", "content": sistem_icerik}] + gecmis

    if arac_adi == "yerel_belge_rag" and isinstance(arac_sonuc, dict):
        kullanici_prompt = (
            f"Kullanici sorusu: {mesaj}\n\n"
            f"Yuklu belge: {arac_sonuc.get('dosya_adi')}\n"
            f"Belgeden alinan ilgili pasajlar:\n{arac_sonuc.get('pasajlar', '')[:3000]}\n\n"
            "SADECE yukaridaki pasajlara dayanarak Turkce, net ve kisa yanit ver. Pasajlarda olmayan bir bilgiyi uydurma."
        )
    elif arac_adi == "pubmed_makale_ara" and isinstance(arac_sonuc, dict) and "makaleler" in arac_sonuc:
        kisa_liste = [
            {
                "yil": m["yil"],
                "pmid": m["pmid"],
                "atif": m["atif_sayisi"],
                "dergi": m["dergi"],
                "baslik": m["baslik"],
                "ozet": m["ozet"][:260],
            }
            for m in arac_sonuc["makaleler"][:3]
        ]
        sonuc_ozet = json.dumps({"toplam": arac_sonuc["toplam_bulunan"], "makaleler": kisa_liste}, ensure_ascii=False)
        kullanici_prompt = (
            f"Kullanici istegi: {mesaj}\n\n"
            f"PubMed gercek sonuclari: {sonuc_ozet}\n\n"
            "SADECE yukaridaki gercek makaleleri (tam yil, dergi, atif sayisi ve PMID belirterek) Turkce kisa ve net ozetle. "
            "ASLA kendi hafizandan makale, yil veya dergi uydurma."
        )
    elif arac_adi:
        sonuc_ozet = json.dumps(arac_sonuc, ensure_ascii=False, default=str)[:2600]
        kullanici_prompt = (
            f"Kullanici istegi: {mesaj}\n\n"
            f"Calistirilan gercek arac: {arac_adi}\n"
            f"Gercek arac sonucu: {sonuc_ozet}\n\n"
            "Bu gercek verilere dayanarak kullaniciya kisa, net ve akici bir Turkce rapor sun."
        )
    elif isinstance(arac_sonuc, dict) and "hata" in arac_sonuc:
        kullanici_prompt = (
            f"Kullanici istegi: {mesaj}\n"
            f"Arac calisirken hata olustu: {arac_sonuc['hata']}\n"
            "Kullaniciya aracin neden sonuc bulamadigini kisa ve durustce acikla, asla veri uydurma."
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

        _hafiza_ekle("user", mesaj)
        _hafiza_ekle("assistant", yanit)

        return {
            "durum": "ok",
            "yanit": yanit,
            "arac_kullanildi": bool(arac_adi),
            "gorsel_guncelle": gorsel_guncelle,
        }
    except Exception as e:
        return JSONResponse(status_code=500, content={"durum": "hata", "mesaj": f"Ollama baglanti hatasi: {e}"})


# --- Biyo-Jarvis v8.0 Moduler Router ---
from api.v8_rotalar import router as v8_router
app.include_router(v8_router)

if __name__ == "__main__":
    import uvicorn
    print("\n>>> Biyo-Jarvis v8.0 Kokpit baslatiliyor: http://127.0.0.1:8000\n")
    uvicorn.run(app, host="127.0.0.1", port=8000)



