from contextlib import contextmanager
"""
Biyo-Jarvis v8.0 - Kalici Veri Katmani
Proje Calisma Alanlari (Workspaces), SQLite API Onbellegi (Cache),
Bilimsel Deney Kayit Izi (Provenance / SHA-256) ve Coklu Belge Altyapisi.
"""

from datetime import datetime, timezone
import hashlib
import json
import os
import re
import sqlite3
import time


def _simdi_iso() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def _slug_uret(metin: str) -> str:
    harita = str.maketrans("\u00e7\u011f\u0131\u00f6\u015f\u00fc\u00c7\u011e\u0130\u00d6\u015e\u00dcI", "cgiosuCGIOSUi")
    temiz = (metin or "").translate(harita).lower().strip()
    temiz = re.sub(r"[^a-z0-9]+", "_", temiz).strip("_")
    return temiz[:40] or "proje"


def _dosya_sha256(dosya_yolu: str) -> str:
    if not dosya_yolu or not os.path.isfile(dosya_yolu):
        return ""
    h = hashlib.sha256()
    with open(dosya_yolu, "rb") as f:
        for parca in iter(lambda: f.read(65536), b""):
            h.update(parca)
    return h.hexdigest()


class DepoYoneticisi:
    def __init__(self, db_yolu: str = "biyo_jarvis_hafiza.db"):
        self.db_yolu = db_yolu
        self._tablolari_hazirla()

    @contextmanager
    def _baglan(self):
        conn = sqlite3.connect(self.db_yolu, timeout=15)
        conn.row_factory = sqlite3.Row
        try:
            yield conn
            conn.commit()
        except Exception:
            conn.rollback()
            raise
        finally:
            conn.close()

    def _tablolari_hazirla(self) -> None:
        with self._baglan() as conn:
            conn.executescript(
                """
                CREATE TABLE IF NOT EXISTS projeler (
                    proje_id TEXT PRIMARY KEY,
                    ad TEXT NOT NULL,
                    aciklama TEXT DEFAULT '',
                    olusturma_zamani TEXT NOT NULL
                );

                CREATE TABLE IF NOT EXISTS proje_mesajlari (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    proje_id TEXT NOT NULL,
                    rol TEXT NOT NULL,
                    icerik TEXT NOT NULL,
                    zaman TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_pm_proje ON proje_mesajlari(proje_id, id);

                CREATE TABLE IF NOT EXISTS proje_baglami (
                    proje_id TEXT NOT NULL,
                    anahtar TEXT NOT NULL,
                    deger TEXT NOT NULL,
                    guncelleme_zamani TEXT NOT NULL,
                    PRIMARY KEY (proje_id, anahtar)
                );

                CREATE TABLE IF NOT EXISTS api_onbellek (
                    anahtar TEXT PRIMARY KEY,
                    veri_json TEXT NOT NULL,
                    kayit_epoch REAL NOT NULL
                );

                CREATE TABLE IF NOT EXISTS deney_kayitlari (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    proje_id TEXT NOT NULL,
                    arac_adi TEXT NOT NULL,
                    parametreler_json TEXT NOT NULL,
                    durum TEXT NOT NULL,
                    ozet TEXT NOT NULL,
                    cikti_dosyasi TEXT DEFAULT '',
                    sha256 TEXT DEFAULT '',
                    zaman TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_dk_proje ON deney_kayitlari(proje_id, id);

                CREATE TABLE IF NOT EXISTS proje_belgeleri (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    proje_id TEXT NOT NULL,
                    dosya_adi TEXT NOT NULL,
                    dosya_turu TEXT NOT NULL,
                    metin TEXT NOT NULL,
                    karakter_sayisi INTEGER NOT NULL,
                    zaman TEXT NOT NULL
                );
                CREATE INDEX IF NOT EXISTS idx_pb_proje ON proje_belgeleri(proje_id, id);
                """
            )
            conn.execute(
                """
                INSERT OR IGNORE INTO projeler (proje_id, ad, aciklama, olusturma_zamani)
                VALUES ('genel', 'Genel Laboratuvar', 'Varsayilan calisma alani', ?)
                """,
                (_simdi_iso(),),
            )

    # --- 1) PROJE CALISMA ALANLARI (WORKSPACES) ---
    def proje_listele(self) -> list[dict]:
        with self._baglan() as conn:
            satirlar = conn.execute(
                "SELECT proje_id, ad, aciklama, olusturma_zamani FROM projeler ORDER BY (proje_id != 'genel'), olusturma_zamani DESC"
            ).fetchall()
            return [dict(s) for s in satirlar]

    def proje_olustur(self, ad: str, aciklama: str = "") -> dict:
        temiz_ad = (ad or "").strip()
        if not temiz_ad:
            raise ValueError("Proje adi bos olamaz.")
        temel_id = _slug_uret(temiz_ad)
        proje_id = temel_id
        with self._baglan() as conn:
            sayac = 2
            while conn.execute("SELECT 1 FROM projeler WHERE proje_id = ?", (proje_id,)).fetchone():
                proje_id = f"{temel_id}_{sayac}"
                sayac += 1
            zaman = _simdi_iso()
            conn.execute(
                "INSERT INTO projeler (proje_id, ad, aciklama, olusturma_zamani) VALUES (?, ?, ?, ?)",
                (proje_id, temiz_ad, (aciklama or "").strip(), zaman),
            )
        return {"proje_id": proje_id, "ad": temiz_ad, "aciklama": (aciklama or "").strip(), "olusturma_zamani": zaman}

    def proje_sil(self, proje_id: str) -> bool:
        if not proje_id or proje_id == "genel":
            raise ValueError("Varsayilan 'genel' calisma alani silinemez.")
        with self._baglan() as conn:
            conn.execute("DELETE FROM proje_mesajlari WHERE proje_id = ?", (proje_id,))
            conn.execute("DELETE FROM proje_baglami WHERE proje_id = ?", (proje_id,))
            conn.execute("DELETE FROM deney_kayitlari WHERE proje_id = ?", (proje_id,))
            conn.execute("DELETE FROM proje_belgeleri WHERE proje_id = ?", (proje_id,))
            cur = conn.execute("DELETE FROM projeler WHERE proje_id = ?", (proje_id,))
            return cur.rowcount > 0

    def proje_var_mi(self, proje_id: str) -> bool:
        with self._baglan() as conn:
            return conn.execute("SELECT 1 FROM projeler WHERE proje_id = ?", (proje_id,)).fetchone() is not None

    # --- 2) IZOLE SOHBET VE BAGLAM ---
    def mesaj_ekle(self, proje_id: str, rol: str, icerik: str) -> None:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        with self._baglan() as conn:
            conn.execute(
                "INSERT INTO proje_mesajlari (proje_id, rol, icerik, zaman) VALUES (?, ?, ?, ?)",
                (pid, rol, icerik, _simdi_iso()),
            )

    def mesajlari_getir(self, proje_id: str, limit: int = 30) -> list[dict]:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        with self._baglan() as conn:
            satirlar = conn.execute(
                """
                SELECT rol, icerik, zaman FROM (
                    SELECT id, rol, icerik, zaman FROM proje_mesajlari
                    WHERE proje_id = ? ORDER BY id DESC LIMIT ?
                ) ORDER BY id ASC
                """,
                (pid, int(limit)),
            ).fetchall()
            return [dict(s) for s in satirlar]

    def proje_hafiza_sifirla(self, proje_id: str) -> None:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        with self._baglan() as conn:
            conn.execute("DELETE FROM proje_mesajlari WHERE proje_id = ?", (pid,))
            conn.execute("DELETE FROM proje_baglami WHERE proje_id = ?", (pid,))

    def baglam_yaz(self, proje_id: str, anahtar: str, deger: str) -> None:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        with self._baglan() as conn:
            conn.execute(
                """
                INSERT INTO proje_baglami (proje_id, anahtar, deger, guncelleme_zamani)
                VALUES (?, ?, ?, ?)
                ON CONFLICT(proje_id, anahtar) DO UPDATE SET
                    deger = excluded.deger,
                    guncelleme_zamani = excluded.guncelleme_zamani
                """,
                (pid, anahtar, str(deger), _simdi_iso()),
            )

    def baglam_oku(self, proje_id: str, genel_varsayilan: bool = True) -> dict:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        sonuc = {"protein": "P0DOW4.1", "cds": "LC050827.1", "gen_adi": ""} if (pid == "genel" and genel_varsayilan) else {"protein": "", "cds": "", "gen_adi": ""}
        with self._baglan() as conn:
            for row in conn.execute("SELECT anahtar, deger FROM proje_baglami WHERE proje_id = ?", (pid,)):
                sonuc[row["anahtar"]] = row["deger"]
        return sonuc

    # --- 3) SQLITE API ONBELLEK (CACHE) ---
    def cache_anahtar_uret(self, arac_adi: str, parametreler: dict) -> str:
        ham = f"{arac_adi}::{json.dumps(parametreler, sort_keys=True, ensure_ascii=False)}"
        return hashlib.sha256(ham.encode("utf-8")).hexdigest()

    def cache_getir(self, anahtar: str, max_yas_saniye: int = 86400):
        with self._baglan() as conn:
            row = conn.execute(
                "SELECT veri_json, kayit_epoch FROM api_onbellek WHERE anahtar = ?",
                (anahtar,),
            ).fetchone()
            if not row:
                return None
            if (time.time() - float(row["kayit_epoch"])) > max_yas_saniye:
                conn.execute("DELETE FROM api_onbellek WHERE anahtar = ?", (anahtar,))
                return None
            try:
                return json.loads(row["veri_json"])
            except Exception:
                return None

    def cache_kaydet(self, anahtar: str, veri) -> None:
        with self._baglan() as conn:
            conn.execute(
                """
                INSERT INTO api_onbellek (anahtar, veri_json, kayit_epoch)
                VALUES (?, ?, ?)
                ON CONFLICT(anahtar) DO UPDATE SET
                    veri_json = excluded.veri_json,
                    kayit_epoch = excluded.kayit_epoch
                """,
                (anahtar, json.dumps(veri, ensure_ascii=False, default=str), time.time()),
            )

    def cache_istatistik(self) -> dict:
        with self._baglan() as conn:
            adet = conn.execute("SELECT COUNT(*) FROM api_onbellek").fetchone()[0]
            return {"kayitli_onbellek_sayisi": adet}

    # --- 4) BILIMSEL DENEY KAYIT IZI (PROVENANCE) ---
    def deney_kaydet(
        self,
        proje_id: str,
        arac_adi: str,
        parametreler: dict,
        durum: str,
        ozet: str,
        cikti_dosyasi: str = "",
        cikti_yolu: str = "",
    ) -> dict:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        sha = _dosya_sha256(cikti_yolu) if cikti_yolu else ""
        zaman = _simdi_iso()
        param_json = json.dumps(parametreler or {}, ensure_ascii=False, default=str)
        with self._baglan() as conn:
            cur = conn.execute(
                """
                INSERT INTO deney_kayitlari
                (proje_id, arac_adi, parametreler_json, durum, ozet, cikti_dosyasi, sha256, zaman)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (pid, arac_adi, param_json, durum, (ozet or "")[:500], cikti_dosyasi or "", sha, zaman),
            )
            kayit_id = cur.lastrowid
        return {
            "id": kayit_id,
            "proje_id": pid,
            "arac_adi": arac_adi,
            "durum": durum,
            "cikti_dosyasi": cikti_dosyasi or "",
            "sha256": sha,
            "zaman": zaman,
        }

    def deneyleri_getir(self, proje_id: str, limit: int = 25) -> list[dict]:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        with self._baglan() as conn:
            satirlar = conn.execute(
                """
                SELECT id, proje_id, arac_adi, parametreler_json, durum, ozet, cikti_dosyasi, sha256, zaman
                FROM deney_kayitlari WHERE proje_id = ? ORDER BY id DESC LIMIT ?
                """,
                (pid, int(limit)),
            ).fetchall()
            sonuc = []
            for s in satirlar:
                d = dict(s)
                try:
                    d["parametreler"] = json.loads(d.pop("parametreler_json"))
                except Exception:
                    d["parametreler"] = {}
                sonuc.append(d)
            return sonuc

    # --- 5) PROJE BELGELERI (COKLU PDF RAG TEMELI) ---
    def belge_ekle(self, proje_id: str, dosya_adi: str, dosya_turu: str, metin: str) -> dict:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        zaman = _simdi_iso()
        with self._baglan() as conn:
            conn.execute(
                "DELETE FROM proje_belgeleri WHERE proje_id = ? AND dosya_adi = ?",
                (pid, dosya_adi),
            )
            cur = conn.execute(
                """
                INSERT INTO proje_belgeleri (proje_id, dosya_adi, dosya_turu, metin, karakter_sayisi, zaman)
                VALUES (?, ?, ?, ?, ?, ?)
                """,
                (pid, dosya_adi, dosya_turu, metin, len(metin), zaman),
            )
            return {"id": cur.lastrowid, "dosya_adi": dosya_adi, "karakter_sayisi": len(metin), "zaman": zaman}

    def belgeleri_getir(self, proje_id: str, metin_dahil: bool = False) -> list[dict]:
        pid = proje_id if self.proje_var_mi(proje_id) else "genel"
        alanlar = "id, dosya_adi, dosya_turu, metin, karakter_sayisi, zaman" if metin_dahil else "id, dosya_adi, dosya_turu, karakter_sayisi, zaman"
        with self._baglan() as conn:
            satirlar = conn.execute(
                f"SELECT {alanlar} FROM proje_belgeleri WHERE proje_id = ? ORDER BY id DESC",
                (pid,),
            ).fetchall()
            return [dict(s) for s in satirlar]


depo = DepoYoneticisi(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "biyo_jarvis_hafiza.db"))
