"""
Biyo-Jarvis v7.5 - Yerel Bilimsel Turkce Ses Tanima Motoru (faster-whisper)
PyAV 19+ uyumlu 16 kHz mono ses cozucu ile calisir.
"""

import av
import numpy as np
from faster_whisper import WhisperModel

_MODEL = None

BILIMSEL_PROMPT = (
    "Biyo-Jarvis sentetik biyoloji ve biyoinformatik laboratuvar asistani. "
    "Dsup, Tardigrad, Ramazzottius varieornatus, Aksolotl, SALL4, BRCA1, TP53, KRAS, OCT4, SOX2, "
    "CRISPR-Cas9, gRNA, EcoRI, NotI, BamHI, PstI, HindIII, XhoI, BsaI, "
    "AlphaFold, UniProt, PubMed, STRING-db, BLOSUM62, FASTA, PDB, PDF, "
    "agaroz jel elektroforezi, plazmid, klonlama kaseti, nokta mutasyonu, "
    "fizikokimyasal analiz, pI, GRAVY, kararsizlik indeksi, filogenetik agac."
)


def _model_getir():
    global _MODEL
    if _MODEL is None:
        print("[WHISPER] Yerel faster-whisper (small, int8) yukleniyor...")
        _MODEL = WhisperModel("small", device="cpu", compute_type="int8")
        print("[WHISPER] Model hazir!")
    return _MODEL


def _ses_oku_16k(dosya_yolu: str) -> np.ndarray:
    """WebM/WAV/MP3 ses dosyasini PyAV ile 16 kHz mono float32 dizisine cevirir."""
    parcalar = []
    resampler = av.AudioResampler(format="s16", layout="mono", rate=16000)
    with av.open(dosya_yolu, mode="r") as container:
        for frame in container.decode(audio=0):
            for resampled in resampler.resample(frame):
                parcalar.append(resampled.to_ndarray().reshape(-1))
        for resampled in resampler.resample(None):
            parcalar.append(resampled.to_ndarray().reshape(-1))
    if not parcalar:
        return np.zeros(0, dtype=np.float32)
    return np.concatenate(parcalar).astype(np.float32) / 32768.0


def ses_metne_cevir(dosya_yolu: str) -> str:
    """WebM/WAV/MP3 ses kaydini bilimsel Turkce metne cevirir."""
    ses_dizisi = _ses_oku_16k(dosya_yolu)
    if ses_dizisi.size == 0:
        return ""
    model = _model_getir()
    segmentler, _ = model.transcribe(
        ses_dizisi,
        language="tr",
        beam_size=3,
        vad_filter=True,
        initial_prompt=BILIMSEL_PROMPT,
    )
    return " ".join(s.text.strip() for s in segmentler if s.text.strip()).strip()
