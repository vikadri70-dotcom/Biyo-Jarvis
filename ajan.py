"""
Biyo-Jarvis v4.0 - Otonom Yerel Yapay Zeka Ajani (qwen2.5:3b + FastMCP Araclari)
Ingilizce dusunme modu olmadan hizli arac cagirma ve temiz Turkce sohbet.
"""

import json
import ollama

from mcp_arac.sunucu import (
    protein_analiz_et,
    ikili_hizalama_yap,
    dna_optimize_ve_primer_tasarla,
    filogenetik_agac_olustur,
    tam_rapor_calistir,
)

MODEL = "qwen2.5:3b"


def _duz_fonksiyon(arac):
    """FastMCP arac nesnesinden ham Python fonksiyonunu guvenle cikarir."""
    return getattr(arac, "fn", arac)


ARAC_HARITASI = {
    "protein_analiz_et": _duz_fonksiyon(protein_analiz_et),
    "ikili_hizalama_yap": _duz_fonksiyon(ikili_hizalama_yap),
    "dna_optimize_ve_primer_tasarla": _duz_fonksiyon(dna_optimize_ve_primer_tasarla),
    "filogenetik_agac_olustur": _duz_fonksiyon(filogenetik_agac_olustur),
    "tam_rapor_calistir": _duz_fonksiyon(tam_rapor_calistir),
}

ARAC_LISTESI = list(ARAC_HARITASI.values())

SISTEM_MESAJI = (
    "Sen Biyo-Jarvis v4.0 adinda yerel, otonom bir sentetik biyoloji ve biyoinformatik asistanisin. "
    "Her zaman duru, kisa ve bilimsel Turkce konus. "
    "Kullanici bir NCBI protein kodu (orn. P0DOW4.1), CDS/mRNA kodu (orn. LC050827.1), "
    "hizalama, kodon optimizasyonu, primer tasarimi veya filogenetik agac istediginde "
    "mutlaka ilgili araci cagir; asla sayi uydurma. "
    "Bilimsel kurallar: pI > 7 bazik (DNA baglanma egilimi), GRAVY < 0 hidrofilik (suda cozunur), "
    "kararsizlik indeksi > 40 hucre icinde hizli yikilma egilimi demektir. "
    "Arac sonuclari geldikten sonra yalnizca gercek sayilarla kisa ve net bir Turkce ozet yaz."
)


def sohbet_tur(mesajlar: list) -> str:
    ayarlar = {
        "temperature": 0.15,
        "num_ctx": 3072,
    }

    for adim in range(5):
        print(f"[Biyo-Jarvis dusunuyor... (adim {adim + 1})]", flush=True)
        yanit = ollama.chat(
            model=MODEL,
            messages=mesajlar,
            tools=ARAC_LISTESI,
            options=ayarlar,
        )

        msg = yanit["message"]
        mesajlar.append(msg)

        arac_cagrilari = msg.get("tool_calls") or []
        if not arac_cagrilari:
            return (msg.get("content") or "").strip()

        for cagri in arac_cagrilari:
            ad = cagri["function"]["name"]
            parametreler = cagri["function"].get("arguments", {})
            if isinstance(parametreler, str):
                parametreler = json.loads(parametreler)

            print(f"\n[BIYO-JARVIS ARAC CALISTIRIYOR] -> {ad}({parametreler})", flush=True)
            fonksiyon = ARAC_HARITASI.get(ad)
            if not fonksiyon:
                sonuc = {"hata": f"Bilinmeyen arac: {ad}"}
            else:
                try:
                    sonuc = fonksiyon(**parametreler)
                except Exception as hata:
                    sonuc = {"hata": str(hata)}

            mesajlar.append({
                "role": "tool",
                "name": ad,
                "content": json.dumps(sonuc, ensure_ascii=False),
            })

    return "Arac cagrisi sinirina ulasildi."


def main():
    print("=" * 68)
    print(f"  BIYO-JARVIS v4.0 | OTONOM YEREL AJAN ({MODEL} + FastMCP Araclari)")
    print("=" * 68)
    print("Ornek komutlar:")
    print(" - P0DOW4.1 proteinini analiz et")
    print(" - P0DOW4.1 ile YHG45899.1 proteinlerini hizala")
    print(" - LC050827.1 genini h_sapiens icin optimize edip primer tasarla")
    print("Cikmak icin 'cikis' yaz.\n")

    mesajlar = [{"role": "system", "content": SISTEM_MESAJI}]

    while True:
        try:
            kullanici = input("\nSen > ").strip()
        except (KeyboardInterrupt, EOFError):
            print("\nGorusmek uzere dostum!")
            break

        if not kullanici:
            continue
        if kullanici.lower() in ("cikis", "q", "exit"):
            print("Biyo-Jarvis v4.0 kapatiliyor. Gorusmek uzere dostum!")
            break

        # Bellek siserse eski turlari temizle
        if len(mesajlar) > 12:
            mesajlar = [mesajlar[0]] + mesajlar[-8:]

        mesajlar.append({"role": "user", "content": kullanici})
        cevap = sohbet_tur(mesajlar)
        print(f"\nBiyo-Jarvis > {cevap}")


if __name__ == "__main__":
    main()