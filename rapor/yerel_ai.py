"""
Biyo-Jarvis v3.5 - Yerel AI Beyni (Ollama - qwen3:4b)
Bos <think></think> blogu ile Ingilizce ic sesi %100 kapatan, hizli Turkce yorumlama.
"""

import ollama

OLLAMA_MODEL = "qwen3:4b"


def yerel_ai_yorumla(proje_adi, proteinler, hizalama=None, dna_rapor=None, filogenetik_ozet=None, model=OLLAMA_MODEL):
    ozet = [f"Proje: {proje_adi}"]
    maddeler = [
        "1. Fizikokimyasal profil (pI > 7 bazik/DNA bağlanma eğilimi, GRAVY < 0 hidrofilik/suda çözünür, kararsızlık indeksi > 40 hücrede hızlı yıkılma eğilimi)."
    ]

    for p in proteinler:
        ozet.append(
            f"- Protein {p['etiket']} ({p['tur']}): {p['uzunluk']} AA, pI={p['pi']:.2f}, "
            f"GRAVY={p['gravy']:.3f}, Kararsızlık İndeksi={p['kararsizlik']:.2f}"
        )

    if hizalama:
        ozet.append(
            f"- Global Hizalama (BLOSUM62): Skor={hizalama['skor']:.1f}, "
            f"Eşleşme={hizalama['eslesme']}/{hizalama['toplam']} (%{hizalama['benzerlik']:.2f})"
        )
        maddeler.append("2. İkili hizalama benzerlik oranının evrimsel ve yapısal anlamı.")

    if dna_rapor:
        ozet.append(
            f"- DNA Chisel Kodon Optimizasyonu ({dna_rapor['hedef_organizma']}): {dna_rapor['uzunluk']} bp, "
            f"Orijinal GC=%{dna_rapor['orj_gc']:.2f} -> Optimize GC=%{dna_rapor['opt_gc']:.2f}, "
            f"Protein %100 korundu={dna_rapor['ayni_mi']}."
        )
        maddeler.append("3. DNA Chisel kodon optimizasyonu ve GC% dengesinin gen ifadesine etkisi.")

        pr = dna_rapor.get("primer")
        if pr:
            ozet.append(
                f"- primer3-py PCR Primerleri: Forward Tm={pr['fwd_tm']:.1f} °C (hairpin dG={pr['fwd_hairpin_dg']:.2f} kcal/mol), "
                f"Reverse Tm={pr['rev_tm']:.1f} °C (hairpin dG={pr['rev_hairpin_dg']:.2f} kcal/mol), "
                f"Tm farkı={pr['tm_fark']:.2f} °C, Heterodimer dG={pr['heterodimer_dg']:.2f} kcal/mol, EcoRI/NotI kuyruklu."
            )
            maddeler.append("4. PCR primerlerinin Tm dengesi, hairpin/dimer kararlılığı ve klonlama hazırlığı.")

    if filogenetik_ozet:
        ozet.append(f"- Filogenetik İkili Benzerlikler: {filogenetik_ozet}")
        maddeler.append("2. Türler arası benzerlik oranları ve UPGMA evrimsel akrabalık yorumu.")

    sistem = (
        "Sen Biyo-Jarvis adında uzman bir hesaplamalı biyologsun. "
        "Yalnızca verilen gerçek sayıları ve tür adlarını kullanarak duru, bilimsel ve hatasız Türkçe ile kısa maddeler hâlinde yorum yaz. "
        "Veri uydurma, İngilizce kelime veya açıklama ekleme."
    )

    kullanici = (
        "Aşağıdaki gerçek biyoinformatik analiz verilerini yalnızca belirtilen maddeler hâlinde, "
        "her madde 1-2 cümle olacak şekilde Türkçe özetle:\n"
        + "\n".join(maddeler)
        + "\n\nVERİLER:\n"
        + "\n".join(ozet)
    )

    ham_istem = (
        f"<|im_start|>system\n{sistem}<|im_end|>\n"
        f"<|im_start|>user\n{kullanici}<|im_end|>\n"
        f"<|im_start|>assistant\n<think>\n\n</think>\n1. "
    )

    ayarlar = {
        "temperature": 0.15,
        "top_p": 0.85,
        "num_ctx": 2048,
        "num_predict": 420,
        "stop": ["<|im_end|>", "<|endoftext|>"],
    }

    print(f"\n=== BIYO-JARVIS YEREL AI BEYNI (Ollama - {model}) YORUMLUYOR... ===\n")
    try:
        akis = ollama.generate(
            model=model,
            prompt=ham_istem,
            raw=True,
            stream=True,
            options=ayarlar,
        )

        parcalar = ["1. "]
        print("1. ", end="", flush=True)
        for parca in akis:
            metin = parca.get("response", "")
            print(metin, end="", flush=True)
            parcalar.append(metin)
        print("\n")

        return "".join(parcalar).strip()
    except Exception as hata:
        print(f"\n[UYARI] Yerel AI yorumu uretilemedi: {hata}")
        return ""