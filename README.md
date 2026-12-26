# Biyo-Jarvis v6.5

**Biyo-Jarvis**, yerel yapay zeka modelleri (**Ollama**), **FastMCP** arac mimarisi, etkilesimli web kokpiti ve **ElevenLabs** noral ses motorunu bir araya getiren acik kaynakli bir **Hesaplamali Biyoloji ve Sentetik Biyoloji Laboratuvar Asistani**dir.

## One Cikan Ozellikler (v6.5)

- **11 Standart MCP Biyoinformatik Araci:** Protein analizi, hizalama, AlphaFold 3D, CRISPR-Cas9, DNA Chisel kodon optimizasyonu, klonlama kaseti, nokta mutasyonu, filogenetik agac, canli UniProt arama ve STRING-db etkilesim agi.
- **Sozluksuz Canli Veri Kesfi:** Bilinmeyen gen/protein adlarini (orn. BRCA1, TP53, SALL4) UniProtKB uzerinden otomatik bulup ilgili analiz motoruna aktarir.
- **Etkilesimli Web Kokpiti (FastAPI):** Sekmeli laboratuvar kontrolleri, 3D protein goruntuleme, yuksek cozunurluklu grafik/ag sahnesi ve sesli komut destegi.
- **Sinematik Noral Ses:** ElevenLabs (eleven_multilingual_v2) entegrasyonu ve otomatik edge-tts yedegi.
- **Kalici Hafiza (SQLite):** Sohbet gecmisini ve aktif gen/protein baglamini yerel veritabaninda (biyo_jarvis_hafiza.db) saklar.

## 11 MCP Laboratuvar Araci

| Arac | Islev | Motor / Kaynak |
| :--- | :--- | :--- |
| protein_analiz_et | Uzunluk, pI, GRAVY ve kararsizlik indeksi hesaplar | Biopython (ProtParam) |
| ikili_hizalama_yap | BLOSUM62 hizalama ve korunmusluk grafigi uretir | Biopython + Matplotlib |
| dna_optimize_ve_primer_tasarla | Kodon optimizasyonu, restriksiyon tarama ve PCR primer tasarimi | DNA Chisel + primer3-py |
| crispr_grna_tasarla_araci | SpCas9 (NGG PAM) hedeflerini tarar ve 100 puanlik skorla secer | Ozel Skorlama Motoru |
| alphafold_3d_yapi_getir | AlphaFold DB'den 3D PDB indirir, pLDDT hesaplar ve 3D sahne acar | AlphaFold API + 3Dmol.js |
| nokta_mutasyonu_simule_et | Nokta mutasyonlarinda pI, GRAVY ve kararsizlik farklarini hesaplar | Biopython (ProtParam) |
| klonlama_kaseti_tasarla | EcoRI + Kozak/RBS + CDS + 6xHis + Stop + NotI kaseti uretir | DNA Chisel + Kaset Motoru |
| filogenetik_agac_olustur | Coklu tur karsilastirmasi, UPGMA agaci ve HTML raporu uretir | Biopython + Matplotlib |
| tam_rapor_calistir | Protein, hizalama ve DNA analizlerini tek HTML raporunda birlestirir | Ozel HTML Rapor Motoru |
| uniprot_canli_ara | Gen/protein adlarini UniProtKB (Swiss-Prot oncelikli) uzerinde canli arar | UniProt REST API |
| string_etkilesim_agi | Protein-protein etkilesim (PPI) partnerleri ve yuksek cozunurluklu ag grafigi uretir | STRING-db API |

## Kurulum

```bash
python -m venv .venv
.\.venv\Scripts\activate
pip install -r requirements.txt
ollama pull gemma3:4b
```

*(Istege bagli)* Sinematik ses icin proje kok dizininde .env dosyasi olusturun:

```env
ELEVENLABS_API_KEY=your_api_key_here
```

## Calistirma

```bash
# Web Kokpiti (http://127.0.0.1:8000)
python web_sunucu.py

# Terminal Ajani
python ajan.py
```

## Mimari

```text
BiyoJarvis/
|-- arayuz/index.html             # Web kokpiti arayuzu
|-- cekirdek/
|   |-- ncbi_ve_protein.py        # NCBI, ProtParam, BLOSUM62, UPGMA
|   |-- dna_tasarim.py            # DNA Chisel & primer3-py
|   |-- crispr_ve_yapi.py         # CRISPR-Cas9 gRNA & AlphaFold 3D
|   |-- mutasyon_ve_klonlama.py   # Nokta mutasyonu & klonlama kaseti
|   +-- veri_ve_ag.py             # Canli UniProt & STRING-db agi
|-- mcp_arac/sunucu.py            # FastMCP sunucusu (11 MCP araci)
|-- rapor/                        # HTML rapor ureteci
|-- web_sunucu.py                 # FastAPI, akilli ajan, SQLite hafiza & TTS
|-- ajan.py                       # Yerel terminal ajani
+-- main.py                       # Klasik komut satiri akisi
```
