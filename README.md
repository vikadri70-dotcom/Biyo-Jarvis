# Biyo-Jarvis v8.0

**Biyo-Jarvis**, yerel yapay zeka modelleri (**Ollama**), **FastMCP** arac mimarisi, etkilesimli web kokpiti, **faster-whisper** bilimsel ses tanima ve **ElevenLabs** noral ses motorunu bir araya getiren acik kaynakli bir **Hesaplamali Biyoloji, Klinik Varyant, Literatur ve Sentetik Biyoloji Arastirma Istasyonu**dur.

## One Cikan Ozellikler (v8.0)

- **Cok Adimli Otonom Planlayici (`ajan_motoru/`):** Karmasik istekleri tek cumlede 2-5 adimlik zincirleme MCP gorevlerine boler (`UniProt -> ClinVar/Domain -> STRING -> PubMed`) ve adimlar arasi veri aktarir.
- **Izole Proje Calisma Alanlari (Workspaces) & SQLite API Cache (`hafiza/`):** Her arastirma konusu kendi sohbet gecmisi, baglami ve coklu PDF arsivine sahiptir; tekrarlanan API sorgulari yerel onbellekten milisaniyeler icinde doner.
- **Canli SSE Ilerleme Akisi & SHA-256 Deney Kayit Izi (Provenance):** Uzun analizlerde kokpit donmadan adim adim canli ilerleme gosterir ve her ciktinin SHA-256 ozetini FAIR uyumlu deney manifestine kaydeder.
- **14 Standart MCP Biyoinformatik Araci:** Protein analizi, hizalama, AlphaFold 3D, CRISPR-Cas9, DNA Chisel kodon optimizasyonu, klonlama kaseti, nokta mutasyonu, filogenetik agac, canli UniProt arama, STRING-db etkilesim agi, canli PubMed/Europe PMC makale tarama, sanal agaroz jel elektroforezi ve **ClinVar + InterPro klinik varyant / protein domain analizi**.
- **Yerel Dosya Yukleme & Mini-RAG (FASTA / PDB / PDF / TXT):** Kokpite surukle-birak veya ata? butonuyla dosya yukleyin; DNA FASTA icin CRISPR + sanal jel, PDB icin canli 3Dmol.js sahnesi, PDF makaleler icin kaynakli Mini-RAG soru-cevap calistirin.
- **Bilimsel Turkce Ses Tanima (faster-whisper):** Biyoinformatik terimlerine (Dsup, Tardigrad, BRCA1, EcoRI vb.) ozel prompt ile yerel `small` model uzerinden yuksek dogruluklu mikrofon komutlari.
- **Klinik Varyant & Domain Mimarisi:** UniProt/InterPro fonksiyonel domainlerini ve NCBI ClinVar klinik onemini (Pathogenic/Benign, hastalik, VCV) canli cekip domain + mutasyon haritasi PNG uretir.
- **Anti-Halusinasyon Literatur Motoru & Sanal Islak Laboratuvar:** Gercek PMID/DOI/atif sayili PubMed taramasi ve 1 kb DNA Ladder'li UV transiluminator sanal agaroz jel simulasyonu.
- **Sinematik Noral Ses & Kalici Hafiza:** ElevenLabs (`eleven_multilingual_v2`) + `edge-tts` yedegi ve SQLite (`biyo_jarvis_hafiza.db`) kalici sohbet/baglam hafizasi.

## 14 MCP Laboratuvar Araci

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
| pubmed_makale_ara | PubMed / Europe PMC uzerinde canli makale, PMID, DOI ve atif taramasi yapar | Europe PMC REST API |
| sanal_agaroz_jel_simule_et | Restriksiyon kesimi, 1 kb ladderli sanal agaroz jel ve kesim haritasi PNG uretir | Matplotlib + Biopython |
| domain_ve_varyant_analiz_et | UniProt/InterPro domain haritasi ve NCBI ClinVar klinik varyant analizi uretir | UniProt + ClinVar API |

## Kurulum

```bash
python -m venv .venv
.\.venv\Scripts\activate
pip install -r requirements.txt
ollama pull gemma3:4b
```

*(Istege bagli)* Sinematik ses icin proje kok dizininde `.env` dosyasi olusturun:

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
|-- arayuz/index.html             # Web kokpiti arayuzu (FASTA/PDB/PDF yukleme + Whisper)
|-- cekirdek/
|   |-- ncbi_ve_protein.py        # NCBI, ProtParam, BLOSUM62, UPGMA
|   |-- dna_tasarim.py            # DNA Chisel & primer3-py
|   |-- crispr_ve_yapi.py         # CRISPR-Cas9 gRNA & AlphaFold 3D
|   |-- mutasyon_ve_klonlama.py   # Nokta mutasyonu & klonlama kaseti
|   |-- veri_ve_ag.py             # Canli UniProt & STRING-db agi
|   |-- literatur.py              # Canli PubMed / Europe PMC tarama
|   |-- sanal_jel.py              # Sanal agaroz jel & restriksiyon haritasi
|   |-- dosya_okuyucu.py          # Yerel FASTA / PDB / PDF Mini-RAG okuyucu
|   |-- ses_tanima.py             # Yerel faster-whisper bilimsel STT motoru
|   +-- varyant_ve_domain.py      # UniProt/InterPro domain & ClinVar varyant motoru
|-- mcp_arac/sunucu.py            # FastMCP sunucusu (14 MCP araci)
|-- rapor/                        # HTML rapor ureteci
|-- web_sunucu.py                 # FastAPI, akilli ajan, SQLite hafiza, STT & TTS
|-- ajan.py                       # Yerel terminal ajani
+-- main.py                       # Klasik komut satiri akisi
```
