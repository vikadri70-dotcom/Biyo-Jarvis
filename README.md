# Biyo-Jarvis v5.0

**Biyo-Jarvis**, tamamen yerel donanımda (Ollama + FastMCP + AnythingLLM) çalışan, açık kaynaklı ve modüler bir **Hesaplamalı Biyoloji ve Sentetik Biyoloji Tasarım Motoru**dur.

## Öne Çıkan Özellikler (9 Standart MCP Aracı)

| Araç | İşlev | Kullanılan Motor / Kütüphane |
| :--- | :--- | :--- |
| `protein_analiz_et` | NCBI protein verisi çeker; uzunluk, pI, GRAVY ve kararsızlık indeksini hesaplar | `Biopython` (`ProtParam`) |
| `ikili_hizalama_yap` | İki proteini BLOSUM62 matrisiyle hizalar, benzerlik skoru ve korunmuşluk grafiği üretir | `Biopython` + `Matplotlib` |
| `dna_optimize_ve_primer_tasarla` | Hedef organizma (`h_sapiens`, `e_coli` vb.) için kodon optimizasyonu, restriksiyon temizliği ve termodinamik PCR primer tasarımı | `DNA Chisel` + `primer3-py` |
| `crispr_grna_tasarla_araci` | İleri/ters DNA ipliklerinde `SpCas9` (`NGG` PAM) hedeflerini tarar ve 100 puanlık skorla en iyi gRNA'ları seçer | Özel Skorlama Motoru |
| `alphafold_3d_yapi_getir` | AlphaFold DB'den 3D PDB yapısını indirir, pLDDT güven skorunu hesaplar ve etkileşimli 3D model açar | `AlphaFold API` + `3Dmol.js` |
| `nokta_mutasyonu_simule_et` | Protein dizisinde nokta mutasyonları (örn. `K400E`) simüle eder ve ΔpI, ΔGRAVY, Δkararsızlık farklarını hesaplar | `Biopython` (`ProtParam`) |
| `klonlama_kaseti_tasarla` | `EcoRI + Kozak/RBS + CDS + 6xHis + Stop + NotI` mimarisinde senteze hazır FASTA klonlama kaseti üretir | `DNA Chisel` + Kaset Motoru |
| `filogenetik_agac_olustur` | Çoklu tür karşılaştırması, benzerlik matrisi, UPGMA filogenetik ağacı ve HTML raporu üretir | `Biopython` + `Matplotlib` |
| `tam_rapor_calistir` | Protein, hizalama ve DNA optimizasyon çıktılarının tamamını tek bir koyu temalı HTML raporunda birleştirir | Özel HTML Rapor Motoru |

## Mimari

```text
BiyoJarvis/
├── cekirdek/
│   ├── ncbi_ve_protein.py      # NCBI veri çekme, ProtParam, BLOSUM62, UPGMA
│   ├── dna_tasarim.py          # DNA Chisel kodon optimizasyonu & primer3-py
│   ├── crispr_ve_yapi.py       # CRISPR-Cas9 gRNA & AlphaFold 3D görselleştirme
│   └── mutasyon_ve_klonlama.py # Nokta mutasyonu simülasyonu & klonlama kaseti
├── mcp_arac/
│   └── sunucu.py               # FastMCP sunucusu (AnythingLLM & Ajan uyumlu)
├── rapor/                      # HTML rapor üreteci
├── ajan.py                     # Yerel terminal ajanı (Ollama Tool Calling)
└── main.py                     # Klasik komut satırı akışı
```

## Kurulum

```bash
python -m venv .venv
.\.venv\Scripts\activate
pip install -r requirements.txt
```

### Yerel Ajanı Çalıştırma
```bash
ollama pull qwen2.5:3b
python ajan.py
```

### AnythingLLM MCP Bağlantısı
`anythingllm_mcp_servers.json` dosyasına `mcp_arac/sunucu.py` yolunu ekleyip MCP sunucusunu yenilemeniz yeterlidir.

## Vaka Çalışması
Sistem, ekstremotolerant tardigrad (*Ramazzottius varieornatus*) radyasyon koruyucu **Dsup** proteini (`P0DOW4.1` / `LC050827.1`) üzerinde uçtan uca test edilmiştir: fizikokimyasal analiz, AlphaFold 3D yapı modelleme, insan hücreleri (`h_sapiens`) için kodon optimizasyonu, PCR primer tasarımı, CRISPR-Cas9 gRNA taraması ve klonlama kaseti üretimi.