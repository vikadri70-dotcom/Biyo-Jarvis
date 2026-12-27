"""
Biyo-Jarvis v7.0 - Canli PubMed / Europe PMC Literatur Tarama Motoru
Ger?ek makale basliklari, ozetler (abstract), atif sayilari, PMID ve DOI dondurur.
"""

import json
import re
import urllib.parse
import urllib.request


def _html_temizle(metin: str) -> str:
    if not metin:
        return ""
    temiz = re.sub(r"<[^>]+>", "", metin)
    return re.sub(r"\s+", " ", temiz).strip()


def pubmed_ara(sorgu: str, adet: int = 5, sirala: str = "alaka") -> dict:
    """Europe PMC / PubMed uzerinde canli makale tarar. sirala: 'alaka', 'atif' veya 'yeni'."""
    temiz_sorgu = (sorgu or "").strip()
    if not temiz_sorgu:
        raise ValueError("Makale arama sorgusu bos olamaz.")

    adet = max(1, min(int(adet), 10))
    params = {
        "query": temiz_sorgu,
        "format": "json",
        "resultType": "core",
        "pageSize": adet,
    }
    if sirala == "atif":
        params["sort"] = "CITED desc"
    elif sirala == "yeni":
        params["sort"] = "P_PDATE_D desc"

    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "Biyo-Jarvis/7.0"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        veri = json.loads(resp.read().decode("utf-8"))

    sonuclar = veri.get("resultList", {}).get("result", [])
    toplam = veri.get("hitCount", 0)
    if not sonuclar:
        raise ValueError(f"PubMed/Europe PMC uzerinde '{temiz_sorgu}' icin makale bulunamadi.")

    makaleler = []
    for item in sonuclar[:adet]:
        pmid = str(item.get("pmid") or "")
        doi = str(item.get("doi") or "")
        baslik = _html_temizle(item.get("title", ""))
        yazarlar = _html_temizle(item.get("authorString", ""))
        dergi = item.get("journalInfo", {}).get("journal", {}).get("title") or item.get("journalTitle") or ""
        yil = str(item.get("pubYear") or "")
        atif = int(item.get("citedByCount") or 0)
        acik_erisim = item.get("isOpenAccess") == "Y"
        ozet = _html_temizle(item.get("abstractText", ""))[:500]

        link = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else (f"https://doi.org/{doi}" if doi else "")
        makaleler.append({
            "pmid": pmid,
            "doi": doi,
            "baslik": baslik,
            "yazarlar": yazarlar[:120],
            "dergi": dergi,
            "yil": yil,
            "atif_sayisi": atif,
            "acik_erisim": acik_erisim,
            "ozet": ozet,
            "link": link,
        })

    return {
        "sorgu": temiz_sorgu,
        "toplam_bulunan": toplam,
        "getirilen_adet": len(makaleler),
        "makaleler": makaleler,
    }
