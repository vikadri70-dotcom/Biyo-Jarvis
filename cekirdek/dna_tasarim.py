"""
Biyo-Jarvis v3.5 - Profesyonel DNA Tasarim ve Primer Motoru
Motorlar: DNA Chisel (kodon/GC/restriksiyon) + primer3-py (termodinamik PCR primer)
"""

from Bio.Seq import Seq
from Bio.Restriction import EcoRI, BamHI, HindIII, XhoI, NotI, BsaI, RestrictionBatch
from dnachisel import (
    DnaOptimizationProblem,
    AvoidPattern,
    EnforceGCContent,
    EnforceTranslation,
    CodonOptimize,
)
import primer3

YASAKLI_ENZIMLER = RestrictionBatch([EcoRI, BamHI, HindIII, XhoI, NotI, BsaI])
YASAKLI_ISIMLER = ["EcoRI_site", "BamHI_site", "HindIII_site", "XhoI_site", "NotI_site", "BsaI_site"]


def gc_orani_hesapla(dna_dizisi: str) -> float:
    return ((dna_dizisi.count("G") + dna_dizisi.count("C")) / len(dna_dizisi)) * 100


def dna_optimize_et(orijinal_dna: str, hedef_organizma: str = "h_sapiens") -> dict:
    """DNA Chisel ile kodon optimizasyonu, GC dengeleme ve restriksiyon temizligi yapar."""
    orijinal_dna = orijinal_dna.upper().strip()
    orj_protein = str(Seq(orijinal_dna).translate())

    kisitlar = [
        EnforceTranslation(),
        EnforceGCContent(mini=0.40, maxi=0.62, window=100),
        *[AvoidPattern(enzim) for enzim in YASAKLI_ISIMLER],
    ]
    hedefler = [CodonOptimize(species=hedef_organizma)]

    problem = DnaOptimizationProblem(
        sequence=orijinal_dna,
        constraints=kisitlar,
        objectives=hedefler,
    )
    problem.resolve_constraints()
    problem.optimize()

    optimize_dna = problem.sequence
    ayni_mi = (orj_protein == str(Seq(optimize_dna).translate()))

    return {
        "orijinal_dna": orijinal_dna,
        "optimize_dna": optimize_dna,
        "uzunluk": len(optimize_dna),
        "orj_gc": gc_orani_hesapla(orijinal_dna),
        "opt_gc": gc_orani_hesapla(optimize_dna),
        "ayni_mi": ayni_mi,
        "hedef_organizma": hedef_organizma,
        "kisit_ozeti": problem.constraints_text_summary(),
    }


def restriksiyon_tara(orijinal_dna: str, optimize_dna: str) -> list:
    orj = YASAKLI_ENZIMLER.search(Seq(orijinal_dna))
    opt = YASAKLI_ENZIMLER.search(Seq(optimize_dna))
    sonuclar = []
    for enzim in YASAKLI_ENZIMLER:
        o_len = len(orj[enzim])
        p_poz = opt[enzim]
        durum = "GUVENLI (0 Kesim)" if len(p_poz) == 0 else f"DIKKAT ({p_poz})"
        sonuclar.append((str(enzim), enzim.site, o_len, len(p_poz), durum))
    return sonuclar


def primer_tasarla_pro(dna_dizisi: str, min_len: int = 18, max_len: int = 26, hedef_tm: float = 62.0) -> dict:
    """primer3-py ile Tm, hairpin, homodimer ve heterodimer termodinamik puanlamali primer cifti uretir."""
    rev_comp = str(Seq(dna_dizisi).reverse_complement())
    en_iyi = None
    en_iyi_puan = float("inf")

    for f_len in range(min_len, max_len + 1):
        fwd = dna_dizisi[:f_len]
        fwd_tm = primer3.calc_tm(fwd)
        fwd_gc = gc_orani_hesapla(fwd)
        fwd_hp = primer3.calc_hairpin(fwd).dg / 1000.0
        fwd_hd = primer3.calc_homodimer(fwd).dg / 1000.0

        for r_len in range(min_len, max_len + 1):
            rev = rev_comp[:r_len]
            rev_tm = primer3.calc_tm(rev)
            rev_gc = gc_orani_hesapla(rev)
            rev_hp = primer3.calc_hairpin(rev).dg / 1000.0
            rev_hd = primer3.calc_homodimer(rev).dg / 1000.0
            hetero_dg = primer3.calc_heterodimer(fwd, rev).dg / 1000.0

            tm_fark = abs(fwd_tm - rev_tm)
            ort_sapma = abs(((fwd_tm + rev_tm) / 2) - hedef_tm)
            gc_ceza = sum(4.0 for g in (fwd_gc, rev_gc) if g < 40.0 or g > 60.0)
            yapi_ceza = (
                max(0.0, -fwd_hp - 2.0) * 1.5
                + max(0.0, -rev_hp - 2.0) * 1.5
                + max(0.0, -fwd_hd - 5.0)
                + max(0.0, -rev_hd - 5.0)
                + max(0.0, -hetero_dg - 5.0) * 1.5
            )
            clamp = (-0.8 if fwd[-1] in "GC" else 0.0) + (-0.8 if rev[-1] in "GC" else 0.0)
            puan = (tm_fark * 2.5) + ort_sapma + gc_ceza + yapi_ceza + clamp

            if puan < en_iyi_puan:
                en_iyi_puan = puan
                en_iyi = {
                    "fwd_seq": fwd, "fwd_len": f_len, "fwd_gc": fwd_gc, "fwd_tm": fwd_tm,
                    "fwd_hairpin_dg": fwd_hp, "fwd_homodimer_dg": fwd_hd,
                    "rev_seq": rev, "rev_len": r_len, "rev_gc": rev_gc, "rev_tm": rev_tm,
                    "rev_hairpin_dg": rev_hp, "rev_homodimer_dg": rev_hd,
                    "heterodimer_dg": hetero_dg,
                    "tm_fark": tm_fark,
                    "fwd_kuyruk": "CCGGAATTC" + fwd,
                    "rev_kuyruk": "ATAAGAATGCGGCCGC" + rev,
                    "amplikon_bp": len(dna_dizisi),
                }
    return en_iyi