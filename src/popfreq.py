"""F8 · Популяційні частоти змін довжини гомополімерів панелі (GRCh37).

    python src/popfreq.py

Два джерела, запитуються лише координати гомополімерів каталогу (публічна панель), не дані пацієнтів:
- gnomAD v2.1 (екзоми + геноми, GraphQL API) — частота алеля. Геноми потрібні: найнестабільніші
  гомополімери інтронні (ERBB4 A14, NPM1 T13), і в екзомах їх немає, а там є поширені поліморфізми
  (ERBB4 A13 AF 0.44, NPM1 T12 AF 0.25). Вікна запитів — як у src/analysis/annotate_popfreq.py
  гілки main-task, тому кеш results/alignment/gnomad_cache/ спільний з нею.
- Ensembl REST (dbSNP) — rsID і клінічна значущість (ClinVar).

Вихід: results/alignment/hp_population_variants.tsv (його використовує classify.py):
  hp_id, gene, source, variant_id, delta, bin, af, ac, an, clinical_significance.
Сирі відповіді кешуються — повторний запуск працює без мережі.
"""

import json
import time
import urllib.error
import urllib.request

import pandas as pd

from common import load_catalog, load_config, out_dir, write_tsv

SERVER = "https://grch37.rest.ensembl.org"
GNOMAD_API = "https://gnomad.broadinstitute.org/api"
GNOMAD_QUERY = """{ region(chrom: "%s", start: %d, stop: %d, reference_genome: GRCh37) {
  variants(dataset: gnomad_r2_1) { variant_id pos ref alt
    exome { ac an } genome { ac an } } } }"""
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}


def http(url: str, payload: dict | None = None, retries: int = 4):
    data = json.dumps(payload).encode() if payload is not None else None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=HEADERS, method="POST" if data else "GET")
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception as e:  # 429 / тимчасові помилки
            if i == retries - 1:
                raise
            print(f"  повтор через помилку: {e}")
            time.sleep(2 ** (i + 1))


def length_change(ref: str, alt: str, base: str) -> int | None:
    """Зміна довжини серії `base`, якщо ref->alt — чиста вставка/делеція баз гомополімера."""
    ref, alt = ref.replace("-", ""), alt.replace("-", "")
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    ref, alt = ref[i:], alt[i:]
    j = 0
    while j < min(len(ref), len(alt)) and ref[-1 - j] == alt[-1 - j]:
        j += 1
    ref, alt = ref[: len(ref) - j], alt[: len(alt) - j]
    if ref and alt:
        return None
    diff = ref or alt
    if not diff or set(diff) != {base}:
        return None
    return len(alt) - len(ref)


def fetch(cat: pd.DataFrame, cache_path) -> dict:
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {"overlap": {}, "variation": {}}
    todo = [r for r in cat.itertuples() if r.hp_id not in cache["overlap"]]
    for k, r in enumerate(todo, 1):
        # 1-based: якорна база перед серією .. база після серії
        region = f"{r.chrom.removeprefix('chr')}:{r.start}-{r.end + 1}"
        cache["overlap"][r.hp_id] = http(f"{SERVER}/overlap/region/human/{region}?feature=variation")
        if k % 50 == 0:
            print(f"  overlap {k}/{len(todo)}", flush=True)
            cache_path.write_text(json.dumps(cache))
        time.sleep(0.07)
    cache_path.write_text(json.dumps(cache))
    # Частоти потрібні лише для варіантів, що змінюють довжину серії.
    bases = dict(zip(cat.hp_id, cat.base))
    ids = sorted(
        {
            v["id"]
            for hp, vs in cache["overlap"].items()
            if hp in bases
            for v in vs
            if v["id"].startswith("rs") and any(length_change(v["alleles"][0], a, bases[hp]) for a in v["alleles"][1:])
        }
    )
    need = [i for i in ids if i not in cache["variation"]]
    for k in range(0, len(need), 50):
        batch = need[k : k + 50]
        res = http(f"{SERVER}/variation/homo_sapiens?pops=1", {"ids": batch})
        for i in batch:
            cache["variation"][i] = {"populations": [p for p in res.get(i, {}).get("populations", [])
                                                     if p["population"] == "gnomADe:ALL"]}
        cache_path.write_text(json.dumps(cache))
        print(f"  variation {min(k + 50, len(need))}/{len(need)}", flush=True)
        time.sleep(0.2)
    return cache


def gnomad_af(var: dict, allele: str) -> float | None:
    for p in var.get("populations", []):
        if p["population"] == "gnomADe:ALL" and p["allele"] == allele:
            return p["frequency"]
    return None


def gnomad_windows(cat: pd.DataFrame, pad: int = 5, gap: int = 150) -> list:
    """Групує гомополімери у вікна запиту (як у main-task, щоб кеш збігався)."""
    wins = []
    for r in cat.sort_values(["chrom", "start"]).itertuples():
        s, e = int(r.start) - pad, int(r.end) + pad
        if wins and wins[-1][0] == r.chrom and s - wins[-1][2] <= gap:
            wins[-1][2] = max(wins[-1][2], e)
            wins[-1][3].append(r)
        else:
            wins.append([r.chrom, s, e, [r]])
    return wins


def gnomad_fetch(chrom: str, start: int, stop: int, cache_dir) -> list[dict]:
    path = cache_dir / f"{chrom}_{start}_{stop}.json"
    if path.exists():
        return json.loads(path.read_text())
    body = json.dumps({"query": GNOMAD_QUERY % (chrom.removeprefix("chr"), start, stop)}).encode()
    for attempt in range(6):
        try:
            req = urllib.request.Request(GNOMAD_API, data=body, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.load(r)
            if data.get("errors"):
                raise RuntimeError(data["errors"])
            variants = data["data"]["region"]["variants"]
            cache_dir.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(variants))
            time.sleep(0.5)
            return variants
        except (urllib.error.URLError, TimeoutError) as e:
            print(f"  gnomAD {chrom}:{start}-{stop}: {e}; повтор", flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"gnomAD не відповів для {chrom}:{start}-{stop}")


def gnomad_rows(cat: pd.DataFrame, cache_dir) -> list[dict]:
    """gnomAD нормалізує індели вліво: POS (1-based) = база перед гомополімером = 0-based start."""
    rows = []
    for chrom, s, e, hps in gnomad_windows(cat):
        for v in gnomad_fetch(chrom, s, e, cache_dir):
            for r in hps:
                if v["pos"] != r.start:
                    continue
                delta = length_change(v["ref"], v["alt"], r.base)
                if delta is None:
                    continue
                ac = sum((v[k] or {}).get("ac", 0) for k in ("exome", "genome"))
                an = sum((v[k] or {}).get("an", 0) for k in ("exome", "genome"))
                rows.append({"hp_id": r.hp_id, "gene": r.gene, "source": "gnomAD_r2.1", "variant_id": v["variant_id"],
                             "delta": delta, "af": ac / an if an else None, "ac": ac, "an": an,
                             "clinical_significance": "."})
    return rows


def main() -> None:
    cfg = load_config()
    main_dir = out_dir(cfg, "main_dir")
    cat = load_catalog(cfg)
    # gnomAD — по всіх 448 серіях (як у main-task), щоб вікна і кеш збігалися.
    cfg_all = {**cfg, "counting": {**cfg["counting"], "include_additional": True}}
    rows = gnomad_rows(load_catalog(cfg_all), main_dir / "gnomad_cache")
    rows = [r for r in rows if r["hp_id"] in set(cat.hp_id)]

    cache = fetch(cat, main_dir / "ensembl_cache.json")
    for r in cat.itertuples():
        for v in cache["overlap"].get(r.hp_id, []):
            alleles = v["alleles"]
            for alt in alleles[1:]:
                delta = length_change(alleles[0], alt, r.base)
                if delta is None:
                    continue
                rows.append({"hp_id": r.hp_id, "gene": r.gene, "source": "dbSNP", "variant_id": v["id"],
                             "delta": delta, "af": gnomad_af(cache["variation"].get(v["id"], {}), alt),
                             "ac": None, "an": None,
                             "clinical_significance": ",".join(v.get("clinical_significance") or []) or "."})
    df = pd.DataFrame(rows)
    df["bin"] = df.delta.map(lambda d: {-1: "m1", 1: "p1"}.get(d, "m2" if d < 0 else "p2"))
    write_tsv(df, main_dir / "hp_population_variants.tsv")
    g = df[df.source == "gnomAD_r2.1"]
    common = g[g.af >= 0.01].sort_values("af", ascending=False)
    print(f"gnomAD r2.1: {len(g)} змін довжини у {g.hp_id.nunique()} гомополімерах, AF ≥ 1%: {len(common)}")
    for r in common.itertuples():
        print(f"  {r.hp_id:<30} {r.delta:+d}  AF={r.af:.3f}")
    d = df[df.source == "dbSNP"]
    print(f"dbSNP: {d.variant_id.nunique()} варіантів у {d.hp_id.nunique()} гомополімерах")


if __name__ == "__main__":
    main()
