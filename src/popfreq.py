"""F8 · Відомі варіанти dbSNP і частоти gnomAD для гомополімерів панелі (Ensembl REST, GRCh37).

    python src/popfreq.py

Запитуються лише координати гомополімерів каталогу (публічна панель), не варіанти пацієнтів.
Для кожного варіанта dbSNP, що перекриває гомополімер (± якорна база), визначаємо, чи це
зміна довжини серії (вставка/делеція лише баз гомополімера), і на скільки.
Частота — gnomAD exomes (gnomADe:ALL) для цього алеля.

Вихід: results/main/hp_population_variants.tsv (його використовує classify.py).
Сирі відповіді кешуються в results/main/ensembl_cache.json — повторний запуск працює без мережі.
"""

import json
import time
import urllib.request

import pandas as pd

from common import load_catalog, load_config, out_dir, write_tsv

SERVER = "https://grch37.rest.ensembl.org"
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


def main() -> None:
    cfg = load_config()
    main_dir = out_dir(cfg, "main_dir")
    cat = load_catalog(cfg)
    cache = fetch(cat, main_dir / "ensembl_cache.json")

    rows = []
    for r in cat.itertuples():
        for v in cache["overlap"].get(r.hp_id, []):
            alleles = v["alleles"]
            ref = alleles[0]
            for alt in alleles[1:]:
                delta = length_change(ref, alt, r.base)
                if delta is None:
                    continue
                info = cache["variation"].get(v["id"], {})
                rows.append(
                    {
                        "hp_id": r.hp_id,
                        "gene": r.gene,
                        "rsid": v["id"],
                        "ref_allele": ref,
                        "alt_allele": alt,
                        "delta": delta,
                        "bin": {-1: "m1", 1: "p1"}.get(delta, "m2" if delta < 0 else "p2"),
                        "gnomad_af": gnomad_af(info, alt),
                        "clinical_significance": ",".join(v.get("clinical_significance") or []) or ".",
                    }
                )
    df = pd.DataFrame(rows)
    write_tsv(df, main_dir / "hp_population_variants.tsv")
    n_hp = df.hp_id.nunique() if len(df) else 0
    print(f"Гомополімерів з відомими індел-варіантами dbSNP: {n_hp} з {len(cat)}; "
          f"з частотою gnomAD ≥ 1%: {int((df.gnomad_af >= 0.01).sum()) if len(df) else 0}")


if __name__ == "__main__":
    main()
