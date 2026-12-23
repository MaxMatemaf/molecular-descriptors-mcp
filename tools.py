import json
import re
from pathlib import Path
from typing import Literal

from rapidfuzz import fuzz, process

Library = Literal["RDKit", "Mordred", "PaDEL"]
LIBRARIES: dict[str, Library] = {"rd": "RDKit", "md": "Mordred", "pd": "PaDEL"}
MIN_SIMILARITY = 85
ALIASES = {"radial distribution function": "rdf", "polar surface area": "полярная поверхность"}
DATA = Path(__file__).with_name("data")
CATALOG = json.loads((DATA / "descriptors.json").read_text(encoding="utf-8"))
TOPICS = json.loads((DATA / "topics.json").read_text(encoding="utf-8"))

CODES = {key: key.casefold() for key in CATALOG}
TEXTS = {
    key: (item["description"] + " " + item["family"]).casefold().replace("ё", "е")
    for key, item in CATALOG.items()
}


def exact_keys(code: str) -> list[str]:
    candidates = [code] if ":" in code else [f"{prefix}:{code}" for prefix in LIBRARIES]
    return [key for key in candidates if key in CATALOG]


def phrase(text: str) -> str:
    return text.casefold().removeprefix("число ").removesuffix(" в молекуле.").rstrip(".")


def ranked_keys(query: str) -> list[str]:
    query = ALIASES.get(query, query)
    if query.isascii() or ":" in query:
        prefixes = (query,) + tuple(f"{prefix}:{query}" for prefix in LIBRARIES)
        codes = [key for key, code in CODES.items() if code.startswith(prefixes)]
        if codes or ":" in query:
            return codes

    query = re.sub(r"^(количество|сколько)( в молекуле)?\s+", "число ", query.replace("ё", "е"))
    words = query.split()
    related = []
    for topic in TOPICS:
        if any(word.startswith(tuple(topic["stems"])) for word in words):
            related.extend(topic["members"])

    matches = process.extract(query, TEXTS, scorer=fuzz.partial_ratio,
                              score_cutoff=MIN_SIMILARITY, limit=None)
    keys = [key for _, _, key in matches]
    # Совпадение со всем описанием важнее совпадения с его частью.
    target = phrase(query)
    phrases = [key for key in keys
               if fuzz.ratio(target, phrase(CATALOG[key]["description"])) >= MIN_SIMILARITY]
    return list(dict.fromkeys(phrases + related + keys))


def search_descriptors(query: str, library: Library | None = None,
                       requires_3d: bool | None = None, limit: int = 8) -> list[dict]:
    """Найти дескрипторы по коду, началу кода или описанию. Точный код учитывает регистр.
    Укажи код, библиотеку, смысл простыми словами, единицу и необходимость 3D.
    Если unit равен null, скажи, что единица не уточнена."""
    query = query.strip()
    keys = exact_keys(query)
    if not keys:
        query, without_3d = re.subn(r"\b(без|without)\s+3[dд]\b", "", query.casefold())
        query = query.strip()
        if without_3d and requires_3d is None:
            requires_3d = False
        if len(query) < 2:
            return []
        keys = ranked_keys(query)

    results = []
    limit = max(1, min(25, limit))
    for key in keys:
        prefix, code = key.split(":", 1)
        item = CATALOG[key]
        if library and LIBRARIES[prefix] != library:
            continue
        if requires_3d is not None and item["requires_3d"] != requires_3d:
            continue
        results.append({
            "id": key, "code": code, "library": LIBRARIES[prefix],
            "requires_3d": item["requires_3d"],
            "unit": item["unit"],
            "description": item["description"],
        })
        if len(results) == limit:
            break
    return results
