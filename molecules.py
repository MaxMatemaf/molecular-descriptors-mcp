import json
import re
from collections import defaultdict

from mcp.server.mcpserver.exceptions import ToolError
from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from tools import DATA

PARSER = Chem.SmilesParserParams()
PARSER.parseName = False
PARSER.allowCXSMILES = False
SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def normalize_name(name: str) -> str:
    if name.isascii():
        return name
    return " ".join(name.casefold().replace("ё", "е").split()).replace(" (", "(")


def formula_key(formula: str) -> tuple[str, ...]:
    parts = re.findall(r"[A-Z][a-z]?[0-9]*", formula)
    return tuple(sorted(parts)) if "".join(parts) == formula else ()


MOLECULES = json.loads((DATA / "molecules.json").read_text(encoding="utf-8"))
KNOWN = {normalize_name(name): s for s, names in MOLECULES.items() for name in names}
CONDENSED = {name: s for name, s in KNOWN.items() if name.isascii()}
FORMULAS = defaultdict(list)
for smiles in MOLECULES:
    KNOWN[smiles] = smiles
    formula = CalcMolFormula(Chem.MolFromSmiles(smiles), separateIsotopes=True)
    FORMULAS[formula_key(formula)].append(smiles)


def resolve_molecule(molecule: str) -> dict[str, object]:
    """Найти русское название и SMILES по названию, SMILES или формуле, например H2SO4.
    SMILES имеет приоритет. Для угарного газа укажи формула:CO или formula:CO.
    Медный купорос — CuSO4·5H2O. Для соляной кислоты расчёт относится к HCl без воды.
    Если есть несколько совпадений в matches, покажи варианты и попроси уточнить выбор."""
    text = molecule.strip().translate(SUBSCRIPTS)
    text, formula_only = re.subn(r"^(?:формула|formula)\s*:\s*", "", text, flags=re.I)
    text = re.sub(r"\s*[·⋅∙.*]\s*(\d+)\s*H2O$", r".\1H2O", text)
    smiles = CONDENSED.get(text) if formula_only else KNOWN.get(normalize_name(text))
    if not smiles and not formula_only and text.isascii():
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(text, PARSER)
        if mol and mol.GetNumAtoms() and all(a.GetAtomicNum() for a in mol.GetAtoms()):
            smiles = Chem.MolToSmiles(mol)
    if smiles:
        return {"name": MOLECULES.get(smiles, [None])[0], "smiles": smiles}

    matches = [{"name": MOLECULES[s][0], "smiles": s} for s in FORMULAS.get(formula_key(text), [])]
    if not matches:
        raise ToolError("Вещество не найдено. Уточните русское название, формулу или укажите SMILES.")
    return matches[0] if len(matches) == 1 else {"matches": matches}
