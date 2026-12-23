import math
from copy import deepcopy

from mcp.server.mcpserver.exceptions import ToolError
from mordred import Calculator, descriptors as mordred_descriptors
from mordred.error import MissingValueBase
from rdkit import Chem
from rdkit.Chem import Descriptors, Descriptors3D, rdDistGeom

from molecules import resolve_molecule
from tools import CATALOG, exact_keys

RDKIT = dict(Descriptors.descList + Descriptors3D.descList)
MORDRED = {str(d): d for d in Calculator(mordred_descriptors).descriptors}


def make_conformer(mol: Chem.Mol) -> Chem.Mol:
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Для 3D нужна одна связная молекула.")
    mol = Chem.AddHs(mol)
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = 42
    params.timeout = 15
    if rdDistGeom.EmbedMolecule(mol, params) != 0:
        raise ValueError("Не удалось построить 3D-конформер.")
    return mol


def number(value: object) -> float | int | bool:
    if isinstance(value, MissingValueBase):
        reason = str(value.error)
        if "iterable argument is empty" in reason:
            raise ValueError("Нет подходящих атомов или групп для расчёта.")
        if "divide" in reason:
            raise ValueError("Показатель не определён для этой молекулы из-за деления на ноль.")
        raise ValueError(f"Не удалось вычислить показатель: {reason}")
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(value, complex) and abs(value.imag) < 1e-10:
        value = value.real
    if not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError("Нет конечного числового значения для этой молекулы.")
    return value


def calculate_descriptors(molecule: str, descriptors: list[str]) -> dict[str, object]:
    """Рассчитать список дескрипторов RDKit и Mordred по русскому названию, SMILES или формуле.
    Если формуле соответствует несколько веществ, уточни выбор через resolve_molecule.
    Используй точные коды с учётом регистра, например rd:MolWt, md:TPSA.
    Без префикса вернутся все совпадения. Для 3D автоматически строится один конформер.
    Покажи значения с единицами и сообщи об ошибках отдельных показателей."""
    if not descriptors:
        raise ToolError("Укажите хотя бы один код дескриптора.")
    info = resolve_molecule(molecule)
    if "matches" in info:
        names = ", ".join(item["name"] for item in info["matches"])
        raise ToolError(f"Уточните вещество по названию или SMILES. Варианты: {names}.")
    mol = Chem.MolFromSmiles(info["smiles"])

    errors = {}
    selected = []
    for code in map(str.strip, descriptors):
        found = [key for key in exact_keys(code) if not key.startswith("pd:")]
        if found:
            selected.extend(found)
        elif code.startswith("pd:") or f"pd:{code}" in CATALOG:
            errors[code] = "PaDEL доступен только для поиска."
        else:
            errors[code] = "Код не найден. Проверьте регистр и префикс."

    keys = dict.fromkeys(selected)
    conformer = None
    values = {}
    for spatial in (False, True):
        group = [key for key in keys if CATALOG[key]["requires_3d"] == spatial]
        if spatial and group:
            try:
                mol = make_conformer(mol)
                conformer = "ETKDGv3"
            except (ValueError, RuntimeError) as exc:
                errors.update(dict.fromkeys(group, str(exc)))
                continue

        md_keys = [key for key in group if key.startswith("md:")]
        if md_keys:
            try:
                # Mordred хранит данные молекулы внутри дескрипторов. У каждого запроса свои копии.
                calc = Calculator(deepcopy([MORDRED[key[3:]] for key in md_keys]))
                values.update(zip(md_keys, calc(mol), strict=True))
            except Exception as exc:
                errors.update(dict.fromkeys(md_keys, str(exc)))

        for key in group:
            if key in errors:
                continue
            try:
                if key.startswith("rd:"):
                    values[key] = RDKIT[key[3:]](mol)
                values[key] = number(values[key])
            except Exception as exc:
                errors[key] = str(exc)

    results = [
        {"id": key, "value": values[key], "unit": CATALOG[key]["unit"]}
        for key in keys if key not in errors
    ]
    return {**info, "conformer": conformer, "results": results, "errors": errors}
