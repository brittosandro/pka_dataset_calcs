#!/usr/bin/env python3
"""Fluxo A: energias de HA·(H2O)n e A-·(H2O)n para todas as moléculas de uma pasta.

Lê os .xyz da pasta atual e, para cada molécula, roda xtb, CREST e ORCA
(SOLVATOR e single point r2SCAN-3c/SMD). O número n de águas explícitas vem de
--nsolv. A carga vem do nome do arquivo: "x+.xyz" é cátion, "x-.xyz" é ânion e
"x.xyz" é neutro.

Uso, de dentro da pasta com os .xyz:
  export ORCA_PATH=/caminho/completo/do/orca
  python3 /caminho/scripts/calc_Ener_Micro_nConf.py --nsolv 1 --only phenol.xyz
  python3 /caminho/scripts/calc_Ener_Micro_nConf.py --nsolv 1
  python3 /caminho/scripts/calc_Ener_Micro_nConf.py --summary-only

--summary-only só relê os cálculos prontos e refaz os CSVs; não precisa de
xtb, CREST, ORCA nem de --nsolv.
"""

import argparse
import csv
import json
import math
import os
import re
import subprocess
from collections import namedtuple
from pathlib import Path
from shutil import copy2, rmtree


XYZValidationResult = namedtuple("XYZValidationResult", ["valid", "reason"])

APPROX_COVALENT_RADII = {
    "H": 0.31,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "P": 1.07,
    "S": 1.05,
    "Cl": 1.02,
    "Br": 1.20,
    "I": 1.39,
}

VALID_ATOMIC_SYMBOLS = {
    "H", "He",
    "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn",
    "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
}


def read_xyz(path):
    xyz_path = Path(path)
    with xyz_path.open("r") as arq:
        lines = arq.read().splitlines()

    if len(lines) < 2:
        raise ValueError("arquivo xyz incompleto")

    try:
        natoms = int(lines[0].strip())
    except ValueError:
        raise ValueError("cabeçalho sem número inteiro de átomos")

    comment = lines[1]
    atom_lines = lines[2:]
    if len(atom_lines) != natoms:
        raise ValueError("número de linhas atômicas incompatível com cabeçalho")

    atoms = []
    for index, line in enumerate(atom_lines, start=1):
        parts = line.split()
        if len(parts) < 4:
            raise ValueError("linha atômica {0} incompleta".format(index))

        symbol = parts[0]
        try:
            x = float(parts[1])
            y = float(parts[2])
            z = float(parts[3])
        except ValueError:
            raise ValueError("coordenada não numérica na linha atômica {0}".format(index))

        atoms.append((symbol, x, y, z))

    return natoms, comment, atoms


def write_xyz(path, atoms, comment=""):
    xyz_path = Path(path)
    with xyz_path.open("w") as arq:
        arq.write("{0}\n".format(len(atoms)))
        arq.write("{0}\n".format(comment))
        for atom in atoms:
            symbol, x, y, z = atom
            arq.write("{0:2s} {1: .10f} {2: .10f} {3: .10f}\n".format(symbol, float(x), float(y), float(z)))


def validate_xyz_file(path):
    xyz_path = Path(path)
    if not xyz_path.exists():
        return XYZValidationResult(False, "arquivo não existe")
    if not xyz_path.is_file():
        return XYZValidationResult(False, "caminho não é arquivo")

    try:
        natoms, comment, atoms = read_xyz(xyz_path)
    except (OSError, ValueError) as exc:
        return XYZValidationResult(False, str(exc))

    if natoms <= 0:
        return XYZValidationResult(False, "número de átomos deve ser positivo")

    for index, atom in enumerate(atoms, start=1):
        symbol, x, y, z = atom
        if symbol not in VALID_ATOMIC_SYMBOLS:
            return XYZValidationResult(False, "símbolo atômico inválido na linha {0}: {1}".format(index, symbol))
        if not all(math.isfinite(value) for value in (x, y, z)):
            return XYZValidationResult(False, "coordenada NaN ou infinita na linha {0}".format(index))

    for i in range(len(atoms)):
        symbol_i, xi, yi, zi = atoms[i]
        for j in range(i + 1, len(atoms)):
            symbol_j, xj, yj, zj = atoms[j]
            distance = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if distance < 0.35:
                return XYZValidationResult(
                    False,
                    "distância menor que 0.35 Å entre átomos {0} ({1}) e {2} ({3})".format(i + 1, symbol_i, j + 1, symbol_j),
                )

    return XYZValidationResult(True, "")


def atom_distance(atom_a, atom_b):
    xa, ya, za = atom_a[1], atom_a[2], atom_a[3]
    xb, yb, zb = atom_b[1], atom_b[2], atom_b[3]
    return math.sqrt((xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2)


def guess_bonds(atoms):
    bonds = []
    for i in range(len(atoms)):
        symbol_i = atoms[i][0]
        radius_i = APPROX_COVALENT_RADII.get(symbol_i)
        if radius_i is None:
            continue

        for j in range(i + 1, len(atoms)):
            symbol_j = atoms[j][0]
            radius_j = APPROX_COVALENT_RADII.get(symbol_j)
            if radius_j is None:
                continue

            cutoff = 1.25 * (radius_i + radius_j)
            if atom_distance(atoms[i], atoms[j]) <= cutoff:
                bonds.append((i, j))

    return bonds


def map_atoms_by_symbol_and_distance(reference_atoms, candidate_atoms):
    mapping = {}
    used_candidate = set()

    for ref_index, ref_atom in enumerate(reference_atoms):
        ref_symbol = ref_atom[0]
        best_candidate = None
        best_distance = None

        for cand_index, cand_atom in enumerate(candidate_atoms):
            if cand_index in used_candidate or cand_atom[0] != ref_symbol:
                continue

            distance = atom_distance(ref_atom, cand_atom)
            if best_distance is None or distance < best_distance:
                best_candidate = cand_index
                best_distance = distance

        if best_candidate is None:
            return None

        mapping[ref_index] = best_candidate
        used_candidate.add(best_candidate)

    return mapping


def _h_owner_indices(atoms):
    owners = {}
    heavy = [i for i, atom in enumerate(atoms) if atom[0] != "H"]
    for i, atom in enumerate(atoms):
        if atom[0] != "H" or not heavy:
            continue
        owners[i] = min(heavy, key=lambda j: atom_distance(atom, atoms[j]))
    return owners


def detect_removed_hydrogen_by_order(acid_atoms, base_atoms):
    """Identifica o H removido supondo que o CREST --deprotonate preserva a
    ordem dos átomos e apenas apaga o H retirado (é o que se observa nos
    arquivos deprotonated_*.xyz). Para cada H k do ácido, apaga k e confere
    (1) a sequência de símbolos e (2) a quem cada H restante está ligado.
    Não depende de orientação nem de posição absoluta das moléculas.
    Devolve o índice 0-based do H removido ou None.
    """
    if len(base_atoms) != len(acid_atoms) - 1:
        return None

    acid_owner = _h_owner_indices(acid_atoms)
    base_owner = _h_owner_indices(base_atoms)
    base_symbols = [atom[0] for atom in base_atoms]
    best = []

    for k, atom in enumerate(acid_atoms):
        if atom[0] != "H":
            continue
        reduced = [a[0] for i, a in enumerate(acid_atoms) if i != k]
        if reduced != base_symbols:
            continue

        mismatches = 0
        for i_base, owner_base in base_owner.items():
            i_acid = i_base if i_base < k else i_base + 1
            owner_acid = acid_owner.get(i_acid)
            if owner_acid is None:
                mismatches += 1
                continue
            owner_acid_in_base = owner_acid if owner_acid < k else owner_acid - 1
            if owner_acid_in_base != owner_base:
                mismatches += 1
        best.append((mismatches, k))

    if not best:
        return None
    best.sort()
    mismatches, k = best[0]
    if mismatches != 0:
        return None
    return k


def detect_removed_hydrogen(acid_xyz, base_xyz):
    acid_natoms, acid_comment, acid_atoms = read_xyz(acid_xyz)
    base_natoms, base_comment, base_atoms = read_xyz(base_xyz)

    if base_natoms != acid_natoms - 1:
        raise ValueError("atom_count_not_one_less")

    acid_h_indices = [i for i, atom in enumerate(acid_atoms) if atom[0] == "H"]
    base_h_indices = [i for i, atom in enumerate(base_atoms) if atom[0] == "H"]
    if len(base_h_indices) != len(acid_h_indices) - 1:
        raise ValueError("hydrogen_count_not_one_less")

    acid_heavy_symbols = sorted(atom[0] for atom in acid_atoms if atom[0] != "H")
    base_heavy_symbols = sorted(atom[0] for atom in base_atoms if atom[0] != "H")
    if acid_heavy_symbols != base_heavy_symbols:
        raise ValueError("heavy_atom_skeleton_mismatch")

    # Método principal: ordem preservada + topologia (independe de orientação).
    # O método antigo, por distância cartesiana entre as duas estruturas,
    # falhava quando o CREST devolvia a base em outro referencial
    # (ex.: pyridinium+, meoh, thfh+: apontava um C-H em vez do X-H real).
    removed_h_index = detect_removed_hydrogen_by_order(acid_atoms, base_atoms)
    method = "order_topology"
    if removed_h_index is None:
        removed_h_index = _legacy_removed_hydrogen(acid_atoms, base_atoms)
        method = "legacy_distance"

    bonds = guess_bonds(acid_atoms)
    bonded_heavy_indices = []
    for i, j in bonds:
        if i == removed_h_index and acid_atoms[j][0] != "H":
            bonded_heavy_indices.append(j)
        elif j == removed_h_index and acid_atoms[i][0] != "H":
            bonded_heavy_indices.append(i)

    if not bonded_heavy_indices:
        raise ValueError("removed_hydrogen_bonded_atom_not_found")

    bonded_atom_index = min(bonded_heavy_indices, key=lambda index: atom_distance(acid_atoms[removed_h_index], acid_atoms[index]))

    if method == "order_topology":
        base_bonded_atom_index = bonded_atom_index if bonded_atom_index < removed_h_index else bonded_atom_index - 1
    else:
        acid_heavy_indices = [i for i, atom in enumerate(acid_atoms) if atom[0] != "H"]
        base_heavy_indices = [i for i, atom in enumerate(base_atoms) if atom[0] != "H"]
        heavy_mapping_local = map_atoms_by_symbol_and_distance(
            [acid_atoms[i] for i in acid_heavy_indices], [base_atoms[i] for i in base_heavy_indices]
        )
        if heavy_mapping_local is None:
            raise ValueError("heavy_atom_mapping_failed")
        heavy_mapping = {acid_heavy_indices[a]: base_heavy_indices[b] for a, b in heavy_mapping_local.items()}
        if bonded_atom_index not in heavy_mapping:
            raise ValueError("bonded_atom_mapping_failed")
        base_bonded_atom_index = heavy_mapping[bonded_atom_index]

    return {
        "acid_h_index": removed_h_index + 1,
        "acid_h_symbol": "H",
        "acid_bonded_atom_index": bonded_atom_index + 1,
        "acid_bonded_atom_symbol": acid_atoms[bonded_atom_index][0],
        "base_bonded_atom_index": base_bonded_atom_index + 1,
        "base_bonded_atom_symbol": base_atoms[base_bonded_atom_index][0],
        "mapping_method": method,
        "note": "Indices are 1-based in the original xyz atom order",
    }


def _legacy_removed_hydrogen(acid_atoms, base_atoms):
    acid_h_indices = [i for i, atom in enumerate(acid_atoms) if atom[0] == "H"]
    base_h_indices = [i for i, atom in enumerate(base_atoms) if atom[0] == "H"]
    h_mapping_local = map_atoms_by_symbol_and_distance(
        [base_atoms[i] for i in base_h_indices], [acid_atoms[i] for i in acid_h_indices]
    )
    if h_mapping_local is None:
        raise ValueError("hydrogen_mapping_failed")
    matched = {acid_h_indices[a] for a in h_mapping_local.values()}
    removed = [i for i in acid_h_indices if i not in matched]
    if len(removed) != 1:
        raise ValueError("removed_hydrogen_not_unique")
    return removed[0]


def split_xyz_ensemble_if_needed(path, output_prefix):
    xyz_path = Path(path)
    workdir = xyz_path.parent

    try:
        lines = xyz_path.read_text().splitlines()
    except OSError:
        return []

    candidates = []
    i = 0
    nconf = 0

    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue

        try:
            natoms = int(lines[i].strip())
        except ValueError:
            print_status("FAILED_DEPROTONATION_SELECTION", "cabeçalho inválido em {0}".format(xyz_path.name))
            break

        end = i + natoms + 2
        if end > len(lines):
            print_status("FAILED_DEPROTONATION_SELECTION", "bloco truncado em {0}".format(xyz_path.name))
            break

        block = lines[i:end]
        nconf += 1
        candidate = workdir / "{0}_{1:02d}.xyz".format(output_prefix, nconf)
        candidate.write_text("\n".join(block) + "\n")
        candidates.append(candidate)
        i = end

    return candidates


def write_deprotonation_selection_csv(path, rows):
    with Path(path).open("w", newline="") as arq:
        writer = csv.writer(arq)
        writer.writerow(["candidate", "status", "removed_H_index", "bonded_atom_index", "bonded_atom_symbol", "reason"])
        writer.writerows(rows)


def select_deprotonated_structure(deprotonated_xyz, acid_xyz, workdir):
    workdir = Path(workdir)
    candidates = split_xyz_ensemble_if_needed(deprotonated_xyz, "deprot_candidate")
    csv_rows = []
    selected_candidate = None
    selected_map = None

    if not candidates:
        csv_rows.append([Path(deprotonated_xyz).name, "REJECTED", "NA", "NA", "NA", "no_valid_xyz_blocks"])
        write_deprotonation_selection_csv(workdir / "deprotonation_selection.csv", csv_rows)
        return False

    for candidate in candidates:
        validation = validate_xyz_file(candidate)
        if not validation.valid:
            csv_rows.append([candidate.name, "REJECTED", "NA", "NA", "NA", validation.reason])
            continue

        try:
            atom_map = detect_removed_hydrogen(acid_xyz, candidate)
        except ValueError as exc:
            csv_rows.append([candidate.name, "REJECTED", "NA", "NA", "NA", str(exc)])
            continue

        reason = "selected" if selected_candidate is None else "valid_not_selected"
        csv_rows.append([
            candidate.name,
            "VALID",
            atom_map["acid_h_index"],
            atom_map["acid_bonded_atom_index"],
            atom_map["acid_bonded_atom_symbol"],
            reason,
        ])

        if selected_candidate is None:
            selected_candidate = candidate
            selected_map = atom_map

    write_deprotonation_selection_csv(workdir / "deprotonation_selection.csv", csv_rows)

    if selected_candidate is None:
        return False

    copy2(selected_candidate, workdir / "deprotonated_selected.xyz")
    with (workdir / "atom_map.json").open("w") as arq:
        json.dump(selected_map, arq, indent=2)
        arq.write("\n")

    return True


def last_float_in_line(line):
    matches = re.findall(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?", line)
    if not matches:
        return None
    try:
        return float(matches[-1])
    except ValueError:
        return None


def parse_orca_energy(out_file):
    path = Path(out_file)
    if not path.exists():
        return None

    try:
        with path.open("r", errors="ignore") as arq:
            for line in arq:
                if "FINAL SINGLE POINT ENERGY" in line.upper():
                    return last_float_in_line(line)
    except OSError:
        return None

    return None


def parse_xtb_total_energy(out_file):
    path = Path(out_file)
    if not path.exists():
        return None

    energy = None
    try:
        with path.open("r", errors="ignore") as arq:
            for line in arq:
                normalized = line.lower()
                if "total energy" not in normalized:
                    continue
                if "free" in normalized or "gibbs" in normalized or "g(t)" in normalized:
                    continue

                energy = last_float_in_line(line)
    except OSError:
        return None

    return energy


def parse_xtb_gibbs_energy(out_file):
    path = Path(out_file)
    if not path.exists():
        return None

    patterns = [
        "total free energy",
        "g(t)",
        "gibbs free energy",
        "free energy",
    ]

    energy = None
    try:
        with path.open("r", errors="ignore") as arq:
            for line in arq:
                normalized = line.lower()
                if any(pattern in normalized for pattern in patterns):
                    parsed = last_float_in_line(line)
                    if parsed is not None:
                        energy = parsed
    except OSError:
        return None

    return energy


def parse_xtb_charges(charges_file):
    path = Path(charges_file)
    if not path.exists() or not path.is_file():
        return None

    charges = []
    try:
        with path.open("r", errors="ignore") as arq:
            for line in arq:
                stripped = line.strip()
                if not stripped:
                    continue

                parts = stripped.split()
                if len(parts) != 1:
                    return None

                try:
                    charges.append(float(parts[0]))
                except ValueError:
                    return None
    except OSError:
        return None

    if not charges:
        return None

    return charges


def find_charges_file(conf_dir):
    charges_file = Path(conf_dir) / "charges"
    if charges_file.exists() and charges_file.is_file():
        return charges_file
    return None


def parse_orca_bond_orders(out_file):
    """Lê SOMENTE o bloco "Mayer bond orders larger than X" do ORCA.

    Antes, todos os registros B(i-X, j-Y) do arquivo eram lidos, inclusive os
    da população de overlap de Mulliken, que aparecem antes no .out. Como o
    ORCA só imprime ordens de Mayer acima do limiar (0,1 por padrão), um par
    H-X fraco ficava com o valor de Mulliken. Agora só o bloco de Mayer conta.
    Se houver mais de um bloco de Mayer no arquivo, vale o último.
    Os índices do ORCA são 0-based e são guardados assim.
    """
    path = Path(out_file)
    empty = {"orders": {}, "bond_order_type": "Unknown", "mayer_found": False, "threshold": None}
    if not path.exists() or not path.is_file():
        return empty

    float_pattern = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[Ee][-+]?\d+)?"
    b_pattern = re.compile(
        r"B\(\s*(\d+)\s*-\s*[A-Za-z]{{1,3}}\s*,\s*(\d+)\s*-\s*[A-Za-z]{{1,3}}\s*\)\s*:\s*({0})".format(float_pattern)
    )
    header_pattern = re.compile(r"mayer bond orders larger than\s*({0})".format(float_pattern), re.IGNORECASE)

    orders = {}
    threshold = None
    mayer_found = False
    in_block = False

    try:
        with path.open("r", errors="ignore") as arq:
            for line in arq:
                header = header_pattern.search(line)
                if header:
                    # novo bloco de Mayer: descarta um bloco anterior, se houver
                    orders = {}
                    mayer_found = True
                    in_block = True
                    threshold = float(header.group(1))
                    continue

                if not in_block:
                    continue

                matches = list(b_pattern.finditer(line))
                if not matches:
                    # primeira linha sem registros B(...) encerra o bloco
                    in_block = False
                    continue

                for match in matches:
                    i = int(match.group(1))
                    j = int(match.group(2))
                    value = float(match.group(3))
                    orders[(i, j)] = value
                    orders[(j, i)] = value
    except OSError:
        return empty

    if not mayer_found:
        return empty

    return {"orders": orders, "bond_order_type": "Mayer", "mayer_found": True, "threshold": threshold}


def load_atom_map(basecalc_dir):
    path = Path(basecalc_dir) / "atom_map.json"
    if not path.exists() or not path.is_file():
        return None

    try:
        with path.open("r") as arq:
            atom_map = json.load(arq)
    except (OSError, json.JSONDecodeError):
        return None

    required = [
        "acid_h_index",
        "acid_h_symbol",
        "acid_bonded_atom_index",
        "acid_bonded_atom_symbol",
        "base_bonded_atom_index",
        "base_bonded_atom_symbol",
    ]
    for key in required:
        if key not in atom_map:
            return None

    try:
        atom_map["acid_h_index_0"] = int(atom_map["acid_h_index"]) - 1
        atom_map["acid_bonded_atom_index_0"] = int(atom_map["acid_bonded_atom_index"]) - 1
        atom_map["base_bonded_atom_index_0"] = int(atom_map["base_bonded_atom_index"]) - 1
    except (TypeError, ValueError):
        return None

    return atom_map


def get_bond_order(orders, index_a_0, index_b_0):
    # Índices 0-based, como impressos pelo ORCA. Não há mais o "fallback"
    # com índices +1, que podia devolver a ordem de outra ligação sem aviso.
    return orders.get((index_a_0, index_b_0))


def resolve_acid_bond_order(bond_data, missing_index, bonded_index):
    """Devolve (ordem, nota). Par ausente num bloco de Mayer válido significa
    ordem abaixo do limiar de impressão: grava 0.0 e anota o motivo."""
    if not bond_data.get("mayer_found"):
        return None, "missing_mayer_block"

    value = get_bond_order(bond_data["orders"], missing_index, bonded_index)
    if value is not None:
        return value, ""

    threshold = bond_data.get("threshold")
    return 0.0, "mayer_below_threshold_{0}".format(threshold if threshold is not None else "NA")


def report_missing_site_property(conf_dir, species, property_name, reason):
    print_status(
        "FAILED_MISSING_CHARGE_OR_BOND_ORDER",
        "{0} {1}: {2} ausente ({3})".format(species, Path(conf_dir).name, property_name, reason),
    )


def get_site_properties(conf_dir, species, atom_map, molecule_basecalc_dir=None):
    workdir = Path(conf_dir)
    notes = []
    status = "OK"
    missing_atom_charge = None
    bonded_atom_charge = None
    bond_order = None
    bond_order_type = "NA" if species == "base" else "Unknown"

    charges_file = find_charges_file(workdir)
    charges = parse_xtb_charges(charges_file) if charges_file is not None else None
    if charges is None:
        notes.append("missing_charges_file")
        report_missing_site_property(workdir, species, "charges", "missing_charges_file")
        status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"

    if species == "acid":
        missing_index = atom_map["acid_h_index_0"]
        bonded_index = atom_map["acid_bonded_atom_index_0"]
        if charges is not None:
            if missing_index < 0 or missing_index >= len(charges):
                notes.append("acid_h_index_out_of_range")
                report_missing_site_property(workdir, species, "missing_atom_charge", "atom_index_out_of_range")
                status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"
            else:
                missing_atom_charge = charges[missing_index]

            if bonded_index < 0 or bonded_index >= len(charges):
                notes.append("acid_bonded_atom_index_out_of_range")
                report_missing_site_property(workdir, species, "bonded_atom_charge", "atom_index_out_of_range")
                status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"
            else:
                bonded_atom_charge = charges[bonded_index]

        bond_data = parse_orca_bond_orders(workdir / "r2scan3c_acid.out")
        bond_order_type = bond_data["bond_order_type"]
        # For the conjugate base, the H-X bond no longer exists. In this
        # initial protocol, Delta_wbo is therefore treated as the acid H-X bond
        # order before deprotonation. If a different definition is adopted in a
        # later step, this is the place to change that convention.
        bond_order, bond_note = resolve_acid_bond_order(bond_data, missing_index, bonded_index)
        if bond_note:
            notes.append(bond_note)
        if bond_order is None:
            notes.append("missing_bond_order")
            report_missing_site_property(workdir, species, "bond_order", "missing_bond_order")
            status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"

    elif species == "base":
        bonded_index = atom_map["base_bonded_atom_index_0"]
        if charges is not None:
            if bonded_index < 0 or bonded_index >= len(charges):
                notes.append("base_bonded_atom_index_out_of_range")
                report_missing_site_property(workdir, species, "bonded_atom_charge", "atom_index_out_of_range")
                status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"
            else:
                bonded_atom_charge = charges[bonded_index]
    else:
        notes.append("unknown_species")
        status = "FAILED_MISSING_CHARGE_OR_BOND_ORDER"

    return {
        "missing_atom_charge": missing_atom_charge,
        "bonded_atom_charge": bonded_atom_charge,
        "bond_order": bond_order,
        "bond_order_type": bond_order_type,
        "status": status,
        "notes": ",".join(notes),
    }


def merge_conformer_properties(energy_data, site_data):
    merged_notes = []
    if energy_data.get("notes"):
        merged_notes.append(energy_data["notes"])
    if site_data.get("notes"):
        merged_notes.append(site_data["notes"])

    if energy_data.get("status") in ("OK", "VALID") and site_data["status"] != "OK":
        energy_data["status"] = site_data["status"]

    energy_data["notes"] = "; ".join(merged_notes)
    energy_data["missing_atom_charge"] = site_data["missing_atom_charge"]
    energy_data["bonded_atom_charge"] = site_data["bonded_atom_charge"]
    energy_data["bond_order"] = site_data["bond_order"]
    energy_data["bond_order_type"] = site_data["bond_order_type"]
    return energy_data


def augment_conformer_site_properties(conformer_data, parent_dir, species, atom_map):
    for item in conformer_data:
        conformer = item.get("conformer")
        if not conformer:
            continue
        site_data = get_site_properties(Path(parent_dir) / conformer, species, atom_map)
        merge_conformer_properties(item, site_data)
    return conformer_data


def report_missing_energy(conf_dir, species, out_file, energy_name):
    print_status(
        "FAILED_MISSING_ENERGY",
        "{0} {1}: arquivo {2}, energia ausente {3}".format(species, Path(conf_dir).name, out_file, energy_name),
    )


def collect_conformer_energies(conf_dir, species, atom_map=None, molecule_basecalc_dir=None):
    workdir = Path(conf_dir)
    if species == "acid":
        orca_file = "r2scan3c_acid.out"
        ohess_file = "o_acid.out"
        opt_file = "acid_cluster_opt.out"
    elif species == "base":
        orca_file = "r2scan3c_base.out"
        ohess_file = "o_base.out"
        opt_file = "base_cluster_opt.out"
    else:
        return {
            "E_ORCA": None,
            "E_GFN": None,
            "G_GFN": None,
            "status": "FAILED_MISSING_ENERGY",
            "notes": "unknown_species",
        }

    energies = {
        "E_ORCA": parse_orca_energy(workdir / orca_file),
        "E_GFN": parse_xtb_total_energy(workdir / opt_file),
        "G_GFN": parse_xtb_gibbs_energy(workdir / ohess_file),
    }

    missing = []
    if energies["E_ORCA"] is None:
        missing.append("E_ORCA")
        report_missing_energy(workdir, species, orca_file, "E_ORCA")
    if energies["E_GFN"] is None:
        missing.append("E_GFN")
        report_missing_energy(workdir, species, opt_file, "E_GFN")
    if energies["G_GFN"] is None:
        missing.append("G_GFN")
        report_missing_energy(workdir, species, ohess_file, "G_GFN")

    status = "OK" if not missing else "FAILED_MISSING_ENERGY"
    notes = "" if not missing else "missing " + ",".join(missing)

    data = {
        "E_ORCA": energies["E_ORCA"],
        "E_GFN": energies["E_GFN"],
        "G_GFN": energies["G_GFN"],
        "status": status,
        "notes": notes,
    }

    if atom_map is not None:
        site_data = get_site_properties(workdir, species, atom_map, molecule_basecalc_dir=molecule_basecalc_dir)
        data = merge_conformer_properties(data, site_data)

    return data


CONFORMER_RESULT_COLUMNS = [
    "conformer",
    "status",
    "E_ORCA",
    "E_GFN",
    "G_GFN",
    "missing_atom_charge",
    "bonded_atom_charge",
    "bond_order",
    "bond_order_type",
    "weight_ORCA",
    "weight_GFN",
    "weight_GFN_GIBBS",
    "notes",
]


def conformer_result_filename(species):
    if species == "acid":
        return "acid_conformer_results.csv"
    if species == "base":
        return "base_conformer_results.csv"
    return "{0}_conformer_results.csv".format(species)


def csv_value(value):
    if value is None or value == "":
        return "NA"
    return value


def normalize_conformer_status(row, species):
    status = row.get("status") or "FAILED_UNKNOWN"
    if status not in ("OK", "VALID"):
        return status

    required = ["E_ORCA", "E_GFN", "G_GFN", "bonded_atom_charge"]
    if species == "acid":
        required.extend(["missing_atom_charge", "bond_order", "bond_order_type"])

    for key in required:
        value = row.get(key)
        if value is None or value == "" or value == "NA":
            if key in ("E_ORCA", "E_GFN", "G_GFN"):
                return "FAILED_MISSING_ENERGY"
            return "FAILED_MISSING_CHARGE_OR_BOND_ORDER"

    return "VALID"


def write_conformer_results(species_dir, species, rows):
    out_file = Path(species_dir) / conformer_result_filename(species)
    with out_file.open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=CONFORMER_RESULT_COLUMNS)
        writer.writeheader()

        for row in rows:
            normalized = {}
            normalized_status = normalize_conformer_status(row, species)
            for column in CONFORMER_RESULT_COLUMNS:
                if column == "status":
                    normalized[column] = normalized_status
                elif column in ("weight_ORCA", "weight_GFN", "weight_GFN_GIBBS"):
                    normalized[column] = "NA"
                elif species == "base" and column in ("missing_atom_charge", "bond_order", "bond_order_type"):
                    normalized[column] = "NA"
                elif column == "notes" and not row.get("notes") and normalized_status != "VALID":
                    normalized[column] = "missing_required_fields_for_csv"
                else:
                    normalized[column] = csv_value(row.get(column))
            writer.writerow(normalized)


def collect_available_conformer_data(conf_dir, species, status, notes, atom_map=None):
    workdir = Path(conf_dir)
    if species == "acid":
        orca_file = "r2scan3c_acid.out"
        ohess_file = "o_acid.out"
        opt_file = "acid_cluster_opt.out"
    elif species == "base":
        orca_file = "r2scan3c_base.out"
        ohess_file = "o_base.out"
        opt_file = "base_cluster_opt.out"
    else:
        orca_file = ""
        ohess_file = ""
        opt_file = ""

    data = {
        "E_ORCA": parse_orca_energy(workdir / orca_file) if orca_file else None,
        "E_GFN": parse_xtb_total_energy(workdir / opt_file) if opt_file else None,
        "G_GFN": parse_xtb_gibbs_energy(workdir / ohess_file) if ohess_file else None,
        "status": status,
        "notes": notes,
    }

    if atom_map is not None:
        site_data = get_site_properties(workdir, species, atom_map)
        data = merge_conformer_properties(data, site_data)
        if status not in ("OK", "VALID"):
            data["status"] = status

    return data


def append_conformer_result(rows, conf_name, status, notes, conf_dir=None, species=None, atom_map=None):
    if conf_dir is not None and species is not None:
        row = collect_available_conformer_data(conf_dir, species, status, notes, atom_map=atom_map)
    else:
        row = {
            "E_ORCA": None,
            "E_GFN": None,
            "G_GFN": None,
            "status": status,
            "notes": notes,
        }
    row["conformer"] = conf_name
    rows.append(row)
    return row


RESULTS_HEADER = [
    "Molecule",
    "N acid conformers",
    "N base conformers",
    "Temperature (K)",
    "<ACID Energy>",
    "<BASE Energy>",
    "<ACID GFN>",
    "<BASE GFN>",
    "<ACID GFN GIBBS>",
    "<BASE GFN GIBBS>",
    "<ACIDcalc_missing_atom_charge>",
    "<ACIDcalc_bonded_atom_charge>",
    "<BASEcalc_bonded_atom_charge>",
    "<Delta_wbo>",
]

STATUS_HEADER = [
    "Molecule",
    "acid_valid_conformers",
    "base_valid_conformers",
    "acid_proton_transfer",
    "base_proton_transfer",
    "status",
    "notes",
]


def is_missing_value(value):
    return value is None or value == "" or value == "NA"


def parse_optional_float(value):
    if is_missing_value(value):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return value


def read_conformer_results(csv_path):
    path = Path(csv_path)
    if not path.exists() or not path.is_file():
        return None

    rows = []
    numeric_columns = {
        "E_ORCA",
        "E_GFN",
        "G_GFN",
        "missing_atom_charge",
        "bonded_atom_charge",
        "bond_order",
        "weight",
        "weight_ORCA",
        "weight_GFN",
        "weight_GFN_GIBBS",
    }

    try:
        with path.open("r", newline="") as arq:
            reader = csv.DictReader(arq)
            for row in reader:
                parsed = {}
                for key, value in row.items():
                    if key in numeric_columns:
                        parsed[key] = parse_optional_float(value)
                    elif is_missing_value(value):
                        parsed[key] = None
                    else:
                        parsed[key] = value
                rows.append(parsed)
    except OSError:
        return None

    return rows


def boltzmann_weights_from_values(values, temperature=298.15):
    valid_pairs = [(index, value) for index, value in enumerate(values) if isinstance(value, float)]
    weights = [None] * len(values)
    if not valid_pairs:
        return weights

    kB = 3.166811563e-6
    v_min = min(value for index, value in valid_pairs)
    factors = [math.exp(-(value - v_min) / (kB * temperature)) for index, value in valid_pairs]
    total = sum(factors)
    if total == 0:
        return weights

    for (index, value), factor in zip(valid_pairs, factors):
        weights[index] = factor / total
    return weights


def weighted_average(values, weights):
    total_weight = 0.0
    total_value = 0.0
    for value, weight in zip(values, weights):
        if not isinstance(value, float) or not isinstance(weight, float):
            continue
        total_value += value * weight
        total_weight += weight

    if total_weight == 0:
        return "NA"
    return total_value / total_weight


def ensemble_free_energy(energies, temperature=298.15):
    valid_energies = [energy for energy in energies if isinstance(energy, float)]
    if not valid_energies:
        return "NA"

    kB = 3.166811563e-6
    g_min = min(valid_energies)
    partition = sum(math.exp(-(energy - g_min) / (kB * temperature)) for energy in valid_energies)
    if partition <= 0:
        return "NA"
    return g_min - kB * temperature * math.log(partition)


def summarize_species(rows, temperature=298.15):
    valid_indices = [index for index, row in enumerate(rows) if row.get("status") == "VALID"]
    valid_rows = [rows[index] for index in valid_indices]

    empty_weights = [None] * len(rows)
    if not valid_rows:
        return {
            "n_valid": 0,
            "E_ORCA": "NA",
            "E_GFN": "NA",
            "G_GFN": "NA",
            "missing_atom_charge": "NA",
            "bonded_atom_charge": "NA",
            "bond_order": "NA",
            "weights_ORCA": empty_weights,
            "weights_GFN": empty_weights,
            "weights_GFN_GIBBS": empty_weights,
        }

    e_orca_values = [row.get("E_ORCA") for row in valid_rows]
    e_gfn_values = [row.get("E_GFN") for row in valid_rows]
    g_gfn_values = [row.get("G_GFN") for row in valid_rows]
    weights_orca = boltzmann_weights_from_values(e_orca_values, temperature=temperature)
    weights_gfn = boltzmann_weights_from_values(e_gfn_values, temperature=temperature)
    weights_gfn_gibbs = boltzmann_weights_from_values(g_gfn_values, temperature=temperature)

    full_weights_orca = [None] * len(rows)
    full_weights_gfn = [None] * len(rows)
    full_weights_gfn_gibbs = [None] * len(rows)
    for valid_index, weight_orca, weight_gfn, weight_gibbs in zip(valid_indices, weights_orca, weights_gfn, weights_gfn_gibbs):
        full_weights_orca[valid_index] = weight_orca
        full_weights_gfn[valid_index] = weight_gfn
        full_weights_gfn_gibbs[valid_index] = weight_gibbs

    return {
        "n_valid": len(valid_rows),
        "E_ORCA": weighted_average(e_orca_values, weights_orca),
        "E_GFN": weighted_average(e_gfn_values, weights_gfn),
        "G_GFN": weighted_average(g_gfn_values, weights_gfn_gibbs),
        "missing_atom_charge": weighted_average([row.get("missing_atom_charge") for row in valid_rows], weights_gfn_gibbs),
        "bonded_atom_charge": weighted_average([row.get("bonded_atom_charge") for row in valid_rows], weights_gfn_gibbs),
        # bond_order comes from ORCA. In the current outputs this is Mayer bond
        # order even though the final CSV keeps the <Delta_wbo> header for
        # compatibility, so its average uses ORCA-energy weights.
        "bond_order": weighted_average([row.get("bond_order") for row in valid_rows], weights_orca),
        "weights_ORCA": full_weights_orca,
        "weights_GFN": full_weights_gfn,
        "weights_GFN_GIBBS": full_weights_gfn_gibbs,
    }


def write_conformer_results_with_weights(csv_path, rows, weights_by_kind):
    path = Path(csv_path)
    fieldnames = list(CONFORMER_RESULT_COLUMNS)

    with path.open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=fieldnames)
        writer.writeheader()
        for index, row in enumerate(rows):
            out_row = {}
            for field in fieldnames:
                if field in ("weight_ORCA", "weight_GFN", "weight_GFN_GIBBS"):
                    weights = weights_by_kind.get(field, [])
                    if row.get("status") == "VALID" and index < len(weights) and weights[index] is not None:
                        out_row[field] = weights[index]
                    else:
                        out_row[field] = "NA"
                else:
                    out_row[field] = csv_value(row.get(field))
            writer.writerow(out_row)


PROTON_TRANSFER_STATUS = "FAILED_PROTON_TRANSFER"


def nearest_heavy_atom(atoms, h_index):
    best_index = None
    best_distance = None
    for index, atom in enumerate(atoms):
        if index == h_index or atom[0] == "H":
            continue
        distance = atom_distance(atoms[h_index], atom)
        if best_distance is None or distance < best_distance:
            best_index = index
            best_distance = distance
    return best_index, best_distance


def check_proton_transfer(cluster_xyz, reference_xyz):
    """Compara a quem cada H "pertence" no cluster otimizado e na referência.

    Referência: o soluto isolado (acid_isolated_opt.xyz ou base_isolated_opt.xyz),
    cujos átomos são os primeiros do cluster, na mesma ordem (o SOLVATOR e o
    CREST preservam a ordem). As águas vêm depois, em trios O, H, H.
    Cada H deve continuar mais perto do mesmo átomo pesado: o do soluto que o
    segurava na referência, ou o O da sua própria água. Qualquer mudança indica
    transferência de próton (soluto -> água, água -> soluto, ou tautomerização).

    Devolve (status, detalhe): status é "OK", "TRANSFER" ou "UNDETERMINED".
    """
    try:
        _, _, cluster_atoms = read_xyz(cluster_xyz)
        _, _, reference_atoms = read_xyz(reference_xyz)
    except (OSError, ValueError) as exc:
        return "UNDETERMINED", "cannot_read_xyz:{0}".format(exc)

    n_solute = len(reference_atoms)
    n_extra = len(cluster_atoms) - n_solute
    if n_extra < 0 or n_extra % 3 != 0:
        return "UNDETERMINED", "cluster_atom_count_not_solute_plus_waters"

    for index in range(n_solute):
        if cluster_atoms[index][0] != reference_atoms[index][0]:
            return "UNDETERMINED", "solute_atom_order_differs_at_{0}".format(index + 1)

    expected_owner = {}
    for index in range(n_solute):
        if reference_atoms[index][0] == "H":
            owner, _ = nearest_heavy_atom(reference_atoms, index)
            if owner is None:
                return "UNDETERMINED", "reference_h_without_heavy_atom"
            expected_owner[index] = owner

    for start in range(n_solute, len(cluster_atoms), 3):
        symbols = [cluster_atoms[start + k][0] for k in range(3)]
        if symbols != ["O", "H", "H"]:
            return "UNDETERMINED", "water_block_not_OHH_at_{0}".format(start + 1)
        expected_owner[start + 1] = start
        expected_owner[start + 2] = start

    moved = []
    for h_index, owner in sorted(expected_owner.items()):
        actual_owner, distance = nearest_heavy_atom(cluster_atoms, h_index)
        if actual_owner != owner:
            moved.append("H{0}:{1}{2}->{3}{4}({5:.2f}A)".format(
                h_index + 1,
                cluster_atoms[owner][0], owner + 1,
                cluster_atoms[actual_owner][0], actual_owner + 1,
                distance,
            ))

    if moved:
        return "TRANSFER", "proton_transfer " + " ".join(moved)
    return "OK", ""


def append_note(row, note):
    if not note:
        return
    current = row.get("notes")
    if current and current != "NA":
        if note in current:
            return
        row["notes"] = "{0}; {1}".format(current, note)
    else:
        row["notes"] = note


def species_layout(molecule_path, species):
    molecule_path = Path(molecule_path)
    if species == "acid":
        return molecule_path / "ACIDcalc", "acid_isolated_opt.xyz", "acid_cluster_opt.xyz"
    return molecule_path / "BASEcalc", "base_isolated_opt.xyz", "base_cluster_opt.xyz"


def recheck_conformer_rows(molecule_path, species, rows, atom_map, keep_proton_transfer=False):
    """Revalida, a partir dos arquivos já calculados, os confôrmeros do CSV.

    Não roda nenhum cálculo. (1) Relê a ordem de ligação H-X com o parser de
    Mayer corrigido; (2) verifica transferência de próton. Linhas marcadas
    antes como FAILED_PROTON_TRANSFER também são reavaliadas, para que a opção
    --keep-proton-transfer possa trazê-las de volta.
    Devolve o número de confôrmeros com transferência de próton.
    """
    species_dir, reference_name, cluster_name = species_layout(molecule_path, species)
    reference_xyz = species_dir / reference_name
    n_transfer = 0

    for row in rows:
        conformer = row.get("conformer")
        if not conformer:
            continue
        status = row.get("status")
        notes = row.get("notes") or ""
        conf_dir = species_dir / conformer

        recheck_bond = status in ("VALID", PROTON_TRANSFER_STATUS) or (
            status == "FAILED_MISSING_CHARGE_OR_BOND_ORDER" and notes.strip() == "missing_bond_order"
        )
        if not recheck_bond:
            continue

        if atom_map is not None:
            # Relê cargas e ordem de ligação dos arquivos já calculados, com o
            # atom_map atual (corrigido) e o parser de Mayer corrigido.
            site = get_site_properties(conf_dir, species, atom_map)
            row["bonded_atom_charge"] = site["bonded_atom_charge"]
            if species == "acid":
                row["missing_atom_charge"] = site["missing_atom_charge"]
                row["bond_order"] = site["bond_order"]
                row["bond_order_type"] = site["bond_order_type"]
            for note in (site.get("notes") or "").split(","):
                if note.startswith("mayer_below_threshold"):
                    append_note(row, note)
            if site["status"] == "OK" and status == "FAILED_MISSING_CHARGE_OR_BOND_ORDER":
                row["notes"] = ""
                status = "VALID"
            elif site["status"] != "OK" and status in ("VALID", PROTON_TRANSFER_STATUS):
                append_note(row, site.get("notes"))
                status = site["status"]

        if status == PROTON_TRANSFER_STATUS:
            status = "VALID"

        if status != "VALID":
            row["status"] = status
            continue

        if any(row.get(key) is None for key in ("E_ORCA", "E_GFN", "G_GFN")):
            row["status"] = "FAILED_MISSING_ENERGY"
            continue

        pt_status, pt_detail = check_proton_transfer(conf_dir / cluster_name, reference_xyz)
        if pt_status == "TRANSFER":
            n_transfer += 1
            append_note(row, pt_detail)
            row["status"] = "VALID" if keep_proton_transfer else PROTON_TRANSFER_STATUS
        else:
            if pt_status == "UNDETERMINED":
                append_note(row, "proton_transfer_check_skipped:" + pt_detail)
            row["status"] = "VALID"

    return n_transfer


def refresh_atom_map(basecalc_dir):
    """Recalcula atom_map.json a partir de acid_isolated_opt.xyz e
    deprotonated_selected.xyz com o método corrigido. Se mudar, guarda o
    antigo como atom_map_old.json (uma única vez) e devolve uma nota."""
    basecalc_dir = Path(basecalc_dir)
    acid_xyz = basecalc_dir / "acid_isolated_opt.xyz"
    base_xyz = basecalc_dir / "deprotonated_selected.xyz"
    map_path = basecalc_dir / "atom_map.json"
    if not acid_xyz.exists() or not base_xyz.exists():
        return ""
    try:
        new_map = detect_removed_hydrogen(acid_xyz, base_xyz)
    except (OSError, ValueError) as exc:
        return "atom_map_not_recomputed:{0}".format(exc)

    old_map = None
    if map_path.exists():
        try:
            with map_path.open("r") as arq:
                old_map = json.load(arq)
        except (OSError, json.JSONDecodeError):
            old_map = None

    keys = ("acid_h_index", "acid_bonded_atom_index", "base_bonded_atom_index")
    same_site = old_map is not None and all(str(old_map.get(k)) == str(new_map[k]) for k in keys)
    if same_site and old_map.get("mapping_method") == new_map.get("mapping_method"):
        return ""
    if same_site:
        # Mesmo sítio, só falta o campo mapping_method: regrava sem nota de correção.
        with map_path.open("w") as arq:
            json.dump(new_map, arq, indent=2)
            arq.write("\n")
        return ""

    backup = basecalc_dir / "atom_map_old.json"
    if map_path.exists() and not backup.exists():
        copy2(map_path, backup)
    with map_path.open("w") as arq:
        json.dump(new_map, arq, indent=2)
        arq.write("\n")

    if old_map is None:
        return "atom_map_created"
    return "atom_map_corrected H{0}-{1}{2} -> H{3}-{4}{5}".format(
        old_map.get("acid_h_index"), old_map.get("acid_bonded_atom_symbol"), old_map.get("acid_bonded_atom_index"),
        new_map["acid_h_index"], new_map["acid_bonded_atom_symbol"], new_map["acid_bonded_atom_index"],
    )


def summarize_molecule(molecule_dir, temperature=298.15, keep_proton_transfer=False):
    molecule_path = Path(molecule_dir)
    acid_csv = molecule_path / "ACIDcalc" / "acid_conformer_results.csv"
    base_csv = molecule_path / "BASEcalc" / "base_conformer_results.csv"

    result_row = {key: "NA" for key in RESULTS_HEADER}
    result_row["Molecule"] = molecule_path.name
    result_row["N acid conformers"] = 0
    result_row["N base conformers"] = 0
    result_row["Temperature (K)"] = temperature

    status_row = {
        "Molecule": molecule_path.name,
        "acid_valid_conformers": 0,
        "base_valid_conformers": 0,
        "acid_proton_transfer": 0,
        "base_proton_transfer": 0,
        "status": "VALID",
        "notes": "",
    }

    acid_rows = read_conformer_results(acid_csv)
    base_rows = read_conformer_results(base_csv)
    missing = []
    if acid_rows is None:
        missing.append("acid_conformer_results.csv")
    if base_rows is None:
        missing.append("base_conformer_results.csv")
    if missing:
        status_row["status"] = "FAILED_MISSING_CONFORMER_CSV"
        status_row["notes"] = ";".join(missing)
        return result_row, status_row

    remap_note = refresh_atom_map(molecule_path / "BASEcalc")
    if remap_note:
        status_row["notes"] = remap_note
    atom_map = load_atom_map(molecule_path / "BASEcalc")
    status_row["acid_proton_transfer"] = recheck_conformer_rows(
        molecule_path, "acid", acid_rows, atom_map, keep_proton_transfer=keep_proton_transfer
    )
    status_row["base_proton_transfer"] = recheck_conformer_rows(
        molecule_path, "base", base_rows, atom_map, keep_proton_transfer=keep_proton_transfer
    )

    acid_summary = summarize_species(acid_rows, temperature=temperature)
    base_summary = summarize_species(base_rows, temperature=temperature)
    write_conformer_results_with_weights(acid_csv, acid_rows, {
        "weight_ORCA": acid_summary["weights_ORCA"],
        "weight_GFN": acid_summary["weights_GFN"],
        "weight_GFN_GIBBS": acid_summary["weights_GFN_GIBBS"],
    })
    write_conformer_results_with_weights(base_csv, base_rows, {
        "weight_ORCA": base_summary["weights_ORCA"],
        "weight_GFN": base_summary["weights_GFN"],
        "weight_GFN_GIBBS": base_summary["weights_GFN_GIBBS"],
    })

    acid_valid = acid_summary["n_valid"]
    base_valid = base_summary["n_valid"]
    status_row["acid_valid_conformers"] = acid_valid
    status_row["base_valid_conformers"] = base_valid

    if acid_valid == 0 and base_valid == 0:
        status_row["status"] = "FAILED_NO_VALID_CONFORMERS"
        status_row["notes"] = "; ".join(x for x in (status_row["notes"], "no valid acid or base conformers") if x)
    elif acid_valid == 0:
        status_row["status"] = "FAILED_NO_VALID_ACID_CONFORMERS"
        status_row["notes"] = "; ".join(x for x in (status_row["notes"], "no valid acid conformers") if x)
    elif base_valid == 0:
        status_row["status"] = "FAILED_NO_VALID_BASE_CONFORMERS"
        status_row["notes"] = "; ".join(x for x in (status_row["notes"], "no valid base conformers") if x)

    result_row["N acid conformers"] = acid_valid
    result_row["N base conformers"] = base_valid
    result_row["<ACID Energy>"] = acid_summary["E_ORCA"]
    result_row["<BASE Energy>"] = base_summary["E_ORCA"]
    result_row["<ACID GFN>"] = acid_summary["E_GFN"]
    result_row["<BASE GFN>"] = base_summary["E_GFN"]
    result_row["<ACID GFN GIBBS>"] = acid_summary["G_GFN"]
    result_row["<BASE GFN GIBBS>"] = base_summary["G_GFN"]
    result_row["<ACIDcalc_missing_atom_charge>"] = acid_summary["missing_atom_charge"]
    result_row["<ACIDcalc_bonded_atom_charge>"] = acid_summary["bonded_atom_charge"]
    result_row["<BASEcalc_bonded_atom_charge>"] = base_summary["bonded_atom_charge"]
    # The final <Delta_wbo> column is populated with the bond order available
    # from ORCA for the acid H-X bond. In the current ORCA output this is Mayer
    # bond order, kept under this header for compatibility with downstream use.
    result_row["<Delta_wbo>"] = acid_summary["bond_order"]

    return result_row, status_row


def molecule_name_from_only(only):
    if not only:
        return None
    return Path(only).stem if only.endswith(".xyz") else only


def xyz_matches_only(xyz_file, only):
    molecule_name = molecule_name_from_only(only)
    if molecule_name is None:
        return True
    return xyz_file.name == only or xyz_file.stem == molecule_name


def discover_molecule_dirs(home, only=None):
    only_name = molecule_name_from_only(only)
    molecule_dirs = []
    for path in Path(home).iterdir():
        if not path.is_dir():
            continue
        if only_name is not None and path.name != only_name:
            continue
        if (path / "ACIDcalc").is_dir() or (path / "BASEcalc").is_dir():
            molecule_dirs.append(path)
    return sorted(molecule_dirs)


def read_csv_rows(path):
    path = Path(path)
    if not path.exists() or not path.is_file():
        return []
    try:
        with path.open("r", newline="") as arq:
            return list(csv.DictReader(arq))
    except OSError:
        return []


def merge_summary_rows(existing_rows, new_rows, fieldnames):
    """Substitui só as moléculas recalculadas e mantém as outras linhas."""
    merged = {}
    for row in existing_rows:
        name = row.get("Molecule")
        if name:
            merged[name] = {key: row.get(key, "NA") for key in fieldnames}
    for row in new_rows:
        merged[row["Molecule"]] = row
    return [merged[name] for name in sorted(merged)]


def write_final_summaries(home, temperature=298.15, only=None, keep_proton_transfer=False):
    home = Path(home)
    result_rows = []
    status_rows = []
    for molecule_dir in discover_molecule_dirs(home, only=only):
        result_row, status_row = summarize_molecule(
            molecule_dir, temperature=temperature, keep_proton_transfer=keep_proton_transfer
        )
        result_rows.append(result_row)
        status_rows.append(status_row)

    results_csv = home / "all_dissociation_results.csv"
    status_csv = home / "all_dissociation_status.csv"
    if only:
        # Com --only, as outras moléculas do resumo global são preservadas.
        result_rows = merge_summary_rows(read_csv_rows(results_csv), result_rows, RESULTS_HEADER)
        status_rows = merge_summary_rows(read_csv_rows(status_csv), status_rows, STATUS_HEADER)

    with results_csv.open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=RESULTS_HEADER)
        writer.writeheader()
        writer.writerows(result_rows)

    with status_csv.open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=STATUS_HEADER)
        writer.writeheader()
        writer.writerows(status_rows)


def safe_clean_generated_folder(home, folder_name):
    home = Path(home).resolve()
    if folder_name is None or folder_name in ("", ".", ".."):
        print_status("FAILED_UNKNOWN", "nome inválido para --clean")
        return False

    folder_path = Path(folder_name)
    if folder_path.is_absolute() or folder_path.name != folder_name:
        print_status("FAILED_UNKNOWN", "--clean aceita apenas nome simples de pasta dentro do diretório atual")
        return False

    target = (home / folder_name).resolve()
    if target.parent != home:
        print_status("FAILED_UNKNOWN", "--clean recusou caminho fora do diretório atual")
        return False
    if not target.exists():
        print_status("FAILED_UNKNOWN", "pasta não existe para --clean: {0}".format(folder_name))
        return False
    if not target.is_dir():
        print_status("FAILED_UNKNOWN", "--clean só remove pastas geradas pelo script")
        return False

    rmtree(target)
    print_status("OK", "pasta removida: {0}".format(folder_name))
    return True


def run_command(cmd, outfile, cwd=None, check_files=None):
    workdir = Path(cwd) if cwd is not None else Path.cwd()
    outpath = Path(outfile)
    if not outpath.is_absolute():
        outpath = workdir / outpath

    try:
        with outpath.open("w") as out:
            result = subprocess.run(
                cmd,
                cwd=str(workdir),
                stdout=out,
                stderr=subprocess.STDOUT,
                text=True,
            )
    except OSError as exc:
        with outpath.open("a") as out:
            out.write("\nCOMMAND_FAILED: {0}\n".format(exc))
        return False

    if result.returncode != 0:
        return False

    if check_files:
        for expected in check_files:
            expected_path = Path(expected)
            if not expected_path.is_absolute():
                expected_path = workdir / expected_path
            if not expected_path.exists():
                return False

    return True


def print_status(status, message):
    print("{0}: {1}".format(status, message))


def validate_xyz_or_report(path, status, message):
    result = validate_xyz_file(path)
    if result.valid:
        print_status("OK", "{0}: XYZ válido".format(message))
        return True

    print_status(status, "{0}: {1}".format(message, result.reason))
    return False


def OrcaInputs(nome, endLine, MaxC, procs, solvAsw, solv, cwd=None):
    workdir = Path(cwd) if cwd is not None else Path.cwd()
    with (workdir / (nome + ".inp")).open("w") as arq:
        arq.write("! r2scan-3c\n! DEFGRID2\n! normalSCF\n! smallprint printgap noloewdin\n! NoSOSCF\n\n{0}MaxCore {1}\n\n{0}output\n    print[P_BondOrder_M] 1\n    print[P_Mayer] 1\n    print[P_basis] 2\nend\n\n{0}pal\n    nprocs {2}\nend\n\n{0}cpcm\n    smd {3}\n    smdsolvent \"{4}\"\nend\n\n{5}\n".format("%", MaxC, procs, solvAsw, solv, endLine))
    return True


def OrcaSolvatorInput(nome, charge, mult, nsolv, geomfile, procs, cwd=None):
    workdir = Path(cwd) if cwd is not None else Path.cwd()
    with (workdir / (nome + ".inp")).open("w") as arq:
        arq.write("! XTB2 ALPB(WATER)\n\n{0}pal\n    nprocs {1}\nend\n\n{0}solvator\n    NSOLV {2}\nend\n\n* xyzfile {3} {4} {5}\n".format("%", procs, nsolv, charge, mult, geomfile))
    return True


def resolve_orca_path(option=None):
    """Caminho do ORCA: --orca ou, na falta dele, a variável ORCA_PATH.

    Não se procura "orca" no PATH porque em muitos Linux esse nome é o leitor
    de tela do GNOME, e porque o ORCA em paralelo exige o caminho completo.
    """
    value = option or os.environ.get("ORCA_PATH")
    if not value:
        raise SystemExit("informe o ORCA com --orca /caminho/completo/do/orca ou com a variável ORCA_PATH")
    path = Path(os.path.abspath(os.path.expanduser(value)))
    if not path.is_file() or not os.access(str(path), os.X_OK):
        raise SystemExit("o ORCA não foi encontrado ou não é executável: {0}".format(path))
    return str(path)


def runOrca(nome, pathOrca, cwd=None, check_files=None):
    return run_command([pathOrca, nome + ".inp"], nome + ".out", cwd=cwd, check_files=check_files)


def getChargeMultFromName(file):
    if file.endswith("+.xyz"):
        charge_acid = 1
        mult_acid = 1
        charge_base = 0
        mult_base = 1

    elif file.endswith("-.xyz"):
        charge_acid = -1
        mult_acid = 1
        charge_base = -2
        mult_base = 1

    else:
        charge_acid = 0
        mult_acid = 1
        charge_base = -1
        mult_base = 1

    return charge_acid, mult_acid, charge_base, mult_base


def splitXYZEnsemble(ensemble, prefix, nmax=None, cwd=None):
    workdir = Path(cwd) if cwd is not None else Path.cwd()
    ensemble_path = workdir / ensemble
    with ensemble_path.open("r") as arq:
        lines = arq.readlines()

    files = []
    i = 0
    nconf = 0

    while i < len(lines) and (nmax is None or nconf < nmax):
        try:
            nat = int(lines[i].split()[0])
        except (IndexError, ValueError):
            print_status("FAILED_CREST", "cabeçalho inválido em {0}".format(ensemble))
            return []

        if i + nat + 2 > len(lines):
            print_status("FAILED_CREST", "conformer truncado em {0}".format(ensemble))
            return []

        block = lines[i:i + nat + 2]

        nconf = nconf + 1
        name = "{0}_{1:02d}.xyz".format(prefix, nconf)

        with (workdir / name).open("w") as out:
            out.writelines(block)

        files.append(name)
        i = i + nat + 2

    if len(files) == 0:
        print_status("FAILED_CREST", "nenhum conformer foi lido de {0}".format(ensemble))
        return []

    return files


def runAcidIsolated(file, charge_acid, mult_acid, NSOLV, pathOrca, procs, cwd):
    workdir = Path(cwd)

    print_status("RUNNING", "ácido isolado: xtb opt")
    ok = run_command(["xtb", file, "--opt", "--alpb", "water", "--chrg", str(charge_acid)], "acid_opt1.out", cwd=workdir, check_files=["xtbopt.xyz"])
    if not ok:
        print_status("FAILED_XTB_OPT", "ácido isolado: xtb opt")
        return False
    print_status("OK", "ácido isolado: xtb opt")

    print_status("RUNNING", "ácido isolado: xtb opt tight")
    ok = run_command(["xtb", "xtbopt.xyz", "--opt", "tight", "--alpb", "water", "--chrg", str(charge_acid)], "acid_opt2.out", cwd=workdir, check_files=["xtbopt.xyz"])
    if not ok:
        print_status("FAILED_XTB_OPT", "ácido isolado: xtb opt tight")
        return False
    print_status("OK", "ácido isolado: xtb opt tight")

    copy2(workdir / "xtbopt.xyz", workdir / "acid_isolated_opt.xyz")
    if not validate_xyz_or_report(workdir / "acid_isolated_opt.xyz", "FAILED_INVALID_XYZ", "ácido isolado: acid_isolated_opt.xyz"):
        return False

    print_status("RUNNING", "ácido isolado: xtb ohess")
    ok = run_command(["xtb", "acid_isolated_opt.xyz", "--ohess", "--alpb", "water", "--chrg", str(charge_acid)], "acid_isolated_ohess.out", cwd=workdir)
    if not ok:
        print_status("FAILED_XTB_OPT", "ácido isolado: xtb ohess")
        return False
    print_status("OK", "ácido isolado: xtb ohess")

    OrcaSolvatorInput("acid_solvator", charge_acid, mult_acid, NSOLV, "acid_isolated_opt.xyz", procs, cwd=workdir)
    print_status("RUNNING", "ácido isolado: ORCA SOLVATOR")
    ok = runOrca("acid_solvator", pathOrca, cwd=workdir, check_files=["acid_solvator.solvator.xyz"])
    if not ok:
        print_status("FAILED_ORCA", "ácido isolado: ORCA SOLVATOR")
        return False
    if not validate_xyz_or_report(workdir / "acid_solvator.solvator.xyz", "FAILED_INVALID_XYZ", "ácido isolado: acid_solvator.solvator.xyz"):
        return False
    print_status("OK", "ácido isolado: ORCA SOLVATOR")

    return True


def runAcidClusterConformers(charge_acid, mult_acid, MaxC, procs, pathOrca, NCONF, cwd):
    workdir = Path(cwd)
    conformer_energies = []
    crest_conformers = workdir / "crest_conformers.xyz"
    if crest_conformers.exists():
        crest_conformers.unlink()

    print_status("RUNNING", "cluster ácido: CREST NCI")
    ok = run_command(
        ["crest", "acid_solvator.solvator.xyz", "--gfn2", "--alpb", "water", "--chrg", str(charge_acid), "--nci", "--ewin", "3.0", "--noreftopo"],
        "acid_crest.out",
        cwd=workdir,
        check_files=["crest_conformers.xyz"],
    )
    if not ok:
        print_status("FAILED_CREST", "cluster ácido: CREST NCI")
        write_conformer_results(workdir, "acid", conformer_energies)
        return conformer_energies
    print_status("OK", "cluster ácido: CREST NCI")

    conformers = splitXYZEnsemble("crest_conformers.xyz", "acid_conf", NCONF, cwd=workdir)
    if not conformers:
        write_conformer_results(workdir, "acid", conformer_energies)
        return conformer_energies

    for conf in conformers:
        conf_path = Path(conf)
        conf_name = conf_path.stem
        conf_dir = workdir / conf_name

        conf_dir.mkdir(exist_ok=True)
        copy2(workdir / conf, conf_dir / conf)

        print_status("RUNNING", "cluster ácido {0}: xtb opt tight".format(conf_name))
        ok = run_command(["xtb", conf, "--opt", "tight", "--alpb", "water", "--chrg", str(charge_acid)], "acid_cluster_opt.out", cwd=conf_dir, check_files=["xtbopt.xyz"])
        if not ok:
            print_status("FAILED_XTB_OPT", "cluster ácido {0}: xtb opt tight".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_XTB_OPT", "xtb_opt_tight_failed", conf_dir=conf_dir, species="acid")
            continue
        print_status("OK", "cluster ácido {0}: xtb opt tight".format(conf_name))

        copy2(conf_dir / "xtbopt.xyz", conf_dir / "acid_cluster_opt.xyz")
        if not validate_xyz_or_report(conf_dir / "acid_cluster_opt.xyz", "FAILED_INVALID_XYZ", "cluster ácido {0}: acid_cluster_opt.xyz".format(conf_name)):
            append_conformer_result(conformer_energies, conf_name, "FAILED_INVALID_XYZ", "acid_cluster_opt_invalid", conf_dir=conf_dir, species="acid")
            continue

        print_status("RUNNING", "cluster ácido {0}: xtb ohess".format(conf_name))
        ok = run_command(["xtb", "acid_cluster_opt.xyz", "--ohess", "--alpb", "water", "--chrg", str(charge_acid)], "o_acid.out", cwd=conf_dir)
        if not ok:
            print_status("FAILED_XTB_OPT", "cluster ácido {0}: xtb ohess".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_XTB_HESS", "xtb_ohess_failed", conf_dir=conf_dir, species="acid")
            continue
        print_status("OK", "cluster ácido {0}: xtb ohess".format(conf_name))

        OrcaInputs("r2scan3c_acid", "* xyzfile {0} {1} acid_cluster_opt.xyz".format(charge_acid, mult_acid), MaxC, procs, "true", "WATER", cwd=conf_dir)
        print_status("RUNNING", "cluster ácido {0}: ORCA single-point".format(conf_name))
        ok = runOrca("r2scan3c_acid", pathOrca, cwd=conf_dir)
        if not ok:
            print_status("FAILED_ORCA", "cluster ácido {0}: ORCA single-point".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_ORCA", "orca_single_point_failed", conf_dir=conf_dir, species="acid")
            continue
        print_status("OK", "cluster ácido {0}: ORCA single-point".format(conf_name))

        energies = collect_conformer_energies(conf_dir, "acid")
        energies["conformer"] = conf_name
        conformer_energies.append(energies)

    write_conformer_results(workdir, "acid", conformer_energies)
    return conformer_energies


def runBaseIsolated(charge_acid, charge_base, mult_base, NSOLV, pathOrca, procs, cwd):
    workdir = Path(cwd)
    for stale_file in [
        workdir / "deprotonated.xyz",
        workdir / "deprotonated_selected.xyz",
        workdir / "atom_map.json",
        workdir / "deprotonation_selection.csv",
    ]:
        if stale_file.exists():
            stale_file.unlink()

    print_status("RUNNING", "base isolada: CREST --deprotonate")
    ok = run_command(["crest", "acid_isolated_opt.xyz", "--alpb", "water", "--chrg", str(charge_acid), "--deprotonate"], "deprotonate.out", cwd=workdir, check_files=["deprotonated.xyz"])
    if not ok:
        print_status("FAILED_CREST", "base isolada: CREST --deprotonate")
        return False
    print_status("OK", "base isolada: CREST --deprotonate")

    print_status("RUNNING", "base isolada: seleção da estrutura desprotonada")
    ok = select_deprotonated_structure(workdir / "deprotonated.xyz", workdir / "acid_isolated_opt.xyz", workdir)
    if not ok:
        print_status("FAILED_DEPROTONATION_SELECTION", "base isolada: nenhum candidato desprotonado compatível")
        return False
    if not validate_xyz_or_report(workdir / "deprotonated_selected.xyz", "FAILED_INVALID_XYZ", "base isolada: deprotonated_selected.xyz"):
        return False
    print_status("OK", "base isolada: seleção da estrutura desprotonada")

    print_status("RUNNING", "base isolada: xtb opt")
    ok = run_command(["xtb", "deprotonated_selected.xyz", "--opt", "--alpb", "water", "--chrg", str(charge_base)], "base_opt1.out", cwd=workdir, check_files=["xtbopt.xyz"])
    if not ok:
        print_status("FAILED_XTB_OPT", "base isolada: xtb opt")
        return False
    print_status("OK", "base isolada: xtb opt")

    print_status("RUNNING", "base isolada: xtb opt tight")
    ok = run_command(["xtb", "xtbopt.xyz", "--opt", "tight", "--alpb", "water", "--chrg", str(charge_base)], "base_opt2.out", cwd=workdir, check_files=["xtbopt.xyz"])
    if not ok:
        print_status("FAILED_XTB_OPT", "base isolada: xtb opt tight")
        return False
    print_status("OK", "base isolada: xtb opt tight")

    copy2(workdir / "xtbopt.xyz", workdir / "base_isolated_opt.xyz")
    if not validate_xyz_or_report(workdir / "base_isolated_opt.xyz", "FAILED_INVALID_XYZ", "base isolada: base_isolated_opt.xyz"):
        return False

    print_status("RUNNING", "base isolada: xtb ohess")
    ok = run_command(["xtb", "base_isolated_opt.xyz", "--ohess", "--alpb", "water", "--chrg", str(charge_base)], "base_isolated_ohess.out", cwd=workdir)
    if not ok:
        print_status("FAILED_XTB_OPT", "base isolada: xtb ohess")
        return False
    print_status("OK", "base isolada: xtb ohess")

    OrcaSolvatorInput("base_solvator", charge_base, mult_base, NSOLV, "base_isolated_opt.xyz", procs, cwd=workdir)
    print_status("RUNNING", "base isolada: ORCA SOLVATOR")
    ok = runOrca("base_solvator", pathOrca, cwd=workdir, check_files=["base_solvator.solvator.xyz"])
    if not ok:
        print_status("FAILED_ORCA", "base isolada: ORCA SOLVATOR")
        return False
    if not validate_xyz_or_report(workdir / "base_solvator.solvator.xyz", "FAILED_INVALID_XYZ", "base isolada: base_solvator.solvator.xyz"):
        return False
    print_status("OK", "base isolada: ORCA SOLVATOR")

    return True


def runBaseClusterConformers(charge_base, mult_base, MaxC, procs, pathOrca, NCONF, cwd, atom_map=None):
    workdir = Path(cwd)
    conformer_energies = []
    crest_conformers = workdir / "crest_conformers.xyz"
    if crest_conformers.exists():
        crest_conformers.unlink()

    print_status("RUNNING", "cluster base: CREST NCI")
    ok = run_command(
        ["crest", "base_solvator.solvator.xyz", "--gfn2", "--alpb", "water", "--chrg", str(charge_base), "--nci", "--ewin", "3.0", "--noreftopo"],
        "base_crest.out",
        cwd=workdir,
        check_files=["crest_conformers.xyz"],
    )
    if not ok:
        print_status("FAILED_CREST", "cluster base: CREST NCI")
        write_conformer_results(workdir, "base", conformer_energies)
        return conformer_energies
    print_status("OK", "cluster base: CREST NCI")

    conformers = splitXYZEnsemble("crest_conformers.xyz", "base_conf", NCONF, cwd=workdir)
    if not conformers:
        write_conformer_results(workdir, "base", conformer_energies)
        return conformer_energies

    for conf in conformers:
        conf_path = Path(conf)
        conf_name = conf_path.stem
        conf_dir = workdir / conf_name

        conf_dir.mkdir(exist_ok=True)
        copy2(workdir / conf, conf_dir / conf)

        print_status("RUNNING", "cluster base {0}: xtb opt tight".format(conf_name))
        ok = run_command(["xtb", conf, "--opt", "tight", "--alpb", "water", "--chrg", str(charge_base)], "base_cluster_opt.out", cwd=conf_dir, check_files=["xtbopt.xyz"])
        if not ok:
            print_status("FAILED_XTB_OPT", "cluster base {0}: xtb opt tight".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_XTB_OPT", "xtb_opt_tight_failed", conf_dir=conf_dir, species="base", atom_map=atom_map)
            continue
        print_status("OK", "cluster base {0}: xtb opt tight".format(conf_name))

        copy2(conf_dir / "xtbopt.xyz", conf_dir / "base_cluster_opt.xyz")
        if not validate_xyz_or_report(conf_dir / "base_cluster_opt.xyz", "FAILED_INVALID_XYZ", "cluster base {0}: base_cluster_opt.xyz".format(conf_name)):
            append_conformer_result(conformer_energies, conf_name, "FAILED_INVALID_XYZ", "base_cluster_opt_invalid", conf_dir=conf_dir, species="base", atom_map=atom_map)
            continue

        print_status("RUNNING", "cluster base {0}: xtb ohess".format(conf_name))
        ok = run_command(["xtb", "base_cluster_opt.xyz", "--ohess", "--alpb", "water", "--chrg", str(charge_base)], "o_base.out", cwd=conf_dir)
        if not ok:
            print_status("FAILED_XTB_OPT", "cluster base {0}: xtb ohess".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_XTB_HESS", "xtb_ohess_failed", conf_dir=conf_dir, species="base", atom_map=atom_map)
            continue
        print_status("OK", "cluster base {0}: xtb ohess".format(conf_name))

        OrcaInputs("r2scan3c_base", "* xyzfile {0} {1} base_cluster_opt.xyz".format(charge_base, mult_base), MaxC, procs, "true", "WATER", cwd=conf_dir)
        print_status("RUNNING", "cluster base {0}: ORCA single-point".format(conf_name))
        ok = runOrca("r2scan3c_base", pathOrca, cwd=conf_dir)
        if not ok:
            print_status("FAILED_ORCA", "cluster base {0}: ORCA single-point".format(conf_name))
            append_conformer_result(conformer_energies, conf_name, "FAILED_ORCA", "orca_single_point_failed", conf_dir=conf_dir, species="base", atom_map=atom_map)
            continue
        print_status("OK", "cluster base {0}: ORCA single-point".format(conf_name))

        energies = collect_conformer_energies(conf_dir, "base", atom_map=atom_map, molecule_basecalc_dir=workdir)
        energies["conformer"] = conf_name
        conformer_energies.append(energies)

    write_conformer_results(workdir, "base", conformer_energies)
    return conformer_energies


def run_pipeline(home, NSOLV, pathOrca, only=None, nconf=None, temperature=298.15, keep_proton_transfer=False):
    home = Path(home)
    NCONF = nconf
    procs = 6
    MaxC = 2200

    for xyz_file in home.iterdir():
        if not xyz_file.is_file() or xyz_file.suffix != ".xyz":
            continue
        if not xyz_matches_only(xyz_file, only):
            continue

        file = xyz_file.name
        xyz = xyz_file.stem

        if not validate_xyz_or_report(xyz_file, "FAILED_INVALID_XYZ", "molécula {0}".format(xyz)):
            continue

        charge_acid, mult_acid, charge_base, mult_base = getChargeMultFromName(file)

        molecule_dir = home / xyz
        acid_dir = molecule_dir / "ACIDcalc"
        base_dir = molecule_dir / "BASEcalc"

        molecule_dir.mkdir(exist_ok=True)
        acid_dir.mkdir(exist_ok=True)
        base_dir.mkdir(exist_ok=True)

        copy2(xyz_file, molecule_dir / file)
        copy2(xyz_file, acid_dir / file)

        print_status("RUNNING", "molécula {0}: protocolo ácido".format(xyz))
        ok = runAcidIsolated(file, charge_acid, mult_acid, NSOLV, pathOrca, procs, acid_dir)
        if not ok:
            print_status("FAILED_ORCA", "cluster do ácido não foi gerado para {0}".format(xyz))
            continue

        acid_conformer_energies = runAcidClusterConformers(charge_acid, mult_acid, MaxC, procs, pathOrca, NCONF, acid_dir)

        acid_opt = acid_dir / "acid_isolated_opt.xyz"
        if not acid_opt.exists():
            print_status("FAILED_XTB_OPT", "geometria do ácido isolado ausente para {0}".format(xyz))
            continue
        copy2(acid_opt, base_dir / "acid_isolated_opt.xyz")

        print_status("RUNNING", "molécula {0}: protocolo base".format(xyz))
        ok = runBaseIsolated(charge_acid, charge_base, mult_base, NSOLV, pathOrca, procs, base_dir)
        if not ok:
            print_status("FAILED_BASE_PROTOCOL", "desprotonação ou preparação da base falhou para {0}".format(xyz))
            continue

        atom_map = load_atom_map(base_dir)
        if atom_map is None:
            print_status("FAILED_MISSING_CHARGE_OR_BOND_ORDER", "atom_map.json ausente ou inválido para {0}".format(xyz))
        else:
            acid_conformer_energies = augment_conformer_site_properties(acid_conformer_energies, acid_dir, "acid", atom_map)
            write_conformer_results(acid_dir, "acid", acid_conformer_energies)

        base_conformer_energies = runBaseClusterConformers(charge_base, mult_base, MaxC, procs, pathOrca, NCONF, base_dir, atom_map=atom_map)

    write_final_summaries(home, temperature=temperature, only=only, keep_proton_transfer=keep_proton_transfer)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--nsolv",
        type=int,
        help="número de moléculas de água explícitas (0, 1, 2, ...); obrigatório para calcular",
    )
    parser.add_argument(
        "--orca",
        help="caminho completo do executável do ORCA (padrão: variável de ambiente ORCA_PATH)",
    )
    parser.add_argument(
        "--only",
        help="process only one input XYZ file, for example phenol.xyz",
    )
    parser.add_argument(
        "--nconf",
        type=int,
        help="limit the number of conformers processed per species",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=298.15,
        help="temperature in K used for Boltzmann weights and ensemble free energies",
    )
    parser.add_argument(
        "--summary-only",
        action="store_true",
        help="rebuild conformer weights and final summary CSVs without running xTB, CREST, ORCA or SOLVATOR",
    )
    parser.add_argument(
        "--keep-proton-transfer",
        action="store_true",
        help="manter nas médias os confôrmeros em que o próton migrou entre soluto e água (por padrão eles são excluídos e marcados FAILED_PROTON_TRANSFER)",
    )
    parser.add_argument(
        "--clean",
        help="remove a generated molecule folder in the current directory, for example phenol",
    )
    args = parser.parse_args()

    if args.nconf is not None and args.nconf < 1:
        raise SystemExit("--nconf must be a positive integer")
    if args.temperature <= 0:
        raise SystemExit("--temperature must be positive")

    home = Path.cwd()
    if args.clean:
        if not safe_clean_generated_folder(home, args.clean):
            raise SystemExit(1)
        return

    if args.summary_only:
        write_final_summaries(home, temperature=args.temperature, only=args.only, keep_proton_transfer=args.keep_proton_transfer)
        return

    if args.nsolv is None or args.nsolv < 0:
        raise SystemExit("informe o número de águas, por exemplo --nsolv 1")
    path_orca = resolve_orca_path(args.orca)
    run_pipeline(home, args.nsolv, path_orca, only=args.only, nconf=args.nconf, temperature=args.temperature, keep_proton_transfer=args.keep_proton_transfer)


if __name__ == "__main__":
    main()
