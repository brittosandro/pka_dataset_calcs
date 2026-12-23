#!/usr/bin/env python3
"""Fluxo B: recalcula, com o próton restrito, as espécies que transferiram
próton entre soluto e água no fluxo A.

Uso (S é a pasta da série calculada no fluxo A, por exemplo series/1agua; B é
uma pasta nova, por exemplo series/1agua_B; o ORCA vem de --orca ou ORCA_PATH):

    # só prepara pastas e arquivos de restrição e mostra os comandos
    python3 calc_Ener_Micro_nConf_B.py --source $S --dest $B --dry-run

    # roda de verdade (CREST, xtb e ORCA)
    python3 calc_Ener_Micro_nConf_B.py --source $S --dest $B

    # só refaz os resumos a partir do que já foi calculado em --dest
    python3 calc_Ener_Micro_nConf_B.py --source $S --dest $B --summary-only

O que o script faz
------------------
1. Lê <source>/all_dissociation_status.csv e escolhe as espécies com
   acid_proton_transfer > 0 ou base_proton_transfer > 0 (ou as indicadas em
   --only / --species).
2. Para cada espécie, copia de <source> a estrutura isolada otimizada, o
   cluster do SOLVATOR e o atom_map.json. Nada em <source> é alterado.
3. Escreve constrain.inp (formato xcontrol do xtb):
     - ácido: distância H-X do sítio ácido fixada no valor do ácido isolado,
       e também a dos outros H do mesmo átomo X e de todo H ligado a
       heteroátomo (N, O, S, P, halogênios), para a água não pegar um H
       equivalente (bzh+, ch3cooh2+);
     - base: as duas ligações O-H de cada água fixadas em 0,9625 Å (água
       isolada em GFN2/ALPB; ajustável com --water-oh), para a água não ceder
       o próton à base. Não se usa o valor do cluster do SOLVATOR, porque nele
       o H da água às vezes já está a caminho da base.
   O ácido usa o atom_map.json corrigido (método por ordem/topologia); se o
   arquivo for do método antigo, o script recusa e pede --summary-only no A.
   Também escreve crest_start_restrained.xyz: o cluster do SOLVATOR com os H
   restritos já movidos para a distância-alvo, para o CREST não acusar
   "mudança de topologia" na otimização inicial (caso do nh3).
4. CREST --nci --cinp constrain.inp (sem --noreftopo) a partir de
   crest_start_restrained.xyz, depois, para cada confôrmero, xtb --opt tight e
   xtb --ohess com --input constrain.inp e o mesmo single-point
   r2SCAN-3c/SMD do fluxo A. Se o --ohess achar frequência imaginária, reotimiza
   a partir de xtbhess.xyz e refaz o --ohess (até 2 vezes); a nota do
   confôrmero diz se sobrou alguma (imag_freq_remaining).
5. Verifica de novo a transferência de próton e faz as médias de Boltzmann
   como no fluxo A.
6. Grava <dest>/all_dissociation_results_B.csv: todas as moléculas do fluxo A,
   com as colunas da espécie restrita substituídas pelos valores do fluxo B, e
   a coluna "Restrained species" dizendo qual espécie foi recalculada.

Atenção ao interpretar: nas espécies restritas a geometria não é um mínimo
livre; a energia e a correção térmica (ohess) incluem o efeito do potencial de
restrição. Isso deve ser declarado no texto.

O código reaproveita as funções do calc_Ener_Micro_nConf.py desta
mesma pasta, para que os dois fluxos usem exatamente o mesmo parser, a mesma checagem de
transferência de próton e as mesmas médias.
"""

import argparse
import csv
import importlib.util
from pathlib import Path
from shutil import copy2


PROCS = 6
MAXCORE = 2200
TEMPERATURE = 298.15

ACID_COLUMNS = {
    "N acid conformers": "n_valid",
    "<ACID Energy>": "E_ORCA",
    "<ACID GFN>": "E_GFN",
    "<ACID GFN GIBBS>": "G_GFN",
    "<ACIDcalc_missing_atom_charge>": "missing_atom_charge",
    "<ACIDcalc_bonded_atom_charge>": "bonded_atom_charge",
    "<Delta_wbo>": "bond_order",
}
BASE_COLUMNS = {
    "N base conformers": "n_valid",
    "<BASE Energy>": "E_ORCA",
    "<BASE GFN>": "E_GFN",
    "<BASE GFN GIBBS>": "G_GFN",
    "<BASEcalc_bonded_atom_charge>": "bonded_atom_charge",
}


def load_main_module():
    """Carrega o calc_Ener_Micro_nConf.py que está nesta mesma pasta."""
    script = Path(__file__).resolve().parent / "calc_Ener_Micro_nConf.py"
    if not script.exists():
        raise SystemExit("não achei {0}".format(script))
    spec = importlib.util.spec_from_file_location("calc_main", str(script))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if not hasattr(module, "check_proton_transfer"):
        raise SystemExit("{0} é anterior à correção da etapa 1 (sem check_proton_transfer)".format(script))
    return module


def species_names(species):
    if species == "acid":
        return "ACIDcalc", "acid_isolated_opt.xyz", "acid_solvator.solvator.xyz"
    return "BASEcalc", "base_isolated_opt.xyz", "base_solvator.solvator.xyz"


def select_targets(m, source, only=None, species_filter=None):
    status_rows = m.read_csv_rows(Path(source) / "all_dissociation_status.csv")
    if not status_rows:
        raise SystemExit("all_dissociation_status.csv vazio ou ausente em {0}; rode --summary-only no fluxo A antes".format(source))
    if "acid_proton_transfer" not in status_rows[0]:
        raise SystemExit("all_dissociation_status.csv sem as colunas de transferência; rode --summary-only no fluxo A antes")

    only_names = set(only) if only else None
    targets = []
    for row in status_rows:
        name = row["Molecule"]
        if only_names is not None and name not in only_names:
            continue
        for species, column in (("acid", "acid_proton_transfer"), ("base", "base_proton_transfer")):
            if species_filter and species != species_filter:
                continue
            try:
                count = int(float(row.get(column) or 0))
            except ValueError:
                count = 0
            # com --only, recalcula a espécie pedida mesmo sem transferência
            forced = only_names is not None and species_filter is not None
            if count > 0 or forced:
                targets.append((name, species))
    return targets


def fmt(value):
    return "{0:.4f}".format(value)


START_NAME = "crest_start_restrained.xyz"
POLAR_ELEMENTS = {"N", "O", "S", "P", "F", "Cl", "Br", "I", "Se", "B"}


def build_constraint_file(m, species, species_dir, atom_map, force_constant, water_oh=0.9625):
    """Escreve constrain.inp e devolve a lista de restrições (texto)."""
    _, isolated_name, solvator_name = species_names(species)
    _, _, isolated_atoms = m.read_xyz(species_dir / isolated_name)
    _, _, cluster_atoms = m.read_xyz(species_dir / solvator_name)
    n_solute = len(isolated_atoms)

    lines = []
    pairs = []  # (índice do H, índice do átomo ligado, distância), base 0
    if species == "acid":
        h = atom_map["acid_h_index_0"]
        x = atom_map["acid_bonded_atom_index_0"]
        if isolated_atoms[h][0] != "H":
            raise ValueError("atom_map aponta para {0}{1}, não para H".format(isolated_atoms[h][0], h + 1))
        if atom_map.get("mapping_method") != "order_topology":
            raise ValueError("atom_map.json antigo; rode --summary-only no fluxo A para recalculá-lo antes")
        # Restringe o H do sítio e também todo H "trocável" do soluto: os
        # outros H do mesmo átomo X (ex.: o CH2 do bzh+, o OH2 do meoh2+) e
        # os H ligados a heteroátomos (ex.: o segundo O-H do ch3cooh2+). Só o
        # H do atom_map não basta: a água pega o H equivalente ao lado.
        heavy = [i for i, atom in enumerate(isolated_atoms) if atom[0] != "H"]
        restrained = []
        for i, atom in enumerate(isolated_atoms):
            if atom[0] != "H" or not heavy:
                continue
            owner = min(heavy, key=lambda j: m.atom_distance(atom, isolated_atoms[j]))
            if i == h or owner == x or isolated_atoms[owner][0] in POLAR_ELEMENTS:
                restrained.append((i, owner))
        if (h, x) not in restrained:
            restrained.insert(0, (h, x))
        for i, owner in restrained:
            distance = m.atom_distance(isolated_atoms[i], isolated_atoms[owner])
            lines.append("distance: {0}, {1}, {2}".format(i + 1, owner + 1, fmt(distance)))
            pairs.append((i, owner, distance))
    else:
        n_extra = len(cluster_atoms) - n_solute
        if n_extra <= 0 or n_extra % 3 != 0:
            raise ValueError("cluster da base sem águas em trios O,H,H")
        for start in range(n_solute, len(cluster_atoms), 3):
            symbols = [cluster_atoms[start + k][0] for k in range(3)]
            if symbols != ["O", "H", "H"]:
                raise ValueError("bloco de água fora do padrão O,H,H no átomo {0}".format(start + 1))
            for k in (1, 2):
                # Valor fixo da água livre (GFN2/ALPB), e NÃO o do cluster do
                # SOLVATOR: nele o H da água já pode estar a caminho da base
                # (ex.: 1,32 Å no benzol), e a restrição prenderia esse estado.
                lines.append("distance: {0}, {1}, {2}".format(start + 1, start + k + 1, fmt(water_oh)))
                pairs.append((start + k, start, water_oh))

    # Geometria inicial do CREST com as ligações restritas já no valor-alvo.
    # O CREST compara a topologia com a da entrada; se o H da água já estiver
    # mais perto da base (nh3: O-H 1,21 Å, N-H 1,04 Å), a otimização inicial
    # restrita "muda a topologia" e o CREST aborta.
    start_atoms = [list(atom) for atom in cluster_atoms]
    for h, x, target in pairs:
        hx = [start_atoms[h][c] - start_atoms[x][c] for c in (1, 2, 3)]
        norm = sum(v * v for v in hx) ** 0.5
        if norm < 1e-6:
            raise ValueError("H{0} sobreposto a {1}{2}".format(h + 1, start_atoms[x][0], x + 1))
        for c in (1, 2, 3):
            start_atoms[h][c] = start_atoms[x][c] + hx[c - 1] * target / norm
    m.write_xyz(species_dir / START_NAME, [tuple(a) for a in start_atoms],
                "start for restrained CREST (from {0})".format(solvator_name))

    with (species_dir / "constrain.inp").open("w") as arq:
        arq.write("$constrain\n")
        arq.write("   force constant={0}\n".format(force_constant))
        for line in lines:
            arq.write("   {0}\n".format(line))
        arq.write("$end\n")
    return lines


def prepare_species(m, source_mol, dest_mol, species, force_constant, water_oh):
    folder, isolated_name, solvator_name = species_names(species)
    src_dir = source_mol / folder
    dst_dir = dest_mol / folder
    dst_dir.mkdir(parents=True, exist_ok=True)
    (dest_mol / "BASEcalc").mkdir(parents=True, exist_ok=True)

    for name in (isolated_name, solvator_name):
        if not (src_dir / name).exists():
            raise ValueError("falta {0}".format(src_dir / name))
        copy2(src_dir / name, dst_dir / name)

    if not (source_mol / "BASEcalc" / "atom_map.json").exists():
        raise ValueError("falta BASEcalc/atom_map.json")
    copy2(source_mol / "BASEcalc" / "atom_map.json", dest_mol / "BASEcalc" / "atom_map.json")
    atom_map = m.load_atom_map(dest_mol / "BASEcalc")
    if atom_map is None:
        raise ValueError("atom_map.json inválido")

    constraints = build_constraint_file(m, species, dst_dir, atom_map, force_constant, water_oh)
    return dst_dir, atom_map, constraints


MAX_IMAG_RETRIES = 2


def optimize_hessian_until_minimum(m, conf_dir, prefix, opt_cmd, hess_cmd):
    """Roda --ohess; se o xtb achar frequência imaginária (ele escreve
    xtbhess.xyz com a geometria deslocada ao longo do modo), reotimiza a partir
    dela e refaz o --ohess, até MAX_IMAG_RETRIES vezes. Devolve (ok, nota)."""
    cluster_name = "{0}_cluster_opt.xyz".format(prefix)
    for attempt in range(MAX_IMAG_RETRIES + 1):
        displaced = conf_dir / "xtbhess.xyz"
        if displaced.exists():
            displaced.unlink()
        if not m.run_command(hess_cmd, "o_{0}.out".format(prefix), cwd=conf_dir):
            return False, ""
        if not displaced.exists():
            return True, ("imag_freq_removed_after_{0}_reopt".format(attempt) if attempt else "")
        if attempt == MAX_IMAG_RETRIES:
            break
        retry_xyz = "{0}_imag_retry{1}.xyz".format(prefix, attempt + 1)
        copy2(displaced, conf_dir / retry_xyz)
        cmd = [retry_xyz if part == "<conf>.xyz" else part for part in opt_cmd]
        if not m.run_command(cmd, "{0}_cluster_reopt{1}.out".format(prefix, attempt + 1), cwd=conf_dir, check_files=["xtbopt.xyz"]):
            return False, ""
        copy2(conf_dir / "xtbopt.xyz", conf_dir / cluster_name)
    return True, "imag_freq_remaining"


def run_species(m, species, species_dir, charge, mult, atom_map, nconf, dry_run, path_orca):
    _, _, solvator_name = species_names(species)
    prefix = species
    crest_cmd = ["crest", START_NAME, "--gfn2", "--alpb", "water", "--chrg", str(charge),
                 "--nci", "--ewin", "3.0", "--cinp", "constrain.inp"]
    opt_cmd = ["xtb", "<conf>.xyz", "--opt", "tight", "--alpb", "water", "--chrg", str(charge), "--input", "constrain.inp"]
    hess_cmd = ["xtb", "{0}_cluster_opt.xyz".format(prefix), "--ohess", "--alpb", "water", "--chrg", str(charge), "--input", "constrain.inp"]

    if dry_run:
        m.print_status("DRY_RUN", "{0}: {1}".format(species_dir, " ".join(crest_cmd)))
        m.print_status("DRY_RUN", "por confôrmero: {0}".format(" ".join(opt_cmd)))
        m.print_status("DRY_RUN", "por confôrmero: {0}".format(" ".join(hess_cmd)))
        m.print_status("DRY_RUN", "por confôrmero: ORCA r2SCAN-3c/SMD(water) em {0}_cluster_opt.xyz".format(prefix))
        return

    rows = []
    crest_conformers = species_dir / "crest_conformers.xyz"
    if crest_conformers.exists():
        crest_conformers.unlink()

    m.print_status("RUNNING", "{0}: CREST NCI com restrição".format(species_dir))
    ok = m.run_command(crest_cmd, "{0}_crest.out".format(prefix), cwd=species_dir, check_files=["crest_conformers.xyz"])
    if not ok:
        m.print_status("FAILED_CREST", "{0}: CREST NCI com restrição".format(species_dir))
        m.write_conformer_results(species_dir, species, rows)
        return

    conformers = m.splitXYZEnsemble("crest_conformers.xyz", "{0}_conf".format(prefix), nconf, cwd=species_dir)
    for conf in conformers:
        conf_name = Path(conf).stem
        conf_dir = species_dir / conf_name
        conf_dir.mkdir(exist_ok=True)
        copy2(species_dir / conf, conf_dir / conf)
        copy2(species_dir / "constrain.inp", conf_dir / "constrain.inp")

        cmd = [conf if part == "<conf>.xyz" else part for part in opt_cmd]
        ok = m.run_command(cmd, "{0}_cluster_opt.out".format(prefix), cwd=conf_dir, check_files=["xtbopt.xyz"])
        if not ok:
            m.append_conformer_result(rows, conf_name, "FAILED_XTB_OPT", "xtb_opt_tight_failed", conf_dir=conf_dir, species=species, atom_map=atom_map)
            continue

        copy2(conf_dir / "xtbopt.xyz", conf_dir / "{0}_cluster_opt.xyz".format(prefix))
        if not m.validate_xyz_or_report(conf_dir / "{0}_cluster_opt.xyz".format(prefix), "FAILED_INVALID_XYZ", "{0} {1}".format(species, conf_name)):
            m.append_conformer_result(rows, conf_name, "FAILED_INVALID_XYZ", "cluster_opt_invalid", conf_dir=conf_dir, species=species, atom_map=atom_map)
            continue

        ok, imag_note = optimize_hessian_until_minimum(m, conf_dir, prefix, opt_cmd, hess_cmd)
        if not ok:
            m.append_conformer_result(rows, conf_name, "FAILED_XTB_HESS", "xtb_ohess_failed", conf_dir=conf_dir, species=species, atom_map=atom_map)
            continue

        orca_name = "r2scan3c_{0}".format(prefix)
        m.OrcaInputs(orca_name, "* xyzfile {0} {1} {2}_cluster_opt.xyz".format(charge, mult, prefix), MAXCORE, PROCS, "true", "WATER", cwd=conf_dir)
        ok = m.runOrca(orca_name, path_orca, cwd=conf_dir)
        if not ok:
            m.append_conformer_result(rows, conf_name, "FAILED_ORCA", "orca_single_point_failed", conf_dir=conf_dir, species=species, atom_map=atom_map)
            continue

        energies = m.collect_conformer_energies(conf_dir, species, atom_map=atom_map, molecule_basecalc_dir=species_dir.parent / "BASEcalc")
        energies["conformer"] = conf_name
        energies["notes"] = "; ".join(x for x in (energies.get("notes"), "restrained", imag_note) if x)
        rows.append(energies)
        m.print_status("OK", "{0} {1}".format(species, conf_name))

    m.write_conformer_results(species_dir, species, rows)


def summarize_species_B(m, dest_mol, species, atom_map):
    folder, _, _ = species_names(species)
    csv_path = dest_mol / folder / m.conformer_result_filename(species)
    rows = m.read_conformer_results(csv_path)
    if rows is None:
        return None, 0
    n_transfer = m.recheck_conformer_rows(dest_mol, species, rows, atom_map, keep_proton_transfer=False)
    summary = m.summarize_species(rows, temperature=TEMPERATURE)
    m.write_conformer_results_with_weights(csv_path, rows, {
        "weight_ORCA": summary["weights_ORCA"],
        "weight_GFN": summary["weights_GFN"],
        "weight_GFN_GIBBS": summary["weights_GFN_GIBBS"],
    })
    return summary, n_transfer


def write_combined(m, source, dest, targets):
    results = m.read_csv_rows(Path(source) / "all_dissociation_results.csv")
    if not results:
        raise SystemExit("all_dissociation_results.csv ausente em {0}".format(source))

    header = list(results[0].keys())
    if "Restrained species" not in header:
        header.append("Restrained species")

    by_name = {row["Molecule"]: row for row in results}
    status_out = []
    for name, species in targets:
        row = by_name.get(name)
        dest_mol = Path(dest) / name
        atom_map = m.load_atom_map(dest_mol / "BASEcalc")
        summary, n_transfer = summarize_species_B(m, dest_mol, species, atom_map)
        if row is None:
            continue
        if summary is None:
            status_out.append({"Molecule": name, "species": species, "valid_conformers": 0,
                               "still_proton_transfer": 0, "status": "NOT_CALCULATED"})
            continue

        columns = ACID_COLUMNS if species == "acid" else BASE_COLUMNS
        for column, key in columns.items():
            row[column] = summary[key]
        previous = row.get("Restrained species") or ""
        row["Restrained species"] = "+".join(x for x in (previous, species) if x)
        status_out.append({
            "Molecule": name,
            "species": species,
            "valid_conformers": summary["n_valid"],
            "still_proton_transfer": n_transfer,
            "status": "VALID" if summary["n_valid"] > 0 else "FAILED_NO_VALID_CONFORMERS",
        })

    for row in results:
        row.setdefault("Restrained species", "")

    Path(dest).mkdir(parents=True, exist_ok=True)
    with (Path(dest) / "all_dissociation_results_B.csv").open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=header)
        writer.writeheader()
        writer.writerows(results)
    with (Path(dest) / "all_dissociation_status_B.csv").open("w", newline="") as arq:
        writer = csv.DictWriter(arq, fieldnames=["Molecule", "species", "valid_conformers", "still_proton_transfer", "status"])
        writer.writeheader()
        writer.writerows(status_out)


def main():
    parser = argparse.ArgumentParser(description="Fluxo B: espécies com transferência de próton recalculadas com o próton restrito")
    parser.add_argument("--source", required=True, help="pasta CALC do fluxo A, por exemplo series/1agua")
    parser.add_argument("--dest", required=True, help="pasta nova do fluxo B, por exemplo series/1agua_B")
    parser.add_argument("--only", nargs="+", help="restringe a estas moléculas, por exemplo --only cf3cooh nh3")
    parser.add_argument("--species", choices=["acid", "base"], help="com --only, força esta espécie mesmo sem transferência")
    parser.add_argument("--nconf", type=int, help="limita o número de confôrmeros por espécie")
    parser.add_argument("--force-constant", type=float, default=0.5, help="constante de força da restrição no xtb/CREST, em Eh/bohr² (padrão 0.5)")
    parser.add_argument("--water-oh", type=float, default=0.9625, help="distância O-H (Å) imposta às águas na base; padrão 0.9625, a da água isolada em GFN2/ALPB")
    parser.add_argument("--dry-run", action="store_true", help="prepara pastas e constrain.inp e mostra os comandos, sem rodar nada")
    parser.add_argument("--summary-only", action="store_true", help="só refaz as médias e o CSV combinado a partir de --dest")
    parser.add_argument("--orca", help="caminho completo do executável do ORCA (padrão: variável de ambiente ORCA_PATH)")
    args = parser.parse_args()

    source = Path(args.source).resolve()
    dest = Path(args.dest).resolve()
    if source == dest:
        raise SystemExit("--dest precisa ser diferente de --source")
    if args.nconf is not None and args.nconf < 1:
        raise SystemExit("--nconf deve ser positivo")

    m = load_main_module()
    path_orca = None if (args.dry_run or args.summary_only) else m.resolve_orca_path(args.orca)
    targets = select_targets(m, source, only=args.only, species_filter=args.species)
    if not targets:
        m.print_status("OK", "nenhuma espécie com transferência de próton em {0}".format(source))
        return

    m.print_status("OK", "espécies do fluxo B: {0}".format(", ".join("{0} ({1})".format(n, s) for n, s in targets)))

    if not args.summary_only:
        for name, species in targets:
            charge_acid, mult_acid, charge_base, mult_base = m.getChargeMultFromName(name + ".xyz")
            charge, mult = (charge_acid, mult_acid) if species == "acid" else (charge_base, mult_base)
            try:
                species_dir, atom_map, constraints = prepare_species(m, source / name, dest / name, species, args.force_constant, args.water_oh)
            except (OSError, ValueError) as exc:
                m.print_status("FAILED_PREPARATION", "{0} ({1}): {2}".format(name, species, exc))
                continue
            m.print_status("OK", "{0} ({1}), carga {2}: restrições {3}".format(name, species, charge, "; ".join(constraints)))
            run_species(m, species, species_dir, charge, mult, atom_map, args.nconf, args.dry_run, path_orca)

    if args.dry_run:
        m.print_status("DRY_RUN", "nenhum cálculo foi executado; veja os constrain.inp em {0}".format(dest))
        return

    # O CSV combinado usa todas as espécies já calculadas em --dest, e não só
    # as do --only desta rodada; senão refazer uma molécula apagaria as outras.
    combined = list(targets)
    for name, species in select_targets(m, source):
        folder, _, _ = species_names(species)
        done = (dest / name / folder / m.conformer_result_filename(species)).exists()
        if done and (name, species) not in combined:
            combined.append((name, species))
    write_combined(m, source, dest, combined)
    m.print_status("OK", "resultados em {0}".format(dest / "all_dissociation_results_B.csv"))


if __name__ == "__main__":
    main()
