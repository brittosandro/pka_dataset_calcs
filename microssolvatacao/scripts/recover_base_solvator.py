#!/usr/bin/env python3
"""Recupera bases cujo ORCA SOLVATOR falhou (ex.: hn3 e isocyanic).

Problema: no fluxo A, o SOLVATOR da base (ânion + n águas) termina com
"Could not add more solvents to the solute after 2 trials". Sem o cluster da
base, a molécula inteira fica sem resultados (inclusive o lado do ácido, que
depende do atom_map para as cargas e a ordem de ligação).

Estratégia: em vez de pedir ao SOLVATOR para posicionar as águas em volta do
ânion, parte-se do cluster do ÁCIDO, que o SOLVATOR já gerou, e retira-se o H
ácido. As águas ficam onde estavam, em volta do sítio desprotonado. Esse
cluster é pré-otimizado com xtb (GFN2/ALPB) e, se não houver transferência de
próton, vira o base_solvator.solvator.xyz. Daí em diante o protocolo é
exatamente o do fluxo A (CREST NCI, xtb opt tight + ohess, ORCA r2SCAN-3c/SMD).

Tentativas de pré-otimização, em ordem, até uma convergir:
  1. xtb --opt (até 1000 iterações de SCC);
  2. xtb --opt com temperatura eletrônica de 3000 K (smearing), seguida de
     xtb --opt normal a partir da geometria obtida.

Uso (S é a pasta da série; o ORCA vem de --orca ou ORCA_PATH):
  python3 recover_base_solvator.py --calc $S --only hn3 isocyanic --dry-run
  python3 recover_base_solvator.py --calc $S --only hn3 isocyanic
  (cd $S && python3 /caminho/scripts/calc_Ener_Micro_nConf.py --summary-only)

Nada é apagado: um base_solvator.solvator.xyz que já exista é guardado como
base_solvator.solvator_old.xyz, e os arquivos novos ficam em BASEcalc/recover/.
"""

import argparse
import importlib.util
import sys
from pathlib import Path
from shutil import copy2

PROCS = 6
MAXCORE = 2200


def load_main_module():
    """Carrega o calc_Ener_Micro_nConf.py que está nesta mesma pasta."""
    script = Path(__file__).resolve().parent / "calc_Ener_Micro_nConf.py"
    if not script.exists():
        raise SystemExit("não achei {0}".format(script))
    spec = importlib.util.spec_from_file_location("calc_main", script)
    module = importlib.util.module_from_spec(spec)
    sys.modules["calc_main"] = module
    spec.loader.exec_module(module)
    for name in ("check_proton_transfer", "refresh_atom_map", "runBaseClusterConformers", "collect_conformer_energies"):
        if not hasattr(module, name):
            raise SystemExit("{0} não tem {1}; use a versão corrigida do script principal".format(script, name))
    return module


def build_start_cluster(m, mol_dir, atom_map):
    """Cluster do ácido sem o H ácido -> BASEcalc/recover/base_from_acid_cluster.xyz."""
    acid_cluster = mol_dir / "ACIDcalc" / "acid_solvator.solvator.xyz"
    base_ref = mol_dir / "BASEcalc" / "base_isolated_opt.xyz"
    for path in (acid_cluster, base_ref):
        if not path.exists():
            raise ValueError("falta {0}".format(path))

    _, _, acid_atoms = m.read_xyz(acid_cluster)
    _, _, base_atoms = m.read_xyz(base_ref)
    h = atom_map["acid_h_index_0"]
    if acid_atoms[h][0] != "H":
        raise ValueError("o átomo {0} do cluster do ácido não é H".format(h + 1))

    start = [atom for i, atom in enumerate(acid_atoms) if i != h]
    solute = [atom[0] for atom in start[:len(base_atoms)]]
    if solute != [atom[0] for atom in base_atoms]:
        raise ValueError("a ordem dos átomos do soluto não bate com base_isolated_opt.xyz")

    work = mol_dir / "BASEcalc" / "recover"
    work.mkdir(exist_ok=True)
    out = work / "base_from_acid_cluster.xyz"
    m.write_xyz(out, start, "acid SOLVATOR cluster without H{0}".format(h + 1))
    return work, out


def preoptimize(m, work, start_name, charge, dry_run):
    attempts = [
        ("opt_scc1000", [["xtb", start_name, "--opt", "--alpb", "water", "--chrg", str(charge), "--iterations", "1000"]]),
        ("opt_etemp3000", [
            ["xtb", start_name, "--opt", "--alpb", "water", "--chrg", str(charge), "--etemp", "3000", "--iterations", "1000"],
            ["xtb", "xtbopt.xyz", "--opt", "--alpb", "water", "--chrg", str(charge), "--iterations", "1000"],
        ]),
    ]
    if dry_run:
        for label, cmds in attempts:
            for cmd in cmds:
                m.print_status("DRY_RUN", "{0} [{1}]: {2}".format(work, label, " ".join(cmd)))
        return None, None

    for label, cmds in attempts:
        ok = True
        for k, cmd in enumerate(cmds, start=1):
            stale = work / "xtbopt.xyz"
            if k == 1 and stale.exists():
                stale.unlink()
            if not m.run_command(cmd, "{0}_{1}.out".format(label, k), cwd=work, check_files=["xtbopt.xyz"]):
                ok = False
                break
        if ok:
            result = work / "base_cluster_preopt_{0}.xyz".format(label)
            copy2(work / "xtbopt.xyz", result)
            return result, label
        m.print_status("FAILED_XTB_OPT", "{0}: tentativa {1}".format(work, label))
    return None, None


def recover_molecule(m, calc_dir, name, nconf, dry_run, path_orca):
    mol_dir = calc_dir / name
    base_dir = mol_dir / "BASEcalc"
    acid_dir = mol_dir / "ACIDcalc"
    charge_acid, mult_acid, charge_base, mult_base = m.getChargeMultFromName(name + ".xyz")

    note = m.refresh_atom_map(base_dir)
    if note:
        m.print_status("OK", "{0}: {1}".format(name, note))
    atom_map = m.load_atom_map(base_dir)
    if atom_map is None:
        raise ValueError("atom_map.json ausente ou inválido em {0}".format(base_dir))

    work, start = build_start_cluster(m, mol_dir, atom_map)
    m.print_status("OK", "{0}: cluster inicial {1} (carga {2})".format(name, start, charge_base))

    preopt, label = preoptimize(m, work, start.name, charge_base, dry_run)
    if dry_run:
        m.print_status("DRY_RUN", "{0}: depois, CREST NCI + xtb opt tight/ohess + ORCA r2SCAN-3c/SMD (protocolo do fluxo A)".format(name))
        return
    if preopt is None:
        m.print_status("FAILED_XTB_OPT", "{0}: nenhuma pré-otimização convergiu".format(name))
        return

    status, detail = m.check_proton_transfer(preopt, base_dir / "base_isolated_opt.xyz")
    if status != "OK":
        m.print_status("FAILED_PROTON_TRANSFER", "{0}: cluster pré-otimizado com {1} ({2})".format(name, status, detail))
        return
    m.print_status("OK", "{0}: pré-otimização {1}, sem transferência de próton".format(name, label))

    target = base_dir / "base_solvator.solvator.xyz"
    if target.exists():
        backup = base_dir / "base_solvator.solvator_old.xyz"
        if not backup.exists():
            copy2(target, backup)
    copy2(preopt, target)
    with (base_dir / "base_solvator_source.txt").open("w") as arq:
        arq.write("base_solvator.solvator.xyz gerado por recover_base_solvator.py\n")
        arq.write("origem: ACIDcalc/acid_solvator.solvator.xyz sem o H{0}\n".format(atom_map["acid_h_index"]))
        arq.write("pré-otimização xtb GFN2/ALPB(water): {0}\n".format(label))

    # Cluster da base: mesmo protocolo do fluxo A.
    m.runBaseClusterConformers(charge_base, mult_base, MAXCORE, PROCS, path_orca, nconf, base_dir, atom_map=atom_map)

    # Lado do ácido: relê cargas e ordem de ligação agora que o atom_map existe.
    rows = []
    for conf_dir in sorted(p for p in acid_dir.glob("acid_conf_*") if p.is_dir()):
        if not (conf_dir / "r2scan3c_acid.out").exists():
            continue
        energies = m.collect_conformer_energies(conf_dir, "acid", atom_map=atom_map, molecule_basecalc_dir=base_dir)
        energies["conformer"] = conf_dir.name
        rows.append(energies)
    if rows:
        old_csv = acid_dir / "acid_conformer_results.csv"
        if old_csv.exists():
            copy2(old_csv, acid_dir / "acid_conformer_results_before_recover.csv")
        m.write_conformer_results(acid_dir, "acid", rows)
    m.print_status("OK", "{0}: base recuperada; rode --summary-only para atualizar os CSVs".format(name))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--calc", default=".", help="pasta da série (padrão: a pasta atual)")
    parser.add_argument("--only", nargs="+", required=True, help="moléculas, por exemplo --only hn3 isocyanic")
    parser.add_argument("--nconf", type=int, help="limita o número de confôrmeros")
    parser.add_argument("--dry-run", action="store_true", help="prepara o cluster inicial e mostra os comandos, sem rodar nada")
    parser.add_argument("--orca", help="caminho completo do executável do ORCA (padrão: variável de ambiente ORCA_PATH)")
    args = parser.parse_args()

    calc_dir = Path(args.calc).resolve()
    m = load_main_module()
    path_orca = None if args.dry_run else m.resolve_orca_path(args.orca)
    for name in args.only:
        try:
            recover_molecule(m, calc_dir, name, args.nconf, args.dry_run, path_orca)
        except (OSError, ValueError) as exc:
            m.print_status("FAILED_PREPARATION", "{0}: {1}".format(name, exc))


if __name__ == "__main__":
    main()
