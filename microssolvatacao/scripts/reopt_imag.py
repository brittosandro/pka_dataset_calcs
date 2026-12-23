#!/usr/bin/env python3
"""Reotimiza os confôrmeros com frequência imaginária listados em
<serie>/etapa2/reopt_plan.csv (gerado por etapa2_ensemble.py --reopt-plan).

Para cada confôrmero do plano, numa subpasta NOVA <confôrmero>/reopt/
(os arquivos originais não são tocados):

  1. parte do xtbhess.xyz (geometria deslocada ao longo do modo imaginário,
     escrita pelo xtb no ohess original); se não existir, do cluster_opt.xyz;
  2. xtb --opt tight e xtb --ohess (GFN2/ALPB água), com --input constrain.inp
     quando o confôrmero é do fluxo B;
  3. se o ohess ainda achar modo imaginário, reotimiza a partir do novo
     xtbhess.xyz, até --max-retries vezes (padrão 2); a partir da 2ª tentativa
     usa critérios vtight (--opt vtight e --ohess vtight), porque em torções
     muito planas (ex.: rotação do OH) o critério normal para antes do mínimo;
  3b. se ainda sobrar modo imaginário e o sistema tiver o mesmo número de
     átomos da referência isolada (série com 0 água), faz uma última tentativa
     partindo da geometria isolada (acid/base_isolated_opt.xyz), que já é um
     mínimo verdadeiro no ohess da etapa 1;
  4. single point ORCA r2SCAN-3c/SMD(água) na geometria final do ohess (a
     mesma da correção térmica), com cargas e ordens de ligação de Mayer;
  5. verifica de novo a transferência de próton;
  6. grava reopt/result.json, que o etapa2_ensemble.py passa a usar no lugar
     do confôrmero original.

Retomada: confôrmeros que já têm reopt/result.json são pulados (use --force
para refazer). Pode interromper e rodar de novo.

Uso (S é a pasta da série no fluxo A e B a do fluxo B; o ORCA vem de --orca
ou ORCA_PATH):
  python3 reopt_imag.py --serie $S --b $B --dry-run
  python3 reopt_imag.py --serie $S --b $B --limit 5   (lote: os 5 próximos pendentes)
  python3 reopt_imag.py --serie $S --b $B
"""

import argparse
import csv
import importlib.util
import json
import sys
import time
from pathlib import Path
from shutil import copy2, rmtree

PROCS = 6
MAXCORE = 2200
FOLDER = {"acid": "ACIDcalc", "base": "BASEcalc"}
ISOLATED = {"acid": "acid_isolated_opt.xyz", "base": "base_isolated_opt.xyz"}


def count_atoms(xyz):
    with open(xyz) as arq:
        return int(arq.readline().split()[0])


def load_main_module():
    """Carrega o calc_Ener_Micro_nConf.py que está nesta mesma pasta."""
    script = Path(__file__).resolve().parent / "calc_Ener_Micro_nConf.py"
    if not script.exists():
        raise SystemExit("não achei {0}".format(script))
    spec = importlib.util.spec_from_file_location("calc_main", script)
    module = importlib.util.module_from_spec(spec)
    sys.modules["calc_main"] = module
    spec.loader.exec_module(module)
    for name in ("check_proton_transfer", "collect_conformer_energies", "OrcaInputs", "runOrca", "load_atom_map"):
        if not hasattr(module, name):
            raise SystemExit("{0} não tem {1}; use a versão corrigida do script principal".format(script, name))
    return module


def read_plan(serie):
    path = Path(serie) / "etapa2" / "reopt_plan.csv"
    if not path.exists():
        raise SystemExit("não achei {0}; rode antes: etapa2_ensemble.py --serie ... --reopt-plan 3".format(path))
    with path.open(newline="") as arq:
        return list(csv.DictReader(arq))


def run_one(m, item, serie, b_dir, max_retries, force, dry_run, path_orca):
    mol, species, source, conf = item["Molecule"], item["species"], item["source"], item["conformer"]
    root = b_dir if source == "B" else serie
    if root is None:
        return "SKIPPED", "conformer do fluxo B sem --b"
    conf_dir = root / mol / FOLDER[species] / conf
    work = conf_dir / "reopt"
    result_file = work / "result.json"
    if result_file.exists() and not force:
        return "DONE_BEFORE", ""

    charge_acid, mult_acid, charge_base, mult_base = m.getChargeMultFromName(mol + ".xyz")
    charge, mult = (charge_acid, mult_acid) if species == "acid" else (charge_base, mult_base)
    start = conf_dir / "xtbhess.xyz"
    start_kind = "xtbhess"
    if not start.exists():
        start = conf_dir / "{0}_cluster_opt.xyz".format(species)
        start_kind = "cluster_opt"
    if not start.exists():
        return "FAILED_PREPARATION", "sem geometria inicial em {0}".format(conf_dir)
    constrain = conf_dir / "constrain.inp"
    extra = ["--input", "constrain.inp"] if (source == "B" and constrain.exists()) else []
    if source == "B" and not constrain.exists():
        return "FAILED_PREPARATION", "confôrmero do fluxo B sem constrain.inp"

    def cmds(level_opt, level_hess):
        opt = ["xtb", "start.xyz", "--opt", level_opt, "--alpb", "water", "--chrg", str(charge)] + extra
        hess = ["xtb", "{0}_cluster_opt.xyz".format(species), "--ohess"] + ([level_hess] if level_hess else []) + ["--alpb", "water", "--chrg", str(charge)] + extra
        return opt, hess

    opt_cmd, hess_cmd = cmds("tight", None)
    if dry_run:
        return "DRY_RUN", "início {0}; {1} | {2} | ORCA r2SCAN-3c/SMD".format(start_kind, " ".join(opt_cmd), " ".join(hess_cmd))

    if work.exists():
        rmtree(work)
    work.mkdir()
    copy2(start, work / "start.xyz")
    if extra:
        copy2(constrain, work / "constrain.inp")

    def opt_and_hess(opt_cmd, hess_cmd, attempt):
        """Otimiza e faz o ohess; devolve (erro, tem_imaginario)."""
        if not m.run_command(opt_cmd, "{0}_cluster_opt.out".format(species), cwd=work, check_files=["xtbopt.xyz"]):
            return "FAILED_XTB_OPT", None
        copy2(work / "xtbopt.xyz", work / "{0}_cluster_opt.xyz".format(species))
        displaced = work / "xtbhess.xyz"
        if displaced.exists():
            displaced.unlink()
        if not m.run_command(hess_cmd, "o_{0}.out".format(species), cwd=work, check_files=["xtbopt.xyz"]):
            return "FAILED_XTB_HESS", None
        # geometria final = a do ohess (mesma da correção térmica)
        copy2(work / "xtbopt.xyz", work / "{0}_cluster_opt.xyz".format(species))
        return None, displaced.exists()

    ref = root / mol / FOLDER[species] / ISOLATED[species]
    attempts = 0
    n_imag_left = None
    while True:
        attempts += 1
        opt_cmd, hess_cmd = cmds("tight", None) if attempts == 1 else cmds("vtight", "vtight")
        err, has_imag = opt_and_hess(opt_cmd, hess_cmd, attempts)
        if err:
            return err, "tentativa {0}".format(attempts)
        if not has_imag:
            n_imag_left = 0
            break
        if attempts > max_retries:
            n_imag_left = 1
            break
        copy2(work / "xtbhess.xyz", work / "start.xyz")

    # 3b: série sem água -> o confôrmero é a própria molécula isolada
    if n_imag_left and ref.exists() and not extra and count_atoms(ref) == count_atoms(work / "start.xyz"):
        attempts += 1
        copy2(ref, work / "start.xyz")
        err, has_imag = opt_and_hess(*cmds("vtight", "vtight"), attempts)
        if err:
            return err, "tentativa {0} (geometria isolada)".format(attempts)
        start_kind += "+isolated"
        n_imag_left = 1 if has_imag else 0

    orca_name = "r2scan3c_{0}".format(species)
    m.OrcaInputs(orca_name, "* xyzfile {0} {1} {2}_cluster_opt.xyz".format(charge, mult, species), MAXCORE, PROCS, "true", "WATER", cwd=work)
    if not m.runOrca(orca_name, path_orca, cwd=work):
        return "FAILED_ORCA", ""

    atom_map = m.load_atom_map(root / mol / "BASEcalc")
    data = m.collect_conformer_energies(work, species, atom_map=atom_map, molecule_basecalc_dir=root / mol / "BASEcalc")
    pt_status, pt_detail = m.check_proton_transfer(work / "{0}_cluster_opt.xyz".format(species), ref)

    result = {
        "conformer": conf, "source": source, "start": start_kind, "attempts": attempts,
        "imag_remaining": bool(n_imag_left), "proton_transfer": pt_status, "proton_transfer_detail": pt_detail,
        "E_ORCA": data.get("E_ORCA"), "E_GFN": data.get("E_GFN"), "G_GFN": data.get("G_GFN"),
        "missing_atom_charge": data.get("missing_atom_charge"),
        "bonded_atom_charge": data.get("bonded_atom_charge"),
        "bond_order": data.get("bond_order"),
        "status": data.get("status"), "notes": data.get("notes"),
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    with result_file.open("w") as arq:
        json.dump(result, arq, indent=2)
    label = "OK" if (not n_imag_left and pt_status == "OK") else "WARNING"
    return label, "tentativas {0}; imag restante: {1}; transferência: {2}".format(attempts, "sim" if n_imag_left else "não", pt_status)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--serie", required=True)
    parser.add_argument("--b", help="pasta do fluxo B da mesma série (para os confôrmeros com source B)")
    parser.add_argument("--only", nargs="+", help="restringe a estas moléculas")
    parser.add_argument("--limit", type=int, help="processa só os N primeiros do plano (teste)")
    parser.add_argument("--max-retries", type=int, default=2)
    parser.add_argument("--force", action="store_true", help="refaz confôrmeros que já têm reopt/result.json")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--orca", help="caminho completo do executável do ORCA (padrão: variável de ambiente ORCA_PATH)")
    args = parser.parse_args()

    serie = Path(args.serie).resolve()
    b_dir = Path(args.b).resolve() if args.b else None
    m = load_main_module()
    path_orca = None if args.dry_run else m.resolve_orca_path(args.orca)
    plan = read_plan(serie)
    if args.only:
        plan = [p for p in plan if p["Molecule"] in set(args.only)]
    total = len(plan)
    if not args.force:
        def done(p):
            root = b_dir if p["source"] == "B" else serie
            return root is not None and (root / p["Molecule"] / FOLDER[p["species"]] / p["conformer"] / "reopt" / "result.json").exists()
        plan = [p for p in plan if not done(p)]
    print("OK: {0}: {1} confôrmeros no plano, {2} já feitos, {3} pendentes".format(serie.name, total, total - len(plan), len(plan)))
    if args.limit:
        plan = plan[:args.limit]
        print("OK: este lote: {0} confôrmeros (--limit)".format(len(plan)))

    counts = {}
    t0 = time.time()
    for i, item in enumerate(plan, start=1):
        label, detail = run_one(m, item, serie, b_dir, args.max_retries, args.force, args.dry_run, path_orca)
        counts[label] = counts.get(label, 0) + 1
        if args.dry_run and i > 3 and label == "DRY_RUN":
            continue
        print("{0}: [{1}/{2}] {3} {4} {5}: {6}".format(label, i, len(plan), item["Molecule"], item["species"], item["conformer"], detail))
    print("OK: resumo {0}; tempo {1:.1f} min".format(counts, (time.time() - t0) / 60))
    if args.dry_run:
        print("DRY_RUN: nada foi calculado (mostrei só os 3 primeiros comandos)")
    else:
        print("OK: depois rode etapa2_ensemble.py sem --reopt-plan; ele usa os reopt/result.json automaticamente")


if __name__ == "__main__":
    main()
