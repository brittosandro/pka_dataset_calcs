#!/usr/bin/env python3
"""Etapa 2: energia livre de ensemble a partir dos cálculos já feitos.

Não roda xtb, CREST nem ORCA: só lê os arquivos de cada confôrmero e grava CSVs
novos em <serie>/etapa2/. Os CSVs dos fluxos A e B não são alterados.

Para cada molécula e espécie (ácido e base):

1. Fonte dos confôrmeros
   - fluxo B (pasta --b) se a espécie foi recalculada com restrição lá;
   - senão, fluxo A (a própria pasta da série).
   Só entram confôrmeros com status VALID no CSV da fonte (os com transferência
   de próton já estão fora).

2. Energia livre por confôrmero, toda da mesma geometria otimizada:
       G_i = E_ORCA(r2SCAN-3c/SMD) + G_RRHO(xtb --ohess)
   G_RRHO é a linha "G(RRHO) contrib." do o_<espécie>.out, isto é, a correção
   térmica do próprio cálculo de frequências (antes se usava G_GFN - E_GFN, com
   E_GFN de outro arquivo).

3. Filtros
   - frequência imaginária: sai do ensemble o confôrmero cujo ohess tem modos
     abaixo de -IMAG_CUTOFF cm⁻¹ (padrão 20, o mesmo corte da termoquímica do
     xtb; ajustável com --imag-cutoff). Se TODOS os confôrmeros da espécie
     tiverem modo imaginário, nenhum sai: ficam todos, marcados na coluna
     imag_kept_no_alternative. O resumo mostra a distribuição da menor
     frequência de cada confôrmero, para escolher o corte;
   - duplicatas: dois confôrmeros são o mesmo se |ΔE_ORCA| < 0,1 kcal/mol e o
     perfil de distâncias interatômicas (por par de elementos, ordenado) difere
     menos de 0,1 Å (RMS). Fica o de menor G.

4. Ensemble, com UM conjunto de pesos para tudo:
       G = G_min - RT ln Σ exp(-(G_i - G_min)/RT),   w_i ∝ exp(-G_i/RT)
   Os descritores (cargas, ordem de ligação de Mayer) são médias com esses w_i.

5. Validade
   A coluna "Fora da validade" marca as espécies em que a transferência de
   próton para/da água é química real (bases mais fortes que OH⁻ e o bzh+).
   Padrão: toda base recalculada no fluxo B, mais bzh+ (ácido). Use
   --out-of-validity mol:especie ... para mudar a lista.

Saída em <serie>/etapa2/ (versões anteriores ganham o sufixo _bak_<data>):
   ensemble_conformers.csv  um confôrmero por linha, com G_i, filtros e peso
   (confôrmeros reotimizados por reopt_imag.py, com <conf>/reopt/result.json,
    entram com a geometria, o ohess e o single point novos)
   ensemble_results.csv     uma molécula por linha, com G do ácido e da base,
                            ΔG = G_base - G_ácido e os descritores
   all_dissociation_results_etapa2.csv
                            mesmo formato do all_dissociation_results.csv, para
                            os notebooks calc_Emod e calculo_Gamma. Com os
                            mesmos confôrmeros e pesos w_i do ensemble:
                              <X Energy>    = Σ w_i E_ORCA,i
                              <X GFN>       = Σ w_i E_GFN,i
                              <X GFN GIBBS> = Σ w_i G_GFN,i + RT Σ w_i ln w_i
                            O último termo (-T·S conformacional) entra só no
                            GIBBS, de modo que Energy + (GIBBS - GFN) é
                            exatamente o G do ensemble_results.csv.
                            E_GFN e G_GFN vêm do mesmo ohess (E_GFN = G_GFN -
                            G_RRHO), ou seja, da mesma geometria.

Cópia final em <serie>/FINAL/, com os nomes originais (os CSVs do fluxo A, na
raiz da série, continuam intocados):
   all_dissociation_results.csv
                            idêntico ao all_dissociation_results_etapa2.csv
   all_dissociation_status.csv
                            status do ensemble final. As 7 primeiras colunas são
                            as do status do fluxo A, mas aqui:
                              *_valid_conformers  confôrmeros usados no ensemble
                                (iguais aos N ... conformers do results);
                              *_proton_transfer   transferências na fonte usada
                                (A: confôrmeros excluídos; B: as que restaram);
                              status  VALID, FAILED_NO_ACID_ENSEMBLE,
                                FAILED_NO_BASE_ENSEMBLE ou FAILED_MISSING_VALUES
                                (ensemble completo, mas com NA no results).
                            Colunas a mais: acid_source e base_source (A ou B) e
                            "Fora da validade".

Uso (S é a pasta da série no fluxo A e B a do fluxo B):
   python3 etapa2_ensemble.py --serie $S --dry-run
   python3 etapa2_ensemble.py --serie $S --b $B --dry-run
   python3 etapa2_ensemble.py --serie $S --b $B
"""

import argparse
import csv
import json
import math
import re
import time
from pathlib import Path
from shutil import move

KB_EH = 3.166811563e-6          # Eh/K
EH_TO_KCAL = 627.509474
DUP_DE_KCAL = 0.1
DUP_RMS_ANG = 0.1
SPECIES = (("acid", "ACIDcalc"), ("base", "BASEcalc"))

CONF_HEADER = [
    "Molecule", "species", "source", "conformer", "E_ORCA", "G_RRHO", "G_i", "E_GFN", "G_GFN",
    "n_imag", "lowest_freq", "duplicate_of", "used", "weight",
    "missing_atom_charge", "bonded_atom_charge", "bond_order", "notes",
]
RESULT_HEADER = [
    "Molecule", "Temperature (K)",
    "acid_source", "acid_n_valid", "acid_n_imag_removed", "acid_n_duplicates", "acid_n_used",
    "base_source", "base_n_valid", "base_n_imag_removed", "base_n_duplicates", "base_n_used",
    "G_acid (Eh)", "G_base (Eh)", "DeltaG_base_minus_acid (kcal/mol)",
    "<ACIDcalc_missing_atom_charge>", "<ACIDcalc_bonded_atom_charge>",
    "<BASEcalc_bonded_atom_charge>", "<Delta_wbo>",
    "imag_kept_no_alternative", "Fora da validade", "status",
]

# Mesmas colunas do all_dissociation_results.csv, mais duas no fim
NOTEBOOK_HEADER = [
    "Molecule", "N acid conformers", "N base conformers", "Temperature (K)",
    "<ACID Energy>", "<BASE Energy>", "<ACID GFN>", "<BASE GFN>",
    "<ACID GFN GIBBS>", "<BASE GFN GIBBS>",
    "<ACIDcalc_missing_atom_charge>", "<ACIDcalc_bonded_atom_charge>",
    "<BASEcalc_bonded_atom_charge>", "<Delta_wbo>",
    "Restrained species", "Fora da validade",
]

FINAL_STATUS_HEADER = [
    "Molecule", "acid_valid_conformers", "base_valid_conformers",
    "acid_proton_transfer", "base_proton_transfer", "status", "notes",
    "acid_source", "base_source", "Fora da validade",
]


# ---------------------------------------------------------------- leitura

def read_csv(path):
    path = Path(path)
    if not path.exists():
        return []
    with path.open(newline="") as arq:
        return list(csv.DictReader(arq))


def to_float(value):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def parse_ohess(out_file):
    """Devolve (G_RRHO, G_GFN, n_imag_termo) do o_<espécie>.out do xtb."""
    g_rrho = None
    g_gfn = None
    n_imag = None
    try:
        with Path(out_file).open(errors="ignore") as arq:
            for line in arq:
                if "G(RRHO) contrib." in line:
                    m = re.search(r"(-?\d+\.\d+)\s*Eh", line)
                    if m:
                        g_rrho = float(m.group(1))
                elif "TOTAL FREE ENERGY" in line:
                    m = re.search(r"(-?\d+\.\d+)\s*Eh", line)
                    if m:
                        g_gfn = float(m.group(1))
                elif "# imaginary freq." in line:
                    m = re.search(r"#\s*imaginary freq\.\s+(\d+)", line)
                    if m:
                        n_imag = int(m.group(1))
    except OSError:
        pass
    return g_rrho, g_gfn, n_imag


def parse_vibspectrum(path):
    freqs = []
    try:
        with Path(path).open(errors="ignore") as arq:
            for line in arq:
                parts = line.split()
                if len(parts) < 3 or not parts[0].isdigit():
                    continue
                token = parts[2] if parts[1].isalpha() else parts[1]
                x = to_float(token)
                if x is not None:
                    freqs.append(x)
    except OSError:
        pass
    return freqs


def read_xyz(path):
    try:
        lines = Path(path).read_text().splitlines()
        n = int(lines[0].split()[0])
        atoms = []
        for line in lines[2:2 + n]:
            p = line.split()
            atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        return atoms if len(atoms) == n else None
    except (OSError, ValueError, IndexError):
        return None


def distance_profile(atoms):
    """Distâncias por par de elementos, ordenadas: invariante a rotação,
    translação e troca de átomos iguais (ex.: os H das águas)."""
    prof = {}
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            key = tuple(sorted((atoms[i][0], atoms[j][0])))
            d = math.dist(atoms[i][1:], atoms[j][1:])
            prof.setdefault(key, []).append(d)
    for key in prof:
        prof[key].sort()
    return prof


def profile_rms(pa, pb):
    if pa.keys() != pb.keys():
        return float("inf")
    tot, n = 0.0, 0
    for key in pa:
        a, b = pa[key], pb[key]
        if len(a) != len(b):
            return float("inf")
        tot += sum((x - y) ** 2 for x, y in zip(a, b))
        n += len(a)
    return math.sqrt(tot / n) if n else 0.0


# ---------------------------------------------------------------- ensemble

def load_conformers(mol, species, folder, src_dir, source, imag_cutoff):
    rows = [r for r in read_csv(src_dir / mol / folder / "{0}_conformer_results.csv".format(species))
            if r.get("status") == "VALID"]
    confs = []
    for r in rows:
        conf_dir = src_dir / mol / folder / r["conformer"]
        e_orca = to_float(r.get("E_ORCA"))
        charges = {k: to_float(r.get(k)) for k in ("missing_atom_charge", "bonded_atom_charge", "bond_order")}
        notes = []
        reopt = conf_dir / "reopt" / "result.json"
        if reopt.exists():
            # Confôrmero reotimizado por reopt_imag.py: usa a geometria, o ohess
            # e o single point novos.
            try:
                res = json.loads(reopt.read_text())
            except (OSError, ValueError):
                res = None
            if res is not None:
                conf_dir = conf_dir / "reopt"
                e_orca = to_float(res.get("E_ORCA"))
                charges = {k: to_float(res.get(k)) for k in charges}
                notes.append("reoptimized")
                if res.get("proton_transfer") != "OK":
                    notes.append("reopt_proton_transfer_{0}".format(res.get("proton_transfer")))
                    e_orca = None
        g_rrho, g_gfn, n_imag_thermo = parse_ohess(conf_dir / "o_{0}.out".format(species))
        freqs = parse_vibspectrum(conf_dir / "vibspectrum")
        nonzero = [f for f in freqs if abs(f) > 1e-3]
        n_imag = sum(1 for f in nonzero if f < -imag_cutoff)
        item = {
            "Molecule": mol, "species": species, "source": source, "conformer": r["conformer"],
            "E_ORCA": e_orca, "G_RRHO": g_rrho,
            "G_i": (e_orca + g_rrho) if (e_orca is not None and g_rrho is not None) else None,
            "E_GFN": (g_gfn - g_rrho) if (g_gfn is not None and g_rrho is not None) else None,
            "G_GFN": g_gfn,
            "n_imag": n_imag if freqs else n_imag_thermo,
            "lowest_freq": min(nonzero) if nonzero else None,
            "duplicate_of": "", "used": False, "weight": 0.0,
            "missing_atom_charge": charges["missing_atom_charge"],
            "bonded_atom_charge": charges["bonded_atom_charge"],
            "bond_order": charges["bond_order"],
            "notes": notes,
            "_xyz": conf_dir / "{0}_cluster_opt.xyz".format(species),
        }
        if item["G_i"] is None:
            item["notes"].append("missing_G_RRHO" if g_rrho is None else "missing_E_ORCA")
        if g_gfn is None:
            item["notes"].append("missing_G_GFN")
        if item["n_imag"] is None:
            item["notes"].append("no_frequency_data")
        confs.append(item)
    return confs


def build_ensemble(confs, temperature):
    rt = KB_EH * temperature
    candidates = [c for c in confs if c["G_i"] is not None]
    clean = [c for c in candidates if not c["n_imag"]]
    fallback = False
    n_imag_removed = 0
    if clean:
        for c in candidates:
            if c["n_imag"]:
                c["notes"].append("imag_freq_removed")
                n_imag_removed += 1
        candidates = clean
    elif candidates:
        # Todos os confôrmeros da espécie têm modo imaginário: mantém todos,
        # marcados, para não perder a molécula (ex.: h3o+ com 1 água).
        fallback = any(c["n_imag"] for c in candidates)
        for c in candidates:
            if c["n_imag"]:
                c["notes"].append("imag_freq_kept_no_alternative")
    candidates.sort(key=lambda c: c["G_i"])

    kept, n_dup = [], 0
    for c in candidates:
        atoms = read_xyz(c["_xyz"])
        c["_prof"] = distance_profile(atoms) if atoms else None
        dup = None
        for k in kept:
            if abs(c["E_ORCA"] - k["E_ORCA"]) * EH_TO_KCAL >= DUP_DE_KCAL:
                continue
            if c["_prof"] is None or k["_prof"] is None:
                continue
            if profile_rms(c["_prof"], k["_prof"]) < DUP_RMS_ANG:
                dup = k
                break
        if dup is not None:
            c["duplicate_of"] = dup["conformer"]
            c["notes"].append("duplicate")
            n_dup += 1
        else:
            kept.append(c)

    if not kept:
        return None, {"n_valid": len(confs), "n_imag": n_imag_removed, "n_dup": n_dup, "n_used": 0, "fallback": fallback}

    g_min = kept[0]["G_i"]
    boltz = [math.exp(-(c["G_i"] - g_min) / rt) for c in kept]
    z = sum(boltz)
    for c, b in zip(kept, boltz):
        c["used"] = True
        c["weight"] = b / z
    g_ens = g_min - rt * math.log(z)

    def wavg(key):
        pairs = [(c["weight"], c[key]) for c in kept if c[key] is not None]
        wsum = sum(w for w, _ in pairs)
        return sum(w * v for w, v in pairs) / wsum if pairs and wsum > 0 else None

    def wavg_all(key):
        # energias: só vale se todos os confôrmeros usados têm o valor
        if any(c[key] is None for c in kept):
            return None
        return sum(c["weight"] * c[key] for c in kept)

    g_gfn_avg = wavg_all("G_GFN")
    minus_ts = rt * sum(c["weight"] * math.log(c["weight"]) for c in kept if c["weight"] > 0)

    summary = {
        "E_ORCA": wavg_all("E_ORCA"), "E_GFN": wavg_all("E_GFN"),
        "G_GFN": None if g_gfn_avg is None else g_gfn_avg + minus_ts,
        "G": g_ens, "fallback": fallback, "n_valid": len(confs), "n_imag": n_imag_removed, "n_dup": n_dup, "n_used": len(kept),
        "missing_atom_charge": wavg("missing_atom_charge"),
        "bonded_atom_charge": wavg("bonded_atom_charge"),
        "bond_order": wavg("bond_order"),
    }
    return summary, None


def reopt_plan(confs, window_kcal):
    """Confôrmeros com modo imaginário, sem duplicatas, até window_kcal do
    menor G_i da espécie. Devolve (lista_plano, n_imag, n_imag_unicos)."""
    cands = sorted((c for c in confs if c["G_i"] is not None), key=lambda c: c["G_i"])
    unique = []
    for c in cands:
        atoms = read_xyz(c["_xyz"])
        c["_prof"] = distance_profile(atoms) if atoms else None
        is_dup = False
        for k in unique:
            if abs(c["E_ORCA"] - k["E_ORCA"]) * EH_TO_KCAL >= DUP_DE_KCAL:
                continue
            if c["_prof"] is not None and k["_prof"] is not None and profile_rms(c["_prof"], k["_prof"]) < DUP_RMS_ANG:
                is_dup = True
                break
        if not is_dup:
            unique.append(c)
    n_imag = sum(1 for c in cands if c["n_imag"])
    imag_unique = [c for c in unique if c["n_imag"]]
    if not unique:
        return [], n_imag, 0
    g_min = unique[0]["G_i"]
    plan = []
    for c in imag_unique:
        dg = (c["G_i"] - g_min) * EH_TO_KCAL
        if dg <= window_kcal:
            plan.append((c, dg))
    return plan, n_imag, len(imag_unique)


def restrained_species(b_dir):
    out = set()
    if b_dir is None:
        return out
    for r in read_csv(b_dir / "all_dissociation_status_B.csv"):
        out.add((r["Molecule"], r["species"]))
    return out


def final_status_rows(result_rows, notebook_rows, status_a, status_b):
    """Status final por molécula, a partir do ensemble e dos status de A e B."""
    by_a = {r["Molecule"]: r for r in status_a}
    by_b = {(r["Molecule"], r["species"]): r for r in status_b}
    out = []
    for row, nb in zip(result_rows, notebook_rows):
        mol = row["Molecule"]
        a = by_a.get(mol, {})
        final = {
            "Molecule": mol, "status": row["status"],
            "acid_source": row["acid_source"], "base_source": row["base_source"],
            "Fora da validade": row["Fora da validade"],
        }
        notes = []
        for species, _ in SPECIES:
            n_a = a.get("{0}_proton_transfer".format(species)) or "0"
            final["{0}_valid_conformers".format(species)] = row["{0}_n_used".format(species)]
            if row["{0}_source".format(species)] == "B":
                b = by_b.get((mol, species), {})
                final["{0}_proton_transfer".format(species)] = b.get("still_proton_transfer") or "0"
                notes.append("{0}: fluxo B ({1} com transferência no A)".format(species, n_a))
                if b.get("status") != "VALID":
                    notes.append("{0}: status no fluxo B {1}".format(species, b.get("status") or "ausente"))
            else:
                final["{0}_proton_transfer".format(species)] = n_a
        if row["status"] == "VALID":
            missing = [k for k in NOTEBOOK_HEADER if nb.get(k) == "NA"]
            if missing:
                final["status"] = "FAILED_MISSING_VALUES"
                notes.append("NA em " + ", ".join(missing))
        else:
            empty = [s for s, _ in SPECIES if not row["{0}_n_used".format(s)]]
            notes.append("sem ensemble: " + "+".join(empty))
            notes.append("fluxo A: {0}{1}".format(a.get("status", "ausente"), " ({0})".format(a["notes"]) if a.get("notes") else ""))
        if row["imag_kept_no_alternative"] != "não":
            notes.append("só confôrmeros com freq. imaginária: " + row["imag_kept_no_alternative"])
        final["notes"] = "; ".join(notes)
        out.append(final)
    return out


def fmt(x, nd=10):
    return "NA" if x is None else ("{0:.%dg}" % nd).format(x) if isinstance(x, float) else x


def backup_existing(path):
    if path.exists():
        stamp = time.strftime("%Y%m%d_%H%M%S")
        move(str(path), str(path.with_name("{0}_bak_{1}{2}".format(path.stem, stamp, path.suffix))))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--serie", required=True, help="pasta da série no fluxo A (ex.: series/1agua)")
    parser.add_argument("--b", help="pasta do fluxo B da mesma série (ex.: series/1agua_B)")
    parser.add_argument("--temperature", type=float, default=298.15)
    parser.add_argument("--imag-cutoff", type=float, default=20.0, help="cm⁻¹; modos abaixo de -corte contam como imaginários")
    parser.add_argument("--out-of-validity", nargs="*",
                        help="lista mol:especie fora da validade; padrão: bases do fluxo B + bzh+:acid")
    parser.add_argument("--dry-run", action="store_true", help="calcula e mostra o resumo, sem gravar nada")
    parser.add_argument("--reopt-plan", type=float, metavar="KCAL",
                        help="só conta os confôrmeros com modo imaginário (sem duplicatas) até KCAL kcal/mol do mínimo "
                             "da espécie e grava etapa2/reopt_plan.csv; não calcula o ensemble")
    parser.add_argument("--sec-per-conf", type=float, default=10.0,
                        help="segundos por confôrmero (xtb opt + ohess + ORCA) para a estimativa de tempo; padrão 10")
    args = parser.parse_args()

    serie = Path(args.serie).resolve()
    b_dir = Path(args.b).resolve() if args.b else None
    if b_dir is not None and not (b_dir / "all_dissociation_status_B.csv").exists():
        raise SystemExit("não achei all_dissociation_status_B.csv em {0}".format(b_dir))

    in_b = restrained_species(b_dir)
    if args.out_of_validity is not None:
        invalid = set(tuple(x.split(":", 1)) for x in args.out_of_validity)
    else:
        invalid = {(m, s) for m, s in in_b if s == "base"}
        if ("bzh+", "acid") in in_b:
            invalid.add(("bzh+", "acid"))

    molecules = sorted(r["Molecule"] for r in read_csv(serie / "all_dissociation_status.csv"))
    if not molecules:
        raise SystemExit("não achei all_dissociation_status.csv em {0}".format(serie))

    if args.reopt_plan is not None:
        plan_rows = []
        tot = {"imag": 0, "imag_unique": 0, "plan": 0, "species_all_imag": 0}
        for mol in molecules:
            for species, folder in SPECIES:
                use_b = (mol, species) in in_b
                src_dir, source = (b_dir, "B") if use_b else (serie, "A")
                confs = load_conformers(mol, species, folder, src_dir, source, args.imag_cutoff)
                plan, n_imag, n_imag_u = reopt_plan(confs, args.reopt_plan)
                tot["imag"] += n_imag
                tot["imag_unique"] += n_imag_u
                tot["plan"] += len(plan)
                valid = [c for c in confs if c["G_i"] is not None]
                if valid and all(c["n_imag"] for c in valid):
                    tot["species_all_imag"] += 1
                for c, dg in plan:
                    plan_rows.append({"Molecule": mol, "species": species, "source": source, "conformer": c["conformer"],
                                      "lowest_freq": fmt(c["lowest_freq"]), "dG_to_min (kcal/mol)": "{0:.3f}".format(dg)})
        hours = tot["plan"] * args.sec_per_conf / 3600.0
        print("OK: {0}: confôrmeros com modo imaginário {1}; sem duplicatas {2}; até {3} kcal/mol do mínimo {4}".format(
            serie.name, tot["imag"], tot["imag_unique"], args.reopt_plan, tot["plan"]))
        print("OK: espécies em que todos os confôrmeros têm modo imaginário: {0}".format(tot["species_all_imag"]))
        print("OK: estimativa a {0:.0f} s por confôrmero (1 reotimização): {1:.1f} h; com 2 tentativas, até {2:.1f} h".format(
            args.sec_per_conf, hours, 2 * hours))
        if not args.dry_run:
            out_dir = serie / "etapa2"
            out_dir.mkdir(exist_ok=True)
            path = out_dir / "reopt_plan.csv"
            backup_existing(path)
            with path.open("w", newline="") as arq:
                writer = csv.DictWriter(arq, fieldnames=["Molecule", "species", "source", "conformer", "lowest_freq", "dG_to_min (kcal/mol)"])
                writer.writeheader()
                writer.writerows(plan_rows)
            print("OK: {0}".format(path))
        return

    conf_rows, result_rows, notebook_rows = [], [], []
    totals = {"imag": 0, "dup": 0, "used": 0, "valid": 0}
    lowest = []
    fallbacks = []
    for mol in molecules:
        row = {k: "NA" for k in RESULT_HEADER}
        row["Molecule"] = mol
        row["Temperature (K)"] = args.temperature
        summaries = {}
        for species, folder in SPECIES:
            use_b = (mol, species) in in_b
            src_dir, source = (b_dir, "B") if use_b else (serie, "A")
            confs = load_conformers(mol, species, folder, src_dir, source, args.imag_cutoff)
            summary, empty = build_ensemble(confs, args.temperature)
            info = summary or empty
            row["{0}_source".format(species)] = source
            row["{0}_n_valid".format(species)] = info["n_valid"]
            row["{0}_n_imag_removed".format(species)] = info["n_imag"]
            row["{0}_n_duplicates".format(species)] = info["n_dup"]
            row["{0}_n_used".format(species)] = info["n_used"]
            totals["imag"] += info["n_imag"]
            totals["dup"] += info["n_dup"]
            totals["used"] += info["n_used"]
            totals["valid"] += info["n_valid"]
            summaries[species] = summary
            if info.get("fallback"):
                fallbacks.append("{0}:{1}".format(mol, species))
            lowest.extend(c["lowest_freq"] for c in confs if c["lowest_freq"] is not None and c["G_i"] is not None)
            for c in confs:
                out = {k: c.get(k) for k in CONF_HEADER}
                out["used"] = "yes" if c["used"] else "no"
                out["notes"] = "; ".join(c["notes"])
                conf_rows.append({k: fmt(v) if isinstance(v, float) or v is None else v for k, v in out.items()})

        acid, base = summaries["acid"], summaries["base"]
        if acid:
            row["G_acid (Eh)"] = fmt(acid["G"], 12)
            row["<ACIDcalc_missing_atom_charge>"] = fmt(acid["missing_atom_charge"])
            row["<ACIDcalc_bonded_atom_charge>"] = fmt(acid["bonded_atom_charge"])
            row["<Delta_wbo>"] = fmt(acid["bond_order"])
        if base:
            row["G_base (Eh)"] = fmt(base["G"], 12)
            row["<BASEcalc_bonded_atom_charge>"] = fmt(base["bonded_atom_charge"])
        if acid and base:
            row["DeltaG_base_minus_acid (kcal/mol)"] = "{0:.3f}".format((base["G"] - acid["G"]) * EH_TO_KCAL)
            row["status"] = "VALID"
        else:
            row["status"] = "FAILED_NO_ACID_ENSEMBLE" if not acid else "FAILED_NO_BASE_ENSEMBLE"
        kept = [s for s, _ in SPECIES if "{0}:{1}".format(mol, s) in fallbacks]
        row["imag_kept_no_alternative"] = "+".join(kept) if kept else "não"
        flagged = [s for s, _ in SPECIES if (mol, s) in invalid]
        row["Fora da validade"] = "sim ({0})".format("+".join(flagged)) if flagged else "não"
        result_rows.append(row)

        nb = {
            "Molecule": mol, "Temperature (K)": args.temperature,
            "N acid conformers": row["acid_n_used"], "N base conformers": row["base_n_used"],
            "Restrained species": "+".join(s for s, _ in SPECIES if (mol, s) in in_b),
            "Fora da validade": row["Fora da validade"],
        }
        for species, label in (("acid", "ACID"), ("base", "BASE")):
            data = summaries[species] or {}
            nb["<{0} Energy>".format(label)] = fmt(data.get("E_ORCA"), 15)
            nb["<{0} GFN>".format(label)] = fmt(data.get("E_GFN"), 15)
            nb["<{0} GFN GIBBS>".format(label)] = fmt(data.get("G_GFN"), 15)
        for key in ("<ACIDcalc_missing_atom_charge>", "<ACIDcalc_bonded_atom_charge>",
                    "<BASEcalc_bonded_atom_charge>", "<Delta_wbo>"):
            nb[key] = row[key]
        notebook_rows.append(nb)

    final_rows = final_status_rows(
        result_rows, notebook_rows, read_csv(serie / "all_dissociation_status.csv"),
        read_csv(b_dir / "all_dissociation_status_B.csv") if b_dir is not None else [])

    n_valid = sum(1 for r in result_rows if r["status"] == "VALID")
    n_flag = sum(1 for r in result_rows if r["Fora da validade"] != "não")
    print("OK: {0}: {1} moléculas, {2} com ensemble completo, {3} fora da validade".format(serie.name, len(result_rows), n_valid, n_flag))
    print("OK: confôrmeros válidos {valid}; removidos por freq. imaginária {imag}; duplicatas {dup}; usados {used}".format(**totals))
    bins = [(None, -200), (-200, -100), (-100, -50), (-50, -20), (-20, None)]
    labels = ["< -200", "-200 a -100", "-100 a -50", "-50 a -20", ">= -20 (sem imag.)"]
    counts = []
    for lo, hi in bins:
        counts.append(sum(1 for f in lowest if (lo is None or f >= lo) and (hi is None or f < hi)))
    print("OK: menor frequência de cada confôrmero (cm⁻¹): " + "; ".join("{0}: {1}".format(l, n) for l, n in zip(labels, counts)))
    incomplete = [r["Molecule"] for r in notebook_rows if "NA" in r.values()]
    print("OK: linhas completas para os notebooks: {0} de {1}".format(len(notebook_rows) - len(incomplete), len(notebook_rows)))
    if incomplete:
        print("AVISO: linhas com NA no CSV dos notebooks: {0}".format(", ".join(incomplete)))
    if fallbacks:
        print("AVISO: espécies em que TODOS os confôrmeros têm modo imaginário (mantidos e marcados): {0}".format(", ".join(fallbacks)))
    for r in result_rows:
        if r["status"] != "VALID":
            print("FAILED: {0}: {1}".format(r["Molecule"], r["status"]))
    for r in result_rows:
        if r["Fora da validade"] != "não":
            print("FORA_DA_VALIDADE: {0}: {1}".format(r["Molecule"], r["Fora da validade"]))
    sources_b = sorted("{0}:{1}".format(m, s) for m, s in in_b)
    if sources_b:
        print("OK: espécies tiradas do fluxo B: {0}".format(", ".join(sources_b)))

    if args.dry_run:
        print("DRY_RUN: nada foi gravado; sem --dry-run os CSVs vão para {0} e {1}".format(serie / "etapa2", serie / "FINAL"))
        return

    out_dir = serie / "etapa2"
    out_dir.mkdir(exist_ok=True)
    final_dir = serie / "FINAL"
    final_dir.mkdir(exist_ok=True)
    for path, header, rows in ((out_dir / "ensemble_conformers.csv", CONF_HEADER, conf_rows),
                               (out_dir / "ensemble_results.csv", RESULT_HEADER, result_rows),
                               (out_dir / "all_dissociation_results_etapa2.csv", NOTEBOOK_HEADER, notebook_rows),
                               (final_dir / "all_dissociation_results.csv", NOTEBOOK_HEADER, notebook_rows),
                               (final_dir / "all_dissociation_status.csv", FINAL_STATUS_HEADER, final_rows)):
        backup_existing(path)
        with path.open("w", newline="") as arq:
            writer = csv.DictWriter(arq, fieldnames=header)
            writer.writeheader()
            writer.writerows(rows)
        print("OK: {0}".format(path))


if __name__ == "__main__":
    main()
