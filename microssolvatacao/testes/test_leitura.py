#!/usr/bin/env python3
"""Teste da leitura dos resultados, sem xtb, CREST nem ORCA.

Copia testes/dados/ para uma pasta temporária, roda os scripts como um usuário
rodaria e compara com testes/esperado/. Só usa a biblioteca padrão do Python.

    python3 microssolvatacao/testes/test_leitura.py
"""

import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
AQUI = Path(__file__).resolve().parent
SCRIPTS = AQUI.parent / "scripts"
DADOS = AQUI / "dados"
ESPERADO = AQUI / "esperado"
MOLECULAS = ("hno3", "uronium+")


def carregar_principal():
    spec = importlib.util.spec_from_file_location("calc_main", SCRIPTS / "calc_Ener_Micro_nConf.py")
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


def rodar(script, *args, cwd=None):
    """Roda um script sem ORCA_PATH definido; nada aqui pode precisar do ORCA."""
    env = {k: v for k, v in os.environ.items() if k != "ORCA_PATH"}
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    return subprocess.run([sys.executable, str(SCRIPTS / script)] + [str(a) for a in args],
                          cwd=str(cwd) if cwd else None, env=env, encoding="utf-8",
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def ler_csv(caminho):
    with Path(caminho).open(newline="", encoding="utf-8") as arq:
        return list(csv.DictReader(arq))


def montar_csv_de_conformeros(m, pasta_molecula, especie):
    """Relê os arquivos de saída de cada confôrmero, como o fluxo A faz no fim."""
    pasta = pasta_molecula / ("ACIDcalc" if especie == "acid" else "BASEcalc")
    atom_map = m.load_atom_map(pasta_molecula / "BASEcalc")
    linhas = []
    for conf in sorted(p for p in pasta.glob(especie + "_conf_*") if p.is_dir()):
        dados = m.collect_conformer_energies(conf, especie, atom_map=atom_map)
        dados["conformer"] = conf.name
        linhas.append(dados)
    m.write_conformer_results(pasta, especie, linhas)


class TesteLeitura(unittest.TestCase):
    maxDiff = None

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        raiz = Path(cls.tmp.name) / "dados"
        shutil.copytree(DADOS, raiz)
        cls.raiz, cls.serie, cls.b = raiz, raiz / "1agua", raiz / "1agua_B"
        cls.m = carregar_principal()
        for mol in MOLECULAS:
            for especie in ("acid", "base"):
                montar_csv_de_conformeros(cls.m, cls.serie / mol, especie)
        montar_csv_de_conformeros(cls.m, cls.b / "hno3", "acid")

        for script, args, cwd in (
            ("calc_Ener_Micro_nConf.py", ["--summary-only"], cls.serie),
            ("calc_Ener_Micro_nConf_B.py", ["--source", cls.serie, "--dest", cls.b, "--summary-only"], None),
            ("etapa2_ensemble.py", ["--serie", cls.serie, "--b", cls.b, "--reopt-plan", "3"], None),
            ("etapa2_ensemble.py", ["--serie", cls.serie, "--b", cls.b], None),
        ):
            r = rodar(script, *args, cwd=cwd)
            if r.returncode != 0:
                raise AssertionError("{0} falhou:\n{1}".format(script, r.stdout))

    def comparar(self, obtido, esperado):
        a, b = ler_csv(obtido), ler_csv(ESPERADO / esperado)
        self.assertEqual(len(a), len(b))
        for linha_a, linha_b in zip(a, b):
            self.assertEqual(list(linha_a), list(linha_b))
            for coluna, valor in linha_b.items():
                onde = "{0}: {1} {2}, coluna {3}".format(
                    esperado, linha_b["Molecule"], linha_b.get("conformer", ""), coluna)
                try:
                    numero = float(valor)
                except ValueError:
                    self.assertEqual(linha_a[coluna], valor, onde)
                else:
                    self.assertAlmostEqual(float(linha_a[coluna]), numero, delta=1e-7, msg=onde)

    def test_fluxo_A(self):
        self.comparar(self.serie / "all_dissociation_status.csv", "fluxo_A_status.csv")
        self.comparar(self.serie / "all_dissociation_results.csv", "fluxo_A_results.csv")

    def test_fluxo_B(self):
        self.comparar(self.b / "all_dissociation_status_B.csv", "fluxo_B_status.csv")
        self.comparar(self.b / "all_dissociation_results_B.csv", "fluxo_B_results.csv")

    def test_ensemble_por_conformero(self):
        self.comparar(self.serie / "etapa2" / "ensemble_conformers.csv", "ensemble_conformers.csv")

    def test_resultado_final(self):
        self.comparar(self.serie / "FINAL" / "all_dissociation_results.csv", "final_results.csv")
        self.comparar(self.serie / "FINAL" / "all_dissociation_status.csv", "final_status.csv")

    def test_transferencia_de_proton(self):
        # NH2-: a base arranca um H da água; no HNO3, a água leva o H do ácido.
        nh3 = self.raiz / "nh3_transferencia"
        hno3 = self.serie / "hno3" / "ACIDcalc"
        restrito = self.b / "hno3" / "ACIDcalc"
        checar = self.m.check_proton_transfer
        self.assertEqual(checar(nh3 / "base_cluster_opt.xyz", nh3 / "base_isolated_opt.xyz")[0], "TRANSFER")
        self.assertEqual(checar(hno3 / "acid_conf_01" / "acid_cluster_opt.xyz", hno3 / "acid_isolated_opt.xyz")[0], "TRANSFER")
        self.assertEqual(checar(restrito / "acid_conf_01" / "acid_cluster_opt.xyz", restrito / "acid_isolated_opt.xyz")[0], "OK")

    def test_atomo_removido(self):
        for mol in MOLECULAS:
            base = self.serie / mol / "BASEcalc"
            mapa = self.m.detect_removed_hydrogen(base / "acid_isolated_opt.xyz", base / "deprotonated_selected.xyz")
            self.assertEqual(mapa, json.loads((DADOS / "1agua" / mol / "BASEcalc" / "atom_map.json").read_text()))

    def test_preparacao_do_fluxo_B(self):
        destino = Path(self.tmp.name) / "B_novo"
        r = rodar("calc_Ener_Micro_nConf_B.py", "--source", self.serie, "--dest", destino, "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout)
        for nome in ("constrain.inp", "crest_start_restrained.xyz"):
            self.assertEqual((destino / "hno3" / "ACIDcalc" / nome).read_text(),
                             (DADOS / "1agua_B" / "hno3" / "ACIDcalc" / nome).read_text())

    def test_preparacao_da_reotimizacao_e_da_recuperacao(self):
        r = rodar("reopt_imag.py", "--serie", self.serie, "--b", self.b, "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertIn("uronium+ base base_conf_07", r.stdout)
        r = rodar("recover_base_solvator.py", "--calc", self.serie, "--only", "hno3", "--dry-run")
        self.assertEqual(r.returncode, 0, r.stdout)
        self.assertNotIn("FAILED", r.stdout)

    def test_opcoes_obrigatorias(self):
        vazia = Path(self.tmp.name) / "vazia"
        vazia.mkdir()
        r = rodar("calc_Ener_Micro_nConf.py", cwd=vazia)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--nsolv", r.stdout)
        r = rodar("calc_Ener_Micro_nConf.py", "--nsolv", "1", cwd=vazia)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("ORCA_PATH", r.stdout)


if __name__ == "__main__":
    unittest.main()
