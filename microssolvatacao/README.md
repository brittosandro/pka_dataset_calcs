# Microssolvatação e pKa

Scripts que calculam as energias da dissociação HA·(H2O)n → A⁻·(H2O)n + H⁺ com
n águas explícitas (n = 0, 1 ou 2) e o resto do solvente como contínuo.

Protocolo: geometria, busca de confôrmeros e frequências em GFN2-xTB/ALPB(água);
energia eletrônica em r2SCAN-3c/SMD(água). O resultado é a energia livre de
ensemble de cada ácido e de cada base.

## Testar sem instalar os programas de química

Só precisa de Python 3.8 ou mais novo, sem nenhum pacote extra. Na raiz do repositório:

```bash
python3 microssolvatacao/testes/test_leitura.py
```

O fim esperado é `Ran 9 tests` e `OK`. O teste confere:

- a leitura das energias, cargas e ordens de ligação nas saídas do xtb e do ORCA;
- a detecção de transferência de próton e a identificação do H removido;
- as restrições e a geometria inicial do fluxo B;
- a escolha dos confôrmeros a reotimizar;
- os resumos dos fluxos A e B e o ensemble final, com duplicatas e frequências imaginárias.

Ele trabalha numa cópia temporária dos dados e **não** refaz os cálculos quânticos.
Os arquivos usados estão descritos em [Dados do teste](#dados-do-teste).

## Programas usados

| Programa | Versão | Uso |
| --- | --- | --- |
| xtb | 6.7.1 | otimização e frequências (GFN2-xTB/ALPB) |
| CREST | 3.0.2 | desprotonação e busca de confôrmeros |
| ORCA | 6.0.1 | SOLVATOR e single point r2SCAN-3c/SMD |
| Python | 3.8 ou mais novo | scripts |

`xtb` e `crest` precisam estar no `PATH`. O ORCA é informado pela variável
`ORCA_PATH` ou pela opção `--orca`, sempre com o caminho completo. Os cálculos usam
6 processos e 2200 MB por processo no ORCA; para mudar, edite `procs` e `MaxC` em
`run_pipeline` (`calc_Ener_Micro_nConf.py`) e `PROCS` e `MAXCORE` no início dos
scripts `calc_Ener_Micro_nConf_B.py`, `recover_base_solvator.py` e `reopt_imag.py`.

## Scripts

Todos ficam em `scripts/` e devem continuar juntos, porque o fluxo B, a recuperação e
a reotimização usam as funções de `calc_Ener_Micro_nConf.py`.

| Script | O que faz |
| --- | --- |
| `calc_Ener_Micro_nConf.py` | Fluxo A: todo o protocolo; exclui das médias os confôrmeros com transferência de próton |
| `rodar_fluxo_A.sh` | Roda o fluxo A molécula por molécula, com retomada |
| `recover_base_solvator.py` | Recupera as bases em que o SOLVATOR falhou |
| `calc_Ener_Micro_nConf_B.py` | Fluxo B: recalcula com o próton restrito as espécies que o transferiram |
| `reopt_imag.py` | Reotimiza os confôrmeros com frequência imaginária |
| `etapa2_ensemble.py` | Energia livre de ensemble e resultado final |

Use `--help` em qualquer script Python para ver todas as opções.

## Ordem de execução

Exemplo com 1 água, a partir da raiz do repositório. Para outra série, mude `N`, `S` e
`B`. Rode um passo por vez.

```bash
export ORCA_PATH=/caminho/completo/do/orca
P=microssolvatacao/scripts
N=1
S=series/1agua
B=series/1agua_B

# 0. Pasta nova com as geometrias iniciais
mkdir -p $S
unzip -j PKA74.zip '*.xyz' -d $S

# 1. Fluxo A. Se for interrompido, rode a mesma linha de novo
bash $P/rodar_fluxo_A.sh $S $N

# 2. Recupera as bases em que o SOLVATOR falhou (não faz nada se não houver falha)
awk -F, '$6=="FAILED_MISSING_CONFORMER_CSV"{print $1}' $S/all_dissociation_status.csv | xargs -r python3 $P/recover_base_solvator.py --calc $S --only
(P=$(realpath $P); cd $S && python3 $P/calc_Ener_Micro_nConf.py --summary-only)

# 3. Fluxo B: espécies que transferiram próton
python3 $P/calc_Ener_Micro_nConf_B.py --source $S --dest $B

# 4. Lista os confôrmeros com frequência imaginária
python3 $P/etapa2_ensemble.py --serie $S --b $B --reopt-plan 3

# 5. Reotimiza esses confôrmeros. Se for interrompido, rode a mesma linha de novo
python3 $P/reopt_imag.py --serie $S --b $B

# 6. Ensemble final
python3 $P/etapa2_ensemble.py --serie $S --b $B
```

Com 0 água não há transferência entre soluto e água: pule os passos 2 e 3 e tire
`--b $B` dos passos 4 a 6. Faça o mesmo se o passo 3 disser que nenhuma espécie
transferiu próton.

O resultado fica em `$S/FINAL/all_dissociation_results.csv`, com o status de cada
molécula em `$S/FINAL/all_dissociation_status.csv`. O fluxo A com as 82 moléculas levou
cerca de 21 h com 1 água e 50 h com 2 águas.

A carga vem do nome do arquivo: `x+.xyz` é cátion, `x-.xyz` é ânion e `x.xyz` é neutro.

## Dados do teste

`testes/dados/` traz trechos de cálculos reais com 1 água:

| Pasta | Conteúdo |
| --- | --- |
| `1agua/uronium+` | todos os confôrmeros do ácido e da base, com duplicatas, uma reotimização e um confôrmero removido por frequência imaginária |
| `1agua/hno3` | o ácido no fluxo A, em que transferiu o próton para a água, e 2 dos 21 confôrmeros da base |
| `1agua_B/hno3` | o ácido no fluxo B, com o próton restrito |
| `nh3_transferencia` | uma base que arrancou um H da água |

As saídas `.out` foram cortadas e só têm as linhas que os scripts leem.

`testes/esperado/` traz os CSVs que o teste compara: os resumos dos fluxos A e B, o
ensemble confôrmero por confôrmero e o resultado final.

> **Atenção:** os valores da base do `hno3` em `testes/esperado/` usam só 2 dos 21
> confôrmeros, para o teste ficar pequeno. Eles **não** são resultados para citar.
