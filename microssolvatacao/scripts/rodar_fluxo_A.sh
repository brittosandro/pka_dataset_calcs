#!/usr/bin/env bash
# Roda o fluxo A (calc_Ener_Micro_nConf.py) molécula por molécula, com retomada.
# Uso:  export ORCA_PATH=/caminho/completo/do/orca
#       bash rodar_fluxo_A.sh <pasta com os .xyz> <número de águas>
#
# O script de cálculo sozinho recomeça do zero se for interrompido. Aqui, cada
# molécula terminada ganha o arquivo <molécula>/rodada_ok.txt e é pulada na
# próxima vez. Uma molécula interrompida no meio é movida para
# ../incompletas/ (nada é apagado) e refeita desde o início.
# "Terminada" não quer dizer "válida": veja o all_dissociation_status.csv.

if [ $# -ne 2 ] || ! ls -- "$1"/*.xyz >/dev/null 2>&1 || ! [[ "$2" =~ ^[0-9]+$ ]]; then
    echo "Uso: bash rodar_fluxo_A.sh <pasta com os .xyz> <número de águas>"
    exit 1
fi
if [[ "$ORCA_PATH" != /* ]] || [ ! -x "$ORCA_PATH" ]; then
    echo "ERRO: defina ORCA_PATH com o caminho completo do ORCA"
    exit 1
fi
CALC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/calc_Ener_Micro_nConf.py"
NSOLV="$2"
cd "$1" || exit 1
trap 'echo "INTERROMPIDO: rode o mesmo comando para continuar"; exit 130' INT TERM

# Só aceita uma pasta que começou por aqui, para nunca mexer nos resultados antigos.
if [ ! -f rodada_iniciada.txt ]; then
    if ls -d -- */ACIDcalc >/dev/null 2>&1; then
        echo "ERRO: $1 já tem resultados de outra rodada; use uma pasta nova"
        exit 1
    fi
    echo "nsolv=$NSOLV $(date)" > rodada_iniciada.txt
elif ! grep -q "^nsolv=$NSOLV " rodada_iniciada.txt; then
    echo "ERRO: esta pasta foi iniciada com outro número de águas: $(cat rodada_iniciada.txt)"
    exit 1
fi

total=$(ls -- *.xyz | wc -l)
i=0
for f in *.xyz; do
    mol="${f%.xyz}"
    i=$((i + 1))
    if [ -f "$mol/rodada_ok.txt" ]; then
        echo "PULADA: [$i/$total] $mol (já terminada)"
        continue
    fi
    if [ -d "$mol" ]; then
        mkdir -p ../incompletas
        mv -- "$mol" "../incompletas/${mol}_$(date +%Y%m%d_%H%M%S)" || exit 1
    fi
    echo "INICIO: [$i/$total] $mol $(date '+%d/%m %H:%M')"
    if ! python3 -u "$CALC" --nsolv "$NSOLV" --only "$f"; then
        echo "PAROU em $mol: rode o mesmo comando para continuar"
        exit 1
    fi
    [ -d "$mol" ] && date > "$mol/rodada_ok.txt"
done

python3 "$CALC" --summary-only || exit 1
echo "OK: fluxo A terminado. Moléculas sem status VALID:"
awk -F, 'NR > 1 && $6 != "VALID" {print "  " $1 ": " $6}' all_dissociation_status.csv
