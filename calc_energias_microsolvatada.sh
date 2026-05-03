#!/bin/bash

ORCA_EXE="/home/sandro/binarios/orca601/orca"
NPROCS=6
MAXCORE=8000
NSOLV=1

# =========================================================
# Função: cria input ORCA final
# =========================================================
criar_inputs_orca() {
    nome_arquivo=$1
    ultima_linha=$2

    cat > "$nome_arquivo" << EOF
! r2scan-3c
! DEFGRID2
! normalSCF
! smallprint printgap noloewdin
! NoSOSCF

%MaxCore $MAXCORE

%output
    print[P_BondOrder_M] 1
    print[P_Mayer] 1
    print[P_basis] 2
end

%pal
    nprocs $NPROCS
end

%cpcm
    smd true
    smdsolvent "WATER"
end

$ultima_linha
EOF
}

# =========================================================
# Função: cria input ORCA para SOLVATOR
# =========================================================
criar_input_solvator() {
    nome_arquivo=$1
    charge=$2
    mult=$3
    nsolv=$4
    geomfile=$5

    cat > "$nome_arquivo" << EOF
! XTB2 ALPB(WATER)

%pal
    nprocs $NPROCS
end

%solvator
    NSOLV $nsolv
end

* xyzfile $charge $mult $geomfile
EOF
}

# =========================================================
# Função: roda ORCA com tail opcional
# =========================================================
rodar_orca() {
    inpfile=$1
    outfile=$2

    "$ORCA_EXE" "$inpfile" > "$outfile" &
    pid=$!
    tail -f "$outfile" &
    tail_pid=$!

    wait $pid
    kill $tail_pid 2>/dev/null
}

# =========================================================
# Loop sobre os arquivos xyz
# =========================================================
for file in *.xyz; do
    [ -f "$file" ] || continue

    folder_name=$(basename "$file" .xyz)
    mkdir -p "$folder_name"
    cp "$file" "$folder_name/"
    cd "$folder_name" || exit

    # ==========================================
    # DETECÇÃO AUTOMÁTICA DE CARGA
    # ==========================================
    if [[ "$file" == *"+.xyz" ]]; then
        charge_acid=+1
        mult_acid=1
        charge_base=0
        mult_base=1
    elif [[ "$file" == *"-.xyz" ]]; then
        charge_acid=-1
        mult_acid=1
        charge_base=-2
        mult_base=1
    else
        charge_acid=0
        mult_acid=1
        charge_base=-1
        mult_base=1
    fi

    mkdir -p ACIDcalc BASEcalc
    mv "$file" ACIDcalc/

    # =====================================================
    # ETAPA DO ÁCIDO
    # =====================================================
    cd ACIDcalc || exit

    # 1) Pré-otimização do ácido isolado
    xtb "$file" --opt --alpb water --chrg "$charge_acid" > acid_opt1.out

    # 2) Otimização final do ácido isolado
    xtb xtbopt.xyz --opt tight --alpb water --chrg "$charge_acid" > acid_opt2.out

    # Guarda a geometria final do ácido isolado
    cp xtbopt.xyz acid_isolated_opt.xyz

    # 3) Hessiana/correções termoquímicas do ácido isolado
    xtb acid_isolated_opt.xyz --ohess --alpb water --chrg "$charge_acid" > acid_isolated_ohess.out

    # 4) Gera cluster do ácido com SOLVATOR
    criar_input_solvator "acid_solvator.inp" "$charge_acid" "$mult_acid" "$NSOLV" "acid_isolated_opt.xyz"
    "$ORCA_EXE" acid_solvator.inp > acid_solvator.out

    if [ ! -f acid_solvator.solvator.xyz ]; then
        echo "ERRO: cluster do ácido não foi gerado para $file"
        cd ../..
        continue
    fi

    # 5) Otimização do cluster do ácido
    xtb acid_solvator.solvator.xyz --opt tight --alpb water --chrg "$charge_acid" > acid_cluster_opt.out

    # Guarda a geometria final do cluster do ácido
    cp xtbopt.xyz acid_cluster_opt.xyz

    # 6) Hessiana/correções termoquímicas do cluster do ácido
    xtb acid_cluster_opt.xyz --ohess --alpb water --chrg "$charge_acid" > o_acid.out

    # 7) Single-point ORCA no cluster do ácido
    criar_inputs_orca "r2scan3c_acid.inp" "* xyzfile $charge_acid $mult_acid acid_cluster_opt.xyz"
    rodar_orca "r2scan3c_acid.inp" "r2scan3c_acid.out"

    # Copia ácido isolado otimizado para gerar a base
    cp acid_isolated_opt.xyz ../BASEcalc/

    cd ../BASEcalc || exit

    # =====================================================
    # ETAPA DA BASE
    # =====================================================

    # 1) Gera a base a partir do ácido isolado
    crest acid_isolated_opt.xyz --alpb water --chrg "$charge_acid" --deprotonate > deprotonate.out

    if [ ! -f deprotonated.xyz ]; then
        echo "ERRO: desprotonação falhou para $file"
        cd ../..
        continue
    fi

    # 2) Pré-otimização da base isolada
    xtb deprotonated.xyz --opt --alpb water --chrg "$charge_base" > base_opt1.out

    # 3) Otimização final da base isolada
    xtb xtbopt.xyz --opt tight --alpb water --chrg "$charge_base" > base_opt2.out

    # Guarda a geometria final da base isolada
    cp xtbopt.xyz base_isolated_opt.xyz

    # 4) Hessiana/correções termoquímicas da base isolada
    xtb base_isolated_opt.xyz --ohess --alpb water --chrg "$charge_base" > base_isolated_ohess.out

    # 5) Gera cluster da base com SOLVATOR
    criar_input_solvator "base_solvator.inp" "$charge_base" "$mult_base" "$NSOLV" "base_isolated_opt.xyz"
    "$ORCA_EXE" base_solvator.inp > base_solvator.out

    if [ ! -f base_solvator.solvator.xyz ]; then
        echo "ERRO: cluster da base não foi gerado para $file"
        cd ../..
        continue
    fi

    # 6) Otimização do cluster da base
    xtb base_solvator.solvator.xyz --opt tight --alpb water --chrg "$charge_base" > base_cluster_opt.out

    # Guarda a geometria final do cluster da base
    cp xtbopt.xyz base_cluster_opt.xyz

    # 7) Hessiana/correções termoquímicas do cluster da base
    xtb base_cluster_opt.xyz --ohess --alpb water --chrg "$charge_base" > o_base.out

    # 8) Single-point ORCA no cluster da base
    criar_inputs_orca "r2scan3c_base.inp" "* xyzfile $charge_base $mult_base base_cluster_opt.xyz"
    rodar_orca "r2scan3c_base.inp" "r2scan3c_base.out"

    cd ../..
done