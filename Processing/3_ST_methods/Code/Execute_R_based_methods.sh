#!/bin/bash

# This shell script executes R-based deconvolution methods for all removal scenarios
# in parallel. It dynamically detects the number of sc-ref datasets available per scenario.

# Argument:
# $1: index of ST dataset (e.g., 1)

z=$1

base_renv="/project/pocoa/Share/cgrasso/20210701_RobustnessEvaluation/Processing"
st="2_Simulating_ST_data/Results/Spatial_Data/"
st_methods="3_ST_methods/Code"

scenarios=(rm0 rm1 rm2 rm3 rm5 rm10 rm11)

mkdir -p logs

for scenario in "${scenarios[@]}"; do
  echo "▶ Running R deconvolution methods for scenario: $scenario"

  sc_ref="1_Generate_sc_ref_data/Results/${scenario}/"
  decon_results="3_ST_methods/Results/${scenario}/"

  # Dynamically count how many sc.ref.data.X.rds files exist
  ref_count=$(ls "$base_renv/$sc_ref"sc.ref.data.*.rds 2>/dev/null | wc -l)

  if [ "$ref_count" -eq 0 ]; then
    echo "⚠ No reference datasets found for $scenario — skipping."
    continue
  fi

  for i in $(seq 1 "$ref_count"); do
    x="${scenario}_${i}_${z}"

    (
      cd "$base_renv" && Rscript "$st_methods/CARD.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/CARD_$x.txt 2>&1 &

    (
      cd "$base_renv" && Rscript "$st_methods/RCTD.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/RCTD_$x.txt 2>&1 &

    (
      cd "$base_renv" && Rscript "$st_methods/Seurat.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/Seurat_$x.txt 2>&1 &

    (
      cd "$base_renv" && Rscript "$st_methods/SPOTlight.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/SPOTlight_$x.txt 2>&1 &

    (
      cd "$base_renv" && Rscript "$st_methods/SCDC.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/SCDC_$x.txt 2>&1 &

    (
      cd "$base_renv" && Rscript "$st_methods/MuSiC.R" $z $i "$st" "$sc_ref" "$decon_results"
    ) > logs/MuSiC_$x.txt 2>&1 &
  done
done

wait
echo "✅ All R-based deconvolution methods launched for all scenarios."
