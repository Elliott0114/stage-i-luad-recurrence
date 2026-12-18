#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 2 || ! -d "$1" || -e "$2" ]]; then
    echo "Usage: bash reproduce.sh INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
export STUDY_INPUTS="$(cd "$1" && pwd -P)"
mkdir -p "$(dirname "$2")"
mkdir "$2"
out="$(cd "$2" && pwd -P)"
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
scratch=$(mktemp -d "$out/.working.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export RUN_TABLES="$scratch/tables" RUN_FIGURES="$out/figures"
export RUN_WORK="$scratch" MPLCONFIGDIR="$scratch/mpl"
mkdir "$RUN_TABLES" "$RUN_FIGURES"
rscript=${RSCRIPT:-Rscript}
python=${PYTHON:-python3}
run_r() {
    echo "Running $1"
    "$rscript" --vanilla "analysis/$1.R"
}
run_r expression
for step in panel audit benchmark clinical incidence profiles paired_changes counts slides transfer baselines concordance proteomics; do
    run_r "$step"
done
"$python" analysis/tissue_inputs.py
run_r tissue
run_r section
"$python" analysis/main_tables.py
for panel in clinical paired specimens discrimination clinical_supplement; do
    "$python" "figures/$panel.py"
done
"$python" analysis/supplement.py
"$python" analysis/reported.py
"$python" analysis/check.py
mv -- "$scratch"/{Table1.tsv,Table2.tsv,Supplementary_tables.xlsx,Additional_estimates.tsv} "$out/"
echo "Complete. Outputs are in $out"
