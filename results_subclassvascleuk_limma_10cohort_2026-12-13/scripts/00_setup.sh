#!/bin/bash
# Inputs of the subclassvascleuk rerun (Rachel, 2026-12-13): the 2026-12-09 subclassvasc run plus the leukocyte merge.
# subclassvascleuk = subclassvasc with B cell, T cell, macrophage and myeloid cell -> leukocyte (CL:0000738);
# microglia and deep-layer types stay separate (results_subclassvascleuk_2026-12-13/rowid).
#  - annotation_overlay/<c>: subclass file -> subclassvascleuk labels; class/family files and qc/ -> as the vasc run
#  - assets/: the vasc run's author map with Immune -> leukocyte (Micro stays microglial.cell); class map copied
#  - params.*.json: the vasc run's, Immune -> leukocyte in gemma_to_gemma_map (inert: label_map overrides it)
#  - code/: copy of the vasc run's code snapshot (same scripts), map paths repointed here, leukocyte display keys added
set -euo pipefail
ROOT=/space/grp/rschwartz/rschwartz; REPO=$ROOT/psychENCODE-reanalysis
V=$REPO/results_subclassvasc_limma_10cohort_2026-12-09
N=$REPO/results_subclassvascleuk_limma_10cohort_2026-12-13
L=$REPO/results_subclassvascleuk_2026-12-13/rowid
PY=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
mkdir -p $N/assets $N/annotation_overlay $N/code
for c in $(cat $V/cohorts_10.txt); do
  d=$N/annotation_overlay/$c; mkdir -p $d/predicted_celltypes
  ln -sfn $(readlink $V/annotation_overlay/$c/qc) $d/qc
  for X in class family; do ln -sfn $(readlink $V/annotation_overlay/$c/predicted_celltypes/${c}_${X}_cell_type.tsv) $d/predicted_celltypes/; done
  ln -sfn $L/$c/${c}_subclassvascleuk_cell_type.tsv $d/predicted_celltypes/${c}_subclass_cell_type.tsv
done
cp $V/assets/author_to_pipeline_map.class.json $N/assets/
cp $V/params.class.json $N/params.class.json
$PY -I - $V $N <<'PYEOF'
import json, sys
v, n = sys.argv[1:]
m = json.load(open(f"{v}/assets/author_to_pipeline_map.subclass.json"))
assert m["Immune"] == "macrophage" and m["Micro"] == "microglial.cell"
m["Immune"] = "leukocyte"
json.dump(m, open(f"{n}/assets/author_to_pipeline_map.subclass.json", "w"), indent=1)
p = json.load(open(f"{v}/params.subclass.json"))
p["gemma_to_gemma_map"]["Immune"] = "leukocyte"
p["label_map"] = f"{n}/assets/author_to_pipeline_map.subclass.json"
p["params_file"] = f"{n}/params.subclass.json"
json.dump(p, open(f"{n}/params.subclass.json", "w"), indent=1)
PYEOF
python3 -c "import json,sys; p=json.load(open(sys.argv[1])); p['params_file']=sys.argv[1]; json.dump(p,open(sys.argv[1],'w'),indent=1)" $N/params.class.json
rm -rf $N/code; cp -a $V/code $N/code; rm -f $N/code/patches.diff
cp $V/code/patches.diff $N/code/patches_subclassvasc.diff
cp $N/assets/*.json $N/code/rea/assets/
# repoint every subclassvasc-run path in the snapshot to this run
grep -rl "results_subclassvasc_limma_10cohort_2026-12-09" $N/code --include=*.py | xargs sed -i "s#results_subclassvasc_limma_10cohort_2026-12-09#results_subclassvascleuk_limma_10cohort_2026-12-13#g"
# leukocyte display and benchmark keys (benchmark F1 labels the immune subclass "Immune")
sed -i '0,/"macrophage": "Immune",/s//"macrophage": "Immune",\n        "leukocyte": "Immune",/' $N/code/rea/bin/utils.py
sed -i 's#"brain.vascular.cell": "Vascular", "smooth.muscle.cell": "SMC"#"brain.vascular.cell": "Vascular", "leukocyte": "Leukocyte", "smooth.muscle.cell": "SMC"#' $N/code/pade/bin/figure_style.py
( cd $N/code; diff -ru $V/code . -x patches.diff -x patches_subclassvasc.diff -x __pycache__ || true ) > $N/code/patches.diff
echo "setup done"
