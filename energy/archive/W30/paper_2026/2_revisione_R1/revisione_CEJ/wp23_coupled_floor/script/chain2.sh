#!/bin/bash
# sequential follow-up batches (<= 6 workers each)
cd "$(dirname "$0")"
export PYTHONIOENCODING=utf-8
PY=C:/Users/mauro/miniconda3/envs/cantera-env/python.exe
$PY run_batch.py main 6 >> ../log/run_main_retry.log 2>&1
$PY run_batch.py tol 3 > ../log/run_tol.log 2>&1
$PY run_batch.py highT 6 > ../log/run_highT.log 2>&1
$PY run_batch.py grid 6 > ../log/run_grid.log 2>&1
$PY run_batch.py yvar2 6 > ../log/run_yvar2.log 2>&1
echo CHAIN2 DONE > ../log/chain2.done
