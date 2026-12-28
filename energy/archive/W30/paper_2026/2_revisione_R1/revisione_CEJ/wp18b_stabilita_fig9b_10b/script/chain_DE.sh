#!/bin/bash
# attende la fine di run_new.py (new_C_ideal.csv con 97 righe) e lancia i blocchi D ed E
cd "$(dirname "$0")"
until [ -f ../data/new_C_ideal.csv ] && [ $(wc -l < ../data/new_C_ideal.csv) -ge 97 ]; do sleep 30; done
sleep 20
PYTHONIOENCODING=utf-8 C:/Users/mauro/miniconda3/envs/cantera-env/python.exe run_new_D.py E D > ../log/run_new_DE.log 2> ../log/run_new_DE.err
