#!/bin/sh
# Runs of section 6: main experiment with export, convergence in mesh and time step, uniform-pressure control.
cd "$(dirname "$0")/../.." || exit 1
docker run --rm -v "$PWD":/work -w /work/freefem freefem/freefem:v4.17-docker bash -lc '
L=../results/incompressible/logs; mkdir -p $L ../results/incompressible/data ../results/incompressible/data-iso
S=04-incompressible-growth.edp
FreeFem++ -nw -f $S -nn 20 -tt 200 -x ../results/incompressible/data > $L/nn20-tt200.log 2>&1
FreeFem++ -nw -f $S -nn 20 -tt 200 -an 0 -x ../results/incompressible/data-iso > $L/iso-nn20-tt200.log 2>&1
for nn in 10 40; do FreeFem++ -nw -f $S -nn $nn -tt 200 > $L/nn$nn-tt200.log 2>&1; done
for tt in 100 400; do FreeFem++ -nw -f $S -nn 20 -tt $tt > $L/nn20-tt$tt.log 2>&1; done'
