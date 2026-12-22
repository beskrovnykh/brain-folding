#!/bin/sh
# Fixed-mesh study for freefem/03-regularized-growth.edp. Run from the repo root.
# Needs Docker and the image freefem/freefem:v4.17-docker.
docker run --rm -v "$PWD":/work -w /work/freefem freefem/freefem:v4.17-docker bash -lc '
R=03-regularized-growth.edp; L=../results/fixed/logs
for bc in mixed clamped; do for ep in 0 0.01; do for nn in 20 40 80; do
  FreeFem++ -nw -f $R -bc $bc -ep $ep -nn $nn -tt 50 -T 1 > $L/$bc-ep-$ep-nn-$nn.log 2>&1
done; done; done
for ep in 0.001 0.1; do FreeFem++ -nw -f $R -bc clamped -ep $ep -nn 40 -tt 50 -T 1 > $L/clamped-ep-$ep-nn-40.log 2>&1; done
for tt in 25 100 200; do FreeFem++ -nw -f $R -bc clamped -ep 0.01 -nn 40 -tt $tt -T 1 > $L/clamped-ep-0.01-nn-40-tt-$tt.log 2>&1; done
for c in "mixed 0" "clamped 0" "clamped 0.01"; do set -- $c; d=../results/fixed/data-$1-ep$2; mkdir -p $d
  FreeFem++ -nw -f $R -bc $1 -ep $2 -nn 40 -tt 50 -T 1 -x $d > /dev/null 2>&1; done
echo ALLDONE'
