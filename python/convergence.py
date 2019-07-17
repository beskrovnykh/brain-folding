import matplotlib.pyplot as plt
import subprocess
import numpy as np
import sys
import os
from pathlib import Path

# Convergency test

tt = 5;
nn = 15;

curdir = os.path.dirname(os.path.abspath(__file__))
os.chdir("./freefem")

for i in range(8):
    cmd = "freefem++ 02-material-evolution.edp -nowait -ng -tt %d -nn %d" % (tt, nn)
    subprocess.call(cmd.split(), shell=True)
    tt *= 2

os.chdir("./output/dat")
for i in range(8):
    times, areas = np.loadtxt("areas-T-" + i , delimiter='   ', unpack=True)
    plt.plot(times, areas, label="tt=" + str(tt))
    tt *= 2

plt.xlabel("time")
plt.ylabel("area")
plt.title('Convergency test (1)')
plt.legend()
plt.show()
