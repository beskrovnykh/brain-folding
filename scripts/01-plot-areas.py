import matplotlib.pyplot as plt
import numpy as np

num = 10
for i in range(6):
    path = "..\\output\\areas-T-" + str(num) +".dat"
    t, s = np.loadtxt(path, delimiter='   ', unpack=True)
    plt.plot(t, s, label="Tn=" + str(num))
    num *= 2

plt.xlabel('time')
plt.ylabel('area')
plt.title('')
plt.legend()
plt.show()
