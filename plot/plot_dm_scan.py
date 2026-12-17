import numpy as np
import matplotlib.pyplot as plt

DM_NOMINAL = 56.8          # DM de config.h

dm, snr = np.loadtxt("dm_snr.csv", delimiter=",", skiprows=1, unpack=True)
best = dm[np.argmax(snr)]

plt.plot(dm, snr, lw=1)
plt.axvline(DM_NOMINAL, color="g", ls=":", label=f"DM nominal = {DM_NOMINAL}")
plt.axvline(best, color="r", ls="--", label=f"max à DM = {best:.2f}")
plt.xlabel("DM (pc cm$^{-3}$)")
plt.ylabel("SNR du profil replié")
plt.grid(alpha=0.3)
plt.legend()
plt.show()