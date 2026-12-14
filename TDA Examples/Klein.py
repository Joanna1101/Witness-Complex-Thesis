import numpy as np
import matplotlib.pyplot as plt

# Following Dłotko1, arXiv:2301.06753v1  See https://doi.org/10.1137/23M1594728
def klein_bottle(theta, phi):
    x = np.cos(0.5 * theta) * np.cos(phi) - np.sin(0.5 * theta) * np.sin(2 * phi)
    y = np.sin(0.5 * theta) * np.cos(phi) + np.cos(0.5 * theta) * np.sin(2 * phi)
    z = 8 * np.cos(theta) * (1 + 0.5 * np.sin(0.5 * phi))
    w = 8 * np.sin(theta) * (1 + 0.5 * np.sin(0.5 * phi))
    return x, y, z, w

tpi = 4 * np.pi
npts = 100
theta, phi = np.meshgrid(
    np.linspace(0, tpi, npts),
    np.linspace(0, tpi, npts)
)

x, y, z, w = klein_bottle(theta, phi)


fig1 = plt.figure()
ax1 = fig1.add_subplot(111, projection='3d')
ax1.plot_surface(x, y, z, facecolors=None, alpha=0.5, cmap='viridis')
ax1.set_xlabel('x')
ax1.set_ylabel('y')
ax1.set_zlabel('z')
ax1.set_title("(x, y, z) Projection")

fig2 = plt.figure()
ax2 = fig2.add_subplot(111, projection='3d')
ax2.plot_surface(x, z, w, alpha=0.5, cmap='plasma')
ax2.set_xlabel('x')
ax2.set_ylabel('z')
ax2.set_zlabel('w')
ax2.set_title("(x, z, w) Projection")

plt.show()