# demo_sffs_synthetic.py — minimal, self-contained reproduction of the four-step SFFS workflow
# -----------------------------------------------------------------------------
#  Author: AI assistant (2025-07-02)
# -----------------------------------------------------------------------------
"""Synthetic test-bed for Super-Fast Flood Simulation (SFFS).

This script follows the exact sequence described in *van den Bout et al. (2023)*:
    1. Fast-sweeping flow accumulation (steady-state discharge)
    2. Manning inversion Q→h
    3. Partial steady-state compensation f_ss(s)
    4. Adaptive diffusive-wave refinement
The DEM, rainfall and parameters are artificial so the code can be executed
anywhere without external data.
"""
from __future__ import annotations
import numpy as np
import matplotlib.pyplot as plt

# -----------------------------------------------------------------------------
# 0. Synthetic inputs -----------------------------------------------------------
# -----------------------------------------------------------------------------

def synthetic_dem(nx: int, ny: int, radius: float = 5.0, peak: float = 50.0) -> np.ndarray:
    """2-D Gaussian-hill DEM (m)."""
    x = np.linspace(-radius, radius, nx)
    y = np.linspace(-radius, radius, ny)
    X, Y = np.meshgrid(x, y)
    Z = peak * np.exp(-(X**2 + Y**2) / 10.0)  # smooth hill
    return Z.astype(np.float64)


def uniform_rain(nx: int, ny: int, rate_mm_h: float = 50.0) -> np.ndarray:
    """Uniform rainfall (m/s)."""
    return np.full((ny, nx), rate_mm_h / 1000 / 3600, dtype=np.float64)

# -----------------------------------------------------------------------------
# 1. Gradient & slope (central difference) --------------------------------------
# -----------------------------------------------------------------------------

def gradients(arr: np.ndarray, dx: float) -> tuple[np.ndarray, np.ndarray]:
    gx = np.zeros_like(arr)
    gy = np.zeros_like(arr)
    gx[:, 1:-1] = (arr[:, 2:] - arr[:, :-2]) / (2 * dx)
    gy[1:-1, :] = (arr[2:, :] - arr[:-2, :]) / (2 * dx)
    return gx, gy

# -----------------------------------------------------------------------------
# 2. Fast-sweeping multi-direction accumulation ---------------------------------
# -----------------------------------------------------------------------------

offsets = [(-1, 0), (1, 0), (0, -1), (0, 1),
           (-1, -1), (-1, 1), (1, -1), (1, 1)]

def flow_accum_fast(rain: np.ndarray, dem: np.ndarray, dx: float, iters: int = 4) -> np.ndarray:
    """Very simple multi-direction sweeping (8 neighbours, downhill only)."""
    acc = rain.copy()
    ny, nx = dem.shape
    diag = dx * np.sqrt(2)

    for sweep in range(iters):
        dirs = [(range(ny), range(nx)),
                 (range(ny-1, -1, -1), range(nx)),
                 (range(ny-1, -1, -1), range(nx-1, -1, -1)),
                 (range(ny), range(nx-1, -1, -1))]
        for rows, cols in dirs:
            for i in rows:
                for j in cols:
                    for di, dj in offsets:
                        ni, nj = i+di, j+dj
                        if 0 <= ni < ny and 0 <= nj < nx and dem[ni, nj] < dem[i, j]:
                            dist = dx if di==0 or dj==0 else diag
                            slope = (dem[i, j] - dem[ni, nj]) / dist
                            w = slope / (slope + 1e-9)
                            acc[ni, nj] += acc[i, j] * w  # simple proportional split
    return acc

# -----------------------------------------------------------------------------
# 3. Manning inversion Q→h ------------------------------------------------------
# -----------------------------------------------------------------------------

def manning_invert(Q: np.ndarray, slope_mag: np.ndarray, n: float, dx: float,
                   h_clip: float = 5.0) -> np.ndarray:
    q_per_w = Q / dx  # discharge per unit width
    base = q_per_w * n / np.sqrt(np.maximum(slope_mag, 1e-4))
    h = np.power(np.clip(base, 0, 1e3), 3/5)
    return np.clip(h, 0, h_clip)

# -----------------------------------------------------------------------------
# 4. Partial steady-state compensation f_ss(s) ----------------------------------
# -----------------------------------------------------------------------------

def f_ss(distance: np.ndarray, s_max: float, b: float) -> np.ndarray:
    if s_max <= 0:
        return np.ones_like(distance)
    t = np.clip(1.0 - distance / s_max, 0.0, 1.0)
    return 1.0 - np.power(t, 1.0 + b)

# approximate distance along x for demo

def simple_distance_field(nx: int, ny: int, dx: float) -> np.ndarray:
    x = np.arange(nx) * dx
    return np.repeat(x.reshape(1, -1), ny, axis=0)

# -----------------------------------------------------------------------------
# 5. Diffusive wave refinement --------------------------------------------------
# -----------------------------------------------------------------------------

def diffusive_refine(h: np.ndarray, dem: np.ndarray, n: float, rain: np.ndarray,
                     dx: float, dt: float = 0.2, steps: int = 30) -> np.ndarray:
    for _ in range(steps):
        h34 = np.power(h, 1.5)
        # gradients
        zx, zy = gradients(dem, dx)
        h2x, h2y = gradients(0.5*h**2, dx)
        u_x = np.sqrt(np.clip(h34 / n * np.maximum(-zx - h2x, 0), 0, 25))
        u_y = np.sqrt(np.clip(h34 / n * np.maximum(-zy - h2y, 0), 0, 25))
        qx = np.power(h, 5/3) * u_x
        qy = np.power(h, 5/3) * u_y
        divqx = np.zeros_like(h); divqy = np.zeros_like(h)
        divqx[:,1:-1] = (qx[:,2:] - qx[:,:-2]) / (2*dx)
        divqy[1:-1,:] = (qy[2:,:] - qy[:-2,:]) / (2*dx)
        h5_3 = np.power(h, 5/3) + dt * (-divqx - divqy + rain)
        h = np.power(np.clip(h5_3, 1e-6, 1e2), 3/5)
    return h

# -----------------------------------------------------------------------------
# Main demo --------------------------------------------------------------------
# -----------------------------------------------------------------------------

def demo():
    nx = ny = 120; dx = 10.0
    dem = synthetic_dem(nx, ny)
    rain = uniform_rain(nx, ny, 30)  # 30 mm/h
    n = 0.035

    # 1 slope
    dzdx, dzdy = gradients(dem, dx)
    slope_mag = np.sqrt(dzdx**2 + dzdy**2)

    # 2 accumulation
    q0 = flow_accum_fast(rain*dx*dx, dem, dx)

    # 3 initial h
    h0 = manning_invert(q0, slope_mag, n, dx)

    # 4 f_ss
    dist = simple_distance_field(nx, ny, dx)
    s_max = np.percentile(dist, 99)
    q_corr = q0 * f_ss(dist, s_max, b=0.5)
    h1 = manning_invert(q_corr, slope_mag, n, dx)

    # 5 diffusive refine
    h_final = diffusive_refine(h1, dem, n, rain, dx)

    # quick plots
    fig,ax=plt.subplots(1,3,figsize=(15,4))
    for i,(arr,title) in enumerate([(dem,'DEM'),(h1,'After f_ss'),(h_final,'Final h')]):
        im=ax[i].imshow(arr,cmap='terrain' if i==0 else 'Blues'); ax[i].set_title(title)
        plt.colorbar(im,ax=ax[i])
    plt.tight_layout()
    plt.savefig('demo_sffs_synthetic.png', dpi=120, bbox_inches='tight')
    plt.close()
    print('Saved demo_sffs_synthetic.png')

if __name__=='__main__':
    demo()