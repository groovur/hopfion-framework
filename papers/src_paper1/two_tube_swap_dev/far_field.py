"""Far field of the balanced V = phi knot (vphi_mu1.3820.npz): radial decay exponent and angular pattern of f.
Linearised expectation for the solver's ansatz (phase Phi = chi + varphi prescribed, only the sigma-model term survives at
small f): lap f = f |grad Phi|^2 = f (1/rho^2 + 1/r^2) -> f = A cos(lat) R^-p with p(p-1) = 3, p = (1 + sqrt 13)/2 = 2.3028.
A free harmonic dipole (phase varphi only) would give p = 2."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
d = np.load('vphi_mu1.3820.npz'); f, r, z = d['f'], d['r'], d['z']
I = RGI((r, z), np.log(np.maximum(f, 1e-300)), bounds_error=False, fill_value=None)
Rs = np.array([6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256.])
print('p_pred =', (1 + 13 ** .5) / 2)
print('lat(deg)   ' + ' '.join(f'R={R:<6g}' for R in Rs[:-1]) + '  local exponent -dln f/dln R')
for lat in (0, 15, 30, 45, 60, 75):
    c, s = np.cos(np.radians(lat)), np.sin(np.radians(lat))
    lf = I(np.stack([Rs * c, Rs * s], 1))
    print(f'{lat:6d}    ' + ' '.join(f'{-(lf[i+1]-lf[i])/np.log(Rs[i+1]/Rs[i]):8.4f}' for i in range(len(Rs) - 1)))
print('angular pattern f(R, lat) / [f(R, 0) cos(lat)]:')
for R in (12, 24, 48, 96):
    lats = np.radians([0, 15, 30, 45, 60, 75]); v = np.exp(I(np.stack([R * np.cos(lats), R * np.sin(lats)], 1)))
    print(f'  R={R:4d}  f(R,0)={v[0]:.4e}  f R^p={v[0]*R**((1+13**.5)/2):.4f}   ' + ' '.join(f'{x:.4f}' for x in v / v[0] / np.cos(lats)))
print('grid: nodes with r in [6, 300]:', int(((r > 6) & (r < 300)).sum()), ' r max', r[-1])
