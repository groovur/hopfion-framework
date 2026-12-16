#!/bin/zsh
# Stage-2 matrix on the 64^2 stretched grid (author 2026-10-29): anisotropic feedback on, gamma = 0 at the pin,
# constraints none and mass, eps = 0, 0.5, 1 (each with its own Derrick-balanced torus), alpha = 0 and pi/10 for eps != 0.
cd "$(dirname "$0")"
while pgrep -f "two_tube_swap_pipeline.py --out runs/quick --quick" >/dev/null; do sleep 60; done
for E in 0 0.5 1; do
  python3.11 -u two_tube_swap_pipeline.py --out runs/quick_fb_eps$E --quick --fb-aniso --eps $E \
      --betas 1 1.6 2.5 4 8 16 32 --stages chain,scan,balance,stage2 --alphas 0 0.3141592653589793 2>&1 | grep -v -i warn
done
