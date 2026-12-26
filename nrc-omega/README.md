# NRC-Omega (round 4): observation-in-the-loop training, not post-hoc correction

Rounds 1-3 (`omnisat/`) built correction layers on top of WeatherNext 3 and never beat
WN3 on held-out stations. The diagnosis in `omnisat/ROUND3.md` is blunt: the extra data
(satellite bands, aerosol, DSD) contributed ~0 when it was used to *adjust a forecast*.

Round 4 changes the strategy. **The data is used to train the model, not to fix its
output.** Everything below runs on this machine (verification and inference only, no
training clusters), so every claim has a script and a JSON behind it.

Layout:
- `nrc/` - the framework: autodiff, 3D spectral dynamics, closures, satellite/DSD/aerosol
  observation operators, twin-world OSSE driver.
- `scripts/` - verification and experiments (each writes `results/*.json`).
- `results/` - raw numbers only; docs never hand-copy a number.
- `web/` - Next.js research console (reads `results/`, serves the DB registry).

Run everything: `PYTHONPATH=. python3 scripts/run_all.py`
