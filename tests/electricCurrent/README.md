# Current reconstruction across conductivity jumps

This test solves the production electric-region model on a unit cube with two
equal layers of conductivity 1 and 10 S/m and a 1 V potential difference.
The analytic current density is 1/(0.5/1+0.5/10) A/m2 and the total Joule power
has the same numerical value in watts. Both are checked to 1e-8 absolute error.

```bash
wmake libso src/libSrc/fuelCellSystems
wmake tests/electricCurrent
python3 -B tests/electricCurrent/run_current.py --output NEW_DIRECTORY
```

Use matching OpenFOAM-v2606 project libraries and executables. The runner creates
a disposable main mesh and an identical electric sub-mesh with identity maps.
It tests current and heating through the conductivity interface, rather than
only the potential residual or a printed current-control target.
