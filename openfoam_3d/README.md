# 3D OpenFOAM reference (optional)

Not needed for the demo. See `../docs/OPENFOAM_3D.md` for requirements and details.

```
./run_all.sh            # flat meniscus, 3 meshes, grid convergence index
./run_all.sh semi v3    # + bulged meniscus and the wells-and-pins model
```

Results: `cases/results_*.json`. Open any case in ParaView via its `case.foam` file.
