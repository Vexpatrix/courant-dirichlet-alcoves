# Courant-sharp Dirichlet eigenvalues on Weyl alcoves in dimensions three and four

Keep the files together and run the following command from this directory.

```
python -B verify.py
```

Tested with Python 3.14.2 and NumPy 2.5.5, SymPy 1.14.0, python-flint 0.9.0 and CuPy 14.2.0 for CUDA 12. Keep assertions enabled. A failed comparison raises an exception and a successful run exits with status zero.

For a CPU-only first check, run `python -B geometry.py`. This needs python-flint, NumPy and SymPy. It reconstructs the level counts, checks the D4 diagram data and clips the F4 meshes using rational arithmetic. The sign and volume exclusions still need the full run above.

The eight spectral cutoffs in A3, B3, C3, A4, B4, C4, D4 and F4 order are 400, 400, 400, 146, 307, 438, 205 and 569. Expect 189 levels and 13,485 boxes. The only sharp labels in each row are 1 and 2.

The program checks the diagram actions and the F4 alternants at energies 39 and 51. For those D4 eigenspaces, six.py checks the separate five-variable partitions in d4-39.json and d4-51.json. A row contains the normalized position, five lower endpoints, five upper endpoints and an integer to compare after recomputation. Keys are mesh orders. Expect 10,273 and 924 boxes, maximum bounds 15 and 37, with zero differences or failures. The progress lines include elapsed seconds which vary by machine. The module clips.py computes rational volumes in F4.

The JSON data give candidate covers. The script reconstructs the spectrum, checks coverage and performs all sign and volume tests. In boxes.json each family and energy key gives a derivative-test flag and a list of rows. Each row gives mesh order, lower and upper coefficient vectors and a previous comparison bound. The recomputed bound must beat the first index. The previous ordinary bound is only a reference and can differ if a valid earlier stopping test succeeds.

The module roots.py handles the lattices and interval constants. The files grid.py and sign.cu implement interpolation, adjacency and component weights. The module walk.py adds derivative tests. Add `--list` for the family, energy, first index, multiplicity, upper count, sharpness, method and number of boxes.

CuPy compiles sign.cu locally at run time through NVRTC. Supply a compatible CUDA driver, toolkit and NVIDIA GPU. The calculation was tested on a 10 GB GeForce RTX 3080. No stored device arrays, downloaded data, random seed or compiler flags supplied by the reader are necessary.
