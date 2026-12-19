# Courant-sharp Dirichlet eigenvalues on Weyl alcoves in dimensions three and four

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25402779.svg)](https://doi.org/10.5281/zenodo.25402779) · [CC BY 4.0](LICENSE)

**Keywords** · Courant-sharp eigenvalues, Nodal domains, Weyl alcoves, Triality, Dirichlet Laplacian, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality, Affine Weyl groups

[Paper (PDF)](courant-dirichlet-alcoves.pdf) · [LaTeX source](courant-dirichlet-alcoves.tex) · [Verification files](anc/README.md)

## Abstract

The Dirichlet Laplacian on each irreducible crystallographic alcove in dimensions three and four has just two Courant-sharp eigenvalues. A count of dominant weights and the Faber–Krahn inequality leave 173 levels above the second. I divide out the first eigenfunction and bound the volume in which a nodal domain can have escaped detection. The bound holds on closed boxes of real coefficients. Two six-dimensional eigenspaces in type D₄ account for more than four-fifths of the boxes. Triality reduces each to two families, and also gives a useful comparison with the first two eigenfunctions in type F₄.

## Main results

Number the eigenvalues from one with multiplicity, including zero when it occurs. A level is Courant-sharp if some real eigenfunction has as many nodal domains as the first index of the level.

**Theorem 1.** On the open alcoves of types A₃, B₃, C₃, A₄, B₄, C₄, D₄ and F₄, with Dirichlet conditions on every face, precisely the first and second eigenvalues are Courant-sharp.

Continue the first eigenfunction of an F₄ alcove oddly into the six copies that tile a D₄ alcove. It has six nodal domains and is now a sixteenth eigenfunction. There are five other independent eigenfunctions at this level. Every real linear combination has at most fifteen domains.

The count of dominant weights and the Faber–Krahn inequality leave 173 levels above the second. The two six-dimensional eigenspaces in D₄ account for 11,197 of the 13,485 coefficient boxes.

## Reproducing the verification

The checks ran with Python 3.14.2 and assertions enabled. The full calculation needs a compatible NVIDIA driver and GPU and the CUDA 12 toolkit. CuPy compiles `sign.cu` with NVRTC. The tests ran on a GeForce RTX 3080 with 10 GB of memory. The JSON files supply candidate covers. The program checks coverage and recomputes the sign and volume bounds. Start at the repository root.

~~~sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 sympy==1.14.0 cupy-cuda12x==14.2.0
cd anc
python -B verify.py
~~~

A successful run ends with

~~~text
total 189 13485
~~~

The two numbers count levels and coefficient boxes. In type D₄ the separate runs at energies 39 and 51 give upper bounds 15 and 37. For the spectral counts, diagram data and rational mesh checks alone, run `python -B geometry.py` from `anc` with NumPy, SymPy and python-flint. This part runs on the CPU.

## Building the paper

Run pdfLaTeX twice from the repository root. The deposited PDF was built with pdfTeX 1.40.28.

~~~sh
pdflatex -no-shell-escape -halt-on-error courant-dirichlet-alcoves.tex
pdflatex -no-shell-escape -halt-on-error courant-dirichlet-alcoves.tex
~~~

## Repository contents

| File | Contents |
| --- | --- |
| [courant-dirichlet-alcoves.pdf](courant-dirichlet-alcoves.pdf) · [courant-dirichlet-alcoves.tex](courant-dirichlet-alcoves.tex) | Deposited manuscript and complete LaTeX source |
| [anc/README.md](anc/README.md) | Verification instructions and dependencies |
| [verify.py](anc/verify.py) | Level counts and checks of coverage, signs and volumes for all eight alcoves |
| [roots.py](anc/roots.py) | Weight lattices, orbit sums and interval constants |
| [grid.py](anc/grid.py) | Interpolation, adjacency and component volumes |
| [sign.cu](anc/sign.cu) | CUDA sign tests compiled locally by CuPy |
| [walk.py](anc/walk.py) | Derivative tests on the mesh |
| [boxes.json](anc/boxes.json) | Coefficient boxes whose coverage and bounds are checked on replay |
| [geometry.py](anc/geometry.py) | Spectral counts, D₄ diagram data and F₄ mesh checks on the CPU |
| [clips.py](anc/clips.py) | Rational volumes of the clipped F₄ cells |
| [six.py](anc/six.py) | Separate checks for the two six-dimensional D₄ eigenspaces |
| [d4-39.json](anc/d4-39.json) | 10,273 boxes at energy 39 |
| [d4-51.json](anc/d4-51.json) | 924 boxes at energy 51 |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25402779).

~~~bibtex
@misc{duncan2026courantdirichletalcoves,
  author       = {Duncan, Daniel},
  title        = {{Courant-sharp Dirichlet eigenvalues on Weyl alcoves in dimensions three and four}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25402779},
  url          = {https://doi.org/10.5281/zenodo.25402779},
  keywords     = {Courant-sharp eigenvalues, Nodal domains, Weyl alcoves, Triality, Dirichlet Laplacian, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality, Affine Weyl groups},
  copyright    = {Creative Commons Attribution 4.0 International}
}
~~~

## Related work by the author

- [Courant-sharp eigenvalues on reflection triangles](https://github.com/Vexpatrix/courant-reflection-triangles)
- [Courant-sharp eigenvalues on square flat tori](https://github.com/Vexpatrix/courant-flat-tori)
- [Courant-sharp eigenvalues on tetrahedra with Neumann faces](https://github.com/Vexpatrix/courant-neumann-faces)
- [Courant-sharp eigenvalues of the Dirichlet cube](https://github.com/Vexpatrix/courant-dirichlet-cubes)
