# A Mapping Calculus for the Hyperbolic Atlas

*Morphisms, four negatives, and the never-ending infinity (Shadow Series companion note)*

John Zachary Fitch (zack@internetuniverse.org) · ORCID [0009-0007-7953-1531](https://orcid.org/0009-0007-7953-1531)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25740876.svg)](https://doi.org/10.5281/zenodo.25740876)

**DOI:** [10.5281/zenodo.25740876](https://doi.org/10.5281/zenodo.25740876) (all versions; resolves to the latest). Release `v1.0.0` is archived as [10.5281/zenodo.25740877](https://doi.org/10.5281/zenodo.25740877).

The paper is [`hyperbolic-atlas-mapping.pdf`](hyperbolic-atlas-mapping.pdf), 26 pages. This repository also has the LaTeX source and the code.

## Abstract

The hyperbolic plane is a slice of hyperbolic 3-space, which is a slice of hyperbolic 4-space, and so on without end. This note is about the maps between the hyperbolic spaces. It continues two drafts of a <em>Table of Hyperbolic Houses</em>. They list the spaces with their boundary, their spin and the number ρ, which is (n−1)/2 for <strong>H</strong><sup>n</sup><sub>ℝ</sub>, and they say which space to use for which task. We add the morphisms, the rules for composing them, the restriction of functions in the opposite direction, and what “infinity” means in the framework of the Shadow Series, which is a boundary value problem.

Seven families of morphisms link the spaces. With the totally geodesic embeddings as morphisms, the spaces form a category ℋ. It has no terminal object, and the system <strong>H</strong><sup>2</sup><sub>ℝ</sub> → <strong>H</strong><sup>3</sup><sub>ℝ</sub> → ⋯ has no colimit in it. In the framework’s boundary value problem we let this absence take the place of the outer boundary condition. The colimit exists in Ind(ℋ), a larger category in which such a system is itself an object.

We separate four meanings of “negative hyperbolic space”. The Cartan dual changes the sign of the curvature. The functional equation reflects the spectral parameter, s ↔ 2ρ−s. The signature or Wick flip makes a spacelike direction timelike. Deligne’s categorical interpolation makes the dimension negative. The Cartan dual and the Wick flip are the edges of a commutative square, the Cartan edge taken twice is the reflection, and the Deligne interpolation lies outside the square.

The Shadow Series weight k<sub>P</sub> = 3/2, which is a choice of that series, is the fixed point of the reflection on <strong>H</strong><sup>4</sup><sub>ℝ</sub>. We compare the reflection with the weight involution k ↦ 2−k of the shadow operator, which sends 3/2 to ½. The transporter architecture of the second draft adds up the outputs of several channels. We read it as a colimit of the channel spaces, taken in vector spaces and not in ℋ. The “lowest-rank sufficient representation” is then the image of the fused map, characterized by a universal property.

## Files

| Path | What it is |
|---|---|
| `hyperbolic-atlas-mapping.pdf` | the paper |
| `hyperbolic-atlas-mapping.tex` | its LaTeX source |
| `code/` | the programs, with their stored outputs |

## Running the programs

`python code/composition_table_checks.py` (sympy). It uses exact arithmetic.

## Lean proofs

Results of this paper are proved in Lean 4 with Mathlib, in [`lean/AtlasMapping`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/AtlasMapping) of the repository [`lean-proofs`](https://github.com/johnzfitch/lean-proofs). The `README.md` there says which statements are proved, where the formal statement differs from the paper, and what is not formalized.

## The source

The LaTeX source uses Etch & Sketch, my own LaTeX style, which is not public. So the PDF in this repository is the reference copy, and the source is here to be read.

## Use of AI

The paper says in its text what language models did in this work.

## License

The paper, its figures, the stored outputs and the data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the code is under the MIT License. See [`LICENSE`](LICENSE).
