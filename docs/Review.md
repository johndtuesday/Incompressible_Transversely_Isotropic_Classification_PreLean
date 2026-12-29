# How to review the classification

[Manuscript](../release/Transverse_Isotropy.pdf) · [Source index](Source_index.md) · [Calculation register](../verification/README.md) · [Supporting papers](../research/README.md)

## What the main theorem says

Fix a smooth local placement and a smooth field of unoriented material lines. Keep both fixed as the energy law varies. Each law may supply its own pressure. Theorem 14.3 and Table 6 give the proposed necessary and sufficient conditions on this pair. Start at [printed pp. 63–64](../release/Transverse_Isotropy.pdf#page=66).

The proof of the list and the later search for geometric ways to construct rigid layouts have different dependencies. The general rigid row already covers a fiber at forty-five degrees to a chosen similarity. Sections 47 and 48 investigate the additional question of what happens if we insist on preserving that similarity while prescribing a curve or part of the specimen.

## Follow the proof in both directions

| Step | Where to check it | Question for the reader |
| --- | --- | --- |
| Define the pair | [§§3–11](../release/Transverse_Isotropy.pdf#page=27) | Which derivatives act on material points, and which act on current points? Where does the pressure constant disappear? |
| Test the law | [Theorems 11.4 and 11.7](../release/Transverse_Isotropy.pdf#page=42) | Track the reduction from 34 tests to 20 and then 16. The shorter lists need not be nested. Check which restrictions use isotropic equilibrium. |
| Recover possible placements | [§12 and Table 4](../release/Transverse_Isotropy.pdf#page=54) | For necessity apply the smooth case of [the isotropic classification](https://github.com/johndtuesday/Ericksen_Classification/blob/main/paper/Universal_Deformations.pdf). Check signs, overlaps, and smooth Cartesian extension through singular coordinates. |
| Recover nonrigid layouts | [Theorem 13.1 and Table 5](../release/Transverse_Isotropy.pdf#page=56), [§§15–22](../release/Transverse_Isotropy.pdf#page=67) | Fix the actual placement constants. Treat affine degeneracies separately. At zero logarithmic shear, recheck any prior division by the shear. Use [Appendices A–C](../release/Transverse_Isotropy.pdf#page=172) for the exceptional cylinder. |
| Recover rigid layouts | [Proposition 14.1 and Theorem 14.2](../release/Transverse_Isotropy.pdf#page=63) | For a unit representative N the divergence of the projector N ⊗ N must be a gradient. Choose a disk normal to the fiber at the mark and shrink until every line makes an angle strictly below 45° with the disk normal. Which pressure datum is still needed? |
| Run the implication backwards | [§23](../release/Transverse_Isotropy.pdf#page=79) | Construct the balancing pressure for a general law. Distinguish a small simply connected patch from the additional period condition around a hole. |

Section 2.2 separates two questions about earlier work. Does a symmetry of the strain carry the material lines? Must one line field work for every choice of the placement parameters? In reviewing a proposed counterexample, record exactly which constants and lines were held fixed. [The monoclinic paper](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification/blob/main/release/Monoclinic.pdf) is a companion study of two preferred lines.

## Test the geometric constructions

1. **A vanishing measurement.** In [Part V](../release/Transverse_Isotropy.pdf#page=103), check both the free choices and their recovery from a given solution. Look especially at stationary rows in §32, pressure saddles and smooth joins in §33, the two angle profiles in §34, and the planar and spatial cases in §35. Appendices D–F supply reconstruction and compatibility arguments.
2. **A specified number of comparisons.** In [Part VI](../release/Transverse_Isotropy.pdf#page=125), recover the common axis without assuming a special basis of generators. Test whether an extra generator appears at special parameter values. Appendices G–I treat directions where a reduced equation degenerates.
3. **One comparison.** The disk test in [§43](../release/Transverse_Isotropy.pdf#page=141) counts infinitesimal similarities on a neighborhood. A finite list of derivatives at the mark can miss a smooth change. Check separately that a chosen generator acts, that the pressure increment agrees, and that no second independent generator survives. See Appendices J–L.

## Where review would help most

For the [acoustic crossing](../release/Transverse_Isotropy.pdf#page=158), distinguish tangency on an arc from tangency at one point. Compare the two sides with the orientation conventions of §48. In the simple outward case a given smooth half admits a completion. At higher odd outward contact Theorem 48.2 describes the freedom relative to a completion whose existence is assumed. The separate existence test and obstruction in §48.7 matter here.

[Checks C1–C4](../research/One_Similarity.pdf#page=3) introduce the supporting estimates. The uniform bounds for approximate solutions, the overlap argument, and the limiting contradiction in items 146–148 deserve independent scrutiny. The exact algebra and numerical refinements do not establish these analytic estimates. For a correction please supply a printed page, item and local page if applicable, the hypotheses, and the inference to revisit.
