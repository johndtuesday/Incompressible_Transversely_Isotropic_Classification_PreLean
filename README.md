# Universal placement/material layout pairs for incompressible transversely isotropic solids

**John A. Evans**<br>
Ann and H.J. Smead Department of Aerospace Engineering Sciences<br>
University of Colorado Boulder · [john.a.evans@colorado.edu](mailto:john.a.evans@colorado.edu)

**[Read the manuscript](release/Transverse_Isotropy.pdf)** · [Nonrigid placement atlas](https://transverse-isotropy-placements.leapingmedal8.chatgpt.site/) · [Rigid fiber atlas](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/) · [Supporting calculations](research/README.md)

Draw one preferred line through each particle of a body. Which placements can the body maintain in equilibrium for every stored energy in the class? Turn the question around. If we specify the placement first, which material lines may we draw?

The body is incompressible. There are no body forces. Each law uses the same smooth function of four invariants throughout the body. The balancing pressure and boundary tractions can change with the law. The placement and the material lines stay fixed.

**Pre-Lean working manuscript · 29 December 2026.** [Theorem 14.3 and Table 6](release/Transverse_Isotropy.pdf#page=66) give the proposed local classification. This release contains the mathematical arguments and checks of selected steps. Independent mathematical review is pending. There is no Lean formalization of these results in this repository.

## Which placement works for the same fibers?

[![A marked sector in the reference body, with a wider hole, and with successive layers turned. The gold fiber has the same inclination at the inner edge in the two images.](docs/images/specimen.png)](https://transverse-isotropy-placements.leapingmedal8.chatgpt.site/)

**Figure 1, p. 9.** Follow the gold fiber from the inner edge. In both images it initially gains two units circumferentially for each unit gained radially. Farther out, that ratio decreases in the middle drawing and stays equal to two in the drawing on the right. Only the turn of the layers works for every law with this particular reinforcement.

In the [nonrigid atlas](https://transverse-isotropy-placements.leapingmedal8.chatgpt.site/), compare the cylindrical examples in Families 3 and 5. Can we still widen the hole if we change the reinforcement? [Figure 15](release/Transverse_Isotropy.pdf#page=52) works backwards from the helix we want to see in the finished tube.

## Which neighbors can surround the same helix?

[![Two bundles with a common gold helix. Rise varies quadratically with radius for zero twist and stays constant for zero shear.](docs/images/leads.png)](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=helix)

**Figure 39, p. 91.** Now leave every particle where it is. Prescribe one helix and its rise per turn. Both coaxial bundles preserve the normal area of a small bundle of fibers. At twice the radius the untwisted bundle climbs four times as far per turn. The shear-free bundle climbs exactly as far as the gold helix.

Try [the helix experiment](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=helix). Hold the gold helix fixed and change the radius of its neighbor. Then ask which conclusions still follow if we drop the assumption of coaxial cylinders. [Theorem 35.1](release/Transverse_Isotropy.pdf#page=122) explains why a single helix of nonzero rise is so restrictive in the shear-free case.

## Where to begin

| Question | Printed pages and starting point |
| --- | --- |
| How did the problem change from rigidity to design? | [Author’s preface, i–iii](release/Transverse_Isotropy.pdf#page=8), and [concluding remarks, 207–208](release/Transverse_Isotropy.pdf#page=210) |
| Why do sixteen fixed polynomial energies suffice? | [Theorem 11.7, p. 44](release/Transverse_Isotropy.pdf#page=47). Minimality is open. |
| Given a placement, what can I prescribe? | [Tables 4–6, pp. 51–64](release/Transverse_Isotropy.pdf#page=54), and [the proof by family](docs/Review.md) |
| What can happen with no deformation? | [Theorem 14.2, p. 61](release/Transverse_Isotropy.pdf#page=64), [Figures 31–33, pp. 81–83](release/Transverse_Isotropy.pdf#page=84), and the [disk experiment](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=disk) |
| How does this become a fluid problem? | [Section 28, pp. 91–93](release/Transverse_Isotropy.pdf#page=94), and [Section 33, pp. 107–112](release/Transverse_Isotropy.pdf#page=110) |
| Which geometries can I select by a measurement or a symmetry? | [Two illustrated galleries](docs/Atlas.md), [Parts V–VII, pp. 100–167](release/Transverse_Isotropy.pdf#page=103), and [the atlas gallery](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=gallery) |
| How can a whole half of the material leave a choice? | [Section 48, p. 159](release/Transverse_Isotropy.pdf#page=162), [Appendix K, p. 197](release/Transverse_Isotropy.pdf#page=200), and the [citation index for reference 4](research/README.md) |

The [paper](release/Transverse_Isotropy.pdf) has 215 pages. PDF links count the three Roman-numbered pages after the contents. If a viewer ignores the page fragment, use the printed number or the bookmarks in the downloaded file.

## Check the argument

- [Proof map and questions for review](docs/Review.md) · [Printed results and LaTeX source](docs/Source_index.md)
- [One similarity, supporting calculations for Part VII](research/One_Similarity.pdf) · [Item and page index](research/README.md)
- [Reproduction instructions](RUN.md) · [Verification register](verification/README.md) · [Manuscript source](paper/Transverse_Isotropy.tex)

Start with a fresh checkout and Python 3.12. Run the following in a virtual environment at the repository root.

```sh
make manifest
python -m pip install -r requirements.txt
make review
make replay
```

## Precedents and authorship

The smooth isotropic placement theorem is an input to this work. See [Ericksen’s problem](https://github.com/johndtuesday/Ericksen_Classification) and the [monoclinic classification](https://github.com/johndtuesday/Incompressible_Monoclinic_Classification). [Section 2](release/Transverse_Isotropy.pdf#page=15) discusses the work of Bai, Yavari, Goriely, and others. Section 2.2 distinguishes symmetry inheritance from requiring one drawing to work throughout a family of placements.

John A. Evans directed the research and wrote the preface and concluding remarks. ChatGPT contributed to the mathematical arguments, computations, illustrations, and exposition and drafted the main text under his direction. The preface explains how engineering design influenced the questions pursued.

## Citation and reuse

Please cite John A. Evans, *Universal placement/material layout pairs for incompressible transversely isotropic solids*, identifying the pre-Lean version and commit. See [CITATION.cff](CITATION.cff) and [licensing and attribution](LICENSE.md). To report a possible error, include the printed page, assumptions, and precise step in question.
