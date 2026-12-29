# Two ways to design a material

[Manuscript](../release/Transverse_Isotropy.pdf) · [Proof map](Review.md) · [Repository overview](../README.md)

## Start from the finished shape

In the [nonrigid placement atlas](https://transverse-isotropy-placements.leapingmedal8.chatgpt.site/), follow one material mark into the current body. Start with a cylindrical shell. Give the finished helix a rise per turn. The pitch angle then depends on the finished circumference. Changing the hole changes that circumference, so the line to draw on the original material has to be recovered using the placement. See [Figure 15, p. 49](../release/Transverse_Isotropy.pdf#page=52).

For all six families, first select the placement constants in Table 4. Consult Table 5 for the nonrigid rows. In [Figures 18–23](../release/Transverse_Isotropy.pdf#page=58) compare the marked particle and tangent before and after the placement. When a shell is shown flat, compare the material grid as well as the fiber. A shear can preserve one tangent and change the surrounding grid.

## Start from the neighbors

[![Six examples including a straight stack, radial lines, circular fibers, two helical bundles, and normal entries. Each has at least one vanishing measurement.](images/sixmeasures.png)](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=gallery)

**Figure 42, p. 98.** Each bold heading gives one requirement. Each panel shows one way to meet it. In A and B, cover the blue-green neighbors. Either gold line is straight. Reveal them again. In B adjacent radial lines spread apart in the horizontal plane while their separation in height stays fixed. The same observation detects shear. In D and E even the entire gold helix is the same. The [helix experiment](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=helix) lets you compare their neighbors.

[![Six layouts with five through zero independent similarities. Parallel lines and point rays give way to spirals, helices, and two computed fields.](images/sixcounts.png)](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=gallery)

**Figure 43, p. 99.** Count continuous motions of the whole drawing, including changes of scale. The plane spirals and the straight turning layers in Figure 42A both have three independent similarities. So the count alone does not tell us whether an individual fiber bends. The last two panels agree along a diameter of the initial disk. The neighboring arrows distinguish them.

## Return to the disk

[Prescribe a disk](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=disk) and compare a direction sampled at a fixed site with the tangent of a moving fiber crossing successive cuts. In Figures 32–33 the marked fiber starts at a radius of π/8. Its radius at height 10 is about 6.09 times as large. This is a numerical example. Theorem 14.2 gives local existence and uniqueness.

[Choose comparison data](https://transverse-isotropy-fibers.leapingmedal8.chatgpt.site/?page=data) to ask whether requiring a copied drawing determines its neighbors. Theorem 43.1 counts generators on a whole disk. Figure 74 explains why data on one side of the acoustic surface cannot substitute for the disk. The [supporting calculations](../research/README.md) follow this last question through Section 48.

## Offline examples

For a local comparison download or clone this repository and open an HTML file from [verification/offline](../verification/offline) in a browser. The files illustrate selected constructions. The two live atlases are separate projects.

| File | Experiment |
| --- | --- |
| [Helices.html](../verification/offline/Helices.html) | Figure 39. Keep the marked fiber and change the rule for its neighbors. |
| [Fibers.html](../verification/offline/Fibers.html) | Figures 31–33. Move the cut through four precomputed datasets. |
| [Bisectors.html](../verification/offline/Bisectors.html) | Figure 52. Keep the guide and vary the second angle profile. |
| [Three.html](../verification/offline/Three.html) | Figures 55–56. Change the turning rate and watch for a gain of symmetry. |
