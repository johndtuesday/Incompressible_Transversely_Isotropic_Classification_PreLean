# What the programs check

[Build and replay](../RUN.md) · [Proof map](../docs/Review.md) · [Source index](../docs/Source_index.md)

Run **make replay** at the root to execute [the driver](verify.py). It compares the output of 24 groups with the [recorded results](checks) and finishes with six paired drawings. Run an individual program with, for example, `python -B verification/code/sheet.py`. The short paths printed in the appendices are relative to this directory.

## Algebra and geometry

| Where to look | Program and purpose |
| --- | --- |
| Opening experiments and constitutive response | [review_links](code/review_links.py), [comparisons](code/comparisons.py), and [links](code/links.py) check the sector, special layouts, tractions, and flux examples. |
| Part I | [identities](code/identities.py) checks variations, polynomial test spaces, and the reductions of the constitutive tests. |
| Parts II–III | [atlas_checks](code/atlas_checks.py) evaluates volume factors, carried directions, and pressure identities. [cartesian](code/cartesian.py) tests selected examples in fixed coordinates. |
| Family 5 | [sheet](code/sheet.py) evaluates the 125-column minor in Appendix A. The [pivot record](checks/sheet.txt) gives determinant 385 modulo 1009 in the specified row order. This is a nonvanishing certificate for the rational minor. [branches](code/branches.py) checks the eliminations in Appendix B. |
| Parts IV–V | [geometry](code/geometry.py) and [rows](code/rows.py) check local differential identities, force balance, and row geometry. |
| No spreading | [euler](code/euler.py) checks the pressure reconstruction, including the entries in Appendix E. [saddle](code/saddle.py) substitutes the saddle expansions into the Cartesian equations through degree six. |
| No twisting | [twist](code/twist.py) and [compatibility](code/compatibility.py) test normal evolution, its compatibility equations, and stationary planar profiles. |
| No shearing | [shear](code/shear.py) checks frame compatibility. [round_audit](code/round_audit.py) checks the unscaled frame equations and Cartesian examples. |
| Three similarities | [three](code/three.py) and [axis_audit](code/axis_audit.py) test generators, changes of basis, and common-axis recovery. |
| Two similarities | [orbits](code/orbits.py), [exceptional](code/exceptional.py), and [cone_checks](code/cone_checks.py) check reduced equations and exceptional branches, including the spherical obstruction. |
| One similarity | [one](code/one.py) and [disk_audit](code/disk_audit.py) check force, disk, screw, and rim calculations. [continuation](code/continuation.py) checks the characteristic signs, weighted flux, and parts of the obstruction in [reference 4](../research/README.md). |
| Paired views | [layouts](code/layouts.py) with `--check` compares material grids, fibers, and tangents in all six placement examples. See the [record](checks/paired.txt). |

## Numerical comparisons

- [check_numerical](code/check_numerical.py) repeats four cases at three resolutions against the [recorded diagnostics](checks/numerical.txt). [samples](code/samples.py) checks the arrows and [fiber crossings](checks/crossings.txt) in Figures 31–33. The factor 6.09 is a sampled change of radius.
- [rim](code/rim.py) repeats the small-disk solve of §45 and checks the force and twist away from the collocation points. See the [three resolutions](checks/rim.txt).
- [cylinder](code/cylinder.py) compares a circular solution with a change of trace in §47. [continuation_figures](code/continuation_figures.py) compares spatial inclinations and independently integrates the proposed paths in Figure 72. See [cylinder results](checks/cylinder.txt) and [offsets](checks/continuation_figures.txt).
- The [gallery generator](code/galleries.py) records the sampled [curves and marked points](checks/gallery-data) for Figures 42 and 43. Each panel is a representative. The classification of the fields is established in the text.
- The four [offline examples](offline) have tests of their JavaScript calculations and controls. Run **make viewers** with Node.js. These tests concern the local files. The live websites are separate.

The scripts check selected identities, finite computations, and numerical consistency. They cannot certify smooth existence, exhaustiveness, or every estimate in the supporting papers. See [review questions](../docs/Review.md).
