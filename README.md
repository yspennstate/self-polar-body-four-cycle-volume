# The volume bounded by the 4-periodic hypersurface of a symplectically self-polar body

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25110804.svg)](https://doi.org/10.5281/zenodo.25110804)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25110804

Current version on Zenodo: https://doi.org/10.5281/zenodo.25160074

## Abstract

Berezovik and Bialy showed that the outer billiard of a smooth symplectically self-polar convex body $X\subset\mathbb{R}^{2n}$ has an invariant hypersurface $Y$ made of centrally symmetric 4-periodic orbits, and asked how the volume bounded by $Y$ is related to the volume of $X$. In the plane the ratio is always $2$, and for the Euclidean ball in $\mathbb{R}^{2n}$ it is $2^n$. We show that in $\mathbb{R}^4$ the ratio is not constant: there is a smooth symplectically self-polar convex body with positive definite second fundamental form for which the volume bounded by $Y$ is strictly less than $4\mathrm{vol}(X)$. The body is an explicit perturbation of the ball, and the proof rests on an exact formula for the change in the two volumes in terms of the complex Hessian of the perturbing potential.

## Files

- `self-polar-body-four-cycle-volume.tex`, `self-polar-body-four-cycle-volume.pdf`: the paper.
- `check_volume.py`: Python 3, standard library only, exact rational arithmetic, no random input. It expands the Hessian of the potential on the sphere, computes the sphere mean of the Hessian expression of Lemma 3.1 by exact polynomial moments (it is $-32/7$ for the potential of the paper, and $0$ for the unperturbed and quadratic cases and for the planar analogue), checks the averaged Jacobian identity at sample points, and evaluates the error bound of Section 5.
- `CHECK.log`: the output of `python3 check_volume.py`.

## Reference

M. Berezovik and M. Bialy, Outer billiards of symplectically self-polar convex bodies, Math. Ann. 394 (2026), Paper No. 5, https://doi.org/10.1007/s00208-026-03400-0 (Question 6.2).
