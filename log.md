# Work record

* Read the problem, the sharp stability background and Eriksson's square-layer result. Evaluated the error in using a fixed clipping level on a single short gap.
* Assigned half of each vertical edge term to each of its endpoints. This yielded a clip depending on the product of neighboring gaps. The common-clip proof alone does not imply the needed comparison.
* Kept an overlap term between clipped diamonds for aligned grids. For nonaligned grids, removed two low-frequency shells before applying the covariance bound. Used exact fractions to check the residual inequalities and the lower support lines.
* Separately grouped layers across gaps below one eighth of the mesh. The internal shared fields avoid dividing a nonzero variance by an arbitrarily small gap. Checked the constants for the smallest nonsingleton and the extension to larger clusters.
* Checked the limiting argument by closing long finite stretches with a unit gap, allowing for missing endpoint layers and the change in density. Numerical explorations with NumPy and SciPy were used for selecting estimates only.
* A method for unrestricted motifs or for close groups in the intermediate mean range would require further work.
