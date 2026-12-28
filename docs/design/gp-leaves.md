# Gaussian-process leaves

Status: OUT since 2026-12-27 (dec-B1098). dbarts has no Gaussian-process leaf and no `gp()`.

`leaf.prior = gp(...)` fitted, in each leaf, a smooth function of a few chosen covariates. It landed in
2026-07 and never reached a release. It came out because its lengthscales were fixed, a leaf past 256 rows
fell back to a constant, and a prediction far from the data came with no spread; no package that uses dbarts
needed it. What replaces it, if anything does, is designed from the ground up after 1.0-0 and owes nothing to
that code.

The last commit that has the code, its tests and its help is
fb536f0ab73b54067b4bd8aa495336da11091d43. This note as it stood there, with the model, the
landing notes and the design of a move strategy for leaves without a closed-form marginal (its Part 2, never
built), is
[docs/design/gp-leaves.md:1-713](https://github.com/vdorie/dbarts/blob/fb536f0ab73b54067b4bd8aa495336da11091d43/docs/design/gp-leaves.md#L1-L713).
