# Reports which build of the shared object is loaded, for gates that are not
# valid on both. mode is "reference" when the package was configured with
# --enable-reference-build (on Windows, with the DBARTS_REFERENCE_BUILD
# environment variable set), which sums in one order on every processor, though
# a weighted product may round differently between two; it is "shipped"
# otherwise. Recorded bitwise baselines and
# seed-locked snapshot values are pinned to the reference build, so a test
# holding such a value must exit unless mode is "reference". compiled.isa
# names the instruction sets the binary carries and simd.level is the level of
# the processor, the same integer C_dbarts_getMaxSIMDInstructionSet returns. The
# binary need carry nothing for that level: the loops run are those of the
# highest one it has at or below it, plain C where it has none. fp.contract is the multiply-add
# contraction the object was compiled under: "on" (within one expression; the
# reference build and clang), "off" (no fused multiply-add on the target) or
# "fast" (GCC's default). A test that compares two code paths bitwise holds
# only where it is not "fast".
#
# Unexported on purpose: a development and test hook, not package API.
buildInfo <- function() {
  .Call(C_dbarts_buildInfo)
}
