# The object as a save and a reload leave it, through a buffer in memory: the
# bytes are those of an uncompressed saveRDS() file, without the cost of
# compressing one. An external pointer does not survive it, so a sampler comes
# back with its engine gone and is re-created from its stored state at first
# use. Each call returns a new object that shares nothing with the original.
reloadOf <- function(object) unserialize(serialize(object, NULL))
