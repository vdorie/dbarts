#ifndef TESTS_CPP_SPEC_APPEND_RELEASED_H
#define TESTS_CPP_SPEC_APPEND_RELEASED_H

#include <stddef.h>

struct dbarts_sampler_t;

/* Reads the facts of a sampler of two forests as a program built against the
 * shipped header does, from a library whose elements are larger, and exits with
 * a message unless the counts are these and nothing else was written. */
void readReleasedForests(struct dbarts_sampler_t* sampler, size_t numTrees,
                         size_t numTreatmentTrees);

#endif
