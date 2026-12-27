#ifndef MISC_LINEAR_ALGEBRA_H
#define MISC_LINEAR_ALGEBRA_H

#include <stdbool.h>
#include <misc/stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

// z = y - x; z must be distinct from x and y
void misc_subtractVectors(const double* restrict x, misc_size_t length, const double* restrict y, double* restrict z);

// y := alpha * x + y
extern void (*misc_addVectorsInPlace)(const double* restrict x, misc_size_t length, double* restrict y);
extern void (*misc_subtractVectorsInPlace)(const double* restrict x, misc_size_t length, double* restrict y);
extern void (*misc_addVectorsInPlaceWithMultiplier)(const double* restrict x, misc_size_t length, double alpha, double* restrict y);

// x := x + alpha
extern void (*misc_addScalarToVectorInPlace)(double* x, misc_size_t length, double alpha);
 
// x: = alpha
bool misc_vectorIsConstant(const double* d, misc_size_t length);
extern void (*misc_setVectorToConstant)(double* x, misc_size_t length, double alpha);
void misc_setIndexedVectorToConstant(double* restrict x, const misc_index_t* restrict indices, misc_size_t length, double alpha);
  
// x := alpha * x
void misc_scalarMultiplyVectorInPlace(double* x, misc_size_t length, double alpha);

double misc_sumIndexedVectorElements(const double* x, const misc_index_t* indices, misc_size_t length);

#ifdef __cplusplus
}
#endif

#endif // define MISC_LINEAR_ALGEBRA_H

