#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
double Rf_qnorm5(double, double, double, int, int);
double Rf_qchisq(double, double, int, int);
double dbarts_nmath_qnorm5(double p, double m, double s, int l, int g) { return Rf_qnorm5(p, m, s, l, g); }
double dbarts_nmath_qchisq(double p, double d, int l, int g) { return Rf_qchisq(p, d, l, g); }
void ext_throwError(const char* f, ...) { va_list a; va_start(a, f); vfprintf(stderr, f, a); va_end(a); exit(3); }
void ext_issueWarning(const char* f, ...) { (void) f; }
void ext_printf(const char* f, ...) { (void) f; }
