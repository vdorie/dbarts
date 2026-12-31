#include <rc/util.h>

#include <stdarg.h>
#include <misc/stddef.h> // size_t
#include <string.h> // strcmp, strncmp

SEXP rc_setDims(SEXP obj, ...)
{
  va_list dimsPointer;
  va_start(dimsPointer, obj);
  int dim = va_arg(dimsPointer, int);
  size_t numDims = 0;
  while (dim >= 0) {
    ++numDims;
    dim = va_arg(dimsPointer, int);
  }
  va_end(dimsPointer);
  
  if (numDims == 0) return obj;
  
  SEXP dimsExpr = PROTECT(Rf_allocVector(INTSXP, (R_xlen_t) numDims));
  int* dims = INTEGER(dimsExpr);
  va_start(dimsPointer, obj);
  for (size_t i = 0; i < numDims; ++i)
    dims[i] = va_arg(dimsPointer, int);
  va_end(dimsPointer);
  
  R_do_slot_assign(obj, R_DimSymbol, dimsExpr);
  
  UNPROTECT(1);
  
  return obj;
}

SEXP rc_getListElement(SEXP list, const char* name)
{
  SEXP names = PROTECT(rc_getNames(list));
  if (Rf_isNull(names)) {
    UNPROTECT(1);
    return R_NilValue;
  }
  
  SEXP result = R_NilValue;
  size_t len = rc_getLength(names);
  for (size_t i = 0; i < len; ++i) {
    if (strcmp(name, CHAR(STRING_ELT(names, i))) == 0) {
      result = VECTOR_ELT(list, i);
      break;
    }
  }
  
  UNPROTECT(1);
  return result;
}

bool rc_isS4Null(SEXP obj)
{
  if (!Rf_isSymbol(obj)) return false;
  
  const char* symbolName = CHAR(PRINTNAME(obj));
  
  if (strncmp(symbolName, "\1NULL\1", 6) == 0) return true;
    
  return false;
}
