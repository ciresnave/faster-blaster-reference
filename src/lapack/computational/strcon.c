/* STRCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void strcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* strcon: no-underscore C alias for Fortran-convention strcon_ */
void strcon(int *info) {
    strcon_(info);
}
