/* CUNGHR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cunghr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunghr: no-underscore C alias for Fortran-convention cunghr_ */
void cunghr(int *info) {
    cunghr_(info);
}
