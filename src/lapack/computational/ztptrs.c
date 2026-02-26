/* ZTPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztptrs: no-underscore C alias for Fortran-convention ztptrs_ */
void ztptrs(int *info) {
    ztptrs_(info);
}
