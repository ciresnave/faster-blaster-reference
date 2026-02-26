/* ZGTTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgttrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgttrs: no-underscore C alias for Fortran-convention zgttrs_ */
void zgttrs(int *info) {
    zgttrs_(info);
}
