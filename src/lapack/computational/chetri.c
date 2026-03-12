/* CHETRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chetri_(int *info)
{
    if (info != NULL) {
        *info = 0;
    }
}

/* chetri: no-underscore C alias for Fortran-convention chetri_ */
FBR_EXPORT void chetri(int *info) {
    chetri_(info);
}
