/* Local binary handoff: an int32 tip count followed by R dist columns of doubles. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "matrix.h"
#include "qseqs.h"
#include "filebuff.h"

Qseqs **__real_loadPhy(Matrix *, Qseqs **, Qseqs *, FileBuff *, char, char);

Qseqs **__wrap_loadPhy(Matrix *matrix, Qseqs **names, Qseqs *header,
                       FileBuff *input, char separator, char quotes) {
    const char *path = getenv("HS_PACKED_DIST");
    static int consumed;
    if (!path) return __real_loadPhy(matrix, names, header, input, separator, quotes);
    if (consumed) {
        matrix->n = 0;
        return names;
    }
    FILE *fp = fopen(path, "rb");
    int32_t n;
    if (!fp || fread(&n, sizeof(n), 1, fp) != 1 || n < 3) {
        fprintf(stderr, "Cannot read the packed distance header\n");
        exit(1);
    }
    for (int i = 0; i < matrix->size; ++i) destroyQseqs(names[i]);
    if (matrix->size < n) ltdMatrix_realloc(matrix, n);
    free(names);
    names = calloc(matrix->size, sizeof(*names));
    double *column = malloc((size_t)n * sizeof(*column));
    if (!names || !column) exit(1);
    for (int i = 0; i < matrix->size; ++i) {
        names[i] = setQseqs(32);
        if (i < n) names[i]->len = sprintf((char *)names[i]->seq, "t%05d", i + 1);
    }
    matrix->n = n;
    header->len = 0;
    for (int j = 0; j < n - 1; ++j) {
        size_t length = (size_t)(n - j - 1);
        if (fread(column, sizeof(double), length, fp) != length) {
            fprintf(stderr, "Truncated packed distance matrix\n");
            exit(1);
        }
        for (int i = j + 1; i < n; ++i) matrix->mat[i][j] = column[i - j - 1];
    }
    if (fgetc(fp) != EOF || ferror(fp)) exit(1);
    free(column);
    fclose(fp);
    consumed = 1;
    return names;
}
