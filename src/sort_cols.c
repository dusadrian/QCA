#include "qca_r.h"
#include "sort_cols.h"
#include <string.h>
#include <R_ext/Utils.h>


/* Stable counting pass. The caller lends us the first foundPI entries of
   the as yet unwritten PI matrix. Wide keys use the original comparison pass. */
static bool count_columns(const int *values, int stride, int *order, int *scratch,
                          unsigned int n, bool literal) {
    unsigned int next[256] = {0};
    unsigned int high = 0;
    for (unsigned int j = 0; j < n; ++j) {
        unsigned int key = values[(size_t)j * stride];
        if (key >= 256) return false;
        ++next[key];
        if (key > high) high = key;
    }
    if (next[high] == n) return true;

    /* Wildcards follow all fixed values. With no wildcard the original
       second pass excludes the last entry of the descending order, i.e.
       the last occurrence of the smallest value. Keep that entry last. */
    unsigned int start = 0, last = n;
    if (literal && next[0] == 0) {
        unsigned int low = 1;
        while (!next[low]) ++low;
        last = next[low] - 1;
    }
    for (unsigned int key = literal ? 1 : 0; key <= high; ++key) {
        unsigned int count = next[key];
        next[key] = start;
        start += count;
    }
    if (literal) next[0] = start;
    for (unsigned int j = 0; j < n; ++j) {
        int col = order[j];
        int key = values[(size_t)col * stride];
        scratch[next[key]++] = col;
    }
    if (last < n) {
        int col = scratch[last];
        memmove(scratch + last, scratch + last + 1, (n - last - 1) * sizeof(int));
        scratch[n - 1] = col;
    }
    memcpy(order, scratch, (size_t)n * sizeof(int));
    return true;
}

void sort_cols(
    int *p_matrix,
    int *sortcols,
    int *p_ck,
    const int nconds,
    unsigned int foundPI,
    int *scratch
) {
    
    /*
    // simulate this:
    sortExpressions <- function(mat) {
        
        for (i in rev(seq(ncol(mat)))) {
            mat <- mat[order(mat[, i], decreasing = TRUE), , drop = FALSE]
            if (length(wx <- which(mat[, i] > 0)) > 0) {
                rest <- if (max(wx) == nrow(mat)) NULL else seq(max(wx) + 1, nrow(mat))
                mat <- mat[c(order(mat[wx, i]), rest), , drop = FALSE]
            }
        }
        
        return(mat[order(apply(mat, 1, function(x) sum(x > 0))), , drop = FALSE])
    }
    */
    
    int temp;
    bool counting = foundPI >= 10;
    for (int i = nconds - 1; i >= 0; i--) {
        if (counting) {
            R_CheckUserInterrupt();
            if (count_columns(p_matrix + i, nconds, sortcols, scratch, foundPI, true))
                continue;
        }
        for (unsigned int c1 = 0; c1 < foundPI; c1++) {
            for (unsigned int c2 = c1 + 1; c2 < foundPI; c2++) {
                if (p_matrix[sortcols[c1] * nconds + i] < p_matrix[sortcols[c2] * nconds + i]) {
                    
                    temp = sortcols[c2];
                    
                    for (int c3 = c2; c3 > c1; c3--) {
                        sortcols[c3] = sortcols[c3 - 1];
                    }
                    
                    sortcols[c1] = temp;
                }
            }
        }
        
        Rboolean nonzero = true;
        unsigned int zeroidx = 0;
        while(zeroidx < foundPI && nonzero) {
            
            nonzero = p_matrix[sortcols[zeroidx] * nconds + i];
            zeroidx++;
            
        }
        
        zeroidx--;
        
        for (unsigned int c1 = 0; c1 < zeroidx; c1++) {
            for (unsigned int c2 = c1 + 1; c2 < zeroidx; c2++) {
                if (p_matrix[sortcols[c1] * nconds + i] > p_matrix[sortcols[c2] * nconds + i]) {
                    
                    temp = sortcols[c2];
                    
                    for (int c3 = c2; c3 > c1; c3--) {
                        sortcols[c3] = sortcols[c3 - 1];
                    }
                    
                    sortcols[c1] = temp;
                }
            }
        }
    }
    
    if (counting && count_columns(p_ck, 1, sortcols, scratch, foundPI, false))
        return;

    for (unsigned int c1 = 0; c1 < foundPI; c1++) {
        for (unsigned int c2 = c1 + 1; c2 < foundPI; c2++) {
            if (p_ck[sortcols[c1]] > p_ck[sortcols[c2]]) {
                
                temp = sortcols[c2];
                    
                for (int c3 = c2; c3 > c1; c3--) {
                    sortcols[c3] = sortcols[c3 - 1];
                }
                
                sortcols[c1] = temp;
            }
        }
    }
}
