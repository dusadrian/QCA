#ifndef QCA_ENUMERATE_MODELS_H
#define QCA_ENUMERATE_MODELS_H

#include "qca_rinternals.h"
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Enumeration keeps every PI identity, including equal and dominated columns.
   States partition covers by the first available PI covering a chosen row. */
typedef struct {
    int ready, pivot, next;
} QCAEnumFrame;

typedef struct {
    int offset, width, count, index;
} QCAEnumPart;

typedef struct {
    const int *chart;
    int rows, cols, k, words;
    QCAEnumFrame *frames;
    unsigned char *active, *packed, *columns;
    uint64_t *masks, *uncovered;
    uint64_t *anchors, *pending;
    QCAEnumPart *parts;
    int *partial, partial_capacity;
    int *chosen, *output;
    size_t count, capacity;
    int complete;
} QCAEnum;

static int qca_enum_popcount(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(x);
#else
    int count = 0;
    while (x) { x &= x - 1; ++count; }
    return count;
#endif
}

static int qca_enum_int_compare(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static void qca_enum_emit(QCAEnum *s) {
    size_t limit = (size_t)INT_MAX / s->k;
    if (s->count == limit) error("Too many enumerated models for the solution matrix.");
    if (s->count == s->capacity) {
        size_t capacity = s->capacity ? s->capacity * 2 : 64;
        if (capacity > limit) capacity = limit;
        if (capacity > SIZE_MAX / sizeof(int) / s->k)
            error("Enumerated solution matrix is too large.");
        if (s->output) s->output = R_Realloc(s->output, capacity * s->k, int);
        else s->output = R_Calloc(capacity * s->k, int);
        s->capacity = capacity;
    }
    int *record = s->output + s->count * s->k;
    memcpy(record, s->chosen, (size_t)s->k * sizeof(int));
    /* The chosen PI indices are usually a short, nearly ordered vector. */
    if (s->k <= 64) {
        for (int i = 1; i < s->k; ++i) {
            int j = i, value = record[i];
            while (j && record[j - 1] > value) {
                record[j] = record[j - 1];
                --j;
            }
            record[j] = value;
        }
    } else {
        qsort(record, (size_t)s->k, sizeof(int), qca_enum_int_compare);
    }
    ++s->count;
}

static int qca_enum_compare(QCAEnum *s, size_t a, size_t b) {
    const int *x = s->output + a * s->k, *y = s->output + b * s->k;
    for (int i = 0; i < s->k; ++i) {
        if (x[i] != y[i]) return x[i] < y[i] ? -1 : 1;
    }
    return 0;
}

static void qca_enum_swap(QCAEnum *s, size_t a, size_t b) {
    int *x = s->output + a * s->k, *y = s->output + b * s->k;
    for (int i = 0; i < s->k; ++i) {
        int temp = x[i]; x[i] = y[i]; y[i] = temp;
    }
}

static void qca_enum_sift(QCAEnum *s, size_t root, size_t end) {
    while (root < end / 2) {
        size_t child = root * 2 + 1;
        if (child + 1 < end && qca_enum_compare(s, child, child + 1) < 0) ++child;
        if (qca_enum_compare(s, root, child) >= 0) break;
        qca_enum_swap(s, root, child);
        root = child;
    }
}

/* In-place heapsort preserves the previous combination order without global
   comparator state or another full copy of a potentially large result. */
static void qca_enum_heapsort(QCAEnum *s) {
    for (size_t start = s->count / 2; start > 0;) {
        --start;
        if ((start & 1023U) == 0) R_CheckUserInterrupt();
        qca_enum_sift(s, start, s->count);
    }
    for (size_t end = s->count; end > 1;) {
        --end;
        if ((end & 1023U) == 0) R_CheckUserInterrupt();
        qca_enum_swap(s, 0, end);
        qca_enum_sift(s, 0, end);
    }
}

/* Every record contains k one-based PI indices and count * k <= INT_MAX.
   Partition in place on successive bytes, most significant first. */
static unsigned int qca_enum_digit(QCAEnum *s, size_t row, int term, int shift) {
    return ((unsigned int)(s->output[row * s->k + term] - 1) >> shift) & 255U;
}

static void qca_enum_radix(QCAEnum *s, unsigned int first, unsigned int end,
                           int term, int shift, int high, unsigned int *next) {
    if (end - first < 24) {
        for (unsigned int i = first + 1; i < end; ++i) {
            unsigned int j = i;
            while (j > first && qca_enum_compare(s, j - 1, j) > 0) {
                qca_enum_swap(s, j - 1, j);
                --j;
            }
        }
        return;
    }

    unsigned int limit[256] = {0};
    unsigned int buckets = ((unsigned int)(s->cols - 1) >> shift) + 1;
    if (buckets > 256) buckets = 256;
    for (unsigned int i = first; i < end; ++i) {
        if ((i & 4095U) == 0) R_CheckUserInterrupt();
        ++limit[qca_enum_digit(s, i, term, shift)];
    }
    unsigned int offset = first;
    for (unsigned int b = 0; b < buckets; ++b) {
        next[b] = offset;
        offset += limit[b];
        limit[b] = offset;
    }
    /* next[b] is the first unfilled position in bucket b. A swap fills
       the destination and leaves another record to inspect here. */
    unsigned int moves = 0;
    for (unsigned int b = 0; b < buckets; ++b) {
        while (next[b] < limit[b]) {
            if ((++moves & 4095U) == 0) R_CheckUserInterrupt();
            unsigned int dest = qca_enum_digit(s, next[b], term, shift);
            if (dest == b) ++next[b];
            else qca_enum_swap(s, next[b], next[dest]++);
        }
    }

    if (shift) shift -= 8;
    else {
        if (++term == s->k) return;
        shift = high;
    }
    for (unsigned int b = 0; b < buckets; ++b) {
        if (limit[b] - first > 1)
            qca_enum_radix(s, first, limit[b], term, shift, high, next);
        first = limit[b];
    }
}

static void qca_enum_sort(QCAEnum *s) {
    int bytes = 1;
    for (unsigned int key = s->cols - 1; key > 255; key >>= 8) ++bytes;
    /* One 256-entry boundary array per digit. Bound recursion independently
       of both the width of the input and the number of solutions. */
    if (s->count < (bytes == 1 ? 96U : 192U) || s->k > 16 / bytes) {
        qca_enum_heapsort(s);
        return;
    }
    unsigned int next[256];
    int high = (bytes - 1) * 8;
    qca_enum_radix(s, 0, (unsigned int)s->count, 0, high, high, next);
}

/* Returns -2 for infeasibility and -1 when coverage is already complete.
   Bounds use only necessary coverage conditions, never PI dominance. */
static int qca_enum_pivot(QCAEnum *s, unsigned char *active,
                          uint64_t *uncovered, int slots, int *bound) {
    int available = 0, remaining = 0, max_gain = 0;
    for (int w = 0; w < s->words; ++w) remaining += qca_enum_popcount(uncovered[w]);
    for (int c = 0; c < s->cols; ++c) {
        if (!active[c]) continue;
        ++available;
        int gain = 0;
        for (int w = 0; w < s->words; ++w)
            gain += qca_enum_popcount(uncovered[w] & s->masks[(size_t)c * s->words + w]);
        if (gain > max_gain) max_gain = gain;
    }
    if (available < slots || (int64_t)slots * max_gain < remaining) return -2;
    if (!remaining) return -1;

    int pivot = -1, least = INT_MAX, packing = 0;
    memset(s->packed, 0, (size_t)s->cols);
    if (bound) memset(s->anchors, 0, (size_t)s->words * sizeof(uint64_t));
    for (int r = 0; r < s->rows; ++r) {
        if (!(uncovered[r >> 6] & (UINT64_C(1) << (r & 63)))) continue;
        int support = 0, disjoint = 1;
        for (int c = 0; c < s->cols; ++c) {
            if (active[c] && s->chart[(size_t)c * s->rows + r]) {
                ++support;
                if (s->packed[c]) disjoint = 0;
            }
        }
        if (!support) return -2;
        if (support < least) { least = support; pivot = r; }
        /* Rows with disjoint candidate supports require distinct PIs. */
        if (disjoint) {
            if (++packing > slots) return -2;
            if (bound) s->anchors[r >> 6] |= UINT64_C(1) << (r & 63);
            for (int c = 0; c < s->cols; ++c)
                if (active[c] && s->chart[(size_t)c * s->rows + r]) s->packed[c] = 1;
        }
    }
    /* At equality each slot belongs to a different packed row. Even a PI
       covering many other rows cannot be used outside these supports. */
    if (packing == slots) memcpy(active, s->packed, (size_t)s->cols);
    if (bound) *bound = packing;
    return pivot;
}

static int qca_enum_search(QCAEnum *s, int start, int end, QCAEnumPart *part);

/* A later component may have no solution. Keep at most 256 KiB of local
   PI indices before falling back to the ordinary search, without emitting
   any partial products. */
static int qca_enum_save_part(QCAEnum *s, QCAEnumPart *part, int start) {
    const int limit = 65536;
    int offset = part->offset + part->count * part->width;
    if (part->width > limit - offset) return 0;
    if (offset + part->width > s->partial_capacity) {
        int size = 2 * (offset + part->width);
        if (size < 64) size = 64;
        if (size > limit) size = limit;
        s->partial = R_Realloc(s->partial, size, int);
        s->partial_capacity = size;
    }
    memcpy(s->partial + offset, s->chosen + start, (size_t)part->width * sizeof(int));
    ++part->count;
    return 1;
}

/* Grow one connected component through active PIs and uncovered rows only.
   A PI touching the component brings all its uncovered rows with it. */
static void qca_enum_component(QCAEnum *s, const unsigned char *active,
                               uint64_t *rows, unsigned char *columns) {
    memset(columns, 0, (size_t)s->cols);
    memset(rows, 0, (size_t)s->words * sizeof(uint64_t));
    for (int w = 0; w < s->words; ++w) {
        if (s->pending[w]) {
            rows[w] = s->pending[w] & -s->pending[w];
            break;
        }
    }
    int changed;
    do {
        R_CheckUserInterrupt();
        changed = 0;
        for (int c = 0; c < s->cols; ++c) {
            if (!active[c] || columns[c]) continue;
            const uint64_t *mask = s->masks + (size_t)c * s->words;
            int w = 0;
            while (w < s->words && !(rows[w] & mask[w])) ++w;
            if (w == s->words) continue;
            columns[c] = 1;
            for (w = 0; w < s->words; ++w) {
                uint64_t extra = s->pending[w] & mask[w] & ~rows[w];
                if (extra) {
                    rows[w] |= extra;
                    changed = 1;
                }
            }
        }
    } while (changed);
}

/* Each component needs at least one PI per packed row. Find its actual
   minimum within the remaining budget. Reuse the child levels for local
   searches, without nesting further decompositions. Return 1 if this
   handles the entire branch (including infeasibility), 0 to search it
   normally. */
static int qca_enum_components(QCAEnum *s, int depth, int bound) {
    unsigned char *active = s->active + (size_t)depth * s->cols;
    uint64_t *uncovered = s->uncovered + (size_t)depth * s->words;
    uint64_t *rows = uncovered + s->words;
    int slack = s->k - depth - bound, used = 0, n = 0;
    memcpy(s->pending, uncovered, (size_t)s->words * sizeof(uint64_t));
    int more = 1;
    while (more) {
        qca_enum_component(s, active, rows, s->columns);
        int lower = 0;
        more = 0;
        for (int w = 0; w < s->words; ++w) {
            s->pending[w] &= ~rows[w];
            if (s->pending[w]) more = 1;
            lower += qca_enum_popcount(rows[w] & s->anchors[w]);
        }
        if ((!n && !more) || !lower) return 0;
        QCAEnumPart *part = s->parts + n++;
        *part = (QCAEnumPart){.offset = used, .width = lower};
        for (;;) {
            memcpy(active + s->cols, s->columns, (size_t)s->cols);
            if (!qca_enum_search(s, depth + 1, depth + 1 + part->width, part)) return 0;
            if (part->count) break;
            if (!slack) return 1;
            --slack;
            ++part->width;
        }
        used += part->count * part->width;
    }
    /* A caller can request more than the minimum. In that case larger
       local covers and even zero-gain columns may also be needed. */
    if (slack) return 0;

    int i;
    do {
        int pos = depth;
        for (i = 0; i < n; ++i) {
            QCAEnumPart *part = s->parts + i;
            int offset = part->offset + part->index * part->width;
            memcpy(s->chosen + pos, s->partial + offset, (size_t)part->width * sizeof(int));
            pos += part->width;
        }
        if ((s->count & 1023U) == 0) R_CheckUserInterrupt();
        qca_enum_emit(s);
        for (i = n - 1; i >= 0; --i) {
            if (++s->parts[i].index < s->parts[i].count) break;
            s->parts[i].index = 0;
        }
    } while (i >= 0);
    return 1;
}

static int qca_enum_search(QCAEnum *s, int start, int end, QCAEnumPart *part) {
    int depth = start;
    s->frames[start].ready = 0;
    unsigned long long ticks = 0;
    while (depth >= start) {
        if ((++ticks & 1023ULL) == 0) R_CheckUserInterrupt();
        QCAEnumFrame *frame = s->frames + depth;
        unsigned char *active = s->active + (size_t)depth * s->cols;
        uint64_t *uncovered = s->uncovered + (size_t)depth * s->words;
        if (!frame->ready) {
            if (depth == end) {
                int empty = 1;
                for (int w = 0; w < s->words; ++w) if (uncovered[w]) { empty = 0; break; }
                if (empty) {
                    if (!part) qca_enum_emit(s);
                    else if (!qca_enum_save_part(s, part, start)) return 0;
                }
                --depth;
                continue;
            }
            int slots = end - depth, bound = 0;
            int split = s->parts && !part && slots >= 3;
            frame->pivot = qca_enum_pivot(s, active, uncovered, slots, split ? &bound : NULL);
            if (frame->pivot == -2) { --depth; continue; }
            if (bound > 1 && qca_enum_components(s, depth, bound)) {
                --depth;
                continue;
            }
            frame->next = 0;
            frame->ready = 1;
        }
        int c = frame->next;
        while (c < s->cols && (!active[c] ||
            (frame->pivot >= 0 && !s->chart[(size_t)c * s->rows + frame->pivot]))) ++c;
        if (c == s->cols) { --depth; continue; }
        frame->next = c + 1;
        /* Later siblings exclude this PI; the child includes it. Hence a
           cover containing multiple pivot candidates is emitted only once. */
        active[c] = 0;
        s->chosen[depth] = c + 1;
        memcpy(active + s->cols, active, (size_t)s->cols);
        uint64_t *child = uncovered + s->words;
        for (int w = 0; w < s->words; ++w)
            child[w] = uncovered[w] & ~s->masks[(size_t)c * s->words + w];
        s->frames[++depth].ready = 0;
    }
    return 1;
}

/* Each row owns a sorted list of the PIs covering just that row. */
static int qca_enum_lower_bound(const int *indices, int lo, int hi, int start) {
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (indices[mid] < start) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

/* Extend an increasing prefix only while every remaining row still has
 * a choice. Visiting PI indices in order gives the final matrix order. */
static void qca_enum_choices(QCAEnum *s, int start, int depth, uint64_t todo,
                             const int *offset) {
    const int *indices = s->partial;
    if (!(todo & (todo - 1))) {
        int row = __builtin_ctzll(todo);
        int end = offset[row + 1];
        int first = qca_enum_lower_bound(indices, offset[row], end, start);
        for (int i = first; i < end; ++i) {
            if ((s->count & 1023) == 0) R_CheckUserInterrupt();
            s->chosen[depth] = indices[i] + 1;
            memcpy(s->output + s->count * s->k, s->chosen, (size_t)s->k * sizeof(int));
            ++s->count;
        }
        return;
    }

    int stop = s->cols - 1;
    for (uint64_t rows = todo; rows; rows &= rows - 1) {
        int row = __builtin_ctzll(rows);
        int last = indices[offset[row + 1] - 1];
        if (last < stop) stop = last;
    }
    int skipped = 0;
    for (int c = start; c <= stop; ++c) {
        if (!(s->masks[c] & todo)) {
            if (++skipped < 4) continue;
            /* A large group may already be covered. Jump to the earliest
             * remaining PI instead of rescanning the group for each prefix. */
            int first = stop;
            for (uint64_t rows = todo; rows; rows &= rows - 1) {
                int row = __builtin_ctzll(rows);
                int i = qca_enum_lower_bound(indices, offset[row], offset[row + 1], c);
                if (indices[i] < first) first = indices[i];
            }
            c = first;
        }
        skipped = 0;
        s->chosen[depth] = c + 1;
        qca_enum_choices(s, c + 1, depth + 1, todo ^ s->masks[c], offset);
    }
}

/* With one bit per PI and k equal to the row count, every solution
 * chooses exactly one PI per row, including all tied alternatives. */
static int qca_enum_product(QCAEnum *s) {
    if (s->words != 1 || s->rows != s->k || s->k < 2) return 0;
    int sizes[64] = {0}, offset[65] = {0}, next[64];
    for (int c = 0; c < s->cols; ++c) {
        if ((c & 4095) == 0) R_CheckUserInterrupt();
        uint64_t hit = s->masks[c];
        if (!hit || (hit & (hit - 1))) return 0;
        ++sizes[__builtin_ctzll(hit)];
    }
    size_t count = 1;
    for (int r = 0; r < s->k; ++r) {
        if (!sizes[r] || count > (size_t)INT_MAX / s->k / sizes[r]) return 0;
        count *= sizes[r];
        next[r] = offset[r];
        offset[r + 1] = offset[r] + sizes[r];
    }
    if (count > SIZE_MAX / sizeof(int) / s->k) return 0;

    s->partial = R_Calloc(s->cols, int);
    for (int c = 0; c < s->cols; ++c) {
        if ((c & 4095) == 0) R_CheckUserInterrupt();
        int row = __builtin_ctzll(s->masks[c]);
        s->partial[next[row]++] = c;
    }
    s->output = R_Calloc(count * s->k, int);
    qca_enum_choices(s, 0, 0, UINT64_MAX >> (64 - s->k), offset);
    return 1;
}

static SEXP qca_enum_run(void *data) {
    QCAEnum *s = (QCAEnum *)data;
    size_t levels = (size_t)s->k + 1;
    if (levels > SIZE_MAX / (size_t)s->cols ||
        levels > SIZE_MAX / sizeof(uint64_t) / (size_t)s->words ||
        (size_t)s->cols > SIZE_MAX / sizeof(uint64_t) / (size_t)s->words)
        error("Model enumeration workspace is too large.");
    s->masks = R_Calloc((size_t)s->cols * s->words, uint64_t);
    s->chosen = R_Calloc(s->k, int);
    for (int c = 0; c < s->cols; ++c) {
        if ((c & 1023) == 0) R_CheckUserInterrupt();
        for (int r = 0; r < s->rows; ++r)
            if (s->chart[(size_t)c * s->rows + r])
                s->masks[(size_t)c * s->words + (r >> 6)] |= UINT64_C(1) << (r & 63);
    }
    if (qca_enum_product(s)) {
        s->complete = 1;
        return R_NilValue;
    }

    s->frames = R_Calloc(levels, QCAEnumFrame);
    s->active = R_Calloc(levels * s->cols, unsigned char);
    s->packed = R_Calloc(s->cols, unsigned char);
    s->uncovered = R_Calloc(levels * s->words, uint64_t);
    for (int r = 0; r < s->rows; ++r)
        s->uncovered[r >> 6] |= UINT64_C(1) << (r & 63);
    memset(s->active, 1, (size_t)s->cols);

    /* On small charts the split costs more than direct branching. */
    if (s->cols >= 12 && s->k >= 3) {
        s->columns = R_Calloc(s->cols, unsigned char);
        s->anchors = R_Calloc(s->words, uint64_t);
        s->pending = R_Calloc(s->words, uint64_t);
        s->parts = R_Calloc(s->k, QCAEnumPart);
    }
    qca_enum_search(s, 0, s->k, NULL);
    qca_enum_sort(s);
    if (!s->output) s->output = R_Calloc(1, int);
    s->complete = 1;
    return R_NilValue;
}

static void qca_enum_cleanup(void *data) {
    QCAEnum *s = (QCAEnum *)data;
    R_Free(s->frames); R_Free(s->active); R_Free(s->packed);
    R_Free(s->masks); R_Free(s->uncovered); R_Free(s->chosen);
    R_Free(s->columns); R_Free(s->anchors); R_Free(s->pending);
    R_Free(s->parts); R_Free(s->partial);
    if (!s->complete) R_Free(s->output);
}

static void qca_enumerate_fixed_models(const int *chart, int rows, unsigned int cols,
                                      int k, int **solutions, int *nr, int *nc) {
    if (k <= 0 || cols > INT_MAX || (unsigned int)k > cols) {
        *nr = 0; *nc = 0;
        return;
    }
    QCAEnum s = {.chart = chart, .rows = rows, .cols = (int)cols, .k = k,
                 .words = rows / 64 + (rows % 64 != 0)};
    R_ExecWithCleanup(qca_enum_run, &s, qca_enum_cleanup, &s);
    R_Free(*solutions);
    *solutions = s.output;
    *nr = k;
    *nc = (int)s.count;
}

#endif
