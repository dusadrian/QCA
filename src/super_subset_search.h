#ifndef QCA_SUPER_SUBSET_SEARCH_H
#define QCA_SUPER_SUBSET_SEARCH_H

/* Generate candidates for the unprocessed depths of C_superSubset.
 * The caller scores them in the usual order and applies the full redundancy
 * checks. If any search limit is reached, the caller ignores the whole list. */
#define SS_MAX_CONDITIONS 64
#define SS_MAX_HITS 65536
#define SS_MAX_VISITS 4000000

typedef struct {
    int depth;
    int key[]; /* increasing column indices, then zero-based levels */
} SsTerm;

typedef struct {
    int rows, cols, depth, completed, necessity;
    const int *levels, *fuzzy;
    const double *x, *y;
    double sum_y, incl, cov;
    double *mins, *maxs, *floor, *ceiling;
    int columns[SS_MAX_CONDITIONS], values[SS_MAX_CONDITIONS];
    int visits, count, cursor;
    SsTerm **terms;
    int selected[SS_MAX_CONDITIONS];
    int prior_count[2];
    const int *prior[2], *indices[2], *lengths[2];
} SsSearch;

static int ss_compare(const void *left, const void *right) {
    const SsTerm *a = *(SsTerm *const *)left;
    const SsTerm *b = *(SsTerm *const *)right;
    if (a->depth != b->depth) return a->depth - b->depth;
    for (int i = 0; i < 2 * a->depth; ++i) {
        if (a->key[i] != b->key[i]) return a->key[i] - b->key[i];
    }
    return 0;
}

static double ss_ratio(double numerator, double denominator) {
    return denominator == 0 ? 0 : numerator / denominator;
}

/* Avoid buffering expressions already excluded by the completed levels.
 * This is only a shortcut. The scorer still checks every earlier term.
 * Limiting the scan to 128 rows per family bounds its cost. */
static int ss_redundant(const SsSearch *s) {
    for (int f = 0; f <= s->necessity; ++f) {
        for (int i = 0; i < s->prior_count[f] && i < 128; ++i) {
            int length = s->lengths[f][i];
            int v = 0;
            for (; v < length; ++v) {
                int j = s->indices[f][i * s->depth + v] - 1;
                if (s->selected[j] != s->prior[f][i * s->cols + j]) break;
            }
            if (v == length) return 1;
        }
    }
    return 0;
}

static int ss_walk(SsSearch *s, int first, int k, int conjunction, int disjunction) {
    const int m = s->rows;
    const double xcut = s->necessity ? s->cov : s->incl;
    const double ycut = s->necessity ? s->incl : s->cov;
    double *prev_min = s->mins + k * m, *next_min = prev_min + m;
    double *prev_max = s->maxs + k * m, *next_max = prev_max + m;
    for (int j = first; j < s->cols; ++j) {
        if (k + s->cols - j <= s->completed) break;
        s->columns[k] = j;
        for (int v = 0; v < s->levels[j]; ++v) {
            if (++s->visits > SS_MAX_VISITS) return 0;
            if ((s->visits & 4095) == 0) R_CheckUserInterrupt();
            s->values[k] = v;
            s->selected[j] = v + 1;
            double sx = 0, overlap = 0, lower = 0;
            double su = 0, union_overlap = 0, upper = 0;
            for (int r = 0; r < m; ++r) {
                double value = s->x[j * m + r], y = s->y[r];
                double literal = s->fuzzy[j] ? (v ? value : 1 - value) : (value + 1 == v + 1);
                if (conjunction) {
                    double a = literal < prev_min[r] ? literal : prev_min[r];
                    next_min[r] = a;
                    sx += a;
                    overlap += a < y ? a : y;
                    double low = s->floor[(j + 1) * m + r];
                    lower += a < low ? a : low;
                }
                if (disjunction) {
                    double b = literal > prev_max[r] ? literal : prev_max[r];
                    next_max[r] = b;
                    su += b;
                    union_overlap += b < y ? b : y;
                    double high = s->ceiling[(j + 1) * m + r];
                    if (high > b) b = high;
                    upper += b < y ? b : y;
                }
            }
            int pass = conjunction && ss_ratio(overlap, sx) >= xcut &&
                       ss_ratio(overlap, s->sum_y) >= ycut;
            int pass_or = disjunction && ss_ratio(union_overlap, su) >= xcut &&
                          ss_ratio(union_overlap, s->sum_y) >= ycut;
            if (k + 1 > s->completed && (pass || pass_or) &&
                ((pass && s->necessity) || !ss_redundant(s))) {
                if (s->count == SS_MAX_HITS) return 0;
                size_t bytes = (k + 1) * sizeof(int);
                SsTerm *term = (SsTerm *)R_alloc(1, sizeof(SsTerm) + 2 * bytes);
                term->depth = k + 1;
                memcpy(term->key, s->columns, bytes);
                memcpy(term->key + k + 1, s->values, bytes);
                s->terms[s->count++] = term;
            }
            if (k + 1 >= s->depth || j + 1 == s->cols) continue;

            /* For AND, overlap cannot grow and the casewise floor bounds
             * every descendant's denominator from below. For OR, overlap
             * cannot exceed the suffix ceiling and mass cannot decrease.
             * Use the same case order and divisions as the full scorer.
             * A zero denominator bound alone proves nothing. */
            int more_and = conjunction && (s->necessity || !pass) &&
                ss_ratio(overlap, s->sum_y) >= ycut &&
                (lower == 0 ? (overlap > 0 || xcut <= 0) : overlap / lower >= xcut);
            /* A qualifying necessary AND suppresses larger ORs but never
             * larger ANDs. Shorter qualifiers also suppress extensions of
             * an already redundant OR or sufficient AND. */
            int more_or = disjunction && !pass && !pass_or &&
                ss_ratio(upper, s->sum_y) >= ycut &&
                (su == 0 ? (upper > 0 || xcut <= 0) : upper / su >= xcut);
            if ((more_and || more_or) && !ss_walk(s, j + 1, k + 1, more_and, more_or)) return 0;
        }
        s->selected[j] = 0;
    }
    return 1;
}

static int ss_complete(SsSearch *s) {
    int m = s->rows, n = s->cols;
    if (m < 1 || n < 1 || n > SS_MAX_CONDITIONS || s->depth > n ||
        m > 1000000 / (n + 1) || !R_FINITE(s->incl) || !R_FINITE(s->cov)) return 0;
    for (int j = 0; j < n; ++j) {
        if (s->levels[j] < 2 || (s->fuzzy[j] && s->levels[j] != 2)) return 0;
    }
    for (int r = 0; r < m; ++r) {
        if (!(s->y[r] >= 0 && s->y[r] <= 1)) return 0;
    }
    int cells = (n + 1) * m;
    s->mins = (double *)R_alloc(4 * cells, sizeof(double));
    s->maxs = s->mins + cells;
    s->floor = s->maxs + cells;
    s->ceiling = s->floor + cells;
    for (int r = 0; r < m; ++r) {
        s->mins[r] = s->floor[n * m + r] = 1;
        s->maxs[r] = s->ceiling[n * m + r] = 0;
    }
    for (int j = n - 1; j >= 0; --j) {
        for (int r = 0; r < m; ++r) {
            int i = j * m + r;
            double a = 0, b = 1;
            if (s->fuzzy[j]) {
                double x = s->x[i];
                if (!(x >= 0 && x <= 1)) return 0;
                a = x < 1 - x ? x : 1 - x;
                b = x > 1 - x ? x : 1 - x;
            }
            s->floor[i] = a < s->floor[i + m] ? a : s->floor[i + m];
            s->ceiling[i] = b > s->ceiling[i + m] ? b : s->ceiling[i + m];
        }
    }
    s->terms = (SsTerm **)R_alloc(SS_MAX_HITS, sizeof(SsTerm *));
    if (!ss_walk(s, 0, 0, 1, s->necessity)) return 0;
    qsort(s->terms, s->count, sizeof(SsTerm *), ss_compare);
    return 1;
}
#endif
