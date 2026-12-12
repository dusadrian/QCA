/* Copyright (c) 2016–2026, Adrian Dusa.
 * Binary minimum models. Adapted from the CCubes fast scalar IPC search
 * (progressive_joint_patterns.c and literal_cover.c, 7c3ff96). Only the
 * temporary chart uses coverage dominance. Literal cost never breaks ties. */
#include "qca_certify.h"
#include "native_sat/native_sat_support.h"

enum { IPC_GROUPS = 256, IPC_RESIDUALS = 1024, IPC_OFF = 2048, IPC_PRIMES = 4096 };

typedef struct {
    NsatBudget budget;
    int width, positives, negatives, level;
    uint64_t full, inputs, on[64], off[IPC_OFF], ones[64];
    uint64_t groups[IPC_GROUPS], witness[64];
    int count, degree[64], order[64], blocked[IPC_GROUPS];
    uint64_t path[64], solution[64], residual[IPC_RESIDUALS];
    int residuals;
    uint64_t support[IPC_PRIMES], covered[IPC_PRIMES];
    int added;
} IpcChart;

static uint64_t full_word(int size) {
    return UINT64_MAX >> (64 - size);
}

/* Conditions fixed throughout a group of positive rows. */
static uint64_t common_inputs(const IpcChart *s, uint64_t rows) {
    uint64_t anchor = s->on[__builtin_ctzll(rows)], common = s->inputs;
    for (rows &= rows - 1; rows; rows &= rows - 1) {
        common &= ~(anchor ^ s->on[__builtin_ctzll(rows)]);
    }
    return common;
}

/* Any legal group can replace a subset for cardinality. A cached witness
 * stays valid if replaced by a larger group. */
static bool offer(IpcChart *s, uint64_t rows) {
    if (!nsat_work(&s->budget, s->count + 1 + __builtin_popcountll(rows))) return false;
    for (int j = 0; j < s->count;) {
        if (!(rows & ~s->groups[j])) return true;
        if (!(s->groups[j] & ~rows)) {
            s->groups[j] = s->groups[--s->count];
        } else {
            ++j;
        }
    }
    if (s->count == IPC_GROUPS) return false;
    s->groups[s->count++] = rows;
    for (uint64_t m = rows; m; m &= m - 1) {
        s->witness[__builtin_ctzll(m)] = rows;
    }
    return true;
}

/* Use the shared literals first, regardless of their number. If an OFF
 * row still matches, every legal subgroup must disagree with it on some
 * condition. Each branch keeps exactly the ON rows with that opposite
 * value. Every branch strictly shrinks rows, so depth is at most 64. */
static bool extend(IpcChart *s, uint64_t rows) {
    int first = __builtin_ctzll(rows);
    if (!nsat_work(&s->budget, 1)) return false;
    if (!(rows & ~s->witness[first])) return true;
    if (!nsat_work(&s->budget, s->count + __builtin_popcountll(rows))) return false;
    for (int j = 0; j < s->count; ++j) {
        if (!(rows & ~s->groups[j])) return true;
    }
    uint64_t common = common_inputs(s, rows);
    for (int z = 0; z < s->negatives; ++z) {
        if (!nsat_work(&s->budget, 1)) return false;
        if ((s->on[first] ^ s->off[z]) & common) continue;
        uint64_t varying = s->inputs ^ common;
        if (!varying || !nsat_work(&s->budget, s->width)) return false;
        for (; varying; varying &= varying - 1) {
            int i = __builtin_ctzll(varying);
            uint64_t opposite = (s->off[z] >> i) & 1 ? ~s->ones[i] : s->ones[i];
            if (!extend(s, rows & opposite)) return false;
        }
        return true;
    }
    return offer(s, rows);
}

static bool order_rows(IpcChart *s) {
    if (!nsat_work(&s->budget, s->positives * (s->count + s->positives))) return false;
    for (int r = 0; r < s->positives; ++r) {
        for (int j = 0; j < s->count; ++j) s->degree[r] += (s->groups[j] >> r) & 1;
        if (!s->degree[r]) return false;
        int pos = r;
        while (pos && s->degree[s->order[pos - 1]] > s->degree[r]) {
            s->order[pos] = s->order[pos - 1];
            --pos;
        }
        s->order[pos] = r;
    }
    return true;
}

/* Every minimum model extends to a minimum cover by maximal groups.
 * Each term must cover the rows private to its group in this enlarged
 * cover. Conversely any prime covering those rows works with the other
 * groups. A smaller residual already asks for every prime of a larger one. */
static bool keep_residuals(IpcChart *s, int k) {
    uint64_t seen = 0, shared = 0;
    if (!nsat_work(&s->budget, 2 * k)) return false;
    if (!s->residuals) memcpy(s->solution, s->path, k * sizeof(uint64_t));
    for (int i = 0; i < k; ++i) {
        shared |= seen & s->path[i];
        seen |= s->path[i];
    }
    for (int i = 0; i < k; ++i) {
        uint64_t rows = s->path[i] & ~shared;
        if (!rows || !nsat_work(&s->budget, s->residuals + 1)) return false;
        bool needed = true;
        for (int j = 0; j < s->residuals;) {
            if (!(s->residual[j] & ~rows)) {
                needed = false;
                break;
            }
            if (!(rows & ~s->residual[j])) {
                s->residual[j] = s->residual[--s->residuals];
            } else {
                ++j;
            }
        }
        if (needed) {
            if (s->residuals == IPC_RESIDUALS) return false;
            s->residual[s->residuals++] = rows;
        }
    }
    return true;
}

/* Pack rows which cannot share a column. Partition all tied covers by
 * the first selected column at the pivot, excluding earlier siblings. */
static bool covers(IpcChart *s, uint64_t open, int depth, int slots) {
    if (!open) return !slots && keep_residuals(s, depth);
    if (!slots) return true;
    int pivot = -1, degree = INT_MAX, packed = 0;
    uint64_t next = open;
    if (!nsat_work(&s->budget, s->positives)) return false;
    for (int i = 0; next && i < s->positives; ++i) {
        int r = s->order[i];
        if (!((next >> r) & 1)) continue;
        if (++packed > slots) return true;
        int choices = 0;
        if (!nsat_work(&s->budget, s->count)) return false;
        for (int j = 0; j < s->count; ++j) {
            if (s->blocked[j] || !((s->groups[j] >> r) & 1)) continue;
            next &= ~s->groups[j];
            ++choices;
        }
        if (!choices) return true;
        if (choices < degree) {
            pivot = r;
            degree = choices;
        }
    }
    if (pivot < 0 || !nsat_work(&s->budget, 2 * s->count)) return false;
    for (int j = 0; j < s->count; ++j) {
        if (s->blocked[j] || !((s->groups[j] >> pivot) & 1)) continue;
        s->path[depth] = s->groups[j];
        s->blocked[j] = depth + 1;
        if (!covers(s, open & ~s->groups[j], depth + 1, slots - 1)) return false;
    }
    for (int j = 0; j < s->count; ++j) {
        if (s->blocked[j] == depth + 1) s->blocked[j] = 0;
    }
    return true;
}

/* Minimal transversals of the differences from OFF, restricted to the
 * inputs shared by the residual. A private OFF witness for each selected
 * literal is necessary for primality and cannot reappear in a descendant. */
static bool separate(IpcChart *s, uint64_t anchor, uint64_t available,
                     uint64_t support, uint64_t rows) {
    uint64_t critical = 0, branch = 0;
    int best = INT_MAX;
    for (int z = 0; z < s->negatives; ++z) {
        if (!nsat_work(&s->budget, 1)) return false;
        uint64_t diff = anchor ^ s->off[z];
        uint64_t hit = diff & support;
        if (hit) {
            if (!(hit & (hit - 1))) critical |= hit;
        } else {
            uint64_t choices = diff & available;
            if (!choices) return true;
            int size = __builtin_popcountll(choices);
            if (size < best) {
                best = size;
                branch = choices;
            }
        }
    }
    if (critical != support) return true;
    if (branch) {
        for (; branch; branch &= branch - 1) {
            int i = __builtin_ctzll(branch);
            uint64_t bit = UINT64_C(1) << i;
            available &= ~bit;
            uint64_t keep = anchor & bit ? s->ones[i] : ~s->ones[i];
            if (!separate(s, anchor, available, support | bit, rows & keep)) return false;
        }
        return true;
    }

    /* Earlier levels are complete. Support and one common ON row recover
     * all signs, so equal coverage alone never merges distinct primes. */
    if (__builtin_popcountll(support) <= s->level) return true;
    if (!nsat_work(&s->budget, s->added + 1)) return false;
    for (int j = 0; j < s->added; ++j) {
        if (s->support[j] == support && s->covered[j] == rows) return true;
    }
    if (s->added == IPC_PRIMES) return false;
    s->support[s->added] = support;
    s->covered[s->added++] = rows;
    return true;
}

static bool prepare(IpcChart *s, const QcaCertification *table, const int *chart, int columns) {
    s->width = table->conditions;
    s->positives = table->positives;
    s->negatives = table->negatives;
    s->full = full_word(s->positives);
    s->inputs = full_word(s->width);
    if (!nsat_work(&s->budget, s->width * (s->positives + s->negatives))) return false;
    for (int i = 0; i < s->width; ++i) {
        for (int r = 0; r < s->positives; ++r) {
            unsigned value = table->on[i * s->positives + r];
            if (value > 1) return false;
            s->ones[i] |= (uint64_t)value << r;
            s->on[r] |= (uint64_t)value << i;
        }
        for (int z = 0; z < s->negatives; ++z) {
            unsigned value = table->off[i * s->negatives + z];
            if (value > 1) return false;
            s->off[z] |= (uint64_t)value << i;
        }
    }
    for (int j = 0; j < columns; ++j) {
        if (!nsat_work(&s->budget, s->positives)) return false;
        uint64_t mask = 0;
        for (int r = 0; r < s->positives; ++r) {
            if (chart[j * s->positives + r]) mask |= UINT64_C(1) << r;
        }
        if (!mask || !offer(s, mask)) return false;
    }
    return extend(s, s->full) && order_rows(s);
}

/* Require a concrete cover in the augmented chart before checking the
 * lower bound and absence of other minimum models independently. */
static bool has_solution(IpcChart *s, int k, const int *chart, int columns) {
    uint64_t missing = full_word(k);
    for (int j = 0; j < columns && missing; ++j) {
        if (!nsat_work(&s->budget, s->positives + k)) return false;
        uint64_t rows = 0;
        for (int r = 0; r < s->positives; ++r) {
            if (chart[j * s->positives + r]) rows |= UINT64_C(1) << r;
        }
        for (int i = 0; i < k; ++i) {
            if (rows == s->solution[i]) missing &= ~(UINT64_C(1) << i);
        }
    }
    return !missing;
}

bool qca_ipc_complete(const QcaCertification *table, int level, int capacity,
                      int *chart, int *implicants, int *depths, int *columns,
                      int *minimum, NsatLimits limits) {
    if (table->conditions < 1 || table->conditions > 64 ||
        table->positives < 1 || table->positives > 64 ||
        table->negatives < 1 || table->negatives > IPC_OFF ||
        *columns < 0 || *columns > capacity || capacity > INT_MAX / 64 ||
        *minimum < 0 || *minimum > table->positives) return false;

    NsatBudget owner = {.limits = limits};
    IpcChart *s = nsat_alloc(&owner, 1, sizeof(*s));
    if (!s) return false;
    /* The proposal buffers are write-only up to added. */
    memset(s, 0, offsetof(IpcChart, support));
    s->added = 0;
    s->budget = owner;
    s->level = level;
    bool success = false;
    if (!prepare(s, table, chart, *columns)) goto done;
    int upper = *minimum ? *minimum : s->positives;
    int k = 1;
    for (; k <= upper; ++k) {
        if (!covers(s, s->full, 0, k)) goto done;
        if (s->residuals) break;
    }
    if (!s->residuals) goto done;
    for (int i = 0; i < s->residuals; ++i) {
        uint64_t rows = s->residual[i];
        uint64_t anchor = s->on[__builtin_ctzll(rows)];
        if (!nsat_work(&s->budget, s->positives) ||
            !separate(s, anchor, common_inputs(s, rows), 0, s->full)) goto done;
    }

    /* Only touch unused capacity. The caller publishes both counts together
     * on success and otherwise resumes the original level generator. */
    if (s->added > capacity - *columns ||
        !nsat_work(&s->budget, s->added * (s->width + s->positives))) goto done;
    int total = *columns + s->added;
    for (int j = 0; j < s->added; ++j) {
        int col = *columns + j;
        uint64_t anchor = s->on[__builtin_ctzll(s->covered[j])];
        /* Check each emitted term on the original care points. Every
         * literal must exclude an OFF row by itself. */
        uint64_t essential = 0;
        if (!nsat_work(&s->budget, s->negatives)) goto done;
        for (int z = 0; z < s->negatives; ++z) {
            uint64_t hit = (anchor ^ s->off[z]) & s->support[j];
            if (!hit) goto done;
            if (!(hit & (hit - 1))) essential |= hit;
        }
        if (essential != s->support[j]) goto done;
        depths[col] = __builtin_popcountll(s->support[j]);
        for (int i = 0; i < s->width; ++i) {
            implicants[col * s->width + i] =
                (s->support[j] >> i) & 1 ? 1 + ((anchor >> i) & 1) : 0;
        }
        for (int r = 0; r < s->positives; ++r) {
            int match = !((s->on[r] ^ anchor) & s->support[j]);
            if (match != (int)((s->covered[j] >> r) & 1)) goto done;
            chart[col * s->positives + r] = match;
        }
    }
    if (!has_solution(s, k, chart, total)) goto done;
    /* The same fixed optimum and a complete chart need no second
     * optimization. In particular, avoid a size proof on small tables
     * whose remaining levels would have contributed no primes. */
    QcaCertification check = *table;
    if (!s->added && k == *minimum &&
        qca_check_complete_chart(&check, chart, implicants, total)) {
        success = true;
        goto done;
    }
    if (k > 1 && qca_check_smaller_model(&check, k) != NSAT_UNSAT) goto done;
    if (!qca_check_minimum_models(&check, s->added ? chart : NULL, implicants, total, k))
        goto done;
    *minimum = k;
    *columns = total;
    success = true;
done:
    nsat_free(&owner, s, sizeof(*s));
    return success;
}
