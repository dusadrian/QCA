
#include "qca_rinternals.h"
#include <R_ext/RS.h> // for R_Calloc, R_free etc.
#include "qca_rinternals.h"
#include <R_ext/Utils.h>
#include "qca_rinternals.h"
#include <Rmath.h>
#include <stdlib.h>
#include <string.h>
#include <stdatomic.h>
#include "CCubes.h"
#include "findmin_gurobi.h"
#include "findmin_lagrangian.h"
#include "findmin_hybrid.h"
#include "findmin_lpsolve.h"
#include "pichart_presolve.h"
#include "qca_certify.h"
#include "qca_consistency_verify.h"
#include "cover_validation.h"
#include "qca_threads.h"

static Rboolean resize_worker_buffer(
    void **array,
    int type,
    int increase,
    int size,
    int nrows
) {
    size_t elem_size = type == 1 ? sizeof(int) : sizeof(unsigned int);
    size_t old_count = (size_t) size * (size_t) nrows;
    size_t new_count = (size_t) (size + increase) * (size_t) nrows;
    void *tmp = calloc(new_count, elem_size);

    if (tmp == NULL) {
        return FALSE;
    }

    memcpy(tmp, *array, old_count * elem_size);
    free(*array);
    *array = tmp;
    return TRUE;
}

static Rboolean resize_byte_buffer(
    unsigned char **array,
    int increase,
    int size
) {
    unsigned char *tmp = (unsigned char *)calloc(
        (size_t)(size + increase), sizeof(unsigned char)
    );
    if (tmp == NULL) return FALSE;
    memcpy(tmp, *array, (size_t)size * sizeof(unsigned char));
    free(*array);
    *array = tmp;
    return TRUE;
}

// void printfarray(int* arr, int rows, int cols) {
//     for (int c = 0; c < cols; c++) {
//         for (int r = 0; r < rows; r++) {
//             printf("%d ", arr[rows * c + r]);
//         }
//         printf("\n");
//     }
// }


#define BITS_PER_WORD 32
#define INTERRUPT_EVERY 1024

static int pi_generation_threads(
    int limit,
    unsigned long long tasks,
    int ttrows,
    int posrows,
    int foundPI,
    int k,
    int cases
) {
    if (limit == 1 || tasks <= 1) return 1;
    if (tasks < (unsigned long long)limit) limit = (int)tasks;

    /* Once many PIs have accumulated, checking candidates under the
       merge lock can cost more than generating them in parallel. */
    if (cases == 0 && foundPI >= 16 && 3LL * foundPI >= ttrows) return 1;

    /* Each projection codes every row and checks the positive rows for
       duplicates. Consistency scoring also visits the original cases. */
    double work = (double)tasks * (ttrows + (double)posrows + (double)k * cases);
    if (work < 24576) return 1;
    if (work < 32768 && limit > 2) return 2;
    if (work < 98304 && limit > 4) return 4;
    if (work < 393216 && limit > 8) return 8;
    return limit;
}

typedef struct {
    int *implicants;
    int *indx;
    int *ck;
    int *covsum;
    unsigned int *implicants_pos;
    unsigned int *implicants_val;
    unsigned int *pichart_pos;
    unsigned char *solver_active;
    int found;
} ThreadBuffer;

typedef struct {
    int k;
    int nconds;
    int posrows;
    int negrows;
    int nrdata;
    int value_bit_width;
    int implicant_words;
    int pichart_words;
    double picons;
    const int *posmat;
    const int *negmat;
    const int *noflevels;
    const int *p_fsconds;
    const double *p_data;
    ThreadBuffer *buffers;
    unsigned int **p_implicants_pos;
    unsigned int **p_implicants_val;
    unsigned int **p_pichart_pos;
    int **p_pichart;
    int **p_implicants;
    int **p_indx;
    int **p_ck;
    unsigned char **p_solver_active;
    int **covered;
    int *foundPI;
    int *estimPI;
    int reserve;
    int *k_last_index;
    atomic_bool *resize_failed;
    qca_mutex merge_lock;
} QCAPIGenerationContext;

/* Keep the IPC proposal space available while using the smaller buffers.
 * From 25,000 onwards use the original growth points and capacity checks. */
static int pi_growth(int size, int reserve, int used, int added) {
    size_t needed = (size_t)used + added;
    if (size < 25000) {
        if (needed <= (size_t)(size - reserve)) return 0;
        if (needed <= 4096) return 4096 + reserve - size;
        return 25000 - size;
    }
    return needed > (size_t)(size / 10) * 9 ? 25000 : 0;
}

static void qca_merge_thread_buffer(QCAPIGenerationContext *ctx, ThreadBuffer *tb) {
    qca_mutex_lock(&ctx->merge_lock);
    if (atomic_load_explicit(ctx->resize_failed, memory_order_acquire)) {
        qca_mutex_unlock(&ctx->merge_lock);
        return;
    }

    int increase;
    while ((increase = pi_growth(*ctx->estimPI, ctx->reserve, *ctx->foundPI, tb->found))) {
        int size = *ctx->estimPI;
        if (
            !resize_worker_buffer((void **)ctx->p_pichart, 1, increase, size, ctx->posrows) ||
            !resize_worker_buffer((void **)ctx->p_implicants, 1, increase, size, ctx->nconds) ||
            !resize_worker_buffer((void **)ctx->p_indx, 1, increase, size, ctx->nconds) ||
            !resize_worker_buffer((void **)ctx->p_implicants_val, 2, increase, size, ctx->implicant_words) ||
            !resize_worker_buffer((void **)ctx->p_implicants_pos, 2, increase, size, ctx->implicant_words) ||
            !resize_worker_buffer((void **)ctx->p_ck, 1, increase, size, 1) ||
            !resize_worker_buffer((void **)ctx->p_pichart_pos, 2, increase, size, ctx->pichart_words) ||
            !resize_worker_buffer((void **)ctx->covered, 1, increase, size, 1) ||
            !resize_byte_buffer(ctx->p_solver_active, increase, size)
        ) {
            atomic_store_explicit(ctx->resize_failed, true, memory_order_release);
            qca_mutex_unlock(&ctx->merge_lock);
            return;
        }
        *ctx->estimPI += increase;
    }

    for (int bf = 0; bf < tb->found; ++bf) {
        int base_imp = bf * ctx->nconds;
        int base_bits = bf * ctx->implicant_words;
        int base_pic = bf * ctx->pichart_words;
        Rboolean chart_dominated = FALSE;
        if (redundant(
            *ctx->p_implicants_pos,
            *ctx->p_implicants_val,
            ctx->implicant_words,
            &tb->implicants_pos[base_bits],
            &tb->implicants_val[base_bits],
            (unsigned int)*ctx->foundPI,
            NULL,
            (unsigned int)*ctx->foundPI,
            false,
            *ctx->p_pichart_pos,
            ctx->pichart_words,
            &tb->pichart_pos[base_pic],
            *ctx->p_solver_active,
            &chart_dominated
        )) continue;

        int dst = *ctx->foundPI;
        Memcpy(&(*ctx->p_implicants)[ctx->nconds * dst],
               &tb->implicants[base_imp], ctx->nconds);
        Memcpy(&(*ctx->p_indx)[ctx->nconds * dst],
               &tb->indx[base_imp], ctx->nconds);
        (*ctx->p_ck)[dst] = tb->ck[bf];
        Memcpy(&(*ctx->p_implicants_pos)[ctx->implicant_words * dst],
               &tb->implicants_pos[base_bits], ctx->implicant_words);
        Memcpy(&(*ctx->p_implicants_val)[ctx->implicant_words * dst],
               &tb->implicants_val[base_bits], ctx->implicant_words);
        Memcpy(&(*ctx->p_pichart_pos)[dst * ctx->pichart_words],
               &tb->pichart_pos[base_pic], ctx->pichart_words);
        (*ctx->p_solver_active)[dst] = tb->solver_active[bf] && !chart_dominated;
        for (int r = 0; r < ctx->posrows; ++r) {
            int word = r / BITS_PER_WORD;
            int bit = r % BITS_PER_WORD;
            (*ctx->p_pichart)[ctx->posrows * dst + r] =
                (tb->pichart_pos[base_pic + word] & (1U << bit)) != 0;
        }

        int covsum = tb->covsum[bf];
        if (covsum < 1) covsum = 1;
        if (covsum > ctx->posrows) covsum = ctx->posrows;
        int insert_at = ctx->k_last_index[covsum - 1];
        if (dst > insert_at) {
            memmove(&(*ctx->covered)[insert_at + 1],
                    &(*ctx->covered)[insert_at],
                    (size_t)(dst - insert_at) * sizeof(int));
        }
        (*ctx->covered)[insert_at] = dst;
        for (int i = 0; i < covsum; ++i) ctx->k_last_index[i]++;
        (*ctx->foundPI)++;
    }
    qca_mutex_unlock(&ctx->merge_lock);
}

static void qca_pi_generation_range(
    unsigned long long start,
    unsigned long long end,
    int worker_id,
    void *data
) {
    QCAPIGenerationContext *ctx = (QCAPIGenerationContext *)data;
    ThreadBuffer *tb = &ctx->buffers[worker_id];
    int k = ctx->k;

    for (unsigned long long task = start; task < end; ++task) {
        if (atomic_load_explicit(ctx->resize_failed, memory_order_acquire)) return;
        tb->found = 0;
        int tempk[k];
        int x = 0;
        unsigned long long combination = task;
        for (int i = 0; i < k; ++i) {
            while (1) {
                unsigned long long cval = nchoosek(
                    ctx->nconds - (x + 1), k - (i + 1)
                );
                if (cval == 0 || cval > combination) break;
                combination -= cval;
                x++;
            }
            if (x < 0) x = 0;
            if (x >= ctx->nconds) x = ctx->nconds - 1;
            tempk[i] = x++;
        }

        int decpos[ctx->posrows];
        int decneg[ctx->negrows > 0 ? ctx->negrows : 1];
        get_row_codes(
            ctx->posrows, ctx->negrows, k, decpos, decneg,
            ctx->posmat, ctx->negmat, tempk, ctx->noflevels
        );

        int selected_word_index[k];
        int selected_bit_index[k];
        int bits_per_chunk = BITS_PER_WORD / ctx->value_bit_width;
        for (int c = 0; c < k; ++c) {
            selected_word_index[c] = tempk[c] / bits_per_chunk;
            selected_bit_index[c] =
                (tempk[c] % bits_per_chunk) * ctx->value_bit_width;
        }

        int possiblePIrows[ctx->posrows];
        Rboolean possiblePI[ctx->posrows];
        possiblePIrows[0] = 0;
        possiblePI[0] = true;
        int found = 1;
        get_uniques(ctx->posrows, &found, decpos, possiblePI, possiblePIrows);
        int compare = found;
        if (ctx->picons > 0) {
            int val[k], fuzzy[k];
            for (int i = 0; i < compare; ++i) {
                for (int c = 0; c < k; ++c) {
                    val[c] = ctx->posmat[tempk[c] * ctx->posrows + possiblePIrows[i]];
                    fuzzy[c] = ctx->p_fsconds[tempk[c]];
                }
                double score = consistency(
                    ctx->p_data, ctx->nrdata, ctx->nconds, k,
                    tempk, val, fuzzy
                );
                if (isnan(score)) {
                    atomic_store_explicit(
                        ctx->resize_failed, true, memory_order_release
                    );
                    return;
                }
                if (altb(score, ctx->picons)) {
                    possiblePI[i] = false;
                    found--;
                }
            }
        } else if (ctx->negrows > 0) {
            verify_possible_PI(
                compare, ctx->negrows, &found, possiblePI,
                possiblePIrows, decpos, decneg
            );
        }
        if (found <= 0) continue;

        int frows[found];
        get_frows(frows, possiblePI, possiblePIrows, compare);
        for (int f = 0; f < found; ++f) {
            int bf = tb->found;
            if (bf >= ctx->posrows) {
                atomic_store_explicit(ctx->resize_failed, true, memory_order_release);
                return;
            }
            int base_imp = bf * ctx->nconds;
            int base_bits = bf * ctx->implicant_words;
            int base_pic = bf * ctx->pichart_words;
            unsigned int fixed_bits[ctx->implicant_words];
            unsigned int value_bits[ctx->implicant_words];
            Memzero(fixed_bits, ctx->implicant_words);
            Memzero(value_bits, ctx->implicant_words);
            Memzero(&tb->implicants[base_imp], ctx->nconds);
            Memzero(&tb->indx[base_imp], ctx->nconds);
            // A temporal don't-care cannot be selected as a literal.
            int c = 0;
            for (; c < k; ++c) {
                int value = ctx->posmat[tempk[c] * ctx->posrows + frows[f]];
                if (value < 0) break;
                int tempc = value + 1;
                int word = selected_word_index[c];
                int bit = selected_bit_index[c];
                fixed_bits[word] |= (((1U << ctx->value_bit_width) - 1U) << bit);
                value_bits[word] |= ((unsigned int)tempc << bit);
                tb->implicants[base_imp + tempk[c]] = tempc;
                tb->indx[base_imp + c] = tempk[c] + 1;
            }
            if (c < k) continue;
            int covsum = 0;
            unsigned int *coverage = &tb->pichart_pos[base_pic];
            Memzero(coverage, ctx->pichart_words);
            for (int r = 0; r < ctx->posrows; ++r) {
                if (decpos[r] != decpos[frows[f]]) continue;
                coverage[r / BITS_PER_WORD] |= 1U << (r % BITS_PER_WORD);
                covsum++;
            }
            tb->ck[bf] = k;
            tb->covsum[bf] = covsum;
            tb->solver_active[bf] = TRUE;
            Memcpy(&tb->implicants_pos[base_bits], fixed_bits, ctx->implicant_words);
            Memcpy(&tb->implicants_val[base_bits], value_bits, ctx->implicant_words);
            tb->found++;
        }
        if (tb->found > 0) qca_merge_thread_buffer(ctx, tb);
    }
}

void CCubes(const int p_tt[],          // the truth table
            const int ttrows,          // number of rows in the truth table
            const int nconds,          // number of conditions in the data
            const double p_data[],     // calibrated dataset
            const int nrdata,          // number of rows in the raw data
            const Rboolean allsol,     // all solution
            const Rboolean rowdom,     // row dominance
            const double picons,       // PI consistency
            const int pidepth,         // depth in number of conditions for each PI
            const int p_fsconds[],     // are conditions fuzzy?
            const int soldepth,        // depth in number of PIs for each solution
            const double solcons,
            const double solcov,
            const double maxcomb,
            const Rboolean keeptrying, // try hard to find at least one solution if everything else fails

            // pointers to save the results
            int **pichart,             // final PI chart
            int **implicants,          // final implicants in matrix form
            int **models,              // final solution models
            unsigned int *foundPI_,    // final number of PIs found
            int *solrows,              // number of rows for the solution matrix
            int *solcols,              // number of columns for the solution matrix
            Rboolean *complex,         // signal if the returned solution is incomplete due to a too complex PI chart

            const Rboolean firstmin,   // IEEE switch
            const Rboolean hybrid,     // hybrid exact backend, default TRUE
            const Rboolean gurobi,     // whether to use Gurobi (if installed), default is TRUE
            const Rboolean solind      // IF using Gurobi, findmin() returns the indexes of the solutions
) {

    // calculate the number of positive rows
    int posrows = 0;
    for (int r = 0; r < ttrows; r++) {
        posrows += p_tt[nconds * ttrows + r];
    }

    // calculate the number of negative rows
    int negrows = ttrows - posrows;

    // split the list data into two matrices:
    // one for the positive and the other for the negative rows
    int posmat[posrows * nconds];
    int negmat[nconds * (negrows > 0 ? negrows : 1)];
    int rowpos = 0, rowneg = 0;
    int max_value = 0;

    populate_posneg(&rowpos, &rowneg, nconds, ttrows, posrows, p_tt, posmat, negmat, &max_value);

    int value_bit_width = compute_value_bit_width(max_value + 1); // + 1 because shifting PI values uses 0 as a don't care

    // just to make sure we _do_ initialize negmat (... why... ?)
    // calculate the number of levels for each causal condition, finding the biggest number in each column
    int noflevels[nconds];

    get_noflevels(noflevels, p_tt, nconds, ttrows);

    const Rboolean point_cover = picons == 0 && solcons == 0;
    const Rboolean minimum_models = point_cover && !firstmin && !allsol && max_value <= 1;
    // The caller expands an unspecified depth (0) to the number of conditions.
    // An explicit depth limits PI generation for every consistency setting.
    int last_level = pidepth;
    if (point_cover) {
        // Every literal in a prime term needs a distinct negative row
        // that would enter the term if that literal were removed.
        int witness_depth = negrows > 0 ? negrows : 1;
        if (last_level > witness_depth) last_level = witness_depth;
    }
    QcaCertification certificate = {
        .on = posmat, .off = negmat, .conditions = nconds,
        .positives = posrows, .negatives = negrows,
        .resources = {
            .work_limit = minimum_models ? 64000000 : 16000000,
            .memory_limit = 32u * 1024u * 1024u
        }
    };
    int checked_incumbent = 0, checked_columns = 0;
    Rboolean checked_single = false;
    Rboolean try_ipc = minimum_models && !rowdom && maxcomb == 0 &&
        pidepth == nconds && nconds <= 64 && posrows <= 64;
    QcaConsistencyQuery consistency_query = {
        .tt = p_tt, .data = p_data, .fuzzy = p_fsconds,
        .conditions = nconds, .rows = ttrows, .cases = nrdata, .depth = pidepth,
        .pi_cons = picons, .sol_cons = solcons, .sol_cov = solcov
    };
    NsatResources consistency_resources = {
        .work_limit = 16000000, .memory_limit = 32u * 1024u * 1024u
    };
    int checked_consistency_columns = -1;

    int reserve = try_ipc ? QCA_IPC_PRIMES : 0;
    int estimPI = reserve + 512;
    int *p_pichart = (int *) calloc((size_t) posrows * (size_t) estimPI, sizeof(int));
    // calloc() prefills all values with 0s

    int *p_indx = (int *) calloc((size_t) nconds * (size_t) estimPI, sizeof(int));
    int *p_implicants = (int *) calloc((size_t) nconds * (size_t) estimPI, sizeof(int));

    int pichart_words = (posrows + BITS_PER_WORD - 1) / BITS_PER_WORD; // Words needed per PI chart columns
    unsigned int *p_pichart_pos = (unsigned int *) calloc((size_t) estimPI * (size_t) pichart_words, sizeof(unsigned int));
    int conditions_per_word = BITS_PER_WORD / value_bit_width;
    int implicant_words = (nconds + conditions_per_word - 1) / conditions_per_word;
    unsigned int *p_implicants_pos = (unsigned int *) calloc((size_t) estimPI * (size_t) implicant_words, sizeof(unsigned int));
    unsigned int *p_implicants_val = (unsigned int *) calloc((size_t) estimPI * (size_t) implicant_words, sizeof(unsigned int));

    // vector of ints containing the complexity level for each found, non-redundant PI
    int *p_ck = (int *) calloc((size_t) estimPI, sizeof(int));
    unsigned char *p_solver_active =
        (unsigned char *)calloc((size_t)estimPI, sizeof(unsigned char));
    if (
        p_pichart == NULL || p_indx == NULL || p_implicants == NULL ||
        p_pichart_pos == NULL || p_implicants_pos == NULL ||
        p_implicants_val == NULL || p_ck == NULL || p_solver_active == NULL
    ) {
        error("Memory allocation failed during PI buffer initialization.");
    }

    Rboolean stop_searching = false;
    Rboolean solind_failed = false;
    Rboolean native_gurobi_checked = false;
    Rboolean native_gurobi_available = false;

    // prev: in the PREVIOUS level of complexity
    int prevfoundPI = 0;  // the number of previously found PIs
    int foundPI = 0;
    int prevsolmin = 0;     // the minimum number of PIs that solve the PI chart
    int solmin = 0;

    // the positions of the PIs solving the PI chart
    // a vector which can never be lengthier than the number of minterms (posrows)
    int previndices[posrows];
    int indices[posrows];
    int *covered = (int *) calloc((size_t) estimPI, sizeof(int));
    if (covered == NULL) {
        error("Memory allocation failed during PI coverage initialization.");
    }
    int *last_index = (int *) R_Calloc(posrows, int);
    int *k_last_index = (int *) R_Calloc(posrows, int);

    int nthreads = qca_default_thread_count();
    ThreadBuffer *buffers = (ThreadBuffer *) R_Calloc(nthreads, ThreadBuffer);
    int allocated = 0;

    for (int i = 0; i < posrows; i++) {
        previndices[i] = 0;
        indices[i] = 0;
    }


    Rboolean solution_exists = false;
    Rboolean pi_resize_failed = false;
    atomic_bool parallel_resize_failed;
    atomic_init(&parallel_resize_failed, false);
    int k;
    for (k = 1; k <= last_level; k++) {
        R_CheckUserInterrupt();
        // Rprintf("====================\nk: %d\n\n", k);

        Rboolean foundk = false;
        for (int i = 0; i < posrows; i++) {
            k_last_index[i] = last_index[i];
        }

        unsigned long long int maxtasks = nchoosek(nconds, k);
        if (maxtasks == 0) {
            // overflow, too many tasks
            // return(R_NilValue);
        }

        int level_threads = pi_generation_threads(
            nthreads, maxtasks, ttrows, posrows, prevfoundPI, k, picons > 0 ? nrdata : 0
        );
        while (allocated < level_threads) {
            ThreadBuffer *tb = &buffers[allocated++];
            tb->implicants = (int *) R_Calloc(posrows * nconds, int);
            tb->indx = (int *) R_Calloc(posrows * nconds, int);
            tb->ck = (int *) R_Calloc(posrows, int);
            tb->covsum = (int *) R_Calloc(posrows, int);
            tb->implicants_pos = (unsigned int *) R_Calloc(posrows * implicant_words, unsigned int);
            tb->implicants_val = (unsigned int *) R_Calloc(posrows * implicant_words, unsigned int);
            tb->pichart_pos = (unsigned int *) R_Calloc(posrows * pichart_words, unsigned int);
            tb->solver_active = (unsigned char *) R_Calloc(posrows, unsigned char);
        }

        if (level_threads == 1) {
        for (unsigned long long int task = 0; task < maxtasks; task++) {
            if (task > 0 && task % INTERRUPT_EVERY == 0) {
                R_CheckUserInterrupt();
            }
            int tid = 0;

            ThreadBuffer *tb = &buffers[tid];
            tb->found = 0;
            // this will contain each instance of n choose k
            int tempk[k];
            int x = 0;
            unsigned long long int combination = task;

            // fill the combination for the current task / combination number
            for (int i = 0; i < k; i++) {
                while (1) {
                    unsigned long long int cval = nchoosek(nconds - (x + 1), k - (i + 1));
                    if (cval == 0 || cval > combination) {
                        break;
                    }
                    combination -= cval;
                    x++;
                }
                if (x < 0) x = 0;
                if (x >= nconds) x = nconds - 1;
                tempk[i] = x;
                x++;
            }

            // allocate vectors of decimal row numbers for the positive and negative rows
            int decpos[posrows];
            int decneg[negrows > 0 ? negrows : 1];

            get_row_codes(posrows, negrows, k, decpos, decneg, posmat, negmat, tempk, noflevels);

            int selected_word_index[k];
            int selected_bit_index[k];
            int bits_per_chunk = BITS_PER_WORD / value_bit_width;
            for (int c = 0; c < k; c++) {
                selected_word_index[c] = tempk[c] / bits_per_chunk;
                selected_bit_index[c] = (tempk[c] % bits_per_chunk) * value_bit_width;
            }


            int possiblePIrows[posrows];
            possiblePIrows[0] = 0; // first row is always a possible PI, to compare with the negative rows

            Rboolean possiblePI[posrows];
            possiblePI[0] = true; // boolean flag, to be set with 0 if found among the negative rows

            int found = 1;

            // identifies all unique decimal rows
            get_uniques(posrows, &found, decpos, possiblePI, possiblePIrows);

            int compare = found;

            if (picons > 0) {

                int val[k];
                int fuzzy[k];

                for (int i = 0; i < compare; i++) {

                    for (int c = 0; c < k; c++) {
                        val[c] = posmat[tempk[c] * posrows + possiblePIrows[i]];
                        fuzzy[c] = p_fsconds[tempk[c]] * 1;
                    }

                    double score = consistency(
                        p_data, nrdata, nconds, k, tempk, val, fuzzy
                    );
                    if (isnan(score)) {
                        pi_resize_failed = true;
                        break;
                    }
                    if (altb(score, picons)) {
                        possiblePI[i] = false;
                        found--;
                    }
                }
            }
            else if (negrows > 0) {
                // check if the same decimal number is found in the negative rows
                verify_possible_PI(compare, negrows, &found, possiblePI, possiblePIrows, decpos, decneg);
            }


            if (found > 0) {

                // some of the positive row numbers are possible PIs
                // (not found in the negative rows, or having a consistency greater than pi.cons)
                int frows[found];
                get_frows(frows, possiblePI, possiblePIrows, compare);

                for (int f = 0; f < found; f++) {

                    // Rprintf("k: %d; task: %llu; f: %d\n", k, task, f);

                    // create a temporary vector of length k, containing the values from the initial positive
                    // matrix plus 1 (because 0 now signals a minimization, it becomes 1, and 1 becomes 2 etc.
                    int tempc[k];

                    // using bit shifting, store the fixed bits and value bits
                    unsigned int fixed_bits[implicant_words];
                    unsigned int value_bits[implicant_words];
                    
                    for (int i = 0; i < implicant_words; i++) {
                        fixed_bits[i] = 0U;
                        value_bits[i] = 0U;
                    }

                    // As in the parallel path, skip projections containing a don't-care.
                    int c = 0;
                    for (; c < k; c++) {
                        int value = posmat[tempk[c] * posrows + frows[f]];
                        if (value < 0) break;
                        tempc[c] = value + 1;
                        // (+ 1 because 0 now signals a don't care)

                        int word_index = selected_word_index[c];
                        int bit_index = selected_bit_index[c];

                        fixed_bits[word_index] |= (((1U << value_bit_width) - 1U) << bit_index);
                        value_bits[word_index] |= ((unsigned int)tempc[c] << bit_index);
                    }
                    if (c < k) continue;

                    int covsum = 0;
                    int covered_rows[posrows];
                    for (int r = 0; r < posrows; r++) {
                        if (decpos[r] == decpos[frows[f]]) {
                            covered_rows[covsum] = r;
                            covsum++;
                        }
                    }

                    // Rboolean debug = k == 2 && task == 3 && f == 3;
                    Rboolean debug = false;

                    unsigned int redundant_limit = (covsum > 0) ? (unsigned int) last_index[covsum - 1] : (unsigned int) prevfoundPI;

                    unsigned int pichart_values[pichart_words];
                    Memzero(pichart_values, pichart_words);

                    for (int r = 0; r < covsum; r++) {
                        int row = covered_rows[r];
                        int word_index = row / BITS_PER_WORD;
                        int bit_index = row % BITS_PER_WORD;
                        pichart_values[word_index] |= (1U << bit_index);
                    }

                    Rboolean chart_dominated = FALSE;

                    if (redundant(
                        p_implicants_pos,
                        p_implicants_val,
                        implicant_words,
                        fixed_bits,
                        value_bits,
                        prevfoundPI,
                        covered,
                        redundant_limit,
                        debug,
                        p_pichart_pos,
                        pichart_words,
                        pichart_values,
                        p_solver_active,
                        &chart_dominated
                    )) {
                        continue;
                    }

                    // Rprintf("It is a prime implicant\n");
                    // This operation first gets a new index to push in the global array in a concurent way
                    // Then adds the result there.
                    // WE CAN Synchronize only the index and let the copy operation happen in parallel BUT this
                    // creates a false sharing problem and the performance is down by several factors.

                    int bf = tb->found;
                    int base_imp = bf * nconds;
                    int base_bits = bf * implicant_words;
                    int base_pic = bf * pichart_words;

                    Memzero(&tb->implicants[base_imp], nconds);
                    Memzero(&tb->indx[base_imp], nconds);

                    for (int c = 0; c < k; c++) {
                        tb->implicants[base_imp + tempk[c]] = tempc[c];
                        tb->indx[base_imp + c] = tempk[c] + 1;
                    }

                    tb->ck[bf] = k;
                    tb->covsum[bf] = covsum;
                    tb->solver_active[bf] = !chart_dominated;

                    for (int w = 0; w < implicant_words; w++) {
                        tb->implicants_pos[base_bits + w] = fixed_bits[w];
                        tb->implicants_val[base_bits + w] = value_bits[w];
                    }

                    for (int w = 0; w < pichart_words; w++) {
                        tb->pichart_pos[base_pic + w] = pichart_values[w];
                    }

                    tb->found++;
                }
            }

            if (tb->found > 0) {
                {
                    if (!pi_resize_failed) {
                        int increase;
                        while ((increase = pi_growth(estimPI, reserve, foundPI, tb->found))) {
                            if (
                                !resize_worker_buffer((void**)&p_pichart,        1, increase, estimPI, posrows) ||
                                !resize_worker_buffer((void**)&p_implicants,     1, increase, estimPI, nconds) ||
                                !resize_worker_buffer((void**)&p_indx,           1, increase, estimPI, nconds) ||
                                !resize_worker_buffer((void**)&p_implicants_val, 2, increase, estimPI, implicant_words) ||
                                !resize_worker_buffer((void**)&p_implicants_pos, 2, increase, estimPI, implicant_words) ||
                                !resize_worker_buffer((void**)&p_ck,             1, increase, estimPI, 1) ||
                                !resize_worker_buffer((void**)&p_pichart_pos,    2, increase, estimPI, pichart_words) ||
                                !resize_worker_buffer((void**)&covered,          1, increase, estimPI, 1) ||
                                !resize_byte_buffer(&p_solver_active, increase, estimPI)
                            ) {
                                pi_resize_failed = true;
                                break;
                            }
                            estimPI += increase;
                        }
                    }

                    for (int bf = 0; !pi_resize_failed && bf < tb->found; bf++) {
                        int base_imp = bf * nconds;
                        int base_bits = bf * implicant_words;
                        int base_pic = bf * pichart_words;
                        int covsum = tb->covsum[bf];
                        if (covsum < 1) covsum = 1;
                        if (covsum > posrows) covsum = posrows;

                        int samelevel_start = last_index[covsum - 1];
                        int samelevel_end = k_last_index[covsum - 1];
                        int samelevel_count = samelevel_end - samelevel_start;
                        Rboolean samelevel_dominated = FALSE;
                        if (samelevel_count > 0) {
                            Rboolean samelevel_redundant = redundant(
                                p_implicants_pos,
                                p_implicants_val,
                                implicant_words,
                                &tb->implicants_pos[base_bits],
                                &tb->implicants_val[base_bits],
                                foundPI,
                                covered + samelevel_start,
                                samelevel_count,
                                false,
                                p_pichart_pos,
                                pichart_words,
                                &tb->pichart_pos[base_pic],
                                p_solver_active,
                                &samelevel_dominated
                            );
                            if (samelevel_redundant) {
                                continue;
                            }
                        }

                        Memcpy(&p_implicants[nconds * foundPI], &tb->implicants[base_imp], nconds);
                        Memcpy(&p_indx[nconds * foundPI], &tb->indx[base_imp], nconds);

                        p_ck[foundPI] = tb->ck[bf];

                        Memcpy(&p_implicants_pos[implicant_words * foundPI], &tb->implicants_pos[base_bits], implicant_words);
                        Memcpy(&p_implicants_val[implicant_words * foundPI], &tb->implicants_val[base_bits], implicant_words);

                        Memcpy(&p_pichart_pos[foundPI * pichart_words], &tb->pichart_pos[base_pic], pichart_words);

                        p_solver_active[foundPI] =
                            tb->solver_active[bf] && !samelevel_dominated;

                        for (int r = 0; r < posrows; r++) {
                            int word_index = r / BITS_PER_WORD;
                            int bit_index = r % BITS_PER_WORD;
                            p_pichart[posrows * foundPI + r] =
                                (tb->pichart_pos[base_pic + word_index] & (1U << bit_index)) > 0;
                        }

                        int insert_at = k_last_index[covsum - 1];
                        if (foundPI > insert_at) {
                            memmove(&covered[insert_at + 1], &covered[insert_at], (size_t) (foundPI - insert_at) * sizeof(int));
                        }
                        covered[insert_at] = foundPI;

                        for (int i = 0; i < covsum; i++) {
                            k_last_index[i]++;
                        }

                        ++foundPI;
                    }

                    foundk = true;
                }
            }
        }
        }
        else {
            atomic_store_explicit(
                &parallel_resize_failed, false, memory_order_release
            );
            QCAPIGenerationContext pi_ctx = {
                .k = k,
                .nconds = nconds,
                .posrows = posrows,
                .negrows = negrows,
                .nrdata = nrdata,
                .value_bit_width = value_bit_width,
                .implicant_words = implicant_words,
                .pichart_words = pichart_words,
                .picons = picons,
                .posmat = posmat,
                .negmat = negmat,
                .noflevels = noflevels,
                .p_fsconds = p_fsconds,
                .p_data = p_data,
                .buffers = buffers,
                .p_implicants_pos = &p_implicants_pos,
                .p_implicants_val = &p_implicants_val,
                .p_pichart_pos = &p_pichart_pos,
                .p_pichart = &p_pichart,
                .p_implicants = &p_implicants,
                .p_indx = &p_indx,
                .p_ck = &p_ck,
                .p_solver_active = &p_solver_active,
                .covered = &covered,
                .foundPI = &foundPI,
                .estimPI = &estimPI,
                .reserve = reserve,
                .k_last_index = k_last_index,
                .resize_failed = &parallel_resize_failed
            };
            if (!qca_mutex_init(&pi_ctx.merge_lock)) {
                error("Failed to initialize PI merge mutex.");
            }
            if (!qca_parallel_for(
                maxtasks, level_threads, qca_pi_generation_range, &pi_ctx
            )) {
                qca_mutex_destroy(&pi_ctx.merge_lock);
                error("Failed to start pthread workers during PI generation.");
            }
            qca_mutex_destroy(&pi_ctx.merge_lock);
            pi_resize_failed = atomic_load_explicit(
                &parallel_resize_failed, memory_order_acquire
            );
        }
        R_CheckUserInterrupt();
        if (pi_resize_failed) {
            error("Memory allocation failed during PI buffer resize.");
        }
        /* Candidate buffers can contain entries later rejected as same-level
           redundancies.  The stopping policy cares whether the retained PI
           family actually grew. */
        foundk = foundPI > prevfoundPI;
        Rboolean minimum_plateau = false;
        if (foundPI > 0) {

            /* Coverage dominance is independent of the backend. Keep the full
               PI collection, but give every optimizer only active columns. */
            int solver_columns = foundPI;
            int reduced = qca_reduce_active_columns(
                p_pichart, posrows, foundPI, p_solver_active
            );
            Rboolean incumbent_valid = qca_cover_is_feasible(
                p_pichart, posrows, foundPI, previndices, prevsolmin
            );
            if (incumbent_valid) {
                for (int i = 0; i < prevsolmin; ++i) {
                    p_solver_active[previndices[i]] = 1;
                }
            }
            if (reduced > 0) {
                solver_columns = 0;
                for (int c = 0; c < foundPI; ++c) {
                    solver_columns += p_solver_active[c] != 0;
                }
            }

            *complex = !gurobi && too_complex(
                solver_columns, (solmin > 0 ? solmin : k), maxcomb
            );

            solution_exists = all_covered(p_pichart, posrows, foundPI);

            if (solution_exists) {
                stop_searching = *complex;
            }

            // printf("posrows: %d; foundPI: %d; complex: %d\n", posrows, foundPI, *complex);
            // printf("PI chart can be solved: %d\n", solution_exists);

            minimum_plateau =
                !foundk && solmin > 0 && incumbent_valid && !solind_failed;
            if (!stop_searching && solution_exists && !minimum_plateau) {

                // SEXP pic = PROTECT(allocMatrix(INTSXP, foundPI, posrows));

                // int i, j, l_1, len;
                // len = foundPI * posrows;
                // l_1 = len - 1;
                // // transpose to a row-major with PIs on the rows
                // for (i = 0, j = 0; i < len; i++, j += posrows) {
                //     if (j > l_1) j -= l_1;
                //     INTEGER(pic)[i] = p_pichart[j];
                // }

                Rboolean used_native_gurobi = false;
                Rboolean used_native_hybrid = false;

                if (!hybrid && gurobi) {
                    if (!native_gurobi_checked) {
                        native_gurobi_available = gurobi_runtime_available();
                        native_gurobi_checked = true;
                    }

                    if (native_gurobi_available) {
                        used_native_gurobi = solvePIchart_gurobi_active_with_incumbent(
                            p_pichart,
                            foundPI,
                            posrows,
                            p_solver_active,
                            incumbent_valid ? previndices : NULL,
                            incumbent_valid ? prevsolmin : 0,
                            indices,
                            &solmin
                        );

                        if (used_native_gurobi) {
                            solind_failed = false;
                        }
                        else {
                            native_gurobi_available = false;
                        }
                    }
                }

                if (hybrid) {
                    // PI generation marks coverage-dominated columns, and a
                    // low-row mask pass completes the reduction before level
                    // 2. The internal SCP search is bounded; lp_solve finishes
                    // the compact core when that budget is inconclusive.
                    solmin = 0;
                    used_native_hybrid = solvePIchart_hybrid_active_with_incumbent(
                        p_pichart,
                        posrows,
                        foundPI,
                        p_solver_active,
                        incumbent_valid ? previndices : NULL,
                        incumbent_valid ? prevsolmin : 0,
                        indices,
                        &solmin
                    ) && solmin > 0;
                    solind_failed = !used_native_hybrid;
                    if (solmin < 0) {
                        solmin = 0;
                    }
                }

                if (!used_native_gurobi && !used_native_hybrid) {
                    solmin = 0;
                    solind_failed = !solvePIchart_lpsolve_active(
                        p_pichart,
                        posrows,
                        foundPI,
                        p_solver_active,
                        indices,
                        &solmin
                    );
                }
                // Rprintf("solution minima: %d\n", solmin);

                // find_min(p_pichart, posrows, foundPI, &solmin, indices);

                minimum_plateau = solmin > 0 && solmin == prevsolmin;
                if (!solind_failed && solmin > 0) {
                    if (minimum_plateau && incumbent_valid) {
                        for (int i = 0; i < solmin; i++) indices[i] = previndices[i];
                    } else {
                        prevsolmin = solmin;
                        for (int i = 0; i < solmin; i++) previndices[i] = indices[i];
                    }
                }
            }

            if (!stop_searching && solution_exists && !solind_failed && solmin > 0) {
                if (point_cover && firstmin && solmin == 1) {
                    stop_searching = true;
                } else if (point_cover && k < last_level) {
                    if (firstmin && minimum_plateau && checked_incumbent != solmin) {
                        checked_incumbent = solmin;
                        stop_searching = qca_check_smaller_model(&certificate, solmin) == NSAT_UNSAT;
                    }
                    if (!stop_searching && !foundk && checked_columns != foundPI) {
                        checked_columns = foundPI;
                        Rboolean minimum_proved =
                            solmin == 1 || certificate.verified_minimum == solmin;
                        const Rboolean check_chart = !minimum_models || !minimum_proved;
                        if (check_chart)
                            stop_searching = qca_check_complete_chart(
                                &certificate, p_pichart, p_implicants, foundPI
                            );
                        if (!stop_searching && minimum_models) {
                            if (!minimum_proved && checked_incumbent != solmin) {
                                checked_incumbent = solmin;
                                minimum_proved =
                                    qca_check_smaller_model(&certificate, solmin) == NSAT_UNSAT;
                                if (minimum_proved)
                                    certificate.verified_minimum = solmin;
                            }
                            if (minimum_proved)
                                stop_searching = qca_check_minimum_models(
                                    &certificate, check_chart ? NULL : p_pichart,
                                    p_implicants, foundPI, solmin
                                );
                        }
                    }
                }
            }

            prevfoundPI = foundPI;
            for (int i = 0; i < posrows; i++) {
                last_index[i] = k_last_index[i];
            }
        }


        /* On an empty level, let the existing checks close an already
         * sufficient chart first. Before the first cover we can cheaply
         * detect a one-term solution even if no PI has appeared yet. */
        if (try_ipc && !stop_searching && !solind_failed && k < last_level) {
            Rboolean jump = minimum_plateau && (!foundk || k + 1 < last_level);
            if (!solution_exists && !foundk && !checked_single) {
                checked_single = true;
                QcaCertification single = certificate;
                jump = qca_check_smaller_model(&single, 2) == NSAT_SAT;
            }
            if (jump) {
                try_ipc = false;
                stop_searching = qca_ipc_complete(
                    &certificate, k, estimPI, p_pichart, p_implicants, p_ck,
                    &foundPI, &solmin, (NsatLimits){.work = 4000000}
                );
            }
        }

        if (!point_cover && !stop_searching && !foundk && k < last_level &&
            checked_consistency_columns != foundPI) {
            checked_consistency_columns = foundPI;
            /* A consistency plateau is not evidence of completeness. Only
             * an independently rebuilt, identical PI family permits stopping. */
            stop_searching = qca_verify_consistency_chart(
                &consistency_query, p_implicants, (size_t)foundPI,
                (NsatLimits){.work = 4000000, .shared = &consistency_resources}
            ) == NSAT_UNSAT;
        }
        if (stop_searching) break;
    }

    int *copy_implicants = R_Calloc(1, int);

    int *p_solutions = R_Calloc(1, int);
    int nr = 0, nc = 0; // for the solution matrix

    int *p_tempic = R_Calloc(1, int);

    if ((firstmin || *complex) && solcons == 0) {

        if (solmin > 0) {
            // copy (only) the PIs from the solution
            R_Free(p_solutions);
            p_solutions = R_Calloc(solmin, int);

            for (int c = 0; c < solmin; c++) {
                p_solutions[c] = indices[c];
            }

            nr = solmin;
            nc = 1;
        }

        if (foundPI > 0) { // make sure foundPI > 0 to allocate memory > 0...!!

            // too complex problem to find a solution for
            // just copy the (sorted) PIs and the PI chart

            int *p_sorted = R_Calloc(foundPI, int);
            // int sorted[foundPI];
            for (unsigned int i = 0; i < foundPI; i++) {
                p_sorted[i] = i;
            }

            R_Free(copy_implicants);
            copy_implicants = R_Calloc(nconds * foundPI, int);
            sort_cols(p_implicants, p_sorted, p_ck, nconds, foundPI, copy_implicants);

            R_Free(p_tempic);
            p_tempic = R_Calloc(posrows * foundPI, int);


            for (int r = 0; r < solmin; r++) {
                for (int c = 0; c < foundPI; c++) {
                    if (p_sorted[c] == p_solutions[r]) {
                        indices[r] = c;
                    }
                }
            }

            for (int r = 0; r < solmin; r++) {
                p_solutions[r] = indices[r];
            }


            for (unsigned int c = 0; c < foundPI; c++) {
                Memcpy(&copy_implicants[c * nconds], &p_implicants[p_sorted[c] * nconds], nconds);
                Memcpy(&p_tempic[c * posrows], &p_pichart[p_sorted[c] * posrows], posrows);
            }

            R_Free(p_sorted);
            // printf("keeptrying: %d\n", keeptrying * 1);
            if (keeptrying && solind_failed) {
                find_models(
                    p_tempic,
                    posrows,
                    foundPI,
                    false, // allsol
                    k + 1,
                    0, // no depth limit
                    maxcomb,
                    true, // firstmin
                    &p_solutions,
                    &nr,
                    &nc
                );
                // printf("nr: %d; nc: %d\n", nr, nc);
            }
        }
    }
    else if (foundPI > 0) { // make sure foundPI > 0 to allocate memory > 0...!!

        if (rowdom) {
            // "PI dominance", which changes foundPI unless there is no dominated PI
            // this automatically adjusts p_pichart, p_implicants and p_ck
            row_dominance(p_pichart, p_implicants, p_ck, posrows, &foundPI, nconds);
        }

        int *p_sorted = R_Calloc(foundPI, int);
        // int sorted[foundPI];
        for (unsigned int i = 0; i < foundPI; i++) {
            p_sorted[i] = i;
        }

        R_Free(copy_implicants);
        copy_implicants = R_Calloc(nconds * foundPI, int);
        sort_cols(p_implicants, p_sorted, p_ck, nconds, foundPI, copy_implicants);

        R_Free(p_tempic);
        p_tempic = R_Calloc(posrows * foundPI, int);


        for (unsigned int c = 0; c < foundPI; c++) {
            Memcpy(&copy_implicants[c * nconds], &p_implicants[p_sorted[c] * nconds], nconds);
            Memcpy(&p_tempic[c * posrows], &p_pichart[p_sorted[c] * posrows], posrows);
        }

        if (solcons > 0) {
            // Allocate using the larger dimension to avoid overflow if future code
            // ever iterates by posrows instead of nconds.
            int max_dim = (nconds > posrows) ? nconds : posrows;
            int *p_tempindx = R_Calloc(max_dim * foundPI, int);
            int *p_tempck = R_Calloc(foundPI, int);

            for (unsigned int c = 0; c < foundPI; c++) {
                Memcpy(&p_tempindx[c * nconds], &p_indx[p_sorted[c] * nconds], nconds);
                p_tempck[c] = p_ck[p_sorted[c]];
            }

            find_consistent_models(
                copy_implicants,
                p_tempindx,
                p_tempck,
                p_data,
                p_fsconds,
                nconds,
                nrdata,
                posrows,
                solcons,
                solcov,
                allsol,
                soldepth,
                foundPI,
                maxcomb,
                &p_solutions,
                &nr,
                &nc
            );

            R_Free(p_tempindx);
            R_Free(p_tempck);

        }
        else if (solmin > 0) {
            // the solutions matrix has no less than solmin number of rows, but if allsol it can have more
            nr = solmin;

            find_models(
                p_tempic,
                posrows,
                foundPI,
                allsol,
                solmin,
                0, // no depth limit
                maxcomb,
                false, // firstmin
                &p_solutions,
                &nr,
                &nc
            );
        }

        R_Free(p_sorted);
    }

    free(p_pichart);
    free(p_implicants);
    free(p_indx);
    free(p_ck);
    free(p_pichart_pos);
    free(p_implicants_pos);
    free(p_implicants_val);
    free(p_solver_active);
    for (int t = 0; t < allocated; t++) {
        R_Free(buffers[t].implicants);
        R_Free(buffers[t].indx);
        R_Free(buffers[t].ck);
        R_Free(buffers[t].covsum);
        R_Free(buffers[t].implicants_pos);
        R_Free(buffers[t].implicants_val);
        R_Free(buffers[t].pichart_pos);
        R_Free(buffers[t].solver_active);
    }
    R_Free(buffers);
    free(covered);
    R_Free(last_index);
    R_Free(k_last_index);
    R_Free(*models);
    R_Free(*implicants);
    R_Free(*pichart);

    *solrows = nr;
    *solcols = nc;
    *foundPI_ = foundPI;
    *implicants = copy_implicants;
    *pichart = p_tempic;
    *models = p_solutions;

    return;
}
