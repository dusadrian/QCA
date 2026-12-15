#ifndef QCA_CERTIFY_H
#define QCA_CERTIFY_H

#include "native_sat/native_sat_verify.h"

typedef struct {
    const int *on, *off; /* QCA's column-major truth-table matrices. */
    int conditions, positives, negatives;
    NsatResources resources;
    int verified_minimum; /* Checked bound with a witness for this table. */
    uint64_t slot_zero_work; /* Separate allowance for the slot-zero check. */
    uint64_t pair_work; /* Cumulative pair probe work for this binary or categorical table. */
    uint64_t row_retry_work; /* Separate allowance for the large-budget retry. */
} QcaCertification;

/* For binary or categorical equality terms, NSAT_UNSAT rules out every
 * smaller cover. The caller supplies a feasible incumbent of this size.
 * UNKNOWN and ERROR provide no minimum certificate. */
NsatStatus qca_check_smaller_model(QcaCertification *table, int incumbent);

/* Prove that every legal term covering an ON row contains a chart PI. */
bool qca_check_complete_chart(QcaCertification *table, const int *chart,
                              const int *implicants, int columns);

/* Prove that every binary minimum model uses only chart PIs.
 * minimum must already be a global minimum for this table. If chart is
 * supplied, first try the cheaper proof that slot zero is impossible.
 * An inconclusive ON-row pair check leaves the ordinary search its full budget. */
bool qca_check_minimum_models(QcaCertification *table, const int *chart,
                              const int *implicants, int columns, int minimum);

enum { QCA_IPC_PRIMES = 4096 };

/* On a binary plateau, append every missing minimum-model PI in unused
 * chart capacity. A failed attempt preserves the live chart and both counts. */
bool qca_ipc_complete(const QcaCertification *table, int level, int capacity,
                      int *chart, int *implicants, int *depths, int *columns,
                      int *minimum, NsatLimits limits);

#endif
