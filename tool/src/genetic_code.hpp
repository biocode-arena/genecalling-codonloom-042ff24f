#pragma once

#include "fasta.hpp"
#include "models.hpp"

namespace cl {

struct CodeEvalStats {
    int table_id = 11;
    double coding_density = 0.0;
    double mean_gene_len = 0.0;
    int n_genes = 0;
    int n_genes_with_recoded = 0;
    int n_internal_recoded = 0;
    double llr_gain = 0.0;
    double mean_llr_per_event = 0.0;
    double frac_downstream_coding = 0.0;
    double density_gain = 0.0;
};

int select_genetic_code(const Genome& genome, int threads, CodeEvalStats* debug_stats = nullptr);

} // namespace cl
