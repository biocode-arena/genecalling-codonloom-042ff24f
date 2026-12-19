#pragma once

#include "fasta.hpp"
#include "models.hpp"

#include <vector>

namespace cl {

struct ContigDPResult {
    std::vector<GenePred> genes; // sorted by (left, right, strand), may include open_3p if keep_open_3p=true
    double total_score = 0.0;
};

ContigDPResult decode_contig(
    const Contig& contig,
    int contig_idx,
    const GeneModel& model,
    bool keep_open_3p = false,
    int max_order = 5
);

std::vector<GenePred> decode_genome(
    const Genome& genome,
    const GeneModel& model,
    int threads = 1,
    bool keep_open_3p = false,
    int max_order = 5
);

// Helper to compute coding LLR of a single interval on a strand in O(1) via precomputed prefix sums.
struct ContigPrefix {
    int len = 0;
    std::vector<double> p[2][3]; // [strand][frame][0..len]
    void build(const Contig& contig, const GeneModel& model, int max_order = 5);
    inline double range(int strand, int frame, int l, int r_excl) const {
        if (l >= r_excl) return 0.0;
        return p[strand][frame][r_excl] - p[strand][frame][l];
    }
};

} // namespace cl
