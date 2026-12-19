#pragma once

#include "fasta.hpp"
#include "models.hpp"

namespace cl {

// Fast 2-pass training used for genetic-code evaluation.
GeneModel train_quick_model(const Genome& genome, const StopSet& stops, int threads);

// Full multi-stage unsupervised self-training pipeline.
GeneModel train_full_model(const Genome& genome, const StopSet& stops, int threads);

} // namespace cl
