#pragma once

#include "fasta.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace cl {

// Orientation between consecutive genes left-to-right:
// 0 = codirectional (+->+ or -<-)
// 1 = convergent (+ -> <- -)
// 2 = divergent (<- - -> +)
constexpr int ORIENT_CODIR = 0;
constexpr int ORIENT_CONV = 1;
constexpr int ORIENT_DIV = 2;

// Gap/overlap bins used for learned intergenic & overlap scoring.
constexpr int NUM_GAP_BINS = 24;
int gap_to_bin(int gap);

// Hierarchical smoothed 5th-order Markov model for a single track (e.g. non-coding or one codon pos).
struct TrackModel {
    double c0[4] = {};
    double c1[4][4] = {};
    double c2[16][4] = {};
    double c3[64][4] = {};
    double c4[256][4] = {};
    double c5[1024][4] = {};

    double p0[4] = {0.25, 0.25, 0.25, 0.25};
    double p1[4][4] = {};
    double p2[16][4] = {};
    double p3[64][4] = {};
    double p4[256][4] = {};
    double p5[1024][4] = {};

    double lp0[4] = {};
    double lp1[4][4] = {};
    double lp2[16][4] = {};
    double lp3[64][4] = {};
    double lp4[256][4] = {};
    double lp5[1024][4] = {};

    void clear();
    void finalize(const double prior0[4], const double alphas[6], const TrackModel* blend_prior = nullptr, double blend_weight = 0.0, const StopSet* mask_stops_pos2 = nullptr);

    inline double log_prob(const uint8_t* seq, int pos, int max_order = 5) const {
        uint8_t b = seq[pos];
        if (b >= 4) return 0.0;
        if (max_order <= 0) return lp0[b];
        int ord = 0;
        int ctx = 0;
        int limit = max_order < pos ? max_order : pos;
        for (int k = 1; k <= limit; ++k) {
            uint8_t prev = seq[pos - k];
            if (prev >= 4) break;
            ctx |= (static_cast<int>(prev) << (2 * (k - 1)));
            ord = k;
        }
        switch (ord) {
            case 0: return lp0[b];
            case 1: return lp1[ctx][b];
            case 2: return lp2[ctx][b];
            case 3: return lp3[ctx][b];
            case 4: return lp4[ctx][b];
            default: return lp5[ctx][b];
        }
    }
};

// ZOOPS variable-spacer PWM motif model.
// Motif window: start coordinate p in [min_off, max_off] relative to start codon base 0 (negative values).
struct MotifModel {
    bool active = false;
    int width = 6;
    int min_off = -22; // earliest 0-based offset relative to start base 0
    int max_off = -9;  // latest 0-based offset relative to start base 0 (motif end = off + width - 1)
    double pi = 0.0;   // fraction of genes carrying this motif
    double bg[4] = {0.25, 0.25, 0.25, 0.25};
    std::vector<std::array<double, 4>> pwm;       // probability
    std::vector<std::array<double, 4>> log_odds;  // log(pwm / bg)
    std::vector<double> spacer_logp;              // indexed by (off - min_off)
    double mean_llr = 0.0;
    double score_scale = 1.0;

    // Score motif relative to no-motif background (exact ZOOPS marginal LLR).
    double score(const std::vector<uint8_t>& s, int s_pos) const;
    // Posterior probability that motif is present at s_pos.
    double posterior(const std::vector<uint8_t>& s, int s_pos) const;
};

// Full generative scoring model for a genome.
struct GeneModel {
    StopSet stops = StopSet::from_table(11);
    double gc = 0.5;
    double bg0[4] = {0.25, 0.25, 0.25, 0.25};

    // Frame-specific coding model (codon positions 0,1,2) and non-coding model.
    TrackModel code[3];
    TrackModel nc;
    // Whether full 5th-order model is active (false during pure universal seed stage).
    bool is_seed = true;

    // Start codon log-odds: log(P_start(c) / P_code(c)) for ATG, GTG, TTG (and rare starts if enabled).
    bool allowed_start[64] = {};
    double start_prob[64] = {};
    double start_llr[64] = {};      // log(P_start(c) / P_nc_codon(c))
    double start_vs_code[64] = {};  // log(P_start(c) / P_code_codon(c))
    double start_prior_bias = 0.0;  // mean expected start_vs_code + motif for 5'-partial edge starts
    double mean_start_vs_code = 0.0;
    double mean_stop_llr = 0.0;
    double stop_avoid_pos2 = 0.0; // -log(1 - P_stop) applied at codon_pos==2 when ord < 2
    int eff_max_order = 5;
    int eff_nc_order = 3;
    double code_codon_prob[64] = {};
    double nc_codon_prob[64] = {};
    double stop_llr[64] = {};       // log(P_stop(c) / P_nc_codon(c))

    // Learned initiation motifs.
    MotifModel rbs_motif;        // Primary RBS (SD or non-SD), window [-22 .. -9]
    MotifModel leaderless_motif; // Promoter (-10 or -26) active when gap >= 15 (or no upstream gene)
    double sd_prior_weight = 0.0; // Canonical 16S anti-SD hybridization score weight (strong for small genomes)
    double sd_bg_mean = 0.0;

    // Compact start-adjacent positional context PWM (outside primary RBS):
    // offsets [-3, -2, -1] (3 positions) and [+3, +4, +5, +6, +7, +8] (6 positions, relative to P_code)
    bool has_context_pwm = false;
    double ctx_up_lodds[3][4] = {};   // offsets -3, -2, -1 vs bg
    double ctx_dn_lodds[12][4] = {};  // offsets +3..+14 vs P_code positional base freq
    double ctx_weight = 0.5;

    // Non-RBS upstream positional PWM (offsets -20..-4) used smoothly when motif is absent/weak.
    bool has_no_rbs_up_pwm = false;
    double no_rbs_up_lodds[17][4] = {}; // offsets -20..-4 vs bg
    double no_rbs_up_weight = 0.35;

    // Gene initiation penalty and length log-prior.
    double init_penalty = -6.0;
    double edge_5p_bonus = 0.0;
    double min_gene_len = 90;
    double min_partial_len = 36;
    bool use_len_prior = false;
    double len_log_mean = 6.5;
    double len_log_std = 0.8;
    double len_prior_weight = 0.6;
    double len_bonus_table[64] = {}; // binned length log-prior offset

    // Gap / overlap transition log-odds by orientation.
    double gap_score[3][NUM_GAP_BINS] = {};
    double ov_double_count_factor = 0.65;

    // Precomputed helpers for start scoring.
    double motif_weight = 1.0;
    double leaderless_weight = 1.0;
    double coding_scale = 1.0;
    double mean_true_tis = 0.0;

    // Convenience queries
    void init_universal_seed(const Genome& genome, const StopSet& stops);
    void compute_codon_tables();
    double coding_llr_base(const uint8_t* seq, int pos, int codon_pos, int max_order = 5) const;
    double coding_llr_base_split(const uint8_t* seq, int pos, int codon_pos, int code_ord, int nc_ord) const;
    double score_canonical_sd(const std::vector<uint8_t>& s, int s_pos) const;
    double score_tis(const std::vector<uint8_t>& s, int s_pos, int start_codon, int gap_to_prev, bool has_prev) const;
    double score_gap(int orient, int gap) const;
    double score_length_prior(int len_nt) const;
    double score_stop_codon(int stop_codon) const;
    double score_start_codon_vs_nc(int start_codon) const;
    double score_start_codon_vs_code(int start_codon) const;
};

// Unsupervised ZOOPS EM motif discovery.
MotifModel discover_motif_em(
    const std::vector<std::pair<const std::vector<uint8_t>*, int>>& pos_sites,
    const std::vector<std::pair<const std::vector<uint8_t>*, int>>& decoy_sites,
    const std::vector<std::pair<const std::vector<uint8_t>*, int>>& ig_decoy_sites,
    int width,
    int min_off,
    int max_off,
    const double fallback_bg[4],
    const std::vector<std::string>& extra_seeds,
    double min_llr_gain,
    double min_pi
);

} // namespace cl
