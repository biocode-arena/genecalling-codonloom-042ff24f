#include "models.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_map>

namespace cl {

namespace {

constexpr double EPS = 1e-12;

inline double safe_log(double x) {
    return std::log(x > EPS ? x : EPS);
}

inline double log_sum_exp(double a, double b) {
    if (a < b) std::swap(a, b);
    if (a < -1e20) return b;
    double diff = b - a;
    if (diff < -50.0) return a;
    return a + std::log1p(std::exp(diff));
}

int encode_kmer(const std::string& s) {
    int v = 0;
    for (char ch : s) {
        uint8_t b = encode_base(ch);
        if (b >= 4) return -1;
        v = (v << 2) | static_cast<int>(b);
    }
    return v;
}

} // namespace

int gap_to_bin(int gap) {
    // Bins 0..11: overlaps (gap < 0)
    if (gap <= -121) return 0;
    if (gap <= -81) return 1;
    if (gap <= -51) return 2;
    if (gap <= -31) return 3;
    if (gap <= -21) return 4;
    if (gap <= -15) return 5;
    if (gap <= -11) return 6;
    if (gap <= -7) return 7;
    if (gap <= -5) return 8;
    if (gap == -4) return 9;
    if (gap == -3 || gap == -2) return 10;
    if (gap == -1) return 11;
    // Bins 12..23: non-overlapping gaps (gap >= 0)
    if (gap == 0) return 12;
    if (gap <= 5) return 13;
    if (gap <= 10) return 14;
    if (gap <= 18) return 15;
    if (gap <= 30) return 16;
    if (gap <= 50) return 17;
    if (gap <= 80) return 18;
    if (gap <= 120) return 19;
    if (gap <= 180) return 20;
    if (gap <= 260) return 21;
    if (gap <= 400) return 22;
    return 23;
}

void TrackModel::clear() {
    std::memset(c0, 0, sizeof(c0));
    std::memset(c1, 0, sizeof(c1));
    std::memset(c2, 0, sizeof(c2));
    std::memset(c3, 0, sizeof(c3));
    std::memset(c4, 0, sizeof(c4));
    std::memset(c5, 0, sizeof(c5));
}

void TrackModel::finalize(const double prior0[4], const double alphas[6], const TrackModel* blend_prior, double blend_weight, const StopSet* mask_stops_pos2) {
    // Order 0
    for (int b = 0; b < 4; ++b) {
        double pr = blend_prior ? ((1.0 - blend_weight) * prior0[b] + blend_weight * blend_prior->p0[b]) : prior0[b];
        double num = c0[b] + alphas[0] * pr;
        if (blend_prior && blend_weight > 0.0) {
            num += blend_weight * 500.0 * blend_prior->p0[b];
        }
        p0[b] = num;
    }
    double s0 = p0[0] + p0[1] + p0[2] + p0[3];
    for (int b = 0; b < 4; ++b) {
        p0[b] /= s0;
        lp0[b] = safe_log(p0[b]);
    }

    auto smooth_order = [&](auto& counts, auto& probs, auto& lprobs, const auto& lower_probs, int n_ctx, double alpha, const auto* b_probs) {
        for (int ctx = 0; ctx < n_ctx; ++ctx) {
            int lower_ctx = ctx & ((n_ctx >> 2) - 1);
            double sum = 0.0;
            for (int b = 0; b < 4; ++b) sum += counts[ctx][b];
            double denom = sum + alpha;
            double bw = (blend_prior && blend_weight > 0.0) ? (blend_weight * 100.0 / (1.0 + static_cast<double>(n_ctx) * 0.05)) : 0.0;
            denom += bw;
            int b1 = ctx & 3;
            int b0 = (ctx >> 2) & 3;
            double renorm = 0.0;
            for (int b = 0; b < 4; ++b) {
                if (mask_stops_pos2 != nullptr) {
                    int codon = (b0 << 4) | (b1 << 2) | b;
                    if (mask_stops_pos2->is_stop[codon]) {
                        probs[ctx][b] = EPS;
                        continue;
                    }
                }
                double pr = lower_probs[lower_ctx][b];
                double val = (counts[ctx][b] + alpha * pr + (b_probs ? bw * (*b_probs)[ctx][b] : 0.0)) / denom;
                probs[ctx][b] = std::max(val, EPS);
                renorm += probs[ctx][b];
            }
            if (mask_stops_pos2 != nullptr && renorm > 0.0) {
                for (int b = 0; b < 4; ++b) {
                    int codon = (b0 << 4) | (b1 << 2) | b;
                    if (!mask_stops_pos2->is_stop[codon]) {
                        probs[ctx][b] = std::max(probs[ctx][b] / renorm, EPS);
                    }
                    lprobs[ctx][b] = safe_log(probs[ctx][b]);
                }
            } else {
                for (int b = 0; b < 4; ++b) lprobs[ctx][b] = safe_log(probs[ctx][b]);
            }
        }
    };

    // Order 1 uses lower_probs = p0 (single row).
    for (int ctx = 0; ctx < 4; ++ctx) {
        double sum = 0.0;
        for (int b = 0; b < 4; ++b) sum += c1[ctx][b];
        double bw = (blend_prior && blend_weight > 0.0) ? (blend_weight * 100.0) : 0.0;
        double denom = sum + alphas[1] + bw;
        for (int b = 0; b < 4; ++b) {
            double bp = blend_prior ? blend_prior->p1[ctx][b] : p0[b];
            double val = (c1[ctx][b] + alphas[1] * p0[b] + bw * bp) / denom;
            p1[ctx][b] = std::max(val, EPS);
            lp1[ctx][b] = safe_log(p1[ctx][b]);
        }
    }

    smooth_order(c2, p2, lp2, p1, 16, alphas[2], blend_prior ? &blend_prior->p2 : nullptr);
    smooth_order(c3, p3, lp3, p2, 64, alphas[3], blend_prior ? &blend_prior->p3 : nullptr);
    smooth_order(c4, p4, lp4, p3, 256, alphas[4], blend_prior ? &blend_prior->p4 : nullptr);
    smooth_order(c5, p5, lp5, p4, 1024, alphas[5], blend_prior ? &blend_prior->p5 : nullptr);
}

double MotifModel::score(const std::vector<uint8_t>& s, int s_pos) const {
    if (!active || pwm.empty() || spacer_logp.empty()) return 0.0;
    int n_pos = max_off - min_off + 1;
    double lse = -1e30;
    bool any = false;
    for (int k = 0; k < n_pos; ++k) {
        int off = min_off + k;
        int p0 = s_pos + off;
        if (p0 < 0 || p0 + width > static_cast<int>(s.size())) continue;
        double llr = spacer_logp[k];
        bool valid = true;
        for (int j = 0; j < width; ++j) {
            uint8_t b = s[p0 + j];
            if (b >= 4) { valid = false; break; }
            llr += log_odds[j][b];
        }
        if (!valid) continue;
        lse = any ? log_sum_exp(lse, llr) : llr;
        any = true;
    }
    if (!any) return 0.0;
    // Exact marginal ZOOPS log-likelihood ratio relative to background:
    // log( (1 - pi) + pi * sum_k P(k) * prod P_m(b)/P_bg(b) )
    double p_clamped = std::min(std::max(pi, 0.01), 0.96);
    double log_num = log_sum_exp(std::log(1.0 - p_clamped), std::log(p_clamped) + lse);
    return log_num * score_scale;
}

double MotifModel::posterior(const std::vector<uint8_t>& s, int s_pos) const {
    if (!active || pwm.empty() || spacer_logp.empty()) return 0.0;
    int n_pos = max_off - min_off + 1;
    double lse = -1e30;
    bool any = false;
    for (int k = 0; k < n_pos; ++k) {
        int off = min_off + k;
        int p0 = s_pos + off;
        if (p0 < 0 || p0 + width > static_cast<int>(s.size())) continue;
        double llr = spacer_logp[k];
        bool valid = true;
        for (int j = 0; j < width; ++j) {
            uint8_t b = s[p0 + j];
            if (b >= 4) { valid = false; break; }
            llr += log_odds[j][b];
        }
        if (!valid) continue;
        lse = any ? log_sum_exp(lse, llr) : llr;
        any = true;
    }
    if (!any) return 0.0;
    double p_clamped = std::min(std::max(pi, 0.01), 0.98);
    double a = std::log(p_clamped) + lse;
    double b = std::log(1.0 - p_clamped);
    return std::exp(a - log_sum_exp(a, b));
}

void GeneModel::init_universal_seed(const Genome& genome, const StopSet& ss) {
    stops = ss;
    gc = std::min(std::max(genome.gc, 0.12), 0.88);
    for (int b = 0; b < 4; ++b) bg0[b] = genome.base_freq[b];
    is_seed = true;

    // First-principles positional nucleotide composition (Muto & Osawa 1987; Trifonov 1987):
    // - Pos 1: moderate GC slope, universal purine (especially G) excess.
    // - Pos 2: flattest GC slope, low G, enriched hydrophobic A/T.
    // - Pos 3: steepest GC slope tracking genome GC (wobble position).
    double g1 = std::min(std::max(0.56 * gc + 0.25, 0.22), 0.82);
    double g2 = std::min(std::max(0.36 * gc + 0.22, 0.20), 0.65);
    double g3 = std::min(std::max(1.50 * gc - 0.25, 0.06), 0.95);
    // Softly recenter (g1+g2+g3)/3 toward gc.
    double delta = gc - (g1 + g2 + g3) / 3.0;
    g1 = std::min(std::max(g1 + 0.7 * delta, 0.18), 0.85);
    g2 = std::min(std::max(g2 + 0.5 * delta, 0.18), 0.70);
    g3 = std::min(std::max(g3 + 1.8 * delta, 0.05), 0.96);

    double pos_f[3][4];
    // Pos 1: G > C and A > T
    pos_f[0][2] = 0.60 * g1;
    pos_f[0][1] = 0.40 * g1;
    pos_f[0][0] = 0.60 * (1.0 - g1);
    pos_f[0][3] = 0.40 * (1.0 - g1);
    // Pos 2: C > G (low G), A ~ T
    pos_f[1][2] = 0.38 * g2;
    pos_f[1][1] = 0.62 * g2;
    pos_f[1][0] = 0.50 * (1.0 - g2);
    pos_f[1][3] = 0.50 * (1.0 - g2);
    // Pos 3: symmetric wobble
    pos_f[2][2] = 0.50 * g3;
    pos_f[2][1] = 0.50 * g3;
    pos_f[2][0] = 0.50 * (1.0 - g3);
    pos_f[2][3] = 0.50 * (1.0 - g3);

    double alphas[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    nc.clear();
    nc.finalize(bg0, alphas);
    for (int p = 0; p < 3; ++p) {
        code[p].clear();
        for (int b = 0; b < 4; ++b) code[p].c0[b] = pos_f[p][b] * 1000.0;
        code[p].finalize(pos_f[p], alphas);
    }

    std::memset(allowed_start, 0, sizeof(allowed_start));
    allowed_start[CODON_ATG] = true;
    allowed_start[CODON_GTG] = true;
    allowed_start[CODON_TTG] = true;

    std::memset(start_prob, 0, sizeof(start_prob));
    // Smooth GC-dependent start codon prior (textbook bacterial trend: GTG rises at high GC)
    double p_atg = std::max(0.55, 0.90 - 0.55 * std::max(0.0, gc - 0.35));
    double p_gtg = std::min(0.35, 0.05 + 0.55 * std::max(0.0, gc - 0.35));
    double p_ttg = std::max(0.04, 1.0 - p_atg - p_gtg);
    double sp = p_atg + p_gtg + p_ttg;
    start_prob[CODON_ATG] = p_atg / sp;
    start_prob[CODON_GTG] = p_gtg / sp;
    start_prob[CODON_TTG] = p_ttg / sp;

    compute_codon_tables();

    rbs_motif.active = false;
    leaderless_motif.active = false;
    has_context_pwm = false;
    has_no_rbs_up_pwm = false;

    // Canonical 16S anti-SD hybridization score calibrated relative to random GC sequence.
    sd_prior_weight = 0.65;
    sd_bg_mean = 0.0;
    // Expected max match score against random base frequencies over window [-18..-5].
    double p_g = bg0[2], p_a = bg0[0];
    // Simple analytical baseline: expected score of best 5-mer match in [-18..-5]
    sd_bg_mean = 2.0 + 3.0 * (p_g + 0.5 * p_a);

    init_penalty = -5.5;
    edge_5p_bonus = 0.0;
    min_gene_len = 90;
    min_partial_len = 36;
    use_len_prior = false;
    motif_weight = 1.0;
    leaderless_weight = 1.0;
    coding_scale = 1.0;

    // Mild default gap/overlap penalties centered so short operon gaps (0..18) are 0.0
    // and longer intergenic holes decay smoothly.
    for (int o = 0; o < 3; ++o) {
        gap_score[o][0] = -14.0; // <= -121
        gap_score[o][1] = -10.5; // -120..-81
        gap_score[o][2] = -7.5;  // -80..-51
        gap_score[o][3] = -5.5;  // -50..-31
        gap_score[o][4] = -3.8;  // -30..-21
        gap_score[o][5] = -2.8;  // -20..-15
        gap_score[o][6] = -2.0;  // -14..-11
        gap_score[o][7] = -1.4;  // -10..-7
        gap_score[o][8] = -1.0;  // -6..-5
        gap_score[o][9] = (o == ORIENT_DIV ? -2.5 : 0.8);  // -4 overlap (ATGA / convergent)
        gap_score[o][10] = -2.0; // -3..-2
        gap_score[o][11] = (o == ORIENT_CODIR ? 0.7 : -1.0); // -1 overlap (TAATG)
        gap_score[o][12] = 0.0;  // 0
        gap_score[o][13] = 0.0;  // 1..5
        gap_score[o][14] = 0.0;  // 6..10
        gap_score[o][15] = -0.1; // 11..18
        gap_score[o][16] = -0.3; // 19..30
        gap_score[o][17] = -0.6; // 31..50
        gap_score[o][18] = -0.9; // 51..80
        gap_score[o][19] = -1.3; // 81..120
        gap_score[o][20] = -1.7; // 121..180
        gap_score[o][21] = -2.1; // 181..260
        gap_score[o][22] = -2.5; // 261..400
        gap_score[o][23] = -2.8; // > 400
    }
    gap_score[ORIENT_DIV][3] = -7.5;
    gap_score[ORIENT_DIV][4] = -5.8;
    gap_score[ORIENT_DIV][5] = -4.5;
    gap_score[ORIENT_DIV][6] = -3.5;
    gap_score[ORIENT_DIV][7] = -3.0;
    gap_score[ORIENT_DIV][8] = -2.5;

    mean_true_tis = 1.5;
    start_prior_bias = 1.5;
    // Set seed mean_start_vs_code and mean_stop_llr to neutral offsets so junk ORFs score negative.
    mean_start_vs_code = 0.0;
    mean_stop_llr = 0.0;
    for (int c = 0; c < 64; ++c) {
        if (allowed_start[c]) mean_start_vs_code += start_prob[c] * start_vs_code[c];
        if (stops.is_stop[c]) mean_stop_llr += stop_llr[c];
    }
    int n_st = 0;
    for (int c = 0; c < 64; ++c) if (stops.is_stop[c]) n_st++;
    if (n_st > 0) mean_stop_llr /= static_cast<double>(n_st);
    init_penalty = -5.5;
    eff_max_order = 0;
    eff_nc_order = 0;
}

void GeneModel::compute_codon_tables() {
    double sum_code = 0.0;
    double sum_nc = 0.0;
    int n_stops = 0;
    for (int c = 0; c < 64; ++c) {
        int b0 = (c >> 4) & 3;
        int b1 = (c >> 2) & 3;
        int b2 = c & 3;
        // Approximate codon probability from order 0/1/2 of code and nc.
        double pc = code[0].p0[b0] * code[1].p1[b0][b1] * code[2].p2[(b0 << 2) | b1][b2];
        if (stops.is_stop[c]) {
            pc = 0.0;
            n_stops++;
        }
        code_codon_prob[c] = pc;
        sum_code += pc;

        double pn = nc.p0[b0] * nc.p1[b0][b1] * nc.p2[(b0 << 2) | b1][b2];
        nc_codon_prob[c] = std::max(pn, EPS);
        sum_nc += nc_codon_prob[c];
    }
    for (int c = 0; c < 64; ++c) {
        if (sum_code > 0.0) code_codon_prob[c] /= sum_code;
        if (sum_nc > 0.0) nc_codon_prob[c] /= sum_nc;
    }

    // Compute exact stop-avoidance term -log(1 - P_stop) for codon_pos==2 when ord < 2.
    double p_stop_tot = 0.0;
    for (int c = 0; c < 64; ++c) {
        if (stops.is_stop[c]) {
            int b0 = (c >> 4) & 3, b1 = (c >> 2) & 3, b2 = c & 3;
            p_stop_tot += code[0].p0[b0] * code[1].p0[b1] * code[2].p0[b2];
        }
    }
    stop_avoid_pos2 = -safe_log(std::max(0.5, 1.0 - p_stop_tot));
    double sum_start = 0.0;
    for (int c = 0; c < 64; ++c) {
        if (allowed_start[c]) sum_start += start_prob[c];
    }
    for (int c = 0; c < 64; ++c) {
        if (allowed_start[c] && sum_start > 0.0) {
            double ps = std::max(start_prob[c] / sum_start, 1e-4);
            double pc = std::max(code_codon_prob[c], 1e-4);
            double pn = std::max(nc_codon_prob[c], 1e-4);
            start_llr[c] = std::clamp(safe_log(ps / pn), -6.0, 6.0);
            start_vs_code[c] = std::clamp(safe_log(ps / pc), -6.0, 6.0);
        } else {
            start_llr[c] = -10.0;
            start_vs_code[c] = -10.0;
        }
        if (stops.is_stop[c]) {
            double pst = 1.0 / std::max(1, n_stops);
            double pn = std::max(nc_codon_prob[c], 1e-4);
            stop_llr[c] = std::clamp(safe_log(pst / pn), -4.0, 6.0);
        } else {
            stop_llr[c] = -20.0;
        }
    }
}

double GeneModel::coding_llr_base(const uint8_t* seq, int pos, int codon_pos, int max_order) const {
    uint8_t b = seq[pos];
    if (b >= 4) return 0.0;
    int nc_ord = std::min(max_order, eff_nc_order);
    double llr = code[codon_pos].log_prob(seq, pos, max_order) - nc.log_prob(seq, pos, nc_ord);
    if (codon_pos == 2) {
        // When ord < 2 (seed, small genome, or near N), mask_stops_pos2 was not active; add exact -log(1 - P_stop).
        int eff = std::min(max_order, pos);
        if (eff < 2 || seq[pos - 1] >= 4 || seq[pos - 2] >= 4) {
            llr += stop_avoid_pos2;
        }
    }
    return llr * coding_scale;
}

double GeneModel::coding_llr_base_split(const uint8_t* seq, int pos, int codon_pos, int code_ord, int nc_ord) const {
    uint8_t b = seq[pos];
    if (b >= 4) return 0.0;
    return (code[codon_pos].log_prob(seq, pos, code_ord) - nc.log_prob(seq, pos, nc_ord)) * coding_scale;
}

// Score hybridization against universal bacterial 16S rRNA 3' anti-SD tail (5'-TAAGGAGGTGA-3').
double GeneModel::score_canonical_sd(const std::vector<uint8_t>& s, int s_pos) const {
    // Target consensus core: AAGGAGGT (8 nt)
    static constexpr uint8_t target[8] = {0, 0, 2, 2, 0, 2, 2, 3}; // A A G G A G G T
    double best = 0.0;
    int len = static_cast<int>(s.size());
    // Search motif 3' end ending at spacer distance d in [3..13] upstream of start codon.
    // Specifically check sliding alignment of target[0..7] ending at s_pos - 4 .. s_pos - 12.
    for (int end_off = -13; end_off <= -4; ++end_off) {
        // Spacer preference peaked around end_off = -7..-10
        double sp_pen = 0.0;
        if (end_off == -4 || end_off == -13) sp_pen = -0.6;
        else if (end_off == -5 || end_off == -12) sp_pen = -0.25;
        else if (end_off >= -10 && end_off <= -7) sp_pen = 0.2;

        // Evaluate contiguous runs matching target within 1..8 bp ending near s_pos + end_off
        for (int t_end = 4; t_end <= 8; ++t_end) {
            double run = 0.0;
            int matched = 0;
            for (int k = 0; k < t_end; ++k) {
                int p = s_pos + end_off - k;
                if (p < 0 || p >= len) break;
                uint8_t b = s[p];
                uint8_t tb = target[t_end - 1 - k];
                if (b >= 4) break;
                if (b == tb) {
                    // G:C pair slightly stronger than A:U
                    double w = (tb == 2) ? 1.15 : 0.75;
                    run += w;
                    matched++;
                } else if (tb == 0 && b == 2) {
                    // G:U wobble
                    run += 0.35;
                    matched++;
                } else {
                    break;
                }
            }
            if (matched >= 3) {
                double sc = run + sp_pen;
                if (sc > best) best = sc;
            }
        }
    }
    return best - 1.8;
}

double GeneModel::score_tis(const std::vector<uint8_t>& s, int s_pos, int start_codon, int gap_to_prev, bool has_prev) const {
    if (start_codon < 0 || start_codon >= 64 || !allowed_start[start_codon]) return -20.0;
    double sc = start_vs_code[start_codon];

    double p_rbs = 0.0;
    if (rbs_motif.active) {
        sc += motif_weight * rbs_motif.score(s, s_pos);
        p_rbs = rbs_motif.posterior(s, s_pos);
    }

    if (sd_prior_weight > 0.0) {
        sc += sd_prior_weight * score_canonical_sd(s, s_pos);
    }

    // Leaderless promoter motif only applies when the gene can be a transcription-unit start
    // (no tight codirectional overlap).
    if (leaderless_motif.active && (!has_prev || gap_to_prev >= 12)) {
        sc += leaderless_weight * leaderless_motif.score(s, s_pos);
    }

    if (has_no_rbs_up_pwm && no_rbs_up_weight > 0.0) {
        double up_llr = 0.0;
        int cnt = 0;
        for (int j = 0; j < 17; ++j) {
            int p = s_pos - 20 + j;
            if (p >= 0 && p < static_cast<int>(s.size()) && s[p] < 4) {
                up_llr += no_rbs_up_lodds[j][s[p]];
                cnt++;
            }
        }
        if (cnt > 0) {
            double w = no_rbs_up_weight * (1.0 - 0.65 * p_rbs);
            sc += w * up_llr;
        }
    }

    if (has_context_pwm && ctx_weight > 0.0) {
        double c_llr = 0.0;
        for (int j = 0; j < 3; ++j) {
            int p = s_pos - 3 + j;
            if (p >= 0 && p < static_cast<int>(s.size()) && s[p] < 4) {
                c_llr += ctx_up_lodds[j][s[p]];
            }
        }
        for (int j = 0; j < 12; ++j) {
            int p = s_pos + 3 + j;
            if (p >= 0 && p < static_cast<int>(s.size()) && s[p] < 4) {
                c_llr += ctx_dn_lodds[j][s[p]];
            }
        }
        sc += ctx_weight * c_llr;
    }

    return sc;
}

double GeneModel::score_gap(int orient, int gap) const {
    return gap_score[orient][gap_to_bin(gap)];
}

double GeneModel::score_length_prior(int len_nt) const {
    if (!use_len_prior || len_nt <= 0) return 0.0;
    double l = std::log(static_cast<double>(len_nt));
    double z = (l - len_log_mean) / std::max(0.35, len_log_std);
    // Only apply gentle penalty to very short or extreme-length genes; avoid over-penalizing real long genes.
    double penalty = 0.0;
    if (z < 0.0) {
        penalty = -0.5 * z * z;
    } else if (z > 1.5) {
        double dz = z - 1.5;
        penalty = -0.25 * dz * dz;
    }
    return len_prior_weight * std::clamp(penalty, -6.0, 0.0);
}

double GeneModel::score_stop_codon(int stop_codon) const {
    if (stop_codon < 0 || stop_codon >= 64) return 0.0;
    return stop_llr[stop_codon];
}

double GeneModel::score_start_codon_vs_nc(int start_codon) const {
    if (start_codon < 0 || start_codon >= 64) return -10.0;
    return start_llr[start_codon];
}

double GeneModel::score_start_codon_vs_code(int start_codon) const {
    if (start_codon < 0 || start_codon >= 64) return -10.0;
    return start_vs_code[start_codon];
}

namespace {

MotifModel run_em_from_seed(
    const std::vector<std::pair<const std::vector<uint8_t>*, int>>& sites,
    int width,
    int min_off,
    int max_off,
    const double bg[4],
    const std::vector<std::array<double, 4>>& init_pwm
) {
    MotifModel m;
    m.width = width;
    m.min_off = min_off;
    m.max_off = max_off;
    for (int b = 0; b < 4; ++b) m.bg[b] = std::max(bg[b], 0.02);
    int n_pos = max_off - min_off + 1;
    m.pwm = init_pwm;
    m.log_odds.assign(width, {0.0, 0.0, 0.0, 0.0});
    m.spacer_logp.assign(n_pos, -std::log(static_cast<double>(n_pos)));
    m.pi = 0.5;

    std::vector<double> spacer_p(n_pos, 1.0 / n_pos);
    std::vector<double> resp(n_pos, 0.0);
    std::vector<double> log_r(n_pos, 0.0);
    std::vector<std::array<double, 4>> new_pwm(width);
    std::vector<double> new_sp(n_pos);

    int n_sites = static_cast<int>(sites.size());
    for (int iter = 0; iter < 18; ++iter) {
        for (int j = 0; j < width; ++j) {
            for (int b = 0; b < 4; ++b) {
                m.log_odds[j][b] = safe_log(m.pwm[j][b] / m.bg[b]);
            }
        }
        for (int k = 0; k < n_pos; ++k) {
            m.spacer_logp[k] = safe_log(spacer_p[k]);
        }

        for (int j = 0; j < width; ++j) new_pwm[j] = {0.0, 0.0, 0.0, 0.0};
        std::fill(new_sp.begin(), new_sp.end(), 0.0);
        double total_gamma = 0.0;
        double valid_sites = 0.0;

        double log_pi = safe_log(std::clamp(m.pi, 0.02, 0.96));
        double log_1mpi = safe_log(1.0 - std::clamp(m.pi, 0.02, 0.96));

        for (int i = 0; i < n_sites; ++i) {
            const auto& s = *sites[i].first;
            int s_pos = sites[i].second;
            int slen = static_cast<int>(s.size());
            double lse = -1e30;
            bool any = false;
            for (int k = 0; k < n_pos; ++k) {
                int p0 = s_pos + min_off + k;
                if (p0 < 0 || p0 + width > slen) {
                    log_r[k] = -1e30;
                    continue;
                }
                double ll = m.spacer_logp[k];
                bool ok = true;
                for (int j = 0; j < width; ++j) {
                    uint8_t b = s[p0 + j];
                    if (b >= 4) { ok = false; break; }
                    ll += m.log_odds[j][b];
                }
                if (!ok) {
                    log_r[k] = -1e30;
                    continue;
                }
                log_r[k] = ll;
                lse = any ? log_sum_exp(lse, ll) : ll;
                any = true;
            }
            if (!any) continue;
            valid_sites += 1.0;

            double denom = log_sum_exp(log_1mpi, log_pi + lse);
            double gamma_i = std::exp((log_pi + lse) - denom);
            total_gamma += gamma_i;

            for (int k = 0; k < n_pos; ++k) {
                if (log_r[k] < -1e20) continue;
                double r_ik = std::exp(log_pi + log_r[k] - denom);
                new_sp[k] += r_ik;
                int p0 = s_pos + min_off + k;
                for (int j = 0; j < width; ++j) {
                    new_pwm[j][s[p0 + j]] += r_ik;
                }
            }
        }

        if (valid_sites < 1.0) break;
        // M-step with Dirichlet smoothing toward background.
        double pseudo_pwm = 4.0;
        for (int j = 0; j < width; ++j) {
            double ssum = 0.0;
            for (int b = 0; b < 4; ++b) {
                new_pwm[j][b] += pseudo_pwm * m.bg[b];
                ssum += new_pwm[j][b];
            }
            for (int b = 0; b < 4; ++b) m.pwm[j][b] = new_pwm[j][b] / ssum;
        }
        double pseudo_sp = 2.0;
        double spsum = 0.0;
        for (int k = 0; k < n_pos; ++k) {
            new_sp[k] += pseudo_sp / n_pos;
            spsum += new_sp[k];
        }
        for (int k = 0; k < n_pos; ++k) spacer_p[k] = new_sp[k] / spsum;
        m.pi = std::clamp((total_gamma + 2.0) / (valid_sites + 4.0), 0.02, 0.96);
    }

    for (int j = 0; j < width; ++j) {
        for (int b = 0; b < 4; ++b) m.log_odds[j][b] = safe_log(m.pwm[j][b] / m.bg[b]);
    }
    for (int k = 0; k < n_pos; ++k) m.spacer_logp[k] = safe_log(spacer_p[k]);
    m.active = true;
    return m;
}

} // namespace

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
) {
    MotifModel empty;
    if (pos_sites.size() < 20 || width < 4 || width > 10 || max_off < min_off) {
        return empty;
    }

    // Compute empirical background nucleotide frequencies directly from the searched window
    // of pos_sites (and ig_decoy_sites) so global AT/GC skew cannot create spurious motifs!
    int n_pos_win = max_off - min_off + 1;
    double bg[4] = {fallback_bg[0], fallback_bg[1], fallback_bg[2], fallback_bg[3]};
    double bg_cnt[4] = {0.0, 0.0, 0.0, 0.0};
    double bg_tot = 0.0;
    for (const auto& st : pos_sites) {
        const auto& s = *st.first;
        int slen = static_cast<int>(s.size());
        int lo = st.second + min_off;
        int hi = st.second + max_off + width;
        for (int p = std::max(0, lo); p < std::min(slen, hi); ++p) {
            if (s[p] < 4) {
                bg_cnt[s[p]] += 1.0;
                bg_tot += 1.0;
            }
        }
    }
    if (bg_tot >= 200.0) {
        for (int b = 0; b < 4; ++b) {
            bg[b] = (bg_cnt[b] + 10.0 * fallback_bg[b]) / (bg_tot + 10.0);
        }
    }

    // Collect top enriched k-mers in pos_sites relative to empirical window bg and ig_decoy_sites.
    std::unordered_map<int, double> pos_cnt;
    std::unordered_map<int, double> ig_cnt;
    double n_pos_occ = 0.0;
    for (const auto& st : pos_sites) {
        const auto& s = *st.first;
        int slen = static_cast<int>(s.size());
        for (int k = 0; k < n_pos_win; ++k) {
            int p0 = st.second + min_off + k;
            if (p0 < 0 || p0 + width > slen) continue;
            int code = 0;
            bool ok = true;
            for (int j = 0; j < width; ++j) {
                uint8_t b = s[p0 + j];
                if (b >= 4) { ok = false; break; }
                code = (code << 2) | b;
            }
            if (!ok) continue;
            pos_cnt[code] += 1.0;
            n_pos_occ += 1.0;
        }
    }
    double n_ig_occ = 0.0;
    for (const auto& st : ig_decoy_sites) {
        const auto& s = *st.first;
        int slen = static_cast<int>(s.size());
        for (int k = 0; k < n_pos_win; ++k) {
            int p0 = st.second + min_off + k;
            if (p0 < 0 || p0 + width > slen) continue;
            int code = 0;
            bool ok = true;
            for (int j = 0; j < width; ++j) {
                uint8_t b = s[p0 + j];
                if (b >= 4) { ok = false; break; }
                code = (code << 2) | b;
            }
            if (!ok) continue;
            ig_cnt[code] += 1.0;
            n_ig_occ += 1.0;
        }
    }

    // Score candidate k-mers by enrichment over empirical local bg (and shifted intergenic decoys).
    std::vector<std::pair<double, int>> ranked;
    ranked.reserve(pos_cnt.size());
    for (const auto& kv : pos_cnt) {
        int code = kv.first;
        double c_pos = kv.second;
        if (c_pos < 4.0) continue;
        double exp_p = 1.0;
        for (int j = 0; j < width; ++j) {
            int b = (code >> (2 * (width - 1 - j))) & 3;
            exp_p *= std::max(bg[b], 0.02);
        }
        double exp_cnt = exp_p * n_pos_occ;
        if (n_ig_occ > 100.0) {
            auto it = ig_cnt.find(code);
            double c_ig = (it == ig_cnt.end()) ? 0.0 : it->second;
            double ig_exp = ((c_ig + 1.0) / (n_ig_occ + 256.0)) * n_pos_occ;
            exp_cnt = std::max(exp_cnt, ig_exp);
        }
        double score = c_pos * std::log((c_pos + 1.0) / (exp_cnt + 1.0)) - (c_pos - exp_cnt);
        if (score > 2.0) ranked.emplace_back(-score, code);
    }
    std::sort(ranked.begin(), ranked.end());

    std::vector<int> seed_codes;
    for (const auto& s : extra_seeds) {
        if (static_cast<int>(s.size()) == width) {
            int c = encode_kmer(s);
            if (c >= 0) seed_codes.push_back(c);
        }
    }
    int max_data_seeds = 6;
    for (size_t i = 0; i < ranked.size() && static_cast<int>(i) < max_data_seeds; ++i) {
        int c = ranked[i].second;
        if (std::find(seed_codes.begin(), seed_codes.end(), c) == seed_codes.end()) {
            seed_codes.push_back(c);
        }
    }
    if (seed_codes.empty()) return empty;

    MotifModel best;
    double best_obj = -1e30;

    // Require motif to beat BOTH coding internal decoys AND GC-matched shifted intergenic decoys!
    // Also require positional spacer localization (entropy below near-uniform) so ubiquitous repeats fail.
    double max_sp_ent = std::log(static_cast<double>(n_pos_win));
    for (int sc : seed_codes) {
        std::vector<std::array<double, 4>> init_pwm(width);
        for (int j = 0; j < width; ++j) {
            int tb = (sc >> (2 * (width - 1 - j))) & 3;
            for (int b = 0; b < 4; ++b) {
                init_pwm[j][b] = (b == tb) ? 0.70 : (0.30 * bg[b] / std::max(1.0 - bg[tb], 0.05));
            }
            double s = init_pwm[j][0] + init_pwm[j][1] + init_pwm[j][2] + init_pwm[j][3];
            for (int b = 0; b < 4; ++b) init_pwm[j][b] /= s;
        }
        MotifModel cand = run_em_from_seed(pos_sites, width, min_off, max_off, bg, init_pwm);

        double pos_sum = 0.0;
        for (const auto& st : pos_sites) pos_sum += cand.score(*st.first, st.second);
        double pos_mean = pos_sum / static_cast<double>(pos_sites.size());

        double dec_mean = 0.0;
        if (!decoy_sites.empty()) {
            double dec_sum = 0.0;
            for (const auto& st : decoy_sites) dec_sum += cand.score(*st.first, st.second);
            dec_mean = dec_sum / static_cast<double>(decoy_sites.size());
        }

        double ig_mean = dec_mean;
        if (!ig_decoy_sites.empty()) {
            double ig_sum = 0.0;
            for (const auto& st : ig_decoy_sites) ig_sum += cand.score(*st.first, st.second);
            ig_mean = ig_sum / static_cast<double>(ig_decoy_sites.size());
        }

        // Information content relative to empirical local bg (nats)
        double ic = 0.0;
        for (int j = 0; j < width; ++j) {
            for (int b = 0; b < 4; ++b) {
                ic += cand.pwm[j][b] * safe_log(cand.pwm[j][b] / cand.bg[b]);
            }
        }
        // Spacer localization (KL divergence from uniform spacer distribution)
        double sp_ent = 0.0;
        for (int k = 0; k < n_pos_win; ++k) {
            double pk = std::exp(cand.spacer_logp[k]);
            sp_ent -= pk * cand.spacer_logp[k];
        }
        double sp_kl = max_sp_ent - sp_ent;

        double obj = std::min(pos_mean - dec_mean, pos_mean - ig_mean);
        if (cand.pi >= min_pi && ic >= 1.8 && sp_kl >= 0.08 && pos_mean > 0.0 && obj > best_obj) {
            best_obj = obj;
            best = cand;
            best.mean_llr = obj;
        }
    }

    if (!best.active || best_obj < min_llr_gain) {
        return empty;
    }

    return best;
}

} // namespace cl
