#include "trainer.hpp"

#include "dp.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

namespace cl {

namespace {

inline double safe_log(double x) {
    return std::log(x > 1e-12 ? x : 1e-12);
}

void add_track_counts(TrackModel& tm, const uint8_t* seq, int pos, int max_ord) {
    uint8_t b = seq[pos];
    if (b >= 4) return;
    tm.c0[b] += 1.0;
    int ctx = 0;
    int limit = std::min(max_ord, pos);
    for (int k = 1; k <= limit; ++k) {
        uint8_t prev = seq[pos - k];
        if (prev >= 4) break;
        ctx |= (static_cast<int>(prev) << (2 * (k - 1)));
        switch (k) {
            case 1: tm.c1[ctx][b] += 1.0; break;
            case 2: tm.c2[ctx][b] += 1.0; break;
            case 3: tm.c3[ctx][b] += 1.0; break;
            case 4: tm.c4[ctx][b] += 1.0; break;
            case 5: tm.c5[ctx][b] += 1.0; break;
            default: break;
        }
    }
}

void fit_coding_and_structure(
    const Genome& genome,
    GeneModel& model,
    const std::vector<GenePred>& genes,
    bool fit_structure,
    int max_ord,
    bool is_bootstrap_pass
) {
    // Check strand polarity guard on initial seed (only when still in seed state).
    // Ensure we have genes; otherwise leave model as universal seed.
    if (genes.empty()) return;

    int n_ctg = static_cast<int>(genome.contigs.size());
    std::vector<std::vector<uint8_t>> covered(n_ctg);
    for (int i = 0; i < n_ctg; ++i) {
        covered[i].assign(genome.contigs[i].length(), 0);
    }

    for (int p = 0; p < 3; ++p) model.code[p].clear();
    model.nc.clear();

    double start_counts[64] = {};
    double stop_counts[64] = {};
    double n_complete = 0.0;
    double n_stops_obs = 0.0;
    double total_coding_bp = 0.0;
    std::vector<double> log_lens;
    log_lens.reserve(genes.size());

    // Weight longer / higher-confidence genes safely (standard equal per-base weighting).
    for (const auto& g : genes) {
        const auto& ctg = genome.contigs[g.contig_idx];
        const auto& seq = ctg.strand_seq(g.strand);
        int L = static_cast<int>(ctg.length());

        // Mark covered forward bases for intergenic mask
        int fl = std::max(0, g.left - 1);
        int fr = std::min(L - 1, g.right - 1);
        for (int i = fl; i <= fr; ++i) covered[g.contig_idx][i] = 1;

        if (g.open_3p) continue;

        int c_start = g.partial_5p ? g.s_pos : (g.s_pos + 3);
        int c_end_excl = g.e_pos - 2; // exclude terminal stop codon
        if (c_start < c_end_excl) {
            int f = g.s_pos % 3;
            const uint8_t* ptr = seq.data();
            for (int pos = c_start; pos < c_end_excl; ++pos) {
                int cpos = (pos - f) % 3;
                if (cpos < 0) cpos += 3;
                add_track_counts(model.code[cpos], ptr, pos, max_ord);
                total_coding_bp += 1.0;
            }
        }

        if (!g.partial_5p && g.start_codon >= 0 && model.allowed_start[g.start_codon]) {
            start_counts[g.start_codon] += 1.0;
            n_complete += 1.0;
            log_lens.push_back(std::log(static_cast<double>(g.right - g.left + 1)));
        }
        if (g.stop_codon >= 0 && model.stops.is_stop[g.stop_codon]) {
            stop_counts[g.stop_codon] += 1.0;
            n_stops_obs += 1.0;
        }
    }

    if (total_coding_bp < 300.0) return;

    // Dynamically cap Markov order by available sequence to avoid overfitting tiny genomes/phages.
    int eff_ord = max_ord;
    if (total_coding_bp < 10000.0) eff_ord = std::min(eff_ord, 0);
    else if (total_coding_bp < 50000.0) eff_ord = std::min(eff_ord, 2);
    else if (total_coding_bp < 120000.0) eff_ord = std::min(eff_ord, 4);
    model.eff_max_order = eff_ord;

    // Collect strand-symmetric non-coding counts from uncovered intergenic bases.
    double intergenic_bp = 0.0;
    for (int i = 0; i < n_ctg; ++i) {
        const auto& ctg = genome.contigs[i];
        int L = static_cast<int>(ctg.length());
        const uint8_t* s_fwd = ctg.seq.data();
        const uint8_t* s_rc = ctg.rc.data();
        for (int pos = 0; pos < L; ++pos) {
            if (!covered[i][pos]) {
                add_track_counts(model.nc, s_fwd, pos, max_ord);
                add_track_counts(model.nc, s_rc, L - 1 - pos, max_ord);
                intergenic_bp += 1.0;
            }
        }
    }

    // Prevent model.nc from memorizing real genes that were missed in an earlier pass!
    // On bootstrap pass (immediately after universal GC-frame seed), keep nc at order 1.
    // On small/compact genomes with scarce intergenic DNA (< 12 kb), keep nc at order 0 or 1.
    if (is_bootstrap_pass) {
        model.eff_nc_order = (intergenic_bp < 4000.0) ? 0 : 1;
    } else if (intergenic_bp < 6000.0) {
        model.eff_nc_order = 0;
    } else if (intergenic_bp < 20000.0) {
        model.eff_nc_order = std::min(eff_ord, 1);
    } else if (intergenic_bp < 80000.0) {
        model.eff_nc_order = std::min(eff_ord, 2);
    } else {
        model.eff_nc_order = std::min(eff_ord, 3);
    }

    double alphas_code[6] = {1.0, 2.0, 4.0, 8.0, 12.0, 16.0};
    double alphas_nc[6] = {2.0, 3.0, 6.0, 10.0, 16.0, 24.0};

    // Slightly stronger shrinkage on small genomes to prevent overfitting sparse hexamers.
    if (genome.acgt_bp < 80000) {
        double scale = (genome.acgt_bp < 15000) ? 2.5 : 1.5;
        for (int k = 1; k < 6; ++k) {
            alphas_code[k] *= scale;
            alphas_nc[k] *= scale;
        }
    }

    // When intergenic sequence is scarce (tiny phage or ultra-compact genome), shrink nc toward
    // i.i.d. genome 0th-order base frequencies (NOT coding-dominated whole-genome hexamers!).
    if (intergenic_bp < 6000.0) {
        double scale_nc = 1.0 + 4.0 * (6000.0 - intergenic_bp) / 6000.0;
        for (int k = 1; k < 6; ++k) alphas_nc[k] *= scale_nc;
        model.nc.finalize(model.bg0, alphas_nc);
    } else {
        model.nc.finalize(model.bg0, alphas_nc);
    }

    // On tiny genomes (< 15 kb coding), strongly shrink empirical positional base freqs toward
    // the universal GC-dependent positional prior so a handful of genes cannot overfit!
    TrackModel univ_prior_code[3];
    bool use_univ_shrink = (total_coding_bp < 12000.0);
    if (use_univ_shrink) {
        GeneModel tmp;
        tmp.init_universal_seed(genome, model.stops);
        for (int p = 0; p < 3; ++p) univ_prior_code[p] = tmp.code[p];
    }
    double univ_bw = use_univ_shrink ? (8000.0 / (8000.0 + total_coding_bp)) : 0.0;
    for (int p = 0; p < 3; ++p) {
        double pos_prior[4];
        double s = 0.0;
        for (int b = 0; b < 4; ++b) {
            pos_prior[b] = model.code[p].c0[b] + 2.0 * model.bg0[b];
            s += pos_prior[b];
        }
        for (int b = 0; b < 4; ++b) pos_prior[b] /= s;
        model.code[p].finalize(pos_prior, alphas_code, use_univ_shrink ? &univ_prior_code[p] : nullptr, univ_bw, (p == 2) ? &model.stops : nullptr);
    }
    model.is_seed = false;

    // Update start codon probabilities with mild shrinkage toward GC-informed prior.
    double gc = model.gc;
    double p_atg = std::max(0.55, 0.90 - 0.55 * std::max(0.0, gc - 0.35));
    double p_gtg = std::min(0.35, 0.05 + 0.55 * std::max(0.0, gc - 0.35));
    double p_ttg = std::max(0.04, 1.0 - p_atg - p_gtg);
    double sp = p_atg + p_gtg + p_ttg;
    double prior_start[64] = {};
    prior_start[CODON_ATG] = p_atg / sp;
    prior_start[CODON_GTG] = p_gtg / sp;
    prior_start[CODON_TTG] = p_ttg / sp;

    double pseudo_start = 10.0;
    double denom_s = n_complete + pseudo_start;
    for (int c = 0; c < 64; ++c) {
        if (model.allowed_start[c]) {
            model.start_prob[c] = (start_counts[c] + pseudo_start * prior_start[c]) / denom_s;
        } else {
            model.start_prob[c] = 0.0;
        }
    }

    model.compute_codon_tables();

    // Update stop codon log-odds empirically.
    int n_valid_stops = 0;
    for (int c = 0; c < 64; ++c) {
        if (model.stops.is_stop[c]) n_valid_stops++;
    }
    if (n_valid_stops > 0 && n_stops_obs >= 5.0) {
        double pseudo_st = 30.0;
        for (int c = 0; c < 64; ++c) {
            if (model.stops.is_stop[c]) {
                double pst = (stop_counts[c] + pseudo_st / n_valid_stops) / (n_stops_obs + pseudo_st);
                double pn = std::max(model.nc_codon_prob[c], 1e-4);
                model.stop_llr[c] = std::clamp(safe_log(pst / pn), -4.0, 6.0);
            }
        }
    }

    // Center start_vs_code and stop_llr means so a neutral ATG...TAA ORF pays the full init_penalty.
    model.mean_start_vs_code = 0.0;
    double stop_sum = 0.0;
    double stop_w = 0.0;
    for (int c = 0; c < 64; ++c) {
        if (model.allowed_start[c]) {
            model.mean_start_vs_code += model.start_prob[c] * model.start_vs_code[c];
        }
        if (model.stops.is_stop[c]) {
            double w = (n_stops_obs >= 5.0) ? (stop_counts[c] + 1.0) : 1.0;
            stop_sum += w * model.stop_llr[c];
            stop_w += w;
        }
    }
    model.mean_stop_llr = stop_w > 0.0 ? (stop_sum / stop_w) : 0.0;

    if (!fit_structure) return;

    // Fit gene initiation penalty from empirical HMM transition probability:
    // p_init = n_genes / (n_genes + intergenic_bp), bounded below -4.2 so short junk ORFs cannot fire freely.
    double p_init = static_cast<double>(genes.size()) / (static_cast<double>(genes.size()) + std::max(500.0, intergenic_bp));
    model.init_penalty = std::clamp(safe_log(p_init), -7.5, -4.2);

    // Slightly gentler length prior so genuine short prokaryotic/phage genes (90-240 bp) are not suppressed.
    if (log_lens.size() >= 25) {
        double mean = 0.0;
        for (double v : log_lens) mean += v;
        mean /= static_cast<double>(log_lens.size());
        double var = 0.0;
        for (double v : log_lens) {
            double d = v - mean;
            var += d * d;
        }
        var /= static_cast<double>(log_lens.size());
        model.len_log_mean = std::clamp(mean, 5.4, 7.2);
        model.len_log_std = std::clamp(std::sqrt(var), 0.55, 1.30);
        model.use_len_prior = true;
        model.len_prior_weight = (genome.acgt_bp < 80000) ? 0.18 : 0.28;
    }

    // Fit orientation-specific gap/overlap log-odds relative to smoothed baseline.
    double bin_cnt[3][NUM_GAP_BINS] = {};
    double orient_tot[3] = {};
    std::vector<std::vector<const GenePred*>> by_ctg(n_ctg);
    for (const auto& g : genes) by_ctg[g.contig_idx].push_back(&g);

    for (int ci = 0; ci < n_ctg; ++ci) {
        auto& lst = by_ctg[ci];
        std::sort(lst.begin(), lst.end(), [](const GenePred* a, const GenePred* b) {
            return a->right < b->right;
        });
        for (size_t i = 1; i < lst.size(); ++i) {
            const GenePred* a = lst[i - 1];
            const GenePred* b = lst[i];
            int orient = (a->strand == b->strand) ? ORIENT_CODIR : ((a->strand == 0 && b->strand == 1) ? ORIENT_CONV : ORIENT_DIV);
            int gap = b->left - a->right - 1;
            if (gap < -180) continue;
            int bin = gap_to_bin(gap);
            bin_cnt[orient][bin] += 1.0;
            orient_tot[orient] += 1.0;
        }
    }

    // Only replace default gap scores if we have adequate gene junctions.
    double total_junctions = orient_tot[0] + orient_tot[1] + orient_tot[2];
    if (total_junctions >= 40.0) {
        // Compute reference uniform-gap distribution (prior counts proportional to biological baseline).
        double prior_w = 24.0;
        double base_prob[3][NUM_GAP_BINS];
        for (int o = 0; o < 3; ++o) {
            double s = 0.0;
            for (int b = 0; b < NUM_GAP_BINS; ++b) {
                double w = 0.0;
                if (b <= 2) w = 0.002;       // <= -51
                else if (b == 3) w = 0.005;  // -50..-31
                else if (b == 4) w = 0.012;  // -30..-21
                else if (b == 5) w = 0.018;  // -20..-15
                else if (b == 6) w = 0.025;  // -14..-11
                else if (b == 7) w = 0.035;  // -10..-7
                else if (b == 8) w = 0.020;  // -6..-5
                else if (b == 9) w = (o == ORIENT_DIV ? 0.008 : 0.070); // -4
                else if (b == 10) w = 0.008; // -3..-2
                else if (b == 11) w = (o == ORIENT_CODIR ? 0.060 : 0.012); // -1
                else if (b == 12) w = 0.045; // 0
                else if (b <= 15) w = 0.075; // 1..18
                else if (b <= 18) w = 0.090; // 19..80
                else if (b <= 21) w = 0.075; // 81..260
                else w = 0.055;              // >260
                if (o == ORIENT_DIV && b <= 8) w *= 0.25;
                base_prob[o][b] = w;
                s += w;
            }
            for (int b = 0; b < NUM_GAP_BINS; ++b) base_prob[o][b] /= s;
        }

        // Convert smoothed bin counts into exact per-base probability densities log(P(gap = g) / ref_density)!
        // Dividing by bin width is essential so wide intergenic bins (e.g. 181..260 or >400) do not beat
        // tight operon junctions (-4, -1, 0, 1..5, 6..10).
        static constexpr double BIN_WIDTH[NUM_GAP_BINS] = {
            60.0, 40.0, 30.0, 20.0, 10.0, 6.0, 4.0, 4.0, 2.0, 1.0, 2.0, 1.0,
             1.0,  5.0,  5.0,  8.0, 12.0, 20.0, 30.0, 40.0, 60.0, 80.0, 140.0, 300.0
        };
        for (int o = 0; o < 3; ++o) {
            double dens[NUM_GAP_BINS];
            for (int b = 0; b < NUM_GAP_BINS; ++b) {
                double p_bin = (bin_cnt[o][b] + prior_w * base_prob[o][b]) / (orient_tot[o] + prior_w);
                dens[b] = p_bin / BIN_WIDTH[b];
            }
            // Reference density = max density across non-overlapping bins 12..23 (so normal gaps are <= 0.0).
            double ref_dens = 1e-12;
            for (int b = 12; b < NUM_GAP_BINS; ++b) {
                if (dens[b] > ref_dens) ref_dens = dens[b];
            }
            for (int b = 0; b < NUM_GAP_BINS; ++b) {
                double lodds = 0.95 * safe_log(dens[b] / ref_dens);
                // Enforce safe bounds: large overlaps stay penalized; long gaps floor smoothly at -3.8.
                if (b <= 2) lodds = std::min(lodds, -5.0);
                else if (b == 3) lodds = std::min(lodds, -3.5);
                else if (b == 4) lodds = std::min(lodds, -2.2);
                else if (b == 5) lodds = std::min(lodds, -1.5);
                if (b >= 12) lodds = std::max(lodds, -3.8);
                if (o == ORIENT_DIV && b <= 9) lodds = std::min(lodds, -1.8);
                model.gap_score[o][b] = std::clamp(lodds, -9.0, 2.2);
            }
        }
        // Center gap scores around bin 23? No, keep bin 23 slightly negative/neutral naturally.
    }
}

void fit_tis_model(const Genome& genome, GeneModel& model, const std::vector<GenePred>& genes, int pass) {
    if (genes.empty()) return;

    // Group genes by contig to know gap_to_prev and detect unambiguous 5'-most starts.
    int n_ctg = static_cast<int>(genome.contigs.size());
    std::vector<std::vector<const GenePred*>> by_ctg(n_ctg);
    for (const auto& g : genes) {
        if (!g.open_3p) by_ctg[g.contig_idx].push_back(&g);
    }

    std::vector<std::pair<const std::vector<uint8_t>*, int>> tier1_sites;
    std::vector<std::pair<const std::vector<uint8_t>*, int>> all_pos_sites;
    std::vector<std::pair<const std::vector<uint8_t>*, int>> leader_sites;
    std::vector<std::pair<const std::vector<uint8_t>*, int>> decoy_sites;

    for (int ci = 0; ci < n_ctg; ++ci) {
        auto& lst = by_ctg[ci];
        std::sort(lst.begin(), lst.end(), [](const GenePred* a, const GenePred* b) {
            return a->left < b->left;
        });
        const auto& ctg = genome.contigs[ci];
        for (size_t idx = 0; idx < lst.size(); ++idx) {
            const GenePred& g = *lst[idx];
            if (g.partial_5p || g.open_3p) continue;
            const auto& seq = ctg.strand_seq(g.strand);
            int span = g.right - g.left + 1;
            if (span < 90) continue;

            // Compute gap to immediate upstream gene on forward axis (approximate for leaderless screening).
            int gap_prev = 1000;
            if (g.strand == 0 && idx > 0) {
                gap_prev = g.left - lst[idx - 1]->right - 1;
            } else if (g.strand == 1 && idx + 1 < lst.size()) {
                gap_prev = lst[idx + 1]->left - g.right - 1;
            }

            // Check whether g.s_pos is the 5'-most allowed start codon in its stop-to-stop ORF (unambiguous!).
            bool is_5p_most = true;
            for (int p = g.s_pos - 3; p >= 0; p -= 3) {
                int c = get_codon(seq, static_cast<size_t>(p));
                if (model.stops.check(c)) break;
                if (c >= 0 && model.allowed_start[c]) {
                    is_5p_most = false;
                    // Upstream unchosen start is a great decoy on pass >= 1
                    if (pass >= 1 && p >= 25) decoy_sites.emplace_back(&seq, p);
                }
            }

            if (is_5p_most && span >= 120) {
                tier1_sites.emplace_back(&seq, g.s_pos);
            }
            if (span >= 120 && g.coding_llr >= 6.0) {
                all_pos_sites.emplace_back(&seq, g.s_pos);
                if (gap_prev >= 15) {
                    leader_sites.emplace_back(&seq, g.s_pos);
                }
            }

            // Collect internal decoy starts strictly inside the gene (skipping first 30 bp to avoid alt starts).
            int dec_end = std::min(g.e_pos - 30, g.s_pos + static_cast<int>(0.65 * span));
            for (int p = g.s_pos + 33; p + 2 < dec_end; p += 3) {
                int c = get_codon(seq, static_cast<size_t>(p));
                if (c >= 0 && model.allowed_start[c]) {
                    decoy_sites.emplace_back(&seq, p);
                }
            }
        }
    }

    // Deterministically thin decoy_sites and motif_pos if huge (keeps speed crisp on 5-10+ Mb genomes).
    if (decoy_sites.size() > 4000) {
        std::vector<std::pair<const std::vector<uint8_t>*, int>> thinned;
        thinned.reserve(4000);
        size_t n = decoy_sites.size();
        for (size_t i = 0; i < 4000; ++i) {
            thinned.push_back(decoy_sites[(i * n) / 4000]);
        }
        decoy_sites.swap(thinned);
    }

    // On pass 0 use ultra-clean unambiguous tier1 sites for motif discovery when plentiful;
    // on pass >= 1 use all high-confidence sites (which includes operon-internal SD starts!).
    std::vector<std::pair<const std::vector<uint8_t>*, int>> motif_pos_buf;
    const auto& motif_pos_raw = (pass == 0 && tier1_sites.size() >= 60) ? tier1_sites : (all_pos_sites.size() >= 25 ? all_pos_sites : tier1_sites);
    if (motif_pos_raw.size() > 1200) {
        motif_pos_buf.reserve(1200);
        size_t n = motif_pos_raw.size();
        for (size_t i = 0; i < 1200; ++i) motif_pos_buf.push_back(motif_pos_raw[(i * n) / 1200]);
    }
    const auto& motif_pos = motif_pos_buf.empty() ? motif_pos_raw : motif_pos_buf;
    const auto& ctx_pos = all_pos_sites.size() >= 20 ? all_pos_sites : tier1_sites;

    // Build GC-matched shifted intergenic decoy positions (shifted -35 bp upstream of motif_pos)
    // and leaderless shifted decoys (shifted -45 bp) so global AT/GC composition cannot hallucinate motifs.
    std::vector<std::pair<const std::vector<uint8_t>*, int>> ig_decoys_rbs;
    for (const auto& st : motif_pos) {
        if (st.second >= 65) ig_decoys_rbs.emplace_back(st.first, st.second - 35);
    }

    // 1. Discover primary variable-spacer RBS motif (SD or non-SD), allowing spacer down to 3 nt (-8).
    if (motif_pos.size() >= 25) {
        std::vector<std::string> rbs_seeds = {"AGGAGG", "GGAGGT", "AAGGAG", "GAGGAG", "TAAAAT"};
        MotifModel rbs = discover_motif_em(
            motif_pos, decoy_sites, ig_decoys_rbs, 6, -22, -8, model.nc.p0, rbs_seeds, 0.30, 0.10
        );
        model.rbs_motif = rbs;
    } else {
        model.rbs_motif.active = false;
    }

    // 2. Discover leaderless promoter motif (-10 bacterial Pribnow OR -26 archaeal TATA) on operon heads.
    if (leader_sites.size() >= 35) {
        // Focus on genes without a strong RBS hit (so we discover leaderless even in mixed genomes like Actinobacteria/Archaea).
        std::vector<std::pair<const std::vector<uint8_t>*, int>> lead_sub;
        if (model.rbs_motif.active) {
            for (const auto& st : leader_sites) {
                if (model.rbs_motif.posterior(*st.first, st.second) < 0.45) {
                    lead_sub.push_back(st);
                }
            }
        }
        bool used_sub = (model.rbs_motif.active && lead_sub.size() >= 60);
        if (!model.rbs_motif.active || used_sub) {
            const auto& lpos = used_sub ? lead_sub : leader_sites;
            std::vector<std::pair<const std::vector<uint8_t>*, int>> ig_decoys_l10;
            std::vector<std::pair<const std::vector<uint8_t>*, int>> ig_decoys_l26;
            for (const auto& st : lpos) {
                if (st.second >= 60) ig_decoys_l10.emplace_back(st.first, st.second - 30);
                if (st.second >= 90) ig_decoys_l26.emplace_back(st.first, st.second - 45);
            }
            MotifModel lead10 = discover_motif_em(
                lpos, decoy_sites, ig_decoys_l10, 6, -18, -8, model.nc.p0, {"TATAAT", "TAGAAT", "TAAAAT", "GATAAT"}, 0.45, 0.16
            );
            MotifModel lead26 = discover_motif_em(
                lpos, decoy_sites, ig_decoys_l26, 8, -37, -21, model.nc.p0, {"TTTATATA", "TTATATAA", "TTTAAATA", "TTAAAATA"}, 0.65, 0.22
            );
            // Avoid duplicating an RBS motif as a -10 leaderless motif unless it is distinct (or -26 TATA).
            if (lead26.active && (!lead10.active || lead26.mean_llr >= lead10.mean_llr)) {
                model.leaderless_motif = lead26;
            } else if (lead10.active && (!model.rbs_motif.active || lead10.mean_llr > model.rbs_motif.mean_llr + 0.1)) {
                double g_sum = 0.0;
                for (int j = 0; j < lead10.width; ++j) g_sum += lead10.pwm[j][2];
                double g_frac = g_sum / lead10.width;
                if (g_frac < 0.40) {
                    model.leaderless_motif = lead10;
                } else {
                    model.leaderless_motif.active = false;
                }
            } else {
                model.leaderless_motif.active = false;
            }
        } else {
            model.leaderless_motif.active = false;
        }
    } else {
        model.leaderless_motif.active = false;
    }

    // 3. Calibrate canonical 16S anti-SD hybridization prior weight from data discrimination.
    if (ctx_pos.size() < 40) {
        // Small genome / phage: retain anti-SD prior unless clearly refuted.
        double sd_pos = 0.0, sd_dec = 0.0;
        for (const auto& st : ctx_pos) sd_pos += model.score_canonical_sd(*st.first, st.second);
        double pos_m = ctx_pos.empty() ? 0.0 : sd_pos / ctx_pos.size();
        for (const auto& st : decoy_sites) sd_dec += model.score_canonical_sd(*st.first, st.second);
        double dec_m = decoy_sites.empty() ? 0.0 : sd_dec / decoy_sites.size();
        if (ctx_pos.size() < 15) {
            model.sd_prior_weight = 0.65;
        } else {
            model.sd_prior_weight = (pos_m - dec_m > 0.10) ? 0.65 : 0.20;
        }
    } else if (!decoy_sites.empty()) {
        double sd_pos = 0.0, sd_dec = 0.0;
        for (const auto& st : ctx_pos) sd_pos += model.score_canonical_sd(*st.first, st.second);
        for (const auto& st : decoy_sites) sd_dec += model.score_canonical_sd(*st.first, st.second);
        double delta = (sd_pos / ctx_pos.size()) - (sd_dec / decoy_sites.size());
        if (model.rbs_motif.active && model.rbs_motif.mean_llr >= 0.65) {
            model.sd_prior_weight = (delta > 0.20) ? 0.15 : 0.0;
        } else {
            model.sd_prior_weight = (delta > 0.18) ? std::clamp(0.65 * delta, 0.15, 0.65) : 0.0;
        }
    } else {
        model.sd_prior_weight = 0.25;
    }

    // 4. Fit non-RBS upstream positional PWM ([-20..-4]) and start-adjacent context PWM ([-3..-1], [+3..+8]).
    if (ctx_pos.size() >= 25) {
        double up_cnt[17][4] = {};
        double up_tot[17] = {};
        double adj_up[3][4] = {};
        double adj_up_tot[3] = {};
        double adj_dn[12][4] = {};
        double adj_dn_tot[12] = {};

        for (const auto& st : ctx_pos) {
            const auto& s = *st.first;
            int slen = static_cast<int>(s.size());
            int sp = st.second;
            double w_no_rbs = model.rbs_motif.active ? (1.0 - 0.8 * model.rbs_motif.posterior(s, sp)) : 1.0;

            for (int j = 0; j < 17; ++j) {
                int p = sp - 20 + j;
                if (p >= 0 && p < slen && s[p] < 4) {
                    up_cnt[j][s[p]] += w_no_rbs;
                    up_tot[j] += w_no_rbs;
                }
            }
            for (int j = 0; j < 3; ++j) {
                int p = sp - 3 + j;
                if (p >= 0 && p < slen && s[p] < 4) {
                    adj_up[j][s[p]] += 1.0;
                    adj_up_tot[j] += 1.0;
                }
            }
            for (int j = 0; j < 12; ++j) {
                int p = sp + 3 + j;
                if (p >= 0 && p < slen && s[p] < 4) {
                    adj_dn[j][s[p]] += 1.0;
                    adj_dn_tot[j] += 1.0;
                }
            }
        }

        double pseudo_up = 20.0;
        // Use window-averaged upstream base freq as background so pure AT/GC skew cancels out!
        double up_bg[4] = {0.0, 0.0, 0.0, 0.0};
        double up_bg_tot = 0.0;
        for (int j = 0; j < 17; ++j) {
            for (int b = 0; b < 4; ++b) up_bg[b] += up_cnt[j][b];
            up_bg_tot += up_tot[j];
        }
        for (int b = 0; b < 4; ++b) {
            up_bg[b] = (up_bg[b] + 20.0 * model.nc.p0[b]) / (up_bg_tot + 20.0);
        }
        for (int j = 0; j < 17; ++j) {
            for (int b = 0; b < 4; ++b) {
                double p = (up_cnt[j][b] + pseudo_up * up_bg[b]) / (up_tot[j] + pseudo_up);
                model.no_rbs_up_lodds[j][b] = std::clamp(safe_log(p / std::max(up_bg[b], 0.02)), -1.5, 1.5);
            }
        }
        model.has_no_rbs_up_pwm = true;
        model.no_rbs_up_weight = model.rbs_motif.active ? 0.30 : 0.60;

        double pseudo_ctx = 16.0;
        for (int j = 0; j < 3; ++j) {
            for (int b = 0; b < 4; ++b) {
                double p = (adj_up[j][b] + pseudo_ctx * up_bg[b]) / (adj_up_tot[j] + pseudo_ctx);
                model.ctx_up_lodds[j][b] = std::clamp(safe_log(p / std::max(up_bg[b], 0.02)), -1.5, 1.5);
            }
        }
        for (int j = 0; j < 12; ++j) {
            int cpos = j % 3;
            for (int b = 0; b < 4; ++b) {
                double bg = std::max(model.code[cpos].p0[b], 0.02);
                double p = (adj_dn[j][b] + pseudo_ctx * bg) / (adj_dn_tot[j] + pseudo_ctx);
                model.ctx_dn_lodds[j][b] = std::clamp(safe_log(p / bg), -1.5, 1.5);
            }
        }
        model.has_context_pwm = true;
        model.ctx_weight = 0.60;
    } else {
        model.has_no_rbs_up_pwm = false;
        model.has_context_pwm = false;
    }

    // 5. Estimate mean true TIS score for fair 5'-partial edge competition.
    if (!ctx_pos.empty()) {
        double sum_tis = 0.0;
        for (const auto& st : ctx_pos) {
            int sc = get_codon(*st.first, static_cast<size_t>(st.second));
            if (sc >= 0 && model.allowed_start[sc]) {
                sum_tis += model.score_tis(*st.first, st.second, sc, 20, true);
            }
        }
        model.mean_true_tis = std::clamp(sum_tis / static_cast<double>(ctx_pos.size()), model.mean_start_vs_code, model.mean_start_vs_code + 4.0);
    }
}

} // namespace

GeneModel train_quick_model(const Genome& genome, const StopSet& stops, int threads) {
    GeneModel model;
    model.init_universal_seed(genome, stops);
    if (genome.total_bp < 120) return model;

    // Pass 1: universal GC-frame / RNY seed DP.
    auto g0 = decode_genome(genome, model, threads, true, 0);
    fit_coding_and_structure(genome, model, g0, true, 5, true);
    if (model.is_seed) return model;

    // Pass 2: refine coding/nc/structure once.
    auto g1 = decode_genome(genome, model, threads, true, 5);
    fit_coding_and_structure(genome, model, g1, true, 5, false);
    return model;
}

GeneModel train_full_model(const Genome& genome, const StopSet& stops, int threads) {
    GeneModel model;
    model.init_universal_seed(genome, stops);
    if (genome.total_bp < 120) return model;

    // Stage 2: universal GC-frame / RNY seed DP (order 0).
    auto g0 = decode_genome(genome, model, threads, true, 0);
    fit_coding_and_structure(genome, model, g0, true, 5, true);
    if (model.is_seed) return model;

    // Stage 3a: refine coding model + discover initial RBS/leaderless motifs from unambiguous starts.
    auto g1 = decode_genome(genome, model, threads, true, 5);
    fit_coding_and_structure(genome, model, g1, true, 5, false);
    fit_tis_model(genome, model, g1, 0);

    // Stage 3b: decode with TIS model and do a second joint coding + TIS refinement.
    auto g2 = decode_genome(genome, model, threads, true, 5);
    fit_coding_and_structure(genome, model, g2, true, 5, false);
    fit_tis_model(genome, model, g2, 1);

    // Stage 3c: one final coding/start stabilization pass for large genomes (>= 50 kb).
    if (genome.acgt_bp >= 50000) {
        auto g3 = decode_genome(genome, model, threads, true, 5);
        fit_coding_and_structure(genome, model, g3, true, 5, false);
        fit_tis_model(genome, model, g3, 2);
    }

    return model;
}

} // namespace cl
