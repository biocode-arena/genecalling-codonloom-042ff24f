#include "genetic_code.hpp"

#include "dp.hpp"
#include "trainer.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace cl {

namespace {

double compute_coding_density(const Genome& genome, const std::vector<GenePred>& genes) {
    if (genome.acgt_bp == 0) return 0.0;
    std::vector<std::vector<std::pair<int, int>>> by_ctg(genome.contigs.size());
    for (const auto& g : genes) {
        if (g.open_3p) continue;
        by_ctg[g.contig_idx].emplace_back(g.left, g.right);
    }
    uint64_t cov = 0;
    for (auto& ivs : by_ctg) {
        if (ivs.empty()) continue;
        std::sort(ivs.begin(), ivs.end());
        int edge = 0;
        for (const auto& iv : ivs) {
            if (iv.second > edge) {
                cov += static_cast<uint64_t>(iv.second - std::max(iv.first, edge + 1) + 1);
                edge = iv.second;
            }
        }
    }
    return static_cast<double>(cov) / static_cast<double>(genome.acgt_bp);
}

struct CandEval {
    CodeEvalStats stats;
    GeneModel model;
    std::vector<GenePred> genes;
};

CandEval evaluate_recoded_table(
    const Genome& genome,
    const GeneModel& model11,
    const std::vector<ContigPrefix>& prefs11,
    double density11,
    int table_id,
    int recoded_codon,
    int threads
) {
    CandEval out;
    CodeEvalStats& st = out.stats;
    st.table_id = table_id;

    // Fit a quick model under the candidate recoded table.
    StopSet ss = StopSet::from_table(table_id);
    out.model = train_quick_model(genome, ss, threads);
    out.genes = decode_genome(genome, out.model, threads, false, 5);
    const auto& genes_c = out.genes;
    st.n_genes = static_cast<int>(genes_c.size());
    st.coding_density = compute_coding_density(genome, genes_c);
    st.density_gain = st.coding_density - density11;

    uint64_t total_len = 0;
    int n_complete = 0;
    int n_events = 0;
    int n_seg_tested = 0;
    int n_seg_coding = 0;
    double total_llr = 0.0;

    for (const auto& g : genes_c) {
        int span = g.right - g.left + 1;
        total_len += static_cast<uint64_t>(span);
        if (!g.partial_5p) n_complete++;

        const auto& ctg = genome.contigs[g.contig_idx];
        const auto& seq = ctg.strand_seq(g.strand);
        const auto& pref = prefs11[g.contig_idx];
        int frame = g.s_pos % 3;

        // Locate all internal in-frame occurrences of recoded_codon inside [s_pos+3, e_pos-3]
        std::vector<int> cuts;
        for (int pos = g.s_pos + 3; pos + 2 <= g.e_pos - 3; pos += 3) {
            if (get_codon(seq, static_cast<size_t>(pos)) == recoded_codon) {
                cuts.push_back(pos);
            }
        }
        if (cuts.empty()) continue;
        st.n_genes_with_recoded++;
        st.n_internal_recoded += static_cast<int>(cuts.size());

        // Evaluate H1 (continuous single gene reading through recoded_codon) vs
        // H0 (recoded_codon is a real stop, so each downstream segment is either noncoding or a new gene).
        for (size_t ci = 0; ci < cuts.size(); ++ci) {
            int cut_pos = cuts[ci];
            int seg_start = cut_pos + 3;
            int seg_end_excl = (ci + 1 < cuts.size()) ? cuts[ci + 1] : (g.e_pos - 2);
            int seg_len = seg_end_excl - seg_start;
            if (seg_len < 3) continue;

            double seg_coding_llr = pref.range(g.strand, frame, seg_start, seg_end_excl);
            if (seg_len >= 45) {
                n_seg_tested++;
                if (seg_coding_llr > 0.0) n_seg_coding++;
            }

            double best_h0 = 0.0;
            for (int sp = seg_start; sp + 2 < seg_end_excl; sp += 3) {
                int sc = get_codon(seq, static_cast<size_t>(sp));
                if (sc >= 0 && model11.allowed_start[sc]) {
                    int remaining = (g.e_pos - sp + 1);
                    if (remaining < 90) break;
                    double h0_cand = pref.range(g.strand, frame, sp, seg_end_excl)
                        + (model11.score_tis(seq, sp, sc, 0, true) - model11.mean_start_vs_code)
                        + model11.init_penalty;
                    if (h0_cand > best_h0) best_h0 = h0_cand;
                }
            }
            total_llr += (seg_coding_llr - best_h0);
            n_events++;
        }
    }

    st.mean_gene_len = st.n_genes > 0 ? static_cast<double>(total_len) / static_cast<double>(st.n_genes) : 0.0;
    st.llr_gain = total_llr;
    st.mean_llr_per_event = n_events > 0 ? total_llr / static_cast<double>(n_events) : 0.0;
    st.frac_downstream_coding = n_seg_tested > 0 ? static_cast<double>(n_seg_coding) / static_cast<double>(n_seg_tested) : 0.0;
    (void)n_complete;
    return out;
}

} // namespace

int select_genetic_code(const Genome& genome, int threads, CodeEvalStats* debug_stats) {
    if (genome.acgt_bp < 6000) {
        if (debug_stats) {
            debug_stats[0].table_id = 11;
            debug_stats[1].table_id = 4;
            debug_stats[2].table_id = 15;
        }
        return 11;
    }

    StopSet ss11 = StopSet::from_table(11);
    GeneModel model11 = train_quick_model(genome, ss11, threads);
    auto genes11 = decode_genome(genome, model11, threads, false, 5);
    double density11 = compute_coding_density(genome, genes11);

    std::vector<ContigPrefix> prefs11(genome.contigs.size());
    for (size_t i = 0; i < genome.contigs.size(); ++i) {
        prefs11[i].build(genome.contigs[i], model11, 5);
    }

    CodeEvalStats s11;
    s11.table_id = 11;
    s11.coding_density = density11;
    s11.n_genes = static_cast<int>(genes11.size());
    uint64_t len11 = 0;
    for (const auto& g : genes11) len11 += static_cast<uint64_t>(g.right - g.left + 1);
    s11.mean_gene_len = s11.n_genes > 0 ? static_cast<double>(len11) / static_cast<double>(s11.n_genes) : 0.0;

    CandEval e4 = evaluate_recoded_table(genome, model11, prefs11, density11, 4, CODON_TGA, threads);
    CandEval e15 = evaluate_recoded_table(genome, model11, prefs11, density11, 15, CODON_TAG, threads);
    const CodeEvalStats& s4 = e4.stats;
    const CodeEvalStats& s15 = e15.stats;

    if (debug_stats) {
        debug_stats[0] = s11;
        debug_stats[1] = s4;
        debug_stats[2] = s15;
    }

    // Path 1 (normal, density11 >= 0.60): clean uncontaminated H1-vs-H0 test under model11.
    // Path 2 (collapsed Table 11, density11 < 0.60): validate Table c using table-agnostic
    //   universal GC-frame/RNY coding score PLUS frame-0 dominance under model_c (excluding c).
    auto eval_collapsed_rescue = [&](const CandEval& ev, int table_id, int recoded_codon) -> bool {
        const auto& st = ev.stats;
        if (density11 >= 0.60) return false;
        if (st.n_genes < 15 || st.n_internal_recoded < 15) return false;
        if (st.coding_density < 0.62 || st.density_gain < 0.20) return false;
        double frac_genes = static_cast<double>(st.n_genes_with_recoded) / static_cast<double>(st.n_genes);
        if (frac_genes < 0.30) return false;
        if (s11.n_genes >= 10 && st.mean_gene_len < 1.45 * s11.mean_gene_len) return false;

        StopSet ss_c = StopSet::from_table(table_id);
        GeneModel seed_m;
        seed_m.init_universal_seed(genome, ss_c);

        std::vector<ContigPrefix> seed_prefs(genome.contigs.size());
        std::vector<ContigPrefix> mc_prefs(genome.contigs.size());
        for (size_t i = 0; i < genome.contigs.size(); ++i) {
            seed_prefs[i].build(genome.contigs[i], seed_m, 0);
            mc_prefs[i].build(genome.contigs[i], ev.model, 1);
        }

        double total_gene_seed = 0.0;
        uint64_t total_gene_bp = 0;
        int n_seg_tested = 0;
        int n_seg_pos = 0;
        int n_seg_frame0_win = 0;
        double seg_seed_sum = 0.0;
        int n_seg_len = 0;

        for (const auto& g : ev.genes) {
            const auto& seq = genome.contigs[g.contig_idx].strand_seq(g.strand);
            const auto& spref = seed_prefs[g.contig_idx];
            const auto& cpref = mc_prefs[g.contig_idx];
            int frame = g.s_pos % 3;
            int c_start = g.partial_5p ? g.s_pos : (g.s_pos + 3);
            int c_end = g.e_pos - 2;
            if (c_end <= c_start) continue;
            total_gene_seed += spref.range(g.strand, frame, c_start, c_end);
            total_gene_bp += static_cast<uint64_t>(c_end - c_start);

            std::vector<int> cuts;
            for (int pos = g.s_pos + 3; pos + 2 <= g.e_pos - 3; pos += 3) {
                if (get_codon(seq, static_cast<size_t>(pos)) == recoded_codon) {
                    cuts.push_back(pos);
                }
            }
            for (size_t ci = 0; ci < cuts.size(); ++ci) {
                int s0 = cuts[ci] + 3;
                int s1 = (ci + 1 < cuts.size()) ? cuts[ci + 1] : c_end;
                if (s1 - s0 >= 45) {
                    double llr = spref.range(g.strand, frame, s0, s1);
                    n_seg_tested++;
                    if (llr > 0.0) n_seg_pos++;
                    seg_seed_sum += llr;
                    n_seg_len += (s1 - s0);
                    double f0 = cpref.range(g.strand, frame, s0, s1);
                    double f1 = cpref.range(g.strand, (frame + 1) % 3, s0, s1);
                    double f2 = cpref.range(g.strand, (frame + 2) % 3, s0, s1);
                    if (f0 > 0.0 && f0 > f1 && f0 > f2) n_seg_frame0_win++;
                }
            }
        }
        if (total_gene_bp < 3000 || n_seg_tested < 10) return false;
        double gene_seed_per_bp = total_gene_seed / static_cast<double>(total_gene_bp);
        double seg_frac = static_cast<double>(n_seg_pos) / static_cast<double>(n_seg_tested);
        double f0_frac = static_cast<double>(n_seg_frame0_win) / static_cast<double>(n_seg_tested);
        double seg_seed_per_bp = seg_seed_sum / static_cast<double>(std::max(1, n_seg_len));
        // Strong universal seed rescue OR extreme density rescue backed by frame-0 codon dominance.
        if (gene_seed_per_bp > 0.015 && seg_seed_per_bp > 0.005 && seg_frac >= 0.58) return true;
        if (st.coding_density >= 0.70 && st.density_gain >= 0.30 && frac_genes >= 0.50
            && gene_seed_per_bp > 0.0 && f0_frac >= 0.75) {
            return true;
        }
        return false;
    };

    auto qualifies = [&](const CandEval& ev, int table_id, int recoded_codon) -> bool {
        if (eval_collapsed_rescue(ev, table_id, recoded_codon)) return true;
        const auto& st = ev.stats;
        if (st.n_genes == 0 || st.n_internal_recoded < 5) return false;
        double frac_genes = static_cast<double>(st.n_genes_with_recoded) / static_cast<double>(st.n_genes);
        bool is_small = genome.acgt_bp < 40000;
        double min_llr = is_small ? 40.0 : std::max(60.0, 0.0005 * static_cast<double>(genome.acgt_bp));
        double min_density_gain = is_small ? 0.05 : 0.03;
        double min_frac_genes = is_small ? 0.15 : 0.10;
        double min_mean_llr = is_small ? 2.5 : 1.5;
        double min_seg_coding = is_small ? 0.70 : 0.65;
        return st.llr_gain >= min_llr
            && st.density_gain >= min_density_gain
            && frac_genes >= min_frac_genes
            && st.mean_llr_per_event >= min_mean_llr
            && st.frac_downstream_coding >= min_seg_coding;
    };

    bool q4 = qualifies(e4, 4, CODON_TGA);
    bool q15 = qualifies(e15, 15, CODON_TAG);
    if (q4 && !q15) return 4;
    if (q15 && !q4) return 15;
    if (q4 && q15) {
        if (density11 < 0.60) {
            return (s4.coding_density >= s15.coding_density) ? 4 : 15;
        }
        return (s4.llr_gain >= s15.llr_gain) ? 4 : 15;
    }
    return 11;
}

} // namespace cl
