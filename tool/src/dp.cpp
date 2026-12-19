#include "dp.hpp"

#include <algorithm>
#include <cmath>
#include <future>
#include <limits>
#include <thread>

namespace cl {

namespace {

constexpr int MAX_GAP_BIN_DIST = 401;
constexpr int MAX_OV_CODIR = 180;
constexpr int MAX_OV_CONV = 180;
constexpr int MAX_OV_DIV = 90;
constexpr double NEG_INF = -1e30;

struct StartCand {
    int s_pos = 0;         // 0-based start codon first base in strand_seq
    int fl = 0;            // 0-based forward left coordinate
    int start_codon = -1;
    bool partial_5p = false;
    double base_score = 0.0;     // coding_llr + start/tis (no leaderless) + stop_llr + init_penalty + len_prior
    double coding_llr = 0.0;
    double tis_no_lead = 0.0;
    double leader_bonus = 0.0;
};

struct EndEvent {
    int strand = 0;    // 0='+', 1='-'
    int frame = 0;     // frame in strand_seq
    int fr = 0;        // 0-based forward right coordinate inclusive
    int fl_ref = 0;    // tie-break key (forward left of first candidate)
    int e_pos = 0;     // 0-based stop codon last base in strand_seq (for '+': fr; for '-': L-1-fl)
    int stop_codon = -1;
    bool open_3p = false;
    int cand_begin = 0;
    int cand_count = 0;
};

inline int get_orient(int prev_strand, int cur_strand) {
    if (prev_strand == cur_strand) return ORIENT_CODIR;
    return (prev_strand == 0 && cur_strand == 1) ? ORIENT_CONV : ORIENT_DIV;
}

} // namespace

void ContigPrefix::build(const Contig& contig, const GeneModel& model, int max_order) {
    len = static_cast<int>(contig.length());
    for (int st = 0; st < 2; ++st) {
        const auto& seq = contig.strand_seq(st);
        const uint8_t* ptr = seq.data();
        for (int f = 0; f < 3; ++f) {
            p[st][f].resize(len + 1);
            double acc = 0.0;
            p[st][f][0] = 0.0;
            for (int i = 0; i < len; ++i) {
                int cpos = (i - f) % 3;
                if (cpos < 0) cpos += 3;
                acc += model.coding_llr_base(ptr, i, cpos, max_order);
                p[st][f][i + 1] = acc;
            }
        }
    }
}

ContigDPResult decode_contig(
    const Contig& contig,
    int contig_idx,
    const GeneModel& model,
    bool keep_open_3p,
    int max_order
) {
    ContigDPResult res;
    int L = static_cast<int>(contig.length());
    if (L < std::min(30, static_cast<int>(model.min_partial_len))) {
        return res;
    }

    int eff_order = model.is_seed ? 0 : std::min(max_order, model.eff_max_order);
    ContigPrefix pref;
    pref.build(contig, model, eff_order);

    int min_gene_len = static_cast<int>(model.min_gene_len);
    int min_part_len = static_cast<int>(model.min_partial_len);

    std::vector<EndEvent> events;
    events.reserve(static_cast<size_t>(L / 18) + 32);
    std::vector<StartCand> all_cands;
    all_cands.reserve(static_cast<size_t>(L / 9) + 64);

    // Precompute N-run prefix sums so we can reject candidate ORFs spanning scaffold assembly gaps (>= 10 Ns).
    std::vector<int> n_pref(L + 1, 0);
    for (int i = 0; i < L; ++i) n_pref[i + 1] = n_pref[i] + (contig.seq[i] >= 4 ? 1 : 0);
    auto too_many_n = [&](int st, int s_pos, int e_pos) -> bool {
        int fl = (st == 0) ? s_pos : (L - 1 - e_pos);
        int fr = (st == 0) ? e_pos : (L - 1 - s_pos);
        int n_cnt = n_pref[fr + 1] - n_pref[fl];
        return n_cnt > 0 && n_cnt * 5 > (fr - fl + 1);
    };
    auto is_scaffold_gap = [&](const std::vector<uint8_t>& seq, int pos) -> bool {
        int p = pos;
        while (p < pos + 3 && p < L && seq[p] < 4) ++p;
        int run = 0;
        for (int k = 0; k < 10 && p + k < L; ++k) {
            if (seq[p + k] >= 4) run++;
            else break;
        }
        return run >= 10;
    };

    auto make_cand = [&](int st, int f, int s_pos, int e_pos, int stop_codon, bool partial_5p, bool open_3p) -> StartCand {
        const auto& seq = contig.strand_seq(st);
        StartCand c;
        c.s_pos = s_pos;
        c.partial_5p = partial_5p;
        c.fl = (st == 0) ? s_pos : (L - 1 - e_pos);
        int span = e_pos - s_pos + 1;

        int code_end = open_3p ? (e_pos + 1) : (e_pos - 2);
        double c_llr = pref.range(st, f, s_pos, code_end);
        // Prevent 5th-order context at s_pos+3, s_pos+4 from leaking upstream UTR bases on complete genes.
        if (!partial_5p && eff_order >= 4 && s_pos + 4 < code_end) {
            const uint8_t* ptr = seq.data();
            int nc_ord = std::min(eff_order, model.eff_nc_order);
            for (int k = 3; k <= 4; ++k) {
                int p = s_pos + k;
                if (p < code_end) {
                    int cpos = k % 3;
                    c_llr -= model.coding_llr_base_split(ptr, p, cpos, eff_order, nc_ord);
                    c_llr += model.coding_llr_base_split(ptr, p, cpos, k, std::min(k, nc_ord));
                }
            }
        }
        c.coding_llr = c_llr;

        double stop_sc = open_3p ? 0.0 : (model.score_stop_codon(stop_codon) - model.mean_stop_llr);
        double init_sc = model.init_penalty + (partial_5p ? model.edge_5p_bonus : 0.0);
        double len_sc = (partial_5p || open_3p) ? 0.0 : model.score_length_prior(span);

        if (partial_5p) {
            c.start_codon = -1;
            c.tis_no_lead = model.mean_true_tis - model.mean_start_vs_code;
            c.leader_bonus = 0.0;
        } else {
            c.start_codon = get_codon(seq, static_cast<size_t>(s_pos));
            c.tis_no_lead = model.score_tis(seq, s_pos, c.start_codon, 0, true) - model.mean_start_vs_code;
            if (model.leaderless_motif.active) {
                c.leader_bonus = model.leaderless_weight * model.leaderless_motif.score(seq, s_pos);
            }
        }
        c.base_score = c_llr + c.tis_no_lead + stop_sc + init_sc + len_sc;
        return c;
    };

    // Strand 0 ('+'): each stop codon is one EndEvent with all in-frame upstream starts.
    {
        const auto& seq = contig.seq;
        for (int f = 0; f < 3; ++f) {
            int prev_stop_end = -1;
            std::vector<int> starts;
            for (int pos = f; pos + 2 < L; pos += 3) {
                int codon = get_codon(seq, static_cast<size_t>(pos));
                if (codon < 0 && is_scaffold_gap(seq, pos)) {
                    starts.clear();
                    prev_stop_end = pos + 2;
                    continue;
                }
                if (model.stops.check(codon)) {
                    int e_pos = pos + 2;
                    int cb = static_cast<int>(all_cands.size());
                    if (prev_stop_end == -1 && e_pos - f + 1 >= min_part_len && !too_many_n(0, f, e_pos)) {
                        all_cands.push_back(make_cand(0, f, f, e_pos, codon, true, false));
                    }
                    for (int sp : starts) {
                        if (e_pos - sp + 1 >= min_gene_len && !too_many_n(0, sp, e_pos)) {
                            all_cands.push_back(make_cand(0, f, sp, e_pos, codon, false, false));
                        }
                    }
                    int cc = static_cast<int>(all_cands.size()) - cb;
                    if (cc > 0) {
                        EndEvent ev;
                        ev.strand = 0; ev.frame = f; ev.fr = e_pos; ev.e_pos = e_pos;
                        ev.stop_codon = codon; ev.open_3p = false;
                        ev.cand_begin = cb; ev.cand_count = cc;
                        ev.fl_ref = all_cands[cb].fl;
                        events.push_back(ev);
                    }
                    starts.clear();
                    prev_stop_end = e_pos;
                } else if (codon >= 0 && model.allowed_start[codon]) {
                    starts.push_back(pos);
                }
            }
            // Open 3' end on '+' strand
            int last_end = L - 1 - ((L - 1 - f) % 3);
            if (last_end >= prev_stop_end + 3 && last_end >= L - 3 && last_end - f + 1 >= min_part_len) {
                int cb = static_cast<int>(all_cands.size());
                if (prev_stop_end == -1 && last_end - f + 1 >= min_part_len && !too_many_n(0, f, last_end)) {
                    all_cands.push_back(make_cand(0, f, f, last_end, -1, true, true));
                }
                for (int sp : starts) {
                    if (last_end - sp + 1 >= min_part_len && !too_many_n(0, sp, last_end)) {
                        all_cands.push_back(make_cand(0, f, sp, last_end, -1, false, true));
                    }
                }
                int cc = static_cast<int>(all_cands.size()) - cb;
                if (cc > 0) {
                    EndEvent ev;
                    ev.strand = 0; ev.frame = f; ev.fr = last_end; ev.e_pos = last_end;
                    ev.stop_codon = -1; ev.open_3p = true;
                    ev.cand_begin = cb; ev.cand_count = cc;
                    ev.fl_ref = all_cands[cb].fl;
                    events.push_back(ev);
                }
            }
        }
    }

    // Strand 1 ('-'): work in rc; each candidate start (and partial_5p edge) has a distinct fr = L-1-rs.
    {
        const auto& rc = contig.rc;
        for (int f = 0; f < 3; ++f) {
            int prev_stop_end = -1;
            std::vector<int> starts;
            for (int pos = f; pos + 2 < L; pos += 3) {
                int codon = get_codon(rc, static_cast<size_t>(pos));
                if (codon < 0 && is_scaffold_gap(rc, pos)) {
                    starts.clear();
                    prev_stop_end = pos + 2;
                    continue;
                }
                if (model.stops.check(codon)) {
                    int e_pos = pos + 2;
                    if (prev_stop_end == -1 && e_pos - f + 1 >= min_part_len && !too_many_n(1, f, e_pos)) {
                        int cb = static_cast<int>(all_cands.size());
                        all_cands.push_back(make_cand(1, f, f, e_pos, codon, true, false));
                        EndEvent ev;
                        ev.strand = 1; ev.frame = f; ev.fr = L - 1 - f; ev.e_pos = e_pos;
                        ev.stop_codon = codon; ev.open_3p = false;
                        ev.cand_begin = cb; ev.cand_count = 1;
                        ev.fl_ref = all_cands[cb].fl;
                        events.push_back(ev);
                    }
                    for (int sp : starts) {
                        if (e_pos - sp + 1 >= min_gene_len && !too_many_n(1, sp, e_pos)) {
                            int cb = static_cast<int>(all_cands.size());
                            all_cands.push_back(make_cand(1, f, sp, e_pos, codon, false, false));
                            EndEvent ev;
                            ev.strand = 1; ev.frame = f; ev.fr = L - 1 - sp; ev.e_pos = e_pos;
                            ev.stop_codon = codon; ev.open_3p = false;
                            ev.cand_begin = cb; ev.cand_count = 1;
                            ev.fl_ref = all_cands[cb].fl;
                            events.push_back(ev);
                        }
                    }
                    starts.clear();
                    prev_stop_end = e_pos;
                } else if (codon >= 0 && model.allowed_start[codon]) {
                    starts.push_back(pos);
                }
            }
            // Open 3' end on '-' strand (stop lies off left edge of forward contig)
            int last_end = L - 1 - ((L - 1 - f) % 3);
            if (last_end >= prev_stop_end + 3 && last_end >= L - 3 && last_end - f + 1 >= min_part_len) {
                if (prev_stop_end == -1 && last_end - f + 1 >= min_part_len && !too_many_n(1, f, last_end)) {
                    int cb = static_cast<int>(all_cands.size());
                    all_cands.push_back(make_cand(1, f, f, last_end, -1, true, true));
                    EndEvent ev;
                    ev.strand = 1; ev.frame = f; ev.fr = L - 1 - f; ev.e_pos = last_end;
                    ev.stop_codon = -1; ev.open_3p = true;
                    ev.cand_begin = cb; ev.cand_count = 1;
                    ev.fl_ref = all_cands[cb].fl;
                    events.push_back(ev);
                }
                for (int sp : starts) {
                    if (last_end - sp + 1 >= min_part_len && !too_many_n(1, sp, last_end)) {
                        int cb = static_cast<int>(all_cands.size());
                        all_cands.push_back(make_cand(1, f, sp, last_end, -1, false, true));
                        EndEvent ev;
                        ev.strand = 1; ev.frame = f; ev.fr = L - 1 - sp; ev.e_pos = last_end;
                        ev.stop_codon = -1; ev.open_3p = true;
                        ev.cand_begin = cb; ev.cand_count = 1;
                        ev.fl_ref = all_cands[cb].fl;
                        events.push_back(ev);
                    }
                }
            }
        }
    }

    if (events.empty()) return res;

    // Deterministic event ordering by forward right end fr, then strand, then fl_ref, then frame.
    std::sort(events.begin(), events.end(), [](const EndEvent& a, const EndEvent& b) {
        if (a.fr != b.fr) return a.fr < b.fr;
        if (a.strand != b.strand) return a.strand < b.strand;
        if (a.fl_ref != b.fl_ref) return a.fl_ref < b.fl_ref;
        return a.frame < b.frame;
    });

    int M = static_cast<int>(events.size());
    std::vector<int> fr_list(M);
    for (int i = 0; i < M; ++i) fr_list[i] = events[i].fr;

    std::vector<double> dp(M, NEG_INF);
    std::vector<int> prev_ev(M, -1);
    std::vector<int> chosen_cand(M, -1);
    std::vector<int> chosen_fl(M, 0);

    // Prefix max DP tables for far-away (gap > 400) predecessors, per strand.
    std::vector<double> pref_dp[2];
    std::vector<int> pref_arg[2];
    pref_dp[0].assign(M, NEG_INF);
    pref_dp[1].assign(M, NEG_INF);
    pref_arg[0].assign(M, -1);
    pref_arg[1].assign(M, -1);

    int best_overall_idx = -1;
    double best_overall_score = 0.0;

    for (int i = 0; i < M; ++i) {
        const EndEvent& ev = events[i];
        int cur_st = ev.strand;
        int cur_fr = ev.fr;
        int cur_frame = ev.frame;

        double best_sc = NEG_INF;
        int best_p = -1;
        int best_c = -1;
        int best_fl = 0;

        for (int ci = 0; ci < ev.cand_count; ++ci) {
            const StartCand& c = all_cands[ev.cand_begin + ci];
            int fl = c.fl;
            int cur_len = cur_fr - fl + 1;

            // Option 0: start of contig (no previous gene)
            double sc_no_prev = c.base_score + c.leader_bonus;
            if (sc_no_prev > best_sc) {
                best_sc = sc_no_prev;
                best_p = -1;
                best_c = ci;
                best_fl = fl;
            }

            // Option 1: far predecessor (gap > 400 -> fr_prev < fl - MAX_GAP_BIN_DIST)
            int far_limit = fl - MAX_GAP_BIN_DIST;
            int k_far = static_cast<int>(std::upper_bound(fr_list.begin(), fr_list.begin() + i, far_limit) - fr_list.begin()) - 1;
            if (k_far >= 0) {
                for (int pst = 0; pst < 2; ++pst) {
                    if (pref_dp[pst][k_far] <= NEG_INF * 0.5) continue;
                    int orient = get_orient(pst, cur_st);
                    double sc = pref_dp[pst][k_far] + model.score_gap(orient, MAX_GAP_BIN_DIST + 10) + c.base_score + c.leader_bonus;
                    if (sc > best_sc) {
                        best_sc = sc;
                        best_p = pref_arg[pst][k_far];
                        best_c = ci;
                        best_fl = fl;
                    }
                }
            }

            // Option 2: near and overlapping predecessors in [fl - MAX_GAP_BIN_DIST, min(cur_fr - 1, fl + 180 - 1)]
            int max_ov_any = 180;
            int hi_coord = std::min(cur_fr - 1, fl + max_ov_any - 1);
            int k_hi = static_cast<int>(std::upper_bound(fr_list.begin(), fr_list.begin() + i, hi_coord) - fr_list.begin()) - 1;
            for (int j = k_far + 1; j <= k_hi; ++j) {
                if (dp[j] <= NEG_INF * 0.5) continue;
                const EndEvent& pv = events[j];
                int p_fr = pv.fr;
                int p_fl = chosen_fl[j];
                int gap = fl - p_fr - 1;
                int orient = get_orient(pv.strand, cur_st);

                double ov_adj = 0.0;
                if (gap < 0) {
                    int ov = -gap;
                    int max_ov = (orient == ORIENT_CODIR) ? MAX_OV_CODIR : (orient == ORIENT_CONV ? MAX_OV_CONV : MAX_OV_DIV);
                    if (ov > max_ov) continue;
                    if (p_fl >= fl) continue; // disallow enclosing / same-left genes
                    int p_len = p_fr - p_fl + 1;
                    if (ov * 2 >= std::min(p_len, cur_len)) continue;
                    if (pv.strand == cur_st && pv.frame == cur_frame) continue; // same-strand same-frame cannot overlap past stop

                    // Anti-double-counting of overlapping bases' positive coding LLR.
                    int ov_l_fwd = fl;
                    int ov_r_excl_fwd = p_fr + 1;
                    double ov_a = (pv.strand == 0)
                        ? pref.range(0, pv.frame, ov_l_fwd, ov_r_excl_fwd)
                        : pref.range(1, pv.frame, L - ov_r_excl_fwd, L - ov_l_fwd);
                    double ov_b = (cur_st == 0)
                        ? pref.range(0, cur_frame, ov_l_fwd, ov_r_excl_fwd)
                        : pref.range(1, cur_frame, L - ov_r_excl_fwd, L - ov_l_fwd);
                    double dc = 0.5 * (ov_a + ov_b);
                    if (dc > 0.0) {
                        ov_adj = -model.ov_double_count_factor * dc;
                    }
                }

                double lead = (gap >= 12) ? c.leader_bonus : 0.0;
                double sc = dp[j] + model.score_gap(orient, gap) + ov_adj + c.base_score + lead;
                if (sc > best_sc) {
                    best_sc = sc;
                    best_p = j;
                    best_c = ci;
                    best_fl = fl;
                }
            }
        }

        dp[i] = best_sc;
        prev_ev[i] = best_p;
        chosen_cand[i] = best_c;
        chosen_fl[i] = best_fl;

        for (int pst = 0; pst < 2; ++pst) {
            if (i > 0) {
                pref_dp[pst][i] = pref_dp[pst][i - 1];
                pref_arg[pst][i] = pref_arg[pst][i - 1];
            }
            if (pst == cur_st && dp[i] > pref_dp[pst][i]) {
                pref_dp[pst][i] = dp[i];
                pref_arg[pst][i] = i;
            }
        }

        if (dp[i] > best_overall_score) {
            best_overall_score = dp[i];
            best_overall_idx = i;
        }
    }

    res.total_score = best_overall_score;
    int cur = best_overall_idx;
    while (cur >= 0) {
        const EndEvent& ev = events[cur];
        const StartCand& c = all_cands[ev.cand_begin + chosen_cand[cur]];
        if (keep_open_3p || !ev.open_3p) {
            GenePred g;
            g.contig_idx = contig_idx;
            g.left = c.fl + 1;
            g.right = ev.fr + 1;
            g.strand = ev.strand;
            g.s_pos = c.s_pos;
            g.e_pos = ev.e_pos;
            g.partial_5p = c.partial_5p;
            g.open_3p = ev.open_3p;
            g.score = c.base_score + c.leader_bonus;
            g.coding_llr = c.coding_llr;
            g.tis_score = c.tis_no_lead + c.leader_bonus;
            g.start_codon = c.start_codon;
            g.stop_codon = ev.stop_codon;
            res.genes.push_back(g);
        }
        cur = prev_ev[cur];
    }

    std::sort(res.genes.begin(), res.genes.end(), [](const GenePred& a, const GenePred& b) {
        if (a.left != b.left) return a.left < b.left;
        if (a.right != b.right) return a.right < b.right;
        return a.strand < b.strand;
    });

    return res;
}

std::vector<GenePred> decode_genome(
    const Genome& genome,
    const GeneModel& model,
    int threads,
    bool keep_open_3p,
    int max_order
) {
    int n_ctg = static_cast<int>(genome.contigs.size());
    if (n_ctg == 0) return {};

    int use_threads = std::max(1, std::min(threads, n_ctg));
    std::vector<ContigDPResult> results(n_ctg);

    if (use_threads == 1) {
        for (int i = 0; i < n_ctg; ++i) {
            results[i] = decode_contig(genome.contigs[i], i, model, keep_open_3p, max_order);
        }
    } else {
        // Deterministic static partitioning by contig index (no shared mutable state).
        std::vector<std::thread> pool;
        pool.reserve(use_threads);
        for (int t = 0; t < use_threads; ++t) {
            pool.emplace_back([&, t]() {
                for (int i = t; i < n_ctg; i += use_threads) {
                    results[i] = decode_contig(genome.contigs[i], i, model, keep_open_3p, max_order);
                }
            });
        }
        for (auto& th : pool) th.join();
    }

    std::vector<GenePred> all;
    size_t total = 0;
    for (const auto& r : results) total += r.genes.size();
    all.reserve(total);
    for (auto& r : results) {
        for (auto& g : r.genes) all.push_back(g);
    }
    return all;
}

} // namespace cl
