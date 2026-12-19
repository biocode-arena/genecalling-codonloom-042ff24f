#include "dp.hpp"
#include "fasta.hpp"
#include "genetic_code.hpp"
#include "models.hpp"
#include "trainer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: codonloom <genome.fna> <out.gff3> [threads] [--table <id>] [--debug]\n";
        return 1;
    }

    std::string fasta_path = argv[1];
    std::string out_path = argv[2];
    int threads = 1;
    int forced_table = 0;
    bool debug = false;

    if (argc >= 4) {
        std::string a3 = argv[3];
        if (a3 == "--debug") {
            debug = true;
        } else if (a3 == "--table" && argc >= 5) {
            forced_table = std::atoi(argv[4]);
        } else {
            threads = std::max(1, std::atoi(argv[3]));
        }
    }
    for (int i = 4; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--debug") {
            debug = true;
        } else if (a == "--table" && i + 1 < argc) {
            forced_table = std::atoi(argv[++i]);
        }
    }

    try {
        cl::Genome genome = cl::read_fasta(fasta_path);

        cl::CodeEvalStats cstats[3];
        int table_id = forced_table > 0
            ? forced_table
            : cl::select_genetic_code(genome, threads, debug ? cstats : nullptr);

        if (debug && forced_table == 0) {
            std::cerr << "[CodonLoom] contigs=" << genome.contigs.size()
                      << " total_bp=" << genome.total_bp
                      << " gc=" << std::fixed << std::setprecision(4) << genome.gc
                      << " selected_table=" << table_id << "\n";
            for (int k = 0; k < 3; ++k) {
                const auto& cs = cstats[k];
                std::cerr << "  table " << cs.table_id
                          << ": n_genes=" << cs.n_genes
                          << " density=" << cs.coding_density
                          << " d_gain=" << cs.density_gain
                          << " mean_len=" << cs.mean_gene_len
                          << " w_rec=" << cs.n_genes_with_recoded
                          << " int_rec=" << cs.n_internal_recoded
                          << " llr_gain=" << cs.llr_gain
                          << " mean_llr=" << cs.mean_llr_per_event
                          << " seg_cod=" << cs.frac_downstream_coding << "\n";
            }
        }

        cl::StopSet stops = cl::StopSet::from_table(table_id);
        cl::GeneModel model = cl::train_full_model(genome, stops, threads);
        auto preds = cl::decode_genome(genome, model, threads, false, 5);

        if (debug) {
            std::cerr << "  model: is_seed=" << model.is_seed
                      << " init_pen=" << model.init_penalty
                      << " sd_w=" << model.sd_prior_weight
                      << " rbs_act=" << model.rbs_motif.active
                      << " rbs_pi=" << model.rbs_motif.pi
                      << " rbs_llr=" << model.rbs_motif.mean_llr
                      << " lead_act=" << model.leaderless_motif.active
                      << " lead_min=" << model.leaderless_motif.min_off
                      << " lead_pi=" << model.leaderless_motif.pi
                      << " lead_llr=" << model.leaderless_motif.mean_llr
                      << " mean_tis=" << model.mean_true_tis
                      << " p_atg=" << model.start_prob[cl::CODON_ATG]
                      << " p_gtg=" << model.start_prob[cl::CODON_GTG]
                      << " p_ttg=" << model.start_prob[cl::CODON_TTG]
                      << " n_preds=" << preds.size() << "\n";
            if (model.rbs_motif.active) {
                std::string cons;
                static constexpr char ACGT[5] = "ACGT";
                for (int j = 0; j < model.rbs_motif.width; ++j) {
                    int best_b = 0;
                    for (int b = 1; b < 4; ++b) {
                        if (model.rbs_motif.pwm[j][b] > model.rbs_motif.pwm[j][best_b]) best_b = b;
                    }
                    cons.push_back(ACGT[best_b]);
                }
                std::cerr << "  rbs_cons=" << cons << "\n";
            }
            if (model.leaderless_motif.active) {
                std::string cons;
                static constexpr char ACGT[5] = "ACGT";
                for (int j = 0; j < model.leaderless_motif.width; ++j) {
                    int best_b = 0;
                    for (int b = 1; b < 4; ++b) {
                        if (model.leaderless_motif.pwm[j][b] > model.leaderless_motif.pwm[j][best_b]) best_b = b;
                    }
                    cons.push_back(ACGT[best_b]);
                }
                std::cerr << "  lead_cons=" << cons << "\n";
            }
        }

        // Deterministic sort: input contig order, left, right, strand.
        std::sort(preds.begin(), preds.end(), [](const cl::GenePred& a, const cl::GenePred& b) {
            if (a.contig_idx != b.contig_idx) return a.contig_idx < b.contig_idx;
            if (a.left != b.left) return a.left < b.left;
            if (a.right != b.right) return a.right < b.right;
            return a.strand < b.strand;
        });

        std::ofstream out(out_path, std::ios::binary);
        if (!out) {
            std::cerr << "Failed to open output GFF3: " << out_path << "\n";
            return 1;
        }
        out << "##gff-version 3\n";
        out << std::fixed << std::setprecision(2);
        for (size_t i = 0; i < preds.size(); ++i) {
            const auto& g = preds[i];
            const std::string& cid = genome.contigs[g.contig_idx].id;
            char strand_ch = g.strand == 0 ? '+' : '-';
            // Partial flag matching Prodigal convention (10 = 5' partial, 00 = complete)
            const char* partial = g.partial_5p ? "10" : "00";
            out << cid << "\tCodonLoom\tCDS\t"
                << g.left << '\t' << g.right << '\t'
                << g.score << '\t' << strand_ch << "\t0\t"
                << "ID=" << (i + 1) << ";partial=" << partial
                << ";transl_table=" << table_id << '\n';
        }
        if (!out) {
            std::cerr << "Failed while writing output GFF3: " << out_path << "\n";
            return 1;
        }
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }

    return 0;
}
