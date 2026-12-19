#include "fasta.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <stdexcept>

namespace cl {

Genome read_fasta(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Failed to open input FASTA: " + path);
    }

    Genome genome;
    std::string line;
    Contig* cur = nullptr;
    uint64_t counts[4] = {0, 0, 0, 0};

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) continue;
        if (line[0] == '>') {
            size_t start = 1;
            while (start < line.size() && std::isspace(static_cast<unsigned char>(line[start]))) {
                ++start;
            }
            size_t end = start;
            while (end < line.size() && !std::isspace(static_cast<unsigned char>(line[end]))) {
                ++end;
            }
            Contig c;
            c.id = line.substr(start, end - start);
            genome.contigs.push_back(std::move(c));
            cur = &genome.contigs.back();
        } else if (cur != nullptr) {
            for (char ch : line) {
                if (std::isspace(static_cast<unsigned char>(ch))) continue;
                uint8_t b = encode_base(ch);
                cur->seq.push_back(b);
                if (b < 4) counts[b]++;
            }
        }
    }

    for (auto& c : genome.contigs) {
        size_t n = c.seq.size();
        c.rc.resize(n);
        for (size_t i = 0; i < n; ++i) {
            c.rc[i] = comp_base(c.seq[n - 1 - i]);
        }
        genome.total_bp += n;
    }

    genome.acgt_bp = counts[0] + counts[1] + counts[2] + counts[3];
    genome.gc_bp = counts[1] + counts[2];
    if (genome.acgt_bp > 0) {
        // Strand-symmetric base frequencies (A=T, C=G)
        double at = static_cast<double>(counts[0] + counts[3]) / static_cast<double>(genome.acgt_bp);
        double gc = static_cast<double>(counts[1] + counts[2]) / static_cast<double>(genome.acgt_bp);
        genome.gc = gc;
        genome.base_freq[0] = std::max(0.01, 0.5 * at);
        genome.base_freq[3] = std::max(0.01, 0.5 * at);
        genome.base_freq[1] = std::max(0.01, 0.5 * gc);
        genome.base_freq[2] = std::max(0.01, 0.5 * gc);
        double s = genome.base_freq[0] + genome.base_freq[1] + genome.base_freq[2] + genome.base_freq[3];
        for (int b = 0; b < 4; ++b) genome.base_freq[b] /= s;
    }
    return genome;
}

} // namespace cl
