#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace cl {

// Base encoding: A=0, C=1, G=2, T=3, N/other=4
inline uint8_t encode_base(char ch) {
    switch (ch) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': case 'U': case 'u': return 3;
        default: return 4;
    }
}

inline uint8_t comp_base(uint8_t b) {
    return b < 4 ? static_cast<uint8_t>(3 - b) : static_cast<uint8_t>(4);
}

inline char decode_base(uint8_t b) {
    static constexpr char tbl[5] = {'A', 'C', 'G', 'T', 'N'};
    return b < 5 ? tbl[b] : 'N';
}

// Encode 3-base codon at seq[pos..pos+2]; returns -1 if any base is N.
inline int get_codon(const std::vector<uint8_t>& s, size_t pos) {
    uint8_t b0 = s[pos];
    uint8_t b1 = s[pos + 1];
    uint8_t b2 = s[pos + 2];
    if ((b0 | b1 | b2) >= 4) return -1;
    return (static_cast<int>(b0) << 4) | (static_cast<int>(b1) << 2) | static_cast<int>(b2);
}

// Codon constants (A=0, C=1, G=2, T=3)
constexpr int CODON_ATG = 14;
constexpr int CODON_GTG = 46;
constexpr int CODON_TTG = 62;
constexpr int CODON_ATA = 12;
constexpr int CODON_ATT = 15;
constexpr int CODON_ATC = 13;
constexpr int CODON_CTG = 30;
constexpr int CODON_TAA = 48;
constexpr int CODON_TAG = 50;
constexpr int CODON_TGA = 56;

struct StopSet {
    int table_id = 11;
    bool is_stop[64] = {};

    static StopSet from_table(int table_id) {
        StopSet ss;
        ss.table_id = table_id;
        ss.is_stop[CODON_TAA] = true;
        if (table_id == 11 || table_id == 1) {
            ss.is_stop[CODON_TAG] = true;
            ss.is_stop[CODON_TGA] = true;
        } else if (table_id == 4 || table_id == 25) {
            ss.is_stop[CODON_TAG] = true;
        } else if (table_id == 15 || table_id == 16) {
            ss.is_stop[CODON_TGA] = true;
        } else {
            ss.is_stop[CODON_TAG] = true;
            ss.is_stop[CODON_TGA] = true;
        }
        return ss;
    }

    inline bool check(int codon) const {
        return codon >= 0 && codon < 64 && is_stop[codon];
    }
};

struct Contig {
    std::string id;
    std::vector<uint8_t> seq;
    std::vector<uint8_t> rc;

    size_t length() const { return seq.size(); }
    const std::vector<uint8_t>& strand_seq(int strand) const {
        return strand == 0 ? seq : rc;
    }
};

struct Genome {
    std::vector<Contig> contigs;
    uint64_t total_bp = 0;
    uint64_t acgt_bp = 0;
    uint64_t gc_bp = 0;
    double base_freq[4] = {0.25, 0.25, 0.25, 0.25};
    double gc = 0.5;
};

Genome read_fasta(const std::string& path);

struct GenePred {
    int contig_idx = 0;
    int left = 1;       // 1-based inclusive on forward strand
    int right = 1;      // 1-based inclusive on forward strand
    int strand = 0;     // 0 = '+', 1 = '-'
    int s_pos = 0;      // 0-based start codon first base in strand_seq
    int e_pos = 0;      // 0-based stop codon last base in strand_seq
    bool partial_5p = false;
    bool open_3p = false;
    double score = 0.0;
    double coding_llr = 0.0;
    double tis_score = 0.0;
    int start_codon = -1;
    int stop_codon = -1;
};

} // namespace cl
