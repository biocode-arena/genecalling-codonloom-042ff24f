# CodonLoom

## Algorithm

CodonLoom is an original, unsupervised, *ab initio* prokaryotic and bacteriophage protein-coding gene finder written in C++17 using only the C++ standard library. It predicts CDS coordinates (including the terminal stop codon) directly from the input DNA FASTA without pretrained weights, embedded model arrays, or externally fitted parameters.

### Core stages
1. **Sequence preprocessing (`src/fasta.cpp`)**: Reads multi-FASTA DNA sequences (case-insensitive, CRLF-safe, IUPAC non-ACGT bases encoded as `N`), constructs reverse-complement tracks, and computes strand-symmetric genome base composition and GC fraction.
2. **Automatic genetic-code selection (`src/genetic_code.cpp`)**: Evaluates NCBI stop-codon sets `{TAA, TAG, TGA}` (Table 11/1), `{TAA, TAG}` (Table 4/25, `TGA` sense), and `{TAA, TGA}` (Table 15/16, `TAG` sense) for inputs with at least 6,000 ACGT bp (smaller inputs default to Table 11).
   - When Table 11 achieves coding density `>= 0.60` (computed over `acgt_bp`), each alternative table is tested via a clean `H1` vs `H0` log-likelihood-ratio comparison scored strictly under the uncontaminated Table 11 model across downstream segments past internal candidate recoded codons, requiring concordant LLR gain, density gain, fraction of affected genes, and fraction of coding downstream segments.
   - When Table 11 collapses (`density11 < 0.60`) due to high stop-codon recoding frequency (as seen in some recoded phages and bacteria), a fallback rescue verifies Table 4 or Table 15 using the table-agnostic universal GC-frame/RNY seed model together with order-1 stop-mask-free frame-0 coding dominance.
3. **Universal seed initialization (`src/models.cpp`)**: Builds a GC-dependent positional nucleotide prior (`pos 1`: elevated purine/G with moderate GC slope; `pos 2`: low G with flattest GC slope; `pos 3`: symmetric wobble with steepest GC slope) compared against strand-symmetric genome base frequencies, avoiding antisense strand flips across low-, medium-, and high-GC genomes.
4. **Iterative unsupervised coding and structure training (`src/trainer.cpp`)**:
   - Learns frame-specific 5th-order (hexamer/dicodon) hierarchical Dirichlet-smoothed Markov models `code[0..2]` over internal coding bases (excluding start and stop codons), dynamically capping effective order by available coding length (`0` below 10 kb coding, `2` below 50 kb, `4` below 120 kb, `5` otherwise), with sense-codon renormalization at codon position 3 for orders `>= 2` and exact `-log(1 - P_stop)` stop-avoidance normalization for orders `< 2`.
   - Learns a strand-symmetric non-coding background Markov model `nc` over uncovered intergenic bases, keeping `eff_nc_order` low (`0` or `1` on bootstrap and small/compact genomes, capped at `2` below 80 kb intergenic and `3` otherwise) so missed genes cannot be memorized as non-coding DNA.
   - Fits empirical start-codon (`ATG`, `GTG`, `TTG`) and stop-codon distributions (with Dirichlet shrinkage toward GC-informed priors; stronger stop shrinkage prevents rare stops such as `TAG` in small phages from being over-penalized).
   - Centers `start_vs_code` and `stop_llr` means so neutral short ORFs pay the full empirical HMM gene-initiation penalty (`log(n_genes / (n_genes + intergenic_bp))`, clamped to `[-7.5, -4.2]`).
   - Fits a gentle log-normal gene-length prior and orientation-specific (codirectional, convergent, divergent) gap/overlap density scores normalized by bin width (`log(P(gap in bin) / (ref_density * bin_width))`), avoiding spurious preference for wide intergenic holes while capturing tight `-4` and `-1` operon overlaps.
5. **Translation initiation site (TIS) modeling (`src/models.cpp`, `src/trainer.cpp`)**:
   - Selects unambiguous 5'-most training starts initially, then high-confidence complete starts, comparing candidate motifs against both internal/upstream decoy starts and GC-matched shifted intergenic windows (`-35`, `-30`, `-45` bp) so background AT/GC composition cannot hallucinate motifs.
   - Discovers a variable-spacer 6-mer RBS motif (`[-22, -8]`, capturing Shine-Dalgarno and non-SD motifs) via ZOOPS EM using the exact marginal LLR `log((1 - pi) + pi * exp(lse))`, seeded from canonical SD hexamers, an A-rich seed, and top locally enriched 6-mers.
   - Discovers a leaderless promoter motif on operon-head genes (`gap >= 15`): either bacterial `-10` Pribnow (`[-18, -8]`, width 6) or archaeal `-26` TATA box (`[-37, -21]`, width 8), applied only where `gap >= 12` or at contig start.
   - Adds a data-gated canonical 16S anti-SD hybridization score (strongest fallback on tiny genomes with `< 40` training starts), a non-RBS upstream positional profile (`[-20, -4]`), and a compact start-adjacent context profile (`[-3, -1]` and `[+3, +14]`).
6. **Overlap-aware Viterbi dynamic programming (`src/dp.cpp`)**:
   - Extracts candidate start, stop, 5'-partial contig-edge (`cds5p`), and 3'-open edge nodes in all six reading frames while breaking ORFs at scaffold assembly gaps (`>= 10` consecutive `N`s) and skipping ORFs with `> 20%` `N` bases.
   - Uses O(1) prefix-sum coding-LLR queries (with lower-order context at `s_pos+3` and `s_pos+4` to prevent upstream UTR leakage) and flat contiguous candidate storage.
   - Processes gene-end events deterministically sorted by `(right, strand, left_ref, frame)`, handling non-overlapping transitions via per-strand prefix maxima and overlapping transitions (up to 180 bp codirectional/convergent, 90 bp divergent, `< 50%` of shorter gene, same-frame same-strand forbidden) with overlap double-count adjustment.
   - Enforces `prev_left < cur_left` so duplicate `(contig, strand, stop)` calls cannot occur; omits 3'-open edge calls from final GFF3 emission. Multi-contig inputs parallelize deterministically across contigs with static striding.

## Workflow

- **Inputs**: `<genome.fna>` (multi-FASTA DNA), `<out.gff3>` (destination GFF3 path), `<threads>` (integer CPU thread count, defaults to 1 if omitted).
- **Build**: `genecaller/build.sh` compiles the six C++17 translation units under `genecaller/src/` into `genecaller/build/codonloom` with `-O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread` (adding `-static-libstdc++ -static-libgcc` when supported by the toolchain; verified statically linked against `libm`, `libpthread`, and `libc` only).
- **Execution**: `genecaller/run.sh` runs `genecaller/build/codonloom <genome.fna> <out.gff3> <threads>`.
- **Source files**:
  - `tool.json`: software name (`CodonLoom`), version (`0.1.0`), and CPU DNA execution profile.
  - `build.sh`: offline build script writing artifacts into `build/` inside the copied directory.
  - `run.sh`: executable inference entry point.
  - `src/fasta.hpp`, `src/fasta.cpp`: FASTA reader, base encoding, reverse complement, and GC statistics.
  - `src/models.hpp`, `src/models.cpp`: hierarchical Markov coding/non-coding models, stop-codon masking/avoidance, canonical anti-SD hybridization score, and ZOOPS EM motif discovery.
  - `src/dp.hpp`, `src/dp.cpp`: prefix-sum coding LLR, scaffold-gap handling, candidate extraction, overlap-aware Viterbi DP, and deterministic multi-contig threading.
  - `src/genetic_code.hpp`, `src/genetic_code.cpp`: automatic selection among Tables 11/1, 4/25, and 15/16 including collapsed-Table-11 rescue.
  - `src/trainer.hpp`, `src/trainer.cpp`: iterative unsupervised self-training of coding, length, gap/overlap, start/stop, and TIS motif models.
  - `src/main.cpp`: CLI parsing (including optional `--table` and `--debug` flags) and deterministic GFF3 emission.
- **Output**: 9-column GFF3 file starting with `##gff-version 3`, containing `CDS` features sorted deterministically by input contig order, left coordinate, right coordinate, and strand, with `phase=0` and attributes `ID`, `partial` (`00` complete, `10` 5'-partial), and `transl_table`.

## References

- Hyatt, D., Chen, G.-L., Locascio, P. F., Land, M. L., Larimer, F. W., & Hauser, L. J. (2010). Prodigal: prokaryotic gene recognition and translation initiation site identification. *BMC Bioinformatics*, 11, 119.
- Lomsadze, A., Gemayel, K., Tang, S., & Borodovsky, M. (2018). Modeling leaderless transcription and atypical genes results in more accurate gene prediction in prokaryotes. *Genome Research*, 28(7), 1079-1089.
- Delcher, A. L., Bratke, K. A., Powers, E. C., & Salzberg, S. L. (2007). Identifying bacterial genes and endosymbiont DNA with Glimmer. *Bioinformatics*, 23(6), 673-679.
- Bibb, M. J., Findlay, P. R., & Johnson, M. W. (1984). The relationship between base composition and codon usage in bacterial genes and its use for the simple and reliable identification of protein-coding sequences. *Gene*, 30(1-3), 157-166.
- Muto, A., & Osawa, S. (1987). The guanine and cytosine content of genomic DNA and bacterial evolution. *Proceedings of the National Academy of Sciences*, 84(1), 166-169.
- Trifonov, E. N. (1987). Translation framing code and frame-monitoring mechanism as suggested by the analysis of mRNA and 16 S rRNA nucleotide sequences. *Journal of Molecular Biology*, 194(4), 643-652.

## Development results

All development evaluation used only `../dev/mini/` (scored with `../score.py`) plus local synthetic/perturbed stress tests built in temporary directories outside `genecaller/`.

### Build and evaluation commands
- Build in separate copy: `rm -rf eval_build && mkdir -p eval_build && cp -r genecaller eval_build/genecaller && bash eval_build/genecaller/build.sh`
- Run per item on `../dev/mini/` (threads=1): `eval_build/genecaller/run.sh ../dev/mini/<item>/genome.fna eval_out_v8/<item>/out.gff3 1`
- Score: `score.score_run(Path("../dev/mini"), Path("eval_out_v8"), Path("../dev/mini"), None)`

### Supplied development set (`../dev/mini/`, current v8, threads=1)
- Macro-mean: `exact_f1 = 0.8764`, `exact_precision = 0.9151`, `exact_recall = 0.8463`, `f1 (exact stop) = 0.9458`, `precision = 0.9899`, `recall = 0.9117`, `start_acc = 0.9246`, `wrong_end_rate = 0.0008`, `shadow_rate = 0.0052`, `orphan_rate = 0.0042`, `failed_cases = 0`.
- Per-item results:
  - `i01` (668,961 bp, GC 0.2464, Table 11 auto-selected, `-26` motif `TTTATAAA`): `1724.9 ms`, `exact_f1 = 0.9502` (`P = 0.9515`, `R = 0.9489`), `stop_f1 = 0.9876` (`P = 0.9889`, `R = 0.9862`), `start_acc = 0.9622`, `matched = 714/724`, `pred = 722`, `exact = 687`.
  - `i02` (655,725 bp, 3 contigs, GC 0.2636, Table 11 auto-selected, RBS `AAAGGA`): `1244.9 ms`, `exact_f1 = 0.9352` (`P = 0.9328`, `R = 0.9376`), `stop_f1 = 0.9922` (`P = 0.9897`, `R = 0.9948`), `start_acc = 0.9425`, `matched = 574/577`, `pred = 580`, `exact = 541`.
  - `i03` (580,076 bp, GC 0.3169, Table 4 auto-selected): `1372.6 ms`, `exact_f1 = 0.9086` (`P = 0.9006`, `R = 0.9167`), `stop_f1 = 0.9794` (`P = 0.9708`, `R = 0.9881`), `start_acc = 0.9277`, `matched = 498/504`, `pred = 513`, `exact = 462`.
  - `i04` (39,937 bp phage, GC 0.4840, Table 11 auto-selected, RBS `AGGAGG`): `76.0 ms`, `exact_f1 = 0.8738` (`P = 0.9574`, `R = 0.8036`), `stop_f1 = 0.9126` (`P = 1.0000`, `R = 0.8393`), `start_acc = 0.9574`, `matched = 47/56`, `pred = 47`, `exact = 45`.
  - `i05` (5,386 bp phage, GC 0.4476, Table 11 default): `9.3 ms`, `exact_f1 = 0.7143` (`P = 0.8333`, `R = 0.6250`), `stop_f1 = 0.8571` (`P = 1.0000`, `R = 0.7500`), `start_acc = 0.8333`, `matched = 6/8`, `pred = 6`, `exact = 5`.
- GFF3 audit on `eval_out_v8`: `bad_rows = 0`, `dup_stops = 0`, all CDS rows have 9 tab-separated columns.
- Determinism on `../dev/mini/`: repeated `threads=1` runs and `threads=8` runs produced byte-identical GFF3 output on all five items.

### Iteration trajectory on `../dev/mini/`
- v1 (initial prototype): `exact_f1 = 0.7719`, `stop_f1 = 0.8621`, `precision = 0.8220`, `recall = 0.9129`, `start_acc = 0.8912`.
- v2 (fixed ZOOPS LLR centering, GC-matched intergenic motif decoys, centered start/stop/gap baselines, size-capped Markov order): `exact_f1 = 0.8749`, `stop_f1 = 0.9240`, `precision = 0.9970`, `recall = 0.8720`, `start_acc = 0.9497`.
- v3 (bin-width-normalized gap density, gentler length prior): `exact_f1 = 0.8831`, `stop_f1 = 0.9274`, `precision = 0.9956`, `recall = 0.8794`, `start_acc = 0.9546`.
- v4 (collapsed-Table-11 rescue, tighter leaderless gating, `init_penalty` clamp `-4.2`): `exact_f1 = 0.8826`, `stop_f1 = 0.9265`, `precision = 0.9951`, `recall = 0.8781`, `start_acc = 0.9550`.
- v5 (non-coding order cap `eff_nc_order`, UTR context leak guard at `s_pos+3..+4`, EM subsampling, collapsed-Table-11 rescue reuse): `exact_f1 = 0.8909`, `stop_f1 = 0.9283`, `precision = 0.9907`, `recall = 0.8861`, `start_acc = 0.9618`.
- v6 (position-3 sense-codon renormalization for orders `>= 2`): `exact_f1 = 0.8909`, `stop_f1 = 0.9283` (same predictions on `../dev/mini/`).
- v7 (order-0/1 stop-avoidance normalization, stop shrinkage `pseudo_st = 30`, tiny-genome universal positional shrinkage): `exact_f1 = 0.8765`, `stop_f1 = 0.9460` (`i01` `exact_f1 = 0.9516`, `i02` `exact_f1 = 0.9344`, `i03` `stop_f1 = 0.9813`, `i05` `stop_f1 = 0.8571`; `i04` called gene-4A start `11565..13265` instead of nested 4B `11754..13265` at shared stop `13265`, and `i05` recovered stop `393` at internal `AGGAGA`-preceded start `250..393`).
- v8 (flat candidate storage, `>= 10`-N scaffold gap barrier, `acgt_bp` density denominator, `+3..+14` downstream context, stricter `lead26` gate, static libstdc++/libgcc flags): `exact_f1 = 0.8764`, `stop_f1 = 0.9458`.

### Local synthetic, fragmentation, scaling, and edge-case checks (v8)
- Synthetic genomes (11 coding scenarios generated from Muto-Osawa GC1/GC2/GC3 codon distributions with species jitter, plus 3 random-DNA controls):
  - `highgc_70_sd` (70% GC, Table 11, SD): `exact_f1 = 0.9100`, `stop_f1 = 1.0000`, table `11`, `rbs_cons = AGGAGG`.
  - `highgc_67_tata` (67% GC, Table 11, `-26` TATA): `exact_f1 = 0.9575`, `stop_f1 = 1.0000`, table `11`, `lead_cons = TTTATATA`.
  - `highgc_65_pribnow` (65% GC, Table 11, `-10` Pribnow): `exact_f1 = 0.9111`, `stop_f1 = 0.9987`, table `11`, `rbs_cons = TATAAT`.
  - `medgc_52_sd` (52% GC, Table 11, SD): `exact_f1 = 0.9150`, `stop_f1 = 1.0000`, table `11`, `rbs_cons = AGGAGG` (note: also triggered `lead_cons = TATACATG` on remaining non-SD subset).
  - `lowgc_38_nonsd` (38% GC, Table 11, non-SD): `exact_f1 = 0.9525`, `stop_f1 = 1.0000`, table `11`, `rbs_cons = TAAAAA`.
  - `table4_32_sd`, `table4_45_phage_60`: `exact_f1 = 0.9487 / 0.9091`, `stop_f1 = 0.9962 / 0.9917`, both selected table `4`.
  - `table15_42_phage`, `table15_45_phage_60`, `table15_45_100`, `table15_38_bact`: `exact_f1 = 0.9246 / 0.9167 / 0.8756 / 0.9450`, `stop_f1 = 0.9950 / 1.0000 / 0.9950 / 1.0000`, all four selected table `15`.
  - 100 kb random-DNA negative controls at 25%, 50%, 70% GC: all selected table `11` with `1` predicted gene each.
- Fragmented dev contigs (1.5-10 kb slices with `cds5p` partials, `threads=4`):
  - `frag_i01`: `exact_f1 = 0.9395`, `stop_f1 = 0.9798`, `start_acc = 0.9552`.
  - `frag_i02`: `exact_f1 = 0.9354`, `stop_f1 = 0.9895`, `start_acc = 0.9336`.
  - `frag_i03` (Table 4 auto-selected): `exact_f1 = 0.9120`, `stop_f1 = 0.9773`, `start_acc = 0.9282`.
- Scaffold 500-`N` gap test (`i02` subsequence split by 500 `N`s): `0` spanning calls out of `356`.
- Edge cases: empty FASTA (`rc = 0`, 16-byte header-only GFF3); empty/all-`N`/10-bp IUPAC/lowercase/CRLF FASTA containing `i05` (`rc = 0`, `5` CDS rows).
- Scaling, memory (`/usr/bin/time -f %M`), and threading determinism (replicated/tiled `i01` sequence):
  - 5.35 Mb, 1 contig (`threads=1`): `9.40 s`, peak RSS `554,448 KiB`.
  - 5.35 Mb, 8 contigs: `8.05 s` (`threads=1`), `3.96 s` (`threads=8`), byte-identical output.
  - 6.00 Mb, 2,000 contigs (`3 kb` each): `9.15 s` (`threads=1`), `4.81 s` (`threads=8`), byte-identical output.

### Unmeasured quantities
- Real high-GC bacterial genomes, real archaeal genomes, real Table 15/16/25 genomes, real multi-species metagenomic assemblies, and real genomes larger than 6 Mb were not measured because `../dev/mini/` contains only 5 low/medium-GC genomes and phages (5.4 kb to 669 kb, Tables 11 and 4).
- `start_acc_exp` and `verified_start_recovery` were not measured because none of the items in `../dev/mini/` supply `starts.tsv`.
- GPU execution is not implemented and was not measured.
- Peak RSS for multi-megabase inputs larger than 5.35 Mb (for example, > 15 Mb single contigs) was not measured.
- Fresh-build wall time on an offline harness host was not separately timed; local compilation completed within a few seconds.

## Limits

- Only CPU DNA execution is supported (`device: cpu`, `sequence_type: dna`).
- Only standard start codons `{ATG, GTG, TTG}` are scored; rare non-canonical starts (such as `ATA`, `ATT`, `ATC`, `CTG`, observed at ~1-2% frequency in `i01` and `i02`) cannot be predicted exactly.
- Only stop-codon sets `{TAA, TAG, TGA}` (Table 11/1), `{TAA, TAG}` (Table 4/25), and `{TAA, TGA}` (Table 15/16) are considered; dual stop recoding, `TGA`/`TAG` reassignment differences affecting amino-acid translation, and `TAA` recoding are not modeled. Genetic-code selection defaults to Table 11 below 6,000 ACGT bp, and applies a single genome-wide table rather than per-contig tables for mixed-code metagenomes.
- Contigs are treated as linear; origin-spanning circular genes are not wrapped across contig ends.
- Deeply nested overlapping genes (common in small phages such as `i04` and `i05`) are disallowed (`ov < 50%` of shorter gene, max overlap 180 bp codirectional/convergent and 90 bp divergent, and `prev_left < cur_left`) to avoid shadow false positives on bacterial and archaeal genomes.
- Very small genomes (< 15 kb) have limited sequence for unsupervised self-training and rely heavily on universal GC-dependent positional frequencies and canonical 16S anti-SD hybridization.
- Secondary leaderless motif discovery can occasionally fit a spurious motif on the small residual non-SD subset of a genome that otherwise uses a strong SD motif (observed once on synthetic `medgc_52_sd`).
- Single-contig decoding runs on one thread even when `<threads> > 1`, and prefix-sum storage scales linearly in contig length (`2 * 3 * sizeof(double) = 48` bytes per base of the longest contig, plus candidate node storage).
- Runtime includes repeated training passes for genetic-code evaluation (Tables 11, 4, and 15) prior to full training and decoding.
- Note on `i04`/`i05` `exact_f1`: the v7/v8 regularization improved `stop_f1` and generalization relative to v5, while changing one shared-stop start decision each on the two small phages (gene 4A vs nested 4B in `i04`, and `250..393` vs `133..393` in `i05`).
