// Fast C++20 k-mer-seeded ungapped transcript pileup tool for mc38-check.
// Maps bounded FASTA/FASTQ read slices to canonical RefSeq mRNAs to detect
// unfiltered & filtered SNVs, RNA-editing sites, and coding-strand SBS6 spectra.
//
// Compile:
//   clang++ -std=c++20 -O3 -Wall -Wextra -Werror src/transcript_pileup.cpp -o bin/transcript_pileup

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

using namespace std;

namespace {

inline int base_to_bits(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 0;
        case 'C':
        case 'c':
            return 1;
        case 'G':
        case 'g':
            return 2;
        case 'T':
        case 't':
        case 'U':
        case 'u':
            return 3;
        default:
            return -1;
    }
}

inline char comp_base(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 'T';
        case 'C':
        case 'c':
            return 'G';
        case 'G':
        case 'g':
            return 'C';
        case 'T':
        case 't':
        case 'U':
        case 'u':
            return 'A';
        default:
            return 'N';
    }
}

string revcomp(string_view s) {
    string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        out[s.size() - 1 - i] = comp_base(s[i]);
    }
    return out;
}

bool encode_seed(string_view seq, size_t offset, int k, uint64_t& out_key) {
    if (offset + static_cast<size_t>(k) > seq.size()) return false;
    uint64_t key = 0;
    for (int i = 0; i < k; ++i) {
        int b = base_to_bits(seq[offset + static_cast<size_t>(i)]);
        if (b < 0) return false;
        key = (key << 2) | static_cast<uint64_t>(b);
    }
    out_key = key;
    return true;
}

struct Transcript {
    string name;
    string seq;
    vector<array<uint32_t, 4>> counts;
};

struct SeedHit {
    uint32_t tx_idx;
    uint32_t pos;
};

vector<Transcript> load_fasta(const string& path) {
    ifstream in(path);
    if (!in) throw runtime_error("Cannot open reference FASTA: " + path);
    vector<Transcript> txs;
    string line, hdr, seq;
    auto flush = [&]() {
        if (!hdr.empty() && !seq.empty()) {
            for (char& c : seq) c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
            Transcript tx;
            tx.name = hdr;
            tx.seq = std::move(seq);
            tx.counts.assign(tx.seq.size(), {0, 0, 0, 0});
            txs.push_back(std::move(tx));
        }
        seq.clear();
    };
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            flush();
            hdr = line.substr(1);
            auto sp = hdr.find(' ');
            if (sp != string::npos) hdr = hdr.substr(0, sp);
        } else {
            seq += line;
        }
    }
    flush();
    return txs;
}

template <typename SeqCallback>
void stream_reads(istream& in, uint64_t max_reads, SeqCallback&& on_seq, uint64_t& num_reads) {
    string line;
    char fmt = 0;
    string seq_buf;
    auto flush_fa = [&]() {
        if (!seq_buf.empty()) {
            if (max_reads == 0 || num_reads < max_reads) {
                ++num_reads;
                on_seq(seq_buf);
            }
            seq_buf.clear();
        }
    };
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (fmt == 0) {
            if (line[0] == '>') {
                fmt = '>';
                continue;
            } else if (line[0] == '@') {
                fmt = '@';
                string seq, plus, qual;
                if (!getline(in, seq)) break;
                if (!seq.empty() && seq.back() == '\r') seq.pop_back();
                getline(in, plus);
                getline(in, qual);
                ++num_reads;
                on_seq(seq);
                if (max_reads > 0 && num_reads >= max_reads) break;
                continue;
            }
        }
        if (fmt == '>') {
            if (line[0] == '>') {
                flush_fa();
                if (max_reads > 0 && num_reads >= max_reads) break;
            } else {
                seq_buf += line;
            }
        } else if (fmt == '@') {
            if (line[0] == '@') {
                string seq, plus, qual;
                if (!getline(in, seq)) break;
                if (!seq.empty() && seq.back() == '\r') seq.pop_back();
                getline(in, plus);
                getline(in, qual);
                ++num_reads;
                on_seq(seq);
                if (max_reads > 0 && num_reads >= max_reads) break;
            }
        }
    }
    if (fmt == '>') flush_fa();
}

}  // namespace

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    string ref_path;
    string reads_path;
    int seed_k = 23;
    int max_mismatches = 2;
    uint32_t min_depth = 3;
    uint32_t min_alt = 2;
    uint64_t max_reads = 0;
    size_t edge_trim = 15;

    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--ref" && i + 1 < argc) ref_path = argv[++i];
        else if (arg == "--reads" && i + 1 < argc) reads_path = argv[++i];
        else if (arg == "--seed-k" && i + 1 < argc) seed_k = stoi(argv[++i]);
        else if (arg == "--max-mm" && i + 1 < argc) max_mismatches = stoi(argv[++i]);
        else if (arg == "--min-depth" && i + 1 < argc) min_depth = static_cast<uint32_t>(stoul(argv[++i]));
        else if (arg == "--min-alt" && i + 1 < argc) min_alt = static_cast<uint32_t>(stoul(argv[++i]));
        else if (arg == "--max-reads" && i + 1 < argc) max_reads = stoull(argv[++i]);
        else {
            cerr << "Unknown option: " << arg << "\n";
            return 1;
        }
    }

    if (ref_path.empty() || reads_path.empty()) {
        cerr << "Usage: " << argv[0] << " --ref <ref.fa> --reads <reads.fq|fa|-> [--max-reads 500000] [--min-depth 3] [--min-alt 2]\n";
        return 1;
    }

    vector<Transcript> txs = load_fasta(ref_path);
    unordered_map<uint64_t, vector<SeedHit>> index;
    index.reserve(200000);
    for (uint32_t ti = 0; ti < txs.size(); ++ti) {
        const string& s = txs[ti].seq;
        if (static_cast<int>(s.size()) < seed_k) continue;
        for (uint32_t pos = 0; pos + static_cast<uint32_t>(seed_k) <= s.size(); ++pos) {
            uint64_t key = 0;
            if (encode_seed(s, pos, seed_k, key)) {
                index[key].push_back(SeedHit{ti, pos});
            }
        }
    }

    uint64_t num_reads = 0;
    uint64_t mapped_reads = 0;

    auto try_align = [&](string_view rseq) -> bool {
        if (static_cast<int>(rseq.size()) < max(45, seed_k)) return false;
        size_t offsets[3] = {
            4,
            rseq.size() / 2 - static_cast<size_t>(seed_k) / 2,
            rseq.size() - static_cast<size_t>(seed_k) - 4};

        int best_tx = -1;
        int64_t best_start = 0;
        int best_mm = max_mismatches + 1;
        int best_overlap = 0;

        for (size_t off : offsets) {
            if (off + static_cast<size_t>(seed_k) > rseq.size()) continue;
            uint64_t key = 0;
            if (!encode_seed(rseq, off, seed_k, key)) continue;
            auto it = index.find(key);
            if (it == index.end() || it->second.size() > 8) continue;

            for (const SeedHit& hit : it->second) {
                int64_t tx_start = static_cast<int64_t>(hit.pos) - static_cast<int64_t>(off);
                int64_t tx_len = static_cast<int64_t>(txs[hit.tx_idx].seq.size());
                int64_t r_len = static_cast<int64_t>(rseq.size());
                int64_t ov_beg = max<int64_t>(0, -tx_start);
                int64_t ov_end = min<int64_t>(r_len, tx_len - tx_start);
                int overlap = static_cast<int>(ov_end - ov_beg);
                if (overlap < 45) continue;

                int mm = 0;
                const string& tseq = txs[hit.tx_idx].seq;
                for (int64_t ri = ov_beg; ri < ov_end; ++ri) {
                    char rb = static_cast<char>(toupper(static_cast<unsigned char>(rseq[static_cast<size_t>(ri)])));
                    char tb = tseq[static_cast<size_t>(tx_start + ri)];
                    if (rb != tb) {
                        ++mm;
                        if (mm > max_mismatches) break;
                    }
                }
                if (mm <= max_mismatches && (mm < best_mm || (mm == best_mm && overlap > best_overlap))) {
                    best_mm = mm;
                    best_tx = static_cast<int>(hit.tx_idx);
                    best_start = tx_start;
                    best_overlap = overlap;
                }
            }
            if (best_tx >= 0 && best_mm <= 1) break;
        }

        if (best_tx < 0) return false;
        Transcript& tx = txs[static_cast<size_t>(best_tx)];
        int64_t tx_len = static_cast<int64_t>(tx.seq.size());
        int64_t r_len = static_cast<int64_t>(rseq.size());
        int64_t ov_beg = max<int64_t>(0, -best_start);
        int64_t ov_end = min<int64_t>(r_len, tx_len - best_start);
        for (int64_t ri = ov_beg; ri < ov_end; ++ri) {
            int b = base_to_bits(rseq[static_cast<size_t>(ri)]);
            if (b >= 0) {
                ++tx.counts[static_cast<size_t>(best_start + ri)][static_cast<size_t>(b)];
            }
        }
        return true;
    };

    auto process = [&](istream& in) {
        stream_reads(
            in,
            max_reads,
            [&](string_view seq) {
                if (try_align(seq)) {
                    ++mapped_reads;
                    return;
                }
                string rc = revcomp(seq);
                if (try_align(rc)) {
                    ++mapped_reads;
                }
            },
            num_reads);
    };

    if (reads_path == "-") {
        process(cin);
    } else {
        ifstream fin(reads_path);
        if (!fin) {
            cerr << "Cannot open reads file: " << reads_path << "\n";
            return 2;
        }
        process(fin);
    }

    static const char bases[4] = {'A', 'C', 'G', 'T'};
    cout << "transcript\tpos_1based\tref\tdepth\tA\tC\tG\tT\talt\talt_count\tvaf\n";
    for (const auto& tx : txs) {
        for (size_t p = edge_trim; p + edge_trim < tx.seq.size(); ++p) {
            uint32_t d = tx.counts[p][0] + tx.counts[p][1] + tx.counts[p][2] + tx.counts[p][3];
            if (d < min_depth) continue;
            char refb = tx.seq[p];
            int ref_idx = base_to_bits(refb);
            uint32_t best_alt_cnt = 0;
            char best_alt = 'N';
            for (int bi = 0; bi < 4; ++bi) {
                if (bi == ref_idx) continue;
                if (tx.counts[p][bi] > best_alt_cnt) {
                    best_alt_cnt = tx.counts[p][bi];
                    best_alt = bases[bi];
                }
            }
            if (best_alt_cnt >= min_alt) {
                double vaf = static_cast<double>(best_alt_cnt) / static_cast<double>(d);
                cout << tx.name << "\t" << (p + 1) << "\t" << refb << "\t" << d << "\t"
                     << tx.counts[p][0] << "\t" << tx.counts[p][1] << "\t"
                     << tx.counts[p][2] << "\t" << tx.counts[p][3] << "\t"
                     << best_alt << "\t" << best_alt_cnt << "\t"
                     << fixed << setprecision(4) << vaf << "\n";
            }
        }
    }
    cerr << "[pileup] reads_scanned=" << num_reads << " mapped_reads=" << mapped_reads << "\n";
    return 0;
}
