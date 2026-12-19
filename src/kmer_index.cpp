// Fast C++20 canonical k-mer (25-31 bp) indexer, fingerprint scorer, and Jaccard comparator
// for mc38-check (Claude Conjectures #290 independent audit).
//
// Compile:
//   clang++ -std=c++20 -O3 -Wall -Wextra -Werror src/kmer_index.cpp -o bin/kmer_index

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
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

struct MarkerDef {
    string id;
    string group;
    string sequence;
    uint32_t total_kmers = 0;
};

struct KmerHitEntry {
    uint64_t kmer;
    uint32_t marker_idx;
    bool operator<(const KmerHitEntry& other) const {
        if (kmer != other.kmer) return kmer < other.kmer;
        return marker_idx < other.marker_idx;
    }
    bool operator==(const KmerHitEntry& other) const {
        return kmer == other.kmer && marker_idx == other.marker_idx;
    }
};

template <typename Callback>
void extract_canonical_kmers(string_view seq, int k, Callback&& cb) {
    if (k < 1 || k > 31 || static_cast<int>(seq.size()) < k) {
        return;
    }
    const uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
    const int rc_shift = 2 * (k - 1);

    uint64_t fwd = 0;
    uint64_t rev = 0;
    int valid_len = 0;

    for (char c : seq) {
        int b = base_to_bits(c);
        if (b < 0) {
            fwd = 0;
            rev = 0;
            valid_len = 0;
            continue;
        }
        fwd = ((fwd << 2) | static_cast<uint64_t>(b)) & mask;
        uint64_t comp = static_cast<uint64_t>(3 - b);
        rev = (rev >> 2) | (comp << rc_shift);
        ++valid_len;
        if (valid_len >= k) {
            uint64_t canon = min(fwd, rev);
            cb(canon);
        }
    }
}

string json_escape(string_view s) {
    string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
            case '"':
                out += "\\\"";
                break;
            case '\\':
                out += "\\\\";
                break;
            case '\n':
                out += "\\n";
                break;
            case '\r':
                out += "\\r";
                break;
            case '\t':
                out += "\\t";
                break;
            default:
                out += c;
                break;
        }
    }
    return out;
}

vector<MarkerDef> load_markers_tsv(const string& path) {
    ifstream in(path);
    if (!in) {
        throw runtime_error("Failed to open markers file: " + path);
    }
    vector<MarkerDef> markers;
    string line;
    bool first_line = true;
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line[0] == '#') {
            continue;
        }
        stringstream ss(line);
        string id, group, seq;
        if (!getline(ss, id, '\t') || !getline(ss, group, '\t') || !getline(ss, seq, '\t')) {
            continue;
        }
        if (first_line && (id == "marker_id" || id == "id")) {
            first_line = false;
            continue;
        }
        first_line = false;
        markers.push_back(MarkerDef{id, group, seq, 0});
    }
    return markers;
}

template <typename SeqCallback>
void stream_fasta_or_fastq(istream& in, SeqCallback&& on_seq, uint64_t& num_reads, uint64_t& num_bases) {
    string line;
    // Peek first non-empty line to detect FASTA ('>') vs FASTQ ('@')
    char fmt = 0;
    string seq_buf;

    auto flush_fasta = [&]() {
        if (!seq_buf.empty()) {
            ++num_reads;
            num_bases += seq_buf.size();
            on_seq(seq_buf);
            seq_buf.clear();
        }
    };

    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (fmt == 0) {
            if (line[0] == '>') {
                fmt = '>';
                continue;
            } else if (line[0] == '@') {
                fmt = '@';
                // Read sequence line, '+' line, quality line
                string seq, plus, qual;
                if (!getline(in, seq)) break;
                if (!seq.empty() && seq.back() == '\r') seq.pop_back();
                getline(in, plus);
                getline(in, qual);
                ++num_reads;
                num_bases += seq.size();
                on_seq(seq);
                continue;
            } else {
                // Plain sequence lines
                fmt = 'P';
                ++num_reads;
                num_bases += line.size();
                on_seq(line);
                continue;
            }
        }

        if (fmt == '>') {
            if (line[0] == '>') {
                flush_fasta();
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
                num_bases += seq.size();
                on_seq(seq);
            }
        } else {
            ++num_reads;
            num_bases += line.size();
            on_seq(line);
        }
    }
    if (fmt == '>') {
        flush_fasta();
    }
}

int cmd_score(const string& markers_path, const string& reads_path, int k, uint64_t min_hits) {
    if (k < 25 || k > 31) {
        cerr << "Error: k must be between 25 and 31 (got " << k << ")\n";
        return 2;
    }

    vector<MarkerDef> markers = load_markers_tsv(markers_path);
    vector<KmerHitEntry> index;
    index.reserve(markers.size() * 4);

    for (uint32_t i = 0; i < markers.size(); ++i) {
        unordered_set<uint64_t> uniq;
        extract_canonical_kmers(markers[i].sequence, k, [&](uint64_t km) {
            uniq.insert(km);
        });
        markers[i].total_kmers = static_cast<uint32_t>(uniq.size());
        for (uint64_t km : uniq) {
            index.push_back(KmerHitEntry{km, i});
        }
    }

    sort(index.begin(), index.end());
    index.erase(unique(index.begin(), index.end()), index.end());

    vector<uint64_t> marker_kmer_hits(markers.size(), 0);
    vector<uint64_t> marker_read_hits(markers.size(), 0);
    uint64_t num_reads = 0;
    uint64_t num_bases = 0;
    uint64_t total_kmers_scanned = 0;

    auto process_stream = [&](istream& in) {
        vector<uint32_t> read_matched_markers;
        stream_fasta_or_fastq(
            in,
            [&](string_view seq) {
                read_matched_markers.clear();
                extract_canonical_kmers(seq, k, [&](uint64_t km) {
                    ++total_kmers_scanned;
                    KmerHitEntry probe{km, 0};
                    auto it = lower_bound(index.begin(), index.end(), probe,
                                          [](const KmerHitEntry& a, const KmerHitEntry& b) {
                                              return a.kmer < b.kmer;
                                          });
                    while (it != index.end() && it->kmer == km) {
                        ++marker_kmer_hits[it->marker_idx];
                        read_matched_markers.push_back(it->marker_idx);
                        ++it;
                    }
                });
                if (!read_matched_markers.empty()) {
                    sort(read_matched_markers.begin(), read_matched_markers.end());
                    read_matched_markers.erase(
                        unique(read_matched_markers.begin(), read_matched_markers.end()),
                        read_matched_markers.end());
                    for (uint32_t idx : read_matched_markers) {
                        ++marker_read_hits[idx];
                    }
                }
            },
            num_reads,
            num_bases);
    };

    if (reads_path == "-") {
        process_stream(cin);
    } else {
        ifstream fin(reads_path);
        if (!fin) {
            cerr << "Error: cannot open reads file: " << reads_path << "\n";
            return 2;
        }
        process_stream(fin);
    }

    struct GroupStats {
        uint64_t total_markers = 0;
        uint64_t detected_markers = 0;
        uint64_t total_kmer_hits = 0;
        uint64_t total_read_hits = 0;
    };
    map<string, GroupStats> group_stats;

    for (size_t i = 0; i < markers.size(); ++i) {
        auto& gs = group_stats[markers[i].group];
        ++gs.total_markers;
        if (marker_kmer_hits[i] >= min_hits) {
            ++gs.detected_markers;
        }
        gs.total_kmer_hits += marker_kmer_hits[i];
        gs.total_read_hits += marker_read_hits[i];
    }

    // Determine best group by detected fraction (tie-break by total kmer hits)
    string top_group = "UNASSIGNED";
    double top_frac = 0.0;
    uint64_t top_hits = 0;
    for (const auto& [grp, gs] : group_stats) {
        double frac = gs.total_markers > 0
                          ? static_cast<double>(gs.detected_markers) / static_cast<double>(gs.total_markers)
                          : 0.0;
        if (gs.detected_markers > 0 &&
            (frac > top_frac || (frac == top_frac && gs.total_kmer_hits > top_hits))) {
            top_frac = frac;
            top_hits = gs.total_kmer_hits;
            top_group = grp;
        }
    }

    cout << "{\n";
    cout << "  \"k\": " << k << ",\n";
    cout << "  \"min_hits\": " << min_hits << ",\n";
    cout << "  \"reads_scanned\": " << num_reads << ",\n";
    cout << "  \"bases_scanned\": " << num_bases << ",\n";
    cout << "  \"kmers_scanned\": " << total_kmers_scanned << ",\n";
    cout << "  \"indexed_markers\": " << markers.size() << ",\n";
    cout << "  \"top_group\": \"" << json_escape(top_group) << "\",\n";
    cout << "  \"groups\": {\n";
    size_t g_idx = 0;
    for (const auto& [grp, gs] : group_stats) {
        double frac = gs.total_markers > 0
                          ? static_cast<double>(gs.detected_markers) / static_cast<double>(gs.total_markers)
                          : 0.0;
        cout << "    \"" << json_escape(grp) << "\": {"
             << "\"total_markers\": " << gs.total_markers << ", "
             << "\"detected_markers\": " << gs.detected_markers << ", "
             << "\"detected_fraction\": " << fixed << setprecision(4) << frac << ", "
             << "\"kmer_hits\": " << gs.total_kmer_hits << ", "
             << "\"read_hits\": " << gs.total_read_hits << "}";
        if (++g_idx < group_stats.size()) cout << ",";
        cout << "\n";
    }
    cout << "  },\n";
    cout << "  \"markers\": [\n";
    for (size_t i = 0; i < markers.size(); ++i) {
        cout << "    {\"marker_id\": \"" << json_escape(markers[i].id)
             << "\", \"group\": \"" << json_escape(markers[i].group)
             << "\", \"kmer_hits\": " << marker_kmer_hits[i]
             << ", \"read_hits\": " << marker_read_hits[i] << "}";
        if (i + 1 < markers.size()) cout << ",";
        cout << "\n";
    }
    cout << "  ]\n";
    cout << "}\n";
    return 0;
}

int cmd_jaccard(const string& path_a, const string& path_b, int k) {
    if (k < 25 || k > 31) {
        cerr << "Error: k must be between 25 and 31 (got " << k << ")\n";
        return 2;
    }

    auto collect_set = [&](const string& path, uint64_t& reads, uint64_t& bases) {
        ifstream fin(path);
        if (!fin) {
            throw runtime_error("Cannot open sequence file: " + path);
        }
        vector<uint64_t> kmers;
        stream_fasta_or_fastq(
            fin,
            [&](string_view seq) {
                extract_canonical_kmers(seq, k, [&](uint64_t km) { kmers.push_back(km); });
            },
            reads,
            bases);
        sort(kmers.begin(), kmers.end());
        kmers.erase(unique(kmers.begin(), kmers.end()), kmers.end());
        return kmers;
    };

    uint64_t ra = 0, ba = 0, rb = 0, bb = 0;
    vector<uint64_t> set_a = collect_set(path_a, ra, ba);
    vector<uint64_t> set_b = collect_set(path_b, rb, bb);

    uint64_t intersection = 0;
    size_t i = 0, j = 0;
    while (i < set_a.size() && j < set_b.size()) {
        if (set_a[i] == set_b[j]) {
            ++intersection;
            ++i;
            ++j;
        } else if (set_a[i] < set_b[j]) {
            ++i;
        } else {
            ++j;
        }
    }
    uint64_t union_sz = set_a.size() + set_b.size() - intersection;
    double jaccard = union_sz > 0 ? static_cast<double>(intersection) / static_cast<double>(union_sz) : 0.0;
    double contain_a = set_a.empty() ? 0.0 : static_cast<double>(intersection) / static_cast<double>(set_a.size());
    double contain_b = set_b.empty() ? 0.0 : static_cast<double>(intersection) / static_cast<double>(set_b.size());

    cout << "{\n";
    cout << "  \"k\": " << k << ",\n";
    cout << "  \"a_unique_kmers\": " << set_a.size() << ",\n";
    cout << "  \"b_unique_kmers\": " << set_b.size() << ",\n";
    cout << "  \"shared_kmers\": " << intersection << ",\n";
    cout << "  \"union_kmers\": " << union_sz << ",\n";
    cout << "  \"jaccard\": " << fixed << setprecision(6) << jaccard << ",\n";
    cout << "  \"containment_in_a\": " << fixed << setprecision(6) << contain_a << ",\n";
    cout << "  \"containment_in_b\": " << fixed << setprecision(6) << contain_b << "\n";
    cout << "}\n";
    return 0;
}

void print_usage(const char* prog) {
    cerr << "Usage:\n"
         << "  " << prog << " score --markers <markers.tsv> --reads <fastq|fasta|-> [-k 27] [--min-hits 1]\n"
         << "  " << prog << " jaccard --a <seq1.fa|fq> --b <seq2.fa|fq> [-k 27]\n";
}

}  // namespace

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    string subcmd = argv[1];
    try {
        if (subcmd == "score") {
            string markers_path;
            string reads_path;
            int k = 27;
            uint64_t min_hits = 1;
            for (int i = 2; i < argc; ++i) {
                string arg = argv[i];
                if (arg == "--markers" && i + 1 < argc) {
                    markers_path = argv[++i];
                } else if (arg == "--reads" && i + 1 < argc) {
                    reads_path = argv[++i];
                } else if (arg == "-k" && i + 1 < argc) {
                    k = stoi(argv[++i]);
                } else if (arg == "--min-hits" && i + 1 < argc) {
                    min_hits = stoull(argv[++i]);
                } else {
                    cerr << "Unknown or incomplete option: " << arg << "\n";
                    return 1;
                }
            }
            if (markers_path.empty() || reads_path.empty()) {
                print_usage(argv[0]);
                return 1;
            }
            return cmd_score(markers_path, reads_path, k, min_hits);
        } else if (subcmd == "jaccard") {
            string path_a, path_b;
            int k = 27;
            for (int i = 2; i < argc; ++i) {
                string arg = argv[i];
                if (arg == "--a" && i + 1 < argc) {
                    path_a = argv[++i];
                } else if (arg == "--b" && i + 1 < argc) {
                    path_b = argv[++i];
                } else if (arg == "-k" && i + 1 < argc) {
                    k = stoi(argv[++i]);
                } else {
                    cerr << "Unknown or incomplete option: " << arg << "\n";
                    return 1;
                }
            }
            if (path_a.empty() || path_b.empty()) {
                print_usage(argv[0]);
                return 1;
            }
            return cmd_jaccard(path_a, path_b, k);
        } else {
            print_usage(argv[0]);
            return 1;
        }
    } catch (const exception& ex) {
        cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
}
